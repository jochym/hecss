"""Fit -> generate -> reweight orchestration for canonical sampling."""

import os
import time
import warnings
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from hecss.alm import fit
from hecss.evaluate import evaluate
from hecss.generator import clipped_count, log_proposal_density, sample
from hecss.optimize import get_sample_weights, make_sampling
from hecss.reweight import accumulate, systematic_resample, weights
from hecss.util import get_dfset_len, write_dfset

__all__ = [
    "ExistingRunError", "checkpoint_parameters", "resume_from_checkpoint", "run",
]

BOOTSTRAP_SIGMA = 0.015


class ExistingRunError(RuntimeError):
    """A fresh run would overwrite or append to existing calculation data."""


# Data arrays and state details are not run parameters: they are not shown by
# checkpoint_parameters().
_NON_PARAMETERS = frozenset({
    "phi", "fc", "rng_state", "structure_cell", "structure_numbers",
    "structure_positions",
})


def checkpoint_parameters(path):
    """Return the saved invocation parameters from a checkpoint, read-only.

    Nothing is written and no calculator is created, so this is safe to call
    on a checkpoint belonging to an expensive calculation.
    """
    with np.load(path, allow_pickle=True) as data:
        params = {}
        for key in data.files:
            if key.startswith("dataset_") or key in _NON_PARAMETERS:
                continue
            value = data[key]
            if isinstance(value, np.ndarray):
                value = value.item() if value.shape == () else value.tolist()
            if key == "n_out" and value == -1:
                value = None
            params[key] = value
    return params


def _flatten(dataset):
    u = np.concatenate([record["u"] for record in dataset])
    f = np.concatenate([record["f"] for record in dataset])
    return u, f


def _production(dataset):
    """Canonical samples only; block 0 is burn-in used for the fit alone."""
    return [record for record in dataset if record["block"] >= 1]


def _force_residual(dataset, phi):
    if not dataset:
        # A resume can recompute state before its first production result.
        return 0.0
    u, f = _flatten(dataset)
    denominator = np.linalg.norm(f, axis=1)
    relative = np.linalg.norm(f + u @ phi, axis=1) / np.maximum(
        denominator, np.finfo(float).tiny
    )
    return float(np.mean(relative))


def _needs_refinement(ess, count, ess_threshold, residual, force_threshold):
    """ESS is compared with a fraction of the active samples; residual is absolute."""
    return ess < ess_threshold * count or residual > force_threshold


def _active_count(w):
    """Number of samples with nonzero weights (only these carry ESS)."""
    return int(np.count_nonzero(w))


def _validate_counts(n_eval, n_train, n_out):
    """Reject unusable sample counts before any calculator is invoked."""
    if not isinstance(n_eval, (int, np.integer)) or n_eval < 1:
        raise ValueError(f"n_eval must be a positive integer, got {n_eval!r}")
    if not isinstance(n_train, (int, np.integer)) or n_train < 0:
        raise ValueError(f"n_train must be a non-negative integer, got {n_train!r}")
    if n_out is not None and (
            not isinstance(n_out, (int, np.integer)) or n_out < 0):
        raise ValueError(
            f"n_out must be a non-negative integer or None, got {n_out!r}")


def _validate_resume_structure(cryst, nat, data):
    """Fail before any DFT work if ``cryst`` is not the checkpoint structure."""
    if cryst is None:
        raise ValueError(
            "cryst (structure) is required to resume; the checkpoint stores "
            "only a fingerprint of it. Pass cryst=... (the CLI supplies it "
            "from FNAME)."
        )
    if len(cryst) != nat:
        raise ValueError(
            f"checkpoint was created for {nat} atoms, but cryst has "
            f"{len(cryst)}; the fitted force constants and E0 belong to the "
            "original structure"
        )
    keys = ("structure_cell", "structure_numbers", "structure_positions")
    if not all(key in data.files for key in keys):
        warnings.warn(
            "Checkpoint has no structure fingerprint; only the atom count "
            "could be validated. Structural mismatches may corrupt the "
            "resumed ensemble.",
            RuntimeWarning,
            stacklevel=2,
        )
        return
    numbers = np.asarray(data["structure_numbers"], dtype=int)
    cell = np.asarray(data["structure_cell"], dtype=float)
    positions = np.asarray(data["structure_positions"], dtype=float)
    if not np.array_equal(np.asarray(cryst.get_atomic_numbers(), dtype=int), numbers):
        raise ValueError(
            "checkpoint structure has different atomic numbers or species "
            "order than cryst; use the original structure to resume"
        )
    if not np.allclose(cryst.get_cell().array, cell, rtol=0, atol=1e-5):
        raise ValueError(
            "checkpoint cell does not match cryst; use the original structure "
            "to resume"
        )
    if not np.allclose(cryst.get_positions(), positions, rtol=0, atol=1e-5):
        raise ValueError(
            "checkpoint reference positions do not match cryst; use the "
            "original structure to resume"
        )


def _append_raw_dataset(path, dataset, energy0, nat, comment, start=0):
    number = start
    for record in dataset:
        for u, f, e, task_id in zip(record["u"], record["f"], record["energy"],
                                    record["task_ids"]):
            write_dfset(
                path,
                (number, int(task_id), u.reshape(nat, 3), f.reshape(nat, 3),
                 (e - energy0) / nat),
                comment=comment,
            )
            number += 1
    return number


def _save_checkpoint(path, *, phi, fc, temperature, cutoff, nat, weight_policy,
                     tau, energy0, dataset, seed, n_train, n_eval, n_out,
                     ess_threshold, force_threshold, max_blocks, dft_budget,
                     task_counter, completed_evaluations, production_count,
                     rng, structure=None, directory=None, command=None,
                     calc=None, dfset=None, nwork=None):
    """Write a resumable checkpoint atomically (temporary file + replace)."""
    u_ens = np.concatenate([record["u"] for record in dataset])
    f_ens = np.concatenate([record["f"] for record in dataset])
    e_ens = np.concatenate([record["energy"] for record in dataset])
    log_q_ens = np.concatenate([record["log_q"] for record in dataset])
    energy_model_ens = np.concatenate([record["energy_model"] for record in dataset])
    block_ens = np.concatenate(
        [np.full(len(record["u"]), record["block"]) for record in dataset]
    )
    task_ids_ens = np.concatenate(
        [record.get("task_ids", np.arange(len(record["u"]))) for record in dataset]
    )
    arrays = {
        "phi": phi,
        "fc": fc,
        "temperature": temperature,
        "cutoff": cutoff,
        "nat": nat,
        "weight_policy": weight_policy,
        "tau": tau,
        "energy0": energy0,
        "dataset_u": u_ens,
        "dataset_f": f_ens,
        "dataset_e": e_ens,
        "dataset_log_q": log_q_ens,
        "dataset_energy_model": energy_model_ens,
        "dataset_block": block_ens,
        "dataset_task_ids": task_ids_ens,
        "seed": seed,
        "n_train": n_train,
        "n_eval": n_eval,
        "n_out": -1 if n_out is None else int(n_out),
        "ess_threshold": ess_threshold,
        "force_threshold": force_threshold,
        "max_blocks": max_blocks,
        "dft_budget": dft_budget,
        "task_counter": task_counter,
        "completed_evaluations": int(completed_evaluations),
        "production_count": int(production_count),
        "rng_state": np.array(rng.bit_generator.state, dtype=object),
        # Absolute so --resume finds the original workdir from any cwd.
        "directory": "" if directory is None else str(Path(directory).resolve()),
        "command": "" if command is None else str(command),
        "calc": "" if calc is None else str(calc),
        "dfset": "" if dfset is None else str(dfset),
        "nwork": None if nwork is None else int(nwork),
    }
    if structure is not None:
        # Resume must fail loudly if a different structure is supplied: the
        # fitted Phi, E0 and accumulated displacements belong to this one.
        arrays["structure_cell"] = np.asarray(structure.get_cell(), dtype=float)
        arrays["structure_numbers"] = np.asarray(
            structure.get_atomic_numbers(), dtype=int)
        arrays["structure_positions"] = np.asarray(
            structure.get_positions(), dtype=float)
    path = Path(path)
    temporary = path.with_suffix(".tmp.npz")
    try:
        np.savez_compressed(temporary, **arrays)
        os.replace(temporary, path)
    finally:
        if temporary.exists():
            temporary.unlink()


def _run_state(*, cryst, calculator, dataset, rng, reporter, nat, energy0,
               directory, nwork, verbose, output, output_path, raw_path,
               burnin_path, checkpoint_output, raw_comment, raw_number,
               burnin_number, task_counter, save_checkpoint, weight_policy,
               n_out, completed=0, production_count=0):
    """Bundle the state shared by run() and resume_from_checkpoint()."""
    return SimpleNamespace(
        cryst=cryst, calculator=calculator, dataset=dataset, rng=rng,
        reporter=reporter, nat=nat, energy0=energy0, directory=directory,
        nwork=nwork, verbose=verbose, output=output, output_path=output_path,
        raw_path=raw_path, burnin_path=burnin_path,
        checkpoint_output=checkpoint_output, raw_comment=raw_comment,
        raw_number=raw_number, burnin_number=burnin_number,
        task_counter=task_counter, save_checkpoint=save_checkpoint,
        weight_policy=weight_policy, n_out=n_out, completed=completed,
        production_count=production_count,
    )


def _evaluate_batch(state, u, block, *, energy_model=None, log_q=None,
                    save_state=True, production=False):
    """Evaluate one batch, persisting results before their DFSET lines.

    Shared by fresh runs (burn-in batches omit checkpoints) and by resume
    (every batch is checkpointed). ``production=True`` marks samples that
    count toward the -N target, as opposed to adaptive refinement samples.
    """
    n_configs = len(u)
    batch_start = state.task_counter
    task_ids = np.arange(batch_start, batch_start + n_configs)
    state.task_counter += n_configs
    if save_state:
        # Persist the reservation even if the batch produces no result.
        state.save_checkpoint()

    def on_result(index, energy, forces):
        # Count real evaluations, not reserved task IDs: an interrupted batch
        # must not charge configurations that never reached the calculator.
        state.completed += 1
        if production:
            state.production_count += 1
        # Checkpoint first: a crash while appending the DFSET line must not
        # leave a raw sample with no matching checkpoint record.
        if save_state:
            accumulate(
                state.dataset, u[index:index + 1],
                np.asarray(forces).reshape(1, -1), np.array([energy]),
                None if log_q is None else np.asarray(log_q)[index],
                None if energy_model is None else np.asarray(energy_model)[index],
                block=block, task_ids=task_ids[index:index + 1],
            )
            state.save_checkpoint()
        if block == 0:
            target, number = state.burnin_path, state.burnin_number
        else:
            target, number = state.raw_path, state.raw_number
        write_dfset(
            target,
            (number, int(task_ids[index]), u[index].reshape(state.nat, 3),
             forces.reshape(state.nat, 3), (energy - state.energy0) / state.nat),
            comment=state.raw_comment,
        )
        if block == 0:
            state.burnin_number += 1
        else:
            state.raw_number += 1

    def on_failure(index, exc):
        state.completed += 1

    state.reporter.info(f"Evaluating {n_configs} configurations (block {block})...")
    try:
        energies, forces, failures = evaluate(
            state.cryst, u, state.calculator, directory=state.directory,
            base_task_id=batch_start, verbose=state.verbose, nwork=state.nwork,
            on_result=on_result, on_failure=on_failure, return_failures=True,
        )
    except BaseException:
        if save_state:
            # Persist results drained from running tasks and the accurate
            # evaluation count before the interruption propagates.
            state.dataset.sort(key=lambda record: int(record["task_ids"][0]))
            state.save_checkpoint()
        raise
    failed = {index for index, _ in failures}
    success = np.array([index not in failed for index in range(n_configs)])
    if success.any() and not save_state:
        accumulate(
            state.dataset, u[success], forces[success], energies[success],
            None if log_q is None else np.asarray(log_q)[success],
            None if energy_model is None else np.asarray(energy_model)[success],
            block=block, task_ids=task_ids[success],
        )
    if save_state:
        # Per-result records arrive in completion order under nwork > 1.
        state.dataset.sort(key=lambda record: int(record["task_ids"][0]))
        state.save_checkpoint()
    if failures:
        failed_ids = ", ".join(str(int(task_ids[index])) for index, _ in failures)
        raise RuntimeError(
            f"DFT evaluation failed for {len(failures)} configuration(s) "
            f"(task IDs: {failed_ids}); completed results were saved"
        )
    return energies, forces


def _finalize(state, phi, fc, w, ess, residual, *, temperature, comment,
              resumed=False):
    """Shape the ensemble, write it, save the checkpoint and report.

    Output uses the energy-histogram shaping of ``reshape_sample``: with a
    small production batch the canonical weights alone have a low ESS and
    systematic resampling would drop most configurations. Canonical weights
    remain in the report as the ESS diagnostic.
    """
    reporter = state.reporter
    reporter.stage_start("Ensemble selection", f"policy={state.weight_policy}")

    production = _production(state.dataset)
    if production:
        u_ens = np.concatenate([record["u"] for record in production])
        f_ens = np.concatenate([record["f"] for record in production])
        e_ens = np.concatenate([record["energy"] for record in production])
        task_ids_ens = np.concatenate([
            record.get("task_ids", np.arange(len(record["u"])))
            for record in production])
        configs = [
            (number, int(task_id), u.reshape(state.nat, 3),
             f.reshape(state.nat, 3), (e - state.energy0) / state.nat)
            for number, (task_id, u, f, e) in enumerate(
                zip(task_ids_ens, u_ens, f_ens, e_ens))
        ]
        if state.n_out is None:
            # probTH=0 keeps every configuration at least once.
            ensemble = make_sampling(
                configs, temperature, probTH=0.0, nonzero_w=True)
            kept = {int(sample[1]) for sample in ensemble}
            ensemble += [config for config in configs
                         if int(config[1]) not in kept]
            ensemble = [(number,) + sample[1:]
                        for number, sample in enumerate(ensemble)]
        else:
            count = int(state.n_out)
            if len(configs) < 2:
                shape = np.ones(len(configs))
            else:
                shaped, order = get_sample_weights(configs, temperature)
                shape = np.empty(len(configs), dtype=float)
                shape[order] = shaped
            if count >= len(configs):
                mult = np.ones(len(configs), dtype=int)
                if count > len(configs):
                    mult += systematic_resample(
                        shape, count - len(configs), rng=state.rng)
            else:
                mult = systematic_resample(shape, count, rng=state.rng)
            selected = np.repeat(np.arange(len(configs)), mult)
            ensemble = [(number,) + configs[index][1:]
                        for number, index in enumerate(selected)]
        task_index = {int(task_id): i
                      for i, task_id in enumerate(task_ids_ens)}
        multiplicities = np.zeros(len(configs), dtype=int)
        for sample in ensemble:
            multiplicities[task_index[int(sample[1])]] += 1
        reporter.info(
            f"Selected {len(ensemble)} configurations from {len(configs)} candidates")
    else:
        # A crash before the first production result can leave an empty
        # dataset with a depleted budget. Do not fail in np.concatenate.
        ensemble = []
        u_ens = np.zeros(0)
        multiplicities = np.zeros(0, dtype=int)
        reporter.warn(
            "No production samples are available; writing an empty ensemble. "
            "Resume with a larger -N and a sufficient DFT budget."
        )

    state.output_path.write_text("")
    if not ensemble:
        if production:
            reason = "an empty ensemble was requested (--n-out 0)"
        else:
            reason = ("no production samples were available; resume with a "
                      "larger -N and a sufficient DFT budget")
        state.output_path.write_text(
            f"## {comment}\n## Empty ensemble: {reason}.\n"
        )
    for sample in ensemble:
        write_dfset(state.output, sample, comment=comment)
    reporter.info(f"Reweighted DFSET saved: {state.output} ({len(ensemble)} entries)")
    reporter.info(f"Raw DFSET saved incrementally: {state.raw_path} "
                  f"({len(u_ens)} unique entries)")
    reporter.info(f"Burn-in DFSET saved incrementally: {state.burnin_path} "
                  f"({state.burnin_number} entries)")

    state.save_checkpoint()
    reporter.info(f"Model checkpoint saved: {state.checkpoint_output}")
    suffix = " (resumed)" if resumed else ""
    reporter.done(
        f"Total DFT evaluations: {state.completed}, "
        f"output: {state.output}, "
        f"final ESS={ess:.2f}, force residual={residual:.3f}{suffix}"
    )
    result = {
        "phi": phi,
        "force_constants": fc,
        "dataset": state.dataset,
        "weights": w,
        "ess": ess,
        "force_residual": residual,
        "multiplicities": multiplicities,
        "energy0": state.energy0,
        "evaluations": state.completed,
        "output": str(state.output),
        "raw_output": str(state.raw_path),
        "burnin_output": str(state.burnin_path),
        "checkpoint_output": str(state.checkpoint_output),
    }
    if resumed:
        result["resumed"] = True
    return result


class ProgressReporter:
    """Simple progress reporter with stage tracking."""

    def __init__(self, verbose=True):
        self.verbose = verbose
        self.stage = 0
        self.stage_name = ""
        self.start_time = time.time()
        self.block = 0

    def _print(self, msg, level="INFO"):
        if self.verbose:
            elapsed = time.time() - self.start_time
            prefix = f"[{elapsed:6.1f}s] [{level}]"
            print(f"{prefix} {msg}", flush=True)

    def stage_start(self, name, details=""):
        self.stage += 1
        self.stage_name = name
        self.block = 0
        self._print(f"=== Stage {self.stage}: {name} ===", "STAGE")
        if details:
            self._print(f"  {details}", "DETAIL")

    def block_start(self, name, details=""):
        self.block += 1
        self._print(f"  Block {self.block}: {name}", "BLOCK")
        if details:
            self._print(f"  {details}", "DETAIL")

    def decision(self, msg):
        self._print(f"  Decision: {msg}", "DECIDE")

    def info(self, msg):
        self._print(f"  {msg}", "INFO")

    def warn(self, msg):
        self._print(f"  WARNING: {msg}", "WARN")

    def done(self, msg=""):
        if self.verbose:
            elapsed = time.time() - self.start_time
            print(f"\n=== DONE ({elapsed:.1f}s) ===")
            if msg:
                print(f"  {msg}")


def run(
    cryst,
    calculator,
    temperature,
    cutoff=2.0,
    n_train=2,
    n_eval=10,
    n_out=None,
    seed=None,
    weight_policy="canonical",
    tau=1.0,
    dft_budget=None,
    max_blocks=0,
    ess_threshold=0.5,
    force_threshold=0.3,
    directory=None,
    output="DFSET.dat",
    verbose=True,
    energy0=None,
    nwork=1,
    command=None,
    calc=None,
    dfset=None,
):
    """Run the complete canonical sampling pipeline.

    Production DFT results are written to ``<output>_raw.dat``. Bootstrap and
    training configurations (block 0) go to ``<output>_burnin.dat`` and are used
    only to build the interaction model; they never enter sampling or the
    ensembles written to ``output``.
    """
    if not np.isfinite(temperature) or temperature <= 0:
        raise ValueError(f"temperature must be finite and positive, got {temperature}")
    if energy0 is not None and not np.isfinite(energy0):
        raise ValueError(f"energy0 must be finite, got {energy0}")
    _validate_counts(n_eval, n_train, n_out)
    n_eval, n_train = int(n_eval), int(n_train)
    n_out = None if n_out is None else int(n_out)
    max_blocks = 0 if max_blocks is None else max_blocks
    # task_counter reserves one slot for the E0 reference, computed or provided.
    required = 1 + 1 + n_train + n_eval
    if dft_budget is not None and dft_budget < required:
        raise ValueError(
            f"dft_budget={dft_budget} is too small: at least {required} "
            f"evaluations are needed for the E0 reference, bootstrap, "
            f"{n_train} training and {n_eval} production samples"
        )
    rng = np.random.default_rng(seed)
    nat = len(cryst)
    dataset = []
    task_counter = 0

    reporter = ProgressReporter(verbose=verbose)

    reporter.stage_start("Initialization",
        f"T={temperature}K, N={len(cryst)} atoms, cutoff={cutoff}, "
        f"n_train={n_train}, n_eval={n_eval}, policy={weight_policy}")

    output_path = Path(output)
    raw_output = output_path.with_stem(output_path.stem + "_raw")
    burnin_output = output_path.with_stem(output_path.stem + "_burnin")
    checkpoint_output = output_path.with_suffix(".npz")
    # Data is expensive: a fresh run must never append to or truncate an
    # existing calculation. Stop before any calculator or file write.
    existing = [p for p in (output_path, raw_output, burnin_output,
                            checkpoint_output) if p.exists()]
    if existing:
        names = ", ".join(str(p) for p in existing)
        raise ExistingRunError(
            f"Refusing to start: calculation data already exists ({names}). "
            "No files were changed. Use --resume with the checkpoint to "
            "continue this calculation, or choose a fresh -d/--dfset and "
            "-W/--workdir."
        )
    workdir_str = str(directory) if directory else "unknown"
    raw_comment = f"workdir: {workdir_str}"
    raw_number = get_dfset_len(raw_output)
    burnin_number = get_dfset_len(burnin_output)

    def save_checkpoint():
        _save_checkpoint(
            checkpoint_output,
            phi=phi,
            fc=fc,
            temperature=temperature,
            cutoff=cutoff,
            nat=nat,
            weight_policy=weight_policy,
            tau=tau,
            energy0=energy0,
            dataset=dataset,
            seed=seed,
            n_train=n_train,
            n_eval=n_eval,
            n_out=n_out,
            ess_threshold=ess_threshold,
            force_threshold=force_threshold,
            max_blocks=max_blocks,
            dft_budget=dft_budget,
            task_counter=state.task_counter,
            completed_evaluations=state.completed,
            production_count=state.production_count,
            rng=rng,
            structure=cryst,
            directory=directory,
            command=command,
            calc=calc,
            dfset=Path(output).name,
            nwork=nwork,
        )

    state = _run_state(
        cryst=cryst, calculator=calculator, dataset=dataset, rng=rng,
        reporter=reporter, nat=nat, energy0=energy0, directory=directory,
        nwork=nwork, verbose=verbose, output=output, output_path=output_path,
        raw_path=raw_output, burnin_path=burnin_output,
        checkpoint_output=checkpoint_output, raw_comment=raw_comment,
        raw_number=raw_number, burnin_number=burnin_number,
        task_counter=task_counter, save_checkpoint=save_checkpoint,
        weight_policy=weight_policy, n_out=n_out,
    )

    reporter.info(f"Work directory: {directory}")
    reporter.info(f"Output DFSET: {output}")
    reporter.info(f"Calculator: {calculator.__class__.__name__ if hasattr(calculator, '__class__') else type(calculator)}")

    # Undistorted reference energy
    if energy0 is not None:
        reporter.info(f"Using provided E₀ = {energy0:.6f} eV/cell (skipping DFT calculation)")
        task_counter += 1  # Reserve the E0 evaluation slot
    else:
        reporter.block_start("E₀ reference", "Single-point calculation at equilibrium geometry")
        e0, _ = evaluate(cryst, np.zeros((1, nat, 3)), calculator, directory=directory, base_task_id=task_counter, verbose=verbose, nwork=nwork)
        energy0 = float(e0[0])
        task_counter += 1
        state.completed += 1
        reporter.info(f"E₀ = {energy0:.6f} eV/cell")

    # The state bundle was created before E0 was known; keep it in sync.
    state.energy0 = energy0
    state.task_counter = task_counter

    # Stage 1a: minimal on-site model
    reporter.stage_start("On-site bootstrap",
        f"1 config, σ={BOOTSTRAP_SIGMA:.3f}Å, ASR=off, cutoff=0.1Å")
    u_seed = rng.normal(size=(1, nat, 3)) * BOOTSTRAP_SIGMA
    u_seed -= u_seed.mean(axis=1, keepdims=True)
    log_q_seed = log_proposal_density(u_seed, BOOTSTRAP_SIGMA)
    _evaluate_batch(state, u_seed, block=0, log_q=log_q_seed, save_state=False)
    phi_min, _ = fit(cryst, u_seed, dataset[-1]["f"].reshape(1, nat, 3), cutoff=0.1, asr=False)
    n_params = len(dataset[-1]["f"])
    reporter.decision(f"On-site Φ_min: {n_params} force eqs, ASR=off, dof={len(u_seed[0])*3-3}")

    # Stage 1b/1c: temperature-scaled training batch, then short-range fit
    reporter.stage_start("Short-range Φ",
        f"n_train={n_train}, amp=1.5×, cutoff={cutoff}, ASR=on")
    u_train, model_train, log_q_train, _ = sample(
        phi_min, temperature, n_train, rng=rng, amplitude=1.5
    )
    _evaluate_batch(state, u_train.reshape(-1, nat, 3), block=0, energy_model=model_train, log_q=log_q_train, save_state=False)
    u_all, f_all = _flatten(dataset)
    phi, fc = fit(cryst, u_all.reshape(-1, nat, 3), f_all.reshape(-1, nat, 3), cutoff=cutoff)
    save_checkpoint()
    reporter.decision(
        f"Short-range Φ: {np.count_nonzero(phi)} nonzero entries, "
        f"ASR={'on' if np.allclose(phi.reshape(nat,3,nat,3).sum(axis=2), 0) else 'off'}, "
        f"clipped modes={clipped_count(phi)}"
    )

    # Stage 2/3: generate exactly the configurations that are DFT-evaluated
    reporter.stage_start("Production ensemble",
        f"n_eval={n_eval}, T={temperature}K, weight_policy={weight_policy}")
    u_gen, model_gen, log_q_gen, _ = sample(phi, temperature, n_eval, rng=rng)
    _evaluate_batch(state, u_gen.reshape(-1, nat, 3), block=1,
                    energy_model=model_gen, log_q=log_q_gen, production=True)

    w, ess = weights(_production(dataset), temperature, weight_policy, tau, energy0)
    residual = _force_residual(_production(dataset), phi)
    if not np.isfinite(residual):
        raise ValueError("Force residual is not finite; check the fitted model and DFT data")
    if residual > 1.0:
        reporter.warn(
            f"Force residual {residual:.3f} exceeds 1: the model is worse than zero forces; "
            "check cutoff and fit data"
        )
    active = _active_count(w)
    reporter.info(f"Initial ESS={ess:.2f}/{active} active, force residual={residual:.3f}")

    # Stage 4: optional adaptive blocks. max_blocks counts blocks added here;
    # the production batch is block 1 and is not counted as adaptive.
    block = 1
    adaptive_blocks = 0
    while (_needs_refinement(ess, active, ess_threshold, residual, force_threshold)
           and adaptive_blocks < max_blocks):
        if dft_budget is not None and state.completed + n_eval > dft_budget:
            reporter.warn(f"DFT budget ({dft_budget}) reached, stopping")
            break
        block += 1
        adaptive_blocks += 1
        reporter.block_start("Adaptive refinement",
            f"ESS={ess:.2f}/{active} active (<{ess_threshold:.2f}×N), "
            f"residual={residual:.3f} (> {force_threshold})")
        u_all, f_all = _flatten(dataset)
        phi, fc = fit(cryst, u_all.reshape(-1, nat, 3), f_all.reshape(-1, nat, 3), cutoff=cutoff)
        u_extra, model_extra, log_q_extra, _ = sample(phi, temperature, n_eval, rng=rng)
        _evaluate_batch(state, u_extra.reshape(-1, nat, 3), block=block, energy_model=model_extra, log_q=log_q_extra)
        w, ess = weights(_production(dataset), temperature, weight_policy, tau, energy0)
        residual = _force_residual(_production(dataset), phi)
        active = _active_count(w)
        reporter.info(f"After block {block}: ESS={ess:.2f}/{active} active, "
                      f"residual={residual:.3f}")

    # Stage 5: ensemble shaping and output
    return _finalize(state, phi, fc, w, ess, residual,
                     temperature=temperature, comment=raw_comment)


def resume_from_checkpoint(
    checkpoint_path,
    calculator,
    cryst=None,
    n_eval=None,
    n_out=None,
    seed=None,
    weight_policy=None,
    tau=None,
    dft_budget=None,
    max_blocks=None,
    ess_threshold=None,
    force_threshold=None,
    directory=None,
    output=None,
    verbose=True,
    energy0=None,
    nwork=None,
    command=None,
    calc=None,
    dfset=None,
):
    """Resume canonical sampling from a checkpoint file.

    Loads model and accumulated dataset from a checkpoint file and continues
    the adaptive refinement loop.

    Parameters
    ----------
    checkpoint_path : str or Path
        Path to the .npz checkpoint file.
    calculator : ASE Calculator or callable
        Calculator for DFT evaluations.
    n_eval : int, optional
        Target total number of production samples; the checkpoint value is
        used when omitted, and a larger value tops up the missing samples.
    n_out : int, optional
        New output ensemble size (overrides checkpoint).
    seed : int, optional
        New random seed (overrides checkpoint).
    weight_policy : str, optional
        New weighting policy (overrides checkpoint).
    tau : float, optional
        New tempering factor (overrides checkpoint).
    dft_budget : int, optional
        New DFT budget (overrides checkpoint).
    max_blocks : int, optional
        Number of additional adaptive blocks (overrides checkpoint).
    energy0 : float, optional
        Reference energy in eV/cell (overrides checkpoint).
    ess_threshold : float, optional
        New ESS threshold (overrides checkpoint).
    force_threshold : float, optional
        New force threshold (overrides checkpoint).
    directory : str or Path, optional
        Work directory for DFT calculations. Restored from the checkpoint when
        omitted; pass this explicitly to move the calculation.
    output : str or Path, optional
        Output DFSET path. Defaults to the checkpoint path with a ``.dat``
        suffix.
    verbose : bool
        Enable progress reporting.

    Returns
    -------
    dict
        Same as :func:`run`.
    """
    data = np.load(checkpoint_path, allow_pickle=True)

    # Restore the invocation parameters the checkpoint knows about. An
    # explicit argument always wins; this is what makes --resume usable from
    # any directory, including the original work directory.
    if directory is None and "directory" in data.files:
        directory = str(data["directory"]) or None
    if nwork is None and "nwork" in data.files:
        saved = data["nwork"]
        nwork = None if saved.shape == () and saved.item() is None else int(saved)
    nwork = 1 if nwork is None else nwork
    if command is None and "command" in data.files:
        command = str(data["command"])
    if calc is None and "calc" in data.files:
        calc = str(data["calc"])
    if dfset is None and "dfset" in data.files:
        dfset = str(data["dfset"])

    output = str(output or Path(checkpoint_path).with_suffix(".dat"))
    output_path = Path(output)
    raw_output = output_path.with_stem(output_path.stem + "_raw")
    burnin_output = output_path.with_stem(output_path.stem + "_burnin")
    checkpoint_output = output_path.with_suffix(".npz")
    workdir_str = str(directory) if directory else "unknown"
    raw_comment = f"workdir: {workdir_str} (resumed)"
    reporter = ProgressReporter(verbose=verbose)
    raw_number = get_dfset_len(raw_output)
    burnin_number = get_dfset_len(burnin_output)

    # Load checkpoint data
    phi = data["phi"]
    fc = data["fc"]
    if isinstance(fc, np.ndarray) and fc.shape == ():
        fc = fc.item()
    temperature = float(data["temperature"])
    cutoff = data["cutoff"].item()
    nat = int(data["nat"])
    # Validate before seeding files or running any calculator: the model and
    # all stored displacements describe the original structure only.
    _validate_resume_structure(cryst, nat, data)
    weight_policy = weight_policy or str(data["weight_policy"])
    tau = float(data["tau"]) if tau is None else tau
    saved_energy0 = float(data["energy0"])
    if not np.isfinite(saved_energy0):
        raise ValueError(
            "checkpoint has a non-finite energy0; resume from a checkpoint "
            "written with a finite reference energy"
        )
    if energy0 is not None and not np.isfinite(energy0):
        raise ValueError(f"energy0 must be finite, got {energy0}")
    if (energy0 is not None and (raw_number or burnin_number)
            and float(energy0) != saved_energy0):
        raise ValueError(
            "cannot resume into an existing DFSET with a different energy0; "
            "use a fresh output path or omit energy0"
        )
    energy0 = saved_energy0 if energy0 is None else float(energy0)
    seed_supplied = seed is not None
    if not seed_supplied and "seed" in data.files:
        saved_seed = data["seed"]
        saved_seed = saved_seed.item() if isinstance(saved_seed, np.ndarray) and saved_seed.ndim == 0 else saved_seed
        seed = int(saved_seed) if saved_seed is not None else None
    n_train = int(data["n_train"])
    saved_n_eval = int(data["n_eval"])
    n_eval = saved_n_eval if n_eval is None else n_eval
    if n_out is None and "n_out" in data.files:
        saved_n_out = int(data["n_out"])
        n_out = None if saved_n_out < 0 else saved_n_out
    _validate_counts(n_eval, n_train, n_out)
    n_eval, n_train = int(n_eval), int(n_train)
    n_out = None if n_out is None else int(n_out)
    ess_threshold = float(data["ess_threshold"]) if ess_threshold is None else ess_threshold
    force_threshold = float(data["force_threshold"]) if force_threshold is None else force_threshold
    max_blocks = int(data["max_blocks"]) if max_blocks is None else max_blocks
    if dft_budget is None:
        saved = data["dft_budget"].item() if data["dft_budget"].shape == () else data["dft_budget"]
        dft_budget = int(saved) if saved is not None else None

    reporter.info(
        f"Restored parameters: workdir={workdir_str}, T={temperature:g} K, "
        f"cutoff={cutoff}, n_train={n_train}, n_eval={n_eval}, seed={seed}, "
        f"policy={weight_policy}, tau={tau}, nwork={nwork}, E0={energy0:.6f}"
    )

    # Restore dataset
    u_ens = data["dataset_u"]
    f_ens = data["dataset_f"]
    e_ens = data["dataset_e"]
    log_q_ens = data["dataset_log_q"]
    energy_model_ens = data["dataset_energy_model"]
    block_ens = data["dataset_block"]
    if "dataset_task_ids" in data.files:
        task_ids_ens = data["dataset_task_ids"]
    else:
        task_ids_ens = np.arange(len(u_ens))

    dataset = []
    for i in range(len(u_ens)):
        dataset.append({
            "u": u_ens[i:i+1],
            "f": f_ens[i:i+1],
            "energy": np.array([e_ens[i]]),
            "log_q": np.array([log_q_ens[i]]),
            "energy_model": np.array([energy_model_ens[i]]),
            "block": int(block_ens[i]),
            "task_ids": task_ids_ens[i:i+1],
        })
    # Per-result checkpoints may be in completion order; restore task-ID order.
    dataset.sort(key=lambda record: int(record["task_ids"][0]))

    # Never truncate either file. If missing, seed each from its own block of
    # the checkpoint; otherwise keep existing entries and append new results.
    if not raw_number:
        raw_number = _append_raw_dataset(
            raw_output, _production(dataset), energy0, nat, raw_comment)
    if not burnin_number:
        burnin_number = _append_raw_dataset(
            burnin_output, [r for r in dataset if r["block"] == 0],
            energy0, nat, raw_comment)

    # Compute current state
    if seed_supplied:
        rng = np.random.default_rng(seed)
    elif "rng_state" in data.files:
        rng = np.random.default_rng()
        rng.bit_generator.state = data["rng_state"].item()
    else:
        warnings.warn(
            "Checkpoint has no RNG state; resuming replays the original random "
            "stream and may duplicate already evaluated configurations.",
            RuntimeWarning,
            stacklevel=2,
        )
        rng = np.random.default_rng(seed)
    task_counter = int(data["task_counter"]) if "task_counter" in data.files else len(u_ens) + 1
    if "completed_evaluations" in data.files:
        completed = int(data["completed_evaluations"])
    else:
        warnings.warn(
            "Checkpoint has no completed-evaluation count; task_counter is "
            "used as an approximation for the DFT budget and final report.",
            RuntimeWarning,
            stacklevel=2,
        )
        completed = task_counter
    if "production_count" in data.files:
        production_count = int(data["production_count"])
    else:
        production_count = int(np.sum(block_ens == 1))

    def save_checkpoint():
        _save_checkpoint(
            checkpoint_output,
            phi=phi,
            fc=fc,
            temperature=temperature,
            cutoff=cutoff,
            nat=nat,
            weight_policy=weight_policy,
            tau=tau,
            energy0=energy0,
            dataset=dataset,
            seed=seed,
            n_train=n_train,
            n_eval=n_eval,
            n_out=n_out,
            ess_threshold=ess_threshold,
            force_threshold=force_threshold,
            max_blocks=max_blocks,
            dft_budget=dft_budget,
            task_counter=state.task_counter,
            completed_evaluations=state.completed,
            production_count=state.production_count,
            rng=rng,
            structure=cryst,
            directory=directory,
            command=command,
            calc=calc,
            dfset=Path(output).name,
            nwork=nwork,
        )

    state = _run_state(
        cryst=cryst, calculator=calculator, dataset=dataset, rng=rng,
        reporter=reporter, nat=nat, energy0=energy0, directory=directory,
        nwork=nwork, verbose=verbose, output=output, output_path=output_path,
        raw_path=raw_output, burnin_path=burnin_output,
        checkpoint_output=checkpoint_output, raw_comment=raw_comment,
        raw_number=raw_number, burnin_number=burnin_number,
        task_counter=task_counter, save_checkpoint=save_checkpoint,
        weight_policy=weight_policy, n_out=n_out, completed=completed,
        production_count=production_count,
    )

    # Recompute weights and state
    w, ess = weights(
        _production(dataset),
        temperature=temperature,
        policy=weight_policy,
        tau=tau,
        energy0=energy0,
    )
    residual = _force_residual(_production(dataset), phi)
    if not np.isfinite(residual):
        raise ValueError("Force residual is not finite; check the fitted model and DFT data")

    # Continue Stage 4: Adaptive refinement (same as run() but starting from Stage 4)
    block = max(2, int(np.max(block_ens)) + 1) if len(block_ens) > 0 else 2
    adaptive_blocks = 0

    # -N is the target total for production samples, not a per-call batch.
    saved_production = state.production_count
    n_extra = max(0, n_eval - saved_production)
    if dft_budget is not None:
        n_extra = min(n_extra, max(0, dft_budget - state.completed))
    if n_extra:
        # Under canonical-last only the newest block carries weight. Label
        # top-up samples with that active block so the paid DFT work is not
        # immediately zeroed; they still count toward the -N target.
        topup_block = (max(1, int(np.max(block_ens)))
                       if weight_policy == 'canonical-last' and len(block_ens)
                       else 1)
        reporter.info(f"Adding {n_extra} missing production samples ({saved_production}/{n_eval})")
        u_extra, model_extra, log_q_extra, _ = sample(phi, temperature, n_extra, rng=rng)
        _evaluate_batch(state, u_extra.reshape(-1, nat, 3), block=topup_block,
                        energy_model=model_extra, log_q=log_q_extra,
                        production=True)
        w, ess = weights(_production(dataset), temperature, weight_policy, tau, energy0)
        residual = _force_residual(_production(dataset), phi)
    active = _active_count(w)

    while (_needs_refinement(ess, active, ess_threshold, residual, force_threshold)
           and adaptive_blocks < max_blocks):
        if dft_budget is not None and state.completed + n_eval > dft_budget:
            reporter.warn(f"DFT budget ({dft_budget}) reached, stopping")
            break
        reporter.block_start("Adaptive refinement (resumed)",
            f"ESS={ess:.2f}/{active} active (<{ess_threshold:.2f}×N), "
            f"residual={residual:.3f} (> {force_threshold})")
        u_all, f_all = _flatten(dataset)
        phi, fc = fit(cryst, u_all.reshape(-1, nat, 3), f_all.reshape(-1, nat, 3), cutoff=cutoff)
        u_extra, model_extra, log_q_extra, _ = sample(phi, temperature, n_eval, rng=rng)
        _evaluate_batch(state, u_extra.reshape(-1, nat, 3), block=block, energy_model=model_extra, log_q=log_q_extra)
        w, ess = weights(_production(dataset), temperature, weight_policy, tau, energy0)
        residual = _force_residual(_production(dataset), phi)
        active = _active_count(w)
        reporter.info(f"After block {block}: ESS={ess:.2f}/{active} active, "
                      f"residual={residual:.3f}")
        adaptive_blocks += 1
        block += 1

    # Stage 5: ensemble shaping and output
    return _finalize(state, phi, fc, w, ess, residual,
                     temperature=temperature, comment=raw_comment,
                     resumed=True)
