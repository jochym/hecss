"""Fit -> generate -> reweight orchestration for canonical sampling."""

import sys
import time
from pathlib import Path
import numpy as np

from hecss.alm import fit
from hecss.evaluate import evaluate
from hecss.generator import log_proposal_density, sample
from hecss.reweight import accumulate, systematic_resample, weights
from hecss.util import write_dfset

__all__ = ["run"]

BOOTSTRAP_SIGMA = 0.015


def _flatten(dataset):
    u = np.concatenate([record["u"] for record in dataset])
    f = np.concatenate([record["f"] for record in dataset])
    return u, f


def _force_residual(dataset, phi):
    u, f = _flatten(dataset)
    relative = np.linalg.norm(f + u @ phi, axis=1) / np.linalg.norm(f, axis=1)
    return float(np.mean(relative))


class ProgressReporter:
    """Simple progress reporter with stage tracking."""
    
    def __init__(self, verbose=True):
        self.verbose = verbose
        self.stage = 0
        self.stage_name = ""
        self.start_time = time.time()
        self.task_counter = 0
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
    
    def stage_end(self, summary=""):
        if summary:
            self._print(f"  → {summary}", "DONE")
        self._print(f"=== Stage {self.stage}: {self.stage_name} complete ===", "STAGE")
    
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
    
    def task_start(self, task_id, n_tasks, description=""):
        self.task_counter = task_id
        if self.verbose:
            desc = f" - {description}" if description else ""
            print(f"  [{task_id:4d}] {description}", flush=True)
    
    def task_done(self, task_id, result=""):
        if self.verbose:
            res = f" → {result}" if result else ""
            print(f"  [{task_id:4d}] done{res}", flush=True)
    
    def progress(self, current, total, prefix=""):
        if self.verbose and total > 1:
            pct = 100 * current / total
            bar_len = 30
            filled = int(bar_len * current / total)
            bar = "█" * filled + "░" * (bar_len - filled)
            prefix = f"[{self.task_counter:4d}] " if self.task_counter else ""
            print(f"\r  {prefix}{prefix and '|' or ''}[{ '█' * int(30*current/total) + '░' * (30-int(30*current/total)) }] {current}/{total} ({pct:.0f}%)", end="", flush=True)
            if current == total:
                print()
    
    def done(self, msg=""):
        if self.verbose:
            elapsed = time.time() - self.start_time
            print(f"\n=== DONE ({elapsed:.1f}s) ===")
            if msg:
                print(f"  {msg}")


import time


def _flatten(dataset):
    u = np.concatenate([record["u"] for record in dataset])
    f = np.concatenate([record["f"] for record in dataset])
    return u, f


def _force_residual(dataset, phi):
    u, f = _flatten(dataset)
    relative = np.linalg.norm(f + u @ phi, axis=1) / np.linalg.norm(f, axis=1)
    return float(np.mean(relative))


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
    max_blocks=2,
    ess_threshold=0.5,
    force_threshold=0.3,
    directory=None,
    persist=None,
    output="DFSET.dat",
    verbose=True,
    energy0=None,
    nwork=1,
):
    """Run the complete canonical sampling pipeline.

    All DFT results are accumulated; the ensemble written to ``output`` is
    selected by the requested weighting policy and systematic resampling.
    """
    import time
    rng = np.random.default_rng(seed)
    nat = len(cryst)
    dataset = []
    used = 0
    task_counter = 0
    
    reporter = ProgressReporter(verbose=verbose)

    reporter.stage_start("Initialization", 
        f"T={temperature}K, N={len(cryst)} atoms, cutoff={cutoff}, "
        f"n_train={n_train}, n_eval={n_eval}, policy={weight_policy}")

    def evaluate_batch(u, block, energy_model=None, log_q=None):
        nonlocal used, task_counter
        n_configs = len(u)
        task_ids = np.arange(task_counter, task_counter + n_configs)
        reporter.info(f"Evaluating {n_configs} configurations (block {block})...")
        energies, forces = evaluate(cryst, u, calculator, directory=directory, 
                                    base_task_id=task_counter, verbose=verbose, nwork=nwork)
        task_counter += n_configs
        used += n_configs
        accumulate(dataset, u, forces, energies, log_q, energy_model, block=block, task_ids=task_ids)
        return energies, forces

    reporter.info(f"Work directory: {directory}")
    reporter.info(f"Output DFSET: {output}")
    reporter.info(f"Calculator: {calculator.__class__.__name__ if hasattr(calculator, '__class__') else type(calculator)}")

    # Undistorted reference energy
    if energy0 is not None:
        reporter.info(f"Using provided E₀ = {energy0:.6f} eV/cell (skipping DFT calculation)")
        used += 1  # Count as one evaluation equivalent
    else:
        reporter.block_start("E₀ reference", "Single-point calculation at equilibrium geometry")
        e0, _ = evaluate(cryst, np.zeros((1, nat, 3)), calculator, directory=directory, base_task_id=task_counter, verbose=verbose, nwork=nwork)
        energy0 = float(e0[0])
        used += 1
        task_counter += 1
        reporter.info(f"E₀ = {energy0:.6f} eV/cell")

    # Stage 1a: minimal on-site model
    reporter.stage_start("Stage 1a: On-site bootstrap", 
        f"1 config, σ={BOOTSTRAP_SIGMA:.3f}Å, ASR=off, cutoff=0.1Å")
    u_seed = rng.normal(size=(1, nat, 3)) * BOOTSTRAP_SIGMA
    u_seed -= u_seed.mean(axis=1, keepdims=True)
    log_q_seed = log_proposal_density(u_seed, temperature, BOOTSTRAP_SIGMA)
    evaluate_batch(u_seed, block=0, log_q=log_q_seed)
    phi_min, _ = fit(cryst, u_seed, dataset[-1]["f"].reshape(1, nat, 3), cutoff=0.1, asr=False)
    n_params = len(dataset[-1]["f"])
    reporter.decision(f"On-site Φ_min: {n_params} force eqs, ASR=off, dof={len(u_seed[0])*3-3}")

    # Stage 1b/1c: temperature-scaled training batch, then short-range fit
    reporter.stage_start("Stage 1b/1c: Short-range Φ", 
        f"n_train={n_train}, amp=1.5×, cutoff={cutoff}, ASR=on")
    u_train, model_train, log_q_train, _ = sample(
        phi_min, temperature, n_train, rng=rng, amplitude=1.5
    )
    evaluate_batch(u_train.reshape(-1, nat, 3), block=0, energy_model=model_train, log_q=log_q_train)
    u_all, f_all = _flatten(dataset)
    phi, fc = fit(cryst, u_all.reshape(-1, nat, 3), f_all.reshape(-1, nat, 3), cutoff=cutoff)
    reporter.decision(f"Short-range Φ: {len(np.unique(np.round(np.diag(phi), 6)))} unique FC values, "
                      f"ASR={'on' if np.allclose(phi.reshape(nat,3,nat,3).sum(axis=2),0) else 'off'}")

    # Stage 2/3: generate exactly the configurations that are DFT-evaluated
    reporter.stage_start("Stage 2/3: Production ensemble", 
        f"n_eval={n_eval}, T={temperature}K, weight_policy={weight_policy}")
    u_gen, model_gen, log_q_gen, _ = sample(phi, temperature, n_eval, rng=rng)
    evaluate_batch(u_gen.reshape(-1, nat, 3), block=1, energy_model=model_gen, log_q=log_q_gen)

    w, ess = weights(dataset, temperature, weight_policy, tau, energy0)
    residual = _force_residual(dataset, phi)
    reporter.info(f"Initial ESS={ess:.2f}/{len(dataset)}, force residual={residual:.3f}")

    # Stage 4: optional adaptive blocks
    block = 1
    while (ess < ess_threshold or residual > force_threshold) and block < max_blocks:
        if dft_budget is not None and used + n_eval > dft_budget:
            reporter.warn(f"DFT budget ({dft_budget}) reached, stopping")
            break
        reporter.block_start("Adaptive refinement", 
            f"ESS={ess:.2f}/{len(dataset)} (<{ess_threshold}), residual={residual:.3f} (> {force_threshold})")
        u_all, f_all = _flatten(dataset)
        phi, fc = fit(cryst, u_all.reshape(-1, nat, 3), f_all.reshape(-1, nat, 3), cutoff=cutoff)
        u_extra, model_extra, log_q_extra, _ = sample(phi, temperature, n_eval, rng=rng)
        evaluate_batch(u_extra.reshape(-1, nat, 3), block=block, energy_model=model_extra, log_q=log_q_extra)
        w, ess = weights(dataset, temperature, weight_policy, tau, energy0)
        residual = _force_residual(dataset, phi)
        reporter.info(f"After block {block}: ESS={ess:.2f}/{len(dataset)}, residual={residual:.3f}")
        block += 1

    # Stage 5: systematic resampling
    reporter.stage_start("Stage 5: Ensemble selection", f"policy={weight_policy}")
    multiplicities = systematic_resample(w, len(w) if n_out is None else n_out, rng=rng)
    reporter.info(f"Selected {multiplicities.sum()} configurations from {len(w)} candidates")

    u_ens = np.concatenate([record["u"] for record in dataset])
    f_ens = np.concatenate([record["f"] for record in dataset])
    e_ens = np.concatenate([record["energy"] for record in dataset])
    log_q_ens = np.concatenate([record["log_q"] for record in dataset])
    energy_model_ens = np.concatenate([record["energy_model"] for record in dataset])
    block_ens = np.concatenate([np.full(len(record["u"]), record["block"]) for record in dataset])
    task_ids_ens = np.concatenate([record.get("task_ids", np.arange(len(record["u"]))) for record in dataset])
    selected = np.repeat(np.arange(len(u_ens)), multiplicities)
    
    # Save reweighted DFSET (with multiplicities) - main output
    output_path = Path(output)
    with open(output, "w") as handle:
        handle.close()
    # Include work directory in comment for traceability
    workdir_str = str(directory) if directory else "unknown"
    for number, index in enumerate(selected):
        write_dfset(
            output,
            (
                number,
                int(task_ids_ens[index]),
                u_ens[index].reshape(nat, 3),
                f_ens[index].reshape(nat, 3),
                (e_ens[index] - energy0) / nat,
            ),
            comment=f"workdir: {workdir_str}",
        )
    reporter.info(f"Reweighted DFSET saved: {output} ({len(selected)} entries)")

    # Save raw DFSET (all unique samples, each once) - for post-processing
    raw_output = output_path.with_stem(output_path.stem + "_raw")
    with open(raw_output, "w") as handle:
        handle.close()
    for number, index in enumerate(range(len(u_ens))):
        write_dfset(
            raw_output,
            (
                number,
                int(task_ids_ens[index]),
                u_ens[index].reshape(nat, 3),
                f_ens[index].reshape(nat, 3),
                (e_ens[index] - energy0) / nat,
            ),
            comment=f"workdir: {workdir_str}",
        )
    reporter.info(f"Raw DFSET saved: {raw_output} ({len(u_ens)} unique entries)")

    # Save model checkpoint for resuming calculations
    checkpoint_output = output_path.with_suffix(".npz")
    np.savez_compressed(
        checkpoint_output,
        phi=phi,
        fc=fc,
        temperature=temperature,
        cutoff=cutoff,
        nat=nat,
        weight_policy=weight_policy,
        tau=tau,
        energy0=energy0,
        dataset_u=u_ens,
        dataset_f=f_ens,
        dataset_e=e_ens,
        dataset_log_q=log_q_ens,
        dataset_energy_model=energy_model_ens,
        dataset_block=block_ens,
        dataset_task_ids=task_ids_ens,
        seed=seed,
        n_train=n_train,
        n_eval=n_eval,
        ess_threshold=ess_threshold,
        force_threshold=force_threshold,
        max_blocks=max_blocks,
        dft_budget=dft_budget,
        task_counter=task_counter,
    )
    reporter.info(f"Model checkpoint saved: {checkpoint_output}")

    reporter.done(
        f"Total DFT evaluations: {task_counter}, "
        f"output: {output}, "
        f"final ESS={ess:.2f}, force residual={residual:.3f}"
    )

    return {
        "phi": phi,
        "force_constants": fc,
        "dataset": dataset,
        "weights": w,
        "ess": ess,
        "force_residual": residual,
        "multiplicities": multiplicities,
        "energy0": energy0,
        "evaluations": task_counter,
        "output": str(output),
        "raw_output": str(raw_output),
        "checkpoint_output": str(checkpoint_output),
    }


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
    persist=None,
    output=None,
    verbose=True,
    nwork=1,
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
        New evaluation batch size (overrides checkpoint).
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
        New max blocks (overrides checkpoint).
    ess_threshold : float, optional
        New ESS threshold (overrides checkpoint).
    force_threshold : float, optional
        New force threshold (overrides checkpoint).
    directory : str or Path, optional
        Work directory for DFT calculations (overrides checkpoint).
    persist : str, optional
        Persist file path (overrides checkpoint).
    output : str or Path, optional
        Output DFSET path (overrides checkpoint).
    verbose : bool
        Enable progress reporting.

    Returns
    -------
    dict
        Same as :func:`run`.
    """
    import numpy as np
    from pathlib import Path

    output = str(output or "DFSET.dat")
    reporter = ProgressReporter(verbose=verbose)

    data = np.load(checkpoint_path, allow_pickle=True)

    # Load checkpoint data
    phi = data["phi"]
    fc = data["fc"]
    temperature = float(data["temperature"])
    cutoff = float(data["cutoff"])
    nat = int(data["nat"])
    weight_policy = weight_policy or str(data["weight_policy"])
    tau = float(data["tau"]) if tau is None else tau
    energy0 = float(data["energy0"])
    if seed is None:
        saved_seed = data["seed"]
        saved_seed = saved_seed.item() if isinstance(saved_seed, np.ndarray) and saved_seed.ndim == 0 else saved_seed
        seed = int(saved_seed) if saved_seed is not None else None
    n_train = int(data["n_train"])
    n_eval = int(data["n_eval"]) if n_eval is None else n_eval
    ess_threshold = float(data["ess_threshold"]) if ess_threshold is None else ess_threshold
    force_threshold = float(data["force_threshold"]) if force_threshold is None else force_threshold
    max_blocks = int(data["max_blocks"]) if max_blocks is None else max_blocks
    if dft_budget is None:
        saved = data["dft_budget"].item() if data["dft_budget"].shape == () else data["dft_budget"]
        dft_budget = int(saved) if saved is not None else None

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

    # Compute current state
    if cryst is None:
        raise ValueError(
            "cryst (structure) is required to resume; the checkpoint stores "
            "only `nat`, not cell/positions/elements. Pass cryst=... "
            "(CLI supplies it from FNAME)."
        )
    rng = np.random.default_rng(seed)
    used = len(u_ens)
    task_counter = int(data["task_counter"]) if "task_counter" in data.files else (int(np.max(block_ens)) + 1 if len(block_ens) > 0 else 0)

    def evaluate_batch(u, block, energy_model=None, log_q=None):
        nonlocal used, task_counter
        n_configs = len(u)
        task_ids = np.arange(task_counter, task_counter + n_configs)
        energies, forces = evaluate(cryst, u, calculator, directory=directory,
                                    base_task_id=task_counter, verbose=verbose, nwork=nwork)
        task_counter += n_configs
        used += n_configs
        accumulate(dataset, u, forces, energies, log_q, energy_model, block=block, task_ids=task_ids)
        return energies, forces

    # Recompute weights and state
    from hecss.reweight import weights
    w, ess = weights(
        [{"energy": e, "energy_model": em, "log_q": lq, "block": b}
         for e, em, lq, b in zip(e_ens, energy_model_ens, log_q_ens, block_ens)],
        temperature=np.array([temperature]),
        policy=weight_policy,
        tau=tau,
        energy0=energy0,
    )
    residual = _force_residual(dataset, phi)

    # Continue Stage 4: Adaptive refinement (same as run() but starting from Stage 4)
    block = int(np.max(block_ens)) + 1 if len(block_ens) > 0 else 0
    while (ess < ess_threshold or residual > force_threshold) and block < max_blocks:
        if dft_budget is not None and used + n_eval > dft_budget:
            reporter.warn(f"DFT budget ({dft_budget}) reached, stopping")
            break
        reporter.block_start("Adaptive refinement (resumed)", 
            f"ESS={ess:.2f}/{len(dataset)} (<{ess_threshold}), residual={residual:.3f} (> {force_threshold})")
        u_all, f_all = _flatten(dataset)
        phi, fc = fit(cryst, u_all.reshape(-1, nat, 3), f_all.reshape(-1, nat, 3), cutoff=cutoff)
        u_extra, model_extra, log_q_extra, _ = sample(phi, temperature, n_eval, rng=rng)
        evaluate_batch(u_extra.reshape(-1, nat, 3), block=block, energy_model=model_extra, log_q=log_q_extra)
        w, ess = weights(dataset, temperature, weight_policy, tau, energy0)
        residual = _force_residual(dataset, phi)
        reporter.info(f"After block {block + 1}: ESS={ess:.2f}/{len(dataset)}, residual={residual:.3f}")
        block += 1

    # Stage 5: systematic resampling
    reporter.stage_start("Stage 5: Ensemble selection", f"policy={weight_policy}")
    multiplicities = systematic_resample(w, len(w) if n_out is None else n_out, rng=rng)
    reporter.info(f"Selected {multiplicities.sum()} configurations from {len(w)} candidates")

    u_ens = np.concatenate([record["u"] for record in dataset])
    f_ens = np.concatenate([record["f"] for record in dataset])
    e_ens = np.concatenate([record["energy"] for record in dataset])
    log_q_ens = np.concatenate([record["log_q"] for record in dataset])
    energy_model_ens = np.concatenate([record["energy_model"] for record in dataset])
    block_ens = np.concatenate([np.full(len(record["u"]), record["block"]) for record in dataset])
    task_ids_ens = np.concatenate([record.get("task_ids", np.arange(len(record["u"]))) for record in dataset])
    selected = np.repeat(np.arange(len(u_ens)), multiplicities)

    # Save reweighted DFSET (with multiplicities) - main output
    output_path = Path(output)
    with open(output, "w") as handle:
        handle.close()
    for number, index in enumerate(selected):
        write_dfset(
            output,
            (
                number,
                int(task_ids_ens[index]),
                u_ens[index].reshape(nat, 3),
                f_ens[index].reshape(nat, 3),
                (e_ens[index] - energy0) / nat,
            ),
            comment=f"workdir: {directory or 'unknown'} (resumed)",
        )
    reporter.info(f"Reweighted DFSET saved: {output} ({len(selected)} entries)")

    # Save raw DFSET (all unique samples, each once) - for post-processing
    raw_output = output_path.with_stem(output_path.stem + "_raw")
    with open(raw_output, "w") as handle:
        handle.close()
    for number, index in enumerate(range(len(u_ens))):
        write_dfset(
            raw_output,
            (
                number,
                int(task_ids_ens[index]),
                u_ens[index].reshape(nat, 3),
                f_ens[index].reshape(nat, 3),
                (e_ens[index] - energy0) / nat,
            ),
            comment=f"workdir: {directory or 'unknown'} (resumed)",
        )
    reporter.info(f"Raw DFSET saved: {raw_output} ({len(u_ens)} unique entries)")

    # Save model checkpoint for resuming calculations
    checkpoint_output = output_path.with_suffix(".npz")
    np.savez_compressed(
        checkpoint_output,
        phi=phi,
        fc=fc,
        temperature=temperature,
        cutoff=cutoff,
        nat=nat,
        weight_policy=weight_policy,
        tau=tau,
        energy0=energy0,
        dataset_u=u_ens,
        dataset_f=f_ens,
        dataset_e=e_ens,
        dataset_log_q=log_q_ens,
        dataset_energy_model=energy_model_ens,
        dataset_block=block_ens,
        dataset_task_ids=task_ids_ens,
        seed=seed,
        n_train=n_train,
        n_eval=n_eval,
        ess_threshold=ess_threshold,
        force_threshold=force_threshold,
        max_blocks=max_blocks,
        dft_budget=dft_budget,
        task_counter=task_counter,
    )
    reporter.info(f"Model checkpoint saved: {checkpoint_output}")

    reporter.done(
        f"Total DFT evaluations: {task_counter}, "
        f"output: {output}, "
        f"final ESS={ess:.2f}, force residual={residual:.3f} (resumed)"
    )

    return {
        "phi": phi,
        "force_constants": fc,
        "dataset": dataset,
        "weights": w,
        "ess": ess,
        "force_residual": residual,
        "multiplicities": multiplicities,
        "energy0": energy0,
        "evaluations": task_counter,
        "output": str(output),
        "raw_output": str(raw_output),
        "checkpoint_output": str(checkpoint_output),
        "resumed": True,
    }

