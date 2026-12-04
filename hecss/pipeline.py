"""Fit -> generate -> reweight orchestration for canonical sampling."""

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
):
    """Run the complete canonical sampling pipeline.

    All DFT results are accumulated; the ensemble written to ``output`` is
    selected by the requested weighting policy and systematic resampling.
    """
    rng = np.random.default_rng(seed)
    nat = len(cryst)
    dataset = []
    used = 0
    task_counter = 0

    def evaluate_batch(u, block, energy_model=None, log_q=None):
        nonlocal used, task_counter
        n_configs = len(u)
        energies, forces = evaluate(cryst, u, calculator, directory=directory, 
                                    base_task_id=task_counter, verbose=verbose)
        task_counter += n_configs
        used += n_configs
        accumulate(dataset, u, forces, energies, log_q, energy_model, block=block)
        return energies, forces

    # Undistorted reference energy. It is not part of the ensemble because it
    # has no Gaussian proposal, but it is still evaluated and persisted.
    e0, _ = evaluate(cryst, np.zeros((1, nat, 3)), calculator, directory=directory, base_task_id=task_counter, verbose=verbose)
    energy0 = float(e0[0])
    used += 1
    task_counter += 1

    # Stage 1a: minimal on-site model from one small fixed-width configuration.
    u_seed = rng.normal(size=(1, nat, 3)) * BOOTSTRAP_SIGMA
    u_seed -= u_seed.mean(axis=1, keepdims=True)
    log_q_seed = log_proposal_density(u_seed, temperature, BOOTSTRAP_SIGMA)
    evaluate_batch(u_seed, block=0, log_q=log_q_seed)
    phi_min, _ = fit(cryst, u_seed, dataset[-1]["f"].reshape(1, nat, 3), cutoff=0.1, asr=False)

    # Stage 1b/1c: temperature-scaled training batch, then short-range fit.
    u_train, model_train, log_q_train, _ = sample(
        phi_min, temperature, n_train, rng=rng, amplitude=1.5
    )
    evaluate_batch(u_train.reshape(-1, nat, 3), block=0, energy_model=model_train, log_q=log_q_train)
    u_all, f_all = _flatten(dataset)
    phi, fc = fit(cryst, u_all.reshape(-1, nat, 3), f_all.reshape(-1, nat, 3), cutoff=cutoff)

    # Stage 2/3: generate exactly the configurations that are DFT-evaluated.
    block = 1
    u_gen, model_gen, log_q_gen, _ = sample(phi, temperature, n_eval, rng=rng)
    evaluate_batch(u_gen.reshape(-1, nat, 3), block=block, energy_model=model_gen, log_q=log_q_gen)

    w, ess = weights(dataset, temperature, weight_policy, tau, energy0)
    residual = _force_residual(dataset, phi)

    # Stage 4: optional adaptive blocks; no DFT result is ever discarded.
    while (ess < ess_threshold or residual > force_threshold) and block < max_blocks:
        if dft_budget is not None and used + n_eval > dft_budget:
            break
        u_all, f_all = _flatten(dataset)
        phi, fc = fit(cryst, u_all.reshape(-1, nat, 3), f_all.reshape(-1, nat, 3), cutoff=cutoff)
        block += 1
        u_extra, model_extra, log_q_extra, _ = sample(phi, temperature, n_eval, rng=rng)
        evaluate_batch(u_extra.reshape(-1, nat, 3), block=block, energy_model=model_extra, log_q=log_q_extra)
        w, ess = weights(dataset, temperature, weight_policy, tau, energy0)
        residual = _force_residual(dataset, phi)

    # Stage 5: systematic resampling of the selected ensemble.
    multiplicities = systematic_resample(w, len(w) if n_out is None else n_out, rng=rng)
    u_ens = np.concatenate([record["u"] for record in dataset])
    f_ens = np.concatenate([record["f"] for record in dataset])
    e_ens = np.concatenate([record["energy"] for record in dataset])
    selected = np.repeat(np.arange(len(u_ens)), multiplicities)
    with open(output, "w") as handle:
        handle.close()
    for number, index in enumerate(selected):
        write_dfset(
            output,
            (
                number,
                int(index),
                u_ens[index].reshape(nat, 3),
                f_ens[index].reshape(nat, 3),
                e_ens[index] / nat,
            ),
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
        "evaluations": used,
        "output": output,
    }
