"""Accumulation, importance weights and systematic resampling."""

import warnings

import ase.units as un
import numpy as np

__all__ = ["accumulate", "weights", "systematic_resample"]

POLICIES = ("canonical", "coverage", "canonical-last")


def accumulate(dataset, u, f, energy, log_q, energy_model=None, block=0, task_ids=None):
    """Append one DFT batch to the accumulating dataset.

    Every result is kept; no configuration is ever discarded.
    """
    batch = np.asarray(u).reshape(len(u), -1)
    forces = np.asarray(f).reshape(len(f), -1)
    n = len(batch)
    if energy_model is None:
        energy_model_arr = np.full(n, np.nan, dtype=float)
    else:
        energy_model_arr = np.asarray(energy_model, dtype=float)
        if energy_model_arr.ndim == 0:
            energy_model_arr = np.full(n, energy_model_arr, dtype=float)
        elif energy_model_arr.shape != (n,):
            energy_model_arr = np.broadcast_to(energy_model_arr, n)
    energy_arr = np.asarray(energy, dtype=float)
    if energy_arr.ndim == 0:
        energy_arr = np.full(n, energy_arr)
    log_q_arr = np.asarray(log_q, dtype=float)
    if log_q_arr.ndim == 0:
        log_q_arr = np.full(n, log_q_arr)
    record = {
        "u": batch,
        "f": forces,
        "energy": energy_arr,
        "log_q": log_q_arr,
        "energy_model": energy_model_arr,
        "block": block,
    }
    if task_ids is not None:
        record["task_ids"] = np.asarray(task_ids, dtype=int)
    dataset.append(record)
    return dataset


def weights(dataset, temperature, policy="canonical", tau=1.0, energy0=0.0):
    """Return normalized weights and ESS for the selected ensemble policy.

    Energies in the dataset are total cell energies; ``energy0`` is the DFT
    energy of the undistorted cell. The ``canonical`` policy uses each
    configuration's own proposal density, so all accumulated DFT results can
    be combined exactly.
    """
    if policy not in POLICIES:
        raise ValueError(f"Unknown weight policy {policy!r}; choose from {POLICIES}")
    if not np.isfinite(tau) or tau <= 0:
        raise ValueError(f"tau must be finite and positive, got {tau}")
    active = None
    if policy == "canonical-last" and dataset:
        last = max(record["block"] for record in dataset)
        active = [record["block"] == last for record in dataset]
    kT = temperature * un.kB
    log_weights = []
    for index, record in enumerate(dataset):
        delta = record["energy"] - energy0
        if active is not None and not active[index]:
            log_weights.append(np.full(np.shape(-delta / kT), -np.inf))
            continue
        if policy in ("canonical", "canonical-last"):
            log_weights.append(np.array(-delta / kT - record["log_q"]))
        else:
            model = np.asarray(record["energy_model"], dtype=float)
            if np.all(np.isfinite(model)):
                exponent = -(delta - model) / (kT * tau)
            else:
                warnings.warn(
                    "Records without a model energy (bootstrap batch) get unit "
                    "weight under this policy.",
                    RuntimeWarning,
                    stacklevel=2,
                )
                exponent = np.zeros_like(delta)
            log_weights.append(np.array(exponent))
    log_weights = np.concatenate(log_weights) if log_weights else np.zeros(0)
    w = np.exp(log_weights - np.max(log_weights)) if len(log_weights) else np.zeros(0)
    if len(w) and np.isfinite(w.sum()) and w.sum() > 0:
        w /= w.mean()
    ess = w.sum() ** 2 / np.sum(w**2) if len(w) and np.sum(w**2) > 0 else 0.0
    return w, ess


def systematic_resample(w, count, rng=None):
    """Integer multiplicities summing exactly to ``count``."""
    rng = np.random.default_rng() if rng is None else rng
    w = np.asarray(w, dtype=float)
    if count < 0:
        raise ValueError("count must be non-negative")
    if len(w) == 0:
        return np.zeros(0, dtype=int)
    if count == 0:
        return np.zeros(len(w), dtype=int)
    cdf = np.cumsum(w)
    if not np.isfinite(cdf[-1]) or cdf[-1] <= 0:
        warnings.warn("Weights are invalid; falling back to uniform resampling.",
                      RuntimeWarning, stacklevel=2)
        cdf = np.arange(1, len(w) + 1, dtype=float) / len(w)
    else:
        cdf /= cdf[-1]
    positions = (np.arange(count) + rng.random()) / count
    indices = np.searchsorted(cdf, positions)
    return np.bincount(indices, minlength=len(w))
