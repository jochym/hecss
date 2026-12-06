"""Independent batch evaluation of displaced configurations."""

from concurrent.futures import ThreadPoolExecutor, as_completed

import ase
import numpy as np

__all__ = ["evaluate"]


def _fresh_calculator(calculator):
    if callable(calculator):
        return calculator()
    # Proven legacy (master) recipe for parallel-safe cloning.
    # `directory` is NOT restored; _run_one sets a unique per-task directory.
    # `command` does not survive asdict/fromdict and must be restored.
    command = getattr(calculator, 'command', None)
    try:
        fresh = calculator.__class__()
        fresh.fromdict(calculator.asdict())
    except (AttributeError, TypeError, NotImplementedError):
        # Never fall back to the shared original object: it is not
        # thread-safe when nwork > 1. Return an independent copy instead.
        import copy
        fresh = copy.deepcopy(calculator)
    if command is not None:
        try:
            fresh.set(command=command)
        except AttributeError:
            fresh.command = command
    return fresh


def _run_one(cryst, calculator, index, displacement, directory, task_id=None):
    import os
    atoms = ase.Atoms(
        cryst.get_atomic_numbers(),
        cell=cryst.get_cell(),
        scaled_positions=cryst.get_scaled_positions(),
        pbc=True,
        calculator=_fresh_calculator(calculator),
    )
    atoms.set_positions(cryst.get_positions() + displacement)
    if directory is not None:
        # Use task_id if provided for unique directory, otherwise fall back to index
        task_dir = f"{directory}/{task_id:04d}" if task_id is not None else f"{directory}/{index:04d}"
        os.makedirs(task_dir, exist_ok=True)
        try:
            atoms.calc.set(directory=task_dir)
        except AttributeError as exc:
            raise ValueError(
                "Calculator does not support per-task directories; "
                "pass directory=None to evaluate() instead"
            ) from exc
    return index, atoms.get_potential_energy(), atoms.get_forces()


def evaluate(cryst, displacements, calculator, directory=None, nwork=1,
             base_task_id=0, verbose=True):
    """Evaluate a batch of displacements, returning total energies and forces.

    Every configuration is independent.

    Parameters
    ----------
    base_task_id : int
        Starting task ID for unique directory names (e.g., 0, 10, 20...)
    verbose : bool
        If True, print progress information
    """
    displacements = np.asarray(displacements)
    n_configs = len(displacements)
    energies = np.zeros(n_configs)
    forces = np.zeros((n_configs, len(cryst), 3))

    def record(index, energy, force):
        energies[index] = energy
        forces[index] = force

    if verbose:
        print(f"  Evaluating {n_configs} configurations...")

    if nwork is None or nwork <= 1:
        for index, displacement in enumerate(displacements):
            if verbose:
                print(f"  [{base_task_id + index + 1}/{base_task_id + n_configs}] Running...", end="\r")
            record(*_run_one(cryst, calculator, index, displacement, directory, task_id=base_task_id + index))
        if verbose:
            print(f"  Completed {n_configs} configurations.")
        return energies, forces

    with ThreadPoolExecutor(max_workers=nwork) as pool:
        futures = [
            pool.submit(_run_one, cryst, calculator, index, displacement, directory, base_task_id + index)
            for index, displacement in enumerate(displacements)
        ]
        completed = 0
        for future in as_completed(futures):
            record(*future.result())
            completed += 1
            if verbose:
                print(f"  [{completed}/{n_configs}] Completed...", end="\r")
        if verbose:
            print(f"  Completed {n_configs} configurations.")
    return energies, forces