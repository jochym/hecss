"""Independent batch evaluation of displaced configurations."""

from concurrent.futures import ThreadPoolExecutor, as_completed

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
    # Copy the input so per-atom data (e.g. initial magnetic moments) survives.
    atoms = cryst.copy()
    atoms.calc = _fresh_calculator(calculator)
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
    energy = atoms.get_potential_energy()
    forces = atoms.get_forces()
    if getattr(atoms.calc, "converged", None) is False:
        raise RuntimeError("calculator reported an unconverged result")
    if not np.isfinite(energy) or not np.all(np.isfinite(forces)):
        raise RuntimeError("calculator returned a non-finite energy or forces")
    return index, energy, forces

def _attempt(cryst, calculator, index, displacement, directory, task_id):
    """Run one configuration, returning either its result or its exception."""
    try:
        return *_run_one(cryst, calculator, index, displacement, directory, task_id), None
    except Exception as exc:  # noqa: BLE001 - any calculator failure is a batch failure
        return index, None, None, exc


def evaluate(cryst, displacements, calculator, directory=None, nwork=1,
             base_task_id=0, verbose=True, on_result=None, on_failure=None,
             return_failures=False):
    """Evaluate a batch of displacements, returning total energies and forces.

    Every configuration is independent. A failing configuration does not stop
    the rest of the batch: its exception is collected, successful results are
    recorded, and ``on_result(index, energy, forces)`` is called for each
    success as soon as it completes.

    Parameters
    ----------
    base_task_id : int
        Starting task ID for unique directory names (e.g., 0, 10, 20...)
    verbose : bool
        If True, print progress information
    on_result : callable, optional
        Called in the main thread as ``on_result(index, energy, forces)`` for
        every successful configuration.
    on_failure : callable, optional
        Called in the main thread as ``on_failure(index, exception)`` for every
        failed configuration, including results drained after an interrupt.
    return_failures : bool
        If True, return ``(energies, forces, failures)`` where ``failures`` is
        a list of ``(index, exception)`` sorted by index. If False, raise the
        first failure (by index) after the batch finishes.
    """
    displacements = np.asarray(displacements)
    n_configs = len(displacements)
    energies = np.zeros(n_configs)
    forces = np.zeros((n_configs, len(cryst), 3))
    failures = []

    if directory is None and (nwork or 1) > 1:
        probe = _fresh_calculator(calculator)
        # ASE's file-based calculators implement asdict; EMT and Tersoff do not.
        if hasattr(probe, "asdict"):
            raise ValueError(
                "nwork > 1 requires directory=... for file-based calculators "
                f"such as {type(probe).__name__}; concurrent tasks would share "
                "one working directory"
            )

    def record(index, energy, force):
        energies[index] = energy
        forces[index] = force
        if on_result is not None:
            on_result(index, energy, force)

    if verbose:
        print(f"  Evaluating {n_configs} configurations...")

    if nwork is None or nwork <= 1:
        for index, displacement in enumerate(displacements):
            if verbose:
                print(f"  [{base_task_id + index + 1}/{base_task_id + n_configs}] Running...", end="\r")
            result_index, energy, force, exc = _attempt(
                cryst, calculator, index, displacement, directory,
                base_task_id + index,
            )
            if exc is not None:
                failures.append((result_index, exc))
                if on_failure is not None:
                    on_failure(result_index, exc)
            else:
                record(result_index, energy, force)
        if verbose:
            print(f"  Completed {n_configs} configurations.")
    else:
        pool = ThreadPoolExecutor(max_workers=nwork)
        futures = [
            pool.submit(
                _attempt, cryst, calculator, index, displacement,
                directory, base_task_id + index,
            )
            for index, displacement in enumerate(displacements)
        ]
        recorded = set()
        handled = set()
        try:
            for completed, future in enumerate(as_completed(futures), start=1):
                handled.add(future)
                result_index, energy, force, exc = future.result()
                if exc is not None:
                    failures.append((result_index, exc))
                    if on_failure is not None:
                        on_failure(result_index, exc)
                else:
                    recorded.add(result_index)
                    record(result_index, energy, force)
                if verbose:
                    print(f"  [{completed}/{n_configs}] Completed...", end="\r")
        except BaseException:
            # The executor context would wait for running tasks without
            # persisting their results; cancel queued ones and drain the rest.
            for future in futures:
                future.cancel()
            pool.shutdown(wait=True)
            for future in futures:
                if future in handled or future.cancelled() or not future.done():
                    continue
                handled.add(future)
                result_index, energy, force, exc = future.result()
                if exc is None and result_index not in recorded:
                    record(result_index, energy, force)
                elif exc is not None:
                    failures.append((result_index, exc))
                    if on_failure is not None:
                        on_failure(result_index, exc)
            raise
        else:
            pool.shutdown(wait=True)
        if verbose:
            print(f"  Completed {n_configs} configurations.")

    failures.sort(key=lambda item: item[0])
    if failures and not return_failures:
        raise failures[0][1]
    if return_failures:
        return energies, forces, failures
    return energies, forces
