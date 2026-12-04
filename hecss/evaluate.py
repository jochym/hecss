"""Independent batch evaluation of displaced configurations."""

from concurrent.futures import ThreadPoolExecutor, as_completed

import ase
import numpy as np

from hecss.util import write_dfset

__all__ = ["evaluate"]


def _fresh_calculator(calculator):
    if callable(calculator):
        return calculator()
    try:
        # Preserve VASP command which may not survive asdict/fromdict roundtrip
        command = getattr(calculator, 'command', None)
        fresh = calculator.__class__()
        fresh.fromdict(calculator.asdict())
        if command is not None:
            fresh.command = command
        return fresh
    except (AttributeError, TypeError, NotImplementedError):
        return calculator


def _run_one(cryst, calculator, index, displacement, directory):
    atoms = ase.Atoms(
        cryst.get_atomic_numbers(),
        cell=cryst.get_cell(),
        scaled_positions=cryst.get_scaled_positions(),
        pbc=True,
        calculator=_fresh_calculator(calculator),
    )
    atoms.set_positions(cryst.get_positions() + displacement)
    if directory is not None:
        try:
            atoms.calc.set(directory=f"{directory}/{index:04d}")
        except AttributeError:
            pass
    return index, atoms.get_potential_energy(), atoms.get_forces()


def evaluate(cryst, displacements, calculator, directory=None, nwork=1, persist=None):
    """Evaluate a batch of displacements, returning total energies and forces.

    Every configuration is independent. Results are written to ``persist`` as
    they arrive, so a failed batch does not lose the completed calculations.
    """
    displacements = np.asarray(displacements)
    energies = np.zeros(len(displacements))
    forces = np.zeros((len(displacements), len(cryst), 3))

    def record(index, energy, force):
        energies[index] = energy
        forces[index] = force
        if persist is not None:
            write_dfset(
                persist,
                (index, index, displacements[index], force, energy),
            )

    if nwork is None or nwork <= 1:
        for index, displacement in enumerate(displacements):
            record(*_run_one(cryst, calculator, index, displacement, directory))
        return energies, forces

    with ThreadPoolExecutor(max_workers=nwork) as pool:
        futures = [
            pool.submit(_run_one, cryst, calculator, index, displacement, directory)
            for index, displacement in enumerate(displacements)
        ]
        for future in as_completed(futures):
            record(*future.result())
    return energies, forces
