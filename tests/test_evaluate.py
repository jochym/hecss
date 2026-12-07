"""Tests for the batch evaluator."""

from typing import ClassVar

import numpy as np
import pytest
from ase.build import bulk
from ase.calculators.calculator import Calculator, all_changes

from hecss.evaluate import evaluate


class RecordingCalculator(Calculator):
    implemented_properties: ClassVar[list[str]] = ["energy", "forces"]
    seen: ClassVar[list] = []

    def calculate(self, atoms=None, properties=None, system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        type(self).seen.append(atoms.get_initial_magnetic_moments().copy())
        self.results = {"energy": 0.0, "forces": np.zeros((len(atoms), 3))}


def test_evaluation_preserves_initial_magnetic_moments():
    cryst = bulk("Cu", "fcc", a=3.6)
    cryst.set_initial_magnetic_moments(np.arange(len(cryst), dtype=float) + 1.0)
    RecordingCalculator.seen = []
    evaluate(cryst, np.zeros((1, len(cryst), 3)), RecordingCalculator())
    assert np.allclose(RecordingCalculator.seen[0],
                       cryst.get_initial_magnetic_moments())


def test_parallel_file_calculator_requires_directory(monkeypatch):
    from hecss import evaluate as module

    class FileCalculator:
        def asdict(self):
            return {}

    monkeypatch.setattr(module, "_fresh_calculator", lambda calc: FileCalculator())
    cryst = bulk("Cu", "fcc", a=3.6)
    with pytest.raises(ValueError, match="nwork > 1 requires directory"):
        module.evaluate(cryst, np.zeros((2, len(cryst), 3)), object(), nwork=2)


class UnconvergedCalculator(Calculator):
    implemented_properties: ClassVar[list[str]] = ["energy", "forces"]

    def calculate(self, atoms=None, properties=None, system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.results = {"energy": 0.0, "forces": np.zeros((len(atoms), 3))}
        self.converged = False


def test_unconverged_result_is_reported_as_failure():
    cryst = bulk("Cu", "fcc", a=3.6)
    _, _, failures = evaluate(cryst, np.zeros((1, len(cryst), 3)),
                              UnconvergedCalculator(), return_failures=True)
    assert len(failures) == 1
    assert "unconverged" in str(failures[0][1])


class NonFiniteCalculator(Calculator):
    implemented_properties: ClassVar[list[str]] = ["energy", "forces"]

    def calculate(self, atoms=None, properties=None, system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.results = {"energy": float("nan"),
                        "forces": np.zeros((len(atoms), 3))}


def test_non_finite_result_is_reported_as_failure():
    cryst = bulk("Cu", "fcc", a=3.6)
    _, _, failures = evaluate(cryst, np.zeros((1, len(cryst), 3)),
                              NonFiniteCalculator(), return_failures=True)
    assert len(failures) == 1
    assert "non-finite" in str(failures[0][1])


def test_interrupt_drains_finished_results(monkeypatch):
    from concurrent.futures import wait

    from hecss import evaluate as module

    def interrupted(futures, **kwargs):
        wait(futures)
        raise KeyboardInterrupt

    monkeypatch.setattr(module, "as_completed", interrupted)
    cryst = bulk("Cu", "fcc", a=3.6)
    seen = []
    with pytest.raises(KeyboardInterrupt):
        evaluate(cryst, np.zeros((2, len(cryst), 3)), RecordingCalculator(),
                 nwork=2,
                 on_result=lambda index, energy, forces: seen.append(index))
    assert sorted(seen) == [0, 1]
