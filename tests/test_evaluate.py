"""Tests for the batch evaluator."""

import numpy as np
from ase.build import bulk
from ase.calculators.calculator import Calculator, all_changes

from hecss.evaluate import evaluate


class RecordingCalculator(Calculator):
    implemented_properties = ["energy", "forces"]
    seen = []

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
