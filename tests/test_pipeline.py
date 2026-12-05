"""Milestone 4 test: end-to-end canonical pipeline with a synthetic DFT stand-in."""

import ase
import ase.io
import numpy as np
import pytest
from ase.calculators.calculator import Calculator, all_changes

from hecss.alm import fit
from hecss.pipeline import _force_residual, run
from hecss.util import get_dfset_len, load_dfset

EXAMPLE = "example/VASP_3C-SiC_calculated/2x2x2"


class HarmonicCalculator(Calculator):
    """Deterministic stand-in for DFT: exact harmonic forces and energies."""

    implemented_properties = ["energy", "forces"]

    def __init__(self, phi, reference):
        super().__init__()
        self.phi = phi
        self.reference = reference.copy()

    def calculate(self, atoms=None, properties=None, system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        displacement = (self.atoms.positions - self.reference).reshape(-1)
        nat = len(self.atoms)
        self.results = {
            "energy": 0.5 * float(displacement @ self.phi @ displacement),
            "forces": -(displacement @ self.phi).reshape(nat, 3),
        }


def test_star_import_exposes_resume_from_checkpoint():
    namespace = {}
    exec("from hecss.pipeline import *", namespace)  # noqa: S102
    assert "run" in namespace
    assert "resume_from_checkpoint" in namespace


def test_force_residual_is_finite_with_zero_forces():
    dataset = [{"u": np.zeros((1, 3)), "f": np.zeros((1, 3))}]
    assert _force_residual(dataset, np.zeros((3, 3))) == 0.0


def test_run_default_max_blocks_matches_cli_and_docs():
    import inspect
    from pathlib import Path

    from hecss.cli import hecss_canonical

    cli_default = next(p.default for p in hecss_canonical.params if p.name == "max_blocks")
    effective_cli_default = 10 if cli_default is None else cli_default
    assert inspect.signature(run).parameters["max_blocks"].default == effective_cli_default
    assert "max_blocks=10" in Path("docs/tutorials/canonical-sampler.md").read_text()


def test_end_to_end_pipeline(tmp_path):
    cryst = ase.io.read(f"{EXAMPLE}/sc/CONTCAR")
    from hecss.util import load_dfset

    configs = load_dfset(f"{EXAMPLE}/T_300K/DFSET.dat")
    u = np.stack([c[2] for c in configs])
    f = np.stack([c[3] for c in configs])
    phi, _ = fit(cryst, u, f)
    calculator = lambda: HarmonicCalculator(phi, cryst.get_positions())

    output = tmp_path / "DFSET.dat"
    result = run(
        cryst,
        calculator,
        300.0,
        cutoff=3.0,
        n_train=2,
        n_eval=10,
        n_out=12,
        seed=1,
        weight_policy="canonical",
        max_blocks=1,
        output=str(output),
    )
    assert get_dfset_len(str(output)) == 12
    assert len(load_dfset(str(output))) == 12
    assert sum(result["multiplicities"]) == 12
    assert result["ess"] > 1.0
    assert result["evaluations"] == 1 + 1 + 2 + 10
    assert np.all(np.isfinite(result["weights"]))


@pytest.fixture(scope="module")
def resume_case(tmp_path_factory):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    path = tmp_path_factory.mktemp("resume")
    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    result = run(cryst, EMT, 300.0, cutoff=3.0, n_train=1, n_eval=2, n_out=2,
                 seed=1, dft_budget=12, max_blocks=1, output=str(path / 'D.dat'), verbose=False)
    return cryst, EMT, result, result['checkpoint_output'], path


def test_ess_display_uses_sample_count_not_batch_count(capsys, tmp_path):
    import re

    from ase.build import bulk
    from ase.calculators.emt import EMT

    cryst = bulk("Cu", "fcc", a=3.6, cubic=True).repeat((2, 2, 2))
    result = run(cryst, EMT, 300.0, cutoff=3.0, n_train=1, n_eval=2,
                 max_blocks=0, output=str(tmp_path / "E.dat"))
    out = capsys.readouterr().out
    shown = re.search(r"ESS=[\d.]+/(\d+)", out)
    assert shown is not None
    assert int(shown.group(1)) == len(result["weights"])


def test_quiet_run_suppresses_evaluation_output(resume_case, capsys, tmp_path):
    cryst, calculator = resume_case[0], resume_case[1]
    run(cryst, calculator, 300.0, cutoff=3.0, n_train=1, n_eval=1, n_out=1,
        seed=1, max_blocks=0, output=str(tmp_path / 'Q.dat'), verbose=False)
    output = capsys.readouterr().out
    assert 'Evaluating' not in output
    assert 'Running' not in output


def test_resume_keeps_task_counter(resume_case):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, result, checkpoint, path = resume_case
    resumed = resume_from_checkpoint(checkpoint, calculator, cryst=cryst, max_blocks=0,
                                     output=str(path / 'TC.dat'), verbose=False)
    counter = int(np.load(resumed['checkpoint_output'], allow_pickle=True)['task_counter'])
    assert counter == result['evaluations']


def test_resume_continues_block_numbering(resume_case):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, path = resume_case
    old = int(np.max(np.load(checkpoint, allow_pickle=True)['dataset_block']))
    resumed = resume_from_checkpoint(checkpoint, calculator, cryst=cryst, max_blocks=3,
                                     ess_threshold=1e9, force_threshold=-1.0,
                                     output=str(path / 'B.dat'), verbose=False)
    new = int(np.max(np.load(resumed['checkpoint_output'], allow_pickle=True)['dataset_block']))
    assert new == old + 3


def test_resume_honours_budget_override(resume_case):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, path = resume_case
    resumed = resume_from_checkpoint(checkpoint, calculator, cryst=cryst, dft_budget=100,
                                     max_blocks=0, output=str(path / 'BD.dat'), verbose=False)
    data = np.load(resumed['checkpoint_output'], allow_pickle=True)
    assert int(data['dft_budget']) == 100


def test_resume_default_output_path(resume_case, monkeypatch):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, path = resume_case
    monkeypatch.chdir(path)
    resumed = resume_from_checkpoint(checkpoint, calculator, cryst=cryst, max_blocks=0, verbose=False)
    assert resumed['output'] == 'DFSET.dat'


def test_resume_preserves_config_ids(resume_case):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, path = resume_case
    original = [config[1] for config in load_dfset(str(path / 'D_raw.dat'))]
    resumed = resume_from_checkpoint(checkpoint, calculator, cryst=cryst, max_blocks=0,
                                     output=str(path / 'IDs.dat'), verbose=False)
    after = [config[1] for config in load_dfset(resumed['raw_output'])]
    assert after == original


def test_resume_accepts_checkpoint_without_task_ids(resume_case, tmp_path):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, path = resume_case
    old_path = tmp_path / 'old.npz'
    with np.load(checkpoint, allow_pickle=True) as data:
        arrays = {key: data[key] for key in data.files if key != 'dataset_task_ids'}
    np.savez_compressed(old_path, **arrays)
    resumed = resume_from_checkpoint(old_path, calculator, cryst=cryst, max_blocks=0,
                                     output=str(tmp_path / 'OLD.dat'), verbose=False)
    assert len(load_dfset(resumed['raw_output'])) == len(load_dfset(str(path / 'D_raw.dat')))


def test_adaptive_blocks_use_unique_ids(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    result = run(cryst, EMT, 300.0, cutoff=3.0, n_train=1, n_eval=2,
                 seed=1, max_blocks=3, ess_threshold=1e9, force_threshold=-1.0,
                 output=str(tmp_path / 'B.dat'), verbose=False)
    blocks = np.load(result['checkpoint_output'], allow_pickle=True)['dataset_block']
    counts = {int(b): int(np.sum(blocks == b)) for b in np.unique(blocks)}
    assert counts == {0: 2, 1: 2, 2: 2, 3: 2, 4: 2}


def test_resume_advances_rng_stream(resume_case):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, path = resume_case
    with np.load(checkpoint, allow_pickle=True) as data:
        original = data["dataset_u"][-2:]
    resumed = resume_from_checkpoint(
        checkpoint, calculator, cryst=cryst, max_blocks=1,
        ess_threshold=1e9, force_threshold=-1.0,
        output=str(path / "RNG.dat"), verbose=False,
    )
    with np.load(resumed["checkpoint_output"], allow_pickle=True) as data:
        blocks = data["dataset_block"]
        new_u = data["dataset_u"][blocks == blocks.max()]
    assert not np.allclose(new_u, original)


def test_resume_honours_energy0_override(resume_case):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, original, checkpoint, path = resume_case
    resumed = resume_from_checkpoint(
        checkpoint, calculator, cryst=cryst, energy0=0.0, max_blocks=0,
        output=str(path / "E0.dat"), verbose=False,
    )
    assert resumed["energy0"] == 0.0
    assert float(np.load(resumed["checkpoint_output"], allow_pickle=True)["energy0"]) == 0.0
    old_energies = np.array([c[4] for c in load_dfset(original["raw_output"])])
    new_energies = np.array([c[4] for c in load_dfset(resumed["raw_output"])])
    assert np.allclose(new_energies - old_energies, original["energy0"] / len(cryst))


def test_run_rejects_nonpositive_temperature(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True)
    for temperature in (0.0, -300.0, np.inf):
        with pytest.raises(ValueError, match="temperature must be finite and positive"):
            run(cryst, EMT, temperature, output=str(tmp_path / 'T.dat'))
