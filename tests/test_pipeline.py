"""Milestone 4 test: end-to-end canonical pipeline with a synthetic DFT stand-in."""

from pathlib import Path
from typing import ClassVar

import ase
import ase.io
import numpy as np
import pytest
from ase.calculators.calculator import Calculator, all_changes

from hecss.alm import fit
from hecss.pipeline import _active_count, _force_residual, run
from hecss.util import get_dfset_len, load_dfset, write_dfset

EXAMPLE = "example/VASP_3C-SiC_calculated/2x2x2"


class HarmonicCalculator(Calculator):
    """Deterministic stand-in for DFT: exact harmonic forces and energies."""

    implemented_properties: ClassVar[list[str]] = ["energy", "forces"]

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


def test_force_residual_measures_error_direction():
    dataset = [{"u": np.eye(2)[:1], "f": -np.eye(2)[:1]}]
    assert _force_residual(dataset, np.eye(2)) == pytest.approx(0.0)
    assert _force_residual(dataset, -np.eye(2)) == pytest.approx(2.0)


def test_ess_threshold_is_a_fraction_of_the_candidates():
    from hecss.pipeline import _active_count, _needs_refinement

    assert _needs_refinement(6.0, 20, 0.5, 0.0, 0.3)
    assert not _needs_refinement(11.0, 20, 0.5, 0.0, 0.3)
    # canonical-last gives earlier blocks zero weight: only the six active
    # samples count, even though 24 samples are stored.
    assert _active_count(np.array([0.0] * 18 + [1.0] * 6)) == 6
    assert not _needs_refinement(4.05, 6, 0.5, 0.0, 0.3)
    assert _needs_refinement(4.05, 24, 0.5, 0.0, 0.3)


def test_canonical_last_does_not_refine_because_of_zeroed_blocks(tmp_path, monkeypatch):
    """A high ESS over six active samples must stop refinement even when
    earlier zero-weighted blocks make len(w) much larger."""
    from ase.build import bulk
    from ase.calculators.emt import EMT

    from hecss import pipeline
    from hecss.pipeline import resume_from_checkpoint

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    initial = run(cryst, EMT, 300.0, cutoff=3.0, n_train=1, n_eval=6,
                  seed=1, weight_policy='canonical-last', max_blocks=1,
                  ess_threshold=1e9, force_threshold=-1.0,
                  output=str(tmp_path / 'CL.dat'), verbose=False)

    def controlled_weights(dataset, temperature, policy='canonical',
                           tau=1.0, energy0=0.0):
        n = sum(len(record['u']) for record in dataset)
        w = np.zeros(n)
        w[-6:] = 1.0  # only the newest block is active
        return w, 4.05  # > 0.5 * 6, but < 0.5 * 12

    monkeypatch.setattr(pipeline, 'weights', controlled_weights)
    resumed = resume_from_checkpoint(
        initial['checkpoint_output'], EMT, cryst=cryst, max_blocks=3,
        ess_threshold=0.5, force_threshold=1e9,
        output=str(tmp_path / 'CL_res.dat'), verbose=False,
    )
    with np.load(resumed['checkpoint_output'], allow_pickle=True) as data:
        assert set(np.unique(data['dataset_block'])) == {0, 1, 2}
    assert resumed['evaluations'] == initial['evaluations']


def test_canonical_last_top_up_joins_the_active_block(resume_case, tmp_path):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, _, _ = resume_case
    initial = run(cryst, calculator, 300.0, cutoff=3.0, n_train=1, n_eval=3,
                  seed=1, weight_policy='canonical-last', max_blocks=1,
                  ess_threshold=1e9, force_threshold=-1.0,
                  output=str(tmp_path / 'TOP.dat'), verbose=False)
    with np.load(initial['checkpoint_output'], allow_pickle=True) as data:
        assert set(np.unique(data['dataset_block'])) == {0, 1, 2}

    resumed = resume_from_checkpoint(
        initial['checkpoint_output'], calculator, cryst=cryst, n_eval=5,
        max_blocks=0, output=str(tmp_path / 'TOP_res.dat'), verbose=False,
    )
    with np.load(resumed['checkpoint_output'], allow_pickle=True) as data:
        blocks = data['dataset_block']
        assert int(data['production_count']) == 5
        assert int(np.sum(blocks == 2)) == 5
    assert len(resumed['weights']) == 8
    assert _active_count(resumed['weights']) == 5
    assert resumed['ess'] != initial['ess']
    ensemble = load_dfset(resumed['output'])
    assert len(ensemble) > 8
    assert {c[1] for c in load_dfset(resumed['raw_output'])} <= {
        c[1] for c in ensemble}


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
        ess_threshold=0.0,
        output=str(output),
    )
    assert get_dfset_len(str(output)) == 12
    assert len(load_dfset(str(output))) == 12
    assert sum(result["multiplicities"]) == 12
    assert result["ess"] > 1.0
    assert result["evaluations"] == 1 + 1 + 2 + 10
    assert np.all(np.isfinite(result["weights"]))


def test_ensemble_keeps_every_production_sample(tmp_path):
    """The default ensemble must not drop samples like plain resampling does."""
    from ase.build import bulk
    from ase.calculators.emt import EMT

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    result = run(cryst, EMT, 300.0, cutoff=3.0, n_train=1, n_eval=6,
                 seed=1, output=str(tmp_path / 'ENS.dat'), verbose=False)
    raw = load_dfset(result['raw_output'])
    ensemble = load_dfset(result['output'])
    assert len(raw) == 6
    assert len(ensemble) > len(raw)
    assert {c[1] for c in raw} <= {c[1] for c in ensemble}
    assert sum(result['multiplicities']) == len(ensemble)
    assert [c[-1] for c in ensemble] == sorted(c[-1] for c in ensemble)


def test_explicit_n_out_is_honoured(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    result = run(cryst, EMT, 300.0, cutoff=3.0, n_train=1, n_eval=6,
                 n_out=3, seed=1, output=str(tmp_path / 'SMALL.dat'),
                 verbose=False)
    assert len(load_dfset(result['output'])) == 3
    assert sum(result['multiplicities']) == 3


def test_burnin_samples_are_separate_from_production(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    from hecss.util import load_dfset

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    output = tmp_path / 'SEP.dat'
    result = run(cryst, EMT, 300.0, cutoff=3.0, n_train=2, n_eval=3,
                 seed=1, max_blocks=0, output=str(output), verbose=False)

    burnin = load_dfset(result['burnin_output'])
    raw = load_dfset(result['raw_output'])
    ensemble = load_dfset(str(output))
    assert len(burnin) == 3                     # bootstrap + 2 training
    assert len(raw) == 3                        # production only
    assert len(result['weights']) == 3

    burnin_ids = {c[1] for c in burnin}
    production_ids = {c[1] for c in raw}
    assert not (burnin_ids & production_ids)
    assert not (burnin_ids & {c[1] for c in ensemble})

    blocks = np.load(result['checkpoint_output'], allow_pickle=True)['dataset_block']
    assert int(np.sum(blocks == 0)) == len(burnin)
    assert int(np.sum(blocks == 1)) == len(raw)


@pytest.fixture(scope="module")
def resume_case(tmp_path_factory):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    path = tmp_path_factory.mktemp("resume")
    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    result = run(cryst, EMT, 300.0, cutoff=3.0, n_train=1, n_eval=2, n_out=2,
                 seed=1, dft_budget=12, max_blocks=1, ess_threshold=0.0,
                 output=str(path / 'D.dat'), verbose=False)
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


def test_fresh_run_refuses_to_touch_existing_data(monkeypatch, tmp_path):
    from ase.build import bulk

    from hecss import pipeline

    cryst = bulk("Cu", "fcc", a=3.6, cubic=True)
    calls = []

    def fake_evaluate(cryst, displacements, calculator, on_result=None,
                      return_failures=False, **kwargs):
        calls.append(1)
        if len(calls) == 3:
            raise RuntimeError("stop")
        n = len(displacements)
        energies = np.zeros(n)
        forces = np.zeros((n, len(cryst), 3))
        if on_result is not None:
            for index in range(n):
                on_result(index, energies[index], forces[index])
        if return_failures:
            return energies, forces, []
        return energies, forces

    def fake_fit(*args, **kwargs):
        matrix = np.eye(3 * len(cryst))
        return matrix, matrix

    monkeypatch.setattr(pipeline, "evaluate", fake_evaluate)
    monkeypatch.setattr(pipeline, "fit", fake_fit)
    output = tmp_path / "CRASH.dat"
    raw = output.with_stem("CRASH_raw")
    zeros = np.zeros((len(cryst), 3))
    write_dfset(raw, (0, 0, zeros, zeros, 0.0), comment="existing")

    with pytest.raises(pipeline.ExistingRunError, match="Refusing to start"):
        pipeline.run(cryst, lambda: None, 300.0, n_train=1, n_eval=1,
                     max_blocks=0, output=str(output), verbose=True)

    assert calls == []                            # no calculator work at all
    assert get_dfset_len(str(raw)) == 1           # pre-existing entry untouched
    assert "existing" in raw.read_text()
    assert not output.exists()
    assert not output.with_stem("CRASH_burnin").exists()
    assert not output.with_suffix(".npz").exists()


def test_resume_honours_budget_override(resume_case):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, path = resume_case
    resumed = resume_from_checkpoint(checkpoint, calculator, cryst=cryst, dft_budget=100,
                                     max_blocks=0, output=str(path / 'BD.dat'), verbose=False)
    data = np.load(resumed['checkpoint_output'], allow_pickle=True)
    assert int(data['dft_budget']) == 100


def test_resume_tops_up_production_to_target(resume_case):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, path = resume_case
    old = np.load(checkpoint, allow_pickle=True)
    old_task_counter = int(old['task_counter'])
    old_production = int(np.sum(old['dataset_block'] == 1))
    resumed = resume_from_checkpoint(checkpoint, calculator, cryst=cryst, n_eval=old_production + 2,
                                     max_blocks=0, output=str(path / 'TOP.dat'), verbose=False)
    assert len(load_dfset(resumed['raw_output'])) == old_production + 2
    new = np.load(resumed['checkpoint_output'], allow_pickle=True)
    assert int(new['task_counter']) == old_task_counter + 2
    assert int(new['n_eval']) == old_production + 2


def test_resume_default_output_path(resume_case, tmp_path):
    import shutil
    from pathlib import Path

    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, _ = resume_case
    default_checkpoint = tmp_path / 'default.npz'
    shutil.copy(checkpoint, default_checkpoint)
    resumed = resume_from_checkpoint(default_checkpoint, calculator, cryst=cryst,
                                     max_blocks=0, verbose=False)
    assert resumed['output'] == str(Path(default_checkpoint).with_suffix('.dat'))


def test_resume_restores_n_out(resume_case):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, path = resume_case
    resumed = resume_from_checkpoint(checkpoint, calculator, cryst=cryst, max_blocks=0,
                                     output=str(path / 'NOUT.dat'), verbose=False)
    assert len(load_dfset(resumed['output'])) == 2


def test_resume_preserves_config_ids(resume_case):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, path = resume_case
    original = [config[1] for config in load_dfset(str(path / 'D_raw.dat'))]
    resumed = resume_from_checkpoint(checkpoint, calculator, cryst=cryst, max_blocks=0,
                                     output=str(path / 'IDs.dat'), verbose=False)
    after = [config[1] for config in load_dfset(resumed['raw_output'])]
    assert after == original


def test_resume_seeds_burnin_and_raw_from_own_blocks(resume_case):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, path = resume_case
    resumed = resume_from_checkpoint(checkpoint, calculator, cryst=cryst,
                                     max_blocks=0, output=str(path / 'SPLIT.dat'),
                                     verbose=False)
    burnin = load_dfset(resumed['burnin_output'])
    raw = load_dfset(resumed['raw_output'])
    assert len(burnin) == 2                     # bootstrap + 1 training
    assert len(raw) == 2                        # production
    assert not ({c[1] for c in burnin} & {c[1] for c in raw})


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


def test_resume_rejects_wrong_atom_count(resume_case, tmp_path):
    from ase.build import bulk

    from hecss.pipeline import resume_from_checkpoint

    _, calculator, _, checkpoint, _ = resume_case
    two_atoms = bulk('Cu', 'fcc', a=3.6, cubic=True)
    with pytest.raises(ValueError, match="32 atoms, but cryst has 4"):
        resume_from_checkpoint(checkpoint, calculator, cryst=two_atoms,
                               max_blocks=0, output=str(tmp_path / 'SHORT.dat'),
                               verbose=False)


def test_resume_rejects_different_structure_with_same_atom_count(resume_case, tmp_path):
    from ase.build import bulk

    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, _ = resume_case
    assert len(cryst) == 32
    other = bulk('Au', 'fcc', a=4.08, cubic=True).repeat((2, 2, 2))
    with pytest.raises(ValueError, match="atomic numbers or species order"):
        resume_from_checkpoint(checkpoint, calculator, cryst=other,
                               max_blocks=0, output=str(tmp_path / 'OTHER.dat'),
                               verbose=False)


def test_resume_warns_for_checkpoint_without_structure_fingerprint(resume_case, tmp_path):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, _ = resume_case
    old_path = tmp_path / 'no-fingerprint.npz'
    with np.load(checkpoint, allow_pickle=True) as data:
        arrays = {key: data[key] for key in data.files
                  if not key.startswith('structure_')}
    np.savez_compressed(old_path, **arrays)
    with pytest.warns(RuntimeWarning, match="no structure fingerprint"):
        resumed = resume_from_checkpoint(old_path, calculator, cryst=cryst,
                                         max_blocks=0,
                                         output=str(tmp_path / 'OLD.dat'),
                                         verbose=False)
    assert len(load_dfset(resumed['output'])) == 2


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


def test_dft_budget_stops_adaptive_blocks(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    result = run(cryst, EMT, 300.0, cutoff=3.0, n_train=1, n_eval=2,
                 seed=1, dft_budget=5, max_blocks=3,
                 ess_threshold=1e9, force_threshold=-1.0,
                 output=str(tmp_path / 'Budget.dat'), verbose=False)
    assert result['evaluations'] == 5
    blocks = np.load(result['checkpoint_output'], allow_pickle=True)['dataset_block']
    assert set(np.unique(blocks)) == {0, 1}


def test_dft_budget_too_small_raises(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True)
    with pytest.raises(ValueError, match="dft_budget=4 is too small"):
        run(cryst, EMT, 300.0, cutoff=3.0, n_train=1, n_eval=2,
            dft_budget=4, output=str(tmp_path / 'Budget.dat'), verbose=False)


def test_nwork_does_not_change_results(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    outputs = []
    for nwork, name in ((1, 'serial.dat'), (2, 'parallel.dat')):
        result = run(cryst, EMT, 300.0, cutoff=3.0, n_train=1, n_eval=3,
                     seed=7, nwork=nwork, max_blocks=0,
                     output=str(tmp_path / name), verbose=False)
        outputs.append((result['weights'], np.loadtxt(tmp_path / name)))
    assert np.allclose(outputs[0][0], outputs[1][0])
    assert np.array_equal(outputs[0][1], outputs[1][1])


def test_provided_energy0_is_counted_once(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    result = run(cryst, EMT, 300.0, cutoff=3.0, n_train=1, n_eval=2,
                 seed=1, energy0=-100.0, max_blocks=0,
                 output=str(tmp_path / 'E0.dat'), verbose=False)
    assert result['energy0'] == -100.0
    # The E0 task ID is reserved but no DFT call is made when E0 is supplied.
    assert result['evaluations'] == 1 + 1 + 2  # bootstrap, train, production
    with np.load(result['checkpoint_output'], allow_pickle=True) as data:
        assert int(data['task_counter']) == 1 + 1 + 1 + 2
    configs = load_dfset(result['raw_output'])
    # E0, bootstrap and training occupy the first three task IDs; raw holds
    # production samples only.
    assert [c[1] for c in configs] == list(range(3, 3 + len(configs)))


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


def test_resume_rejects_energy0_mix_in_existing_raw(resume_case, tmp_path):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, _ = resume_case
    output = tmp_path / "MIX.dat"
    raw = output.with_stem("MIX_raw")
    zeros = np.zeros((len(cryst), 3))
    write_dfset(raw, (0, 0, zeros, zeros, 0.0), comment="old")
    with pytest.raises(ValueError, match="different energy0"):
        resume_from_checkpoint(checkpoint, calculator, cryst=cryst, energy0=123.0,
                               max_blocks=0, output=str(output), verbose=False)
    # np.isclose's relative tolerance would accept this near-equal value.
    with np.load(checkpoint, allow_pickle=True) as data:
        saved = float(data["energy0"])
    near = saved * (1.0 + 5e-6)
    assert np.isclose(near, saved)
    with pytest.raises(ValueError, match="different energy0"):
        resume_from_checkpoint(checkpoint, calculator, cryst=cryst, energy0=near,
                               max_blocks=0, output=str(output), verbose=False)


def test_resume_reserves_block_one_for_production(resume_case, tmp_path):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, _ = resume_case
    altered = tmp_path / "short.npz"
    with np.load(checkpoint, allow_pickle=True) as data:
        arrays = {key: data[key] for key in data.files}
    # A checkpoint written after the short-range fit has only burn-in data.
    arrays["dataset_block"] = np.zeros_like(arrays["dataset_block"])
    arrays["production_count"] = np.array(0)
    np.savez_compressed(altered, **arrays)

    resumed = resume_from_checkpoint(
        altered, calculator, cryst=cryst, max_blocks=1,
        ess_threshold=1e9, force_threshold=-1.0,
        output=str(tmp_path / "SHORT.dat"), verbose=False,
    )
    data = np.load(resumed["checkpoint_output"], allow_pickle=True)
    blocks = data["dataset_block"]
    assert int(np.sum(blocks == 1)) == int(data["n_eval"])
    assert 2 in {int(value) for value in blocks}


def test_resume_unwraps_force_constants(resume_case):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, result, checkpoint, path = resume_case
    assert isinstance(result["force_constants"], dict)
    resumed = resume_from_checkpoint(
        checkpoint, calculator, cryst=cryst, max_blocks=0,
        output=str(path / "FC.dat"), verbose=False,
    )
    assert isinstance(resumed["force_constants"], dict)


def test_resume_explicit_seed_overrides_saved_rng_state(resume_case, tmp_path):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, _ = resume_case

    def adaptive_samples(seed, name):
        resumed = resume_from_checkpoint(
            checkpoint, calculator, cryst=cryst, seed=seed, max_blocks=1,
            ess_threshold=1e9, force_threshold=-1.0,
            output=str(tmp_path / name), verbose=False,
        )
        with np.load(resumed["checkpoint_output"], allow_pickle=True) as data:
            blocks = data["dataset_block"]
            return data["dataset_u"][blocks == blocks.max()]

    assert not np.allclose(adaptive_samples(1, "S1.dat"),
                           adaptive_samples(2, "S2.dat"))


def test_run_rejects_nonpositive_temperature(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True)
    for temperature in (0.0, -300.0, np.inf):
        with pytest.raises(ValueError, match="temperature must be finite and positive"):
            run(cryst, EMT, temperature, output=str(tmp_path / 'T.dat'))


def test_run_rejects_non_finite_energy0(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True)
    for energy0 in (np.nan, np.inf, -np.inf):
        with pytest.raises(ValueError, match="energy0 must be finite"):
            run(cryst, EMT, 300.0, energy0=energy0,
                output=str(tmp_path / 'E0.dat'), verbose=False)


def test_run_rejects_bad_counts_before_any_calculator_call(tmp_path):
    from ase.build import bulk
    from ase.calculators.calculator import all_changes
    from ase.calculators.emt import EMT

    class CountingEMT(EMT):
        calls = 0

        def calculate(self, atoms=None, properties=None,
                      system_changes=all_changes):
            type(self).calls += 1
            return super().calculate(atoms, properties, system_changes)

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True)
    bad = [
        ({'n_eval': 0}, "n_eval must be a positive integer"),
        ({'n_eval': -1}, "n_eval must be a positive integer"),
        ({'n_train': -1}, "n_train must be a non-negative integer"),
        ({'n_out': -1}, "n_out must be a non-negative integer"),
    ]
    for kwargs, message in bad:
        CountingEMT.calls = 0
        with pytest.raises(ValueError, match=message):
            run(cryst, CountingEMT, 300.0, output=str(tmp_path / 'BAD.dat'),
                verbose=False, **kwargs)
        assert CountingEMT.calls == 0


def test_resume_rejects_non_positive_n_eval(resume_case, tmp_path):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, _ = resume_case
    with pytest.raises(ValueError, match="n_eval must be a positive integer"):
        resume_from_checkpoint(checkpoint, calculator, cryst=cryst, n_eval=0,
                               max_blocks=0, output=str(tmp_path / 'N0.dat'),
                               verbose=False)


def test_resume_rejects_non_finite_energy0(resume_case, tmp_path):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, _ = resume_case
    with pytest.raises(ValueError, match="energy0 must be finite"):
        resume_from_checkpoint(checkpoint, calculator, cryst=cryst,
                               energy0=np.nan, max_blocks=0,
                               output=str(tmp_path / 'E0.dat'), verbose=False)


def test_run_accepts_max_blocks_none(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True)
    result = run(cryst, EMT, 300.0, cutoff=3.0, n_train=1, n_eval=1,
                 max_blocks=None, output=str(tmp_path / 'MB.dat'), verbose=False)
    assert result['evaluations'] == 1 + 1 + 1 + 1


def test_resume_preserves_integer_cutoff(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    from hecss.pipeline import resume_from_checkpoint

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    result = run(cryst, EMT, 300.0, cutoff=2, n_train=1, n_eval=2, n_out=2,
                 seed=1, max_blocks=0, output=str(tmp_path / 'C.dat'), verbose=False)
    resumed = resume_from_checkpoint(
        result['checkpoint_output'], EMT, cryst=cryst, max_blocks=1,
        ess_threshold=1e9, force_threshold=-1.0,
        output=str(tmp_path / 'CR.dat'), verbose=False,
    )
    data = np.load(resumed['checkpoint_output'], allow_pickle=True)
    assert int(data['cutoff']) == 2


def test_failed_dft_evaluation_preserves_results_and_resume(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    from hecss.pipeline import resume_from_checkpoint

    class FailingEMT(EMT):
        calls = 0
        fail_at = None

        def calculate(self, atoms=None, properties=None,
                      system_changes=all_changes):
            type(self).calls += 1
            if type(self).fail_at is not None and type(self).calls == type(self).fail_at:
                raise RuntimeError("simulated DFT failure")
            return super().calculate(atoms, properties, system_changes)

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    output = tmp_path / 'FAIL.dat'
    # E0, bootstrap, training, then production; fail the second production sample.
    FailingEMT.calls = 0
    FailingEMT.fail_at = 1 + 1 + 1 + 2
    with pytest.raises(RuntimeError, match="DFT evaluation failed"):
        run(cryst, FailingEMT, 300.0, cutoff=3.0, n_train=1, n_eval=3, n_out=3,
            seed=1, max_blocks=0, output=str(output), verbose=False)

    checkpoint = output.with_suffix('.npz')
    raw = output.with_stem('FAIL_raw')
    assert checkpoint.exists()
    with np.load(checkpoint, allow_pickle=True) as data:
        blocks = data['dataset_block']
        assert int(np.sum(blocks == 1)) == 2
        assert int(data['n_eval']) == 3
        assert int(data['task_counter']) == 1 + 1 + 1 + 3
    raw_before = get_dfset_len(str(raw))

    FailingEMT.fail_at = None
    FailingEMT.calls = 0
    resumed = resume_from_checkpoint(
        checkpoint, FailingEMT, cryst=cryst, max_blocks=0,
        output=str(tmp_path / 'FAIL_resumed.dat'), verbose=False,
    )
    assert len(load_dfset(resumed['output'])) == 3
    with np.load(resumed['checkpoint_output'], allow_pickle=True) as data:
        assert int(np.sum(data['dataset_block'] == 1)) == 3
    assert get_dfset_len(resumed['raw_output']) == raw_before + 1


def test_crash_mid_batch_keeps_completed_results(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    from hecss.pipeline import resume_from_checkpoint

    class CrashingEMT(EMT):
        calls = 0
        crash_at = None

        def calculate(self, atoms=None, properties=None,
                      system_changes=all_changes):
            type(self).calls += 1
            if type(self).crash_at is not None and type(self).calls == type(self).crash_at:
                raise KeyboardInterrupt
            return super().calculate(atoms, properties, system_changes)

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    output = tmp_path / 'CRASH.dat'
    CrashingEMT.calls = 0
    CrashingEMT.crash_at = 1 + 1 + 1 + 2  # second production sample
    with pytest.raises(KeyboardInterrupt):
        run(cryst, CrashingEMT, 300.0, cutoff=3.0, n_train=1, n_eval=3, n_out=3,
            seed=1, max_blocks=0, output=str(output), verbose=False)

    checkpoint = output.with_suffix('.npz')
    assert checkpoint.exists()
    with np.load(checkpoint, allow_pickle=True) as data:
        assert int(np.sum(data['dataset_block'] == 1)) == 1
        assert int(data['n_eval']) == 3

    CrashingEMT.calls = 0
    CrashingEMT.crash_at = None
    resumed = resume_from_checkpoint(
        checkpoint, CrashingEMT, cryst=cryst, max_blocks=0,
        output=str(tmp_path / 'CRASH_resumed.dat'), verbose=False,
    )
    assert len(load_dfset(resumed['output'])) == 3
    with np.load(resumed['checkpoint_output'], allow_pickle=True) as data:
        assert int(np.sum(data['dataset_block'] == 1)) == 3


def test_crash_before_first_batch_result_reserves_ids(tmp_path):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    from hecss.pipeline import resume_from_checkpoint

    class CrashingEMT(EMT):
        calls = 0
        crash_at = None

        def calculate(self, atoms=None, properties=None,
                      system_changes=all_changes):
            type(self).calls += 1
            if type(self).crash_at is not None and type(self).calls == type(self).crash_at:
                raise KeyboardInterrupt
            return super().calculate(atoms, properties, system_changes)

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    output = tmp_path / 'RESERVE.dat'
    CrashingEMT.calls = 0
    CrashingEMT.crash_at = 1 + 1 + 1 + 1  # first production sample
    with pytest.raises(KeyboardInterrupt):
        run(cryst, CrashingEMT, 300.0, cutoff=3.0, n_train=1, n_eval=3, n_out=3,
            seed=1, max_blocks=0, output=str(output), verbose=False)

    checkpoint = output.with_suffix('.npz')
    with np.load(checkpoint, allow_pickle=True) as data:
        assert int(data['task_counter']) == 1 + 1 + 1 + 3
        assert int(np.sum(data['dataset_block'] == 1)) == 0

    CrashingEMT.calls = 0
    CrashingEMT.crash_at = None
    resumed = resume_from_checkpoint(
        checkpoint, CrashingEMT, cryst=cryst, max_blocks=0,
        output=str(tmp_path / 'RESERVE_resumed.dat'), verbose=False,
    )
    ids = {config[1] for config in load_dfset(resumed['raw_output'])}
    assert {6, 7, 8} <= ids
    assert not ({3, 4, 5} & ids)


def test_checkpoint_is_written_before_the_raw_line(tmp_path, monkeypatch):
    from ase.build import bulk
    from ase.calculators.emt import EMT

    from hecss import pipeline
    from hecss.pipeline import resume_from_checkpoint

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    real_write = pipeline.write_dfset
    armed = [True]

    def crash_on_first_raw_write(path, sample, **kwargs):
        if armed[0] and str(path).endswith('ORDER_raw.dat') and sample[0] == 0:
            raise RuntimeError('crash while appending raw DFSET')
        return real_write(path, sample, **kwargs)

    monkeypatch.setattr(pipeline, 'write_dfset', crash_on_first_raw_write)
    output = tmp_path / 'ORDER.dat'
    with pytest.raises(RuntimeError, match='crash while appending raw'):
        pipeline.run(cryst, EMT, 300.0, cutoff=3.0, n_train=1, n_eval=1,
                     seed=1, max_blocks=0, output=str(output), verbose=False)
    checkpoint = output.with_suffix('.npz')
    with np.load(checkpoint, allow_pickle=True) as data:
        assert int(np.sum(data['dataset_block'] == 1)) == 1
    assert get_dfset_len(str(output.with_stem('ORDER_raw'))) == 0

    armed[0] = False
    resumed = resume_from_checkpoint(checkpoint, EMT, cryst=cryst,
                                     max_blocks=0,
                                     output=str(tmp_path / 'ORDER_res.dat'),
                                     verbose=False)
    assert get_dfset_len(resumed['raw_output']) == 1
    with np.load(resumed['checkpoint_output'], allow_pickle=True) as data:
        assert int(np.sum(data['dataset_block'] == 1)) == 1


def test_crash_resume_does_not_charge_reserved_task_ids(tmp_path):
    from ase.build import bulk
    from ase.calculators.calculator import all_changes
    from ase.calculators.emt import EMT

    from hecss.pipeline import resume_from_checkpoint

    class CrashingEMT(EMT):
        calls = 0
        crash_at = None

        def calculate(self, atoms=None, properties=None,
                      system_changes=all_changes):
            type(self).calls += 1
            if type(self).calls == type(self).crash_at:
                raise KeyboardInterrupt
            return super().calculate(atoms, properties, system_changes)

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    CrashingEMT.calls = 0
    CrashingEMT.crash_at = 5  # E0, bootstrap, training, then one production
    output = tmp_path / 'BUDGET.dat'
    with pytest.raises(KeyboardInterrupt):
        run(cryst, CrashingEMT, 300.0, cutoff=3.0, n_train=1, n_eval=3,
            seed=1, dft_budget=7, max_blocks=0, output=str(output), verbose=False)

    checkpoint = output.with_suffix('.npz')
    with np.load(checkpoint, allow_pickle=True) as data:
        assert int(data['completed_evaluations']) == 4
        assert int(data['task_counter']) == 6
        assert int(np.sum(data['dataset_block'] == 1)) == 1

    CrashingEMT.calls = 0
    CrashingEMT.crash_at = None
    resumed = resume_from_checkpoint(
        checkpoint, CrashingEMT, cryst=cryst, dft_budget=7, max_blocks=0,
        output=str(tmp_path / 'BUDGET_res.dat'), verbose=False,
    )
    assert resumed['evaluations'] == 6
    assert len(load_dfset(resumed['raw_output'])) == 3
    assert len(load_dfset(resumed['output'])) > 3


def test_crash_at_first_production_with_minimum_budget(tmp_path):
    from ase.build import bulk
    from ase.calculators.calculator import all_changes
    from ase.calculators.emt import EMT

    from hecss.pipeline import resume_from_checkpoint

    class CrashingEMT(EMT):
        calls = 0
        crash_at = None

        def calculate(self, atoms=None, properties=None,
                      system_changes=all_changes):
            type(self).calls += 1
            if type(self).calls == type(self).crash_at:
                raise KeyboardInterrupt
            return super().calculate(atoms, properties, system_changes)

    cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
    CrashingEMT.calls = 0
    CrashingEMT.crash_at = 4  # first production sample
    output = tmp_path / 'MIN.dat'
    with pytest.raises(KeyboardInterrupt):
        run(cryst, CrashingEMT, 300.0, cutoff=3.0, n_train=1, n_eval=3,
            seed=1, dft_budget=6, max_blocks=0, output=str(output), verbose=False)

    CrashingEMT.calls = 0
    CrashingEMT.crash_at = None
    resumed = resume_from_checkpoint(
        output.with_suffix('.npz'), CrashingEMT, cryst=cryst, dft_budget=6,
        max_blocks=0, output=str(tmp_path / 'MIN_res.dat'), verbose=False,
    )
    assert resumed['evaluations'] == 6
    assert len(load_dfset(resumed['raw_output'])) == 3


def test_resume_without_production_writes_an_empty_ensemble(resume_case, tmp_path):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, _ = resume_case
    altered = tmp_path / 'empty.npz'
    with np.load(checkpoint, allow_pickle=True) as data:
        arrays = {key: data[key] for key in data.files}
    arrays['dataset_block'] = np.zeros_like(arrays['dataset_block'])
    arrays['completed_evaluations'] = np.array(12)
    np.savez_compressed(altered, **arrays)
    resumed = resume_from_checkpoint(
        altered, calculator, cryst=cryst, dft_budget=12, max_blocks=0,
        output=str(tmp_path / 'EMPTY.dat'), verbose=False,
    )
    assert 'Empty ensemble' in Path(resumed['output']).read_text()
    assert load_dfset(resumed['output']) == []


def test_requested_empty_ensemble_is_not_reported_as_missing_samples(resume_case, tmp_path):
    from hecss.pipeline import resume_from_checkpoint

    cryst, calculator, _, checkpoint, _ = resume_case
    resumed = resume_from_checkpoint(
        checkpoint, calculator, cryst=cryst, n_out=0, max_blocks=0,
        output=str(tmp_path / 'ZERO.dat'), verbose=False,
    )
    message = Path(resumed['output']).read_text()
    assert 'an empty ensemble was requested (--n-out 0)' in message
    assert 'no production samples were available' not in message


def test_checkpoint_stores_invocation_parameters(resume_case):
    from hecss.pipeline import checkpoint_parameters

    _, _, _result, checkpoint, _ = resume_case
    params = checkpoint_parameters(checkpoint)
    assert params['temperature'] == 300.0
    assert params['nwork'] == 1
    assert 'dataset_u' not in params
    assert 'phi' not in params


def test_resume_restores_workdir_and_nwork_from_checkpoint(resume_case, tmp_path):
    from hecss.pipeline import checkpoint_parameters, resume_from_checkpoint

    cryst, calculator, _, checkpoint, _ = resume_case
    workdir = tmp_path / 'original-work'
    workdir.mkdir()
    with np.load(checkpoint, allow_pickle=True) as data:
        arrays = {key: data[key] for key in data.files}
    arrays['directory'] = np.array(str(workdir))
    arrays['nwork'] = np.array(4)
    patched = tmp_path / 'WD.npz'
    np.savez_compressed(patched, **arrays)

    resumed = resume_from_checkpoint(
        patched, calculator, cryst=cryst, max_blocks=0,
        output=str(tmp_path / 'WD_res.dat'), verbose=False)
    stored = checkpoint_parameters(resumed['checkpoint_output'])
    assert stored['directory'] == str(workdir)
    assert stored['nwork'] == 4

    explicit = resume_from_checkpoint(
        patched, calculator, cryst=cryst, max_blocks=0, directory=str(tmp_path),
        nwork=2, output=str(tmp_path / 'WD_other.dat'), verbose=False)
    stored = checkpoint_parameters(explicit['checkpoint_output'])
    assert stored['directory'] == str(tmp_path)
    assert stored['nwork'] == 2
