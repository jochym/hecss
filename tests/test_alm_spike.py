"""Milestone 0 dependency spike and synthetic proof of concept for the ALM adapter.

The tests exercise ALM 2.0 through the same call sequence the production adapter
will use: ASE cell in angstrom, forces in eV/angstrom, harmonic fit, and
``get_fc(1, mode='all')`` expanded into a 3N x 3N matrix in eV/angstrom^2.
"""

import re
import shutil
import subprocess
from pathlib import Path

import ase.io
import ase.units as un
import numpy as np
import pytest

alm = pytest.importorskip("alm", reason="install alamode-python>=2.0.2")
from alm import ALM

from hecss.alm import fit
from hecss.util import load_dfset

EXAMPLE = Path(__file__).resolve().parents[1] / "example/VASP_3C-SiC_calculated/2x2x2"
FC_CONV = un.Ry / un.Bohr**2


@pytest.fixture(scope="module")
def sic():
    return ase.io.read(EXAMPLE / "sc/CONTCAR")


@pytest.fixture(scope="module")
def dfset():
    return load_dfset(EXAMPLE / "T_300K/DFSET.dat")


def fit_fc(sic, u, f, cutoff, asr=True):
    """Fit a harmonic FC matrix and return it in both ALM and ASE units."""
    nkd = len(set(sic.get_atomic_numbers()))
    with ALM(
        sic.get_cell(),
        sic.get_scaled_positions(),
        sic.get_atomic_numbers(),
        length_unit="angstrom",
        force_unit="eV/angstrom",
    ) as a:
        if not asr:
            # The minimal on-site model must not obey ASR: with ASR the
            # on-site-only model has zero free parameters.
            a.set_constraint(translation=False)
        a.define(1, cutoff_radii=np.full((1, nkd, nkd), cutoff))
        a.displacements = np.asarray(u)
        a.forces = np.asarray(f)
        a.optimize(solver="dense")
        values, indices = a.get_fc(1, mode="all", permutation=True)
    nat = len(sic)
    raw = np.zeros((3 * nat, 3 * nat))
    np.add.at(raw, (indices[:, 0], indices[:, 1]), values)
    return raw, raw * FC_CONV


def test_single_configuration_onsite_fit_units(sic, dfset):
    """One SiC configuration fits an on-site model whose units reproduce f and E."""
    u = dfset[0][2][None]
    f = dfset[0][3][None]
    raw, phi = fit_fc(sic, u, f, cutoff=0.1, asr=False)

    off_diagonal = phi - np.diag(np.diag(phi))
    assert np.linalg.norm(off_diagonal) < 1e-10 * np.linalg.norm(phi)
    force_raw = np.linalg.norm(f.ravel() + raw @ u.ravel())
    force_converted = np.linalg.norm(f.ravel() + phi @ u.ravel())
    assert force_converted < force_raw / 2

    energy_model = 0.5 * u.ravel() @ phi @ u.ravel()
    energy_dft = dfset[0][4] * len(sic)  # DFSET energies are eV/atom
    assert energy_model == pytest.approx(energy_dft, rel=0.05)


def test_synthetic_harmonic_fit_recovers_force_constants(sic, dfset):
    """Data generated from a known ASR-satisfying Phi is fitted back exactly."""
    u_train = np.stack([s[2] for s in dfset])
    f_train = np.stack([s[3] for s in dfset])
    _, phi_true = fit_fc(sic, u_train, f_train, cutoff=-1.0)
    assert np.abs(phi_true.reshape(len(sic), 3, len(sic), 3).sum(axis=2)).max() < 1e-8

    rng = np.random.default_rng(7)
    u = rng.normal(size=(40, len(sic), 3)) * 0.02
    f = -np.einsum("ij,mj->mi", phi_true, u.reshape(40, -1)).reshape(40, len(sic), 3)
    _, phi_fit = fit_fc(sic, u, f, cutoff=-1.0)
    assert np.linalg.norm(phi_fit - phi_true) / np.linalg.norm(phi_true) < 1e-6
    residual = f.reshape(40, -1) + u.reshape(40, -1) @ phi_fit
    assert np.linalg.norm(residual) / np.linalg.norm(f) < 1e-6

    from hecss.alm import model_energy

    energies = model_energy(u, phi_fit)
    expected = -0.5 * np.einsum("mij,mij->m", u, f)
    assert np.max(np.abs(energies - expected)) < 1e-8


def test_canonical_generator_covariance(sic, dfset):
    """Mode-space sampling reproduces kBT Phi+ and the virial relation."""
    u_train = np.stack([s[2] for s in dfset])
    f_train = np.stack([s[3] for s in dfset])
    _, phi = fit_fc(sic, u_train, f_train, cutoff=-1.0)
    eigenvalues, vectors = np.linalg.eigh(phi)
    scale = np.zeros_like(eigenvalues)
    scale[3:] = np.sqrt(300 * un.kB / np.maximum(eigenvalues[3:], 1e-8))

    rng = np.random.default_rng(9)
    u = (rng.normal(size=(20000, 3 * len(sic))) * scale) @ vectors.T
    u -= u.mean(axis=1, keepdims=True)
    covariance = np.cov(u, rowvar=False)
    # pinv(phi) includes the translation modes, which are only numerically zero.
    reference = (vectors[:, 3:] * scale[3:] ** 2) @ vectors[:, 3:].T
    assert np.linalg.norm(covariance - reference) / np.linalg.norm(reference) < 0.15
    virial = np.mean(u * (u @ phi)) / (300 * un.kB)
    assert virial == pytest.approx(1.0, rel=0.1)


def test_model_energy_matches_dfset_up_to_constant(sic, dfset):
    """E_DFT differs from 1/2 u Phi u only by the undistorted-cell energy."""
    from hecss.alm import fit, model_energy

    u = np.stack([s[2] for s in dfset])
    f = np.stack([s[3] for s in dfset])
    phi, _ = fit(sic, u, f)
    residual = np.array([s[4] * len(sic) for s in dfset]) - model_energy(u, phi)
    assert np.std(residual) / len(sic) < 0.05 * 300 * un.kB
    assert np.corrcoef(np.array([s[4] for s in dfset]), model_energy(u, phi))[0, 1] > 0.95


def test_energy_residual_small_for_short_range_single_configuration(sic, dfset):
    """One short-range fit already reproduces DFT energies to well below kBT."""
    from hecss.alm import fit, model_energy

    u = np.stack([s[2] for s in dfset])
    f = np.stack([s[3] for s in dfset])
    energies = np.array([s[4] * len(sic) for s in dfset])
    thermal = 300 * un.kB
    residuals = {}
    for name, cutoff, asr in (("on-site", 0.1, False), ("first-shell", 2.0, True)):
        phi, _ = fit(sic, u[:1], f[:1], cutoff=cutoff, asr=asr)
        model = model_energy(u, phi)
        reference = np.mean(energies[:1] - model[:1])
        residuals[name] = np.std((energies - model - reference)[1:] / len(sic)) / thermal
    assert residuals["on-site"] < 0.1
    assert residuals["first-shell"] < 0.05
    assert residuals["first-shell"] < residuals["on-site"]


def test_force_residual_independent_of_fit_configuration(sic, dfset):
    """A fit on any single configuration gives nearly the same held-out force residual."""
    from hecss.alm import fit

    u = np.stack([s[2] for s in dfset])
    f = np.stack([s[3] for s in dfset])
    displacements = u.reshape(len(u), -1)
    forces = f.reshape(len(f), -1)
    residuals = []
    for i in range(len(u)):
        phi, _ = fit(sic, u[i : i + 1], f[i : i + 1], cutoff=2.0)
        relative = np.linalg.norm(forces + displacements @ phi, axis=1) / np.linalg.norm(forces, axis=1)
        residuals.append(np.mean(np.delete(relative, i)))
    residuals = np.array(residuals)
    assert np.mean(residuals) < 0.3
    assert np.std(residuals) < 0.01


def test_force_residual_saturates_for_short_range_models(sic, dfset):
    """Going from 1 to 3 fit configurations stabilises long-range fits, not short-range ones."""
    from hecss.alm import fit

    u = np.stack([s[2] for s in dfset])
    f = np.stack([s[3] for s in dfset])
    n = len(u)
    displacements = u.reshape(n, -1)
    forces = f.reshape(n, -1)
    norms = np.linalg.norm(forces, axis=1)
    results = {}
    for name, cutoff in (("first-shell", 2.0), ("full", -1.0)):
        for count in (1, 3):
            means = []
            for start in range(10):
                idx = np.arange(start, start + count) % n
                phi, _ = fit(sic, u[idx], f[idx], cutoff=cutoff)
                relative = np.linalg.norm(forces + displacements @ phi, axis=1) / norms
                means.append(np.mean(np.delete(relative, idx)))
            results[(name, count)] = np.array(means)
    assert abs(results[("first-shell", 1)].mean() - results[("first-shell", 3)].mean()) < 0.01
    assert results[("full", 3)].std() < results[("full", 1)].std()


def test_force_constants_match_archived_fit(sic, dfset):
    """Our no-cutoff fit reproduces the archived ALM 1.2 FC2 values element by element."""
    u = np.stack([s[2] for s in dfset])
    f = np.stack([s[3] for s in dfset])
    raw, _ = fit_fc(sic, u, f, cutoff=-1.0)
    differences = []
    for line in (EXAMPLE / "T_300K/phon/cryst.xml").read_text().splitlines():
        match = re.match(r'\s*<FC2 pairs="(\d+) (\d+)" multiplicity="\d+">([\-0-9.eE+]+)</FC2>', line)
        if match:
            i, j = int(match[1]), int(match[2])
            differences.append(abs(raw[i, j] - float(match[3])))
    assert len(differences) == 42
    assert max(differences) < 1e-8


def test_cli_reference_reproduces_archived_bands(tmp_path):
    """The installed CLI processors reproduce the archived SiC results byte for byte."""
    alm_cli, anphon_cli = shutil.which("alm"), shutil.which("anphon")
    if not alm_cli or not anphon_cli:
        pytest.skip("ALAMODE CLI reference processors are not installed")
    phon = EXAMPLE / "T_300K/phon"
    shutil.copy(EXAMPLE / "T_300K/DFSET.dat", tmp_path / "DFSET.dat")
    fit_input = phon.joinpath("cryst_fit.in").read_text().replace("../DFSET.dat", "DFSET.dat")
    tmp_path.joinpath("cryst_fit.in").write_text(fit_input)
    shutil.copy(phon / "cryst_phon.in", tmp_path / "cryst_phon.in")
    shutil.copy(phon / "3C_SiC.born", tmp_path / "3C_SiC.born")

    subprocess.run([alm_cli, "cryst_fit.in"], cwd=tmp_path, check=True, capture_output=True)
    assert tmp_path.joinpath("cryst.fcs").read_bytes() == phon.joinpath("cryst.fcs").read_bytes()

    subprocess.run([anphon_cli, "cryst_phon.in"], cwd=tmp_path, check=True, capture_output=True)
    assert tmp_path.joinpath("cryst.bands").read_bytes() == phon.joinpath("cryst.bands").read_bytes()


def test_our_fit_fcsxml_reproduces_anphon_bands(tmp_path, sic, dfset):
    """Fit on the supercell with ALM, then get primitive bands from our FCSXML."""
    anphon_cli = shutil.which("anphon")
    if not anphon_cli:
        pytest.skip("ANPHON reference processor is not installed")
    phon = EXAMPLE / "T_300K/phon"
    u = np.stack([s[2] for s in dfset])
    f = np.stack([s[3] for s in dfset])
    from hecss.alm import dispersion, fit, primitive_lattice

    _phi, fc = fit(sic, u, f)
    with ALM(
        sic.get_cell(),
        sic.get_scaled_positions(),
        sic.get_atomic_numbers(),
        length_unit="angstrom",
        force_unit="eV/angstrom",
    ) as a:
        a.define(1, cutoff_radii=np.full((1, 2, 2), -1.0), symmetrization_basis="Lattice")
        a.displacements = u
        a.forces = f
        a.optimize(solver="dense")
        a.save_fc(str(tmp_path / "cryst.xml"), format="alamode")

    q_points = []
    for line in (phon / "3C_SiC.path").read_text().splitlines():
        fields = line.split()
        if len(fields) == 9:
            q1, q2, count = np.array(fields[1:4], float), np.array(fields[5:8], float), int(fields[8])
            q_points.extend(q1 + (q2 - q1) * k / (count - 1) for k in range(count))
    python_bands = dispersion(fc, primitive_lattice(sic), q_points)

    for name, directory, xml in (
        ("ours", tmp_path / "ours", tmp_path / "cryst.xml"),
        ("reference", tmp_path / "reference", phon / "cryst.xml"),
    ):
        directory.mkdir()
        shutil.copy(xml, directory / "cryst.xml")
        shutil.copy(phon / "3C_SiC.born", directory / "3C_SiC.born")
        inp = phon.joinpath("cryst_phon.in").read_text().replace("NONANALYTIC = 2", "NONANALYTIC = 0")
        directory.joinpath("cryst_phon.in").write_text(inp)
        subprocess.run([anphon_cli, "cryst_phon.in"], cwd=directory, check=True, capture_output=True)

    ours = np.loadtxt(tmp_path / "ours/cryst.bands")[:, 1:]
    reference = np.loadtxt(tmp_path / "reference/cryst.bands")[:, 1:]
    assert np.max(np.abs(ours - reference)) < 0.01
    assert np.max(np.abs(python_bands - ours)) < 0.01


def test_fit_rejects_cutoff_without_force_constants():
    """A cutoff below the nearest-neighbour distance yields an empty fit."""
    from ase.build import bulk

    cryst = bulk("Cu", "fcc", a=3.6, cubic=True).repeat((2, 2, 2))
    rng = np.random.default_rng(7)
    u = rng.normal(size=(1, len(cryst), 3)) * 0.01
    u -= u.mean(axis=1, keepdims=True)
    f = rng.normal(size=(1, len(cryst), 3)) * 0.01
    with pytest.raises(ValueError, match="no force constants"):
        fit(cryst, u, f, cutoff=1.0)


def test_coordination_shells_follow_alm_kind_order():
    """Shell radii use ALM's first-appearance species order, not Z order."""
    from ase import Atoms

    from hecss.alm import _coordination_shells

    a = 3.905
    base = Atoms(
        "SrTiO3",
        scaled_positions=[
            (0, 0, 0), (0.5, 0.5, 0.5), (0.5, 0.5, 0),
            (0.5, 0, 0.5), (0, 0.5, 0.5),
        ],
        cell=[(a, 0, 0), (0, a, 0), (0, 0, a)],
        pbc=True,
    )
    sc = base.repeat((2, 2, 2))
    # ALM orders species by first appearance: Sr (38), Ti (22), O (8).
    assert list(dict.fromkeys(sc.get_atomic_numbers().tolist())) == [38, 22, 8]
    radii = _coordination_shells(sc, n_shells=1)
    assert radii[0, 0] == pytest.approx(3.905)       # Sr-Sr
    assert radii[2, 2] == pytest.approx(2.761, abs=1e-3)  # O-O


def test_integer_cutoff_passes_the_order_axis_to_alm(sic, dfset, monkeypatch):
    """Shell cutoffs use ALM's documented (order, nkd, nkd) shape."""
    from hecss import alm

    seen = []
    original = alm.ALM.define

    def spy(self, maxorder, cutoff_radii=None, **kwargs):
        seen.append(np.asarray(cutoff_radii).shape)
        return original(self, maxorder, cutoff_radii=cutoff_radii, **kwargs)

    monkeypatch.setattr(alm.ALM, "define", spy)
    u = np.stack([config[2] for config in dfset])
    f = np.stack([config[3] for config in dfset])
    alm.fit(sic, u, f, cutoff=2)
    assert seen == [(1, 2, 2)]
