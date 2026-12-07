"""Milestone 2-3 tests: mode generator and reweighting."""

import ase.io
import ase.units as un
import numpy as np
import pytest

from hecss.alm import fit, model_energy
from hecss.generator import clipped_count, log_proposal_density, sample
from hecss.reweight import accumulate, systematic_resample, weights

EXAMPLE = "example/VASP_3C-SiC_calculated/2x2x2"


@pytest.fixture(scope="module")
def fitted():
    sc = ase.io.read(f"{EXAMPLE}/sc/CONTCAR")
    from hecss.util import load_dfset

    configs = load_dfset(f"{EXAMPLE}/T_300K/DFSET.dat")
    u = np.stack([c[2] for c in configs])
    f = np.stack([c[3] for c in configs])
    phi, _ = fit(sc, u, f)
    return sc, phi


def test_sample_covariance_and_com(fitted):
    _, phi = fitted
    temperature = 300.0
    u, energy, log_q, spectral = sample(phi, temperature, 20000, rng=np.random.default_rng(4))
    assert np.allclose(u.mean(axis=1), 0.0, atol=1e-10)
    assert np.allclose(energy, model_energy(u, phi))
    covariance = np.cov(u, rowvar=False)
    eigenvalues, vectors, is_translation = spectral
    finite = ~is_translation
    # pinv(phi) includes the translation modes, which are only numerically zero.
    reference = (
        temperature * un.kB
        * (vectors[:, finite] * (1 / eigenvalues[finite]))
        @ vectors[:, finite].T
    )
    assert np.linalg.norm(covariance - reference) / np.linalg.norm(reference) < 0.15
    assert np.count_nonzero(is_translation) == 3
    assert np.all(eigenvalues[is_translation] == 0.0)
    assert np.all(eigenvalues[~is_translation] > 0.0)
    assert len(log_q) == len(u)


def test_energy_and_logq_relation(fitted):
    _, phi = fitted
    temperature = 300.0
    u, energy, log_q, _ = sample(phi, temperature, 5, rng=np.random.default_rng(5))
    kT = temperature * un.kB
    assert np.allclose(energy / kT + log_q, np.full(5, log_q[0] + energy[0] / kT))
    sigma = 0.015
    onsite_log_q = log_proposal_density(u, sigma)
    assert np.all(np.isfinite(onsite_log_q))


def test_canonical_weights_are_uniform_for_perfect_model():
    rng = np.random.default_rng(6)
    u = rng.normal(size=(20, 3 * 4))
    phi = np.eye(3 * 4)
    energy_model = model_energy(u, phi)
    kT = 300 * un.kB
    log_q = -energy_model / kT
    dataset = []
    accumulate(dataset, u.reshape(20, 4, 3), (-u @ phi).reshape(20, 4, 3),
               energy_model, log_q, energy_model)
    w, ess = weights(dataset, 300.0, policy="canonical")
    assert np.allclose(w, np.ones(20))
    assert ess == pytest.approx(20.0)


def test_policies_and_resampling():
    rng = np.random.default_rng(7)
    u = rng.normal(size=(10, 2, 3))
    energies = rng.normal(size=10)
    model = energies * 0.9
    log_q = -rng.normal(size=10)
    forces = rng.normal(size=(10, 2, 3))
    dataset = []
    accumulate(dataset, u, forces, energies, log_q, model, block=0)
    accumulate(dataset, u, forces, energies + 0.2, log_q, model, block=1)
    canonical, _ = weights(dataset, 300.0, policy="canonical")
    coverage1, _ = weights(dataset, 300.0, policy="coverage", tau=1.0)
    coverage2, _ = weights(dataset, 300.0, policy="coverage", tau=2.0)
    last, _ = weights(dataset, 300.0, policy="canonical-last")
    assert len(canonical) == len(coverage1) == len(coverage2) == len(last) == 20
    assert np.all(last[:10] == 0) and np.all(last[10:] > 0)
    assert not np.allclose(canonical, coverage1)
    assert np.allclose(last[10:] / last[10:].sum(),
                       canonical[10:] / canonical[10:].sum())
    spread = lambda w: np.std(np.log(w[w > 0]))
    assert spread(coverage2) < spread(coverage1)
    multiplicities = systematic_resample(coverage2, 37, rng=rng)
    assert multiplicities.sum() == 37
    assert len(multiplicities) == len(coverage2)


def test_logq_includes_amplitude_normalization(fitted):
    _, phi = fitted
    dof = len(phi) - 3
    first = sample(phi, 300.0, 4, rng=np.random.default_rng(11), amplitude=1.0)
    second = sample(phi, 300.0, 4, rng=np.random.default_rng(11), amplitude=1.5)
    assert np.allclose(first[2] - second[2], dof * np.log(1.5))


def test_onsite_logq_excludes_translations():
    rng = np.random.default_rng(12)
    u = rng.normal(size=(5, 4, 3))
    u -= u.mean(axis=1, keepdims=True)
    sigma = 0.015
    expected = (-0.5 * np.sum(u.reshape(5, -1) ** 2, axis=1) / sigma**2
                - 0.5 * 9 * np.log(2 * np.pi * sigma**2))
    assert np.allclose(log_proposal_density(u, sigma), expected)


def test_systematic_resample_zero_weights_and_zero_count():
    multiplicities = systematic_resample(np.zeros(4), 8, rng=np.random.default_rng(1))
    assert len(multiplicities) == 4
    assert multiplicities.sum() == 8
    assert np.array_equal(systematic_resample(np.ones(3), 0), np.zeros(3, dtype=int))


def test_accumulate_coerces_scalar_energy_and_logq():
    dataset = []
    accumulate(dataset, np.zeros((3, 2, 3)), np.zeros((3, 2, 3)),
               1.5, -2.0, None, block=0)
    record = dataset[0]
    assert np.array_equal(record["energy"], np.full(3, 1.5))
    assert np.array_equal(record["log_q"], np.full(3, -2.0))
    w, ess = weights(dataset, 300.0)
    assert len(w) == 3
    assert np.isfinite(ess)


def test_coverage_weights_keep_bootstrap_records():
    dataset = []
    accumulate(dataset, np.zeros((1, 2, 3)), np.zeros((1, 2, 3)),
               np.array([1.0]), np.zeros(1), None, block=0)
    accumulate(dataset, np.zeros((2, 2, 3)), np.zeros((2, 2, 3)),
               np.array([1.1, 1.2]), np.zeros(2), np.zeros(2), block=1)
    with pytest.warns(RuntimeWarning, match="bootstrap batch"):
        w, ess = weights(dataset, 300.0, policy="coverage")
    assert w[0] == pytest.approx(3.0)
    assert np.all(w[1:] < 1e-10)
    assert ess == pytest.approx(1.0)
    assert systematic_resample(w, 5).sum() == 5


def test_systematic_resampling_uses_one_offset():
    w = np.array([1.0, 2.0, 3.0])
    rng = np.random.default_rng(4)
    offset = np.random.default_rng(4).random()
    cdf = np.cumsum(w) / w.sum()
    positions = (np.arange(7) + offset) / 7
    expected = np.bincount(np.searchsorted(cdf, positions), minlength=len(w))
    assert np.array_equal(systematic_resample(w, 7, rng=rng), expected)


def test_systematic_resampling_warns_for_degenerate_weights():
    with pytest.warns(RuntimeWarning, match="uniform resampling"):
        result = systematic_resample(np.zeros(3), 6, rng=np.random.default_rng(1))
    assert result.sum() == 6


def test_coverage_policy_warns_for_records_without_model():
    dataset = []
    accumulate(dataset, np.zeros((1, 2, 3)), np.zeros((1, 2, 3)),
               np.array([1.0]), np.zeros(1), None, block=0)
    accumulate(dataset, np.zeros((2, 2, 3)), np.zeros((2, 2, 3)),
               np.array([1.1, 1.2]), np.zeros(2), np.zeros(2), block=1)
    with pytest.warns(RuntimeWarning, match="bootstrap batch"):
        w, ess = weights(dataset, 300.0, policy="coverage")
    assert np.all(np.isfinite(w))
    assert ess > 0


def test_clipped_count_reports_unstable_non_translation_modes():
    phi = np.diag([-3.0, -2.0, -1.0, -0.5, 2.0, 3.0])
    # Projected onto the non-translation subspace: one negative mode and one
    # flat mode both need the PSD floor.
    assert clipped_count(phi) == 2
    assert clipped_count(np.eye(6)) == 0


def test_sample_stays_orthogonal_to_uniform_translations():
    nat = 3
    phi = np.diag(np.arange(1, 3 * nat + 1, dtype=float))
    u, _, _, (eigenvalues, _, is_translation) = sample(
        phi, 300.0, 50, rng=np.random.default_rng(0))
    assert np.allclose(u.reshape(-1, nat, 3).sum(axis=1), 0.0, atol=1e-10)
    assert np.all(eigenvalues[is_translation] == 0.0)
    assert np.all(eigenvalues[~is_translation] > 0.0)


def test_weights_reject_nonpositive_tau():
    with pytest.raises(ValueError, match="tau must be finite and positive"):
        weights([], 300.0, policy="coverage", tau=0.0)
    with pytest.raises(ValueError, match="tau must be finite and positive"):
        weights([], 300.0, policy="coverage", tau=-1.0)
    with pytest.raises(ValueError, match="tau must be finite and positive"):
        weights([], 300.0, policy="coverage", tau=np.inf)
