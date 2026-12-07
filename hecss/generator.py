"""Gaussian sampling of the canonical harmonic model in normal modes."""

import ase.units as un
import numpy as np
from scipy.linalg import null_space

from hecss.alm import model_energy

__all__ = ["prepare", "clipped_count", "sample", "log_proposal_density"]


def _translation_basis(nat):
    """Orthonormal uniform-translation vectors in the atom-major layout."""
    basis = np.zeros((3 * nat, 3))
    for axis in range(3):
        basis[axis::3, axis] = 1.0
    return np.linalg.qr(basis)[0]


def _spectrum(phi):
    """Raw eigenvalues, eigenvectors, translation mask and PSD floor.

    The three translations are returned first with zero eigenvalue and the
    remaining modes are diagonalised in their orthogonal complement, so every
    sample has zero net displacement and ``log_q`` matches the used space.
    """
    phi = np.asarray(phi, dtype=float)
    nat = phi.shape[0] // 3
    translations = _translation_basis(nat)
    complement = null_space(translations.T)
    eigenvalues, eigenvectors = np.linalg.eigh(complement.T @ phi @ complement)
    is_translation = np.zeros(3 * nat, dtype=bool)
    is_translation[:3] = True
    vectors = np.column_stack([translations, complement @ eigenvectors])
    eigenvalues = np.concatenate([np.zeros(3), eigenvalues])
    floor = max(np.max(np.abs(eigenvalues)) * 1e-8, 1e-8)
    return eigenvalues, vectors, is_translation, floor


def prepare(phi):
    """Project Phi onto PSD, identify translations and return its spectral data.

    Returns ``(eigenvalues, eigenvectors, is_translation)`` in eV/Angstrom^2.
    The three uniform translations are set to zero; all other modes are
    diagonalised in the subspace orthogonal to them.
    """
    eigenvalues, eigenvectors, is_translation, floor = _spectrum(phi)
    eigenvalues = np.where(is_translation, 0.0, np.maximum(eigenvalues, floor))
    return eigenvalues, eigenvectors, is_translation


def clipped_count(phi):
    """Number of non-translation modes clipped to the PSD floor by :func:`prepare`."""
    eigenvalues, _, is_translation, floor = _spectrum(phi)
    return int(np.count_nonzero(eigenvalues[~is_translation] < floor))


def sample(phi, temperature, count, rng=None, amplitude=1.0):
    """Draw ``count`` configurations from p(u) proportional to exp(-U0/kBT).

    Returns ``(u, energy_model, log_q, spectral)`` where ``log_q`` is the log
    proposal density of each configuration in the (3N-3)-dimensional mode
    space, and ``spectral`` is the tuple returned by :func:`prepare`.
    """
    spectral = prepare(phi)
    eigenvalues, eigenvectors, is_translation = spectral
    rng = np.random.default_rng() if rng is None else rng
    scale = np.zeros_like(eigenvalues)
    finite = ~is_translation
    scale[finite] = np.sqrt(temperature * un.kB / eigenvalues[finite]) * amplitude
    z = rng.normal(size=(count, len(eigenvalues)))
    u = (z * scale) @ eigenvectors.T
    energy = model_energy(u, phi)
    log_norm = 0.5 * np.sum(np.log(2 * np.pi * temperature * un.kB / eigenvalues[finite]))
    log_norm += np.count_nonzero(finite) * np.log(amplitude)
    log_q = -0.5 * np.sum(z[:, finite] ** 2, axis=1) - log_norm
    return u, energy, log_q, spectral


def log_proposal_density(u, sigma):
    """Log density of an on-site Gaussian proposal with width ``sigma`` (Angstrom).

    Used for the stage-1a configurations, which are drawn from a fixed-width
    Gaussian rather than from a canonical harmonic model.
    """
    displacements = np.asarray(u).reshape(len(u), -1)
    dimension = displacements.shape[1] - 3
    log_norm = 0.5 * dimension * np.log(2 * np.pi * sigma**2)
    return -0.5 * np.sum(displacements**2, axis=1) / sigma**2 - log_norm
