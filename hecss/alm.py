"""ALM force constants adapter.

The fit is performed on the supercell, as in the ALM CLI. ALM's HDF5 output
carries cell-resolved force constants (primitive sublattice indices and the
Cartesian displacement of each pair); those entries are expanded here into a
primitive-cell dynamical matrix, so phonon frequencies can be computed without
calling the ANPHON executable.

ALM 2.0's public ``get_fc`` arrays alone are not enough: their compact array
differs from the cell-resolved values written by ALM itself (verified on SiC).
The HDF5 writer resolves ALM's internal primitive/supercell mapping; h5py is
already a dependency of alamode-python, so this adds no extra install.
"""


import tempfile
import warnings
from pathlib import Path

import ase.units as un
import h5py
import numpy as np
import spglib
from scipy.constants import c, m_u, pi
from scipy.constants import e as e_charge

from hecss.util import get_cell_data

try:
    from alm import ALM
except ImportError as exc:
    raise ModuleNotFoundError(
        "ALM Python module was not found. Install it with `pip install hecss[ifc]`, "
        "or use the conda-forge `alm` package."
    ) from exc

FC_CONV = un.Ry / un.Bohr**2
FREQ_CONV = np.sqrt(e_charge / (1e-20 * m_u)) / (2 * pi * c * 100)


def _coordination_shells(cryst, n_shells=1):
    """Compute cutoff radii for given number of coordination shells.

    Returns array of shape (nkd, nkd) with cutoff distances in Angstrom.
    """
    from ase.neighborlist import neighbor_list
    nums = cryst.get_atomic_numbers()
    # ALM's _kind_names follow the first appearance of each species.
    species = list(dict.fromkeys(nums.tolist()))
    nkd = len(species)
    i, j, d = neighbor_list('ijd', cryst, 20.0)  # large enough to capture all shells
    radii = np.zeros((nkd, nkd))
    for si, a in enumerate(species):
        for sj, b in enumerate(species):
            mask = (nums[i] == a) & (nums[j] == b)
            if mask.any():
                dists = np.unique(np.round(d[mask], 6))
                if len(dists) >= n_shells:
                    radii[si, sj] = dists[n_shells - 1]
                else:
                    radii[si, sj] = dists[-1]
            else:
                radii[si, sj] = -1.0
    return radii


def fit(cryst, u, f, cutoff=-1.0, asr=True):
    """Fit harmonic force constants on the supercell.

    Returns ``(phi, fc)``: the 3N x 3N force constants in eV/Angstrom^2 and the
    cell-resolved primitive force constants read back from ALM's HDF5 output.
    Set ``asr=False`` for the on-site bootstrap model, which must not obey the
    acoustic sum rule.

    Parameters
    ----------
    cutoff : int or float
        If int > 0: number of coordination shells to include.
        If float > 0: fixed cutoff radius in Angstrom for all species pairs.
        If float <= 0: no cutoff (all pairs included).
    """
    nkd = len(set(cryst.get_atomic_numbers()))
    if isinstance(cutoff, int) and cutoff > 0:
        # ALM expects cutoff_radii with a leading order axis, even for a
        # harmonic (maxorder=1) fit.  _coordination_shells returns the
        # species-pair matrix, so add the order axis explicitly.
        radii = _coordination_shells(cryst, n_shells=cutoff)[None, :, :]
    elif isinstance(cutoff, (int, float)) and cutoff > 0:
        radii = np.full((1, nkd, nkd), float(cutoff))
    else:
        radii = np.full((1, nkd, nkd), -1.0)

    with ALM(
        cryst.get_cell(),
        cryst.get_scaled_positions(),
        cryst.get_atomic_numbers(),
        length_unit="angstrom",
        force_unit="eV/angstrom",
    ) as a:
        if not asr:
            a.set_constraint(translation=False)
        a.define(1, cutoff_radii=radii, symmetrization_basis="Lattice")
        a.displacements = np.asarray(u)
        a.forces = np.asarray(f)
        a.optimize(solver="dense")
        values, indices = a.get_fc(1, mode="all", permutation=True)
        phi = np.zeros((3 * len(cryst), 3 * len(cryst)))
        np.add.at(phi, (indices[:, 0], indices[:, 1]), values * FC_CONV)
        if not np.any(np.abs(phi) > np.finfo(float).eps):
            raise ValueError(
                "Harmonic fit produced no force constants: the cutoff is "
                "probably shorter than the nearest-neighbour distance. "
                "Increase cutoff or use an integer number of shells."
            )
        forces = np.asarray(f).reshape(len(f), -1)
        displacements = np.asarray(u).reshape(len(u), -1)
        residual = np.linalg.norm(forces + displacements @ phi) / max(
            np.linalg.norm(forces), np.finfo(float).tiny
        )
        if residual > 1.0:
            warnings.warn(
                f"Harmonic fit reproduces the input forces poorly "
                f"(relative residual {residual:.3f}); check units and cutoff.",
                RuntimeWarning,
                stacklevel=2,
            )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "fc.h5"
            a.save_fc(str(path), format="alamode_h5")
            with h5py.File(path) as h:
                group = h["ForceConstants/Order2"]
                fc = {key: group[key][:] for key in
                      ("force_constant_values", "atom_indices", "coord_indices", "shift_vectors")}
                fc["elements"] = h["PrimitiveCell/elements"][:]
    return phi, fc


def primitive_lattice(cryst):
    """Return the spglib primitive lattice (Angstrom) of the supercell."""
    lattice, _, _ = spglib.find_primitive(get_cell_data(cryst))
    return lattice


def _primitive_masses(fc):
    from ase.data import atomic_masses, atomic_numbers

    elements = [x.decode() if isinstance(x, bytes) else str(x) for x in fc["elements"]]
    return np.array([atomic_masses[atomic_numbers[symbol]] for symbol in elements], dtype=float)


def dispersion(fc, lattice, q_points):
    """Phonon frequencies in cm^-1 at fractional primitive q points.

    ``lattice`` is the primitive lattice in Angstrom; ``q_points`` are
    fractional coordinates in its reciprocal basis.
    """
    values = fc["force_constant_values"] * FC_CONV
    ij = fc["atom_indices"]
    ab = fc["coord_indices"]
    shifts = fc["shift_vectors"] * un.Bohr
    masses = _primitive_masses(fc)
    rows = 3 * ij[:, 0] + ab[:, 0]
    columns = 3 * ij[:, 1] + ab[:, 1]
    scale = values / np.sqrt(np.outer(masses, masses))[ij[:, 0], ij[:, 1]]
    reciprocal = 2 * np.pi * np.linalg.inv(lattice).T
    frequencies = []
    for q in np.asarray(q_points):
        dynamic = np.zeros((3 * len(masses), 3 * len(masses)), complex)
        np.add.at(dynamic, (rows, columns), scale * np.exp(1j * shifts @ (q @ reciprocal)))
        eigenvalues = np.linalg.eigvalsh(dynamic)
        frequencies.append(np.sqrt(np.maximum(eigenvalues, 0)) * FREQ_CONV)
    return np.array(frequencies)


def model_energy(u, phi):
    """Harmonic model energy 1/2 u^T Phi u for one or more configurations."""
    displacements = np.asarray(u).reshape(-1, phi.shape[0])
    return 0.5 * np.einsum("mi,ij,mj->m", displacements, phi, displacements)
