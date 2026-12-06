"""Remote VASP integration tests using the wrapper on a remote host.

The tests run through the same command hook used by ASE, so no HECSS code
path is specialised for the remote host. Configure the environment before
running them; they are skipped when it is incomplete:

    HECSS_VASP_REMOTE_HOST=sci HECSS_VASP_REMOTE_BASE=/scratch/me/hecss \
    HECSS_VASP_REMOTE_RUN="/usr/local/bin/run-vasp6 -q small -N 1 -p 16 -- -W" \
        pytest -m vasp -k remote

``HECSS_VASP_REMOTE_BASE`` must exist on the host. The pipeline test also
needs ASE pseudopotentials (``VASP_PP_PATH``) and a local POTCAR source; it is
skipped without them. These tests are marked ``vasp`` and never run in the
default suite.
"""

import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
WRAPPER = ROOT / "example/scripts/hecss-vasp-remote"
STRUCTURE = ROOT / "example/VASP_3C-SiC/1x1x1/sc_1x1x1"
INPUTS = ("INCAR", "KPOINTS", "POSCAR", "POTCAR")


def configured():
    return bool(
        os.environ.get("HECSS_VASP_REMOTE_HOST")
        and os.environ.get("HECSS_VASP_REMOTE_BASE")
        and os.environ.get("HECSS_VASP_REMOTE_RUN")
        and shutil.which("ssh")
        and (shutil.which("rsync") or shutil.which("scp"))
        and WRAPPER.is_file()
    )


pytestmark = [
    pytest.mark.vasp,
    pytest.mark.skipif(not configured(), reason="remote VASP host is not configured"),
]


def remote_command():
    return f"{shlex.quote(sys.executable)} {shlex.quote(str(WRAPPER))}"


def test_remote_single_point(tmp_path):
    """One 1x1x1 calculation is staged, run and synced back by the wrapper."""
    task = tmp_path / "sc"
    task.mkdir()
    for name in INPUTS:
        shutil.copyfile(STRUCTURE / name, task / name)

    subprocess.run([sys.executable, str(WRAPPER)], cwd=task, check=True,
                   timeout=600)

    assert (task / "vasprun.xml").exists()
    from ase.io import read

    atoms = read(task / "vasprun.xml")
    assert np.isfinite(atoms.get_potential_energy())
    assert atoms.get_forces().shape == (len(atoms), 3)


@pytest.mark.skipif(not os.environ.get("VASP_PP_PATH"),
                    reason="ASE pseudopotentials are required for the pipeline test")
def test_remote_canonical_pipeline(tmp_path):
    from ase.calculators.vasp import Vasp
    from ase.io import read

    from hecss.pipeline import run
    from hecss.util import load_dfset

    cryst = read(STRUCTURE / "POSCAR")

    def factory():
        return Vasp(command=remote_command(), nsw=0, kpts=(2, 2, 2))

    result = run(
        cryst, factory, 300.0, cutoff=3.0, n_train=1, n_eval=2, n_out=2,
        seed=1, max_blocks=0, energy0=None,
        directory=str(tmp_path / "WORK"), output=str(tmp_path / "DFSET.dat"),
        verbose=False,
    )
    assert np.all(np.isfinite(result["weights"]))
    assert len(load_dfset(result["output"])) == 2
