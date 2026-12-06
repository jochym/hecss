"""Remote VASP integration tests using ssh/scp and a SLURM submission host.

The tests invoke the wrapper in ``example/scripts/hecss-vasp-remote`` through
the normal ASE ``command`` hook, so no HECSS code path is specialised for the
remote host. Configure the environment before running them:

    HECSS_VASP_REMOTE_HOST=cluster HECSS_VASP_REMOTE_BASE=/scratch/me/hecss \
    HECSS_VASP_REMOTE_RUN=/scratch/me/bin/run-vasp \
        pytest -m vasp -k remote

``HECSS_VASP_REMOTE_BASE`` must exist on the host. The tests are skipped when
it is not configured or ssh/scp are unavailable. Every calculation uses a
2x2x2 k-point grid to keep the queue time short.
"""

import os
import shlex
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
WRAPPER = ROOT / "example/scripts/hecss-vasp-remote"
STRUCTURE = ROOT / "example/VASP_3C-SiC/1x1x1/sc_1x1x1"


def configured():
    return bool(
        os.environ.get("HECSS_VASP_REMOTE_HOST")
        and os.environ.get("HECSS_VASP_REMOTE_BASE")
        and os.environ.get("HECSS_VASP_REMOTE_RUN")
        and shutil.which("ssh")
        and shutil.which("scp")
        and WRAPPER.is_file()
    )


pytestmark = [
    pytest.mark.vasp,
    pytest.mark.skipif(not configured(), reason="remote SLURM VASP is not configured"),
]


def remote_command():
    return f"{shlex.quote(sys.executable)} {shlex.quote(str(WRAPPER))}"


def test_remote_single_point(tmp_path):
    from ase.calculators.vasp import Vasp
    from ase.io import read

    task = tmp_path / "single"
    task.mkdir()
    shutil.copyfile(STRUCTURE / "POTCAR", task / "POTCAR")
    atoms = read(STRUCTURE / "POSCAR")
    atoms.calc = Vasp(directory=str(task), command=remote_command(),
                      nsw=0, kpts=(2, 2, 2))
    energy = atoms.get_potential_energy()
    assert np.isfinite(energy)
    assert atoms.get_forces().shape == (len(atoms), 3)
    assert (task / "vasprun.xml").exists()


def test_remote_canonical_pipeline(tmp_path, monkeypatch):
    from ase.calculators.vasp import Vasp
    from ase.io import read

    from hecss.pipeline import run
    from hecss.util import load_dfset

    # The wrapper copies POTCAR into every per-task directory.
    monkeypatch.setenv("HECSS_VASP_REMOTE_POTCAR", str(STRUCTURE / "POTCAR"))
    cryst = read(STRUCTURE / "POSCAR")

    def factory():
        return Vasp(command=remote_command(), nsw=0, kpts=(2, 2, 2))

    result = run(
        cryst, factory, 300.0, cutoff=2.0, n_train=1, n_eval=2, n_out=2,
        seed=1, max_blocks=0, energy0=-100.0,
        directory=str(tmp_path / "WORK"), output=str(tmp_path / "DFSET.dat"),
        verbose=False,
    )
    assert np.all(np.isfinite(result["weights"]))
    assert len(load_dfset(result["output"])) == 2
