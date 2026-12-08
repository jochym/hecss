# VASP helper scripts

Two scripts support VASP calculations from this repository.

## `run-calc.example`

A minimal local SLURM wrapper for `hecss_sampler` / `hecss_canonical`. Copy it
to `./run-calc` in your project, edit the partition and task count, and pass
`-c ./run-calc` to the CLI.

## `hecss-vasp-remote`

Runs one VASP calculation on a remote host. It is passed to ASE as the
calculator command, so no HECSS code needs to know about the remote host.
The host already provides a script that runs VASP in the current directory;
the wrapper simply calls that script.

For each task it:

1. creates a unique directory with `mktemp -d -p <base> hecss-<task>-XXXXXXXX`
   on the host;
2. syncs the input files there (rsync by default, scp if selected);
3. runs `HECSS_VASP_REMOTE_RUN` in that directory over ssh and waits for it to
   return;
4. syncs everything back, including `vasprun.xml` if the job produced one;
5. removes the remote directory on success. On failure the directory is kept,
   its path is printed, and whatever was produced is still synced back.

SSH and the copy tool are invoked non-interactively (`BatchMode=yes`,
`ConnectTimeout=10`) with timeouts. Key-based authentication is assumed.

### Configuration

| Variable | Meaning | Default |
|---|---|---|
| `HECSS_VASP_REMOTE_HOST` | ssh alias of the submission host | required |
| `HECSS_VASP_REMOTE_BASE` | existing staging directory on that host | required |
| `HECSS_VASP_REMOTE_RUN` | full command line executed in the staged directory | required |
| `HECSS_VASP_REMOTE_TIMEOUT` | timeout for ssh, copy and waiting for results | `3600` |
| `HECSS_VASP_REMOTE_POTCAR` | local POTCAR copied into each task directory | none |
| `HECSS_VASP_REMOTE_INPUT_DIR` | local directory of extra inputs, e.g. KPOINTS | none |
| `HECSS_VASP_REMOTE_INPUTS` | comma-separated input globs to upload | `INCAR,POSCAR,KPOINTS,POTCAR,WAVECAR,CHGCAR` |
| `HECSS_VASP_REMOTE_TRANSFER` | `rsync` or `scp` for both directions | `rsync` |
| `HECSS_VASP_REMOTE_WAIT_XML` | poll for a closed `vasprun.xml` after the remote command returns | off |
| `HECSS_VASP_REMOTE_DEBUG` | print stage timings and paths to stderr | off |

`HECSS_VASP_REMOTE_RUN` is used verbatim — no templates, no placeholders.
Use an absolute path if the prepared script is not on `PATH`:

```bash
export HECSS_VASP_REMOTE_HOST=sci
export HECSS_VASP_REMOTE_BASE=/scratch/jochym/hecss
export HECSS_VASP_REMOTE_RUN="/usr/local/bin/run-vasp6 -J {job_name} -q blade2,blade1 -N 1 -p 64"
```

`HECSS_VASP_REMOTE_RUN` is the whole command line. The token `{job_name}` is
replaced with the local task directory name, so `-J {job_name}` gives a
different SLURM job name for each calculation. Everything else is used
verbatim. Add `-- -W` at the end if your script forwards options to `sbatch`
so the submission blocks until VASP finishes. That blocking command is the
completion signal in the default mode: a job that fails without writing
`vasprun.xml` is reported immediately. For an asynchronous submit command that
returns early, set `HECSS_VASP_REMOTE_WAIT_XML=1` to poll the staged directory
for a closed `vasprun.xml` up to `HECSS_VASP_REMOTE_TIMEOUT` seconds.

The canonical sampler creates a fresh directory for every DFT task, so set
`HECSS_VASP_REMOTE_POTCAR` to a local POTCAR. ASE writes KPOINTS only when the
calculator has a `kpts` setting; the canonical CLI does not set one, so point
`HECSS_VASP_REMOTE_INPUT_DIR` at a directory containing KPOINTS when using the
CLI.

### One task, from the CLI

```bash
rm -rf /tmp/hecss-one
mkdir -p /tmp/hecss-one
cd /tmp/hecss-one
cp /path/to/repo/example/VASP_3C-SiC/1x1x1/sc_1x1x1/{INCAR,POSCAR,KPOINTS,POTCAR} .
python /path/to/repo/example/scripts/hecss-vasp-remote
```

The wrapper runs from the current directory and writes the results there.
For a full sampler run:

```bash
export HECSS_VASP_REMOTE_POTCAR=/path/to/POTCAR
export HECSS_VASP_REMOTE_INPUT_DIR=/path/to/dir-with-KPOINTS

hecss_canonical sc/CONTCAR -T 300 -C VASP \
  -c /path/to/repo/example/scripts/hecss-vasp-remote \
  -N 2 --n-train 1 --cutoff 3 -s 1
```

### Usage from Python

```python
import sys

from ase.calculators.vasp import Vasp
from hecss.pipeline import run

command = f"{sys.executable} /path/to/hecss-vasp-remote"
factory = lambda: Vasp(command=command, nsw=0, kpts=(2, 2, 2))

result = run(cryst, factory, 300.0, cutoff=3.0, n_train=1, n_eval=2,
             seed=1, max_blocks=0, output="DFSET.dat")
```

### Testing the remote path

```bash
HECSS_VASP_REMOTE_HOST=cluster HECSS_VASP_REMOTE_BASE=/scratch/me/hecss \
HECSS_VASP_REMOTE_RUN=/scratch/me/bin/run-vasp \
HECSS_VASP_REMOTE_POTCAR=/path/to/POTCAR \
pytest -m vasp -k remote
```

The two integration tests in `tests/test_vasp_remote.py` run a single-point
calculation and a small canonical pipeline through the wrapper. They are
skipped unless the host, base and run variables are set. Ordinary `pytest`
runs never contact the cluster.
