# VASP helper scripts

Two scripts support VASP calculations from this repository.

## `run-calc.example`

A minimal local SLURM wrapper for `hecss_sampler` / `hecss_canonical`. Copy it
to `./run-calc` in your project, edit the partition and task count, and pass
`-c ./run-calc` to the CLI. It calls `sbatch -W` in the current directory and
waits for the job to finish.

## `hecss-vasp-remote` and `vasp-remote.job.example`

`hecss-vasp-remote` runs one VASP calculation on a remote SLURM submission
host. It is passed to ASE as the calculator command, so no HECSS code needs to
know about the remote host. Each calculation is handled in five steps:

1. the ASE calculator writes INCAR, POSCAR, KPOINTS and POTCAR in the local
   per-task directory;
2. inputs are copied with `scp` to a unique directory created with
   `mktemp -d -p <base> hecss-<task>-XXXXXXXX` on the host;
3. a job script is rendered from `vasp-remote.job.example` and submitted with
   `sbatch -W`, which blocks until the job ends — or, if
   `HECSS_VASP_REMOTE_RUN` is set, that ready-made command is run over ssh
   instead, with no job template and no `sbatch`;
4. all result files, including `vasprun.xml` and the SLURM logs, are copied
   back into the local task directory;
5. the remote directory is removed on success. On failure it is kept, its path
   is printed, and whatever was produced is still copied back for diagnosis.

SSH and the selected copy tool are invoked non-interactively
(`BatchMode=yes`, `ConnectTimeout=10`) with explicit timeouts. Key-based
authentication is assumed.

rsync is used by default for both upload and copy-back: it skips unchanged
files and resumes interrupted transfers, which matters for large WAVECAR
files. Set `HECSS_VASP_REMOTE_TRANSFER=scp` to use scp instead, for example on
a host without rsync. The copy semantics are otherwise identical; rsync must
be installed on both machines for the default to work.

### Configuration

| Variable | Meaning | Default |
|---|---|---|
| `HECSS_VASP_REMOTE_HOST` | ssh alias of the submission host | required |
| `HECSS_VASP_REMOTE_BASE` | existing staging directory on that host | required |
| `HECSS_VASP_REMOTE_POTCAR` | local POTCAR copied into each task directory | none |
| `HECSS_VASP_REMOTE_INPUT_DIR` | local directory of extra inputs (e.g. KPOINTS) copied into each task directory | none |
| `HECSS_VASP_REMOTE_RUN` | ready-made host command, bypasses SLURM (see below) | none |
| `HECSS_VASP_REMOTE_JOB_TEMPLATE` | job template path | `vasp-remote.job.example` beside the script |
| `HECSS_VASP_REMOTE_SUBMIT` | submit command with `{script}` placeholder | `sbatch -W {script}` |
| `HECSS_VASP_REMOTE_PARTITION` | SLURM partition | `small` |
| `HECSS_VASP_REMOTE_NTASKS` | MPI tasks | `64` |
| `HECSS_VASP_REMOTE_TIME` | wall time | `00:30:00` |
| `HECSS_VASP_REMOTE_VASP` | VASP executable in the job script | `vasp` |
| `HECSS_VASP_REMOTE_INPUTS` | comma-separated input globs to upload | `INCAR,POSCAR,KPOINTS,POTCAR,WAVECAR,CHGCAR` |
| `HECSS_VASP_REMOTE_TRANSFER` | `rsync` or `scp` for both directions | `rsync` |
| `HECSS_VASP_REMOTE_TIMEOUT` | ssh/copy/submission timeout in seconds | `3600` |

The submit command must block until the job finishes. The job template uses
the placeholders `@JOB_NAME@`, `@PARTITION@`, `@NTASKS@`, `@TIME@`, `@WORKDIR@`
and `@VASP@`; edit it to load modules or change the `srun` invocation for your
cluster.

### Using an existing command on the submission host

If your site already provides a run command (a wrapper script, a queue
command other than `sbatch`, or a plain `mpirun` invocation), set
`HECSS_VASP_REMOTE_RUN` and the wrapper will execute it over ssh in the staged
directory. No job template is rendered and `HECSS_VASP_REMOTE_SUBMIT` is
ignored. Three shell-safe placeholders are available:

- `{workdir}` — the quoted remote staging directory;
- `{job_name}` — the quoted task directory name;
- `{vasp}` — the quoted value of `HECSS_VASP_REMOTE_VASP`.

```bash
export HECSS_VASP_REMOTE_HOST=cluster
export HECSS_VASP_REMOTE_BASE=/scratch/me/hecss
export HECSS_VASP_REMOTE_RUN='cd {workdir} && /usr/local/bin/run-vasp {vasp} -j {job_name}'
```

The command must wait for VASP to finish; the wrapper relies on its exit
status and on a resulting `vasprun.xml` before copying results back. The same
staging, copy-back and cleanup rules apply.

`HECSS_VASP_REMOTE_POTCAR` matters for the canonical sampler: every DFT task
gets a fresh directory, so the wrapper copies the POTCAR into each one before
uploading. ASE writes KPOINTS only when the calculator has a `kpts` setting;
the canonical CLI does not set one, so point `HECSS_VASP_REMOTE_INPUT_DIR` at
a directory containing KPOINTS when using the CLI.

### Usage from the CLI

```bash
export HECSS_VASP_REMOTE_HOST=cluster
export HECSS_VASP_REMOTE_BASE=/scratch/me/hecss
export HECSS_VASP_REMOTE_POTCAR=$PWD/POTCAR

hecss_canonical sc/CONTCAR -T 300 -C VASP \
  -c "$PWD/example/scripts/hecss-vasp-remote" \
  -N 2 --n-train 1 --cutoff 3 -s 1
```

The CLI appends its usual label argument to the command; the wrapper ignores
it and derives the job name from the task directory instead.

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
HECSS_VASP_REMOTE_POTCAR=/path/to/POTCAR \
pytest -m vasp -k remote
```

The two integration tests in `tests/test_vasp_remote.py` run a single-point
calculation and a small canonical pipeline through the wrapper. They are
skipped unless the host variables are set. Ordinary `pytest` runs never
contact the cluster.

An sshfs-based mode, where the task directory is already on the mounted
filesystem and only submission/wait remains, is not implemented yet.
