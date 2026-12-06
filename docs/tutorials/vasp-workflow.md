# VASP workflow

> VASP workflow demo.

These are tests for various aspects of the "typical" use with VASP calculator. At the same time this is an example of the typical VASP workflow with scan over multiple temperatures.

```python
# Import VASP calculator and unit modules
from ase.calculators.vasp import Vasp
from ase import units as un
from os.path import isfile
import os

# The sample generator, monitoring display and dfset writer
from hecss import HECSS
from hecss.util import write_dfset
from hecss.monitor import plot_stats

# Numerical and plotting routines
import numpy as np
from matplotlib import pyplot as plt
from collections import defaultdict
from tempfile import TemporaryDirectory
from glob import glob
```

```python
# Quick test using conventional unit cell
supercell = '1x1x1'
```

```python
# Slow more realistic test
supercell = '2x2x2'
```

```python
# Directory in which our project resides
base_dir = f'example/VASP_3C-SiC/{supercell}/'
calc_dir = TemporaryDirectory(dir='TMP')
```

```python
# Read the structure (previously calculated unit(super) cell)
# The command argument is specific to the cluster setup
calc = Vasp(label='cryst', directory=f'{base_dir}/sc_{supercell}/', restart=True)

# This just makes a copy of atoms object
# Do not generate supercell here - your atom ordering will be wrong!
cryst = calc.atoms.repeat(1)
```

```python
# Setup the calculator - single point energy calculation
# The details will change here from case to case
# We are using run-vasp from the current directory!
calc.set(directory=f'{calc_dir.name}/sc')
calc.set(command=f'{os.getcwd()}/run-calc "vasp_test"')
calc.set(nsw=0)
cryst.calc = calc
```

```python
print('Stress tensor: ', end='')
for ss in calc.get_stress()/un.GPa:
    print(f'{ss:.3f}', end=' ')
print('GPa')
```

```python
# Prepare space for the results.
# We use defaultdict to automatically
# initialize the items to empty list.
samples = defaultdict(lambda : [])

# Space for amplitude correction data
xsl = []
```

```python
# Build the sampler
hecss = HECSS(cryst, calc, 
              directory=calc_dir.name,
              w_search = True,
              pbar=True,
              )
```

```python
N = 5
m, s, xscl = hecss.estimate_width_scale(5, nwork=0)
wm = np.array(hecss._eta_list).T
y = np.sqrt((3*wm[1]*un.kB)/(2*wm[2]))
plt.plot(wm[1], y, '.');
x = np.linspace(0, 1.05*wm[1].max(), 2)
fit = np.polyfit(wm[1], y, 1)
plt.plot(x, np.polyval(fit, x), ':', label=f'{fit[1]:.4g} {fit[0]:+.4g} T')
plt.axhline(m, ls='--', label=f'{m:.4g}±{s:.4g}')
plt.axhspan(m-s, m+s, alpha=0.3)
plt.ylim(m-4*s, m+4*s)
plt.xlabel('Target temperature (K)')
plt.ylabel('width scale ($\\AA/\\sqrt{K}$)')
plt.legend();
```

![](../figures/05_vasp_workflow-1.png)

```python
# Desired number of samples and T list.
N = 30
T_list = (100, 200, 300)
for T in T_list:
    samples[T] += hecss.sample(T, N)
```

```python
# Plot the resulting distributions
for T in T_list:
    plot_stats(hecss.generate(samples[T]), sqrN=True)
```

![](../figures/05_vasp_workflow-2.png)

![](../figures/05_vasp_workflow-3.png)

![](../figures/05_vasp_workflow-4.png)

## Running VASP on a remote SLURM host

When VASP is available only on a submission host, use the wrapper at
`example/scripts/hecss-vasp-remote` as the ASE `Vasp` command. It:

1. copies INCAR, POSCAR, KPOINTS, POTCAR and optional restart files from the
   local per-task directory to a unique directory on the remote host with
   `scp`;
2. submits a SLURM job with `sbatch -W`, which blocks until the job ends — or
   runs a ready-made host command via `HECSS_VASP_REMOTE_RUN` instead;
3. copies all result files back (including `vasprun.xml` and the job logs);
4. removes the remote directory on success, or keeps it and prints its path
   on failure.

`HECSS_VASP_REMOTE_RUN` accepts the shell-safe placeholders `{workdir}`,
`{job_name}` and `{vasp}`, bypasses the job template and `sbatch`, and must
block until VASP finishes. See `example/scripts/README.md` for an example.

Nothing in `hecss/` is changed: the wrapper is just the calculator command,
so per-task directories and `nwork` keep working as before.

Required environment variables:

- `HECSS_VASP_REMOTE_HOST` — ssh alias of the submission host;
- `HECSS_VASP_REMOTE_BASE` — existing staging directory on that host;
- `HECSS_VASP_REMOTE_POTCAR` — local POTCAR, copied into each task directory
  (the canonical pipeline creates new directories for every DFT task);
- `HECSS_VASP_REMOTE_INPUT_DIR` — optional directory of extra inputs such as
  KPOINTS, also copied into each task directory.

Optional variables: `HECSS_VASP_REMOTE_RUN` (ready-made host command,
bypasses SLURM), `HECSS_VASP_REMOTE_JOB_TEMPLATE` (default is
`example/scripts/vasp-remote.job.example`), `HECSS_VASP_REMOTE_SUBMIT`
(default `sbatch -W {script}`, must block), `HECSS_VASP_REMOTE_PARTITION`,
`HECSS_VASP_REMOTE_NTASKS`, `HECSS_VASP_REMOTE_TIME`,
`HECSS_VASP_REMOTE_VASP`, `HECSS_VASP_REMOTE_INPUTS`,
`HECSS_VASP_REMOTE_TRANSFER` (`rsync` by default, or `scp`) and
`HECSS_VASP_REMOTE_TIMEOUT`. The job template uses the placeholders
`@JOB_NAME@`, `@PARTITION@`, `@NTASKS@`, `@TIME@`, `@WORKDIR@` and `@VASP@`.
Key-based, non-interactive ssh is assumed (`BatchMode=yes`).

```bash
export HECSS_VASP_REMOTE_HOST=cluster
export HECSS_VASP_REMOTE_BASE=/scratch/me/hecss
export HECSS_VASP_REMOTE_POTCAR=$PWD/POTCAR
hecss_canonical sc/CONTCAR -T 300 -C VASP \
  -c "$PWD/example/scripts/hecss-vasp-remote" -N 2 --n-train 1 -s 1
```

The integration tests in `tests/test_vasp_remote.py` exercise a single
single-point calculation and a small canonical run through this path:

```bash
HECSS_VASP_REMOTE_HOST=cluster HECSS_VASP_REMOTE_BASE=/scratch/me/hecss \
  pytest -m vasp -k remote
```

They are skipped unless the host variables are set. The sshfs variant is not
implemented yet; with a mounted filesystem the transfer steps would be
dropped and only the submission/wait step would remain.
