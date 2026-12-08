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

## Running VASP on a remote host

When VASP runs on a submission host, use `example/scripts/hecss-vasp-remote`
as the ASE `Vasp` command. The host already has a script that runs VASP in the
directory from which it is called; the wrapper:

1. creates a unique staging directory on the host;
2. syncs INCAR, POSCAR, KPOINTS, POTCAR and optional restart files there;
3. executes `HECSS_VASP_REMOTE_RUN` in that directory over ssh and waits for
   that command to return;
4. syncs the results back and removes the remote directory on success.

`HECSS_VASP_REMOTE_RUN` must block until VASP finishes (add `-- -W` if your
script forwards sbatch options). The wrapper does **not** wait for
`vasprun.xml` by default: a failed job that never wrote it is reported as soon
as the remote command returns. Set `HECSS_VASP_REMOTE_WAIT_XML=1` only for an
asynchronous submission command that returns before VASP is done; in that
mode the wrapper polls for a closed `vasprun.xml` up to
`HECSS_VASP_REMOTE_TIMEOUT`. Set `HECSS_VASP_REMOTE_DEBUG=1` to print staged
paths and stage timings to stderr when diagnosing a remote run.

Set `HECSS_VASP_REMOTE_HOST` (ssh alias), `HECSS_VASP_REMOTE_BASE` (existing
staging directory) and `HECSS_VASP_REMOTE_RUN` (the full host command line; `{job_name}` is replaced
by the task directory name, useful with `-J`). For
the canonical sampler also set `HECSS_VASP_REMOTE_POTCAR`
and `HECSS_VASP_REMOTE_INPUT_DIR` containing KPOINTS, since every DFT task
gets a fresh directory. Transfers use rsync by default; set
`HECSS_VASP_REMOTE_TRANSFER=scp` on a host without rsync. See
`example/scripts/README.md` for the full variable list and a worked example.

```bash
export HECSS_VASP_REMOTE_HOST=cluster
export HECSS_VASP_REMOTE_BASE=/scratch/me/hecss
export HECSS_VASP_REMOTE_RUN="/usr/local/bin/run-vasp6 -J {job_name} -q blade2,blade1 -N 1 -p 64"
export HECSS_VASP_REMOTE_POTCAR=$PWD/POTCAR
export HECSS_VASP_REMOTE_INPUT_DIR=$PWD/vasp-inputs  # contains KPOINTS

hecss_canonical sc/CONTCAR -T 300 -C VASP \
  -c "$PWD/example/scripts/hecss-vasp-remote" -N 2 --n-train 1 -s 1
```

The integration tests in `tests/test_vasp_remote.py` exercise a single
single-point calculation and a small canonical run through this path:

```bash
HECSS_VASP_REMOTE_HOST=cluster HECSS_VASP_REMOTE_BASE=/scratch/me/hecss \
HECSS_VASP_REMOTE_RUN=/scratch/me/bin/run-vasp \
  pytest -m vasp -k remote
```

They are skipped unless the host, base and run variables are set.
