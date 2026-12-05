# CLI

> The command line interface for the HECSS sampler

## Setup

Install the package and activate your virtual environment:

```bash
$ pip install hecss
```

Every transcript below is generated from a real command by `python docs/gen_cli_examples.py`;
relative paths are to the repository root. Contributors can verify that the
transcripts and figures are current with
`python docs/gen_cli_examples.py --check`.

The sampling commands need VASP and a `./run-calc` wrapper (described below).
The post-processing commands run on the data shipped in `example/` without
VASP, so their output and plots are reproduced here.

## Command line hecss sampler

The sampler is installed as the `hecss_sampler` command:

--8<-- "docs/_generated/cli/sampler_version.txt"

--8<-- "docs/_generated/cli/sampler_help.txt"

To use it you need to prepare:

1. A `run-calc` script that starts the VASP calculation. Copy the example at
   `example/scripts/run-calc.example` to `./run-calc` in the root of your
   project tree.

```bash
#!/bin/bash

# This script should run vasp in current directory
# and wait for the run to finish.
#
# A generic line using SLURM would look like this:
#
# sbatch [job_params] -W vasp_running_script
#
# The "-W" param makes the sbatch command wait for the job to finish.


JN=`pwd`
JN=`basename ${JN}`

# Partition of the cluster
PART=small

# Number of nodes
N=1

# Number of MPI tasks
ntask=64

# Name the job after directory if no label is passed as first argument
if [ "${1}." != "." ]; then
  JN=${1}
fi

sbatch -W -J ${JN} -p $PART -N $N -n $ntask run-vasp-script
```

2. A directory with fully converged and optimized supercell structure which can be read in by the ASE `Vasp(restart=...)` command

3. A directory for the generated samples.

The directory tree may look like this:

```
my_project ----- sc
             |
             +-- T_100
             |
             +-- T_200
             |
             +-- ...
             |
             +-- run-calc
```

You execute the sampler from the `my_project` directory (remember to activate your virtual environment first). Generation of N=30 samples at T=100K:

```bash
~$ cd my_project
~$ hecss_sampler -W T_100 -T 100 -N 30 -c ./run-calc sc/CONTCAR
```

The above command will put the generated samples inside the `T_100` directory, together with the DFSET file with displacement-force data extracted from the calculation. The calculation may take a long time. Thus it is advisable to execute the hecss command inside `screen` (or some similar terminal multiplexer) to prevent the break of the calculation in case of session disconnection. The `hecss` command shows a progress to guide you through the calculation (ETA, time/it, data about last sample etc.). A real run is machine dependent, so its progress output is not captured here; use `--help` above for the full option list.

## Width scale estimation

Calling the sampler with N=0 runs only width scale (eta) estimation procedure for the temperature range 0-T Kelvin. The calculated value may be used as the -w parameter in subsequent calculations. Possibly even for temperatures outside of this range. Passing `-w` explicitly disables this estimation.

```bash
~$ hecss_sampler -W TMP/cli -T 1000 -N 0 -e 10 -k 0 -c ./run-calc.sh example/VASP_3C-SiC/1x1x1/sc_1x1x1/CONTCAR
```

## Calculating amplitude correction data

The amplitude correction data can be saved into the file (-s parameter) and used in subsequent calculations (see below). This will speed up the initial equilibration of the degrees of freedom. This will be merged with eta estimation in future versions.

```bash
~$ hecss_sampler -W TMP/cli -T 300 -N 10 -w 1.85 -c ./run-calc.sh -s scale.dat example/VASP_3C-SiC/1x1x1/sc_1x1x1/CONTCAR
```

## Calculate initial amplitude correction

By saving the amplitude correction coefficients into the file with `-s` option of the sampler we can initialise following calculations with proper relations of relative displacement amplitudes. This may be also used to continue the calculations with minimal startup overhead.

--8<-- "docs/_generated/cli/xscale_help.txt"

A short scale history is included with the docs, so the conversion itself can be demonstrated without VASP:

--8<-- "docs/_generated/cli/xscale_run.txt"

## Continue the calculation

```bash
~$ hecss_sampler -W TMP/cli -T 300 -N 10 -w 1.85 -c ./run-calc.sh -s scale.dat -a TMP/cli/iscale.dat example/VASP_3C-SiC/1x1x1/sc_1x1x1/CONTCAR
```

## Sampling re-shaping

The reshaper changes the sample set to any given temperature. The shipped DFSET file makes the example reproducible without VASP.

--8<-- "docs/_generated/cli/reshape_help.txt"

--8<-- "docs/_generated/cli/reshape_run.txt"

## Command line statistics monitoring

This simple command line interface to the statistics plotting function allows for quick monitoring of the running calculation. If the sixelplot package is installed it is even possible to plot hi-res plots in the remote terminal supporting sixel standard (e.g. mlterm, xterm on Linux, iterm2 on OSX).

--8<-- "docs/_generated/cli/stats_help.txt"

--8<-- "docs/_generated/cli/stats_plot.txt"

![Sample statistics from the shipped 1200 K DFSET file](../figures/cli-stats.png)

## Command line phonon monitoring

This simple command line interface to the phonon plotting function allows for quick monitoring of the phonon calculation. If the sixelplot package is installed it is even possible to plot hi-res plots in the remote terminal supporting sixel standard (e.g. mlterm, xterm on Linux, iterm2 on OSX).

--8<-- "docs/_generated/cli/bands_help.txt"

--8<-- "docs/_generated/cli/bands_plot.txt"

![Phonon bands from the shipped 300 K, 600 K and 3000 K data](../figures/cli-bands.png)

## Canonical configuration sampler: `hecss_canonical`

The recommended interface is the **fit → generate → reweight** canonical
sampler (`hecss.pipeline`). It replaces the legacy `hecss_sampler`
amplitude-feedback loop (`hecss.core.HECSS`, deprecated).

```bash
hecss_canonical FNAME -T 300 -W WORK -N 10 --cutoff 3 -C VASP -c ./runcalc.sh -s 666
```

- `FNAME` — converged/optimized **supercell** structure (e.g. `sc/CONTCAR`).
  Use a **≥2×2×2** cell; 1×1×1 is too small (underdetermined Φ, periodic
  aliasing, only Γ phonons → low ESS / high residual).
- `-W/--workdir`, `-T/--temp`, `-N/--nsamples` (`n_eval`, default 10),
  `--n-train` (2), `--n-out`, `--cutoff` (int shells / float Å, default 2),
  `-d/--dfset`, `-q/--quiet`, `-V`.
- `-C/--calc` `VASP`(default)/`EMT`/`Tersoff`/`KIM`; `-c/--command`;
  `--tersoff-file` (Tersoff); `--kim-model` (KIM); `--setups`-style VASP
  via `runcalc.sh`.
- `-k/--nwork N` — **parallel DFT workers** (`nwork`); each worker gets a
  fresh calculator clone + unique `calc/NNNN`. **Does not change results**
  at fixed `-s` seed.
- `-s/--seed N` — **required for reproducibility**. `seed=None` → not
  reproducible. Same seed+code+structure+`nwork`+inputs → identical
  `DFSET.dat`. k=1 ≡ k=N at fixed seed. VASP itself may still vary
  (`EDIFF`/`NPAR`/kpts/`runcalc.sh`); tighten for bit-reproducibility.
- `--weight-policy` `canonical`(default)/`coverage`/`canonical-last`;
  `--tau`; `--dft-budget`; `--energy0 E0` (skip E₀ DFT);
  `--restart` (use converged energy of existing VASP calculation as E0).
- Adaptive-refinement knobs `max_blocks=10`, `ess_threshold=0.5`,
  `force_threshold=0.3`. CLI exposes **`--max-blocks`, `--ess-threshold`,
  `--force-threshold`** (default `None` → `run()` default / restored
  checkpoint); on `--resume`, `max_blocks` is total *for this call*, and
  Stage 4 is skipped if already converged.

### Outputs

`WORK/DFSET.dat` (reweighted + multiplicities; `n_out`; per-atom `E/nat`;
`## workdir:`), `WORK/DFSET_raw.dat` (every unique sample once),
`WORK/DFSET.npz` (**checkpoint**), `WORK/calc/NNNN/`, progress
`[STAGE]/[BLOCK]/[DECIDE]/[INFO]`. Final `ESS`, `force residual`,
`DFT evaluations`. Legacy `hecss_sampler` unaffected.

### Continue a previous calculation (`.npz`, `--resume`)

```bash
hecss_canonical FNAME -W WORK -C VASP -c ./runcalc.sh \
  --resume WORK/DFSET.npz -N 10 -k 3 -s 666
```

or Python:

```python
from hecss.pipeline import resume_from_checkpoint
import ase.io

resume_from_checkpoint(
    "WORK/DFSET.npz", calculator,
    cryst=ase.io.read("sc/CONTCAR"),     # REQUIRED; not in checkpoint
    n_eval=10, nwork=3, seed=666,
    output="WORK/DFSET.dat", directory="WORK",
)
```

- Checkpoint auto-saved as `DFSET.npz`. Restores `phi`, `fc`, accumulated
  dataset, `temperature`, `cutoff`, `nat`, `energy0`, `weight_policy`,
  `tau`, `n_eval`, `n_train`, `seed`, `ess_threshold`, `force_threshold`,
  `max_blocks`, `dft_budget`. **Only `nat`, not structure**; `cryst`/FNAME
  required. `None` → restored. `n_out` not stored.
- `max_blocks`=total for this resume; `nwork` supported; outputs
  `DFSET.dat`, `DFSET_raw.dat`, **new `.npz`** for chaining.
- **`-N` caveat:** CLI `-N` default 10 → on `--resume` without `-N`,
  `n_eval=10` overrides checkpoint; pass `-N`. `-s` omitted → restored
  seed; no-seed originals can't reproduce. `-k`.
- `--restart` (converged VASP energy used as E0) vs `--resume`
  (hecss `.npz`): independent; `--energy0` also skips E₀ and wins over
  `--restart`. Continues **Stage 4→5**.
- Background notes: [Canonical configuration sampler](../background.md#canonical-configuration-sampler-fit-generate-reweight).
