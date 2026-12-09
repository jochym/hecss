# CLI

> The command line interface for the HECSS sampler

## Setup

Install the package and activate your virtual environment:

```bash
$ pip install "hecss[ifc]"
```

Every transcript below is generated from a real command by `python docs/gen_cli_examples.py`;
relative paths are to the repository root. Contributors can verify that the
transcripts and figures are current with
`python docs/gen_cli_examples.py --check`.

The sampling commands need VASP and a `./run-calc` wrapper (described below).
The post-processing commands run on the data in `example/` without VASP, so
their output and plots are reproduced here. `example/` is part of a source
checkout, not of the installed wheel; use your own structure and DFSET files
when running from an installation.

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
~$ hecss_sampler -W TMP/cli -T 1000 -N 0 -e 10 -k 0 -c ./run-calc example/VASP_3C-SiC/1x1x1/sc_1x1x1/CONTCAR
```

## Calculating amplitude correction data

The amplitude correction data can be saved into the file (-s parameter) and used in subsequent calculations (see below). This will speed up the initial equilibration of the degrees of freedom. This will be merged with eta estimation in future versions.

```bash
~$ hecss_sampler -W TMP/cli -T 300 -N 10 -w 1.85 -c ./run-calc -s scale.dat example/VASP_3C-SiC/1x1x1/sc_1x1x1/CONTCAR
```

## Calculate initial amplitude correction

By saving the amplitude correction coefficients into the file with `-s` option of the sampler we can initialise following calculations with proper relations of relative displacement amplitudes. This may be also used to continue the calculations with minimal startup overhead.

--8<-- "docs/_generated/cli/xscale_help.txt"

A short scale history is included with the docs, so the conversion itself can be demonstrated without VASP:

--8<-- "docs/_generated/cli/xscale_run.txt"

## Continue the calculation

```bash
~$ hecss_sampler -W TMP/cli -T 300 -N 10 -w 1.85 -c ./run-calc -s scale.dat -a TMP/cli/iscale.dat example/VASP_3C-SiC/1x1x1/sc_1x1x1/CONTCAR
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

--8<-- "docs/_generated/cli/canonical_version.txt"

--8<-- "docs/_generated/cli/canonical_help.txt"

```bash
hecss_canonical FNAME -T 300 -W WORK -N 10 --cutoff 3 -C VASP -c ./run-calc -s 666
```

- `FNAME` — converged/optimized **supercell** structure (e.g. `sc/CONTCAR`).
  Use a **≥2×2×2** cell; 1×1×1 is too small (underdetermined Φ, periodic
  aliasing, only Γ phonons → low ESS / high residual).
- `-W/--workdir`, `-T/--temp`, `-N/--nsamples/--n-eval` (target total
  production samples, default 10), `--n-train` (2),
  `--n-out/--ensemble-size`, `--cutoff` (int shells / float Å, default 2),
  `-d/--dfset`, `-q/--quiet`, `-V`. `-N` does not set the raw DFSET length;
  `DFSET_raw.dat` holds production and adaptive samples, while bootstrap and
  training samples go to `DFSET_burnin.dat` and are used only by the fit.
- `-C/--calc` `VASP`(default)/`EMT`/`Tersoff`/`KIM`; `-c/--command` points to
  the VASP wrapper; `--tersoff-file` (Tersoff); `--kim-model` (KIM). VASP
  input details (setups, smearing, convergence) belong in that wrapper.
- `-k/--nwork N` — **parallel DFT workers** (`nwork`); each worker gets a
  fresh calculator clone + unique `WORK/NNNN`. **Does not change results**
  at fixed `-s` seed.
- `-s/--seed N` — **required for reproducibility**. `seed=None` → not
  reproducible. With local calculators, the same seed, code, structure and
  inputs give identical `DFSET.dat` for any `nwork`. VASP runs may still vary
  (`EDIFF`, `NPAR`, k-points, wrapper); tighten those for reproducibility.
- `--weight-policy` `canonical`(default on a fresh run)/`coverage`/`canonical-last`
  (for `canonical-last` the ESS threshold applies to the active samples and a
  resumed `-N` top-up joins the active block);
  `--tau`; on `--resume` omitted policy options keep the checkpoint values;
  `--dft-budget`; `--energy0 E0` (override E₀; no E₀ DFT);
  `--recompute-e0`/`-R` (recompute E₀ step 0 instead of taking E₀ from `sc`).
  VASP reads the complete `sc` calculation and takes E₀ from it by default.
  A complete `sc` is required even with `--energy0`, `-R` or `--resume`: the
  calculator reads `sc` `INCAR`, `KPOINTS`, `POTCAR`, `CONTCAR`, `OUTCAR`
  and `vasprun.xml` to reproduce the DFT setup and structure.
  `--dft-budget` is a hard maximum; it must cover the E₀ reference, bootstrap,
  training and production stages, otherwise the run fails at startup.
- Adaptive-refinement knobs: `-A/--max-ablocks` (default 0; aliases
  `--max-blocks`, `--max-adaptive-blocks`), `--ess-threshold` (0.5),
  `--force-threshold` (0.3). `max_blocks` counts
  **additional adaptive blocks** — a fresh run also takes one production
  batch, and a resume adds up to that many new adaptive batches. Production
  top-up is controlled by `-N/--n-eval`, independently of `max_blocks`.
  All omitted options are restored from the checkpoint on resume, including
  `-A/--max-ablocks`, `-W/--workdir` and `-k/--nwork`. Stage 4 is skipped if
  already converged, `max_blocks` is 0, or the DFT budget is spent.

### Outputs

`WORK/DFSET.dat` (histogram-shaped ensemble + multiplicities; `n_out` entries
when set, otherwise about 4× the production batch with every sample kept;
per-atom `E/nat`; `## workdir:`), `WORK/DFSET_raw.dat` (production/adaptive
samples only; append-only: each successful DFT evaluation is written as soon as
it finishes; existing files are never truncated), `WORK/DFSET_burnin.dat`
(bootstrap + `n_train` training samples; append-only; excluded from ensemble
shaping, weighting and statistics),
`WORK/DFSET.npz` (checkpoint; rewritten atomically after the short-range fit
and after every successful production/adaptive evaluation), `WORK/NNNN/`,
progress
`[STAGE]/[BLOCK]/[DECIDE]/[INFO]`. Final `ESS`, `force residual`,
`DFT evaluations` (count of completed calculator calls, not reserved task
IDs). Legacy `hecss_sampler` unaffected.

A fresh run never reuses an existing `DFSET.dat`, `DFSET_raw.dat`,
`DFSET_burnin.dat` or `DFSET.npz`: if any of them is present it stops with a
clear message before any calculator call or file write. Use `--resume` to
continue the calculation, or a new `-W/--workdir` / `-d/--dfset` to start a
different one. Inspect the saved parameters without touching the data with:

```bash
hecss_canonical --show-params WORK/DFSET.npz
```

If a DFT evaluation fails, successful samples from the same batch remain in
`DFSET_raw.dat` and the checkpoint, and the run raises with the failed task
IDs. A resume with a working calculator tops up the missing production
samples and continues from the checkpoint. A failure during the
bootstrap/training phase keeps the completed burn-in entries but has no
resumable checkpoint for that phase; rerunning may duplicate those few samples.
After a crash mid-batch only completed evaluations count against `--dft-budget`;
reserved task IDs for configurations that never ran are not charged. If no
production sample survived, resume writes an empty ensemble with an
explanatory comment instead of failing during output.

### Continue a previous calculation (`.npz`, `--resume`)

```bash
hecss_canonical FNAME -W WORK -C VASP -c ./run-calc \
  --resume WORK/DFSET.npz -k 3 -s 666
```

or Python:

```python
from hecss.pipeline import resume_from_checkpoint
import ase.io

resume_from_checkpoint(
    "WORK/DFSET.npz", calculator,
    cryst=ase.io.read("sc/CONTCAR"),     # required; checked against the stored fingerprint
    n_eval=10, nwork=3, seed=666,
    output="WORK/DFSET.dat", directory="WORK",
)
```

- Checkpoint auto-saved as `DFSET.npz`. Restores `phi`, `fc`, accumulated
  dataset, `temperature`, `cutoff`, `nat`, `energy0`, `weight_policy`,
  `tau`, `n_eval` (target production-block count), `n_out`, `n_train`,
  `seed`, `ess_threshold`, `force_threshold`, `max_blocks`, `dft_budget`,
  `directory`, `nwork`, `calc`, `command`, `dfset`, `task_counter` and the
  generator state, so a fixed-seed resume continues the proposal stream
  rather than replaying it. `--show-params CHECKPOINT.npz` prints all stored
  parameters. The checkpoint also stores a structure fingerprint (cell, atomic numbers
  and reference positions); `cryst`/FNAME is required and is validated before
  any DFT work. Omitted options are restored; pass `--n-out` to override the
  stored ensemble size. Checkpoints written before the fingerprint or RNG
  state was saved warn and fall back to weaker checks or re-seeding.
- `-A/--max-ablocks` on resume is the number of **additional** adaptive
  blocks for this call (default 0). `nwork` is supported;
  outputs are `DFSET.dat`, `DFSET_raw.dat`, `DFSET_burnin.dat` and a `.npz`
  checkpoint for chaining. If `-d/--dfset` is omitted on `--resume`, the
  output and checkpoint names are derived from the checkpoint being resumed
  (its stem with `.dat`/`.npz`), so the checkpoint is rewritten in place and
  a custom `-d RUN1.dat` lineage keeps its name; pass `-d` explicitly to
  write elsewhere and keep the pre-resume checkpoint.
- `-N/--nsamples/--n-eval` is the target total production-block count. On
  resume it adds the missing production samples first; without it the
  checkpoint's actual `n_eval` is the target. Passing `-s` explicitly
  overrides the stored seed; if the original run had no seed, exact
  reproduction is impossible.
- `--energy0` is honoured on resume: an E0 supplied here replaces the stored
  one and shifts the energies written to the DFSET, but only while the raw
  DFSET is new or empty; a different E0 with existing raw entries is rejected
  so one file never mixes energy references. Without it, E₀ is taken from
  the checkpoint; `--recompute-e0`/`-R` has no effect
  (`resume_from_checkpoint` has no E₀ reference step), and E₀ from `sc` is
  not re-applied. Stage 4 then Stage 5 are re-run.
- Background notes: [Canonical configuration sampler](../background.md#canonical-configuration-sampler-fit-generate-reweight).
