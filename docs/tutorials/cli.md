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

The recommended **fit → generate → reweight** sampler is `hecss_canonical`
(`hecss.pipeline`); it replaces the deprecated amplitude-feedback
`hecss_sampler`. Its full manual — CLI options, API, outputs, resuming,
guardrails and units — is the
[Canonical sampler](canonical-sampler.md) page.

--8<-- "docs/_generated/cli/canonical_version.txt"

--8<-- "docs/_generated/cli/canonical_help.txt"

```bash
hecss_canonical FNAME -T 300 -W WORK -N 10 --cutoff 3 -C VASP -c ./run-calc -s 666
```
