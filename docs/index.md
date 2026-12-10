# HECSS

HECSS is a Monte-Carlo configuration space sampler that creates
representations of systems at thermal equilibrium without an expensive
molecular dynamics run. The current [canonical sampler](#canonical-sampler-recommended)
uses a fit → generate → reweight pipeline; the original amplitude-feedback
sampler is deprecated but still available.

The physical background is described in
[SciPost Phys. 10, 129 (2021)](https://scipost.org/SciPostPhys.10.6.129) and
summarised on the [Background](background.md) page. Installation details are
in the [README](https://github.com/jochym/hecss#installation).

## Quick start

```python
import ase.io
from hecss.pipeline import run

cryst = ase.io.read("sc/CONTCAR")          # converged supercell (>= 2x2x2)
calculator = ...                           # ASE calculator or factory callable
result = run(
    cryst, calculator, temperature=300.0,
    cutoff=3, n_train=2, n_eval=10, seed=666, nwork=1,
    output="DFSET.dat",                    # + DFSET_raw.dat + DFSET_burnin.dat + DFSET.npz
)
# result: ess, force_residual, weights, dataset, evaluations, checkpoint_output, ...
```

```bash
hecss_canonical sc/CONTCAR -T 300 -W WORK -N 10 --cutoff 3 -C VASP -c ./run-calc -s 666
hecss_canonical sc/CONTCAR -W WORK -C VASP -c ./run-calc --resume WORK/DFSET.npz
```

`sc/CONTCAR` and `./run-calc` are paths in your own project (see the
[CLI tutorial](tutorials/cli.md)); the example structures live under
`example/` in a source checkout and are not shipped in the wheel.

## Installation

```bash
pip install "hecss[ifc]"
```

Python 3.11 or newer is required for the `ifc` extra, which provides the ALM
module used by the harmonic fit. See the
[README](https://github.com/jochym/hecss#installation) for conda alternatives.

The TestPyPI development wheel can be installed as an isolated `uv` tool:

```bash
python -m pip download --index-url https://test.pypi.org/simple/ --no-deps hecss==0.8.2
uv tool install -P hecss --with alamode-python hecss-0.8.2-py3-none-any.whl
```

The wheel is also on the [TestPyPI files page](https://test.pypi.org/project/hecss/0.8.2/#files);
`-P hecss` permits an upgrade and `--force` replaces an existing tool install.

## Canonical sampler (recommended)

`hecss_canonical` (`hecss.pipeline`) replaces the legacy `hecss_sampler`
amplitude-feedback sampler. It fits a short-range harmonic model, draws an
exact normal-mode proposal, reweights by the DFT energy/forces, refits
adaptively while ESS or the force residual is unsatisfactory, and shapes the
written ensemble with the legacy histogram algorithm. Each DFT result is
reused, the run is resumable from a `.npz` checkpoint, and `nwork` gives
parallel DFT at a fixed seed.

Theory: [Background: canonical sampler](background.md#part-i-canonical-configuration-sampler).
Practice: [Canonical sampler manual](tutorials/canonical-sampler.md),
[CLI](tutorials/cli.md#canonical-configuration-sampler-hecss_canonical) and
[hecss.pipeline](api/pipeline.md). The API reference for the legacy tools is
[hecss](api/core.md).

## Legacy sampler

The original `HECSS` class (`hecss.core`, CLI `hecss_sampler`) samples a fixed
Cartesian prior and reshapes its energy histogram with `make_sampling`. It is
deprecated but still available; see the
[LAMMPS tutorial](tutorials/lammps.md) for a worked example and the
[CLI tutorial](tutorials/cli.md) for its commands.

![Energy distribution of the sampled 3C-SiC crystal](figures/index-sample.png)
