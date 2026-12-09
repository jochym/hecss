# HECSS

HECSS is a Monte-Carlo configuration space sampler using a sample weighting
algorithm for probability distribution sampling. It creates representations
of systems at thermal equilibrium without running an expensive molecular
dynamics simulation.

The physical background is described in
[SciPost Phys. 10, 129 (2021)](https://scipost.org/SciPostPhys.10.6.129) and
summarised on the [Background](background.md) page.

## Quick start

```python
from hecss import HECSS
from hecss.util import select_asap_model, create_asap_calculator
from hecss.monitor import plot_stats
from ase.build import bulk

model = select_asap_model('SiC')
cryst = bulk('SiC', crystalstructure='zincblende',
             a=4.38120844, cubic=True).repeat((3, 3, 3))
cryst.calc = create_asap_calculator(model)

sampler = HECSS(cryst, lambda: create_asap_calculator(model))
samples = sampler.sample(300, 100)
distribution = sampler.generate(samples, 300)
plot_stats(distribution, 300, sqrN=True)
```

![Energy distribution of the sampled 3C-SiC crystal](figures/index-sample.png)

## Installation

```bash
pip install hecss
```

The development release can be installed as an isolated `uv` tool instead.
Download its wheel from the
[TestPyPI files page](https://test.pypi.org/project/hecss/0.8.2/#files), or
with `python -m pip download --index-url https://test.pypi.org/simple/ --no-deps hecss==0.8.2`,
then install it together with the ALM module used by the harmonic fit:

```bash
uv tool install -P hecss --with alamode-python hecss-0.8.2-py3-none-any.whl
```

`-P hecss` permits upgrading the package during resolution; use `--force` to
replace an existing tool install. The stable `hecss[ifc]` installation is
described in the [README](https://github.com/jochym/hecss#installation).

See the [LAMMPS tutorial](tutorials/lammps.md) for a worked example and the
[CLI tutorial](tutorials/cli.md) for command line usage. The
[API reference](api/core.md) documents the public functions and classes.

## Canonical sampler (recommended)

The new **fit → generate → reweight** canonical sampler
(`hecss.pipeline`, CLI `hecss_canonical`) replaces the legacy
amplitude-feedback `HECSS` (deprecated):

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

Exact canonical `p(u) ∝ exp(-U_DFT/k_BT)` via harmonic Φ fit (ALM),
exact normal-mode Gaussian proposal, rigorous importance reweighting
(`canonical`/`coverage`/`canonical-last`), ESS + force-residual
adaptive refinement, energy-histogram ensemble shaping as in
`reshape_sample`, `nwork` parallel DFT with
parallel-safe calculator cloning, `.npz` checkpoint + `resume_from_checkpoint`.
Reproducible with fixed `-s`. See
[Background: canonical sampler](background.md#part-i-canonical-configuration-sampler),
[CLI](tutorials/cli.md#canonical-configuration-sampler-hecss_canonical),
[hecss.pipeline](api/pipeline.md). Legacy `hecss_sampler` still available.
