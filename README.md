# HECSS

[![PyPI](https://img.shields.io/pypi/v/hecss.svg)](https://pypi.org/project/hecss/)
[![CI](https://github.com/jochym/hecss/actions/workflows/test.yaml/badge.svg?branch=devel)](https://github.com/jochym/hecss/actions/workflows/test.yaml)
[![License](https://img.shields.io/badge/license-GPL--3.0--or--later-blue.svg)](COPYING)

HECSS is a Monte-Carlo configuration space sampler using a sample weighting
algorithm for probability distribution sampling. The current canonical sampler
uses a fit → generate → reweight pipeline: a short-range harmonic model is
fitted from a small DFT training batch, configurations are drawn from its
canonical distribution, and DFT energies/forces are combined into importance
weights. Every DFT evaluation is retained. The theoretical foundation is
described in [SciPost Phys. 10, 129 (2021)](https://scipost.org/SciPostPhys.10.6.129)
and summarised in the [Background](https://jochym.github.io/hecss/background/)
page of the [documentation](https://jochym.github.io/hecss/).

## Quick start

```python
from ase.build import bulk
from ase.calculators.emt import EMT
from hecss.pipeline import run

cryst = bulk('Cu', 'fcc', a=3.6, cubic=True).repeat((2, 2, 2))
result = run(cryst, EMT, 300.0, cutoff=3.0, n_train=2, n_eval=10,
             seed=42, output='DFSET.dat')
print(result['ess'], result['force_residual'])
```

The same pipeline is available as `hecss_canonical FNAME -C EMT -T 300 -N 10
--cutoff 3 -s 42`. See the
[canonical sampler manual](https://jochym.github.io/hecss/tutorials/canonical-sampler/)
for VASP/Tersoff/KIM calculators, weighting policies, resuming and diagnostics.

The original amplitude-feedback sampler (`HECSS` in `hecss.core`, CLI
`hecss_sampler`) is deprecated but still available; its documentation remains
in the [CLI tutorial](https://jochym.github.io/hecss/tutorials/cli/).

## Installation

The harmonic fit uses the `alm` Python module. Install the extra that provides
it together with the package:

```bash
pip install "hecss[ifc]"
```

Python 3.11 or newer is required: the `ifc` extra depends on
`alamode-python`, which does not support older interpreters. The conda-forge
`alm` package is an alternative source of ALM on platforms without a
`alamode-python` wheel; conda-forge's `hecss` package currently trails these
releases, so use pip or a source checkout for the canonical sampler.

### Development release as a `uv` tool

Development wheels are published on TestPyPI. Download the 0.8.2 wheel, either
from the [TestPyPI files page](https://test.pypi.org/project/hecss/0.8.2/#files)
or with pip:

```bash
python -m pip download --index-url https://test.pypi.org/simple/ --no-deps hecss==0.8.2
```

Install it as an isolated tool, adding the ALM module needed by the harmonic
fit:

```bash
uv tool install -P hecss --with alamode-python hecss-0.8.2-py3-none-any.whl
```

`-P hecss` permits upgrading the `hecss` package during resolution; add
`--force` if the `hecss` tool is already installed. The tool provides
`hecss_canonical`, `hecss_sampler`, `reshape_sample` and the other CLI
commands. Check it with `uv tool list` and `hecss_canonical --version`.

## Development

The project uses a local `uv` environment:

```bash
uv venv
uv pip install -e '.[dev]'
.venv/bin/python -m pytest               # fast tests
.venv/bin/python -m pytest -m asap       # ASAP3/OpenKIM integration tests
.venv/bin/python -m pytest -m vasp       # VASP tests, dedicated environment only
.venv/bin/mkdocs build --strict          # documentation
```

VASP tests require either a local VASP executable (set `HECSS_VASP_COMMAND`
if it is invoked through a wrapper) or a remote SLURM host configured with
`HECSS_VASP_REMOTE_HOST` and `HECSS_VASP_REMOTE_BASE`; run the latter with
`pytest -m vasp -k remote`. See the
[VASP workflow tutorial](https://jochym.github.io/hecss/tutorials/vasp-workflow/)
and the [helper scripts README](example/scripts/README.md) for the remote
wrapper, its configuration and a worked invocation.

## Documentation and source

Full documentation: <https://jochym.github.io/hecss/>
Source code: <https://github.com/jochym/hecss>

## Citation

Please cite SciPost Phys. 10, 129 (2021) in any work using this code.

## License

GPL-3.0-or-later. See [COPYING](COPYING).
