# HECSS

[![PyPI](https://img.shields.io/pypi/v/hecss.svg)](https://pypi.org/project/hecss/)
[![CI](https://github.com/jochym/hecss/actions/workflows/test.yaml/badge.svg?branch=devel)](https://github.com/jochym/hecss/actions/workflows/test.yaml)
[![License](https://img.shields.io/badge/license-GPL--3.0--or--later-blue.svg)](COPYING)

HECSS is a Monte-Carlo configuration space sampler using a sample weighting
algorithm for probability distribution sampling. It provides an alternative
way to create representations of systems at thermal equilibrium without
running an expensive molecular dynamics simulation. The theoretical
foundation is described in [SciPost Phys. 10, 129 (2021)](https://scipost.org/SciPostPhys.10.6.129)
and summarised in the [Background](https://jochym.github.io/hecss/background/) page
of the [documentation](https://jochym.github.io/hecss/).

## Quick start

```python
from hecss import HECSS
from hecss.util import select_asap_model, create_asap_calculator
from ase.build import bulk

model = select_asap_model('SiC')
cryst = bulk('SiC', crystalstructure='zincblende',
             a=4.38120844, cubic=True).repeat((3, 3, 3))
cryst.calc = create_asap_calculator(model)
sampler = HECSS(cryst, lambda: create_asap_calculator(model))
samples = sampler.sample(300, 100)
distribution = sampler.generate(samples, 300)
```

The [documentation](https://jochym.github.io/hecss/) has the full worked example,
including plotting the resulting energy distribution.

## Installation

```bash
pip install hecss
```

Python 3.11 or newer is required: the canonical sampler's `ifc` extra
depends on `alamode-python`, which does not support older interpreters.
The conda-forge `alm` package is an alternative source of ALM.

or, with conda:

```bash
conda install -c conda-forge hecss
```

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

VASP tests require a VASP executable and a working setup in the dedicated
environment; set `HECSS_VASP_COMMAND` if VASP is invoked through a wrapper.

## Documentation and source

Full documentation: <https://jochym.github.io/hecss/>
Source code: <https://github.com/jochym/hecss>

## Citation

Please cite SciPost Phys. 10, 129 (2021) in any work using this code.

## License

GPL-3.0-or-later. See [COPYING](COPYING).
