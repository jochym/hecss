# LAMMPS Tutorial

> This tutorial uses the deprecated amplitude-feedback sampler. For new
> work use the [canonical sampler](canonical-sampler.md).

HECSS sampler may be used in multiple ways. Three main modes are:

1. Jupyter notebook
2. (I)Python scripts
3. Command line programs included with the HECSS library. See the [CLI](cli.md) section for more information.

Probably the easiest way to start is a notebook path presented here. You can quite easily convert your notebooks to more sophisticated python scripts by saving them as such from the JupyterLab file menu (File/Save and Export as/Executable script). The CLI route is also fairly simple, but limits the use of the library to pre-packaged procedures with limited configurability.

### Preamble
Every non-trivial python program starts with a series of `import` statements. Here, we import `HECSS` class from the main part of the library, `plot_stats` diagnostic plotting function from the `hecss.monitor` sub-module, two utility functions encapsulating the ASAP calculator use from the `hecss.util` sub-module and, finally, the `bulk` crystal builder from the `ase.build` library.

```python
from hecss import HECSS
from hecss.monitor import plot_stats
from hecss.util import select_asap_model, create_asap_calculator
from ase.build import bulk
```

### Crystal building

To build the structure of the crystal we are using the `bulk` method from ASE and provide the information defining the crystal (cubic 3C SiC structure in our case):
* composition: 'SiC'
* type of structure: 'zincblende'
* size of the cell: a=4.38...
* variant of the unit cell: cubic (instead of primitive)
* size of the supercell: 3x3x3

```python
sc = (3,3,3)
cryst = bulk('SiC', crystalstructure='zincblende',
             a=4.38120844, cubic=True).repeat(sc)
```

### Calculator setup

The next step requires defining of the calculator used for evaluating energies and forces in the system. In our case it will be ASAP3 calculator. The `hecss.util` module provides two functions which simplify use of this calculator:
* `select_asap_model`: automatically selects the model for the given composition (list of elements) 
* `create_asap_calculator`: creates calculator object
These are fairly thin wrappers around ASE functions intended as a starting point for the user which is not familiar with ASE library and the calculator setup.

Thus, we first select the type of the potential (`model`) and then assign the created calculator object to the `cryst` object.

```python
model = select_asap_model('SiC')
cryst.calc = create_asap_calculator(model)
```

### The HECSS sampler object

In the next step we create object of the `HECSS` class, which encapsulates all of the configuration space functionality. By default, you can provide just the crystal object and either the calculator object (if it can be reused) or the calculator generation function.

In the case of ASAP calculator we need to provide a generator, since, due to the peculiarities of the ASAP implementation of the ASE calculator which cannot be reused when the sampler is re-executed. This is achieved with the second parameter with the `lambda` anonymous function. This construct is probably not required for all calculators (e.g. for VASP we can use just calculator object).

The last parameter (`pbar`) specifies that we want to have progress bar indicating the progress of the calculation.

```python
hecss = HECSS(cryst, lambda : create_asap_calculator(model), pbar=True)
```

### Prior distribution

`HECSS.sample` draws a Cartesian prior that is close to, but wider than, the
target energy distribution. The physical reason is explained in
[Atomic displacement probability distribution](../background.md#atomic-displacement-probability-distribution).

```python
T = 600
N = 250
samples = hecss.sample(T,N)
plot_stats(samples, T)
```

![](../figures/01_LAMMPS_Tutorial-1.png)

### Thermodynamic distribution

`HECSS.generate` reshapes that prior with the `make_sampling` histogram
algorithm to approximate the normal energy distribution; see
[Energy-histogram weighting](../background.md#default-algorithm-energy-histogram-weighting)
and [Optimize](../api/optimize.md). The canonical sampler replaces this
post-processing step with an exact harmonic proposal and importance weighting
([Background](../background.md#part-i-canonical-configuration-sampler)).

```python
distrib = hecss.generate(samples, T)
plot_stats(distrib, T)
```

![](../figures/01_LAMMPS_Tutorial-2.png)

Alternatively, if the precise temperature is not important, you can generate distribution around actual mean energy - optimising the effectiveness of the sampling.

```python
distrib = hecss.generate(samples)
plot_stats(distrib)
```

![](../figures/01_LAMMPS_Tutorial-3.png)
