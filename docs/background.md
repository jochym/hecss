# Background
> HECSS is a Monte-Carlo configuration space sampler. It provides an alternative way to create representations of systems at thermal equilibrium without running a very expensive molecular dynamics simulation. The physical background of HECSS is presented in [SciPost Phys. 10, 129 (2021)](https://scipost.org/SciPostPhys.10.6.129), which should be cited in every work using this code. Here is just a short overview of the foundations of the approach used in the code.

## Map of this document

This page is organised as follows. Both samplers share the physical
foundations below, but they equilibrate degrees of freedom in different
spaces.

- [Shared foundations](#shared-foundations) — why static configuration sampling works
  - [General idea of HECSS](#general-idea-of-hecss) — equipartition, Taylor expansion, CLT
  - [Atomic displacement probability distribution](#atomic-displacement-probability-distribution) — arcsin → Rayleigh → Gaussian
- [Part I: Canonical configuration sampler](#part-i-canonical-configuration-sampler) — current code, priority of the 0.8 release
  - [Goal](#goal), [notation](#notation), [harmonic surrogate model](#harmonic-surrogate-model)
  - [Normal-mode proposal](#exact-canonical-proposal-in-normal-modes), [equilibration in normal modes](#equilibration-of-degrees-of-freedom-in-normal-modes)
  - [Importance reweighting](#importance-reweighting), [ESS](#effective-sample-size), [force residual](#force-residual)
  - [Ensemble selection and output shaping](#ensemble-selection-and-output-shaping)
    - [Systematic resampling](#alternative-algorithm-systematic-resampling) — default in 0.8.0/0.8.1, replaced in 0.8.2
    - [Energy-histogram weighting](#default-algorithm-energy-histogram-weighting) — restored default
  - [Pipeline](#pipeline-overview-and-adaptive-refinement), [efficiency and parallelism](#efficiency-reproducibility-and-scope)
- [Part II: Legacy sampler](#part-ii-legacy-sampler-hecss_sampler) — deprecated
  - [Cartesian prior sampling](#cartesian-prior-sampling-with-feedback), [Cartesian DOF equilibration](#equilibration-between-degrees-of-freedom-in-cartesian-coordinates)
  - [Metropolis-Hastings origins](#from-metropolis-hastings-to-histogram-weighting), [comparison](#what-changed-in-the-canonical-sampler)

## Shared foundations

### General idea of HECSS

To reproduce the thermal equilibrium in the system, independent configurations of displacements consistent with a desired non-zero temperature should be selected.
Having any initial approximations for the lattice dynamics of the system (e.g. standard harmonic approach) one can estimate temperature-dependent atomic mean-square-displacements (MSD) using a small set of force-displacement relations. Using these MSD data as a first approximation, the atomic displacements with normal distribution around equilibrium positions can be easily generated.
There is, however, a subtle issue around displacements generated this way -- they are *uncorrelated* between atoms, while in reality atomic displacements are correlated at least for their close neighbours. For example, it is easy to see that a simultaneous out-of-phase movement of neighbouring atoms towards or away from each other will generate larger changes in energy than a synchronous in-phase movement of the same atoms. The former configuration should be represented with lower probability than the latter, instead of equal probability present in the above simplistic scheme. Thus, while the static configurations generation may be a correct direction in general, such a naive approach is not sufficient.

One can see that some additional mechanism is required to adjust probability distribution of generated samples in order to accurately reproduce configurations drawn from thermodynamic equilibrium ensemble. Classical statistical mechanics points to such a scheme for selection of configurations representing a system in thermal equilibrium.

The general form of the equipartition theorem says that a generalised virial for any phase space coordinate (i.e. generalised coordinate or momentum) is proportional to temperature when it is averaged over the whole ensemble:

<a id="eq-1"></a>

$$
\left\langle x_m \frac{\partial H}{\partial x_n}\right\rangle = \delta_{mn}k_B T \tag{1}
$$

If we assume ergodicity of the system, the ensemble average may be replaced with time average.
For momenta this leads to the average kinetic energy per degree of freedom being equal to $k_B T/2$ and provides the kinetic definition of temperature. However, the relation holds also for derivatives of Hamiltonian with respect to positions. Considering relation for some atomic displacement $q$ from the equilibrium configuration, and assuming the potential energy depends only on position, we can write position-dependent part of the Hamiltonian (i.e the potential energy $E_p(q)$) as a Taylor's expansion with respect to the atomic displacement $q$ from the equilibrium configuration:

<a id="eq-2"></a>

$$
E_p(q) = \sum_{n=2}^{\infty} C_n q^n, \tag{2}
$$

where the expansion coefficients $C_n$ are, in general, functions of all remaining coordinates (displacements).
The equipartition theorem now takes the form:

<a id="eq-3"></a>

$$
k_B T = \left\langle q \sum_{n=2}^{\infty} n C_n q^{n-1} \right\rangle = \sum\limits_{n=2}^\infty n C_n \left\langle q^n \right\rangle \tag{3}
$$

and if we write $n$ as $(n-2)+2$ and divide both sides by $2$ we get:

<a id="eq-4"></a>

$$
\left\langle E_p(q)\right\rangle =
%\left\langle \sum_{n=2}^{\infty} C_n q^n \right\rangle =
\frac{k_B T}{2} -
    \sum\limits_{n=3}^\infty \frac{n-2}{2}C_n \left\langle q^n \right\rangle, \tag{4}
$$

which is similar to the kinetic energy counterpart except for an additional term generated by the anharmonic part of the potential and defined by the third and higher central moments of the probability distribution of the displacements (see [Eq. (3)](#eq-3)). If we can assume that the second term is small in comparison with $k_B T$, we get a formula for the average potential energy of the system. Note that for harmonic systems the second part vanishes. For anharmonic systems omission of higher terms will provide first-order approximation of the mean potential energy. Only experience can tell us how good this approximation is and how wide its applicability range is. However, one should note that substantial higher-order terms are present only in parts of the formula connected with strongly anharmonic modes. Furthermore, for every atom in a centrosymmetric position all odd-power moments vanish and the first non-zero moment is the fourth one. Finally, the formula for the potential energy of the whole system contains similar terms for all modes. Judging by extremely high efficiency of harmonic approximation for crystal lattice dynamics, we can expect that this averaging will make proposed approximation effective for a wide range of systems.

To sum up, MD provides a representation of the system with the properly distributed kinetic energy. For a single particle it is a Maxwell-Boltzmann distribution. By virtue of the central limit theorem (CLT), if we increase the number of particles we will approach at infinity (i.e. in the thermodynamical limit) a Gaussian distribution with the same average (the same mean) and the variance which is scaled as inverse number of particles. As we can see for kinetic energy the relation is very simple whereas
for the potential energy we have a quantity approximately close to temperature if the system is not too far from a harmonic one. Nevertheless, we do not know, in general, the form of the distribution of the potential energy. That constitutes substantial difficulty, which fortunately can be overcome by application of the CLT to calculate distribution of potential energy.

The CLT states that for any reasonable probability distribution, the distribution of the mean of the sample of the independent random variable drawn from it, tends to the normal distribution with the same mean and variance scaled by the square root of the number of samples. The *reasonable* class is fairly broad here, including many physically interesting cases by virtue of requiring only a finite variance and a well-defined mean. Obviously, this excludes important case of systems close to phase transitions with divergent specific heat (i.e. divergent energy variance, e.g. melting). Thus, for potential energy per degree of freedom we can expect the probability distribution to asymptotically converge to the normal distribution:

<a id="eq-5"></a>

$$
    \sqrt{3N}\left(\frac{1}{N} \sum_i E_i -\langle E\rangle \right) \xrightarrow{d}\mathcal{N}(0, \sigma). \tag{5}
$$

As [Eq. (4)](#eq-4) shows, one can approximate $\langle E\rangle$ with its first term; the only remaining parameter is the variance. Note that above expression is *independent* from the particular shape of the potential energy probability distribution for the single degree of freedom except of its mean $\langle E \rangle$ and variance $\sigma$.

However, we need to consider that the CLT is true *asymptotically*. At this point we need to decide if this relation has any practical use for *finite*, and preferably not too large, $N$? The common wisdom in the statistical community states that for $N \gtrapprox 50$ the distribution of the average is practically indistinguishable from the true normal distribution, and even for smaller $N$ if the starting distribution is not too wild the convergence is usually very quick.

### Atomic displacement probability distribution

The individual atomic displacements need to be generated from some probability distribution. The normal distribution of energy does not imply the same distribution of positions of individual atoms. The *average* distribution of large number of atoms tends to normal distribution, thanks to the CLT - in the same way as average energy distribution described above. However, there is no such rule for *individual* atomic displacements. These displacements may be governed by the distributions, which are very far from the normal distribution. In fact, the probability density $p(u|A)$ of the displacement $u$ of the *individual* harmonic oscillator with amplitude $A$ is the $\arcsin$ distribution:

<a id="eq-6"></a>

$$
p(u|A) = \frac{1}{\pi\sqrt{A^2 - u^2}}, \tag{6}
$$

which is shown in [the figure](#fig-1).

??? info "Plotting code (expand to show)"

    ```python
    A = 1
    u = np.linspace(-A, A, 301)[1:-1]
    plt.plot(u, stats.arcsine.pdf(u, -A, 2*A))
    plt.axvline(-A, ls=':', lw=1, color='k');
    plt.axvline(A, ls=':', lw=1, color='k');
    plt.xlabel('Displacement')
    plt.ylabel('Probability density');
    ```


<a id="fig-1"></a>

![](figures/10_Background-1.png)

The distribution in [the figure](#fig-1) is obviously very far from the normal distribution. However, this is distribution for a single, isolated oscillator. Atoms in the crystal are a part of the *thermodynamic ensemble* and exchange energy with other atoms in the crystal. Thus, the amplitude $A$ of each oscillator in the crystal is itself a random variable directly connected with the temperature of the crystal. As we know from the statistical mechanics, the probability density of energy in the thermodynamic ensemble is proportional to the Boltzmann factor:

<a id="eq-7"></a>

$$
p(E) = \frac{1}{\cal{N}}\exp\left({-\frac{E}{k_B T}}\right) \tag{7}
$$

If we assume the potential energy to be approximately quadratic:

<a id="eq-8"></a>

$$
E \approx \frac{\alpha}{2} u^2 \tag{8}
$$

the probability density of amplitude $A$ in the crystal can be calculated from the energy distribution:

<a id="eq-9"></a>

$$
p(E) dE = \frac{1}{\cal{N}}\exp\left({-\frac{E}{k_B T}}\right) dE =
\left| \substack{\textstyle
    E = \frac{\alpha}{2} A^2 \\
    dE = \alpha A dA
}\right| = \alpha A\exp\left(-\frac{\alpha A^2}{2 k T}\right) dA = p(A) dA, \tag{9}
$$

which is a $\chi$ distribution with two degrees of freedom also known as Rayleigh distribution. [The figure](#fig-2) illustrates the shape of this distribution.

??? info "Plotting code (expand to show)"

    ```python
    u = np.linspace(0, 4, 301)
    plt.plot(u, stats.rayleigh.pdf(u))
    plt.xlabel('Amplitude')
    plt.ylabel('Probability density');
    ```


<a id="fig-2"></a>

![](figures/10_Background-2.png)

The *total probability* ${\cal P}(u)$ of the displacement $u$ of a single atom in the crystal is a sum of all distributions which are compatible with this displacement:

<a id="eq-10"></a>

$$
{\cal P}(u) = \int\limits_u^\infty p(u|A) p(A) dA =
\frac{1}{\cal{N}}\int\limits_u^\infty
     \frac{\alpha A \exp\left(-\frac{\alpha A^2}{2 k T}\right)}
             {\pi\sqrt{A^2 - u^2}}  dA =
\frac{1}{\cal{N}}\sqrt{\frac{\alpha k T}{2 \pi}}
        \exp\left(-\frac{\alpha u^2}{2 k T}\right), \tag{10}
$$

which is proportional to the normal distribution.

The above derivation justifies the normal displacement distribution of [Eq. (10)](#eq-10) used as the HECSS prior. Note, however, that the deviations from the quadratic shape of the energy surface may skew the ${\cal P}(u)$ distribution. This is mitigated by the fact that the ${\cal P}(u)$ is used for generation of the *prior* distribution, which is later morphed into the target distribution by the later stages of the HECSS procedure. The prior distribution should be just *close* to the target. Small discrepancies have only minor impact on the effectiveness of the process.

## Part I: Canonical configuration sampler

The **fit → generate → reweight** pipeline implemented in `hecss.pipeline`
(CLI `hecss_canonical`) is the current sampler and the priority of the 0.8
release. It replaces the amplitude-feedback sampler with an exact canonical
proposal and importance reweighting.

This is the systematic development of an idea already present after the
SciPost paper: replace the original Metropolis-Hastings chain by direct
sampling from a *known* distribution. Here that distribution is the exact
canonical distribution of the fitted harmonic crystal model — the random
generator has the explicit shape
$\mathbf u = \mathbf Q\,\mathrm{diag}(\sqrt{k_B T/\lambda_i})\,\mathbf z$,
importance weights remove the residual difference from the true potential,
and the final stage only shapes the ensemble written to `DFSET.dat`. Nothing
is accepted or rejected on the basis of a previous configuration.

The legacy HECSS sampler (`hecss.core.HECSS`) uses an *amplitude-feedback*
loop: it corrects one marginal (the energy histogram) of the distribution,
adjusts per-degree-of-freedom displacement widths, runs to a `maxburn`
convergence, and discards most force information. That sampler is deprecated.
The **canonical configuration sampler** (`hecss.pipeline`, CLI
`hecss_canonical`) replaces it with a rigorous **fit → generate → reweight**
pipeline aiming at *exact* canonical sampling. This section describes only
the underlying theory; the user manual (CLI, API, checkpoints, outputs,
reproducibility, tuning) is on the
[Canonical sampler](tutorials/canonical-sampler.md) page.

### Goal

Select independent configurations distributed as the canonical ensemble at
temperature $T$:

<a id="eq-11"></a>

$$
p(\mathbf{u}) \propto \exp\left(-\frac{U_\text{DFT}(\mathbf{u})}{k_B T}\right), \tag{11}
$$

where $\mathbf{u}\in\mathbb{R}^{3N}$ is the displacement of all $N$ atoms
from the equilibrium supercell, $U_\text{DFT}(\mathbf{u})$ is the true
(DFT or model) potential energy, and $\beta = 1/(k_B T)$ ($k_B$ ASE
`un.kB`, eV/K). The strategy is not to shape the energy histogram by
feedback, but to (1) **fit** a cheap harmonic surrogate, (2) **generate**
from an *exact* canonical proposal of that surrogate, and (3) **reweight**
to the true distribution, correcting surrogate error. Every force/displacement
pair is retained for fitting; nothing is discarded.

### Notation

| Symbol | Meaning |
|---|---|
| $\mathbf{u}$ | Flattened displacement, $3N$ components |
| $\mathbf{f}_\text{DFT}$ | True (DFT or model) force |
| $U_0(\mathbf{u}) = \tfrac12\mathbf{u}^\top\mathbf{\Phi}\,\mathbf{u}$ | Harmonic potential |
| $\mathbf{f}_0=-\mathbf{\Phi}\mathbf{u}$ | Harmonic force |
| $\mathbf{\Phi}$ | Force-constant (Hessian) matrix, $3N\times 3N$ |
| $p_0(\mathbf{u}) = Z_0^{-1}\exp(-\beta U_0(\mathbf{u}))$ | Canonical proposal |
| $E_0$ | Undistorted-cell energy |
| $\Delta U = U_\text{DFT}-E_0$ | Energy of the displaced cell relative to $E_0$ |
| $\beta = 1/(k_B T)$ | Inverse temperature (ASE `un.kB`, eV/K) |

### Harmonic surrogate model

The potential is expanded to second order (consistent with [Atomic displacement probability distribution](#atomic-displacement-probability-distribution), $E_p(q)=\sum_n C_n q^n$,
keeping $n=2$ and dropping $n\ge3$ anharmonic terms):
$U_\text{DFT}(\mathbf{u}) \approx E_0 + \tfrac12\mathbf{u}^\top\mathbf{\Phi}\,\mathbf{u}$.
$\mathbf{\Phi}$ is fit from a few displacement–force pairs by least squares
$\mathbf{f} = -\mathbf{\Phi}\mathbf{u}$ on a short-range model, with the
acoustic sum rule $\sum_b\mathbf{\Phi}_{ab}=0$ (translational invariance).
For the proposal, $\mathbf{\Phi}$ is projected to positive semidefiniteness:
eigendecompose; set the **three acoustic translational modes** to zero;
floor the remaining eigenvalues at a positive value; the resulting
spectrum is used for the mode scaling below. The harmonic
approximation is expected to be effective for weakly anharmonic crystals
([Atomic displacement probability distribution](#atomic-displacement-probability-distribution)); any residual
anharmonicity is removed by reweighting. The model is only as good as the
data: a too-small cell or insufficient training makes $\mathbf{\Phi}$
underdetermined, which lowers efficiency (not correctness, since
reweighting still applies). The legacy argument in
[General idea of HECSS](#general-idea-of-hecss) — uncorrelated
independent per-atom displacements are insufficient; inter-atomic
correlations must be included; equipartition
$k_B T=\langle q\,\partial H/\partial q\rangle$; harmonic $k_B T/2$ per
quadratic mode; CLT; single-oscillator $\arcsin$ displacement — motivates
sampling the correlated harmonic modes correctly; here it is made rigorous
by exact reweighting rather than amplitude correction.

### Exact canonical proposal in normal modes

Diagonalise $\mathbf{\Phi}=\mathbf{Q}\mathbf{\Lambda}\mathbf{Q}^\top$ and
remove translations. In the $3N-3$ non-translational normal modes,
$U_0=\tfrac12\sum_i\lambda_i z_i^2$. The canonical harmonic distribution
is a product of independent Gaussians; exact samples are

<a id="eq-12"></a>

$$
\mathbf{u} = \mathbf{Q}\,\text{diag}\left(\sqrt{\tfrac{k_B T}{\lambda_i}}\right)\mathbf{z},
\qquad \mathbf{z}\sim\mathcal{N}(0,\mathbf{I}), \tag{12}
$$

with translation removed and mode $i$ scaled by
$\sqrt{k_B T/\lambda_i}$. Each mode is an independent quadratic oscillator,
so temperature is equilibrated mode by mode ([Equilibration of degrees of freedom in normal modes](#equilibration-of-degrees-of-freedom-in-normal-modes)); this is an *exact* canonical draw from $p_0$ ([Eq. (12)](#eq-12)),
unlike uncorrelated per-atom Gaussians. The log proposal density in the
$(3N-3)$-dimensional mode space is

<a id="eq-13"></a>

$$
\log q(\mathbf{u}) = -\tfrac12\sum_i z_i^2
-\tfrac12\sum_{i=1}^{3N-3}\log\left(2\pi\,k_B T/\lambda_i\right)
= -\tfrac12\sum_i z_i^2 - \log Z_0 . \tag{13}
$$

### Equilibration of degrees of freedom in normal modes

Equilibrating the degrees of freedom is the main algorithmic change in the
canonical sampler. The legacy sampler does it in Cartesian space: it averages
$\mu = |f x|/(k_B T)$ over symmetry-connected images of each DOF and
iteratively multiplies the displacement widths by a sigmoid-controlled factor
([Equilibration between degrees of freedom in Cartesian coordinates](#equilibration-between-degrees-of-freedom-in-cartesian-coordinates)). The
canonical proposal does it exactly, in one step, in normal-mode space.

Diagonalising $\mathbf{\Phi}=\mathbf{Q\Lambda Q}^\top$ gives $3N-3$ independent
quadratic modes after the three translations are removed. Drawing
$z_i\sim\mathcal{N}(0,1)$ and scaling mode $i$ by $\sqrt{k_B T/\lambda_i}$
gives $\langle\tfrac12\lambda_i u_i^2\rangle = \tfrac12 k_B T$ for every mode
by construction: no feedback loop, no width search, no mixing factor $\chi$
and no symmetry averaging are needed. The inter-atomic correlations of the
legacy argument ([General idea of HECSS](#general-idea-of-hecss)) are carried by the eigenvectors
$\mathbf Q$, so the uncorrelated per-atom Gaussian is replaced by a correctly
correlated proposal already at the proposal stage.

Residual anharmonic redistribution of energy between modes is not treated by
amplitude feedback. It is corrected by the importance weight
$\exp[-\beta(\Delta U-U_0)]$ described below; ESS and the force residual only
diagnose how well the harmonic model reproduces the true forces.

### Importance reweighting

For any proposal $q(\mathbf{u})$, canonical expectations are
$\langle A\rangle = \mathbb{E}_q[A\,w]/\mathbb{E}_q[w]$ with
$w(\mathbf{u}) = p(\mathbf{u})/q(\mathbf{u})$. With
$q=p_0\propto e^{-\beta U_0}$ and $p\propto e^{-\beta U_\text{DFT}}$
([Eq. (11)](#eq-11)),

<a id="eq-14"></a>

$$
w(\mathbf{u}) \propto \exp\big[-\beta\,((U_\text{DFT}(\mathbf{u}) - E_0) - U_0(\mathbf{u}))\big], \tag{14}
$$

i.e. reweight harmonic proposals by $\exp[-\beta(\Delta U - U_0)]$ with
$\Delta U = U_\text{DFT} - E_0$.

**Reweighting identity:** proposals from $p_0$ reweighted this way are
distributed as $e^{-\beta U_\text{DFT}}$ — exact canonical sampling up to
Monte Carlo error. With the proposal density of [Eq. (13)](#eq-13), the canonical log-weight is
$\log w = -\Delta U/(k_B T) - \log q$ (the constant $E_0$ cancels in
normalization); weights are made numerically stable (subtract
$\max\log w$) and normalized to mean 1. Because each configuration's
*own* `log_q` is retained, samples drawn from *different* proposals can
be combined exactly. A `coverage` variant uses a tempered
$\log w = -(\Delta U - U_0)/(k_B T\,\tau)$ (no `log q`, tempering factor
$\tau$) to improve coverage; a `canonical-last` variant restricts to the
most recent block. The variance of $\log w$ is
$\text{var}(\Delta U - U_0)/(k_B T)^2$ (and
$\text{var}(\Delta U-U_0)/(k_B T\,\tau)^2$ under `coverage`), so
**model quality controls efficiency** (not correctness).

### Effective sample size

With the normalized weights of [Eq. (14)](#eq-14) ($\sum_i w_i = N$, mean 1),

<a id="eq-15"></a>

$$
\text{ESS} = \frac{(\sum_i w_i)^2}{\sum_i w_i^2},
\qquad 1 \le \text{ESS} \le n . \tag{15}
$$

ESS measures how many independent samples the weighted ensemble is worth;
equal weights give $\text{ESS}=n$, one dominant weight gives
$\text{ESS}\to1$. It is sensitive to small changes in weights. ESS
relative to the $n$ active (nonzero-weight) samples is used as a
stopping/quality diagnostic; under `canonical-last` earlier blocks carry
zero weight and do not count.

### Force residual

Since $\mathbf{f}_0=-\mathbf{\Phi}\mathbf{u}$, the harmonic force residual
measures model inadequacy:

<a id="eq-16"></a>

$$
\text{residual} = \frac{1}{n}\sum_{\text{configs}}
\frac{\lVert \mathbf{f}_\text{DFT} + \mathbf{u}\,\mathbf{\Phi}\rVert}
{\lVert \mathbf{f}_\text{DFT}\rVert}
= \frac{1}{n}\sum \frac{\lVert \mathbf{f}_\text{DFT} - \mathbf{f}_0\rVert}
{\lVert \mathbf{f}_\text{DFT}\rVert}. \tag{16}
$$

0 = harmonic model exact; larger = anharmonicity / poor fit. It does not
enter the weights; it is a diagnostic and a stopping rule (with ESS).

### Ensemble selection and output shaping

The canonical weights of [Eq. (14)](#eq-14) are real valued and define the exact target ensemble.
Programs that read DFSET files (e.g. alamode) need a list of configurations
with integer multiplicities instead. Two algorithms have been used for this
conversion; neither changes the weights themselves.

#### Alternative algorithm: systematic resampling

In versions 0.8.0 and 0.8.1 the weights were converted to integer
multiplicities $\{m_i\}$, $\sum_i m_i = M$, by **systematic (low-variance)
resampling**: $M$ ordered uniform draws spaced $1/M$ mapped through the CDF
of $w$. High-weight configurations get $m_i\ge1$, low-weight $m_i=0$, and the
variance is lower than with multinomial resampling.

**Why it was replaced.** On real VASP runs (2x2x2 SiC, 100 production
configurations) this left only 43 and 10 unique energies at 300 K and 1500 K
(ESS 6.0 and 2.5): most configurations received $m_i=0$, producing an empty,
spiky `DFSET.dat` even though the weighted ensemble itself was correct.
Version 0.8.2 therefore replaced systematic resampling as the default with
the older energy-histogram algorithm below, which keeps every configuration.
The routine is retained only for explicit exact-size `--n-out` requests; ESS
still describes reweighting quality, not the written ensemble.

#### Default algorithm: energy-histogram weighting

Restored as the default in 0.8.2, this is the **previous** weighting algorithm
of the legacy sampler (`HECSS.generate`, CLI `reshape_sample`) and of the
`hecss.optimize` module. It is documented here in full because it is still
used to shape the output ensemble, and because it explains the origin and the
limits of integer-weight sampling.

The previous version of HECSS used Metropolis-Hastings Markov chain Monte-Carlo (M-H MCMC) to generate the samples. This algorithm is a well-known, proven approach to sampling of the general, not-explicitly defined probability distributions. Fortunately, in our case we have a very simple, explicitly defined target distribution: the normal energy distribution derived in
[General idea of HECSS](#general-idea-of-hecss).

This target is generated in M-H MCMC by shaping of the prior distribution using weighting of the samples. M-H algorithm achieves this goal by repeating higher probability samples while skipping lower probability ones. Effectively, this is equivalent to assigning integer weights to all samples in the prior distribution. In our case the distributions are particularly simple - being one-dimensional probability distributions. Thus we can obtain proper weighting in much more straight-forward and effective way. The details are described in [Sampling optimizer](api/optimize.md) section. The general idea is to calculate weights for any given prior distribution by adjusting the histogram of the prior distribution. The algorithm implemented in `make_sampling` goes one step further by defining non-uniform binning for the prior distribution (with one sample per bin) and calculating desired weights to match probabilities of samples to the target distribution (see  [Sampling optimizer](api/optimize.md) for technical details).
The result is a set of weights for the samples which realises the target distribution. This procedure may be applied, in principle, to any prior and target distribution (cf. [the figures](#fig-3) below). In practice, it works best if both distributions share a common support - since we cannot generate data in empty places by weighting data in other places. The procedure works even for small samples as [the figures](#fig-3) demonstrate. Note a large difference between prior and target distribution (cf. [the second figure](#fig-4)).

Many programs (e.g. alamode) cannot use weighted data and require integer weights (i.e. repeated data points) on input. This form can be generated by scaling and rounding of weights to obtain any desired accuracy. The implementation in `make_sampling` makes such a sample with default multiplier of 4. To avoid excluding low-probability samples the weights may be forced to be non-zero.

??? info "Plotting code (expand to show)"

    ```python
    # You can try uniform distribution as your prior
    # prior = stats.uniform(0, 100)
    # Or some peaked distribution like logistic
    prior = stats.logistic(70, 50)

    # Generate N samples
    N = 50
    d = np.sort(prior.rvs(size=N))

    # Let us see our initial sample
    plt.hist(d, bins='auto', density=True);
    skip = len(d)//2000
    skip = int(max(0, skip))
    for s in d[::skip] if skip else d:
        plt.axvline(s, ymin=0.96, ymax=0.98, ls='-',
                    color='r', alpha=np.sqrt(1/len(d)))
    plt.ylabel('Probability density');
    plt.xlabel('Data value');
    ```


<a id="fig-3"></a>

![](figures/10_Background-3.png)

??? info "Plotting code (expand to show)"

    ```python
    # Helper function
    flatten = itertools.chain.from_iterable

    # Proof of concept - floating point weighted data
    # Target distribution, you can select any reasonable
    # function which covers the data range
    target = stats.logistic
    m = 40
    s = 20
    g = target(m, s)

    # Cumulative distribution function for data bins
    cdf = np.zeros(len(d)+1)
    cdf[1:-1] = g.cdf((d[:-1]+d[1:])/2)

    # boundary cdf values for the data domain
    cdf[0] = g.cdf(d[0]-(d[1]-d[0])/2)
    cdf[-1] = g.cdf(d[-1]+(d[-1]-d[-2])/2)

    # Data weights as change in cdf in data bin
    w = cdf[1:]-cdf[:-1]

    # Integer weights/data multipliers
    # We will produce Nmul times the data to simulate
    # real-valued weighting
    Nmul = 4
    iw = Nmul*len(d)*w

    # Never remove the data, block zero weights
    # This will deform (rise) the wings of the histogram
    iw[np.logical_and(0.25<iw, iw<1)]=1
    iw = np.round(iw)

    ## This is a visualisation part
    # Bin boundaries for data weighting
    # This is for visualization only
    bb = np.zeros(len(d)+1)
    bb[1:-1] = (d[:-1]+d[1:])/2
    bb[0] = d[0]-(d[1]-d[0])/2
    bb[-1] = d[-1]+(d[-1]-d[-2])/2

    # bin widths
    bw = bb[1:]-bb[:-1]

    plt.title(f'{iw.sum():.0f} ({len(d)} unique) samples')

    x = np.linspace(d[0], d[-1], 300)

    plt.plot(x, prior.pdf(x), label='Prior distribution')

    plt.plot(x, g.pdf(x)/(g.cdf(bb[-1])-g.cdf(bb[0])),
             '-', lw=1, label='Target distribution', zorder=1);

    plt.stairs(w/bw/w.sum(), bb, fill=False, lw=1,
               label='Float weighted samples')
    # plt.stairs(iw/bw/iw.sum(), bb, label='integer weighted samples')

    Nb = max(20, len(d)//10)
    plt.hist(d, weights=iw, bins=Nb, density=True, color='C1', alpha=0.4,
             label='Integer weighted histogram')

    # Fit and plot target distribution to integer weighted data
    fit = target.fit(list(flatten([int(wv)*[v] for v, wv in zip(d, iw)])))
    plt.plot(x, target.pdf(x, *fit)*(target.cdf(bb[-1], *fit) - target.cdf(bb[0], *fit)),
                                                 '--', label='Fitted target distribution')

    skip = len(d)//2000
    skip = int(max(0, skip))
    for v in d[::skip] if skip else d:
        plt.axvline(v, ymin=0.96, ymax=0.98, ls='-',
                    color='r', alpha=np.sqrt(1/len(d)))

    plt.ylabel('Probability density');
    plt.xlabel('Data value')
    plt.xlim(m-6*s, m+6*s)
    plt.legend(loc='upper left', bbox_to_anchor=(0.65, 0.95));
    ```


<a id="fig-4"></a>

![](figures/10_Background-4.png)

In the canonical sampler this algorithm shapes only the written ensemble:
`make_sampling(..., probTH=0.0, nonzero_w=True)` keeps every production
configuration at least once and adds copies to match the Gaussian energy
target at $T$; `get_sample_weights` provides the same shape for the exact-size
`--n-out` path. Burn-in configurations are excluded. These weights do not
replace the canonical importance weights: the latter remain exact and supply
the reported ESS. See the [Canonical sampler](tutorials/canonical-sampler.md)
manual for outputs and options.

### Pipeline overview and adaptive refinement

The pipeline instantiates the above (details in the manual):

1. **Reference energy and bootstrap**: obtain $E_0$ (from the converged
   calculation in the VASP CLI, or from a single-point calculation or an
   explicit value in the Python API), then bootstrap a minimal on-site
   harmonic model from one tiny small-amplitude configuration.
2. **Fit short-range $\mathbf{\Phi}$** on a temperature-scaled training
   batch.
3. **Generate** exact canonical samples; evaluate; reweight; compute
   ESS + force residual.
4. **Adaptive refinement**: while ESS or force residual are unsatisfactory,
   refit $\mathbf{\Phi}$ on *all* accumulated data, generate another block,
   reweight, repeat. Refitting improves $q$ hence ESS, but each sample
   keeps its own `log q`, so combining remains exact.
5. **Ensemble shaping** with the legacy energy-histogram algorithm, then
   output ([Ensemble selection and output shaping](#ensemble-selection-and-output-shaping)); systematic resampling
   is retained only for exact-size `--n-out` requests.

Bootstrap and training configurations (block 0) are quarantined in
`DFSET_burnin.dat` and used for fitting only; production and adaptive
results are appended to `DFSET_raw.dat` as they arrive. Checkpoints permit
`--resume`, while `--dft-budget` and `--max-blocks` limit the adaptive work.
The ESS stopping test counts active (nonzero-weight) samples.

### Efficiency, reproducibility, and scope

Full force vectors are used; DFT calls are minimized; every result is
reused; nothing is discarded.

The decisive practical benefit is **full parallelism**. A Metropolis-Hastings
chain is strictly serial: the next state is defined from the current one. The
earlier variant of the new idea (0.7.x) still had that limitation — in legacy
`HECSS.sample` the `nwork` argument was reserved for future parallel sampling
and only affected width estimation. Since 0.8, independent proposals are
generated for a whole batch and evaluated concurrently (`nwork` worker
threads, each with its own calculator copy and working directory); at a fixed
seed serial and parallel runs produce the same ensemble. The independence
already implicit in direct sampling becomes a practical gain only after the
serial feedback loop is removed.

**Exactness** (reweighting) is separate from **efficiency**
(proposal quality → ESS → variance $\text{Var}(\Delta U-U_0)/(k_BT)^2$).
**Reproducibility** requires a fixed random seed and identical inputs;
parallel and serial then coincide. With no seed, results are not
reproducible. (Independently, an external DFT engine may not be
bit-reproducible run-to-run; that is a numerical property of the engine,
not of this reweighting.) Statistical requirements on cell size — a
too-small cell under-determines $\mathbf{\Phi}$ and cannot represent
non-Γ phonons, lowering ESS/efficiency without breaking exactness — and
all practical details are in the
[manual](tutorials/canonical-sampler.md).

## Part II: Legacy sampler (hecss_sampler)

The amplitude-feedback sampler (`hecss.core.HECSS`, CLI `hecss_sampler`) is
deprecated and kept for comparison; see the [CLI tutorial](tutorials/cli.md).
It shapes a Gaussian
prior by feedback and by histogram weighting instead of sampling the exact
canonical distribution of a fitted harmonic model.

### Cartesian prior sampling with feedback

The sampler described in the SciPost paper and still available as
`hecss.core.HECSS` is based on a **fixed prior** in Cartesian displacement
space; it does not fit an interaction model. Each configuration is drawn as [Eq. (17)](#eq-17):

<a id="eq-17"></a>

$$
\mathbf{x}^\star = \mathbf{s}\odot\mathbf{r},\qquad r_i\sim Q(0,w), \tag{17}
$$

where $\mathbf r$ has independent components from a chosen one-dimensional
distribution $Q$ (`stats.norm` by default; logistic, hypsecant, Laplace and
Cauchy are also available), and $w=\eta\,w_\text{scale}\sqrt{T}$ is calibrated
from the temperature-dependent mean-square displacements estimated with a few
force-displacement relations
([Atomic displacement probability distribution](#atomic-displacement-probability-distribution)). The width is found by a search loop and the per-atom
amplitude vector $\mathbf s$ (`xscale`) is modified after every evaluation by
the feedback described below. Only after this burn-in/width search
(`maxburn`) are `nsamples` configurations collected and reshaped to the
target energy distribution by the histogram algorithm
([Default algorithm: energy-histogram weighting](#default-algorithm-energy-histogram-weighting)).

The Cartesian displacements of different atoms are independent by
construction, apart from the shared amplitude corrections: inter-atomic
correlations are absent from the generator itself and have to be inferred
from the measured virials. This is the legacy "fixed prior corrected by
feedback" scheme from which the canonical sampler departs.

### Equilibration between degrees of freedom in Cartesian coordinates

The procedure described in [General idea of HECSS](#general-idea-of-hecss) leads to the statistical ensemble with correctly distributed total energy. This is equivalent to the correct temperature of the system but not necessarily to the *thermodynamic equilibrium*, since different degrees of freedom (DOF) may carry different portions of the total energy. To make the temperature of each DOF the same, the sampling procedure employs a similar scheme to each set of symmetry-connected DOFs as is used for total energy - making each averaged virial the same for these DOFs. This procedure is particularly effective for systems with many DOFs connected by symmetry (e.g. regular crystals). It seems less effective for systems with very low symmetry (e.g. decorated surfaces or molecules). The principle still works, only the large number of DOFs makes for large statistical fluctuations for each DOF - due to the low statistics and less effective averaging.

In detail, at each step the virial for each DOF is calculated with relation to temperature:

<a id="eq-18"></a>

$$
\mu = \frac{\left|f x \right|}{k_B T} \tag{18}
$$

where $f, x$ are newly generated displacements and forces for each DOF. This quantity gets averaged over all images of the particular DOF in the supercell/structure: $\bar\mu = \langle \mu \rangle_{DOF} $.
The amplitude correction is calculated with a sigmoid
$g(x)=1/(1+\exp(-x))$, as in [Eq. (19)](#eq-19), similar to the one used for
the total energy step. The value of the computed function is used to multiply the actual amplitude correction factors $s_n$ to get the factor for the next step in the procedure (at the start $s_0=1$):

<a id="eq-19"></a>

$$
s_{n+1} = s_{n} \left( 1 - 2 \delta_{eq}
                \left( g
                     \left( \frac{\sqrt{\bar\mu}-1}{\sigma_{eq}}
                     \right) - 0.5
                \right)
           \right) \tag{19}
$$

where $\delta_{eq}, \sigma_{eq}$ define the maximum size of the correction and the half-width of the approximately linear part of the $g$ function, respectively. The calculated values are further normalised in the following way:

<a id="eq-20"></a>

$$
    s_{n+1} \leftarrow \frac{s_{n+1}}{\sqrt{\langle s_{n+1}^2 \rangle_{DOF}}}, \tag{20}
$$

to keep the total energy unchanged. We denote here $\langle \rangle_{DOF}$ the mean calculated over all images of the same DOF in the system. Finally $s_{n+1}$ are mixed with the $s_n$ values from the previous step, with the mixing factor $\chi\in[0,1]$ (by default $\chi=1$, i.e. no mixing):

<a id="eq-21"></a>

$$
    s_{n+1} \leftarrow \chi s_{n+1} + (\chi - 1)s_n. \tag{21}
$$

These coefficients are calculated for each DOF separately and used in the next step to scale generated displacements of all images of the particular DOF.

### From Metropolis-Hastings to histogram weighting

The pre-0.6 sampler generated configurations with Metropolis-Hastings MCMC
and replaced its crude integer weights with weights computed directly from
the target energy distribution ([Default algorithm: energy-histogram weighting](#default-algorithm-energy-histogram-weighting)). The M-H code is no longer part of the public API — it is kept in
`archive/` for reference — but the argument is recorded here because it
explains where the histogram algorithm came from and why it is not, on its
own, an exact canonical sampler.

### What changed in the canonical sampler

| Aspect | `hecss_sampler` (legacy) | `hecss canonical` (0.8+) |
|---|---|---|
| Proposal | Fixed Cartesian prior with width from MSD; atoms drawn independently | Exact canonical Gaussian of the fitted harmonic model in normal modes |
| Equilibration | Sigmoid feedback on per-DOF Cartesian amplitudes, iterated to `maxburn` | $\tfrac12 k_B T$ per quadratic mode by construction |
| Reaching the target | Histogram shaping of the sampled energy distribution | Importance reweighting of the harmonic proposal; shaping only for the written ensemble |
| Output step | `make_sampling` histogram weighting | Histogram weighting restored in 0.8.2; `systematic_resample` only for explicit `--n-out` |
| Execution | Serial sampling; `nwork` reserved for future use | Independent batches evaluated concurrently with `nwork` |

Details and rationale are in [equilibration in normal modes](#equilibration-of-degrees-of-freedom-in-normal-modes),
[importance reweighting](#importance-reweighting),
[systematic resampling](#alternative-algorithm-systematic-resampling) and
[efficiency and parallelism](#efficiency-reproducibility-and-scope).

## Reference

Physical foundation: [SciPost Phys. 10, 129 (2021)](https://scipost.org/SciPostPhys.10.6.129).
