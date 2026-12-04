"""The core functionality of the HECSS module.

The `HECSS` class and its amplitude-feedback sampler are **deprecated**.
Use the new ``fit → generate → reweight`` pipeline in :mod:`hecss.pipeline`
and :mod:`hecss.generator` instead. The legacy sampler is kept for comparison
during development and will be removed in a future release.
"""

import warnings
import pathlib
import sys

import ase
import ase.units as un
import numpy as np
from ase.calculators import calculator
from ase.data import chemical_symbols
from fastcore.basics import patch
from numpy import sqrt
from scipy import stats
from scipy.special import expit
from spglib import get_symmetry_dataset
from tqdm.auto import tqdm

from hecss.util import get_cell_data

_disp_dists = {
    'normal'   : stats.norm,
    'logistic' : stats.logistic,
    'hypsecant': stats.hypsecant,
    'laplace'  : stats.laplace,
    'cauchy'   : stats.cauchy,
}


class HECSS:
    '''
    Class encapsulating the sampling and weight generation 
    for the **deprecated** HECSS amplitude-feedback algorithm.
    
    .. deprecated:: 0.7.0
       The amplitude-feedback sampler is replaced by the fit → generate → reweight
       pipeline in :mod:`hecss.pipeline`. This class is kept for comparison during
       development and will be removed in a future release.
    
    Create the HECSS sampling object. It is intended to be a single object
    per crystal `cryst` used to run samplers for one or more temperatures.
    The object holds data common to all samplers (structure, calculator etc.).
    The other parameters are set per sampler. The set of samplers, indexed 
    by temperature is hold inside the `HECSS` object in the `samplers` dictionary.
    
    #### Arguments
    
    * cryst : crystal structure (ASE `Atoms` object) 
    * calc  : ASE calculator or a callable returning a fresh one. A single
              calculator instance is reused; a callable is invoked once per
              sampler (i.e. once per temperature).
    * width : eta, displacement scaling parameter, approx 1.0. If None, it is
              estimated from forces on the first `sample()` call.
    * maxburn : max. number of initial burn-in samples
    * w_search : use width/eta searching algorithm (default True)
    * disp_dist : use different distribution instead of `stats.norm` 
                   as the displacement distribution.
    * directory : basic calculation directory used by directory based calculators
    * pbar : show progress bar during calculations
    
    '''
    
    
    def __init__(self, cryst, calc, width=None, maxburn=20, w_search=True,
                 disp_dist = 'normal', directory=None, pbar=False):
        
        warnings.warn(
            "HECSS amplitude-feedback sampler is deprecated; "
            "use hecss.pipeline.run() for the fit → generate → reweight pipeline.",
            DeprecationWarning,
            stacklevel=2,
        )
        
        self.cryst = cryst
        self.calc = calc
        self.Ep0 = None
        self.maxburn = maxburn
        self.w_search = w_search
        if directory is None :
            self.directory = f'calc'
        else :
            self.directory = directory
        self._eta_list = []
        self._eta_samples = []
        self.w_scale = 1e-3 # Overall scale in w(T) function (Ang/sqrt(K))
        self.eta = width # width = eta * w_scale sqrt(T)
        self.xscale_init = np.ones((len(self.cryst),3))
        
        self.Q = stats.norm
        try :
            self.Q = _disp_dists[disp_dist]
        except KeyError:
            print(f'Warning: {disp_dist} displacement distribution not supported.\n'
                  'Keeping normal displacement distribution')
            
        self.pbar = None
        self._pbar = None
        if pbar is not None:
            self.pbar = pbar
            
        self.samplers = {}
        
    def smpl_print(self):
        return
        max_r = 15
        if pbar:
            if i==0:
                pbar.set_postfix(Sample='burn-in', n=k, w=w,
                                 dE=f'{(e_star-E_goal)/Es:+6.2f} sigma', 
                                 xs=f'{sqrt(xscale.std()):6.3f}')
            else :
                pbar.set_postfix(xs=f'{sqrt(xscale.std()):6.3f}', config=f'{i:04d}', 
                                 w=w, w_bar=f'{np.mean([_[0] for _ in wl]) if wl else w:7.3f}')
        elif pbar is None :
            if i==0:
                print(f'Burn-in sample {sqrt(xscale.std()):6.3f}:{k}'
                      f'  w:{w:.4f}'
                      f'  dE:{(e_star-E_goal)/Es:+6.2f} sigma', end='\n')
            else :
                print(f'Sample {sqrt(xscale.std()):6.3f}:{n:04d}'
                      f'w:{w:.4f}  <w>:{np.mean([_[0] for _ in wl]) if wl else w:.4f}', end='\n')
            sys.stdout.flush()
        else :
            pass

        
    def print_xs(self, c, s):
        return
        elmap = c.get_atomic_numbers()
        for el in sorted(set(elmap)):
            print(f'{chemical_symbols[el]:2}: {s[elmap==el,:].mean():8.4f}', end='  ')
        print()
        
    

@patch 
def __get_calculator(self: HECSS):
    '''
    Produce a new calculator each time it is called.
    If constructor produces new calculator, just call it.
    Otherwise pass the calc attribute.
    '''
    return self.calc() if callable(self.calc) else self.calc    

@patch 
def _estimate_width_scale_ser(self: HECSS, n=1, Tmin=0, Tmax=600, set_scale=True, pbar=None):
    r'''
    Serial version of w-estimator.
    Estimate coefficient between temperature and displacement scale (eta).
    Calculate energy increase from the `n` temperatures uniformly 
    distributed between 0 and `Tmax` and calculate avarage $\sqrt{E-E0/T}$
    which is a width scale for a given temperature:
    $$
        w = \eta\sqrt{T}
    $$
    which comes from the assumed approximate relationship:
    $$
        \frac{E(w(T))-E_0}{T} \approx \mathrm{const} = \eta^2.
    $$
    
    #### Input
    * `n`    - number of sampling points
    * `Tmin` - min sampled temperature
    * `Tmax` - max sampled temperature
    * `set_scale` - set scale parameter in the class after run
    * `pbar` - show progress bar during calculation
    
    '''

    nat = len(self.cryst)
    dim = (nat, 3)    
    
    cr = ase.Atoms(self.cryst.get_atomic_numbers(), 
                   cell=self.cryst.get_cell(),
                   scaled_positions=self.cryst.get_scaled_positions(),
                   pbc=True, 
                   calculator= self.__get_calculator())

        
    while len(self._eta_list) < n:
        T = stats.uniform.rvs(Tmin, Tmax-Tmin) # Kelvin
        if not T:
            continue
        w = self.w_scale * np.sqrt(T)
        dx = self.Q.rvs(size=dim, scale=w)
        cr.set_positions(self.cryst.get_positions()+dx)
        try :
            cr.calc.set(directory=f'{self.directory}/w_est/{len(self._eta_list):03d}')
        except AttributeError :
            # Calculator is not directory-based
            # Ignore the error
            pass
        E = cr.get_potential_energy()
        if E <= self.Ep0:
            print('Undistorted supercell energy is above the distorted cell energy!', file=sys.stderr)
            print('Make sure the supercell is calculated as single point and with the same params.', file=sys.stderr)
        
        assert E > self.Ep0
        try :
            if not cr.calc.converged:
                print(f'The calculation in {cr.calc.directory} did not converge.', file=sys.stderr)
                print('Ignoring and replacing with new displacement.', file=sys.stderr)
                continue
        except AttributeError:
            # convergence not supported in calculator
            pass
            
        i = len(self._eta_list)
        self._eta_samples.append((i, i, dx, cr.get_forces(), (E-self.Ep0)/nat))
        self._eta_list.append([w, T, (E-self.Ep0)/nat])
        
        if pbar:
            pbar.update()


@patch 
def estimate_width_scale(self: HECSS, n=1, Tmin=0, Tmax=600, 
                         set_scale=True, pbar=None, nwork=None):
    r'''
    Estimate coefficient between temperature and displacement scale (eta).
    Calculate energy increase from the `n` temperatures uniformly 
    distributed between 0 and `Tmax` and calculate avarage $\sqrt{E-E0/T}$
    which is a width scale for a given temperature:
    $$
        w = \eta\sqrt{T}
    $$
    which comes from the assumed approximate relationship:
    $$
        \frac{E(w(T))-E_0}{T} \approx \mathrm{const} = \eta^2.
    $$
    
    #### Input
    * `n`    - number of sampling points
    * `Tmin` - min sampled temperature
    * `Tmax` - max sampled temperature
    * `set_scale` - set scale parameter in the class after run
    * `pbar` - show progress bar during calculation
    * `nwork` - if not None, number of parallel workers to use.
                Only supported for VASP, 0 => unlimited.

    #### Output
    Returns `(mean, std, xscale)`: the mean width scale eta, its standard
    deviation over the sampled temperatures, and the per-element amplitude
    correction matrix with the shape of the atomic positions.
    '''
    
    if not (np.isfinite(Tmin) and np.isfinite(Tmax) and 0 <= Tmin < Tmax):
        raise ValueError(f'Invalid temperature range: Tmin={Tmin}, Tmax={Tmax}')

    if self.Ep0 is None:
        self.Ep0 = self.cryst.get_potential_energy()
    E0 = self.Ep0

    close_pbar = False
    
    if self.pbar and pbar is None:
        pbar = tqdm(total=n)
        close_pbar = True
    
    if pbar:
        pbar.reset(n)
        pbar.set_postfix_str('eta estimation')
        if self._eta_list:
            pbar.update(len(self._eta_list))

    # Execute async/parallel version if possible
    try :
        # Rises NotImplementedError exception for unsupported calculators
        # and for nwork=None call (i.e. serial version)
        self._estimate_width_scale_aio(n, Tmin, Tmax, set_scale, pbar, nwork)
    except NotImplementedError:
        if nwork is not None:
            # Warn if the call was for parallel version with unsupported
            # calculator. Silent, if the call was for serial version. 
            print('WARNING: Parallel execution only supported for VASP.')
            print('Running serial version')
        self._estimate_width_scale_ser(n, Tmin, Tmax, set_scale, pbar)           

    wm = np.array(self._eta_list).T
    pathlib.Path(f'{self.directory}/w_est/').mkdir(parents=True, exist_ok=True)
    np.savetxt(f'{self.directory}/w_est/w_est.dat', wm.T, 
               header=f'w, T, (E-E0)/nat ; Tmax: {Tmax} K ')
    y = np.sqrt((3*wm[1]*un.kB)/(2*wm[2]))
    m = y.mean()
    
    dim = (len(self.cryst), 3)    
    xscale = np.ones(dim)
    vir = np.array([abs(s[2]*s[3]) for s in self._eta_samples])
    vir /= vir.mean(axis=(-1,-2))[:,None,None]

    elems = self.cryst.get_chemical_symbols()
    for n, el in enumerate(set(elems)):
        elmask = np.array(elems)==el
        xscale[elmask] = 1/np.sqrt(vir[:, elmask, :].mean())
    
    if pbar and close_pbar:
        pbar.close()
    
    if set_scale:
        self.eta = m
        self.xscale_init = xscale
        
    return m, y.std(), xscale

@patch
def _sampler_ser(self: HECSS, T_goal, N=None, delta_sample=0.01, sigma=2,
             eqdelta=0.05, eqsigma=0.2, xi=1, chi=1,
             modify=None, modify_args=(), symprec=1e-5,
             width_list=None, dofmu_list=None, xscale_list=None,
             verb=True, ):
    '''
    The core functionality of the module is implemented in this generator function 
    which yields samples of the prior distribution. This is an internal implementation 
    mechanism. In principle, it can be used by outside code but it is **strongly** 
    discouraged as the implementation details may change without any notice 
    (even for minor revisions).
    
    This is a generator and cannot be used as regular function. 
    It is intended to be used as a source of the sequence of 
    configurations in the `for` loop and must be closed after 
    finishing the iteration. On the other hand, the iteration 
    may be continued if additional samples are required. 
    The state is preserved until the .close() method is called.
    The sampling loop may be run for `N` iterations or indefinitely (default).

    
    #### INPUT
    T_goal       : Target temperature in Kelvin
    N            : Number of iterations. If None (default) the generator never stops.
    delta_sample : Prior width adaptation rate. The default is sufficient in most cases.
    sigma        : Range around E0 in sigmas to stop w-search mode
    eqdelta      : Max. speed of amplitude correction from step to step (0.05=5%)
    eqsigma      : Half width of linear part of amplitude correction function.
    xi           : strength of the amplitude correction term [0-1]
    chi          : strength of the amplitude correction term mixing [0-1]
    xscale_init  : Initial values of the amplitude correction coefficients.
                   Array with shape `cryst.get_positions().shape`.
                   May be generated with `calc_init_xscale` function.
    Ep0          : T=0 energy (base, no displacements), if None (default) calculate E0.
    modify       : pass your own pre-processing function to modify the structure 
                   before calculation. The function must return a  (e, f) tuple
                   with energy of the structure (e, scalar) and forces (f, array).
    modify_args  : tuple of extra positional arguments for modify function
    symprec      : symmetry detection treshold for spglib functions
    directory    : (only for VASP calculator) directory for calculations and generated samples. 
                   If left as None, the `calc/{T_goal:.1f}K/` will be used and the generated 
                   samples will be stored in the `smpl/{i:04d}` subdirectories.
    verb         : print verbose progress messages for interactive use
    
    **Output parameters**
    
    width_list   : Output parameter. If not None, store in passed list the sequence of widths.
    dofmu_list   : Output parameter. If not None, store in passed list the array of DOF virials
                   relative to temperature (T_goal).
    xscale_list  : Output parameter. If not None, store in passed list the array of amplitude 
                   correction coefficients (normalized). May be used to generate `xscale_init`
                   values with the help of `calc_init_xscale` function.

    #### OUTPUT
    The generator yields samples from the prior distribution at T_goal temperature 
    as tuples: (number, index, displacement, forces, energy):
    
    - number       : sample number, always increasing
    - index        : integer numbering the samples in the `smpl` subdirectory. 
                     Index repeats if the sample is repeated in the sequence. 
    - displacement : set of atomic displacements (in A) in the sample (numpy array)
    - forces       : set of forces (in eV/A) generated by the displacement
    - energy       : potential energy of the configuration

    '''    
    
    if self._pbar :
        self._pbar.set_postfix_str('Initialization')
        
    nat = len(self.cryst)
    dim = (nat, 3)
    # lattice = np.array(cell.get_cell().T, dtype="double", order="C")
    # positions = np.array(cell.get_scaled_positions(), dtype="double", order="C")
    # numbers = np.array(cell.get_atomic_numbers(), dtype="intc")
    symm = get_symmetry_dataset(get_cell_data(self.cryst), symprec=symprec)
    dofmap = symm.mapping_to_primitive
    dof = list(sorted(set(dofmap)))
    dofmu = np.ones((len(dof), 3))
    mu = np.ones(dim)

    xscale = np.array(self.xscale_init)
    assert xscale.shape == dim

    # Initialise dofxs from data passed in xscale_init
    dofxs = np.array([xscale[dofmap==d,:].mean(axis=0) for d in dof])
    assert dofxs.shape == dofmu.shape
            
    xi = max(0,xi)
    xi = min(1,xi)

    assert 0 <= xi <= 1 
    
    chi = max(0,chi)
    chi = min(1,chi)

    assert 0 <= chi <= 1 
    
    if self.Ep0 is None:
        self.Ep0 = self.cryst.get_potential_energy()
    Ep0 = self.Ep0
    
    E_goal = 3*T_goal*un.kB/2
    Es = np.sqrt(3/2)*un.kB*T_goal/np.sqrt(nat)   
    
    eta = self.eta
    w = self.eta * self.w_scale * np.sqrt(T_goal) 
    w_prev = w

    
    if width_list is None :
        wl = []
    else :
        wl = width_list

    Q = self.Q
    P = Q.pdf
    
    i = 0
    n = 0
    
    if self.directory is None :
        basedir = f'calc/T_{T_goal:.1f}K'
    else :
        basedir = f'{self.directory}/T_{T_goal:.1f}K'

    cr = ase.Atoms(self.cryst.get_atomic_numbers(), 
                   cell=self.cryst.get_cell(),
                   scaled_positions=self.cryst.get_scaled_positions(),
                   pbc=True, 
                   calculator= self.calc() if callable(self.calc) else self.calc)
    
    try :
        cr.calc.set(directory=f'{basedir}/smpl/{i:04d}')
    except AttributeError :
        # Calculator is not directory-based
        # Ignore the error
        pass

    # Start from the equilibrium position
    e = 0
    x = np.zeros(dim)
    f = np.zeros(dim)
    
    k = 0
    
    if self._pbar:
        self._pbar.set_postfix_str(f'sampling eta={self.eta:.3g}')

    while True:

        # print_xs(cryst, xscale)
        #x_star =  Q.rvs(size=dim, scale=w * w_scale * xscale)
        x_star = xscale * Q.rvs(size=dim, scale=w)

        assert x_star.shape == dim        

        if verb and (n>0 or k>0):
            self.smpl_print()
        
        cr.set_positions(self.cryst.get_positions()+x_star)
        try :
            cr.calc.set(directory=f'{basedir}/smpl/{i:04d}')
        except AttributeError :
            pass

        try :
            if modify is not None:
                e_star, f_star = modify(cr, self.cryst, 's', *(modify_args or ()))
            else:
                e_star = cr.get_potential_energy()
                f_star = cr.get_forces()
                if not cr.calc.converged:
                    print(f"Calculator in {cr.calc.directory} did not converge.\n", file=sys.stderr)
                    print("Replacing with next displacement.", file=sys.stderr)
                    continue
        except AttributeError:
            # convergence not supported in calculator
            pass
        except calculator.CalculatorError:
            print(f"Calculator in {cr.calc.directory} faild.\n", file=sys.stderr)
            print("Replacing with next displacement.", file=sys.stderr)
            continue

        e_star = (e_star-Ep0)/nat
        
        wl.append((w/(self.w_scale*np.sqrt(T_goal)),e_star))

        if i==0 :
            # w-search mode
            delta = 10 * delta_sample
        else :
            # sampling mode
            delta = delta_sample

        w_prev = w

        # Equilibrate all degrees of freedom
        mu = np.abs(f_star*x_star)/(un.kB*T_goal)
        # mu = np.abs(f_star*x_star)/(np.abs(f_star*x_star).mean())
        
        # Avarage mu over images of the atom in the P.U.C.
        dofmu = np.array([mu[dofmap==d,:].mean(axis=0) for d in dof])

        # We use sqrt(mu) since the energy is quadratic in position
        # eqdelta = 0.05 => 5% maximum change in xscale from step to step
        # eqsigma = 0.2 => half width/sharpness of the sigmoid, 
        #                  roughly linear part of the curve
        dofxs *= (1-2*eqdelta*(expit((np.sqrt(dofmu)-1)/eqsigma)-0.5))
        
        # We need to normalize to unchanged energy ~ xs**2
        # The scale must be back linear in xs, thus sqrt(<xs>)
        dofxs /= np.sqrt((dofxs**2).mean())
        
        xscale = (chi * dofxs[dofmap] + xscale * (1 - chi))
        
        # mix with unity: (xi*xs + (1-xi)*1), 0 < xi < 1
        xscale = (xi*xscale + np.ones(dim) - xi) 

        if xscale_list is not None:
            xscale_list.append(np.array(xscale))

        if dofmu_list is not None:
            dofmu_list.append(np.array(dofmu))
        
        if self.w_search :
            w = w*(1-2*delta*(expit((e_star-E_goal)/Es/3)-0.5))
            eta = w/(self.w_scale*np.sqrt(T_goal))
            if i==0 and abs(e_star-E_goal) > 3*sigma*Es :
                # We are in w-search mode but still far from E_goal
                # Continue
                k += 1
                if k>self.maxburn :
                    print(f'\nError: reached maxburn ({self.maxburn}) without finding target energy.\n'+
                        f'You probably need to change initial width parameter (current:{w})' +
                        f' to a {"higher" if (e_star-E_goal)<0 else "lower"} value.')
                    return
                # Continue searching for proper w
                if self._pbar:
                    self._pbar.set_postfix_str(f'w search: eta={eta:.3g} ({(e_star-E_goal)/(sigma*Es):.2g})')
                continue

        if i==0 :
            # We are in w-search mode and just found a proper w
            # switch to sampling mode by cleaning up after the initial samples
            # clean up the w table
            wl.clear()

        x = x_star
        e = e_star
        f = f_star
        i += 1
        n += 1
        
        if self._pbar:
            self._pbar.set_postfix_str(f'sampling eta={eta:.3g}')
        self.smpl_print()
        if self._pbar:
            self._pbar.update()

        yield n, i-1, x, f, e
        
        if N is not None and n >= N:
            # print('Generator terminated')
            break

@patch
def sample(self: HECSS, T, N, sentinel=None, sentinel_args={}, nwork=None, **kwargs):
    '''
    Generate N samples using `HECSS._sampler_(ser/aio)` generator.
    `sentinel` parameter is a call-back function 
    which is called on every sample to decide if the
    iteration should be stopped early. If it returns
    True the iteration will be stopped and the current 
    list of samples is returned. The sentinel is called
    *after* generating each sample (i.e. first time after 
    first sample is produced). This may take considerable 
    time at the start since first initial and burn-in 
    samples must be produced.
    
    The sampling loop may be run for `N` iterations or indefinitely.

    
    #### INPUT
    * T            : Target temperature in Kelvin
    * N            : Number of iterations.
    * sentinel     : callback `sentinel(sample, samples, **sentinel_args)`;
                     returning True stops the run early.
    * sentinel_args: keyword arguments passed to the sentinel callback.
    * nwork        : reserved for future parallel sampling. It does not
                     affect sampling; -k only controls width estimation.
    * delta_sample : Prior width adaptation rate. The default is sufficient in most cases.
    * sigma        : Range around E0 in sigmas to stop w-search mode
    * eqdelta      : Max. speed of amplitude correction from step to step (0.05=5%)
    * eqsigma      : Half width of linear part of amplitude correction function.
    * xi           : strength of the amplitude correction term [0-1]
    * chi          : strength of the amplitude correction term mixing [0-1]
    Set `sampler.xscale_init` before calling `sample()` to supply initial
    amplitude correction coefficients. The array must have shape
    `cryst.get_positions().shape`; use `calc_init_xscale` to generate it.
    * Ep0          : T=0 energy (base, no displacements), if None (default) calculate E0.
    * modify       : pass your own pre-processing function to modify the structure 
                   before calculation. The function must return a  (e, f) tuple
                   with energy of the structure (e, scalar) and forces (f, array).
    * modify_args  : tuple of extra positional arguments passed to `modify`
    * symprec      : symmetry detection treshold for spglib functions
    * directory    : (only for VASP calculator) directory for calculations and generated samples. 
                   If left as None, the `calc/{T_goal:.1f}K/` will be used and the generated 
                   samples will be stored in the `smpl/{i:04d}` subdirectories.
    * reuse_base   : None or the base calculator created by restarting the ground 
                   state config. If None the base will be recalculated at the start of the run.
                   If the value is a calculator - the energy from this calculator will be used 
                   as ground state energy for the calculation. Be careful to have the same setup 
                   in calc and reuse_base, otherwise the ground state energy and distribution 
                   will be wrong.
    * verb         : print verbose progress messages for interactive use
    
    **Output parameters**
    
    * width_list   : Output parameter. If not None, store in passed list the sequence of widths.
    * dofmu_list   : Output parameter. If not None, store in passed list the array of DOF virials
                   relative to temperature (T_goal).
    * xscale_list  : Output parameter. If not None, store in passed list the array of amplitude 
                   correction coefficients (normalized). May be used to generate `xscale_init`
                   values with the help of `calc_init_xscale` function.

    #### OUTPUT
    The returns a list of samples from the prior distribution at T=T_goal as list of tuples
    (number, index, displacement, forces, energy):
    
    - number       : sample number, always increasing
    - index        : integer numbering the samples in the `smpl` subdirectory. 
                     Index repeats if the sample must be repeated in the sequence. 
    - displacement : set of atomic displacements (in A) in the sample (numpy array)
    - forces       : set of forces (in eV/A) generated by the displacement
    - energy       : potential energy of the configuration

    '''    


    # This is a workaround for the miss-design of tqdm 
    # where bool() for total==None returns error 
    # if self.pbar is not None and self.pbar is not False:
    #     self.pbar.reset(N)

    if not np.isfinite(T) or T <= 0:
        raise ValueError(f'Temperature must be finite and positive: T={T}')
    if N is not None and N < 1:
        return []

    self._pbar = None
    if self.pbar:
        self._pbar = tqdm(total=N)

    if nwork is not None:
        print('Parallel sampling is not available yet; sampling runs serially. '
              '-k affects width estimation only.')

    if self.eta is None:
        width, sigma, xscale = self.estimate_width_scale(2, T, pbar=self._pbar)
        if sigma > width/5 :
            print(f'Warning: low accuracy eta estimation: {width:.2g}±{sigma:.2g}')

    smpls = []
    if self._pbar:
        self._pbar.reset(N)

    if T in self.samplers:
        generator = self.samplers[T]
    else :
        # The async sampler is kept as a seed for future parallel sampling.
        generator = self._sampler_ser(T, **kwargs)
        self.samplers[T] = generator

    for smpl in generator:
        smpls.append(smpl)
        if sentinel is not None and sentinel(smpl, smpls, **sentinel_args):
            break
        if len(smpls) >= N:
            break
    # self.total_N += len(smpls)
    # print(kwargs)
    if self._pbar :
        self._pbar.close()
        self._pbar=None
    return smpls

from hecss.optimize import make_sampling


@patch
def generate(self: HECSS, S, T=None, sigma_scale=1.0, border=False, probTH=0.25, 
                  Nmul=4, N=None, nonzero_w=True, debug=False):
    '''
    Generate new sample with normal energy probability distribution
    corresponding to temperature `T` and size of the system inferred 
    from data. The output is generated by multiplying samples passed in `S`
    proportionally to the weights generated by `get_sample_weights`
    and assuming the final dataset will be `Nmul` times longer 
    (or the length `N` which takes precedence). If `nonzero_w` is `True`
    the data multipliers in the range (probTH, 1) will be clamped to 1,
    to avoid losing low-probability data. This will obviously deform the
    distribution but may be beneficial for the interaction model constructed
    from the data. The data on output will be ordered in increasing energy
    and re-numbered. The configuration index is retained.
    The work is directly delegated to the `make_sampling` function.
    
    #### Input
    * `S`           - list of samples generated by HECSS sampler ([n, i, x, f, e])
    * `T`           - temperature in kelvin, mean energy by default
    * `sigma_scale` - scaling factor for variance. Defaults to 1.0.
    * `border`      - make border samples account for unrepresented part of domain
    * `probTH`      - threshold for probability (N*weight) clamping.
    * `Nmul`        - data multiplication factor. The length of output data will be
                      approximately `Nmul*len(data)`.
    * `N`           - approximate output data length. Takes precedence over `Nmul`
    * `nonzero_w`   - prevent zero weights for data with weights in (probTH, 1) range
    * `debug`       - plot diagnostic plots
    
    #### Output
    Weighted, sorted by energy and re-numbered samples as a new list. 
    The data in the list is just reference-duplicated, not copied.
    Thus the data elements should not be modified.
    The format is the same as the data produced by `HECSS` sampler.
    
    '''
    if T is None:
        T = 2*np.mean([s[-1] for s in S])/3/un.kB
    return make_sampling(S, T, sigma_scale=sigma_scale, border=border, probTH=probTH,
                         Nmul=Nmul, N=N, nonzero_w=nonzero_w, debug=debug)    


@patch
async def __sampler_aio(self: HECSS, T_goal, N=None, delta_sample=0.01, sigma=2,
             eqdelta=0.05, eqsigma=0.2, xi=1, chi=1,
             modify=None, modify_args=(), symprec=1e-5,
             width_list=None, dofmu_list=None, xscale_list=None,
             verb=True, ):
    '''
    The core functionality of the module is implemented in this generator function 
    which yields samples of the prior distribution. This is an internal implementation 
    mechanism. In principle, it can be used by outside code but it is **strongly** 
    discouraged as the implementation details may change without any notice 
    (even for minor revisions).
    
    This is a generator and cannot be used as regular function. 
    It is intended to be used as a source of the sequence of 
    configurations in the `for` loop and must be closed after 
    finishing the iteration. On the other hand, the iteration 
    may be continued if additional samples are required. 
    The state is preserved until the .close() method is called.
    The sampling loop may be run for `N` iterations or indefinitely (default).

    
    #### INPUT
    T_goal       : Target temperature in Kelvin
    N            : Number of iterations. If None (default) the generator never stops.
    delta_sample : Prior width adaptation rate. The default is sufficient in most cases.
    sigma        : Range around E0 in sigmas to stop w-search mode
    eqdelta      : Max. speed of amplitude correction from step to step (0.05=5%)
    eqsigma      : Half width of linear part of amplitude correction function.
    xi           : strength of the amplitude correction term [0-1]
    chi          : strength of the amplitude correction term mixing [0-1]
    xscale_init  : Initial values of the amplitude correction coefficients.
                   Array with shape `cryst.get_positions().shape`.
                   May be generated with `calc_init_xscale` function.
    Ep0          : T=0 energy (base, no displacements), if None (default) calculate E0.
    modify       : pass your own pre-processing function to modify the structure 
                   before calculation. The function must return a  (e, f) tuple
                   with energy of the structure (e, scalar) and forces (f, array).
    modify_args  : tuple of extra positional arguments for modify function
    symprec      : symmetry detection treshold for spglib functions
    directory    : (only for VASP calculator) directory for calculations and generated samples. 
                   If left as None, the `calc/{T_goal:.1f}K/` will be used and the generated 
                   samples will be stored in the `smpl/{i:04d}` subdirectories.
    verb         : print verbose progress messages for interactive use
    
    **Output parameters**
    
    width_list   : Output parameter. If not None, store in passed list the sequence of widths.
    dofmu_list   : Output parameter. If not None, store in passed list the array of DOF virials
                   relative to temperature (T_goal).
    xscale_list  : Output parameter. If not None, store in passed list the array of amplitude 
                   correction coefficients (normalized). May be used to generate `xscale_init`
                   values with the help of `calc_init_xscale` function.

    #### OUTPUT
    The generator yields samples from the prior distribution at T_goal temperature 
    as tuples: (number, index, displacement, forces, energy):
    
    - number       : sample number, always increasing
    - index        : integer numbering the samples in the `smpl` subdirectory. 
                     Index repeats if the sample is repeated in the sequence. 
    - displacement : set of atomic displacements (in A) in the sample (numpy array)
    - forces       : set of forces (in eV/A) generated by the displacement
    - energy       : potential energy of the configuration

    '''    
    
    if self._pbar :
        self._pbar.set_postfix_str('Initialization')
        
    nat = len(self.cryst)
    dim = (nat, 3)
    # lattice = np.array(cell.get_cell().T, dtype="double", order="C")
    # positions = np.array(cell.get_scaled_positions(), dtype="double", order="C")
    # numbers = np.array(cell.get_atomic_numbers(), dtype="intc")
    symm = get_symmetry_dataset(get_cell_data(self.cryst), symprec=symprec)
    dofmap = symm['mapping_to_primitive']
    dof = list(sorted(set(dofmap)))
    dofmu = np.ones((len(dof), 3))
    mu = np.ones(dim)

    xscale = np.array(self.xscale_init)
    assert xscale.shape == dim

    # Initialise dofxs from data passed in xscale_init
    dofxs = np.array([xscale[dofmap==d,:].mean(axis=0) for d in dof])
    assert dofxs.shape == dofmu.shape
            
    xi = max(0,xi)
    xi = min(1,xi)

    assert 0 <= xi <= 1 
    
    chi = max(0,chi)
    chi = min(1,chi)

    assert 0 <= chi <= 1 
    
    if self.Ep0 is None:
        self.Ep0 = self.cryst.get_potential_energy()
    Ep0 = self.Ep0
    
    E_goal = 3*T_goal*un.kB/2
    Es = np.sqrt(3/2)*un.kB*T_goal/np.sqrt(nat)   
    
    eta = self.eta
    w = self.eta * self.w_scale * np.sqrt(T_goal) 
    w_prev = w

    
    if width_list is None :
        wl = []
    else :
        wl = width_list

    Q = self.Q
    P = Q.pdf
    
    i = 0
    n = 0
    
    if self.directory is None :
        basedir = f'calc/T_{T_goal:.1f}K'
    else :
        basedir = f'{self.directory}/T_{T_goal:.1f}K'

    cr = ase.Atoms(self.cryst.get_atomic_numbers(), 
                   cell=self.cryst.get_cell(),
                   scaled_positions=self.cryst.get_scaled_positions(),
                   pbc=True, 
                   calculator= self.calc() if callable(self.calc) else self.calc)
    
    try :
        cr.calc.set(directory=f'{basedir}/smpl/{i:04d}')
    except AttributeError :
        # Calculator is not directory-based
        # Ignore the error
        pass

    # Start from the equilibrium position
    e = 0
    x = np.zeros(dim)
    f = np.zeros(dim)
    
    k = 0
    
    if self._pbar:
        self._pbar.set_postfix_str(f'sampling eta={self.eta:.3g}')

    while True:

        # print_xs(cryst, xscale)
        #x_star =  Q.rvs(size=dim, scale=w * w_scale * xscale)
        x_star = xscale * Q.rvs(size=dim, scale=w)

        assert x_star.shape == dim        

        if verb and (n>0 or k>0):
            self.smpl_print()
        
        cr.set_positions(self.cryst.get_positions()+x_star)
        try :
            cr.calc.set(directory=f'{basedir}/smpl/{i:04d}')
        except AttributeError :
            pass

        try :
            if modify is not None:
                e_star, f_star = modify(cr, self.cryst, 's', *(modify_args or ()))
            else:
                e_star = cr.get_potential_energy()
                f_star = cr.get_forces()
        except calculator.CalculatorError:
            print(f"Calculator in {cr.calc.directory} faild.\n", file=sys.stderr)
            print("Ignoring. Generating next displacement.", file=sys.stderr)
            continue

        e_star = (e_star-Ep0)/nat
        
        wl.append((w/(self.w_scale*np.sqrt(T_goal)),e_star))

        if i==0 :
            # w-search mode
            delta = 10 * delta_sample
        else :
            # sampling mode
            delta = delta_sample

        w_prev = w

        # Equilibrate all degrees of freedom
        mu = np.abs(f_star*x_star)/(un.kB*T_goal)
        # mu = np.abs(f_star*x_star)/(np.abs(f_star*x_star).mean())
        
        # Avarage mu over images of the atom in the P.U.C.
        dofmu = np.array([mu[dofmap==d,:].mean(axis=0) for d in dof])

        # We use sqrt(mu) since the energy is quadratic in position
        # eqdelta = 0.05 => 5% maximum change in xscale from step to step
        # eqsigma = 0.2 => half width/sharpness of the sigmoid, 
        #                  roughly linear part of the curve
        dofxs *= (1-2*eqdelta*(expit((np.sqrt(dofmu)-1)/eqsigma)-0.5))
        
        # We need to normalize to unchanged energy ~ xs**2
        # The scale must be back linear in xs, thus sqrt(<xs>)
        dofxs /= np.sqrt((dofxs**2).mean())
        
        xscale = (chi * dofxs[dofmap] + xscale * (1 - chi))
        
        # mix with unity: (xi*xs + (1-xi)*1), 0 < xi < 1
        xscale = (xi*xscale + np.ones(dim) - xi) 

        if xscale_list is not None:
            xscale_list.append(np.array(xscale))

        if dofmu_list is not None:
            dofmu_list.append(np.array(dofmu))
        
        if self.w_search :
            w = w*(1-2*delta*(expit((e_star-E_goal)/Es/3)-0.5))
            eta = w/(self.w_scale*np.sqrt(T_goal))
            if i==0 and abs(e_star-E_goal) > 3*sigma*Es :
                # We are in w-search mode but still far from E_goal
                # Continue
                k += 1
                if k>self.maxburn :
                    print(f'\nError: reached maxburn ({self.maxburn}) without finding target energy.\n'+
                        f'You probably need to change initial width parameter (current:{w})' +
                        f' to a {"higher" if (e_star-E_goal)<0 else "lower"} value.')
                    return
                # Continue searching for proper w
                if self._pbar:
                    self._pbar.set_postfix_str(f'w search: eta={eta:.3g} ({(e_star-E_goal)/(sigma*Es):.2g})')
                continue

        if i==0 :
            # We are in w-search mode and just found a proper w
            # switch to sampling mode by cleaning up after the initial samples
            # clean up the w table
            wl.clear()

        x = x_star
        e = e_star
        f = f_star
        i += 1
        n += 1
        
        if self._pbar:
            self._pbar.set_postfix_str(f'sampling eta={eta:.3g}')
        self.smpl_print()
        if self._pbar:
            self._pbar.update()

        yield n, i-1, x, f, e
        
        if N is not None and n >= N:
            # print('Generator terminated')
            break

@patch
def _sampler_aio(self: HECSS, T_goal, N=None, delta_sample=0.01, sigma=2,
             eqdelta=0.05, eqsigma=0.2, xi=1, chi=1,
             modify=None, modify_args=(), symprec=1e-5,
             width_list=None, dofmu_list=None, xscale_list=None,
             verb=True, nwork=None):
    '''
    Runner for the parallel version of the sampler.
    '''
    
    if nwork is None:
        # Silent. This is parallel version. Use serial version instead.
        raise NotImplementedError
    
    if self.calc.name in ('vasp',):
        raise NotImplementedError
    else :
        # Warn if the call was for unsupported calculator. 
        print('WARNING: Parallel execution supported only for some calculators.')
        print('Using serial version')
        raise NotImplementedError

import asyncio
import traceback

from hecss.parallel import __run_async


@patch 
async def __estimate_width_scale_aio(self: HECSS, n=1, Tmin=0, Tmax=600, 
                                     set_scale=True, pbar=None, nwork=5):
    r'''
    Async/parallel version of w-estimator. Only supported for VASP.
    Estimate coefficient between temperature and displacement scale (eta).
    Calculate energy increase from the `n` temperatures uniformly 
    distributed between 0 and `Tmax` and calculate avarage $\sqrt{E-E0/T}$
    which is a width scale for a given temperature:
    $$
        w = \eta\sqrt{T}
    $$
    which comes from the assumed approximate relationship:
    $$
        \frac{E(w(T))-E_0}{T} \approx \mathrm{const} = \eta^2.
    $$
    
    #### Input
    * `n`    - number of sampling points
    * `Tmin` - min sampled temperature
    * `Tmax` - max sampled temperature
    * `set_scale` - set scale parameter in the class after run
    * `pbar` - show progress bar during calculation
    * `nwork` - number of parallel workers; 0 or less uses all structures.

    #### Output
    This internal coroutine fills `_eta_list` and `_eta_samples`; it returns
    nothing. Use `estimate_width_scale` for the public result.
    '''
    results = []
    
    async def worker(q, i):
        while not q.empty():
            (T, w, dx, clc) = await q.get()
            try:
                # print(f'Worker {i} run task')
                returned = await clc.__calculate_aio(clc.atoms)
                # print(f'Worker {i} done task')
                results.append((T, w, dx, clc))
                if pbar:
                    pbar.update()
            except Exception as e:
                print(f"Error executing task: {e}")
                traceback.print_exc() 

    
    # print('Parallel estimate_width_scale')
    nat = len(self.cryst)
    dim = (nat, 3)    
    
    # try:
    #     [task_queue.put_nowait(asyncio.create_task(fetch_data(root_path=row['1']))) 
    #      for index, row in run_column.iterrows()]
    #     await asyncio.gather(*[worker(task_queue) for _ in range(5)]) 
    # except Exception as e:
    #     print(f"\nUnable to get data: {e}\n")
 
    
    if pbar:
       pbar.set_description('Create') 

    # Build the queue
    structs = asyncio.Queue()    
    while structs.qsize() < n - len(self._eta_list):
        cr = ase.Atoms(self.cryst.get_atomic_numbers(), 
                       cell=self.cryst.get_cell(),
                       scaled_positions=self.cryst.get_scaled_positions(),
                       pbc=True, 
                      )
        
        T = stats.uniform.rvs(Tmin, Tmax-Tmin) # Kelvin
        if not T:
            continue
        w = self.w_scale * np.sqrt(T)
        dx = self.Q.rvs(size=dim, scale=w)

        clc = self.calc.__class__()
        clc.fromdict(self.calc.asdict())
        clc.atoms.set_positions(self.cryst.get_positions()+dx)
        try :
            clc.set(directory=f'{self.directory}/w_est/{len(self._eta_list)+structs.qsize():03d}')
        except AttributeError :
            # Calculator is not directory-based
            # Ignore the error
            pass
        clc.set(command=self.calc.command)
        structs.put_nowait((T, w, dx, clc))
        if pbar:
            pbar.update()
            
    if pbar:
        pbar.reset(structs.qsize())
        pbar.set_description('Collect') 

    if nwork is None or nwork < 1:
        nwork = structs.qsize()
    await asyncio.gather(*[worker(structs, _) for _ in range(nwork)]) 

    while results:
        T, w, dx, clc = results.pop()
        E = clc.get_potential_energy()
        i = len(self._eta_list)
        self._eta_samples.append((i, i, dx, clc.get_forces(), (E-self.Ep0)/nat))
        self._eta_list.append([w, T, (E-self.Ep0)/nat])

    return

@patch 
def _estimate_width_scale_aio(self: HECSS, n=1, Tmin=0, Tmax=600, 
                              set_scale=True, pbar=None, nwork=5):
    '''
    Runner for the asynchronous version of width estimator.
    Guards against not supported calculators and serial call
    request (nwork==None) with NotImplementedError exception.
    '''
    if nwork is None:
        # Silent. This is parallel version. Use serial instead.
        raise NotImplementedError
    if self.calc.name in ('vasp',):
        __run_async(self.__estimate_width_scale_aio, n, Tmin, Tmax, set_scale, pbar, nwork)
    else :
        # Warn if the call was for parallel version with unsupported
        # calculator. Silent, if the call was for serial version. 
        print('WARNING: Parallel execution supported only for some calculators.')
        print('Using serial version')
        raise NotImplementedError
