"""The command line interface for the HECSS sampler"""


__all__ = [
    'calculate_xscale',
    'dfset_writer',
    'hecss_canonical',
    'hecss_sampler',
    'plot_bands',
    'plot_stats',
    'reshape_sample',
    'xsl_writer',
]

import ast
import math
import os
import shlex
from pathlib import Path

import ase
import click
from ase import units as un
from ase.calculators.tersoff import Tersoff
from ase.calculators.vasp import Vasp
from click.core import ParameterSource
from numpy import array, loadtxt, savetxt, sqrt

import hecss
from hecss import *
from hecss.optimize import make_sampling
from hecss.util import calc_init_xscale, write_dfset

_version_message=("HECSS, version %(version)s\n"
                  'High Efficiency Configuration Space Sampler\n'
                  '(C) 2021-2024 by Paweł T. Jochym\n'
                  '    License: GPL v3 or later')

def _save_xsl(workdir, scale, xsl, sl):
    if scale and xsl:
        with open(Path(workdir).joinpath(scale), 'at') as sf:
            for xs in xsl:
                savetxt(sf, xs, fmt='%8.5f',
                        header=f'{xs.shape}, {len(sl)}, {len(xsl)}')
        xsl.clear()


def xsl_writer(s, sl, workdir='', dfset='', scale='', xsl=None):
    """Append amplitude corrections to the scale file without writing DFSET data.

    Used as the sampler sentinel when ``--nodfset`` is combined with
    ``--scale``. `s`, `sl` and `dfset` are unused; they match the sentinel
    callback signature. Always returns `False` to keep sampling going.
    """
    _save_xsl(workdir, scale, xsl, sl)
    return False


def dfset_writer(s, sl, workdir='', dfset='', scale='', xsl=None):
    '''
    Write one sample to the DFSET file in `workdir`.

    `s` is a sample tuple; `sl` is unused and exists only to match the
    sentinel callback signature. If `scale` and `xsl` are both set, the
    accumulated amplitude corrections are appended to the scale file and
    `xsl` is cleared. Always
    returns `False`, so it can be used as a sampler sentinel.
    '''
    wd = Path(workdir)
    write_dfset(f'{wd.joinpath(dfset)}.raw', s)
    _save_xsl(workdir, scale, xsl, sl)
    # Important! Return False to keep iteration going
    return False

@click.command()
@click.argument('fname', type=click.Path(exists=True))            
@click.option('-W', '--workdir', default="WORK", type=click.Path(exists=True), help="Work directory")
@click.option('-l', '--label', default="hecss", help="Label for the calculations.")
@click.option('-T', '--temp', default=300, type=float, help="Target temperature in Kelvin.")
@click.option('-w', '--width', default=None, type=float, help="Initial scale of the prior distribution")
@click.option('-a', '--ampl', default='', type=click.Path(), help='Initialise amplitude correction from the file.')
@click.option('-s', '--scale', default='', type=click.Path(), help='Save amplitude correction history')
@click.option('-m', '--symprec', default=1e-5, type=float, help='Symmetry search tolerance.')
@click.option('-C', '--calc', default="VASP", type=str, 
              help="ASE calculator to be used for the job. "
                      "Supported calculators: VASP (default)")
@click.option('-S', '--setups', default="guess", type=str,
              help="setups parameter of the calculator to force use of the "
                   "particular variants of pseudopotentials in the calculations. "
                   "By default pseudopotentials are guessed from the POTCAR in "
                   "the supercell directory.")
@click.option('-n', '--nodfset', is_flag=True, default=False, help='Do not write DFSET file for ALAMODE')
@click.option('-d', '--dfset', default='DFSET.dat', help='Name of the DFSET file')
@click.option('-N', '--nsamples', default=10, type=int, help="Number of samples to be generated")
@click.option('-e', '--neta', default=2, type=int,
              help="Number of samples for width scale estimation (ignored when -w is given)")
@click.option('-c', '--command', default='./run-calc', help="Command to run calculator")
@click.option('-k', '--nwork', default=None, type=int, help="Parallel workers for width estimation only (0=unlimited); sampling runs serially")
@click.option('-p', '--pbar/--no-pbar', default=True,
              help="Show or hide the progress bar (shown by default)")
@click.version_option(hecss.__version__, '-V', '--version', message=_version_message)
@click.help_option('-h', '--help')
def hecss_sampler(fname, workdir, label, temp, width, ampl, scale, symprec, calc, setups, nodfset, dfset, nsamples, neta, command, nwork, pbar):
    '''
    Run the **deprecated** HECSS amplitude-feedback sampler.

    .. deprecated:: 0.7.0
       Use ``hecss_canonical`` for the fit → generate → reweight pipeline.
       This command is kept for comparison and will be removed in a future release.

    Run HECSS sampler on the structure in the provided file (FNAME).\b
    Read the docs at: https://jochym.github.io/hecss/
    
    \b
    FNAME - Supercell structure file. The containing 
            directory must be readable by Vasp(restart).
            Usually this is a CONTCAR file for a supercell.
    '''
    
    import warnings
    warnings.warn(
        "hecss_sampler is deprecated; use hecss_canonical for the "
        "fit → generate → reweight pipeline.",
        DeprecationWarning,
        stacklevel=2,
    )

    if not math.isfinite(temp) or temp <= 0:
        print(f'Invalid temperature {temp}. Use a finite value above 0 K.')
        return

    print(f'HECSS ({hecss.__version__}) [DEPRECATED]\n'
          f'Supercell:      {fname}\n'
          f'Temperature:    {temp}K\n'
          f'Work directory: {workdir}\n'
          f'Calculator:     {calc}')
    
    src_path = Path(fname)
    workdir = Path(workdir)
    Ep0 = None
    if calc=="VASP":
        calculator = Vasp(label=label, directory=src_path.parent, restart=True)
        Ep0 = calculator.get_potential_energy()
        cryst = ase.Atoms(calculator.atoms)
        cryst.calc = calculator
        calculator.set(directory=workdir)
        command = Path(command)
        calculator.set(command=f'{shlex.quote(str(command.absolute()))} {shlex.quote(str(label))}')
        calculator.set(nsw=0)
        if setups :
            if setups=='guess':
                setups = {}
                with open(src_path.parent / Path("POTCAR"), "r") as pf:
                    for l in pf:
                        if "TITEL" in l:
                            l = l.strip().split()[3].split("_")
                            el = l[0]
                            st = ""
                            if len(l)>1:
                                st = f"_{l[1]}"
                            setups[el] = st
                print(f"Setups guessed from {src_path.parent / Path('POTCAR')}: {setups}")
            else :
                if setups in {'recommended', 'minimal', 'gw'}:
                # We do not need to parse these. Just use as is
                    pass
                else :
                # Parse into dict
                    setups = ast.literal_eval(setups)
                print(f"Setups forced: {setups}")
            calculator.set(setups=setups)
    else:
        print(f'The {calc} calculator is not supported.')
        return
    
    if nodfset:
        # Scale history is still written when -s is requested.
        sentinel = xsl_writer if scale else None
    else:
        sentinel = dfset_writer
    
    xsl = None
    if scale:
        xsl = []

    wl = []
        
    sampler = HECSS(cryst, calculator, directory=workdir, width=width, pbar=pbar)
    sampler.Ep0 = Ep0
    
    if ampl:
        sampler.xscale_init = loadtxt(ampl)

    if width is not None:
        # Explicit width supersedes the default (or requested) estimation.
        neta = 0

    if nsamples < 2 and scale:
        print('Need at least 2 samples (-N 2) to calculate amplitudes (-s).')
        print('Refusing the job.')
        return

    if nsamples < 1:
        print('WARNING: No samples will be generated (N=0)')
        print('Continue with the job')
    
    if width is None and neta > 0:
        if (workdir/'w_est').exists() :
            print(f'Directory {workdir/"w_est"} exists.')
            print('Make sure you specified correct working directory.')
            print('I refuse to overwrite existing calculations.')
            print(f'Either specify w on the command line, \n'
                  f'or remove w_est directory from {workdir}.')
            if (workdir/'w_est/w_est.dat').exists():
                wm = loadtxt(workdir/'w_est/w_est.dat').T
                y = sqrt((3*wm[1]*un.kB)/(2*wm[2]))
                print(f'Width scale from {workdir/"w_est/w_est.dat"} data: {y.mean():.3g}+/-{y.std():.3g}')
            return
        print('Estimating width scale.')
        eta, sigma, _ = sampler.estimate_width_scale(neta, Tmin=temp/2, Tmax=temp, pbar=sampler._pbar, nwork=nwork)
        if nsamples < 2:
            print(f'Width scale from {neta} pts.: {eta:.3g}+/-{sigma:.3g}')
            print('Width scale estimation run (N<2). Not running sampling.')
            return

    if (workdir/f"T_{temp:.1f}K").exists():
        print(f'Directory {workdir/f"T_{temp:.1f}K"} exists.')
        print('Make sure you specified correct working directory.')
        print('I refuse to overwrite existing calculations.')
        print(f'Correct your workdir or move {workdir/f"T_{temp:.1f}K"} to a different location.')
        return

    if not nodfset:
        df_path = workdir / dfset
        if df_path.exists():
            old_t = None
            with df_path.open() as df:
                for line in df:
                    if line.startswith('## T='):
                        try:
                            old_t = float(line[5:])
                        except ValueError:
                            pass
            if old_t is not None and not math.isclose(old_t, temp, abs_tol=1e-6):
                print(f'WARNING: {df_path} already contains data for T={old_t:.1f} K; '
                      f'appending data for T={temp:.1f} K.')

    print('Sampling configurations')
    samples = sampler.sample(temp, nsamples,
                             width_list=wl, 
                             sentinel=sentinel,
                             sentinel_args={'workdir': f'{workdir}/T_{temp:.1f}K/',
                                              'dfset': dfset,
                                              'scale': scale,
                                              'xsl': xsl
                                             },
                             xscale_list=xsl,
                             symprec=symprec)
    if not samples:
        print('No samples generated (N<1).')
        return
    # generate distribution centered at mean energy
    T_m = 2*array([s[-1] for s in samples]).mean()/3/un.kB
    print(f'Generating distribution centered at: {T_m:.3f} K')
    distr = sampler.generate(samples, T_m)
    if len(wl)>1 :
        wl = array(wl).T
        # print(wl.shape)
        print(f'Average width scale ({len(wl[0])} pnts): {wl[0].mean():.3g}+/-{wl[0].std():.3g}')
    
    if not nodfset:
        wd = Path(workdir)
        for i, s in enumerate(distr):
            write_dfset(f'{wd.joinpath(dfset)}', s,
                        comment=f'T={temp:.1f}' if i == 0 else '')

    return

@click.command()
@click.argument('supercell', type=click.Path(exists=True))
@click.argument('scale', type=click.Path(exists=True))
@click.option('-o', '--output', type=click.Path(), required=True, help='Write output to the file.')
@click.option('-s', '--skip', default=0, type=int, help='Skip this number of samples at the beginning')
@click.version_option(hecss.__version__, '-V', '--version', message=_version_message)
@click.help_option('-h', '--help')
def calculate_xscale(supercell, scale, output, skip):
    '''
    Calculate initial amplitude correction coefficients from legacy scale data.

    .. deprecated:: 0.7.0
       This command is specific to the deprecated amplitude-feedback sampler
       and will be removed in a future release.
    '''
    import warnings
    warnings.warn(
        "calculate_xscale is deprecated and specific to the legacy "
        "amplitude-feedback sampler.",
        DeprecationWarning,
        stacklevel=2,
    )

    sc = ase.io.read(supercell)
    xsl = loadtxt(scale).reshape((-1, len(sc), 3))
    xsi = calc_init_xscale(sc, xsl, skip=skip if skip else None)
    savetxt(output, xsi, fmt='%9.4f')
    print(f'Done. The initial scale saved to: {output}')

@click.command()
@click.argument('dfset', type=click.Path(exists=True))
@click.argument('T', default=-1, type=float)
@click.option('-N', '--nmul', default=4, type=int, help="Sample length multiplier (default: 4)")
@click.option('-p', '--prob', type=float, default=0.25, help='Probability threshold (default: 0.25)')
@click.option('-w', is_flag=True, default=True, help='Force non-zero weights for samples above probability threshold. (default: True)')
@click.option('-b', is_flag=True, default=False, help='Border samples account for the rest of domain')
@click.option('-c', '--check', type=click.Path(), default="", help='Check and skip unconverged samples in calc directory.')
@click.option('-o', '--output', type=click.Path(), required=True, help='Write output to the file.')
@click.option('-d', is_flag=True, default=False, help='Plot debug plots')
@click.version_option(hecss.__version__, '-V', '--version', message=_version_message)
def reshape_sample(dfset, t, nmul, prob, w, check, b, output, d):
    '''
    Reshape samples using the deprecated energy-histogram weighting.
    
    .. deprecated:: 0.7.0
       This command uses the legacy energy-histogram reweighting.
       The new pipeline uses importance weights from the fit → generate → reweight
       algorithm. This command will be removed in a future release.
    '''
    import warnings
    warnings.warn(
        "reshape_sample uses the deprecated energy-histogram reweighting. "
        "Use hecss_canonical for the new fit → generate → reweight pipeline.",
        DeprecationWarning,
        stacklevel=2,
    )

    from hecss.util import load_dfset
    p = Path(dfset)
    smpl = load_dfset(p)

    if check :
        from tqdm.auto import tqdm
        print(f"Checking convergence in {check}/nnnn")
        configs = {i for n, i, x, f, e in smpl}
        converged = {i for i in tqdm(configs)
                     if Vasp(restart=True, directory=f'{check}/{i:04d}').converged}
        print(f"Number of converged calculations: {len(converged)}/{len(configs)}")
        dist = [s for s in smpl if s[1] in converged]
        print("Rewriting the raw dfset (skipping reshape).")
    else :
        if t < 0:
            t = 2*array([s[-1] for s in smpl]).mean()/3/un.kB 
        dist = make_sampling(smpl, t, border=b, probTH=prob, Nmul=nmul, nonzero_w=w, debug=d)
        print(f'Done. Distribution reshaped to {t:.2f} K.')

    print(f'Done. Saving to: {output}')
    for s in dist:
        write_dfset(output, s)


@click.command()
@click.argument('dfset', type=click.Path(exists=True))
@click.argument('T', default=-1, type=float)
@click.option('-n', '--sqrn', is_flag=True, help='Show sqrt(N) bars on the histogram.')
@click.option('-s', '--sixel', is_flag=True, help='Use SixEl driver for terminal graphics.')
@click.option('-w', '--width', type=float, default=6, help='Width of the figure.')
@click.option('-h', '--height', type=float, default=4, help='Height of the figure.')
@click.option('-o', '--output', type=click.Path(), default="", help='Write output to the file.')
@click.option('-x', is_flag=True, default=False, help='Make plot in an interactive window')
@click.version_option(hecss.__version__, '-V', '--version', message=_version_message)
def plot_stats( dfset, t, output, x, sixel, sqrn, width, height):
    """
    Plot the statistics of the samples from the DFSET file.
    Use T(K) as a reference target temperature. Optionally 
    write out the plot to the output graphics file.
    """
    import matplotlib.pylab as plt

    from hecss.monitor import plot_stats
    from hecss.util import load_dfset

    p = Path(dfset)
    smpl = load_dfset(p)
    plt.figure(figsize=(float(width), float(height)))
    plot_stats(smpl, T=t if t >0 else None, sqrN=sqrn, show=x)
    if output:
        plt.savefig(output)
    if sixel:
        try :
            import sixelplot
        except ImportError:
            print('SixEl graphics support not installed. Install sixelplot package.')
            return
        sixelplot.show()

@click.command()
@click.argument('bands', type=click.Path(exists=True), nargs=-1)
@click.option('-s', '--sixel', is_flag=True, help='Use SixEl driver for terminal graphics.')
@click.option('-n', '--nodecor', is_flag=True, help='Decorate the plot.')
@click.option('-w', '--width', type=float, default=6, help='Width of the figure.')
@click.option('-h', '--height', type=float, default=4, help='Height of the figure.')
@click.option('-o', '--output', type=click.Path(), default="", 
              help='Write output to the file.')
@click.option('-l', '--label', type=str, default="", 
              help='Label(s) for the plot. Comma-separated list')
@click.option('-x', is_flag=True, default=False, 
              help='Make plot in an interactive window')
@click.version_option(hecss.__version__, '-V', '--version', message=_version_message)
def plot_bands( bands, output, x, sixel, width, height, label, nodecor):
    """
    Plot the phonon dispersion from the file generated by ALAMODE.
    Optionally write out the plot to the output graphics file.
    """
    import matplotlib.pylab as plt

    import hecss.monitor as hm

    
    plt.figure(figsize=(float(width), float(height)))

    ll = label.split(',')
    if len(ll) < len(bands):
        cp = os.path.commonpath(bands)
        rpl = [p[len(cp):][::-1] for p in bands]
        cs = os.path.commonpath(rpl)
        ll = [p[len(cp):-len(cs)] for p in bands]

    for b, l in zip(bands, ll):
        p = Path(b)

        hm.plot_bands_file(p, lbl=l, decorate=not nodecor)

    if label or len(bands)>1:
        plt.legend()

    if output:
        plt.savefig(output)
    if x:
        plt.show()
    if sixel:
        try :
            import sixelplot
        except ImportError:
            print('SixEl graphics support not installed. Install sixelplot package.')
            return
        sixelplot.show()


@click.command()
@click.argument('fname', required=False, type=click.Path(exists=True))
@click.option('--show-params', 'show_params', default=None, type=click.Path(exists=True),
              help='Print the parameters saved in a checkpoint (.npz) and exit.')
@click.option('-W', '--workdir', default='WORK', type=click.Path(), help='Work directory for calculator files.')
@click.option('-T', '--temp', default=300.0, type=float, help='Target temperature in Kelvin.')
@click.option('-C', '--calc', default='VASP',
              type=click.Choice(['VASP', 'EMT', 'Tersoff', 'KIM']),
              help='Calculator: VASP, EMT, Tersoff, or KIM (OpenKIM).')
@click.option('-d', '--dfset', default='DFSET.dat', help='Output DFSET file name.')
@click.option('--cutoff', default='2', help='Interaction cutoff: integer = coordination shells, float = Angstrom. Default: 2 (first two shells).')
@click.option('--n-train', default=2, type=int,
              help='Training samples in block 0; production samples are controlled by -N/--n-eval.')
@click.option('-N', '--nsamples', '--n-eval', 'nsamples', default=None, type=int,
              help='Target total production samples; on resume, adds missing samples up to this target.')
@click.option('--n-out', '--ensemble-size', 'n_out', default=None, type=int,
              help='Number of entries in DFSET.dat; default: about 4x the production batch, keeping every sample. Does not change DFSET_raw.dat or DFSET_burnin.dat.')
@click.option('-k', '--nwork', default=1, type=int, help='Number of parallel workers for DFT evaluations (default: 1).')
@click.option('-s', '--seed', default=None, type=int, help='Random seed.')
@click.option('--weight-policy', default=None,
              type=click.Choice(['canonical', 'coverage', 'canonical-last']),
              help='Ensemble weighting policy (default: canonical; resume keeps checkpoint).')
@click.option('--tau', default=None, type=float,
              help='Tempering factor for the coverage policy (default: 1.0; resume keeps checkpoint).')
@click.option('--dft-budget', default=None, type=int, help='Maximum number of DFT evaluations.')
@click.option('-A', '--max-ablocks', '--max-blocks', '--max-adaptive-blocks', 'max_blocks',
              default=0, type=int,
              help='Additional adaptive blocks only; default 0. Production top-up is controlled by -N.')
@click.option('--ess-threshold', default=None, type=float, help='ESS stopping fraction (default: 0.5 / checkpoint).')
@click.option('--force-threshold', default=None, type=float, help='Force-residual stopping threshold (default: 0.3 / checkpoint).')
@click.option('-c', '--command', default='./run-calc', help='Command to run VASP.')
@click.option('--tersoff-file', default='', type=click.Path(),
              help='Path to Tersoff potential file (required for Tersoff calculator).')
@click.option('--kim-model', default='', type=str,
              help='OpenKIM model ID (required for KIM calculator).')
@click.option('-q', '--quiet', is_flag=True, default=False,
              help='Suppress progress output.')
@click.option('--energy0', default=None, type=float,
              help='Reference energy E0 (eV/cell); overrides E0 read from the complete `sc` calculation. If not provided, E0 is taken from `sc`.')
@click.option('--recompute-e0', '-R', is_flag=True, default=False,
              help='Recompute E0 (step 0) instead of using the converged energy from the complete `sc` calculation.')
@click.option('--resume', default=None, type=click.Path(exists=True),
              help='Resume from checkpoint file (.npz) to continue adaptive refinement.')
@click.version_option(hecss.__version__, '-V', '--version', message=_version_message)
@click.help_option('-h', '--help')
def hecss_canonical(fname, workdir, temp, calc, dfset, cutoff, n_train, nsamples,
                    n_out, seed, weight_policy, tau, dft_budget, max_blocks,
                    ess_threshold, force_threshold, command,
                    tersoff_file, kim_model, quiet, energy0, recompute_e0, resume,
                    nwork, show_params):
    """Run the fit → generate → reweight canonical sampler on FNAME.

    DFSET_raw.dat holds production samples only and is append-only: completed
    DFT batches are written immediately, and an existing file is never
    truncated. Bootstrap and training samples go to DFSET_burnin.dat and are
    used only to build the interaction model. A fresh run refuses to start
    when any of these files already exist; use --resume to continue, or a
    different -W/--workdir or -d/--dfset for a new calculation.
    """
    from hecss.pipeline import checkpoint_parameters

    if show_params:
        print(f'Checkpoint: {show_params}')
        for key, value in checkpoint_parameters(show_params).items():
            print(f'{key}: {value}')
        return
    if fname is None:
        raise click.UsageError('FNAME is required unless --show-params is used.')
    if not math.isfinite(temp) or temp <= 0:
        print(f'Invalid temperature {temp}. Use a finite value above 0 K.')
        return
    from hecss.pipeline import ExistingRunError, run

    ctx = click.get_current_context()
    def supplied(name):
        return ctx.get_parameter_source(name) == ParameterSource.COMMANDLINE

    # On resume, an omitted -W means "the work directory saved in the
    # checkpoint", not the default WORK directory of this invocation.
    if resume and not supplied('workdir'):
        saved_workdir = checkpoint_parameters(resume).get('directory')
        if saved_workdir:
            workdir = saved_workdir

    cryst = ase.io.read(fname)
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    src_path = Path(fname)
    command_str = str(command)
    energy0_from_sc = None
    if calc == 'VASP':
        # Read the canonical supercell setup from the structure directory.
        calculator = Vasp(label='hecss', directory=src_path.parent, restart=True)
        cryst = ase.Atoms(calculator.atoms)
        # E0 is taken from the complete `sc` calculation by default.
        energy0_from_sc = calculator.get_potential_energy()
        calculator.set(directory=workdir)
        command = Path(command)
        calculator.set(command=f'{shlex.quote(str(command.absolute()))} hecss')
        calculator.set(nsw=0)
    elif calc == 'EMT':
        from ase.calculators.emt import EMT
        calculator = EMT
    elif calc == 'Tersoff':
        if not tersoff_file:
            print('Error: --tersoff-file is required for Tersoff calculator.')
            return
        if not Path(tersoff_file).exists():
            print(f'Error: Tersoff potential file does not exist: {tersoff_file}')
            return
        calculator = lambda: Tersoff.from_lammps(tersoff_file)
    elif calc == 'KIM':
        # KIM is an optional ASE backend backed by kimpy, which is not a HECSS
        # dependency.  Import it only when the user actually selects it.
        from ase.calculators.kim import KIM

        if not kim_model:
            print('Error: --kim-model is required for KIM calculator.')
            return
        calculator = lambda: KIM(kim_model)
    else:
        print(f'The {calc} calculator is not supported.')
        return

    # Parse cutoff: int = coordination shells, float = Angstrom
    try:
        cutoff_val = int(cutoff)
    except ValueError:
        cutoff_val = float(cutoff)

    # E0: explicit --energy0 wins; --recompute-e0 forces step 0; on --resume the checkpoint's
    # energy0 is used; otherwise E0 read from `sc`.
    if energy0 is not None:
        energy0_effective = energy0
    elif recompute_e0 or resume:
        energy0_effective = None
    else:
        energy0_effective = energy0_from_sc

    try:
        if resume:
            from hecss.pipeline import resume_from_checkpoint
            # With no explicit -d, keep the resume lineage of the checkpoint:
            # resume_from_checkpoint derives the output path from its stem.
            # Unsupplied options must be None so the checkpoint values win.
            result = resume_from_checkpoint(
                resume, calculator, cryst=cryst,
                n_eval=nsamples,
                n_out=n_out,
                seed=seed if supplied('seed') else None,
                weight_policy=weight_policy if supplied('weight_policy') else None,
                tau=tau if supplied('tau') else None,
                dft_budget=dft_budget if supplied('dft_budget') else None,
                max_blocks=max_blocks if supplied('max_blocks') else None,
                ess_threshold=ess_threshold if supplied('ess_threshold') else None,
                force_threshold=force_threshold if supplied('force_threshold') else None,
                directory=str(workdir),
                output=str(workdir / dfset) if supplied('dfset') else None,
                verbose=not quiet,
                energy0=energy0_effective,
                nwork=nwork if supplied('nwork') else None,
                command=command_str if supplied('command') else None,
                calc=calc if supplied('calc') else None,
                dfset=dfset if supplied('dfset') else None,
            )
        else:
            result = run(
                cryst, calculator, temp,
                cutoff=cutoff_val, n_train=n_train,
                n_eval=nsamples if nsamples is not None else 10, n_out=n_out,
                seed=seed, weight_policy=weight_policy or 'canonical',
                tau=1.0 if tau is None else tau, dft_budget=dft_budget,
                max_blocks=0 if max_blocks is None else max_blocks,
                ess_threshold=ess_threshold if ess_threshold is not None else 0.5,
                force_threshold=force_threshold if force_threshold is not None else 0.3,
                directory=str(workdir), output=str(workdir / dfset),
                verbose=not quiet,
                energy0=energy0_effective,
                nwork=nwork,
                command=command_str, calc=calc, dfset=dfset,
            )
    except ExistingRunError as exc:
        raise click.ClickException(str(exc)) from exc
    print(f'Canonical run: ESS={result["ess"]:.2f}, '
          f'force residual={result["force_residual"]:.3f}, '
          f'DFT evaluations={result["evaluations"]}, output={result["output"]}')
