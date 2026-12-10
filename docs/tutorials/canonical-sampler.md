# Canonical configuration sampler

User manual for the **fit → generate → reweight** canonical sampler
(`hecss.pipeline`, CLI `hecss_canonical`). The theory is on the
[Background](../background.md#part-i-canonical-configuration-sampler)
page. The older amplitude-feedback sampler (`hecss.core.HECSS`, CLI
`hecss_sampler`) is deprecated but still available; its documentation stays in
the [CLI tutorial](cli.md).

## Quick start

```bash
hecss_canonical FNAME -T 300 -W WORK -N 10 --cutoff 3 -C VASP -c ./run-calc -s 666
```

`FNAME` is a converged **supercell** structure. Use at least a 2×2×2 cell: a
1×1×1 cell leaves the harmonic fit underdetermined, aliases interactions
through periodic images and gives poor importance weights. `./run-calc` is
your VASP wrapper (copy `example/scripts/run-calc.example` from a source
checkout); the same command works with `-C EMT` for a dependency-light test
run.

Python API:

```python
from hecss.pipeline import run
import ase.io

result = run(
    ase.io.read("sc/CONTCAR"), calculator, 300.0,  # ASE calculator or factory
    cutoff=3.0, n_train=2, n_eval=10, n_out=None,
    seed=666, weight_policy="canonical", tau=1.0,
    dft_budget=None, max_blocks=0, ess_threshold=0.5, force_threshold=0.3,
    directory="WORK", output="WORK/DFSET.dat", verbose=True,
    energy0=None, nwork=1,
)
```

`cutoff` is either a float in Å (a fixed radius) or a positive integer
(number of coordination shells). The CLI default `2` means two shells; the
Python default `2.0` means 2 Å. A cutoff shorter than the nearest-neighbour
distance produces no force constants and is rejected with an error.

The result dict contains `phi`, `force_constants`, `dataset`, `weights`, `ess`,
`force_residual`, `multiplicities`, `energy0`, `evaluations`, `output`,
`raw_output` and `checkpoint_output`.

## CLI options

| Option | Default | Meaning |
|---|---|---|
| `FNAME` | required | supercell structure file |
| `-W/--workdir` | `WORK` | per-task calculator directories |
| `-T/--temp` | `300` | temperature in K (must be finite and > 0) |
| `-C/--calc` | `VASP` | `VASP`, `EMT`, `Tersoff`, `KIM` |
| `-c/--command` | `./run-calc` | VASP wrapper command |
| `--tersoff-file`, `--kim-model` | empty | required by the corresponding calculator |
| `-d/--dfset` | `DFSET.dat` | output name inside `WORK` |
| `--cutoff` | `2` | integer shells or float Å (see above) |
| `--n-train` | `2` | training samples in block 0 (`1 + n_train` records) |
| `-N/--nsamples/--n-eval` | unset | target total production samples; on resume, adds missing samples up to this target |
| `--n-out/--ensemble-size` | ~4× production batch | entries in `DFSET.dat`; every sample kept by default; does not change `DFSET_raw.dat` or `DFSET_burnin.dat` |
| `-s/--seed` | `None` | random seed |
| `-k/--nwork` | `1` | parallel DFT workers |
| `--weight-policy` | `canonical` | `canonical`, `coverage`, `canonical-last` |
| `--tau` | `1.0` | tempering factor for `coverage` (must be finite and > 0) |
| `--dft-budget` | unlimited | hard maximum covering E₀, bootstrap, training and production; too small fails at startup |
| `-A/--max-ablocks` | `0` | additional adaptive blocks only; aliases: `--max-blocks`, `--max-adaptive-blocks` |
| `--ess-threshold` | `0.5` | stop when ESS is at least this fraction |
| `--force-threshold` | `0.3` | stop when the relative force residual is below this |
| `--energy0` | E₀ from `sc` | reference cell energy in eV; overrides E₀ read from `sc`; skips the E₀ calculation |
| `--recompute-e0`, `-R` | off | recompute E₀ (step 0) instead of taking E₀ from the complete `sc` calculation |
| `--resume` | none | continue from a `.npz` checkpoint |
| `--show-params CHECKPOINT.npz` | none | print saved invocation parameters read-only |
| `-q/--quiet` | off | suppress progress output |
| `-V`, `-h` | | version, help |

An explicit `--energy0` takes precedence over `--recompute-e0`. For VASP,
the complete `sc` calculation is always read and E₀ is taken from it by
default; `--recompute-e0`/`-R` recomputes E₀ instead. VASP settings (setups,
smearing, convergence) belong in the wrapper script.

A complete VASP `sc` calculation is required even with `--energy0`, `-R` or
`--resume`: the calculator reads its `INCAR`, `KPOINTS`, `POTCAR`, `CONTCAR`,
`OUTCAR` and `vasprun.xml` to reproduce the DFT setup and structure.

## How the pipeline works

1. **Reference energy**: E₀ is read from the complete `sc` calculation by
   default; `--recompute-e0`/`-R` falls back to one single-point calculation
   of the undistorted cell; `--energy0`/`energy0` supplies it explicitly.
2. **On-site bootstrap**: one configuration drawn with a fixed width
   (`BOOTSTRAP_SIGMA = 0.015` Å) is evaluated and fitted without the acoustic
   sum rule. It only sets displacement amplitudes.
3. **Training batch**: `n_train` configurations are drawn from that model at
   temperature `T` with amplitudes inflated 1.5×, evaluated, and used for a
   short-range harmonic fit of Φ with the acoustic sum rule.
4. **Production batch**: exactly `n_eval` configurations are drawn from
   `p(u) ∝ exp(-U₀/kBT)` in normal mode space; translations are removed and
   negative eigenvalues are clipped to a positive floor (the number clipped
   is reported). All of them are evaluated by DFT.
5. **Adaptive blocks**: if ESS or the force residual is unsatisfactory, Φ is
   refitted from **all** accumulated data and another batch is generated and
   evaluated. This repeats up to `max_blocks` times or until `dft_budget` is
   reached; exhausting the budget warns and still writes the ensemble.
6. **Ensemble selection**: the output ensemble is shaped by the same
   energy-histogram algorithm as `reshape_sample` (`get_sample_weights` and
   `make_sampling`): every production sample is kept and extra copies are
   assigned to match the Gaussian energy distribution at `T`. Without
   `--n-out` the ensemble is about four times the production batch; with an
   explicit `--n-out` it has exactly that many entries. Canonical weights
   still give the reported ESS, which now describes reweighting quality
   rather than the written ensemble. No DFT result is discarded: production
   samples stay in `DFSET_raw.dat` and burn-in samples in
   `DFSET_burnin.dat`, and both stay in the fit dataset.

   Burn-in configurations (block 0) build the interaction model only. They are
   never weighted, shaped into the ensemble or written to
    `DFSET.dat`/`DFSET_raw.dat`, so the
   energy histogram and its Gaussian fit describe canonical samples only.

## Weighting policies

- `canonical` (default): exact importance weights
  `w ∝ exp(-β(E_DFT − E₀)) / q(u)` using each configuration's own proposal
  density. Use it for ensemble averages at the target temperature. `tau` is
  ignored by this policy.
- `coverage`: weights from the harmonic model error,
  `exp(-β((E_DFT − E₀) − U₀)/τ)`. With `τ > 1` the wings are up-weighted,
  which is useful for anharmonic or machine-learning training data.
  Burn-in configurations are excluded from weighting entirely.
- `canonical-last`: importance weights for the most recent block only, using
  each retained sample's proposal density exactly as `canonical` does; earlier
  entries are zero while their DFT results remain in the fit dataset; burn-in
  entries also stay in `DFSET_burnin.dat`. The ESS stopping threshold is a
  fraction of the *active* samples, not of all stored samples. On resume,
  `-N` top-ups are added to the active block so they are not zeroed.

The full weight vector is normalised to mean 1 and ESS is `(Σw)²/Σw²`. Set a
fixed seed for reproducible weights. ESS is a diagnostic only: the written
ensemble is shaped by the legacy histogram algorithm above, so a low ESS
does not translate into an empty or spiky `DFSET.dat`.

With local calculators, the same seed, code, structure and inputs give an
identical `DFSET.dat` for any `nwork`. VASP runs may still vary with `EDIFF`,
`NPAR`, k-points and the wrapper; tighten those for reproducibility.

## Outputs

- `WORK/DFSET.dat` — exactly `n_out` entries when specified, otherwise about
  four times the production batch, with every production sample kept at least
  once; energies are `(E_DFT − E₀)/nat` in eV/atom.
- `WORK/DFSET_raw.dat` — every production and adaptive sample once, appended
  as soon as its DFT result arrives. Its length need not equal `n_eval` or
  `n_out`. The file is never truncated or overwritten; appending to an existing
  file is warned about because reruns can duplicate samples.
- `WORK/DFSET_burnin.dat` — the bootstrap and `n_train` training samples
  (`1 + n_train` entries), also appended immediately and never truncated.
  These configurations build the interaction model only: they are excluded
  from weighting, ensemble selection and all sampling statistics.
- `WORK/DFSET.npz` — checkpoint with Φ, the accumulated dataset, all run
  settings, the DFT task counter, the count of completed DFT evaluations and
  the generator state. `n_eval` records the target production-block count.
  The task counter only names directories and task IDs; budget checks and the
  final report count evaluations that actually reached the calculator.
- `WORK/NNNN/` — one calculator directory per DFT task; `-k` uses a thread
  pool and a fresh calculator copy for each task, so results do not depend on
  `nwork` at fixed seed (VASP itself may still vary run to run).

Progress lines are tagged `[STAGE]`, `[DETAIL]`, `[BLOCK]`, `[DECIDE]`,
`[INFO]`, `[WARN]` and `[DONE]`; `-q` suppresses them. The final line reports
ESS, force residual, DFT evaluations and output path.

## Data safety and failures

A fresh run stops with a clear error before any calculator call or file write
if `DFSET.dat`, `DFSET_raw.dat`, `DFSET_burnin.dat` or `DFSET.npz` already
exists. Use `--resume` to continue, or a new `-W`/`-d` to start elsewhere.
`hecss_canonical --show-params WORK/DFSET.npz` prints the stored parameters
without creating a calculator or touching the data.

If one DFT evaluation fails, successful samples from the same batch remain in
`DFSET_raw.dat` and the checkpoint, and the run raises with the failed task
IDs; a resume with a working calculator tops up the missing production
samples. Only evaluations that reached the calculator count against
`--dft-budget`; reserved task IDs for configurations that never ran are not
charged. A failure during bootstrap/training keeps completed burn-in entries
but has no resumable checkpoint for that phase, so a rerun may duplicate
those few samples. If no production sample survived, a resume writes an
empty ensemble with an explanatory comment instead of failing during output.

## Resuming

```bash
hecss_canonical FNAME -W WORK -C VASP -c ./run-calc \
  --resume WORK/DFSET.npz -k 3 -s 666
```

`FNAME` is still required: the checkpoint stores a structure fingerprint
(cell, atomic numbers and reference positions) and resume rejects a different
atom count, cell, species order or positions before any DFT work. `-A/--max-ablocks` here means **additional** adaptive blocks; `0` disables them by default.
`-N/--n-eval` is the target total count of production samples: without it the
checkpoint's target is used; with a larger value, the missing samples are
added before adaptive refinement (to the active block under `canonical-last`).
`--energy0`
on this call replaces the stored E₀, but only when the raw DFSET is new or
empty; a different E₀ with existing raw entries is rejected to keep one
energy reference in the file. `--recompute-e0`/`-R` has no effect on
resume. Without `-s`, the generator state is restored, so the resume
continues the random stream; an explicit `-s` replaces the stored state and
reseeds the generator. Checkpoints written before that state was saved warn
and fall back to re-seeding, which can repeat already evaluated proposals.
Outputs are rewritten and a new checkpoint is saved for further chaining.

If `-d/--dfset` is omitted on resume, the output and checkpoint names are
derived from the resumed checkpoint's stem; a custom `-d RUN1.dat` lineage
keeps its name.

## Units and guards

| Quantity | Unit |
|---|---|
| displacements `u` | Å |
| forces `f` | eV/Å |
| force constants Φ | eV/Å² |
| energies, `E₀`, `U₀` | eV per cell |
| temperature | K (`k_B` from `ase.units`) |
| DFSET energies | eV/atom, relative to `E₀` |

| Condition | Behaviour |
|---|---|
| non-finite or non-positive `T`, non-positive `tau` | `ValueError` |
| fit with no force constants | `ValueError` suggesting a larger cutoff |
| fit that poorly reproduces its own forces | `RuntimeWarning` |
| non-finite force residual | `ValueError` |
| low ESS / high residual | additional adaptive blocks |
| negative eigenvalues | clipped to a positive floor; count reported |
| DFT budget exhausted | warning, then the current ensemble is written |
| no production samples on resume (e.g. after a crash) | empty ensemble with an explanatory comment; resume with a larger `-N` |
| `--n-out 0` | empty ensemble with an explanatory comment |

These are diagnostics, not scientific guarantees. Real VASP results depend on
the wrapper, `EDIFF`, k-points and smearing; check E₀ and convergence on your
system. With a 2×2×2 SiC cell and a short-range fit, an ESS of a few and a
force residual around 0.2 have been observed, but these numbers are
environment-dependent.

## Reference

The adapter, generator, reweighting and orchestration helpers are documented
under API reference: `hecss.alm.fit`, `hecss.alm.model_energy`,
`hecss.generator.prepare`, `sample`, `log_proposal_density`,
`hecss.reweight.accumulate`, `weights`, `systematic_resample` and
`hecss.evaluate.evaluate`.
