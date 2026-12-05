# Canonical configuration sampler

Technical / user manual for the **fit → generate → reweight** canonical
sampler (`hecss.pipeline`, CLI `hecss_canonical`). The underlying theory
is on [Background](../background.md#canonical-configuration-sampler-fit-generate-reweight);
this page is the manual. The legacy amplitude-feedback `hecss_sampler`
(`hecss.core.HECSS`) is **deprecated** but still available.

## CLI: `hecss_canonical`

```bash
hecss_canonical FNAME -T 300 -W WORK -N 10 --cutoff 3 -C VASP -c ./runcalc.sh -s 666
```

`FNAME` — converged/optimized **supercell** structure. **Use ≥2×2×2**;
1×1×1 is too small (underdetermined Φ, periodic-image aliasing, only Γ
phonons → low ESS / high residual; see below).

### Options

- `-W/--workdir`, `-T/--temp`, `-N/--nsamples` (`n_eval`, default 10),
  `--n-train` (`n_train`, 2), `--n-out` (`n_out`, default all),
  `--cutoff` (integer = coordination shells, float = Å, default `2`),
  `-d/--dfset`, `-q/--quiet`, `-V`, `-h`.
- `-C/--calc` `VASP`(default) / `EMT` / `Tersoff` / `KIM`;
  `-c/--command`; `--tersoff-file` (Tersoff); `--kim-model` (KIM);
  VASP setups via `runcalc.sh`.
- `-k/--nwork N` — parallel DFT workers (`nwork`); default 1.
- `-s/--seed N` — random seed; default `None`. **Required for
  reproducibility.**
- `--weight-policy` `canonical`(default)/`coverage`/`canonical-last`;
  `--tau` (1.0); `--dft-budget`.
- `--energy0 E0` (skip E₀ DFT; `energy0=`); `--restart` (use converged
  VASP energy from the supercell directory as E0; skips E₀ DFT);
  `--resume PATH.npz` (continue; see below). Explicit `--energy0` wins
  over `--restart`.
- `max_blocks=10`, `ess_threshold=0.5`, `force_threshold=0.3`. CLI
  exposes **`--max-blocks`, `--ess-threshold`, `--force-threshold`**
  (default `None` → `run()` default / restored checkpoint); `--resume`;
  on resume `max_blocks` is total *for this call* and Stage 4 is skipped
  if already converged.

Final printed: `ESS`, `force residual`, `DFT evaluations`, `output`.

## Python API

```python
from hecss.pipeline import run
import ase.io

result = run(
    cryst, calculator, temperature,           # cryst: ASE Atoms; calc or factory
    cutoff=2.0, n_train=2, n_eval=10, n_out=None,
    seed=None, weight_policy="canonical", tau=1.0,
    dft_budget=None, max_blocks=10, ess_threshold=0.5, force_threshold=0.3,
    directory=None, output="DFSET.dat", verbose=True,
    energy0=None, nwork=1,
)
```

`calculator`: ASE calculator **or callable/factory** returning a fresh
calculator. Returns dict: `phi`, `force_constants`, `dataset`, `weights`,
`ess`, `force_residual`, `multiplicities`, `energy0`, `evaluations`,
`output`, `raw_output`, `checkpoint_output`. Harmonic helpers:
`hecss.alm.fit`, `hecss.alm.model_energy`; `hecss.generator.sample`,
`prepare`, `log_proposal_density`; `hecss.reweight.accumulate`, `weights`,
`systematic_resample`; `hecss.evaluate.evaluate`, `_fresh_calculator`.

## Calculators and `nwork`

Supported: **VASP**, **EMT**, **Tersoff**, **KIM** (OpenKIM). `nwork`
(CLI `-k`): `nwork<=1` serial; else `ThreadPoolExecutor`. Each task gets a
unique `directory/NNNN`, `base_task_id`, fresh clone. VASP CLI builds a
**factory `make_vasp()`**; `nsw=0`; `command`; `restart`.

**Parallel-safe calculator cloning — `_fresh_calculator`:**
`if callable(calculator): return calculator()`; else proven **legacy
(master) recipe**: `fresh = cls(); fresh.fromdict(calc.asdict())`;
**restore `command`** (not in `asdict()`; `set(command=...)` + attribute);
**do NOT restore `directory`** (per-task set); do NOT restore `label`.
`asdict()`/`fromdict()` drops `command`, `label`, `restart`, `directory`,
`nsw`, …; VASP settings live in `asdict()['inputs']`. **No shared-object
fallback** (`except → copy.deepcopy`, *not* `return calculator`); shared
original is not thread-safe at `nwork>1`. This is what makes k=1 ≡ k=N.

## Outputs

`DFSET.dat` — reweighted ALAMODE DFSET + integer multiplicities, `n_out`
entries, per-atom `E/nat`, `nat` rows/config, `## workdir:`.
`DFSET_raw.dat` — every unique sample once. `DFSET.npz` — checkpoint.
`NNNN/` — per-task calculator dirs. Legacy `hecss_sampler`
also writes `DFSET.dat.raw`, `xscale`, etc. Per-task `task_id`;
`base_task_id`. Progress `ProgressReporter(verbose)`
`[STAGE]/[DETAIL]/[BLOCK]/[DECIDE]/[INFO]/[WARN]/[DONE]`, timestamps;
`-q`. `block += 1`.

## Checkpointing & resuming (`.npz`, `resume_from_checkpoint`)

Auto checkpoint `output.with_suffix(".npz")` (`DFSET.dat`→`DFSET.npz`).

**Stored:** `phi`, `fc`, `temperature`, `cutoff`, `nat`, `energy0`,
`weight_policy`, `tau`, `n_eval`, `n_train`, `seed`, `ess_threshold`,
`force_threshold`, `max_blocks`, `dft_budget`, `dataset_u/f/e/log_q/
energy_model/block`. **Only `nat`, not** cell/positions/elements;
`n_out` **not** stored; `seed` may be `None`.

```python
from hecss.pipeline import resume_from_checkpoint

resume_from_checkpoint(
    checkpoint_path, calculator, cryst=None, n_eval=None, n_out=None,
    seed=None, weight_policy=None, tau=None, dft_budget=None,
    max_blocks=None, ess_threshold=None, force_threshold=None,
    directory=None, output=None, verbose=True, nwork=1,
)
```

CLI `--resume PATH.npz` (still need `FNAME` + `-C` + calculator args;
`-k`; `-d`; `-s`).

**`cryst` REQUIRED** (not in checkpoint); clear `ValueError`; CLI passes
`cryst` from `FNAME`. `None` → restored checkpoint value for
`weight_policy`, `tau`, `n_eval`, `seed`, `ess_threshold`,
`force_threshold`, `max_blocks`, `dft_budget`, `nat`, `cutoff`,
`temperature`, `energy0`. Restores accumulated dataset; recomputes
weights + `_force_residual`; **continues Stage 4** (refit Φ, `sample`,
`evaluate`, `accumulate`, `nwork`, local `evaluate_batch`, `nonlocal
used/task_counter`, `task_counter`), then **Stage 5**; writes
`DFSET.dat`, `DFSET_raw.dat`, **new `.npz`** (`output.with_suffix(
'.npz')`) for chaining. `max_blocks` = total *for this resume call*;
internal `block` resets. **CLI `-N/--nsamples` default `10`**: on
`--resume` without `-N`, `n_eval=10` *overrides* checkpoint; pass `-N`.
`-s` omitted → restored `seed`; **no-seed original can't reproduce.**
**`--restart` (VASP energy used as E0) vs `--resume` (hecss `.npz`)**:
independent; `--energy0` also skips E₀ and wins over `--restart`.
`nwork` supported.

Fixed resume bugs: `w,ess=weights(...)[0]`; `_force_residual` shape;
`reporter`; `cryst`; local `evaluate_batch`; `nwork`; `energy_model=None`;
`seed=None`; `nat3`. (No test previously; now exercised.)

## Reproducibility & determinism

- `seed` (`-s`, default `None`): `rng=np.random.default_rng(seed)`.
  **`seed=None` → not reproducible.** Same seed + code + structure +
  `nwork` + inputs → identical `DFSET.dat`. **`nwork` does not change
  results at fixed seed.**
- **k=1 ≡ k=3 (any `nwork`)**: fixed seed → bit-identical output
  (verified `run` + CLI; VASP at fixed seed; Tersoff). Only wall-time
  differs. `## workdir` comment differs if `-W` differs. **`nwork` does
  not rescue `seed=None`.** Earlier k>1 differences = no seed + shared
  calculator fallback + stale `log_q`, not `ThreadPoolExecutor`.
- **VASP not bit-reproducible run-to-run** even identical code+inputs:
  `EDIFF`, `ISMEAR`/smearing, `NPAR`/`NCORE`, kpts, `PREC`, `ISTART`/
  `ICHARG`, `LREAL`, convergence, `runcalc.sh`, machine. **ESS sensitive**;
  residual may match while ESS shifts. Tighten VASP for reproducibility.
  Fresh empty `-W`. **No real VASP in this doc env** — confirm on yours.
- Across-time reproducibility ≠ k equivalence; original no-seed runs
  can't be reproduced on resume.
- `nat3`/shape: `_flatten`/`_force_residual` need `(n,3N)`.
  `energy_model` array/NaN not `None`. `cryst`. `seed=None`. `n_eval`.

## Cell size & tuning

**1×1×1 too small**: `N=8`, `(3N-3)²=441` Φ unknowns vs few equations →
**underdetermined Φ**; periodic-image aliasing at `cutoff=3`; only Γ
phonons; poor harmonic model → **low ESS / high residual**. Reducing
`cutoff` won't fix. **≥2×2×2**; raise `n_train`, `n_eval`, `max_blocks`;
fixed `-s`. Changing cell ≠ same system (`E₀`, `nat`, `dof`, `E₀` factor).
`cutoff` int shells/float Å. `n_out`, `n_train`, `n_eval`, `nwork`,
`max_blocks`, `ess_threshold`, `force_threshold`, `dft_budget`, `n_out`.
`max_blocks=0`/thresholds met → Stage 4 skipped; `dft_budget` caps DFT.
`max_blocks=10`. Use 2×2×2; cutoff 3 good for SiC 2×2×2; `force_threshold
=0.3`, `ess_threshold=0.5`.

## Correctness notes / known pitfalls

- `block += 1` required; `weights` returns `(w,ess)` (don't index `[0]`);
  `_force_residual` `(n,3N)`; `ProgressReporter` constructed; `cryst`
  passed on resume; `energy_model` array; `seed=None`; `n_eval` CLI
  default on resume; `nat3`. `weights` `canonical-last` restricts last
  block; `coverage` `None`→exponent 0. `nothing discarded`.
- Legacy `HECSS` deprecated; `hecss_sampler` `nwork` parallel *width
  estimation only*, serial sampling.
- Empirical (not guarantees; cell/cutoff/model/VASP-dependent). Real
  VASP not runnable in all environments; verify E₀, reproducibility,
  `EDIFF` on your setup.

## Energy and force verification

These are recorded example values, not guarantees: they depend on the cell,
cutoff, model and VASP setup and have not been re-measured in every environment.

SiC 2×2×2 @300 K, short-range fit, `--cutoff 3` VASP: energy residual
$\sigma(E_\text{DFT}-E_0-U_0)\approx0.018\,k_BT$/atom; force residual
~0.24 (1st shell) / ~0.16 (2nd); ~0.186 typical; `ESS=3.94`, residual
0.186 seen; independent of which DFT config fit; `E₀=-528.18` (2×2×2,
N=64) example. Uses full forces, minimal DFT, parallel DFT, reuses all
results — no calculation discarded. (See theory on
[Background](../background.md#canonical-configuration-sampler-fit-generate-reweight).)

## Simplest reproducible workflow

```bash
# fresh dir, fixed seed
hecss_canonical sc/CONTCAR -T 300 -W calc -N 10 --cutoff 3 -C VASP -c ./runcalc.sh -s 666
# parallel (identical output)
hecss_canonical sc/CONTCAR -T 300 -W calc3 -N 10 -k 3 -C VASP -c ./runcalc.sh -s 666
# resume
hecss_canonical sc/CONTCAR -W calc -C VASP -c ./runcalc.sh --resume calc/DFSET.npz -N 10 -k 3 -s 666
```

See [CLI tutorial](cli.md#canonical-configuration-sampler-hecss_canonical).
