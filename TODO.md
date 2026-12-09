# Project backlog

This file is the single maintained todo list for the project. Update it as
work is done. Items marked "on request" are deliberately deferred. Completed
release sections are ordered newest first, following publication order.

## On request (deferred)

- [ ] Make the bootstrap/training phase resumable. A failure there preserves
      completed `DFSET_raw.dat` entries but has no resumable checkpoint, so a
      rerun may duplicate those few samples.
- [ ] Read the Docs support: `.readthedocs.yaml`, `mkdocs.configuration`, a
      version selector and tag triggers in `deploy.yaml`.

## Infrastructure (open)

- [ ] Before each release tag: regenerate all CLI tutorial transcripts
      (including `hecss_canonical`) with `python docs/gen_cli_examples.py`
      so version and option help stay current.
- [ ] Add an sshfs transfer mode to `example/scripts/hecss-vasp-remote` if
      mounted shared storage is preferred over copying; the rsync/scp staging
      path with a prepared remote command is covered by
      `tests/test_vasp_remote.py`.
- [ ] The GitHub `asap` job passes only by skipping: the PyPI `asap3` there has
      no OpenKIM models. Decide whether to add a conda/OpenKIM setup step for
      real integration coverage; local `uv` runs do exercise these tests.
- [ ] Refresh pinned GitHub Actions versions (Node 20 deprecation notices) and
      add `uv.lock` or `cache-dependency-glob` to `setup-uv`.
- [ ] Move the API compatibility probe into the repository as a maintained
      script so parity with 0.5.29 (minus the intentional `hecss.mh` removal)
      stays checkable after future changes.
- [ ] Compute and commit fresh VASP outputs for the tutorials: a real
      `hecss_sampler` transcript for the CLI tutorial and regenerated
      `01_VASP_Tutorial-*.png` figures for the VASP tutorial.
- [ ] Once those outputs exist, extend `docs/gen_cli_examples.py` to the VASP
      tutorial and replace the archived 2x2x2 `w_est.dat` excerpt with numbers
      from the regenerated run.

## Completed in 0.8.2

- [x] Shape `DFSET.dat` with the legacy energy-histogram algorithm used by
      `reshape_sample`, keeping every production sample. On real VASP runs
      (2x2x2 SiC, 100 production samples) the old systematic resampling left
      43/10 unique energies at 300/1500 K (ESS 6.0/2.5); the shaped ensemble
      keeps all 100 and matches the target distribution. Canonical weights
      remain the ESS diagnostic.
- [x] Version bumped to 0.8.2; Test PyPI release via the manual
      `release.yaml` workflow (`target=test`).

## Completed in 0.8.1

- [x] Protect expensive calculation data: a fresh `hecss_canonical` run now
      stops with a clear error when DFSET or checkpoint files from a previous
      run are present, instead of appending or overwriting them. `--resume`
      restores all saved invocation parameters including the work directory,
      and `--show-params CHECKPOINT.npz` prints them read-only.

## Completed in 0.8 (canonical sampler release preparation)

- [x] Reject harmonic fits with no force constants and warn when a fit does not
      reproduce its own forces; report clipped unstable modes instead of
      misleading FC diagnostics.
- [x] Persist and restore the RNG state in checkpoints, so a fixed-seed resume
      continues the proposal stream instead of replaying evaluated batches.
- [x] Make `--max-blocks` count additional adaptive blocks on resume; stop
      `-N` overriding the checkpoint batch size; accept `energy0` on resume.
- [x] Version bumped past the published 0.7.0 and README rewritten for the
      canonical sampler and `hecss[ifc]`.
- [x] Pre-beta audit fixes: ALM first-appearance species order for shell
      cutoffs, integer cutoff on resume, hard `dft_budget` validation,
      finite-mode covariance references, `n_out` persistence and the
      checkpoint-directory default output path.
- [x] Protect completed DFT results on failure: write each successful raw
      sample immediately, save checkpoints atomically after each successful
      production/adaptive result and resume missing production samples; report
      the failed task IDs.
- [x] Quarantine burn-in samples: bootstrap/training configurations (block 0)
      go to `DFSET_burnin.dat`, stay in the fit dataset only, and are excluded
      from weighting, resampling and `DFSET.dat`/`DFSET_raw.dat`, so the energy
      histogram and its Gaussian fit describe canonical samples only.
- [x] Released 0.8.0 on `devel`: annotated tag `v0.8.0`, GitHub release notes
      and documentation deployment from `devel`. Package upload to Test PyPI
      and PyPI still goes through the manual `release.yaml` workflow
      (`target=test`, then `target=production`).

## 0.7 — API cleanup

- [x] Merge the two `plot_virial_stat` implementations. `hecss.monitor` plots
      the dimensional virial/T ratio and returns nothing; `hecss.xscale`
      normalises by the sample mean, plots `1/sqrt(virial)` and returns an
      amplitude correction matrix. Consolidate both into
      `hecss.monitor.plot_virial_stat` with a switch selecting the normalised
      variant, leave a `DeprecationWarning` alias in `hecss.xscale` for one
      release, then remove it and update `docs/api/{monitor,xscale}.md`.
      Alias removal is deferred to 0.8.
- [x] PR #7 opened: `back-to-std` -> `devel`, after reviewer sign-off.
- [x] Docs-only build verified in a pristine `uv` environment with `.[docs]`:
      strict build succeeds and the local KaTeX assets are present.
- [x] After merge: verify the `devel` docs deployment builds with the
      vendored KaTeX, static highlighting and no missing local assets.
- [x] Released 0.7.0: version bump, merged `devel` into `master`, annotated tag
      `v0.7.0`, GitHub release notes, regenerated CLI transcripts and uploads
      to Test PyPI and PyPI via the manual `release.yaml` workflow with
      `target=test` and `target=production` after explicit approval.

## Completed in 0.6.4

- [x] CLI tutorial rewritten around real, generated command transcripts and
      plots; the nbdev-era `run_cli_cmd` helper removed from the public API.
- [x] VASP tutorial cleaned up with archived figures and recorded results;
      fresh VASP outputs and automatic generation deferred (see Infrastructure).
- [x] Released 0.6.4: version bump, annotated tag `v0.6.4`, GitHub release notes,
      package upload and documentation deployment after explicit approval.

## Completed in 0.6.3

- [x] `-w/--width` now disables `-e/--neta` instead of reporting a conflict
      with the default estimation count; covered by a CLI regression test.
- [x] Released 0.6.3: version bump, annotated tag `v0.6.3`, GitHub release notes
      and Test PyPI upload via the manual `release.yaml` workflow after
      explicit approval.

## Completed in 0.6.2

- [x] Next audit batch: uniform weights for identical energies, `N<1` returns
      no samples, working `modify` hook, required `-o` for post-processing
      commands, portable ALAMODE tool defaults, and a warning (not an error)
      when a DFSET file is appended at a different temperature.
- [x] Follow-ups from `/ponytail-review` on `ab53674`: stream the DFSET file,
      compare against its last `## T=` header, and cover the header write with
      a regression test. Deferred: division-by-zero warnings in debug plots.
- [x] Released 0.6.2: version bump, tag `v0.6.2`, GitHub release notes and
      Test PyPI upload via the manual `release.yaml` workflow after explicit
      approval.

## Review feedback recorded for 0.6.2

- **Beam** (`mb`, session `ses_de24fa166ffefvRXod1KtxwGAe`, review of the
  six-fix plan, 2026-11-28): twelve concrete holes. Adopted: guard against
  non-finite weights, return before progress bar/generator/sentinel for `N<1`,
  complete CLI early exit, `modify_args or ()` in both call sites with corrected
  docstrings, numeric temperature comparison with `math.isclose`, CLI-only
  DFSET guard, and `-w` in regression tests. Not adopted: epsilon threshold for
  near-zero sums (unreproduced magic constant), default filenames instead of
  `required=True`, list-form ALAMODE commands, a stricter `## T=` regex, and
  moving the DFSET guard above width estimation.
- **Seaglass** (`mb`, session `ses_de07f04e6ffetInw9AW55qiXXn`, same plan):
  focused on the DFSET guard. Adopted: keep the existing `T_...K` directory
  guard (it already blocks same-temperature reruns), `Path.joinpath` handles
  an absolute `dfset`, numeric `float()`/`math.isclose` comparison, `:.1f`
  header format, guard only when `not nodfset`, no changes to `*.raw` or
  `write_dfset` globally, and `-N 0 -w` in the test. Not adopted: moving the
  guard before width estimation — known residual risk.
- **`/ponytail-review`** (local skill, commit `ab53674`): four findings; three
  fixed in `38458c8`, one deferred (debug-plot division by zero).

## Completed in 0.6.1

- [x] High-priority audit fixes: finite positive temperatures (including
      `T=0`), correct `Tmin` in parallel width estimation, honest `-k` help
      with the parallel sampler kept as a seed, ALAMODE failure guard, stable
      `ewma`, and no shell in the VASP command runner.
- [x] Released 0.6.1: tag `v0.6.1` and Test PyPI upload via the manual
      `release.yaml` workflow after explicit approval.

## Decisions resolved (full review, 0.6.0)

- [x] Keep the `v0.6.0` tag at `ec2d520`, before the review fixes. Retagging is
      a release action for a later decision.
- [x] Publish stable docs from `master` at the site root and development docs
      from `devel` under `/devel/`; no other branch or tag publishes docs.
- [x] Keep the current ASAP CI skip behaviour.
- [x] Python metadata aligned: `requires-python = ">=3.11"` and classifiers
      3.11-3.13 (CI runs 3.11).

## Completed in 0.6

- [x] KaTeX vendored locally in `docs/assets/katex/` with auto-render and a
      Material initializer in `docs/javascripts/katex.js`; no unpkg dependency.
- [x] `kpath` default mismatch resolved: `build_bnd_lst` used `crast` since
      2020 while `run_alamode` and `monitor_phonons` used `cryst`. Corrected
      to `cryst` and covered by a signature regression test.
- [x] Unused imports removed and import blocks sorted; `ruff check --select
      F401,F811,I .` is clean, with `archive/` excluded by configuration.
- [x] Pre-existing CLI issues from the Seaglass review fixed: `--nodfset` no
      longer writes DFSET data, `--no-pbar` disables the progress bar, and
      `-n -s` still saves the amplitude-correction history via `xsl_writer`.
- [x] Bare `maxburn` in the width-search error message replaced with
      `self.maxburn`, with a regression test.

## Standing decisions

- Do not publish any artifact without a detailed review and explicit approval.
- `archive/` stays in the repository; notebooks and legacy code are kept there.
- `example/` data is not shipped in the wheel.
- VASP tests run only in a dedicated environment; ASAP/OpenKIM tests use the
  `asap` marker.
