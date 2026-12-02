# R fixtures under the pinned oracle

**Version:** 1.0
**Status:** implemented
**Date:** 2026-11-30
**Review page:** https://claude.ai/artifact/1TZy2q915we6B2EfKmQWY8

The test fixtures in `src/tests/reference/` and the bundled datasets in `src/metafopy/datasets/data/` are written by the R scripts in
`src/tests/r/`. This spec regenerates all of them under the same pinned R library the audit harness uses, records that library in every fixture and
refuses to write a fixture under any other, makes metafopy agree with the regenerated values, and makes the weekly R fixtures workflow regenerate and
compare under the same pin, so that it fails only when a metafor release changes a result.

## Motivation

Found on 2026-11-30 while fixing the failed run 46366811017 of `.github/workflows/r-fixtures.yml`, which has failed on every run since its first on
2026-10-19:

- The workflow compared regenerated fixtures with `git diff --exit-code`. On R 4.6.2 for x86_64 every number moved by up to 7.5e-9 relative. The
  check that replaces it, `bin/fixture-drift.py` (branch `fix/r-fixtures-tolerance`, commit `9c442e9`), compares value by value under the tolerance the
  tests compare against the fixtures at (`src/tests/refutil.py`: `rtol=1e-8`, `atol=1e-12`) and ignores the recorded R version (`meta.R`).
- The committed fixtures come from several R libraries, recorded unevenly: the files written by `export_datasets.R`, `generate_fixtures.R`,
  `generate_escalc.R` and the `extras/` generators record R 4.3.3; `audit/`, `formula_names.json`, `formula_rank.json` and one `phase12/` file record
  R 4.6.2; the other `phase*` files record no R version. No generator records package versions other than metafor (and lme4 in two).
- The audit's oracle has been pinned since 2026-11-03 ([R oracle pin](../r-oracle-pin/spec.md)): R 4.6.2 for aarch64 with fused multiply-add and
  every package version in `src/audit/data/r-versions.json` (metafor 5.2-1, metadat 1.6-0, gsl 2.1-9, mvtnorm 1.4-2, lme4 2.1-0, Rsolnp 2.0.1, ...),
  installed into `.audit/Rlib` by `src/audit/r/setup.R`.
- Regenerating every fixture under that pin on the development Mac (2026-11-30; every generator but `generate_audit4_numerics.R` succeeded - corrected 2026-11-30, see tasks-1.md Task 4 - about 13 minutes in all, 5 of them
  `generate_moura.R`) changed 83 files beyond the tolerance. The test files that read a changed fixture then gave 49 failures in 8,308 tests; all
  49 pass on the committed fixtures. They fall into the groups in [Failure groups](#failure-groups).
- A trial run of the workflow on R 4.3.3 for arm64 (`522fe2f`) matched the GOSH densities and dbinom strings but not the escalc cases: the newest
  gsl does not install on R 4.3.3 and mvtnorm came at 1.5-0. Reproducing R 4.3.3 would need package versions nobody recorded; this spec moves the
  fixtures to the recorded pin instead (decided with the operator on 2026-11-30).

## Module location

- `src/tests/r/common.R` (new) - `require_pin()`, `fixture_meta()`
- `src/tests/r/*.R` - every generator calls both; no generator writes `elapsed`
- `bin/regenerate-fixtures.sh` (new) - runs every generator under the pinned library
- `bin/fixture-drift.py`, `bin/fixture-drift.sh` - the tolerance check (from `9c442e9`), extended in [Comparison](#comparison)
- `src/audit/r/setup.R` - an optional package list, installing only those packages and their dependencies from the pin
- `src/tests/test_fixture_pins.py` (new) - every fixture was written under the pin
- `src/metafopy/` - the changes the failure groups need, each traced first
- `.github/workflows/r-fixtures.yml`, `src/tests/r/Dockerfile`, `README.md`

## API

```r
# src/tests/r/common.R; sourced by every generator, after which it writes its fixture with fixture_meta() as the `meta` entry

# Stops unless R's version, its fused multiply-add probe and the version of every package in `packages` equal src/audit/data/r-versions.json,
# naming each difference and that bin/regenerate-fixtures.sh installs the pin. Platform is not compared (CI regenerates on Linux).
require_pin <- function(packages) NULL

# list(R, R_platform, R_fma, <package> = <version> for each of `packages`), for the fixture's `meta`.
fixture_meta <- function(packages) list()
```

```python
# src/tests/test_fixture_pins.py


def test_every_fixture_was_written_under_the_pin(path: pathlib.Path) -> None:
    """The fixture's meta records R, R_fma and each package at the version in src/audit/data/r-versions.json (parametrised over every JSON file)."""
```

`bin/regenerate-fixtures.sh [generator.R ...]` runs `export_datasets.R`, then every `generate_*.R` (or the ones named) with `LC_ALL=C.UTF-8` and
`R_LIBS` set to the pinned library, stopping at the first failure and printing each script's time.

## Error handling

- `require_pin()` stops the generator before it writes anything, naming each mismatch (`R 4.5.1, pin 4.6.2`; `mvtnorm 1.5-0, pin 1.4-2`); a
  fixture is never written under another library.
- `test_every_fixture_was_written_under_the_pin` fails naming the file, the recorded and the pinned versions, and the command that regenerates it.
- `bin/regenerate-fixtures.sh` exits non-zero when the library directory does not exist, telling the user to run `src/audit/r/setup.R`.
- `bin/fixture-drift.py` exits non-zero on drift, printing every difference.

## Implementation

1. **Provenance.** Add `src/tests/r/common.R` (reusing `r_identity()` from `src/audit/r/common.R` for R, platform and the multiply-add probe) and
   call it from every generator, replacing each hand-written `meta`. Remove `elapsed` from `generate_glmm.R` and any other generator: no test reads
   it, and it differs on every run.
2. **Runner.** Add `bin/regenerate-fixtures.sh`; the README and the workflow call it rather than listing generators.
3. **Regenerate** every fixture on the development Mac under `.audit/Rlib`, and add `test_fixture_pins.py`.
4. **Failure groups.** Run the tests that read a changed fixture. For each group below, find the cause before changing code; fix metafopy to give R's
   new value. Where R's new value is not reachable, or the cause is a defect in R or a package, stop and ask the operator.
5. **Workflow.** See [Weekly workflow](#weekly-workflow).
6. **Docs.** `src/tests/r/Dockerfile` from `rocker/r-ver:4.6.2`, installing the pin with `setup.R`; the README's regeneration section names the
   runner, the pin and the drift check. Amended 2026-12-02 by the operator: rocker links R to OpenBLAS, which `require_pin()` refuses, so the image
   builds R 4.6.2 from source on rocker's base (`ubuntu:26.04`) with R's own reference BLAS and LAPACK.

### Failure groups

Measured on 2026-11-30, as above; causes marked "suspected" are leads to confirm, not findings.

| Group | Failing tests | Lead |
|-------|---------------|------|
| Density curves | `test_plots` GOSH (7), `test_permutest_ls_plots` (2), `test_permutest_vif_plots` (6) | R 4.4.0 changed `density()`'s grid (values change by a factor of 0.991 to 0.9996, measured against `old.coords=TRUE`); `density_r` in `src/metafopy/plot/rutils.py` follows the old grid |
| GLMM | `test_rma_glmm` (4), `test_glmm_extras` (1), `test_glmm_links` (3), `test_emmeans` (1), `test_fits` GLMM forest and radial (2) | suspected lme4 2.1-0; the `rs_fe` ML log-likelihood moves from -196 to -127 |
| Location-scale | `test_audit4_vcov` (11), `test_audit3_misc` (1), `test_audit4_plots` (1), `test_rma_ls` (3) | `se_alpha`, `vcov` and permutation p-values move |
| Step-function selection | `test_stepcon` (4) | suspected Rsolnp 2.0.1: R's warning is gone and `LRT_tau2` moves from 1.80 to 4.97 |
| Multivariate | `test_rma_mv` `sim_gen` (2) | one fitted value and the printout |
| escalc | `test_escalc_parity` `tet_RTET` (1) | suspected mvtnorm 1.4-2 |

### Comparison

Measured on the trial run on Linux for arm64, against fixtures from macOS for arm64, two differences remain that no release causes: an
off-diagonal hat-matrix element near zero (1.8e-12 absolute) and a colour one step lighter (`#F2F2F2` to `#F1F1F1`). After regenerating under the
pin, rerun the workflow and extend `bin/fixture-drift.py` only for what remains: a number inside an array is compared with `atol` scaled by the
array's largest magnitude, and a `#RRGGBB` colour may differ by one in each channel. Each rule gets a test that a real change still fails.

### Weekly workflow

- Runner: `macos-26` (arm64 macOS, the newest label), the pin's platform (amended 2026-12-01, tasks-1.md Task 12: on `ubuntu-24.04-arm` the same pinned library drifted from the
  macOS fixtures in optimiser-driven results and printouts). Amended again 2026-12-01 by the operator: the oracle is CRAN's R with R's reference BLAS; the development Mac's
  pinned R had been Homebrew's with OpenBLAS 0.3.34, which nothing recorded. Fixtures are generated on the runner (tasks-1.md Task 12); R from `r-lib/actions/setup-r` at the pin's
  version.
- The library is installed with `setup.R` from the pin, restricted to the packages the generators load and their dependencies, and cached by
  `actions/cache@v6.1.0` keyed on the hash of `r-versions.json`.
- metafor: the pinned version on a manual run (input default), the newest CRAN release on the schedule, so the weekly run reports what a new
  release changes; it sets `METAFOPY_FIXTURES_UNPINNED=metafor`, so `require_pin()` skips metafor and each fixture records it.
- Then `bin/regenerate-fixtures.sh` and `bin/fixture-drift.py`, which fails the job on drift.
- Done when the workflow passes on a manual run on branch `fix/r-fixtures-tolerance`, which replaces trial commit `522fe2f`.

## Settings

| Setting | Type | Default | Description |
|---------|------|---------|-------------|
| `METAFOPY_AUDIT_RLIB` (environment) | path | `.audit/Rlib` | The pinned library `bin/regenerate-fixtures.sh` runs R with, as the audit does |
| `METAFOPY_FIXTURES_UNPINNED` (environment) | comma-separated package names | empty | Packages `require_pin()` does not compare; `fixture_meta()` records them as `meta.unpinned`. The weekly run sets `metafor` |
| `metafor_version` (workflow input) | `str` | `5.2-1` | The metafor to install; empty installs the newest CRAN release, as the schedule does |
| `--rtol`, `--atol` (`bin/fixture-drift.py`) | `float` | `1e-8`, `1e-12` | The comparison tolerances, the ones `src/tests/refutil.py` uses |

## External dependencies

- R and the packages pinned in `src/audit/data/r-versions.json`; no new package.
- GitHub Actions: `r-lib/actions/setup-r@v2` (as the workflow already uses), `actions/cache@v6.1.0` (newest release, 2026-06-26; Dependabot moves
  the tag), an arm64 macOS runner.
