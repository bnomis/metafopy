# Review: queue decisions in the pinned-oracle task list

**Task list:** `agents/tasks/r-fixtures-under-the-pinned-oracle/tasks-1.md`
**Written:** 2026-12-02
**Review page:** https://claude.ai/artifact/GR17qu7GfUmonTsz4uksF9

## What is being reviewed and how

While the task list ran on 2026-12-01, four of the queue's stops for the
operator were decided by Claude at your request ("unblock task N"). Those
decisions were not reviewed. Each one is recorded in its task's Notes and in
a commit with a `Queue-decision:` line. This document lists those decisions.
Your own decision is not one of them: the fixtures' R uses R's reference BLAS
(`9d633d3`).

The decisions on Tasks 6 and 7 were made against fixtures from the
development Mac's R, which is Homebrew's build linked to OpenBLAS. Those
fixtures were later replaced by fixtures generated with the reference BLAS
(`9bd15f3`). Each decision below was therefore checked again on 2026-12-02,
against the fixtures now on `main`: the change it made to the tests was
undone, and the tests were run.

For each decision, pick an option. The recommended one is marked.

## Automatic checks

| Check | Result |
|---|---|
| The tests the decisions touch, as merged on `main` (`d3a8c59`) | pass, 2026-12-02: 1221 passed, 6 skipped (the glibc `dbinom` skip), `slow` deselected, in the 8 test files |
| The fixture workflow's drift check on the runner (run 46755775821, `9bd15f3`, macos-26) | pass |
| The same tests with every widening undone, against today's fixtures | fail, as listed under each decision; two widenings no longer needed |

## Decisions

### D1. Location-scale Hessian tolerances (Task 7, first stop)

**What is being decided:** whether to keep the wider tolerances for values
that come from R's numerical Hessian of the location-scale model.

**Background:** R computes the scale part (`alpha`) of a location-scale fit
from a finite-difference Hessian (numDeriv), so R's own values carry noise.
A probe on 2026-11-30 measured a spread of 6e-4 relative. On 2026-12-01 the
decision (commit `4a423b8`, code `25d0c4e`) made these changes:

- `se_alpha` and the `alpha` parts of `vcov` and `coef_summary` are compared
  at `rtol` 2e-3. Before, they were compared at 1e-4 and 1e-5.
- The exact permutation test accepts a range of R's undropped permutation
  count (709 to 712). Task 12 later widened this to 715.
- Permutation p-values may differ by one permutation (1/`iter`).
- The permutation statistics are matched row by row, letting R drop up to two
  more permuted fits than metafopy does.

**Rechecked on 2026-12-02 against today's fixtures:**

| Value | Difference from R | Tolerance now |
|---|---|---|
| `se_alpha` | 8.2e-4 | 2e-3 |
| `alpha` part of `vcov` | 1.6e-3 | 2e-3 |
| `alpha` part of `coef_summary` | 1.0e-3 | 2e-3 |

Under the old tolerances, `test_permutest[both]` and `test_permutest_print[both]`
now pass, so the p-value and row-dropping allowances are no longer needed. R's
undropped count in the fixture is now 715.

**What it affects:** `src/tests/test_audit3_misc.py`,
`src/tests/test_audit4_vcov.py` and `src/tests/test_rma_ls.py`.

**Options:**

- **A (recommended):** keep the 2e-3 Hessian tolerance. Remove the
  permutation allowances that today's fixtures no longer need, restoring the
  strict comparisons in `test_permutest` and `test_permutest_print`. Assert
  the fixture's own count of 715. The tests become tighter. The drawback is
  that a future regeneration that changes which fits R drops will fail and
  need a look.
- **B:** keep everything as merged. This needs no work, but the tests stay
  looser than today's fixtures need.
- **C:** do A, and also file a `TODO.md` item to measure metafopy's and R's
  `alpha` Hessian against a high-precision one. The `vcov` difference
  (1.6e-3) is close to the 2e-3 limit, and nothing has shown which side is
  closer to the true value.

### D2. vif table: one last-digit flip (Task 7, second stop)

**What is being decided:** whether `test_vif_mv_table` keeps accepting a
one-unit difference in the last printed digit.

**Background:** under the Homebrew fixtures, a 9e-9 move put a printed
`ci.ub` on the other side of a rounding point. The decision (commit
`4ddd50c`, code `ff75fb3`) compares the printout with
`audit.printdiff.first_difference`, which tolerates the last digit. Against
today's fixtures the printout matches exactly, so the allowance is no longer
needed.

**What it affects:** `src/tests/test_audit4_plots.py`.

**Options:**

- **A (recommended):** restore the exact printout comparison
  (`check_vif(..., text=True)`) and drop the `first_difference` check. This
  is the stricter test, and today's fixtures meet it.
- **B:** keep the allowance, in case a later regeneration lands on the
  boundary again.

### D3. Weekly workflow on macOS arm64 (Task 12, first stop)

**What is being decided:** whether the R fixtures workflow keeps running on
macOS arm64.

**Background:** on `ubuntu-24.04-arm` the pinned library drifted from the
fixtures. 110 of the drift lines were printouts, which no numeric tolerance
can accept. The decision (commit `ade66af`) moved the workflow to the pin's
own platform. Your reference-BLAS decision then made that runner (macos-26,
CRAN's R) the place where fixtures are generated. The last run (46755775821,
2026-12-01) passed its drift check. The repository is public, so GitHub's
standard macOS runners cost nothing.

**What it affects:** `.github/workflows/r-fixtures.yml` (`runs-on: macos-26`)
and the spec's Weekly workflow section.

**Options:**

- **A (recommended):** keep macOS arm64. The runner is both the oracle and
  the check, and today it passes.
- **B:** go back to Linux arm64. Every fixture would be generated again
  there, and Linux would become the oracle.

### D4. GLMM optimiser-noise tolerances (Task 6)

**What is being decided:** whether to keep the per-case allowances for
lme4 2.1-0's early optimiser stop.

**Background:** the decision (commit `8e85cdd`, code `2ddbf0a`) covered
these cases. Each one still fails without its allowance against today's
fixtures (checked 2026-12-02):

| Case | Difference from R today | Allowance |
|---|---|---|
| `test_fit[plo_mod]` `ci_lb` | 9.2e-4 relative | `rtol` 2e-3 |
| `test_radial_matches_metafor[glmm]` x | 2.6e-5 relative | `rtol` 1e-4 |
| `test_forest_matches_metafor[forest_glmm]` label | `-0.75` against R's `-0.74` (estimates -0.7450034 and -0.7449955) | one unit in the last digit |
| `test_glmm_and_location_scale` `asymp.UCL` | 1.5e-3 absolute (about 1%) | `atol` doubled, and five-fold on the response scale |
| `test_print_exact[fs_ml_mod_na]` | R's `tau2` is 1.78e-18 and prints `0.0000`; metafopy's is exactly 0 | `0.0000` accepted for a `tau2` below 1e-10 |

The boundary case is recorded in `docs/differences.md` ("rma_glmm: a variance
at the boundary"), and that entry is still accurate.

**What it affects:** `src/tests/test_rma_glmm.py`, `src/tests/test_fits.py`,
`src/tests/test_emmeans.py` and `docs/differences.md`.

**Options:**

- **A (recommended):** keep all of them. Each one is still needed, and each
  is below the size of the noise that was measured.
- **B:** keep them, but file a `TODO.md` item to trace the 1% `asymp.UCL`
  difference. It is the largest of these differences, and it was put down to
  R's own emmean moving by 8e-4 between lme4 versions.

### D5. The saturated model's Hessian (Task 6, `el_fe_mod`)

**What is being decided:** how to correct the record of where R fails to
invert the saturated model's Hessian.

**Background:** under the Homebrew fixtures, R could not invert the Hessian
for `el_fe_mod` (CM.EL, `method="FE"`, `mods = ~ ablat`). The decision
recorded this in `docs/differences.md` (lines 1975-1978) and masked the
value on the Wald line of the test. Today's fixtures, made with the reference
BLAS, show something different:

- `el_fe_mod`: R gives a finite `QE_Wld` of 108.4337, against metafopy's
  25.0868, and an `se` of 0.08223.
- `el_fe`, `el_ml` (`test_rma_glmm.py`) and `el_probit_fe`
  (`test_glmm_links.py`): R warns "Cannot invert the Hessian for the
  saturated model" and gives `NA`. metafopy gives 163.0895 for `el_fe`.

So the paragraph names the wrong model and quotes an outdated `se`. The
paragraph just above it also gives R's `QE_Wld` for `dat.bcg` FE as
191.7124, where the pinned R now gives `NA`. The masks in the tests and
Task 12's warning allowance cover both kinds of build.

**What it affects:** `docs/differences.md`, section "rma_glmm with CM.EL:
standard errors and QE_Wld".

**Options:**

- **A (recommended):** rewrite both paragraphs. The new text says that R's
  numerical Hessian of the saturated model is singular to roundoff, so
  whether R can invert it depends on the BLAS. It names the cases where the
  pinned R gives `NA` (`el_fe`, `el_ml` and `el_probit_fe`), and gives
  `el_fe_mod`'s finite values, dated 2026-12-02. The test masks stay.
- **B:** leave the paragraphs as they are. They would describe a build the
  fixtures no longer come from.

## Answers

Answered on the review page on 2026-12-02 (no comments):

- **D1:** A. The strict permutation comparisons are back in
  `test_permutest` and `test_permutest_print`, and
  `test_permutest_exact_iter_and_exact` asserts the fixture's count of 715.
  The 2e-3 Hessian tolerance stays.
- **D2:** A. `test_vif_mv_table` compares the printout exactly again.
- **D3:** A. No change.
- **D4:** A. No change.
- **D5:** A. Both paragraphs of "rma_glmm with CM.EL: standard errors and
  QE_Wld" in `docs/differences.md` are rewritten. The R value they gave for
  `dat.bcg` FE (191.7124) was metafopy's own value from before
  cm-el-information. R's value, from Homebrew's R with OpenBLAS on 2026-11-14,
  was 268.5990, and the paragraph now gives that.
