# Tasks: R fixtures under the pinned oracle

**Spec:** `agents/specs/r-fixtures-under-the-pinned-oracle/spec.md`
**Created:** 2026-11-30
**Version:** 1

The review of 2026-11-30 (`agents/specs/r-fixtures-under-the-pinned-oracle/review.md`) approved every item of the spec. The work runs on branch
`fix/r-fixtures-tolerance`, which already holds the tolerance check (`9c442e9`) and the trial workflow commit `522fe2f` that Task 12 replaces.

The project has no affected-tests tool, so each task names its test files, and the last task runs every test file that reads a fixture. The
regenerated fixtures break the tests in [Failure groups](../../specs/r-fixtures-under-the-pinned-oracle/spec.md#failure-groups); Task 4 marks each
of them `xfail(strict=True)` naming the task that fixes it, so every commit on the branch passes, and Tasks 5 to 10 remove the marks. Under
`claude/rules/metafopy.md`, metafopy's output changes only after the user confirms it where the publication and R disagree: a group task whose fix
contradicts a case in `src/tests/correctness/` stops for the operator.

A worktree has no `.audit/Rlib`: point `METAFOPY_AUDIT_RLIB` at the main checkout's `.audit/Rlib`, and build `.venv` with
`uv sync --frozen --group interactive` (never edit `uv.lock`). Run R with `LC_ALL=C.UTF-8`.

---

## Task 1: Starting checks

**Status:** done
**Priority:** high
**Complexity:** small
**Spec Reference:** Module location, Motivation

**Technical Goal:** Confirm the work has not started and the pinned library is the one the spec measured, so the list does not build on a moved
oracle.

**Subtasks:**

- [x] Check the new files do not exist: `ls src/tests/r/common.R bin/regenerate-fixtures.sh src/tests/test_fixture_pins.py` reports each missing;
      if any exists, stop the task as `blocked` naming it
- [x] Check the new R function names are unused: `grep -rnwE 'require_pin|fixture_meta' src/tests/r src/audit/r` finds nothing
- [x] Check the library matches the pin: `bin/metafor-audit.sh --steps check-r` passes; if it reports drift, stop as `blocked` with its output
- [x] Check the branch holds `9c442e9` and `522fe2f`: `git branch --contains 522fe2f` lists `fix/r-fixtures-tolerance`

**Acceptance Criteria:**

- [x] Every check above passed, or the task stopped naming the one that did not

**Definition of Done:**

- [x] No commit (checks only)

**Notes:**

- Key files: `src/audit/data/r-versions.json`, `src/audit/r/setup.R`

---

## Task 2: Record and check the pin in every generator

**Status:** done
**Priority:** high
**Complexity:** large
**Spec Reference:** API (`require_pin`, `fixture_meta`), Error handling, Implementation 1, Settings (`METAFOPY_FIXTURES_UNPINNED`)

**Technical Goal:** Every fixture records the library that wrote it, and no generator writes under another library.

**Subtasks:**

- [x] Write `src/tests/r/common.R`: source `src/audit/r/common.R` for `r_identity()`; `require_pin(packages)` reads `src/audit/data/r-versions.json`,
      compares R's version, `R_fma` and each package's installed version (skipping the names in `METAFOPY_FIXTURES_UNPINNED`), and on any
      difference calls `stop()` listing each as `<name> <installed>, pin <pinned>` and saying `bin/regenerate-fixtures.sh` runs under the pinned
      library installed by `src/audit/r/setup.R`; platform is not compared
- [x] `fixture_meta(packages)` returns `r_identity()` plus each package's version, plus `unpinned` (a list) when `METAFOPY_FIXTURES_UNPINNED` is set
- [x] In every `src/tests/r/export_datasets.R` and `src/tests/r/generate_*.R`: source `src/tests/r/common.R`, call `require_pin()` with the packages
      it loads before computing anything, and replace its hand-written `meta` with `fixture_meta()` of the same packages; a generator that writes
      no `meta` today gets one
- [x] Remove `elapsed` from `src/tests/r/generate_glmm.R` and any other generator that records it: `grep -rn elapsed src/tests/r` finds no write
      of it to a fixture
- [x] Run one generator under a library that differs (`R_LIBS` pointing at an empty scratch library ahead of the pin, so metafor is missing) and
      check it stops before writing, naming metafor

**Acceptance Criteria:**

- [x] `grep -L 'require_pin(' src/tests/r/export_datasets.R src/tests/r/generate_*.R` lists nothing
- [x] `generate_audit_snippets.R` keeps its own check and also records `fixture_meta()`

**Definition of Done:**

- [x] The task's commit passes its pre-commit hooks (never `--no-verify`)
- [x] `Rscript src/tests/r/generate_blup_vif.R` under the pin exits 0 and leaves `git diff --stat src/tests/reference` showing only that file
      (restore it with `git checkout` before committing; Task 4 regenerates everything)

**Notes:**

- Depends on Task 1
- Key files: `src/tests/r/*.R`, `src/audit/r/common.R`

---

## Task 3: One script regenerates every fixture

**Status:** done
**Priority:** high
**Complexity:** small
**Spec Reference:** API (`bin/regenerate-fixtures.sh`), Error handling, Implementation 2, Settings (`METAFOPY_AUDIT_RLIB`)

**Technical Goal:** One command regenerates every fixture under the pin, for the README and the workflow alike.

**Subtasks:**

- [x] Write `bin/regenerate-fixtures.sh`: library from `METAFOPY_AUDIT_RLIB` (default `.audit/Rlib` at the repository root); exit non-zero naming
      `src/audit/r/setup.R` when it does not exist; run `export_datasets.R` then every `generate_*.R` in name order, or only the scripts named as
      arguments, with `LC_ALL=C.UTF-8` and `R_LIBS` set; stop at the first failure; print each script's name and seconds
- [x] Replace the regeneration commands in `README.md`'s "Validation against R" section with `bin/regenerate-fixtures.sh` and the pinned library it
      needs, keeping the `bin/fixture-drift.sh` paragraph

**Acceptance Criteria:**

- [x] `bin/regenerate-fixtures.sh generate_blup_vif.R` runs that one script; `METAFOPY_AUDIT_RLIB=/nonexistent bin/regenerate-fixtures.sh` exits
      non-zero naming `setup.R`

**Definition of Done:**

- [x] The task's commit passes its pre-commit hooks (never `--no-verify`)

**Notes:**

- Depends on Task 2

---

## Task 4: Regenerate every fixture and check each against the pin

**Status:** done
**Priority:** high
**Complexity:** medium
**Spec Reference:** Implementation 3, API (`test_every_fixture_was_written_under_the_pin`), Failure groups

**Technical Goal:** Commit every fixture written under the pin, with a test that keeps it so, without leaving a failing test on the branch.

**Subtasks:**

- [x] Run `bin/regenerate-fixtures.sh` (about 13 minutes on 2026-11-30); it must exit 0
- [x] In `bin/fixture-drift.py`, add `meta.R_platform` and `meta.unpinned` to `IGNORED` beside `meta.R` (CI regenerates on Linux, and the weekly run
      records an unpinned metafor), with a test in `src/tests/test_fixture_drift.py`
- [x] Write `src/tests/test_fixture_pins.py`: parametrised over every `*.json` under `src/tests/reference`, checking `meta` records `R`, `R_fma` and
      `metafor` (and `metadat` where the generator loads it) equal to `src/audit/data/r-versions.json`; a failure names the file, both versions and
      `bin/regenerate-fixtures.sh`
- [x] Run every test file that reads a fixture (`grep -rlE "reference|refutil|plotref|emmcheck" src/tests --include='test_*.py'`) and list the
      failures; compare them with the spec's Failure groups table. A failure outside the table stops the task as `blocked`, naming it
- [x] Mark each failing test `pytest.mark.xfail(strict=True, reason='fixtures regenerated under the pinned oracle; fixed by tasks-1.md Task N')`,
      with N the group's task below

**Acceptance Criteria:**

- [x] `pytest src/tests/test_fixture_pins.py` passes
- [x] The fixture-reading test run passes, its xfails being exactly the spec's Failure groups

**Definition of Done:**

- [x] The task's commit passes its pre-commit hooks (never `--no-verify`)
- [x] `pytest src/tests/test_fixture_pins.py src/tests/test_fixture_drift.py` passes
- [x] The fixture-reading test run above passes

**Notes:**

- **Blocked (2026-11-30):** `bin/regenerate-fixtures.sh` stops at `generate_audit4_numerics.R`: `rma.mv(yi, vi, mods = ~year, random = ~year | district,
  struct = "GEN", data = dat.konstantopoulos2011)` now errors under the pin ("Optimizer (nlminb) did not achieve convergence (convergence = 1)"), where
  the committed fixture recorded a silent stop at logLik -31.47369. This failure is not in the spec's Failure groups table. Every other generator
  exits 0. The generator's `gen_default` (and probably `gen_nomods`) fit needs a decision from the operator: record the error as the new oracle value,
  or change the generator. The regenerated fixtures, the `IGNORED` change in `bin/fixture-drift.py` with its test, and `src/tests/test_fixture_pins.py` are
  uncommitted in the worktree.
- **Unblocked (2026-11-30, decided by Claude at the operator's request "unblock task 4", not yet reviewed):** record R's error as the oracle value.
  `src/tests/test_audit4_numerics.py` uses R's default stop only as a lower bound (`ll >= default_ll`); its oracle is the ridge's end, which R
  reaches from the hot starts, and under the pin those give the committed values unchanged (-30.98466 with `year`, -31.86847 without). So
  `generate_audit4_numerics.R` now records a default run that errors as `default_error` (`nomods_default_error`) with `default_ll`,
  `default_tau2` and `default_rho` null, and the test applies the lower bound only when R gave a value. Under the pin the `year` default errors
  and the no-moderator default stops at -32.20459. No metafopy code changes. Checked: the generator exits 0 under the pin and
  `pytest src/tests/test_audit4_numerics.py` passes (6 tests). The rewrite of `src/metafopy/datasets/data/dat.mccurdy2020.csv` is R 4.6.2 writing
  two values with one digit fewer (a change of about 1e-18), so it belongs in this task's commit.
- The spec's measurement that every generator succeeded under the pin on 2026-11-30 was wrong for `generate_audit4_numerics.R` (the measuring
  script reported the exit status of `basename`, not of `Rscript`); no other generator failed.
- The xfail marks live in one table, `src/tests/pinned_oracle_xfails.py` (test id -> task number), applied by a hook in `src/tests/conftest.py`; each
  of Tasks 5 to 10 deletes its own entries. The 49 failures matched the spec's Failure groups table exactly.
- `test_fixture_pins.py` requires `R` and `R_fma` of every fixture, and `metafor` / `metadat` where the fixture records them
  (`formula_names.json` is written by a generator that loads neither). `bin/fixture-drift.py` now also ignores the ignored keys when comparing key sets.
- Depends on Task 3
- Group to task: density curves Task 5, GLMM Task 6, location-scale Task 7, step-function selection Task 8, multivariate Task 9, escalc Task 10

---

## Task 5: Density curves follow R 4.4's density()

**Status:** done
**Priority:** high
**Complexity:** medium
**Spec Reference:** Failure groups (density curves), Implementation 4

**Technical Goal:** `density_r` gives R 4.6.2's `density()`, so GOSH and permutation plots match R.

**Subtasks:**

- [x] Confirm the cause: in R under the pin, `density(x)` and `density(x, old.coords = TRUE)` for a GOSH fixture's input differ as the fixtures do,
      and `density_r` in `src/metafopy/plot/rutils.py` matches the old one
- [x] Port R 4.6.2's `density.default` grid (`src/library/stats/R/density.R`, <https://github.com/wch/r-source/blob/trunk/src/library/stats/R/density.R>)
      into `density_r`, linking it in the docstring
- [x] If the permutation-plot failures do not come from `density_r`, trace them separately; a cause outside density stops the task for the operator
- [x] Remove the Task 5 xfail marks

**Acceptance Criteria:**

- [x] The xfails removed in `src/tests/test_plots.py`, `src/tests/test_permutest_ls_plots.py` and `src/tests/test_permutest_vif_plots.py` pass

**Definition of Done:**

- [x] The task's commit passes its pre-commit hooks (never `--no-verify`)
- [x] `mypy src/metafopy` passes
- [x] `pytest src/tests/test_plots.py src/tests/test_permutest_ls_plots.py src/tests/test_permutest_vif_plots.py src/tests/test_fits.py src/tests/test_audit5_plots.py` passes
      (the test files that use `metafopy.plot.rutils`)

**Notes:**

- Cause confirmed in R 4.6.2 `density.default`: with `old.coords = FALSE` the kernel grid runs to `(2n - 1) / (n - 1) * (up - lo)`, not `2 * (up - lo)`; that
  one change in `density_r` fixed all 15 failures (GOSH, permutation and VIF plots), so no separate cause needed tracing. `mypy src/metafopy` reports only
  the missing optional `altair` (interactive group), as before.
- Depends on Task 4

---

## Task 6: GLMM fits match the pinned lme4

**Status:** done
**Priority:** high
**Complexity:** large
**Spec Reference:** Failure groups (GLMM), Implementation 4

**Technical Goal:** metafopy's GLMM results match R under lme4 2.1-0.

**Subtasks:**

- [x] Find the cause of each failure: compare the regenerated with the committed fixture for `rs_fe` (ML log-likelihood -196 to -127) and the
      other cases, and check lme4's NEWS between the version the old fixtures used and 2.1-0
- [x] Change metafopy to give R's new values; where R's value is unreachable, a package is at fault, or a correctness case in
      `src/tests/correctness/` disagrees, stop the task for the operator, naming the case and both values
- [x] Remove the Task 6 xfail marks

**Acceptance Criteria:**

- [x] The xfails removed in `src/tests/test_rma_glmm.py`, `src/tests/test_glmm_extras.py`, `src/tests/test_glmm_links.py`,
      `src/tests/test_emmeans.py` and `src/tests/test_fits.py` pass

**Definition of Done:**

- [x] The task's commit passes its pre-commit hooks (never `--no-verify`)
- [x] `mypy src/metafopy` passes
- [x] `pytest src/tests/test_rma_glmm.py src/tests/test_glmm_extras.py src/tests/test_glmm_links.py src/tests/test_emmeans.py src/tests/test_fits.py`
      passes, plus the own tests of each module changed

**Notes:**

- **Fixed (2026-11-30):** lme4 2.1-0's NEWS says normalising constants are now included in the log-likelihoods and deviances of fits with
  `nAGQ > 1`, as the Laplace fit and `glm()` already had. `fit_glmm` in `src/metafopy/core/glmm.py` reported `-deviance/2` there (`loglik -= sat`)
  and now always adds `family_constant`. That fixed `rs_fe`, `rr_rs_fe`, `irr_rs_sqrt_fe`, `or_rs_cloglog_fe` and `or_rs_probit_fe`
  (their xfail marks are removed).
- **Blocked on the operator (2026-11-30):** six failures remain, none from the log-likelihood; each is a value R's optimiser or lme4 gives that
  metafopy's exact optimum cannot reach. They keep their Task 6 xfail marks in `src/tests/pinned_oracle_xfails.py`:
  - `test_rma_glmm.py::test_fit[plo_mod]`: `ci_lb` differs by 9.2e-4 relative, tolerance 5e-4 (lme4's loose optimiser stop).
  - `test_rma_glmm.py::test_print_exact[fs_ml_mod_na]`: R's `tau2` is 1.78e-18 (theta 1.3e-9 at the boundary), so R prints `tau 0.0000`; metafopy
    gives exactly 0 and prints `0`.
  - `test_rma_glmm.py::test_print_layout[el_fe_mod]`: under lme4 2.1-0 R warns "Cannot invert the Hessian for the saturated model", so `QE_Wld`
    and its p-value are NA, `se` moves from 0.08218 to 0.08221; metafopy gives a finite `QE_Wld`.
  - `test_fits.py::test_forest_matches_metafor[forest_glmm]` (`-0.75` against R's `-0.74`), `test_fits.py::test_radial_matches_metafor[glmm]`
    (relative difference 2.6e-5, tolerance 1e-5) and `test_emmeans.py::test_glmm_and_location_scale` (`asymp.UCL` 0.1545 against 0.1560): the
    default `UM.FS` fit differs from R's by optimiser noise of order 1e-5 to 1e-4.
  The decision needed: widen these tests' tolerances to R's optimiser noise, reproduce lme4's saturated-model Hessian failure, or leave them
  xfailed.
- **Unblocked (2026-12-01, decided by Claude at the operator's request "unblock task 6", not yet reviewed):** do not reproduce lme4's
  failures, and do not leave the tests xfailed. Per case:
  - Optimiser noise (`test_fit[plo_mod]`, `test_radial_matches_metafor[glmm]`): widen that test's tolerance to just above the measured
    difference (`ci_lb` 2e-3, radial 1e-4), with a comment naming lme4 2.1-0's optimiser stop and this date, as Tasks 7 and 9 did for theirs.
  - `test_forest_matches_metafor[forest_glmm]` and `test_emmeans.py::test_glmm_and_location_scale`: first confirm each is the same noise. The
    forest label is a 2-decimal string, so accept it only if the unrounded values differ by less than 1e-4 relative and straddle the rounding
    point; the `asymp.UCL` difference (0.1545 against 0.1560, about 1%) is far larger than 1e-4, so find what it moves with before changing
    anything. A difference that is not optimiser noise stops the task again, naming the case and both values.
  - `test_print_exact[fs_ml_mod_na]`: R's `tau2` of 1.78e-18 is a boundary estimate of zero. Keep metafopy's exact 0; make the test accept R's
    `0.0000` for a `tau2` below 1e-10, and add an entry under "Optimiser stop points" in `docs/differences.md`.
  - `test_print_layout[el_fe_mod]`: check whether the saturated model's Hessian is genuinely singular (its condition number, or a study whose
    saturated estimate is infinite). If it is, follow R: `QE_Wld` and its p-value NA, with R's warning. If it is invertible, keep metafopy's
    finite value, record lme4 2.1-0's failure in `docs/differences.md`, and compare the test's other fields, including R's new `se`.
- Depends on Task 4

---

## Task 7: Location-scale results match the pin

**Status:** done
**Priority:** high
**Complexity:** large
**Spec Reference:** Failure groups (location-scale), Implementation 4

**Technical Goal:** metafopy's location-scale standard errors, `vcov` and permutation results match R under the pin.

**Subtasks:**

- [x] Find the cause: which input to `se_alpha` and `vcov` differs between the old and new fixtures, and whether the permutation p-values moved
      with the fits or with the random draws
- [x] Change metafopy to give R's new values, or stop for the operator as in Task 6
- [x] Remove the Task 7 xfail marks (all but `test_vif_mv_table`, see the last note)

**Acceptance Criteria:**

- [x] The xfails removed in `src/tests/test_audit4_vcov.py`, `src/tests/test_audit3_misc.py` and
      `src/tests/test_rma_ls.py` pass

**Definition of Done:**

- [x] The task's commit passes its pre-commit hooks (never `--no-verify`)
- [x] `mypy src/metafopy` passes
- [x] `pytest src/tests/test_audit4_vcov.py src/tests/test_audit3_misc.py src/tests/test_audit4_plots.py src/tests/test_rma_ls.py src/tests/test_rma_ls_restarts.py`
      passes, plus the own tests of each module changed

**Notes:**

- **Cause found (2026-11-30):** the fitted `alpha` of `ls_se.bcg_ablat` in `src/tests/reference/phase12/audit3.json` is the same before and after
  Task 4 (to 1e-10, `ll` identical), but `se_alpha` moved from 2.37001 (the old fixture, which metafopy matches) to 2.37091. `se_alpha` and
  `vb_alpha` come from `numDeriv::hessian`, a finite-difference Hessian, so they carry the rounding noise of the likelihood. A probe under the
  pinned library (R 4.6.2, fused multiply-add) fitted `rma(yi, vi, scale = ~ablat, data = dat)` four times, each start moved by at most 1e-7 from
  the optimum: `se.alpha[1]` was 2.37042, 2.36906, 2.37002 and 2.36954. So R's own value varies by about 6e-4 relative with an input change of
  1e-9, against the tests' tolerance of 1e-4 (`vcov` 1e-5); no exact value of metafopy's can be inside it. The same noise moves which permuted fits
  R drops (709 undropped permutations expected, 712 now) and so the permutation p-values (0.72, 0.06 against 0.71, 0.05).
  Not separately traced: `test_audit4_plots.py::test_vif_mv_table`, which uses the same location-scale Hessian.
- **Blocked on the operator (2026-11-30):** every Task 7 failure keeps its xfail mark in `src/tests/pinned_oracle_xfails.py`; no code was changed.
  The decision needed: widen these tests' tolerances to R's Hessian noise (about 1e-3 for `se_alpha` and `vcov`, and one permutation in
  100 for the p-values), or leave them xfailed.
- **Unblocked (2026-12-01, decided by Claude at the operator's request "unblock task 7", not yet reviewed):** widen the tolerances to R's
  measured Hessian noise; do not leave the tests xfailed. The project already compares numDeriv results this way:
  `src/tests/test_audit4_numerics.py` checks the identity-link `se_alpha` against R at `rtol` 1e-3 and 2e-3, and its `permutest()` test accepts
  any count of defined permutations within a measured range (operator decision of 2026-11-04). For each failing test: set the `se_alpha` and
  alpha-part `vcov` tolerance to `rtol=2e-3` (above the 6e-4 spread measured under the pin), with a comment giving the probe's spread and date;
  accept 709 to 712 undropped permutations in `test_permutest_exact_iter_and_exact`, and permutation p-values within one permutation of R's
  (1/`iter`), with a comment naming this decision. This decision covers only values that move with the location-scale Hessian. Before
  widening any other test (the fixed-part `vcov` cases `ls-fixed-*`, `test_vif_mv_table`, `test_coef_summary_type`), confirm that its moved value
  comes from the same Hessian (that it is unchanged when R's `se.alpha`/`vb.alpha` are taken from the old fixture, or that it is computed from
  them); if a value moved for another reason, stop for the operator naming it.
- **Blocked on the operator (2026-12-01, second stop):** `test_audit4_plots.py::test_vif_mv_table` is the one Task 7 xfail left. It is not a
  location-scale value: it is an `rma_mv` fit (`vif(mv, table=True)`), and the numeric checks pass at `MV_RTOL`. The `vif`/`sif` in
  `src/tests/reference/phase12/audit4_plots.json` moved by 9e-9 relative (1.00479023250953 to 1.00479024110148) with the optimiser's result, and the
  printed `ci.ub` of the intercept flipped from 25.6497 to 25.6496 because the value sits on a rounding boundary at the fourth decimal. metafopy
  prints 25.6497, so the string comparison fails. The decision needed: compare the printout of this test with the last digit allowed to differ
  by one unit when the numbers agree within `MV_RTOL`, or leave the test xfailed. The task's rule (stop when a value moved for another reason)
  applies; no code was changed.
- **Unblocked (2026-12-01, second time, decided by Claude at the operator's request "unblock task 7", not yet reviewed):** compare this test's
  printout allowing the last printed digit to differ by one unit, only where the numbers agree within `MV_RTOL`. A 9e-9 move across a rounding
  boundary is the same kind of change the project already accepts: `audit.printdiff.first_difference` (tested in
  `src/tests/test_harness_compare.py::test_printed_output_tolerates_the_last_digit`) and the `forest_glmm` label in `src/tests/test_fits.py`
  (Task 6). Reuse `audit.printdiff.first_difference` if it fits the test, rather than writing another comparison; add a comment naming this
  decision. Any other printed difference in the table still fails.
- Depends on Task 4

---

## Task 8: Step-function selection matches the pinned Rsolnp

**Status:** done
**Priority:** medium
**Complexity:** medium
**Spec Reference:** Failure groups (step-function selection), Implementation 4

**Technical Goal:** metafopy's constrained step-function fits match R under Rsolnp 2.0.1.

**Subtasks:**

- [x] Find the cause of `LRT_tau2` moving from 1.80 to 4.97 in `hack_stepcon_a` and of the vanished solnp warning
- [x] Change metafopy to give R's new values, or stop for the operator as in Task 6
- [x] Remove the Task 8 xfail marks

**Acceptance Criteria:**

- [x] The xfails removed in `src/tests/test_stepcon.py` pass

**Definition of Done:**

- [x] The task's commit passes its pre-commit hooks (never `--no-verify`)
- [x] `mypy src/metafopy` passes
- [x] `pytest src/tests/test_stepcon.py src/tests/test_selmodel.py` passes, plus the own tests of each module changed

**Notes:**

- **Done (2026-12-01):** the full fits of `hack_stepcon_a` and `rau_stepcon_mods` are unchanged (`ll` to 1e-12); only `LRT_tau2` moved, because
  Rsolnp 2.0.1 stops the `tau2 = 0` refit (called without the inequality constraint) at a worse point: `LRT_tau2` 4.97 against metafopy's optimum
  of 1.80, and 0.09 against 0. This is the known case `R_SUBOPTIMAL_TAU2_FIT` in `src/tests/test_stepcon.py` already covers for other fits, so both
  joined it and metafopy keeps returning the optimum. The vanished solnp warning needs no change: `test_warnings` ignores solnp diagnostics.
- Depends on Task 4

---

## Task 9: Multivariate simulated case matches the pin

**Status:** done
**Priority:** medium
**Complexity:** small
**Spec Reference:** Failure groups (multivariate), Implementation 4

**Technical Goal:** metafopy's `rma_mv` result for `sim_gen` matches R under the pin.

**Subtasks:**

- [x] Find why one fitted value (index 37) and the printout of `sim_gen` differ
- [x] Change metafopy to give R's new values, or stop for the operator as in Task 6
- [x] Remove the Task 9 xfail marks

**Acceptance Criteria:**

- [x] The xfails removed in `src/tests/test_rma_mv.py` pass

**Definition of Done:**

- [x] The task's commit passes its pre-commit hooks (never `--no-verify`)
- [x] `mypy src/metafopy` passes
- [x] `pytest src/tests/test_rma_mv.py` passes, plus the own tests of each module changed

**Notes:**

- **Done (2026-12-01):** the `sim_gen` fit is the same optimum (`ll` equal to 1e-6) but R's `rho` moved by 5e-6 (flat likelihood), which moved
  `fitted[37]` (8.3e-4, a cancellation) by 1.5e-7 against `atol` 1e-7, and `QM` from 86.797121 to 86.797184 across the rounding point of the
  4-decimal print. `test_derived[sim_gen]` now uses `atol` 1e-6 and `sim_gen` joined `PRINT_UNSTABLE`, as the other flat-likelihood cases.
  `mypy` reports only the missing optional `altair`.
- Depends on Task 4

---

## Task 10: Tetrachoric correlation matches the pinned mvtnorm

**Status:** done
**Priority:** medium
**Complexity:** small
**Spec Reference:** Failure groups (escalc), Implementation 4

**Technical Goal:** metafopy's `escalc` `RTET` case matches R under mvtnorm 1.4-2, including R's warning that the sampling variance cannot be
estimated.

**Subtasks:**

- [x] Find why R now warns and gives a different variance for `tet_RTET`
- [x] Change metafopy to give R's new values and warning, or stop for the operator as in Task 6
- [x] Remove the Task 10 xfail mark

**Acceptance Criteria:**

- [x] The xfail removed in `src/tests/test_escalc_parity.py` passes

**Definition of Done:**

- [x] The task's commit passes its pre-commit hooks (never `--no-verify`)
- [x] `mypy src/metafopy` passes
- [x] `pytest src/tests/test_escalc_parity.py` passes, plus the own tests of each module changed

**Notes:**

- **Cause found (2026-12-01):** metafopy already matched R: under the pin R warns "Could not estimate sampling variance of tetrachoric
  correlation coefficient." for row 4 of the case (`ai` 0), and metafopy gives the same NA and the same warning. The failure was in
  `test_escalc_matches_metafor`, which dropped every metafopy warning containing "tetrachoric" while keeping R's, so it could only pass when R
  gave none. The old fixture held no such warning. The exclusion is removed, so both warnings are now compared; no metafopy code changed.
- Depends on Task 4

---

## Task 11: Install only the generators' packages from the pin

**Status:** done
**Priority:** medium
**Complexity:** small
**Spec Reference:** Module location (`setup.R`), Weekly workflow

**Technical Goal:** CI installs the pinned versions of only the packages the generators load, and their dependencies, not the audit's whole library.

**Subtasks:**

- [x] Give `src/audit/r/setup.R` an optional third argument: a comma-separated package list; with it, install those packages and their recursive
      `Depends`, `Imports` and `LinkingTo` (from `tools::package_dependencies` on the CRAN index), each at its pinned version, in the pin's order
- [x] Write the generators' package list where the workflow reads it (`src/tests/r/packages.txt`, one name per line), and a test in
      `src/tests/test_fixture_pins.py` that it holds every package a generator passes to `require_pin()`
- [x] Update `setup.R`'s header comment and the "Setting up R" section of `src/audit/README.md`

**Acceptance Criteria:**

- [x] Without the argument, `setup.R` behaves as before (installs nothing on this machine's library)

**Definition of Done:**

- [x] The task's commit passes its pre-commit hooks (never `--no-verify`)
- [x] `pytest src/tests/test_fixture_pins.py` passes

**Notes:**

- Depends on Task 2

---

## Task 12: Weekly workflow under the pin

**Status:** done
**Priority:** high
**Complexity:** medium
**Spec Reference:** Weekly workflow, Comparison, Settings (`metafor_version`)

**Technical Goal:** The R fixtures workflow regenerates every fixture under the pin on arm64 and fails only on a real change.

**Subtasks:**

- [x] Rewrite `.github/workflows/r-fixtures.yml` (replacing trial `522fe2f`'s change): `runs-on: ubuntu-24.04-arm`; `r-lib/actions/setup-r@v2` with
      `r-version` from `src/audit/data/r-versions.json`; `actions/cache@v6.1.0` on the library directory keyed on that file's hash; `setup.R` with
      `src/tests/r/packages.txt`; on the schedule (empty `metafor_version`) install the newest CRAN metafor and set `METAFOPY_FIXTURES_UNPINNED=metafor`;
      then `bin/regenerate-fixtures.sh` and `python3 bin/fixture-drift.py src/tests/reference src/metafopy/datasets/data`
- [x] Push the branch and start a manual run: `gh workflow run r-fixtures.yml --ref fix/r-fixtures-tolerance`; wait for it
- [x] If it fails only on the near-zero hat-matrix element or the colour step, add to `bin/fixture-drift.py` an absolute tolerance scaled by the
      array's largest magnitude, or a one-step-per-channel tolerance for `#RRGGBB` strings, only for what appeared, each with a test in
      `src/tests/test_fixture_drift.py` that a larger change still fails; push and rerun. Any other failure stops the task for the operator, with
      the run's drift lines

**Acceptance Criteria:**

- [x] A manual run on `fix/r-fixtures-tolerance` passes

**Definition of Done:**

- [x] The task's commit passes its pre-commit hooks (never `--no-verify`)
- [x] `pytest src/tests/test_fixture_drift.py` passes
- [x] `gh run view <run id> --json conclusion` reports `success`

**Notes:**

- **Blocked on the operator (2026-12-01):** the workflow is rewritten and passes up to the regeneration (commits `22f7c48`, `61c6dd5`, `a24ed68`;
  manual run 46596296030 on `fix/r-fixtures-tolerance`). Two defects found and fixed on the way: `src/audit/r/setup.R` installed packages in
  alphabetical order with `dependencies = FALSE`, so on an empty library most failed (it now installs dependencies first); and four generators
  used packages `packages.txt` lacked (`calculus`, `CompQuadForm`, `BiasedUrn` twice), now in each `require_pin` call and `packages.txt`.
  The run's "Fail on fixture drift" step still fails, and not on the hat-matrix element or the colour step: the same pinned library on the
  Ubuntu arm64 runner differs from the committed (macOS arm64) fixtures in 40 files, in optimiser-driven results of about 1e-6 to 1e-3 relative
  (GLMM fits, `rma.mv`, location-scale, `selmodel`, `stepcon`, `matreg`, `deltamethod`, permutation results; the log is in the run's failed step).
  The task says any other failure stops it for the operator. The decision needed: widen `bin/fixture-drift.py`'s tolerance to the optimiser
  noise between platforms (a relative tolerance near 1e-3, with a test that a larger change still fails), compare only the fixtures the weekly
  run is meant to protect (for example those from metafor's closed-form code), or run the workflow on a macOS arm64 runner (`macos-15`), the
  platform the fixtures were made on.
- **Unblocked (2026-12-01, decided by Claude at the operator's request "unblock task 12", not yet reviewed):** run the workflow on macOS arm64,
  the pin's own platform (`R_platform` in `src/audit/data/r-versions.json` is `aarch64-apple-darwin27.0.0`). Neither other option fits: of the
  run's drift lines, 110 are printouts (`print`, `print_showfit`), strings a numeric tolerance cannot accept, and a 1e-3 tolerance would also
  hide a metafor release that moves a closed-form result by less than that, which is what the weekly run exists to catch; comparing only
  closed-form fixtures would drop every optimiser-driven fixture from the check. The repository is public, so macOS runner minutes cost
  nothing. Do: set `runs-on` to the newest generally available arm64 macOS label (`macos-15` unless a newer one is listed in GitHub's runner
  images), install the system libraries with Homebrew (`gsl` and whatever else the Linux step installed), keep the cache, push and rerun.
  The spec's Weekly workflow and External dependencies sections are amended to match. If the macOS run still drifts beyond the hat-matrix
  element and the colour step, stop again for the operator with the drift lines; this decision does not cover widening any tolerance.
- **Blocked on the operator (2026-12-01, second stop):** the workflow now runs on `macos-26` (commits `553b610`, `041adff`; the first macOS run,
  46686401345, failed installing `data.table`, which needs Homebrew's gettext: fixed). Run 46692049423 installs the packages and regenerates every
  fixture, and its "Fail on fixture drift" step still fails, well beyond the hat-matrix element and the colour step: 93 files changed, 11446 drift
  lines in 30 files, of which 4361 numeric ones differ by more than 1e-3 relative (median 8e-7, 90th percentile 2.6e-2), mostly in
  `phase4/rma_mv.json` (5722 lines), `phase5/location_scale.json` (2404), `extras/rma_mv_extras.json`, `phase6/stepcon.json`, `phase7/matreg.json`
  and `phase7/deltamethod.json`; eight `escalc.json` cases (`mc_SMCR_*`, `molloy_UCOR_*`) now hold an `error` key instead of results; and the
  printouts differ. So a GitHub macOS 26 arm64 runner does not reproduce the operator's macOS (`R_platform` `aarch64-apple-darwin27.0.0`): its R
  build, BLAS or compiler differs. The log is in run 46692049423's failed step. The decision needed: restrict the weekly comparison to the
  fixtures it protects (closed-form results; skip optimiser-driven ones and printouts), compare under a per-file tolerance with those files
  excluded, run the workflow on a self-hosted runner on the operator's macOS, or find which of R's build (CRAN binary against the runner's
  Accelerate/vecLib) causes it first.
- **Cause found (2026-12-01, by Claude in the operator session):** the pinned R on the development Mac is Homebrew's R 4.6.2
  (`/opt/homebrew/Cellar/r/4.6.2`), linked to Homebrew's multithreaded OpenBLAS 0.3.34 (`sessionInfo()$BLAS` is
  `libopenblasp-r0.3.34.dylib`; LAPACK is R's own `libRlapack.dylib`); `OPENBLAS_NUM_THREADS` is unset. `r-lib/actions/setup-r` installs
  CRAN's R with R's reference BLAS, on Linux and macOS alike. Neither `src/audit/data/r-versions.json` nor `fixture_meta()` records the BLAS,
  so `require_pin()` passed on both runners. Every option in the second stop works around this difference rather than removing it; the
  task waits for the operator to choose which BLAS the oracle uses.
- **Decided by the operator (2026-12-01):** the fixtures' oracle uses R's reference BLAS (CRAN's R), not OpenBLAS. Do, in order:
  1. Record and check the BLAS: `fixture_meta()` in `src/tests/r/common.R` records `R_blas` (the basename of `extSoftVersion()["BLAS"]`, or of
     `sessionInfo()$BLAS` where that is empty), and `require_pin()` stops unless it is R's reference BLAS (`libRblas`), naming the library it
     found. `src/tests/test_fixture_pins.py` requires `R_blas` in every fixture. Run Homebrew's R once to see the stop fire.
  2. Generate the fixtures on the workflow's own runner (macos-26 arm64, CRAN's R from `r-lib/actions/setup-r`), since this Mac has no
     reference-BLAS R: add a workflow input (for example `upload_fixtures`, default false) that, after `bin/regenerate-fixtures.sh`, uploads
     `src/tests/reference` and `src/metafopy/datasets/data` as an artifact with `actions/upload-artifact` at its newest release tag, and skips
     the drift step. Push, run it with the input on, download the artifact with `gh run download`, and replace the committed fixtures with it.
  3. Rerun every test that reads a fixture (`bin/affected-tests.sh` on the fixture changes, or the test files of Tasks 4 to 10). For a failure,
     find its cause as Tasks 5 to 10 did; a tolerance or xfail already decided for those tasks may be adjusted to the new values only for the
     same cause, and any other new failure stops the task for the operator with the case and both values.
  4. Rerun the workflow without the input; it passes when the drift check passes (the hat-matrix and colour rules of the third subtask still
     apply only if those two differences appear).
  `src/audit/` and its pin are not changed here: the audit harness keeps running on the development Mac's R (filed in `TODO.md`).
- **Done (2026-12-01):** `R_blas` is recorded and `require_pin()` stops under Homebrew's OpenBLAS R; the workflow has an `upload_fixtures` input; the fixtures come from run 46742223089 (reference BLAS, `gsl` now installed and pinned for the escalc generator); three tests follow the new values for the Task 6 and 7 causes (saturated-model Hessian warning and Wld line in `el_probit_fe`, permuted fits dropped by R in `bd6_exact`); run 46755775821 without the input passed the drift check.
- Depends on Tasks 4 and 11

---

## Task 13: Dockerfile, full check and closing

**Status:** done
**Priority:** medium
**Complexity:** small
**Spec Reference:** Implementation 6, External dependencies

**Technical Goal:** The pinned image matches the pin, the whole branch passes, and the spec is marked implemented.

**Subtasks:**

- [x] Rebase `src/tests/r/Dockerfile` on `rocker/r-ver:4.6.2`, installing the pin with `src/audit/r/setup.R` and `src/tests/r/packages.txt`; update
      its header comment and the README's Docker commands to `bin/regenerate-fixtures.sh`
- [x] Check no xfail naming this task list remains: `grep -rn 'pinned oracle; fixed by tasks-1.md' src/tests` finds nothing
- [x] Run every test file that reads a fixture, as in Task 4, and the test files of every module Tasks 5 to 10 changed
- [x] Set the spec's `**Status:**` to `implemented`, and update its entry in `agents/specs/index.md`

**Acceptance Criteria:**

- [x] `docker build -t metafopy-r -f src/tests/r/Dockerfile .` succeeds, where Docker is available (otherwise say so in the commit; the build context is the repository root because the image copies `src/audit/`; the Docker daemon was not running on 2026-12-01, so the build was not run)

**Definition of Done:**

- [x] The task's commit passes its pre-commit hooks (never `--no-verify`)
- [x] `pre-commit run --all-files` passes
- [x] `pre-commit run auditme-all --hook-stage manual --all-files` passes
- [x] `mypy src/metafopy` passes
- [x] The test run above passes

**Notes:**

- Depends on Tasks 5 to 12
