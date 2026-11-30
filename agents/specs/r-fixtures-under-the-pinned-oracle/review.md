# Review: R fixtures under the pinned oracle spec

**Review page:** https://claude.ai/artifact/1TZy2q915we6B2EfKmQWY8

## What is being reviewed and how

The spec `agents/specs/r-fixtures-under-the-pinned-oracle/spec.md` (proposed 2026-11-30) regenerates every test fixture under the audit's pinned R
library (R 4.6.2 for arm64, `src/audit/data/r-versions.json`), records that library in each fixture and refuses to write one under any other, brings
metafopy to the regenerated values, and makes the weekly R fixtures workflow regenerate and compare under the same pin. The direction (one oracle,
by spec) was chosen on 2026-11-30, after the weekly workflow was found to have failed on every run since 2026-10-19. No choice is left open: each
item below is a choice the spec makes, recommended for approval. Approve or flag each one; the task list waits until every item has an answer.

## Automatic checks

- Every template section present (Module location, API, Error handling, Implementation, Settings, External dependencies): pass.
- API has signatures (R helpers and a type-annotated test): pass.
- Every existing path named exists; new files are marked new: pass.
- Size under the ~200-line guide (`wc -l` on the spec): pass.
- No non-ASCII punctuation (`grep -P '[^\x00-\x7F]'`): pass.

## The items

1. **Refuse to write a fixture off the pin** (`require-pin`) - every generator calls `require_pin()` and `fixture_meta()`; each fixture records R,
   its platform, its multiply-add and every package version it used, and a test checks each against the pin. The versions rule asks for exactly
   this: today most fixtures record no R version at all.
2. **Drop `elapsed` from the fixtures** (`drop-elapsed`) - `generate_glmm.R` records run times, which differ on every run; no test reads them.
3. **One script regenerates everything** (`runner`) - `bin/regenerate-fixtures.sh`, used by the README and the workflow, so the workflow no longer
   runs only 10 of the generators.
4. **metafopy follows R's new values** (`follow-r`) - for each failure group (density curves, GLMM, location-scale, step-function selection,
   multivariate, escalc) the cause is traced before any code changes; where R's value is unreachable or R or a package is at fault, the work stops
   for your answer.
5. **Weekly job on arm64 Linux under the pin** (`ci-platform`) - `ubuntu-24.04-arm` (shown by the trial run to reproduce the pin's fused arithmetic),
   R at the pinned version, the generators' packages and their dependencies installed from the pin and cached.
6. **New metafor releases on the schedule** (`ci-metafor`) - a manual run installs the pinned metafor; the weekly run installs the newest CRAN
   release, which is what the workflow exists to watch.
7. **Every generator runs weekly** (`ci-all`) - about 13 minutes of R on the development Mac (2026-11-30), plus a cached library install.
8. **Comparison rules only for what remains** (`compare-rules`) - after regenerating, rerun the workflow; add an array-scaled absolute tolerance and
   a one-step colour tolerance only if the near-zero hat-matrix element and the colour step still differ, each with a test that a real change fails.
9. **Dockerfile on the pin** (`docker`) - `src/tests/r/Dockerfile` from `rocker/r-ver:4.6.2`, installing the pin with `setup.R` (it pins R 4.5.1
   today, which no fixture was made with).
10. **Work stays on the branch** (`branch`) - `fix/r-fixtures-tolerance`, keeping the tolerance check `9c442e9`; the trial commit `522fe2f` is
    replaced by the workflow change; nothing merges to `main` until the workflow passes there.

## Decisions

None open.

## Answers

2026-11-30, from the review page (saved 19:42 UTC): every item approved, no comments.

| Item | Answer |
|------|--------|
| 1. Refuse to write a fixture off the pin (`require-pin`) | approve |
| 2. Drop `elapsed` from the fixtures (`drop-elapsed`) | approve |
| 3. One script regenerates everything (`runner`) | approve |
| 4. metafopy follows R's new values (`follow-r`) | approve |
| 5. Weekly job on arm64 Linux under the pin (`ci-platform`) | approve |
| 6. New metafor releases on the schedule (`ci-metafor`) | approve |
| 7. Every generator runs weekly (`ci-all`) | approve |
| 8. Comparison rules only for what remains (`compare-rules`) | approve |
| 9. Dockerfile on the pin (`docker`) | approve |
| 10. Work stays on the branch (`branch`) | approve |
