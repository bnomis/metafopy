# TODO

Open work only, in implementation order, nearest first. Finished items move to
`DONE.md` unchanged. See the shared `todo-add` and `todo-review` skills for
the shape of an item.

## Record and check the BLAS in the audit's R pin

Found 2026-12-01 (agents/tasks/r-fixtures-under-the-pinned-oracle/tasks-1.md Task 12): the audit harness's pinned R on the development Mac
is Homebrew's R 4.6.2 linked to multithreaded OpenBLAS 0.3.34, and `src/audit/data/r-versions.json` does not record the BLAS, so an R
with another BLAS passes the pin check while giving different optimiser results and printouts. The test fixtures moved to R's reference
BLAS on that date. Decide whether the audit moves too, and record and check the BLAS in the pin either way.
