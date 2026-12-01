"""Tests that fail on the fixtures regenerated under the pinned oracle, each with the task of ``agents/tasks/r-fixtures-under-the-pinned-oracle/tasks-1.md``
that fixes it. ``conftest.py`` marks each ``xfail(strict=True)``; the task deletes its entries, so a test that starts passing earlier fails the run."""

# test id relative to src/tests -> task number
EXPECTED_FAILURES: dict[str, int] = {
    'test_audit4_plots.py::test_vif_mv_table': 7,
}
