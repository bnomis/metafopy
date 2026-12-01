"""Tests that fail on the fixtures regenerated under the pinned oracle, each with the task of ``agents/tasks/r-fixtures-under-the-pinned-oracle/tasks-1.md``
that fixes it. ``conftest.py`` marks each ``xfail(strict=True)``; the task deletes its entries, so a test that starts passing earlier fails the run."""

# test id relative to src/tests -> task number
EXPECTED_FAILURES: dict[str, int] = {
    'test_audit4_plots.py::test_vif_mv_table': 7,
    'test_emmeans.py::test_glmm_and_location_scale': 6,
    'test_escalc_parity.py::test_escalc_matches_metafor[tet_RTET]': 10,
    'test_fits.py::test_forest_matches_metafor[forest_glmm]': 6,
    'test_fits.py::test_radial_matches_metafor[glmm]': 6,
    'test_rma_glmm.py::test_fit[plo_mod]': 6,
    'test_rma_glmm.py::test_print_exact[fs_ml_mod_na]': 6,
    'test_rma_glmm.py::test_print_layout[el_fe_mod]': 6,
    'test_rma_mv.py::test_derived[sim_gen]': 9,
    'test_rma_mv.py::test_print[sim_gen]': 9,
    'test_stepcon.py::test_inference[hack_stepcon_a]': 8,
    'test_stepcon.py::test_inference[rau_stepcon_mods]': 8,
    'test_stepcon.py::test_print[hack_stepcon_a]': 8,
    'test_stepcon.py::test_print[rau_stepcon_mods]': 8,
}
