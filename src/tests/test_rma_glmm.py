"""rma_glmm (UM.FS, UM.RS, CM.AL, CM.EL, PLO, IRLN) checked against R metafor 5.2-1 (fixtures from ``r/generate_glmm.R``).

The generalized linear models behind the fixed-effects and the incidence rate ratio fits are reproduced to
machine precision. The mixed models are fitted by R with ``lme4::glmer()``, which stops at a loose
optimiser tolerance and takes its standard errors from a finite-difference Hessian, and the exact conditional
likelihood is evaluated by R with ``BiasedUrn`` to a precision of 1e-10 that ``numDeriv`` amplifies, so those
results agree to the tolerances in ``TOLERANCE`` (fitted at the optimum, metafopy's objective is the same or
better, see ``test_collins_objective``).

For the ``CM.EL`` fits metafopy reports the analytic information of the exact likelihood where R uses ``numDeriv``
with ``r = 16``, so the standard errors and the Wald test of residual heterogeneity differ from R's (see the
``docs/differences.md`` section "rma_glmm with CM.EL: standard errors and QE_Wld").
"""

import json
import math
import pathlib
import re
import typing
import warnings

import glmm_cases
import numpy
import pytest
import refutil

import metafopy
import metafopy.errors

REF: dict[str, typing.Any] = json.loads((pathlib.Path(__file__).parent / 'reference' / 'phase3' / 'glmm.json').read_text(encoding='utf-8'))

EXACT = 1e-6
OPTIM = 5e-4
LOOSE = 5e-2
VERY_LOOSE = 1.5e-1

# auditme: accept[non-alphabetical-dict-keys] the order follows metafor's documented option order or the R fixture generator
TOLERANCE: dict[str, float] = {
    'fs_ml': OPTIM,
    'fs_ml_coding1': OPTIM,
    'fs_ml_t': OPTIM,
    'fs_collins': VERY_LOOSE,
    'fs_nw': 5e-3,
    'fs_subset': OPTIM,
    'rs_ml': LOOSE,
    'rs_ml_cor': LOOSE,
    'rs_fe': OPTIM,
    'rs_ml_mod': LOOSE,
    'rs_collins': LOOSE,
    'al_ml': OPTIM,
    'al_ml_mod': OPTIM,
    'al_collins': OPTIM,
    'al_nw': OPTIM,
    'el_ml': LOOSE,
    'el_fe': LOOSE,
    'el_fe_mod': LOOSE,
    'el_collins': LOOSE,
    'el_nw': LOOSE,
    'irr_rs': LOOSE,
    'plo': OPTIM,
    # lme4 2.1-0's optimiser stops early: ci_lb differs by 9.2e-4 relative (measured 2026-12-01, decided at the operator's request "unblock task 6")
    'plo_mod': 2e-3,
    'irln': OPTIM,
    'irln_mod': OPTIM,
}
# the Wald test for heterogeneity of the exact conditional model is dominated by finite-difference noise in R
# auditme: accept[non-alphabetical-literal] the order follows metafor's documented option order
NOISY_QE_WLD = frozenset({'el_ml', 'el_fe', 'el_fe_mod', 'el_collins', 'el_nw'})
# the exact-likelihood standard errors (and with them Wald-type statistics) of R carry finite-difference noise
SCALAR_FIELDS = (
    ('tau2', 'tau2'),
    ('sigma2', 'sigma2'),
    # auditme: accept[literal-duplication] option and column lists repeat as metafor repeats them
    ('I2', 'I2'),
    # auditme: accept[literal-duplication] option and column lists repeat as metafor repeats them
    ('H2', 'H2'),
    ('QE_Wld', 'QE_Wld'),
    ('QE_LRT', 'QE_LRT'),
    ('QM', 'QM'),
    ('se_tau2', 'se_tau2'),
)


def close(actual: typing.Any, expected: typing.Any, what: str, rtol: float) -> None:
    """Relative differences scaled by ``max(|expected|, 1e-3)``; NaN must match NaN."""
    exp = numpy.atleast_1d(numpy.array([numpy.nan if v is None else v for v in refutil.as_list(expected)], dtype=float))
    act = numpy.atleast_1d(numpy.asarray(actual, dtype=float))
    assert act.shape == exp.shape, what
    assert numpy.array_equal(numpy.isnan(act), numpy.isnan(exp)), f'{what}: {act} vs {exp}'
    mask = ~numpy.isnan(exp)
    scale = numpy.maximum(numpy.abs(exp[mask]), 1e-3)
    worst = float(numpy.max(numpy.abs(act[mask] - exp[mask]) / scale, initial=0.0))
    assert worst <= rtol, f'{what}: relative difference {worst:.2e} > {rtol:.0e}\n{act}\n{exp}'


# auditme: accept[paired-sibling-helpers] each test module keeps its own fixture loader
def mask_numbers(text: str) -> str:
    return re.sub(r' +', ' ', re.sub(r'-?\d+\.\d+|<\.\d+|\d+', '#', refutil.r_print(text)))


def mask_residual_wald(text: str) -> str:
    """Hide the value and p-value of the residual-heterogeneity Wald test, whose value is a recorded difference for CM.EL.

    Under lme4 2.1-0 R can fail to invert the saturated model's numerical Hessian and print ``NA`` there, where metafopy's analytic Hessian gives a
    finite value. See the ``docs/differences.md`` section "rma_glmm with CM.EL: standard errors and QE_Wld".
    """
    return re.sub(r'^(Wld\(df = \d+\)) = .*$', r'\1 = #', text, flags=re.MULTILINE)


def fit(name: str) -> metafopy.GLMMResult:
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return glmm_cases.CASES[name]()


@pytest.mark.parametrize('name', list(glmm_cases.CASES))
def test_fit(name: str) -> None:
    ref = REF[name]
    res = fit(name)
    tol = TOLERANCE.get(name, EXACT)
    close(res.beta, ref['beta'], 'beta', tol)
    close(res.se, ref['se'], 'se', tol)
    close(res.vb.ravel('F'), ref['vb'], 'vb', 2 * tol)
    close(res.zval, ref['zval'], 'zval', tol)
    close(res.ci_lb, ref['ci_lb'], 'ci_lb', tol)
    close(res.ci_ub, ref['ci_ub'], 'ci_ub', tol)
    for key, attr in SCALAR_FIELDS:
        if key == 'QE_Wld' and name in NOISY_QE_WLD:
            assert math.isfinite(res.QE_Wld)
            assert res.QE_Wld > 0
            continue
        close(getattr(res, attr), ref[key], key, tol)
    close(res.fit_stats_ml.as_tuple(), ref['fit_ml'], 'fit ML', tol)
    assert (res.k, res.k_f, res.k_yi, res.k_all, res.p, res.parms) == (ref['k'], ref['k_f'], ref['k_yi'], ref['k_all'], ref['p'], ref['parms'])
    assert (res.method, res.model, res.QE_df) == (ref['method'], ref['model'], ref['QE_df'])
    close(res.yi, ref['yi'], 'yi', EXACT)
    close(res.vi, ref['vi'], 'vi', EXACT)
    close(res.X.ravel('F'), ref['X'], 'X', EXACT)


BOUNDARY_TAU2 = 1e-10


def accept_boundary_tau(text: str, ref_tau2: float) -> str:
    """R's ``tau2`` at the boundary is a tiny positive number (1.78e-18 under lme4 2.1-0) that prints ``tau 0.0000``; metafopy's is exactly 0.

    Rewrite the ``tau`` line to ``0`` when R's ``tau2`` is below ``BOUNDARY_TAU2`` (decided 2026-12-01 at the operator's request "unblock task 6";
    see ``docs/differences.md``, "Optimiser stop points").
    """
    if ref_tau2 >= BOUNDARY_TAU2:
        return text
    return re.sub(r'^(tau \(square root of estimated tau\^2 value\): +)0\.0000$', r'\g<1>0', text, flags=re.MULTILINE)


@pytest.mark.parametrize('name', [n for n in glmm_cases.CASES if TOLERANCE.get(n, EXACT) == EXACT])
def test_print_exact(name: str) -> None:
    ref = REF[name]
    res = fit(name)
    expected = accept_boundary_tau(ref['print'], ref['tau2'])
    expected_fit = accept_boundary_tau(ref['print_showfit'], ref['tau2'])
    assert refutil.same_print(str(res), expected), f'\n{res}\n{expected}'
    assert refutil.same_print(res.summary(showfit=True), expected_fit), f'\n{res.summary(showfit=True)}\n{expected_fit}'


@pytest.mark.parametrize('name', [n for n in glmm_cases.CASES if TOLERANCE.get(n, EXACT) != EXACT])
def test_print_layout(name: str) -> None:
    """Where the numbers carry optimiser noise, the printed layout (titles, labels, rows) must still be R's."""
    ref = REF[name]
    res = fit(name)
    mask = (lambda text: mask_numbers(mask_residual_wald(text))) if name in NOISY_QE_WLD else mask_numbers
    assert mask(str(res)) == mask(ref['print'])
    assert mask(res.summary(showfit=True)) == mask(ref['print_showfit'])


@pytest.mark.parametrize('name', ['fs_ml', 'al_ml', 'plo'])
def test_accessors(name: str) -> None:
    res = fit(name)
    ref = REF[name]
    assert list(res.coef().index) == list(res.coef_names)
    close(res.coef().to_numpy(), ref['beta'], 'coef', OPTIM)
    assert res.vcov().shape == (res.p, res.p)
    stats = res.fitstats()
    assert list(stats.index) == ['logLik', 'deviance', 'AIC', 'BIC', 'AICc']
    close(stats.to_numpy(), ref['fit_ml'], 'fitstats', OPTIM)
    assert res.logLik() == stats['logLik']
    assert res.AIC() == stats['AIC']
    assert res.BIC() == stats['BIC']
    assert res.AICc() == stats['AICc']
    assert res.deviance() == stats['deviance']


def test_errors() -> None:
    bcg = glmm_cases.bcg()
    cells: dict[str, typing.Any] = dict(ai='tpos', bi='tneg', ci='cpos', di='cneg', data=bcg)
    errors = REF['errors']
    with pytest.raises(metafopy.errors.InputError, match=re.escape(errors['no_measure'])):
        metafopy.rma_glmm(**cells)
    options: tuple[tuple[str, dict[str, typing.Any]], ...] = (
        ('bad_model', {'model': 'XX'}),
        ('bad_method', {'method': 'REML'}),
        ('bad_coding', {'coding': 2}),
        ('bad_measure', {'measure': 'SMD'}),
    )
    for key, kwargs in options:
        with pytest.raises(metafopy.errors.InputError, match=re.escape(errors[key])):
            metafopy.rma_glmm(**{**cells, 'measure': 'OR', **kwargs})


def test_um_rs_warns_about_nagq() -> None:
    with pytest.warns(UserWarning, match='nAGQ'):
        glmm_cases.CASES['rs_ml']()


def test_title_and_heterogeneity_lines_are_the_printed_blocks() -> None:
    res = fit('rs_ml')
    title = res.title_lines(4, True)
    assert title[1] == 'Random-Effects Model (k = 13; tau^2 estimator: ML)'
    assert title[2] == 'Model Type: Unconditional Model with Random Study Effects'
    assert title[4].splitlines()[0].split() == ['logLik', 'deviance', 'AIC', 'BIC', 'AICc']
    assert len(res.title_lines(4, False)) == len(title) - 2
    lines = res.heterogeneity_lines(4)
    assert lines[0] == 'tau^2 (estimated amount of total heterogeneity): 0.3199'
    assert 'I^2 (total heterogeneity / total variability):   91.67%' in lines
    assert '\n'.join(lines) in str(res)


def test_render_is_str_without_the_fit_statistics() -> None:
    res = fit('rs_ml')
    assert res.render(res.digits, False) == str(res)
    assert res.render(res.digits, True) == res.summary()
    assert 'logLik' in res.render(res.digits, True)
    assert 'logLik' not in res.render(res.digits, False)
