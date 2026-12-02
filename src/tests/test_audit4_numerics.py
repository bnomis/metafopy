"""Numerical agreement with R where the optimisers stop (tests/r/generate_audit4_numerics.R).

``rma_mv(struct='GEN')`` on a ridge of the likelihood, ``permutest()`` of a location-scale fit with permuted scale fits on the boundary, and the
scale standard errors of an identity-link location-scale fit at two Richardson depths.
"""

import collections.abc
import typing
import warnings

import correctness.formulas
import numpy
import pandas
import pytest
import refutil

import metafopy
import metafopy.datasets

any_permutest: collections.abc.Callable[..., typing.Any] = metafopy.permutest

REF: dict[str, typing.Any] = refutil.load_phase12('audit4_numerics')


def kon() -> pandas.DataFrame:
    return pandas.DataFrame(REF['gen']['kon'])


# auditme: accept[paired-sibling-helpers] each test module keeps its own fixture loader
def bcg() -> pandas.DataFrame:
    return metafopy.escalc('RR', ai='tpos', bi='tneg', ci='cpos', di='cneg', data=metafopy.datasets.load('dat.bcg'))


def gen_fit(**kwargs: typing.Any) -> metafopy.RMAMVResult:
    return metafopy.rma_mv('yi', 'vi', random='~ year | district', struct='GEN', data=kon(), **kwargs)


def test_gen_converges_to_the_end_of_the_ridge() -> None:
    """The fit reaches the ridge's end, where R started there stays (-30.98466), and is no lower than where R's default run stops, when it stops."""
    ref = REF['gen']
    res = gen_fit(mods='~ year')
    ll = res.fit_stats_for(True).as_tuple()[0]
    if ref['default_ll'] is not None:
        assert ll >= ref['default_ll']
    refutil.close([ll], [ref['hot_ll']], 'GEN logLik', rtol=1e-7)
    refutil.close(res.tau2, ref['hot_tau2'], 'GEN tau2', rtol=1e-5)
    refutil.close(res.beta, ref['hot_beta'], 'GEN beta', rtol=1e-5)
    assert res.rho is not None
    assert res.rho[0] == pytest.approx(-1.0, abs=1e-9)


def test_gen_without_moderators_converges() -> None:
    ref = REF['gen']
    ll = gen_fit().fit_stats_for(True).as_tuple()[0]
    if ref['nomods_default_ll'] is not None:
        assert ll >= ref['nomods_default_ll']
    assert ll == pytest.approx(ref['nomods_hot_ll'], abs=1e-3)


def test_gen_ml_converges() -> None:
    tau2 = gen_fit(method='ML').tau2
    assert tau2 is not None
    assert numpy.isfinite(tau2).all()


def test_permutest_ls_boundary_fits_match_r() -> None:
    """Permuted scale fits on the boundary stop where nlminb does (relative change below 1e-10), so undefined standard errors and p-values agree."""
    ref = REF['permutest']
    res = metafopy.rma_uni('yi', 'vi', mods='~ ablat', scale='~ alloc', data=bcg())
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        pt = any_permutest(res, iter=50, seed=1)
    refutil.close(pt.pval, ref['pval'], 'pval', rtol=1e-12)
    refutil.close([pt.QMp], [ref['QMp']], 'QMp', rtol=1e-12)
    # where a permuted scale fit runs to the boundary the stopping point depends on the platform's libm and BLAS (an optimiser stop along a flat
    # ridge, accepted by decision of the operator on 2026-11-04), so the number of permutations with a defined standard error, the denominator of
    # these p-values, differs by platform: 40 to 44 measured on the five environments of 2026-11-16 and 2026-11-17, 47 in R
    # (agents/specs/cross-platform-numerics/measurements.md)
    for name, got in (('pval_alpha', pt.pval_alpha), ('QSp', [pt.QSp])):
        for p in got:
            assert any(abs(p * d - round(p * d)) < 1e-9 for d in range(40, 48)), f'{name} {p} is not a count over 40 to 47 defined permutations'
    r_z = numpy.array([[numpy.nan if v is None else v for v in col] for col in ref['zval_alpha_perm'].values()]).T
    r_a = numpy.array([[numpy.nan if v is None else v for v in col] for col in ref['alpha_perm'].values()]).T
    z = pt.zval_alpha_perm.to_numpy()
    a = pt.alpha_perm.to_numpy()
    interior = (numpy.abs(r_a).max(axis=1) < 10) & ~numpy.isnan(r_z).any(axis=1) & ~numpy.isnan(z).any(axis=1)
    assert interior.sum() > 10
    refutil.close(a[interior].ravel(), r_a[interior].ravel().tolist(), 'alpha_perm (interior)', rtol=2e-4, atol=1e-6)
    refutil.close(z[interior].ravel(), r_z[interior].ravel().tolist(), 'zval_alpha_perm (interior)', rtol=2e-4, atol=1e-6)


def identity_fit(r: int | None) -> metafopy.RMALSResult:
    control = None if r is None else {'hessian_r': r}
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        res = metafopy.rma_uni('yi', 'vi', scale='~ ablat', link='identity', data=bcg(), control=control)
    assert isinstance(res, metafopy.RMALSResult)
    return res


def check_identity_alpha(res: metafopy.RMALSResult, ref: dict[str, typing.Any]) -> dict[str, typing.Any]:
    """The polished ``alpha`` is the reference maximum, which R's fixture (``constrOptim``) is not (docs/differences.md)."""
    exact = correctness.formulas.ls_reference_fit(res.yi, res.vi, res.X, res.Z, 'identity', res.method)
    numpy.testing.assert_allclose(res.alpha, numpy.ravel(exact['alpha']), rtol=1e-4, atol=1e-9, err_msg='alpha')
    assert not numpy.allclose(res.alpha, ref['alpha'], rtol=1e-3, atol=1e-9)
    return exact


def test_identity_link_scale_se_depth_4() -> None:
    """At depth 4 numDeriv's steps are still above rounding error: the standard errors agree with the analytic ones to 1e-5 and with R's to 1e-3."""
    ref = REF['identity']['r4']
    res = identity_fit(4)
    exact = check_identity_alpha(res, ref)
    numpy.testing.assert_allclose(res.se_alpha, numpy.sqrt(numpy.diag(exact['va'])), rtol=1e-5, err_msg='se_alpha (analytic)')
    refutil.close(res.se_alpha, ref['se_alpha'], 'se_alpha', rtol=1e-3)


def test_identity_link_scale_se_depth_8() -> None:
    """At depth 8 the steps for the coefficient -3.8e-5 are 3e-8 and the second differences are rounding error: R's and our noise differ (5e-4)."""
    ref = REF['identity']['r8']
    res = identity_fit(8)
    check_identity_alpha(res, ref)
    refutil.close(res.se_alpha, ref['se_alpha'], 'se_alpha', rtol=2e-3)
