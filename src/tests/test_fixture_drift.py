"""Tests of ``bin/fixture-drift.py``, the tolerance check the R fixtures workflow runs after regenerating the fixtures."""

import importlib.util
import pathlib
import sys
import types
import typing

import pytest

SCRIPT_PATH = pathlib.Path(__file__).resolve().parents[2] / 'bin' / 'fixture-drift.py'


def load_script() -> types.ModuleType:
    spec = importlib.util.spec_from_file_location('fixture_drift', SCRIPT_PATH)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


drift = load_script()
OLD: dict[str, typing.Any] = {
    'fits': [{'beta': [0.5, -8.77439917776929], 'method': 'REML', 'pval': 0.0}],
    'meta': {'R': 'R version 4.3.3 (2024-02-29)', 'metafor': '5.2.1'},
}


def compare(new: typing.Any) -> list[str]:
    comparison = drift.Comparison(drift.RTOL, drift.ATOL)
    comparison.walk(OLD, new, 'case.json')
    return typing.cast(list[str], comparison.problems)


def test_identical_fixture_has_no_drift() -> None:
    assert compare(OLD) == []


def test_platform_noise_and_r_version_are_not_drift() -> None:
    """Last-digit noise, convergence differences below the tests' tolerance, a subnormal p-value and the recorded R version all pass."""
    new = {
        'fits': [{'beta': [0.5000000000000001, -8.77439917947652], 'method': 'REML', 'pval': 4.644e-321}],
        'meta': {'R': 'R version 4.6.2 (2026-10-29)', 'metafor': '5.2.1'},
    }
    assert compare(new) == []


def test_platform_and_unpinned_records_are_not_drift() -> None:
    new = {
        'fits': OLD['fits'],
        'meta': {'R': OLD['meta']['R'], 'R_platform': 'aarch64-unknown-linux-gnu', 'unpinned': {'metafor': '5.2.1'}, 'metafor': '5.2.1'},
    }
    assert compare(new) == []


@pytest.mark.parametrize(
    ('new', 'expected'),
    [
        ({'fits': OLD['fits'], 'meta': {'R': 'x', 'metafor': '5.3.0'}}, 'case.json:meta.metafor'),
        ({'fits': [{'beta': [0.5, -8.7744], 'method': 'REML', 'pval': 0.0}], 'meta': OLD['meta']}, 'case.json:fits[0].beta[1]'),
        ({'fits': [{'beta': [0.5], 'method': 'REML', 'pval': 0.0}], 'meta': OLD['meta']}, 'case.json:fits[0].beta: length 2 -> 1'),
        ({'fits': [{'beta': [0.5, -8.77439917776929], 'method': 'REML'}], 'meta': OLD['meta']}, "removed ['pval']"),
        ({'fits': [{'beta': [0.5, -8.77439917776929], 'method': 'REML', 'pval': 1e-9}], 'meta': OLD['meta']}, 'case.json:fits[0].pval'),
    ],
)
def test_real_drift_is_reported(new: typing.Any, expected: str) -> None:
    problems = compare(new)
    assert len(problems) == 1
    assert expected in problems[0]
