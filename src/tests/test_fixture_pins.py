"""Every R fixture was written under the library pinned in ``src/audit/data/r-versions.json``."""

import json
import pathlib
import re
import typing

import pytest

REFERENCE_DIR = pathlib.Path(__file__).parent / 'reference'
PIN = json.loads((pathlib.Path(__file__).resolve().parents[1] / 'audit' / 'data' / 'r-versions.json').read_text(encoding='utf-8'))

# what every fixture's `meta` records, and must equal in the pin
ALWAYS = ('R', 'R_fma')
# the BLAS every fixture's `meta` records as `R_blas` must start with
REFERENCE_BLAS = 'libRblas'
# recorded only where the generator loads the package
WHEN_RECORDED = ('metadat', 'metafor')

FIXTURES = sorted(REFERENCE_DIR.rglob('*.json'))


def meta_of(path: pathlib.Path) -> dict[str, typing.Any] | None:
    data = json.loads(path.read_text(encoding='utf-8'))
    if isinstance(data, dict) and isinstance(data.get('meta'), dict):
        return typing.cast(dict[str, typing.Any], data['meta'])
    return None


def differences(meta: dict[str, typing.Any]) -> list[str]:
    names = [*ALWAYS, *(name for name in WHEN_RECORDED if name in meta)]
    problems = [f'{name} {meta.get(name)!r}, pin {PIN[name]!r}' for name in names if meta.get(name) != PIN[name]]
    blas = meta.get('R_blas')
    if not (isinstance(blas, str) and blas.startswith(REFERENCE_BLAS)):
        problems.append(f"R_blas {blas!r}, the oracle uses R's reference BLAS ({REFERENCE_BLAS})")
    return problems


@pytest.mark.parametrize('path', FIXTURES, ids=lambda path: str(path.relative_to(REFERENCE_DIR)))
def test_every_fixture_was_written_under_the_pin(path: pathlib.Path) -> None:
    meta = meta_of(path)
    assert meta is not None, f'{path} records no meta; regenerate it with bin/regenerate-fixtures.sh'
    problems = differences(meta)
    assert not problems, f'{path} was written under a different library ({"; ".join(problems)}); regenerate it with bin/regenerate-fixtures.sh'


def test_a_fixture_under_another_version_is_reported() -> None:
    base = {'R': PIN['R'], 'R_fma': PIN['R_fma'], 'R_blas': 'libRblas.dylib'}
    assert differences({**base, 'metafor': PIN['metafor'], 'metadat': PIN['metadat']}) == []
    assert differences({**base, 'R': '4.3.3', 'metafor': PIN['metafor']}) == [f"R '4.3.3', pin {PIN['R']!r}"]
    assert differences({**base, 'metafor': '5.2.1'}) == [f"metafor '5.2.1', pin {PIN['metafor']!r}"]
    assert differences({'R': PIN['R'], 'R_blas': 'libRblas.so'}) == [f'R_fma None, pin {PIN["R_fma"]!r}']
    assert len(differences({**base, 'R_blas': 'libopenblasp-r0.3.34.dylib'})) == 1
    assert len(differences({'R': PIN['R'], 'R_fma': PIN['R_fma']})) == 1


def test_packages_file_holds_every_package_a_generator_requires() -> None:
    root = pathlib.Path(__file__).parent / 'r'
    listed = set((root / 'packages.txt').read_text(encoding='utf-8').split())
    required: set[str] = set()
    for script in root.glob('*.R'):
        if script.name == 'common.R':
            continue
        for call in re.findall(r'require_pin\(c\(([^)]*)\)\)', script.read_text(encoding='utf-8')):
            required.update(re.findall(r'"([^"]+)"', call))
    assert required, 'no generator calls require_pin()'
    assert required <= listed, f'src/tests/r/packages.txt lacks {sorted(required - listed)}'
    assert listed <= required, f'src/tests/r/packages.txt lists packages no generator requires: {sorted(listed - required)}'
