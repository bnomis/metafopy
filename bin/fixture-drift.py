#!/usr/bin/env python3
"""Compare regenerated R fixtures with the committed ones, value by value.

The R scripts in `src/tests/r/` write numbers to 15 significant digits. The same metafor release gives slightly different numbers on another platform,
BLAS build or R version (iterative fits converge a little differently), so an exact `git diff` of the fixtures reports drift on every machine but the
one that generated them. This check reads each changed JSON file and its `HEAD` version, and fails only when the structure or a string differs, or a
number differs by more than the tolerance the tests compare against the fixtures with (`src/tests/refutil.py`): drift below it cannot change a test
result. Any other changed file fails as an exact difference.

The R version (`meta.R`), the platform (`meta.R_platform`) and the list of unpinned packages (`meta.unpinned`) a file records are provenance, not
results, and are not compared (CI regenerates on Linux, and the weekly run records an unpinned metafor); the metafor and metadat versions are.

It uses the standard library only, so it runs where only R is installed: `python3 bin/fixture-drift.py src/tests/reference src/metafopy/datasets/data`.
"""

import argparse
import json
import math
import pathlib
import subprocess
import sys
import typing

# the tolerances src/tests/refutil.py compares metafopy's results with the fixtures at
RTOL = 1e-8
ATOL = 1e-12

# keys, from the top of a fixture file, that record provenance rather than results
IGNORED = frozenset({'meta.R', 'meta.R_platform', 'meta.unpinned'})


def changed_files(paths: list[str]) -> list[str]:
    out = subprocess.run(['git', 'diff', '--name-only', 'HEAD', '--', *paths], check=True, capture_output=True, text=True).stdout
    return [line for line in out.splitlines() if line]


def committed(path: str) -> str:
    return subprocess.run(['git', 'show', f'HEAD:{path}'], check=True, capture_output=True, text=True).stdout


def is_number(value: typing.Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


class Comparison:
    def __init__(self, rtol: float, atol: float) -> None:
        self.rtol = rtol
        self.atol = atol
        self.problems: list[str] = []
        self.worst = 0.0
        self.worst_where = ''

    def number(self, old: float, new: float, where: str) -> None:
        if math.isnan(old) and math.isnan(new):
            return
        diff = abs(new - old)
        if diff > self.atol + self.rtol * abs(old):
            self.problems.append(f'{where}: {old!r} -> {new!r}')
        elif diff > self.atol and diff / max(abs(old), abs(new)) > self.worst:
            self.worst, self.worst_where = diff / max(abs(old), abs(new)), where

    def walk(self, old: typing.Any, new: typing.Any, file: str, key: str = '') -> None:
        where = f'{file}:{key}'
        if key in IGNORED:
            return
        if is_number(old) and is_number(new):
            self.number(float(old), float(new), where)
        elif isinstance(old, dict) and isinstance(new, dict):
            prefix = f'{key}.' if key else ''
            removed = {name for name in old.keys() - new.keys() if f'{prefix}{name}' not in IGNORED}
            added = {name for name in new.keys() - old.keys() if f'{prefix}{name}' not in IGNORED}
            if removed or added:
                self.problems.append(f'{where}: keys differ: removed {sorted(removed)}, added {sorted(added)}')
                return
            for name in old.keys() & new.keys():
                self.walk(old[name], new[name], file, f'{prefix}{name}')
        elif isinstance(old, list) and isinstance(new, list):
            if len(old) != len(new):
                self.problems.append(f'{where}: length {len(old)} -> {len(new)}')
                return
            for i, (a, b) in enumerate(zip(old, new, strict=True)):
                self.walk(a, b, file, f'{key}[{i}]')
        elif old != new:
            self.problems.append(f'{where}: {old!r} -> {new!r}')


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog='fixture-drift',
        description='Compare regenerated R fixtures with the committed ones, value by value.',
    )
    parser.add_argument(
        'paths',
        nargs='+',
        help='directories or files to compare with HEAD',
    )
    parser.add_argument(
        '--rtol',
        type=float,
        default=RTOL,
        help='relative tolerance for numbers (default: %(default)s)',
    )
    parser.add_argument(
        '--atol',
        type=float,
        default=ATOL,
        help='absolute tolerance for numbers (default: %(default)s)',
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    comparison = Comparison(args.rtol, args.atol)
    files = changed_files(args.paths)
    for path in files:
        if not pathlib.Path(path).exists():
            comparison.problems.append(f'{path}: deleted')
        elif path.endswith('.json'):
            comparison.walk(json.loads(committed(path)), json.loads(pathlib.Path(path).read_text()), path)
        else:
            comparison.problems.append(f'{path}: changed (not JSON, so compared exactly)')

    print(f'{len(files)} changed file(s); largest relative change within tolerance: {comparison.worst:.3g} at {comparison.worst_where or "-"}')
    for problem in comparison.problems:
        print(problem)
    if comparison.problems:
        print(f'drift beyond rtol={args.rtol} atol={args.atol}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
