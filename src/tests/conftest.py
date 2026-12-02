import collections.abc
import pathlib
import sys

# make src/tests/reference_data.py importable as a plain module
sys.path.insert(0, str(pathlib.Path(__file__).parent))

import matplotlib
import matplotlib.pyplot
import pinned_oracle_xfails
import pytest

import metafopy.effects.measures
import metafopy.printing

# draw plots without a display (and make the images of test_plots_image.py reproducible)
matplotlib.use('Agg')


def pytest_collection_modifyitems(items: list[pytest.Item]) -> None:
    """Mark the tests listed in ``pinned_oracle_xfails.py`` as expected failures, naming the task that fixes each."""
    for item in items:
        task = pinned_oracle_xfails.EXPECTED_FAILURES.get(item.nodeid.removeprefix('src/tests/'))
        if task is not None:
            item.add_marker(
                pytest.mark.xfail(strict=True, reason=f'fixtures regenerated under the pinned oracle; fixed by tasks-1.md Task {task}'),
            )


@pytest.fixture(autouse=True)
def wide_console() -> collections.abc.Iterator[None]:
    """The generators that print wide tables set ``width = 200``, so the printouts stored from them are compared at 200; a module whose generator
    does not sets 80 for its print tests. test_audit8_fields.py checks the wrapping at 80."""
    metafopy.printing.SETTINGS['width'] = 200
    yield
    metafopy.printing.SETTINGS['width'] = 80


@pytest.fixture(autouse=True)
def fresh_yi_checks() -> None:
    """Each test starts as a new R session: metafor warns once per session about an unusually large ``yi`` vector (``.chkyisize``), so a vector
    an earlier test warned about would keep a later test from seeing the warning."""
    metafopy.effects.measures.YICHECKS.clear()


@pytest.fixture(autouse=True)
def no_open_figures() -> collections.abc.Iterator[None]:
    """A test that counts the axes of the current figure must not see one an earlier test left open."""
    matplotlib.pyplot.close('all')
    yield
    matplotlib.pyplot.close('all')
