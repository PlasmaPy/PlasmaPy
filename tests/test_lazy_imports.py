"""Tests that imports are deferred on versions of Python that support it."""

import subprocess
import sys

import pytest

import plasmapy

_SUBPACKAGES = [
    "analysis",
    "diagnostics",
    "dispersion",
    "formulary",
    "particles",
    "plasma",
    "simulation",
    "utils",
]


def _run_in_new_process(code: str) -> str:
    """Run ``code`` in a new Python process and return what it prints."""
    result = subprocess.run(  # noqa: S603
        [sys.executable, "-c", code],
        capture_output=True,
        check=False,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    return result.stdout.strip()


def test_all_subpackages_are_tested() -> None:
    assert set(_SUBPACKAGES) == set(plasmapy.__all__) - {
        "__citation__",
        "__version__",
        "online_help",
    }


@pytest.mark.skipif(
    sys.version_info < (3, 15),
    reason="__lazy_modules__ requires Python 3.15 or newer",
)
def test_importing_plasmapy_does_not_import_subpackages() -> None:
    """Test that ``import plasmapy`` defers importing each subpackage."""
    code = (
        "import sys, plasmapy; "
        f"print([name for name in {_SUBPACKAGES} "
        "if f'plasmapy.{name}' in sys.modules])"
    )
    assert _run_in_new_process(code) == "[]"


@pytest.mark.parametrize("subpackage", _SUBPACKAGES)
def test_subpackage_as_attribute(subpackage: str) -> None:
    """
    Test that each subpackage is available after ``import plasmapy``,
    when it is the first subpackage to be used.
    """
    code = f"import plasmapy; print(plasmapy.{subpackage}.__name__)"
    assert _run_in_new_process(code) == f"plasmapy.{subpackage}"
