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

_LAZY_DEPENDENCIES = [
    "h5py",
    "lmfit",
    "matplotlib",
    "mpmath",
    "pandas",
    "requests",
    "scipy",
    "tqdm",
    "xarray",
]

_IMPORT_ALL_MODULES = """
import importlib, pkgutil, sys
import plasmapy

for module in pkgutil.walk_packages(plasmapy.__path__, "plasmapy."):
    if not module.name.startswith("plasmapy._"):
        importlib.import_module(module.name)
"""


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


@pytest.mark.skipif(
    sys.version_info < (3, 15),
    reason="__lazy_modules__ requires Python 3.15 or newer",
)
def test_importing_modules_does_not_import_heavy_dependencies() -> None:
    """
    Test that importing every module in PlasmaPy defers importing
    dependencies that are slow to import.

    If this test fails, add the dependency to ``__lazy_modules__`` in the
    module that imports it, and avoid using it when that module is
    imported.
    """
    code = f"""
{_IMPORT_ALL_MODULES}
print([name for name in {_LAZY_DEPENDENCIES} if name in sys.modules])
"""
    assert _run_in_new_process(code) == "[]"


@pytest.mark.skipif(
    sys.version_info < (3, 15),
    reason="__lazy_modules__ requires Python 3.15 or newer",
)
def test_creating_particle_does_not_load_ionization_energies() -> None:
    """Test that ionization energy data are loaded only when needed."""
    code = """
import sys
from plasmapy.particles import Particle

name = "plasmapy.particles._ionization_energy"
iron = Particle("Fe 5+")
before = name in sys.modules
iron.ionization_energy
print(before, name in sys.modules)
"""
    assert _run_in_new_process(code) == "False True"


def test_importing_modules_does_not_use_network() -> None:
    """Test that importing every module in PlasmaPy makes no network requests."""
    code = f"""
import socket

def getaddrinfo(*args, **kwargs):
    raise RuntimeError("attempted to use the network during import")

socket.getaddrinfo = getaddrinfo
{_IMPORT_ALL_MODULES}"""
    _run_in_new_process(code)
