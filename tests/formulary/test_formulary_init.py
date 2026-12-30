"""Tests of the names imported into `plasmapy.formulary` from its submodules."""

import importlib
import pkgutil
from types import ModuleType

import pytest

import plasmapy.formulary
import plasmapy.formulary.collisions


def _get_submodules(package: ModuleType) -> list[ModuleType]:
    """Import the modules and subpackages directly inside ``package``."""
    return [
        importlib.import_module(f"{package.__name__}.{module.name}")
        for module in pkgutil.iter_modules(package.__path__)
    ]


@pytest.mark.parametrize("package", [plasmapy.formulary, plasmapy.formulary.collisions])
def test_all_matches_submodules(package: ModuleType) -> None:
    """
    Test that ``__all__`` contains each public name in the submodules.

    If this test fails, update the imports and ``__all__`` in the
    ``__init__.py`` file of the package.
    """
    # Use a set because quantum_theta is in __all__ of two submodules.
    expected = {name for module in _get_submodules(package) for name in module.__all__}
    assert sorted(package.__all__) == sorted(expected)


@pytest.mark.parametrize("package", [plasmapy.formulary, plasmapy.formulary.collisions])
def test_names_are_same_objects_as_in_submodules(package: ModuleType) -> None:
    """
    Test that each name refers to the object in its submodule, which
    would fail if submodules used the same name for different objects.
    """
    for module in _get_submodules(package):
        for name in module.__all__:
            assert getattr(package, name) is getattr(module, name)


def test_aliases_match_submodules() -> None:
    """
    Test that ``__aliases__`` contains each alias in the submodules.

    If this test fails, update ``__aliases__`` in
    :file:`src/plasmapy/formulary/__init__.py`.
    """
    expected = [
        alias
        for module in _get_submodules(plasmapy.formulary)
        for alias in getattr(module, "__aliases__", [])
    ]
    assert sorted(plasmapy.formulary.__aliases__) == sorted(expected)


@pytest.mark.parametrize("package", [plasmapy.formulary, plasmapy.formulary.collisions])
def test_lite_funcs_match_submodules(package: ModuleType) -> None:
    """Test that ``__lite_funcs__`` contains each lite-function in the submodules."""
    expected = [
        lite_func
        for module in _get_submodules(package)
        for lite_func in getattr(module, "__lite_funcs__", [])
    ]
    assert sorted(package.__lite_funcs__) == sorted(expected)
