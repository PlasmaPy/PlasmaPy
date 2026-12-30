"""Tests of the names collected in the ``__init__.py`` files of the formulary."""

import importlib
import pkgutil

import pytest


@pytest.mark.parametrize(
    "package_name", ["plasmapy.formulary", "plasmapy.formulary.collisions"]
)
def test_lite_funcs_includes_lite_functions_from_submodules(package_name: str) -> None:
    """
    Test that ``__lite_funcs__`` of a package contains the lite-functions
    listed in each of its submodules.
    """
    package = importlib.import_module(package_name)
    submodules = [
        importlib.import_module(module.name)
        for module in pkgutil.walk_packages(package.__path__, f"{package_name}.")
    ]
    expected = {
        name
        for submodule in submodules
        for name in getattr(submodule, "__lite_funcs__", [])
    }

    assert "Bethe_stopping_lite" in expected
    assert sorted(package.__lite_funcs__) == sorted(expected)
    assert expected <= set(package.__all__)
