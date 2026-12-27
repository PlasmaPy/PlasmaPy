"""Pytest configuration for PlasmaFormulary.jl comparison tests."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from cases import CASES
from julia_runner import (
    JuliaComparisonError,
    evaluate_cases,
    find_julia,
)


@pytest.fixture(scope="session")
def julia_results() -> dict[str, float]:
    """Evaluate all Julia comparison cases once per test session."""
    try:
        julia = find_julia()
    except JuliaComparisonError as err:
        pytest.skip(str(err))

    case_map = {case.name: case.julia_expr for case in CASES}
    try:
        return evaluate_cases(case_map, julia=julia)
    except JuliaComparisonError as err:
        pytest.fail(str(err))
