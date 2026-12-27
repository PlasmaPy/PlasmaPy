"""Compare plasmapy.formulary results against PlasmaFormulary.jl."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

from cases import CASES, KNOWN_DIFFERENCES


@pytest.mark.parametrize("case", CASES, ids=[case.name for case in CASES])
def test_formulary_matches_plasmaformulary_jl(case, julia_results: dict[str, float]) -> None:
    """A PlasmaPy formulary result should match the corresponding Julia result."""
    assert case.name in julia_results, f"Missing Julia result for {case.name}"

    plasmapy_value = case.plasmapy()
    plasmapy_number = float(plasmapy_value.si.value)
    julia_number = float(julia_results[case.name])

    if not np.isfinite(plasmapy_number) or not np.isfinite(julia_number):
        assert np.isclose(
            plasmapy_number,
            julia_number,
            rtol=case.rtol,
            atol=case.atol,
            equal_nan=True,
        )
        return

    np.testing.assert_allclose(
        plasmapy_number,
        julia_number,
        rtol=case.rtol,
        atol=case.atol,
        err_msg=(
            f"{case.name} ({case.category})\n"
            f"  plasmapy: {plasmapy_value} (si={plasmapy_number})\n"
            f"  julia:    {julia_number} (SI base, upreferred)\n"
            f"  note:     {case.note or '(none)'}"
        ),
    )


def test_known_differences_are_documented() -> None:
    """Known definitional differences should be recorded for maintainers."""
    assert KNOWN_DIFFERENCES
    for item in KNOWN_DIFFERENCES:
        assert item["name"]
        assert item["summary"]
