"""Tests for the mathematics.py module."""

import astropy.units as u
import numpy as np
import pytest
from numpy.typing import NDArray

from plasmapy.formulary import mathematics
from plasmapy.formulary.mathematics import rot_a_to_b

# TODO: Move the Fermi integral tests over to this file?  # noqa: FIX002


@pytest.mark.parametrize(
    ("a", "b", "correct"),
    [
        # Test one rotation
        (
            np.array([1, 0, 0]),
            np.array([0, 1, 0]),
            np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]]),
        ),
        # Test the special case where the two vectors are parallel
        (np.array([1, 0, 0]), np.array([1, 0, 0]), np.identity(3)),
        # Test the special case where the two vectors are anti-parallel
        (np.array([1, 0, 0]), np.array([-1, 0, 0]), -np.identity(3)),
    ],
)
def test_rot_a_to_b(a, b, correct) -> None:
    R = mathematics.rot_a_to_b(a, b)
    np.testing.assert_allclose(R, correct, atol=1e-6)


@pytest.mark.parametrize(
    ("a", "b", "_raises"),
    [
        # a is the wrong length
        (np.array([1, 0]), np.array([1, 0, 0]), ValueError),
        # b is the wrong length
        (np.array([1, 0, 0]), np.array([1, 0]), ValueError),
        # both are the wrong length
        (np.array([1, 0]), np.array([1, 0]), ValueError),
    ],
)
def test_rot_a_to_b_raises(a, b, _raises) -> None:
    with pytest.raises(_raises):
        mathematics.rot_a_to_b(a, b)


def rotation_angle_degrees(R: NDArray[np.floating]) -> float:
    """
    Compute rotation angle from a 3x3 rotation matrix.

    angle = arccos((trace(R) - 1) / 2)
    """
    trace = np.trace(R)
    cos_theta = (trace - 1.0) / 2.0

    cos_theta = np.clip(cos_theta, -1.0, 1.0)

    theta = np.arccos(cos_theta)
    return float(np.degrees(theta))


def test_rot_a_to_b_antiparallel_should_be_180_degrees() -> None:
    a = np.array([1.0, 2.0, 3.0], dtype=np.float32)
    b = -a

    R = rot_a_to_b(a, b)

    angle = rotation_angle_degrees(R)

    assert angle > 179.9, f"Rotation angle too small: {angle} degrees"


_x = np.array([-2.5, 0.5, 3.0])


@pytest.mark.parametrize(
    ("x", "j", "expected"),
    [
        # Use the analytic solutions F_0(x) = ln(1 + exp(x)) and
        # F_{-1}(x) = 1 / (1 + exp(-x)).
        (0.5, np.array([0, -1]), [np.log1p(np.exp(0.5)), 1 / (1 + np.exp(-0.5))]),
        (_x, 0, np.log1p(np.exp(_x))),
        (_x, np.array([0, 0, 0]), np.log1p(np.exp(_x))),
        (_x, np.array([[0], [-1]]), [np.log1p(np.exp(_x)), 1 / (1 + np.exp(-_x))]),
        (_x * u.dimensionless_unscaled, 0, np.log1p(np.exp(_x))),
        (100 * _x * u.percent, 0, np.log1p(np.exp(_x))),
        (
            0.5,
            [0, -1] * u.dimensionless_unscaled,
            [np.log1p(np.exp(0.5)), 1 / (1 + np.exp(-0.5))],
        ),
        (np.array(0.5), np.array(0), np.log1p(np.exp(0.5))),
    ],
)
def test_fermi_integral_arrays(x, j, expected) -> None:
    """Test ``Fermi_integral`` with arrays and dimensionless quantities."""
    result = mathematics.Fermi_integral(x, j)
    assert type(result) is np.ndarray
    assert result.shape == np.shape(expected)
    np.testing.assert_allclose(result, expected, rtol=1e-12)


def test_fermi_integral_scalar_quantity() -> None:
    """Test that a scalar quantity is treated as a number."""
    result = mathematics.Fermi_integral(50 * u.percent, 0)
    assert isinstance(result, complex)
    assert result == mathematics.Fermi_integral(0.5, 0)


@pytest.mark.parametrize(("x", "j"), [(2 * u.m, 0), (0, [1, 2] * u.s)])
def test_fermi_integral_invalid_units(x, j) -> None:
    """Test that quantities must be dimensionless."""
    with pytest.raises(u.UnitsError):
        mathematics.Fermi_integral(x, j)


@pytest.mark.parametrize(("x", "j"), [("wrong", 0), (0, "wrong")])
def test_fermi_integral_invalid_type(x, j) -> None:
    """Test that arguments must be numbers or arrays."""
    with pytest.raises(TypeError, match="Improper type"):
        mathematics.Fermi_integral(x, j)
