import astropy.constants as const
import astropy.units as u
import numpy as np
import pytest
from astropy.tests.helper import assert_quantity_allclose

from plasmapy.formulary.magnetostatics import (
    CircularWire,
    FiniteStraightWire,
    GeneralWire,
    InfiniteStraightWire,
    MagneticDipole,
)

mu0_4pi = const.mu0 / 4 / np.pi


class Test_MagneticDipole:
    def setup_method(self) -> None:
        self.moment = np.array([0, 0, 1]) * u.A * u.m * u.m
        self.p0 = np.array([0, 0, 0]) * u.m

    def test_value1(self) -> None:
        """Test a known solution"""
        p = np.array([1, 0, 0])
        B1 = MagneticDipole(self.moment, self.p0).magnetic_field(p)
        B1_expected = np.array([0, 0, -1]) * 1e-7 * u.T
        assert np.all(np.isclose(B1.value, B1_expected.value))
        assert B1.unit == u.T

    def test_value2(self) -> None:
        """Test a known solution"""
        p = np.array([0, 0, 1])
        B2 = MagneticDipole(self.moment, self.p0).magnetic_field(p)
        B2_expected = np.array([0, 0, 2]) * 1e-7 * u.T
        assert np.all(np.isclose(B2.value, B2_expected.value))
        assert B2.unit == u.T

    def test_repr(self) -> None:
        """Test __repr__ function"""
        B1 = MagneticDipole(self.moment, self.p0)
        assert repr(B1) == r"MagneticDipole(moment=[0. 0. 1.]m2 A, p0=[0. 0. 0.]m)"


class Test_GeneralWire:
    def setup_method(self) -> None:
        self.cw = CircularWire(
            np.array([0, 0, 1]),
            np.array([0, 0, 0]) * u.m,
            1 * u.m,
            1 * u.A,
        )
        p1 = np.array([0.0, 0.0, 0.0]) * u.m
        p2 = np.array([0.0, 0.0, 1.0]) * u.m
        self.fw = FiniteStraightWire(p1, p2, 1 * u.A)

    def test_not_callable(self) -> None:
        """Test that `GeneralWire` raises `TypeError` if its first argument is not callable"""
        with pytest.raises(TypeError):
            GeneralWire("wire", 0, 1, 1 * u.A)

    def test_close_cw(self) -> None:
        """Test if the GeneralWire is close to the CircularWire it converted from"""
        gw_cw = self.cw.to_GeneralWire()
        p = np.array([0, 0, 0])
        B_cw = self.cw.magnetic_field(p)
        B_gw_cw = gw_cw.magnetic_field(p)

        assert np.all(np.isclose(B_cw.value, B_gw_cw.value))
        assert B_cw.unit == B_gw_cw.unit

    def test_repr(self) -> None:
        """Test __repr__ function"""
        gw_cw = self.cw.to_GeneralWire()
        # round numbers to avoid calculation accuracy mismatch
        gw_cw.t1 = -3.1516
        gw_cw.t2 = +3.1516
        assert (
            repr(gw_cw)
            == r"GeneralWire(parametric_eq=curve, t1=-3.1516, t2=3.1516, current=1.0A)"
        )

    def test_close_fw(self) -> None:
        """Test if the GeneralWire is close to the FiniteWire it converted from"""
        gw_fw = self.fw.to_GeneralWire()
        p = np.array([1, 0, 0])
        B_fw = self.fw.magnetic_field(p)
        B_gw_fw = gw_fw.magnetic_field(p)

        assert np.all(np.isclose(B_fw.value, B_gw_fw.value))
        assert B_fw.unit == B_gw_fw.unit

    def test_value_error(self) -> None:
        """Test GeneralWire raise ValueError when argument t1>t2"""
        with pytest.raises(ValueError):
            GeneralWire(lambda t: [0, 0, t], 2, 1, 1.0 * u.A)


class Test_FiniteStraightWire:
    def setup_method(self) -> None:
        self.p1 = np.array([0.0, 0.0, -1.0]) * u.m
        self.p2 = np.array([0.0, 0.0, 1.0]) * u.m
        self.current = 1 * u.A

    def test_same_point(self) -> None:
        """Test that `FiniteStraightWire` raises `ValueError` if p1 == p2"""
        with pytest.raises(ValueError):
            FiniteStraightWire(self.p1, self.p1, self.current)

    def test_value1(self) -> None:
        """Test a known solution"""
        fw = FiniteStraightWire(self.p1, self.p2, self.current)
        B1 = fw.magnetic_field([1, 0, 0])
        B1_expected = np.array([0, np.sqrt(2), 0]) * 1e-7 * u.T
        assert np.all(np.isclose(B1.value, B1_expected.value))
        assert B1.unit == u.T

    def test_repr(self) -> None:
        """Test __repr__ function"""
        fw = FiniteStraightWire(self.p1, self.p2, self.current)
        assert (
            repr(fw)
            == r"FiniteStraightWire(p1=[ 0.  0. -1.]m, p2=[0. 0. 1.]m, current=1.0A)"
        )


class Test_InfiniteStraightWire:
    def setup_method(self) -> None:
        self.direction = np.array([0, 1, 0])
        self.p0 = np.array([0, 0, 0]) * u.m
        self.current = 1 * u.A

    def test_value1(self) -> None:
        """Test a known solution"""
        iw = InfiniteStraightWire(self.direction, self.p0, self.current)
        B1 = iw.magnetic_field([1, 0, 0])
        B1_expected = np.array([0, 0, -2]) * 1e-7 * u.T
        assert np.all(np.isclose(B1.value, B1_expected.value))
        assert B1.unit == u.T

    def test_repr(self) -> None:
        """Test __repr__ function"""
        iw = InfiniteStraightWire(self.direction, self.p0, self.current)
        assert (
            repr(iw)
            == r"InfiniteStraightWire(direction=[0. 1. 0.], p0=[0. 0. 0.]m, current=1.0A)"
        )


class Test_CircularWire:
    def setup_method(self) -> None:
        self.normalz = np.array([0, 0, 1])
        self.normalx = np.array([1, 0, 0])
        self.center = np.array([0, 0, 0]) * u.m
        self.radius = 1 * u.m
        self.current = 1 * u.A

    def test_negative_radius(self) -> None:
        """Test that `FiniteStraightWire` raises `ValueError` if radius < 0"""
        with pytest.raises(ValueError):
            CircularWire(self.normalz, self.center, -1.0 * u.m, self.current)

    def test_value1(self) -> None:
        """Test a known solution"""
        cw = CircularWire(self.normalz, self.center, self.radius, self.current)
        B1 = cw.magnetic_field([0, 0, 1])
        B1_expected = np.array([0, 0, 1]) * 2 * np.pi / 2**1.5 * 1e-7 * u.T
        assert np.all(np.isclose(B1.value, B1_expected.value))
        assert B1.unit == u.T

    def test_value2(self) -> None:
        """Test a known solution"""
        cw = CircularWire(self.normalx, self.center, self.radius, self.current)
        B2 = cw.magnetic_field([1, 0, 0])
        B2_expected = np.array([1, 0, 0]) * 2 * np.pi / 2**1.5 * 1e-7 * u.T
        assert np.all(np.isclose(B2.value, B2_expected.value))
        assert B2.unit == u.T

    def test_repr(self) -> None:
        """Test __repr__ function"""
        cw = CircularWire(self.normalz, self.center, self.radius, self.current)
        assert (
            repr(cw)
            == r"CircularWire(normal=[0. 0. 1.], center=[0. 0. 0.]m, radius=1.0m, current=1.0A)"
        )


_p0 = [0.5, -0.25, 2] * u.m
_current = 3 * u.A
_magnetostatics = [
    pytest.param(MagneticDipole([2, 3, 4] * u.A * u.m**2, _p0), id="MagneticDipole"),
    pytest.param(
        GeneralWire(lambda t: np.array([t, t**2, 2 * t]), 0, 2, _current),
        id="GeneralWire",
    ),
    pytest.param(
        FiniteStraightWire(_p0, [2, 3, 4] * u.m, _current), id="FiniteStraightWire"
    ),
    pytest.param(
        InfiniteStraightWire([1, 2, 3], _p0, _current), id="InfiniteStraightWire"
    ),
    pytest.param(CircularWire([1, 2, 3], _p0, 0.75 * u.m, _current), id="CircularWire"),
]


@pytest.mark.parametrize("magnetostatic", _magnetostatics)
def test_position_units(magnetostatic) -> None:
    """Test that positions are converted to meters, and assumed to be in meters."""
    B_no_units = magnetostatic.magnetic_field([1.5, -2.0, 0.5])
    B_m = magnetostatic.magnetic_field([1.5, -2.0, 0.5] * u.m)
    B_cm = magnetostatic.magnetic_field([150, -200, 50] * u.cm)
    assert B_no_units.unit == B_m.unit == B_cm.unit == u.T
    assert_quantity_allclose(B_m, B_no_units, rtol=1e-12)
    assert_quantity_allclose(B_cm, B_no_units, rtol=1e-12)


@pytest.mark.parametrize("magnetostatic", _magnetostatics)
def test_position_with_invalid_units(magnetostatic) -> None:
    """Test that positions must have units of length."""
    with pytest.raises(u.UnitConversionError):
        magnetostatic.magnetic_field([1.5, -2.0, 0.5] * u.s)


def test_infinite_wire_field_with_position_units() -> None:
    """Test against :math:`μ_0 I / 2 π r` for a wire that is not at the origin."""
    wire = InfiniteStraightWire([0, 0, 1], [20, 0, 0] * u.cm, _current)
    B = wire.magnetic_field([70, 0, 0] * u.cm)
    expected = [0, 1, 0] * (const.mu0 * _current / (2 * np.pi * 0.5 * u.m))
    assert_quantity_allclose(B, expected, rtol=1e-12, atol=1e-20 * u.T)


@pytest.mark.parametrize("magnetostatic", _magnetostatics)
@pytest.mark.parametrize("shape", [(1, 3), (3, 3), (4, 3), (2, 2, 3)])
def test_array_of_positions(magnetostatic, shape) -> None:
    """Test that arrays of positions match calculations for each position."""
    rng = np.random.default_rng(42)
    p = rng.uniform(-5, 5, size=shape) * u.m
    B = magnetostatic.magnetic_field(p)
    assert B.shape == shape
    for index in np.ndindex(shape[:-1]):
        expected = magnetostatic.magnetic_field(p[index])
        assert_quantity_allclose(B[index], expected, rtol=1e-12)


def test_dipole_field_at_array_of_positions() -> None:
    """Test against analytic solutions on the axis and equator of a dipole."""
    dipole = MagneticDipole([0, 0, 2] * u.A * u.m**2, [0, 0, 0] * u.m)
    B = dipole.magnetic_field([[0, 0, 2], [2, 0, 0], [0, -4, 0]] * u.m)
    expected_Bz = [5e-8, -2.5e-8, -3.125e-9] * u.T
    # The analytic solution uses μ0 / 4π = 1e-7, which is not exact in the SI.
    assert_quantity_allclose(B[:, 2], expected_Bz, rtol=1e-8)
    assert_quantity_allclose(B[:, :2], 0 * u.T, atol=1e-20 * u.T)


def test_circular_wire_field_at_array_of_positions() -> None:
    """Test against the analytic solution on the axis of a circular wire."""
    R = 0.5 * u.m
    z = [0, 0.5, -2, 3] * u.m
    wire = CircularWire([0, 0, 1], [0, 0, 0] * u.m, R, _current)
    p = np.stack([0 * z, 0 * z, z], axis=-1)
    expected_Bz = const.mu0 * _current * R**2 / (2 * (R**2 + z**2) ** 1.5)
    assert_quantity_allclose(wire.magnetic_field(p)[:, 2], expected_Bz, rtol=1e-12)


@pytest.mark.parametrize("magnetostatic", _magnetostatics)
@pytest.mark.parametrize("shape", [(), (2,), (3, 2)])
def test_position_with_invalid_shape(magnetostatic, shape) -> None:
    """Test that the last axis of the position must have a length of three."""
    with pytest.raises(ValueError, match="must have a length of 3"):
        magnetostatic.magnetic_field(np.ones(shape) * u.m)
