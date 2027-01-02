"""Tests for functionality contained in `plasmapy.formulary.lengths`."""

import astropy.units as u
import numpy as np
import pytest
from astropy.constants.si import k_B
from astropy.tests.helper import assert_quantity_allclose

from plasmapy.formulary.speeds import Alfven_speed, cs_, ion_sound_speed, va_
from plasmapy.particles.exceptions import InvalidIonError, InvalidParticleError
from plasmapy.particles.particle_class import Particle
from plasmapy.utils.exceptions import (
    PhysicsError,
    PhysicsWarning,
    RelativityError,
    RelativityWarning,
)
from tests._helpers import assert_can_handle_nparray

Z = 1

k_1 = 3e1 * u.m**-1
k_2 = 3e7 * u.m**-1

n_e = Z * 5e19 * u.m**-3

T_e = 1e6 * u.K
T_i = 1e6 * u.K
T_nanarr = np.array([1e6, np.nan]) * u.K
T_negarr = np.array([1e6, -5151.0]) * u.K


@pytest.mark.parametrize(
    ("alias", "parent"),
    [
        (va_, Alfven_speed),
        (cs_, ion_sound_speed),
    ],
)
def test_aliases(alias, parent) -> None:
    """Test all aliases defined in speeds.py"""
    assert alias is parent


class TestAlfvenSpeed:
    """Test `~plasmapy.formulary.speeds.Alfven_speed`."""

    @pytest.mark.parametrize(
        ("args", "kwargs", "_error"),
        [
            ((10 * u.T, 1.0e-10 * u.kg * u.m**-3), {}, RelativityError),
            ((np.inf * u.T, 1 * u.m**-3), {"ion": "p"}, RelativityError),
            ((-np.inf * u.T, 1 * u.m**-3), {"ion": "p"}, RelativityError),
            (
                (1 * u.T, 5e19 * u.m**-3),
                {"ion": "invalid particle"},
                InvalidParticleError,
            ),
            ((1 * u.T, 1.0e18 * u.m**-3), {"ion": ["He"]}, InvalidIonError),
            ((1 * u.T, 1.0e-9 * u.kg * u.m**-3), {"ion": ["He+"]}, ValueError),
            ((1 * u.T,), {"density": 1e9 * u.m**-3, "ion": None}, ValueError),
            ((10 * u.T, 5), {"ion": "p"}, TypeError),
            ((1 * u.T, 1.0e18 * u.m**-3), {"ion": "He", "Z": "nope"}, TypeError),
            ((1 * u.T, 1.0e18 * u.cm), {"ion": "He 1+"}, u.UnitTypeError),
            ((1 * u.T, 5 * u.m**-2), {"ion": "p"}, u.UnitTypeError),
            ((1 * u.cm, 1.0e18 * u.m**-3), {"ion": "He 1+"}, u.UnitTypeError),
            ((5 * u.A, 5e19 * u.m**-3), {"ion": "p"}, u.UnitTypeError),
            ((1 * u.T, -1.0e18 * u.m**-3), {"ion": "He+"}, ValueError),
            (
                (np.array([5, 6, 7]) * u.T, np.array([5, 6]) * u.m**-3),
                {"ion": "p"},
                ValueError,
            ),
            (
                (np.array([0.001, 0.002]) * u.T, np.array([-5e19, 6e19]) * u.m**-3),
                {"ion": "p"},
                ValueError,
            ),
        ],
    )
    def test_raises(self, args, kwargs, _error) -> None:
        """Test scenarios that raise exceptions or warnings."""
        with pytest.raises(_error):
            Alfven_speed(*args, **kwargs)

    @pytest.mark.parametrize(
        ("args", "kwargs", "expected", "isclose_kw", "_warning"),
        [
            (
                (5 * u.T, 5e19 * u.m**-3),
                {"ion": "H", "Z": 1},
                15417901.09,
                {},
                RelativityWarning,
            ),
            (
                (5 * u.T, 5e19 * u.m**-3),
                {"ion": "H+"},
                15413707.39,
                {"rtol": 3.0e-4},
                RelativityWarning,
            ),
            (
                (5 * u.T, 5e19 * u.m**-3),
                {"ion": "p"},
                15413707.39,
                {"rtol": 4.0e-4},
                RelativityWarning,
            ),
            ((0.5, 1.0e18 * u.m**-3), {"ion": "He+"}, 5471032.81, {}, u.UnitsWarning),
        ],
    )
    def test_warns(self, args, kwargs, expected, isclose_kw, _warning) -> None:
        """Test scenarios that issue warnings"""
        with pytest.warns(_warning):  # noqa: PT031
            val = Alfven_speed(*args, **kwargs)
            assert isinstance(val, u.Quantity)
            assert val.unit == u.m / u.s
            np.testing.assert_allclose(
                val.value, expected, **{"rtol": 1e-5, "atol": 1e-8, **isclose_kw}
            )  # ty:ignore[no-matching-overload]

    @pytest.mark.parametrize(
        ("args", "kwargs", "expected", "isclose_kw"),
        [
            (
                (1 * u.T, 1e-8 * u.kg * u.m**-3),
                {},
                8920620.58 * u.m / u.s,
                {"rtol": 1e-6},
            ),
            (
                (0.05 * u.T, 1e18 * u.m**-3),
                {"ion": "He+"},
                Alfven_speed(0.05 * u.T, 6.64647699e-09 * u.kg * u.m**-3),
                {},
            ),
            (
                (0.05 * u.T, 1e18 * u.m**-3),
                {"ion": "He+"},
                Alfven_speed(0.05 * u.T, 1e18 * u.m**-3, ion="He 1+"),
                {"rtol": 7e-5},
            ),
            (
                (0.05 * u.T, 1e18 * u.m**-3),
                {"ion": "He", "Z": 2},
                Alfven_speed(0.05 * u.T, 1e18 * u.m**-3, ion="He +2"),
                {"rtol": 1.4e-4},
            ),
            (
                (0.05 * u.T, 1e18 * u.m**-3),
                {"ion": Particle("He+")},
                Alfven_speed(0.05 * u.T, 1e18 * u.m**-3, ion="He+"),
                {},
            ),
            (
                ([0.001, 0.002] * u.T, 5e-10 * u.kg * u.m**-3),
                {},
                [
                    va_(0.001 * u.T, 5e-10 * u.kg * u.m**-3).value,
                    va_(0.002 * u.T, 5e-10 * u.kg * u.m**-3).value,
                ]
                * (u.m / u.s),
                {},
            ),
            (
                ([0.001, 0.002] * u.T, [5e-10, 2e-10] * u.kg * u.m**-3),
                {},
                [
                    va_(0.001 * u.T, 5e-10 * u.kg * u.m**-3).value,
                    va_(0.002 * u.T, 2e-10 * u.kg * u.m**-3).value,
                ]
                * (u.m / u.s),
                {},
            ),
            (
                (0.001 * u.T, [1.0e18, 2e18] * u.m**-3),
                {"ion": "p"},
                [
                    va_(0.001 * u.T, 1e18 * u.m**-3, ion="p+").value,
                    va_(0.001 * u.T, 2e18 * u.m**-3, ion="p+").value,
                ]
                * (u.m / u.s),
                {},
            ),
        ],
    )
    def test_values(self, args, kwargs, expected, isclose_kw) -> None:
        """Test expected values."""
        np.testing.assert_allclose(
            Alfven_speed(*args, **kwargs),
            expected,
            **{"rtol": 1e-5, "atol": 1e-8, **isclose_kw},
        )  # ty:ignore[no-matching-overload]

    @pytest.mark.parametrize(
        ("args", "kwargs", "nan_mask"),
        [
            ((np.nan * u.T, 1 * u.kg * u.m**-3), {}, []),
            ((0.001 * u.T, np.nan * u.kg * u.m**-3), {}, []),
            (([np.nan, 0.001] * u.T, 1 * u.kg * u.m**-3), {}, [True, False]),
            (
                (0.001 * u.T, [np.nan, 1.0, np.nan] * u.kg * u.m**-3),
                {},
                [True, False, True],
            ),
            (([np.nan, 0.001] * u.T, [1, np.nan] * u.kg * u.m**-3), {}, [True, True]),
            (
                (0.001 * u.T, [np.nan, 1e18, np.nan] * u.m**-3),
                {"ion": "Ar+"},
                [True, False, True],
            ),
        ],
    )
    def test_nan_values(self, args, kwargs, nan_mask) -> None:
        """Input scenarios that lead to `numpy.nan` values being returned."""
        val = Alfven_speed(*args, **kwargs)
        if np.isscalar(val.value):
            assert np.isnan(val)
        else:
            nan_arr = np.isnan(val)
            assert np.all(nan_arr[nan_mask])
            assert np.all(np.logical_not(nan_arr[np.logical_not(nan_mask)]))

    def test_handle_nparrays(self) -> None:
        """Test for ability to handle numpy array quantities"""
        assert_can_handle_nparray(Alfven_speed)


class Test_Ion_Sound_Speed:
    r"""Test the ion_sound_speed function in speeds.py."""

    @pytest.mark.parametrize(
        ("args", "kwargs", "expected", "isclose_kw"),
        [
            (
                (),
                {
                    "T_i": 1.3232 * u.MK,
                    "T_e": 1.831 * u.MK,
                    "ion": "p",
                    "gamma_e": 1,
                    "gamma_i": 3,
                },
                218816.06086407552 * (u.m / u.s),
                {},
            ),
            (
                (1.831 * u.MK, 1.3232 * u.MK, "p"),
                {},
                218816.06086407552 * (u.m / u.s),
                {},
            ),  # Test that function call without keyword argument works correctly
            (
                (),
                {
                    "T_i": 1.3232 * u.MK,
                    "T_e": 1.831 * u.MK,
                    "n_e": n_e,
                    "k": k_1,
                    "ion": "p",
                    "gamma_e": 1,
                    "gamma_i": 3,
                },
                218816.06086407552 * (u.m / u.s),
                {},
            ),
            (
                (),
                {
                    "T_i": 1.3232 * u.MK,
                    "T_e": 1.831 * u.MK,
                    "n_e": n_e,
                    "k": k_2,
                    "ion": "p",
                    "gamma_e": 1,
                    "gamma_i": 3,
                },
                552.3212936293337 * (u.m / u.s),
                {},
            ),
            (
                (),
                {
                    "T_i": 0.88 * u.MK,
                    "T_e": 1.28 * u.MK,
                    "n_e": n_e,
                    "k": 0 * u.m**-1,
                    "ion": "p",
                    "gamma_e": 1.2,
                    "gamma_i": 3.4,
                },
                193328.52857788358 * (u.m / u.s),
                {},
            ),
            (
                (),
                {"T_i": T_i, "T_e": 0 * u.K, "n_e": n_e, "k": k_1, "ion": "p+"},
                ion_sound_speed(T_i=T_i, T_e=0 * u.K, n_e=n_e, k=k_1, ion="p+").value
                * (u.m / u.s),
                {},
            ),
            (
                (),
                {
                    "T_e": 1.2e6 * u.K,
                    "T_i": 0 * u.K,
                    "n_e": n_e,
                    "k": 0 * u.m**-1,
                    "Z": 0.8,
                    "ion": "H-1",
                },
                89013.262 * (u.m / u.s),
                {"atol": 0.0, "rtol": 1e-6},
            ),  # testing for user input Z
        ],
    )
    def test_values(self, args, kwargs, expected, isclose_kw) -> None:
        np.testing.assert_allclose(
            ion_sound_speed(*args, **kwargs),
            expected,
            **{"rtol": 1e-5, "atol": 1e-8, **isclose_kw},
        )  # ty:ignore[no-matching-overload]

    # case when Z=1 is assumed
    # assert ion_sound_speed(T_i=T_i, T_e=T_e, ion='p+') == ion_sound_speed(T_i=T_i, T_e=T_e,
    # ion='H-1')

    @pytest.mark.parametrize(
        ("kwargs1", "kwargs2", "_warning"),
        [
            ({"T_i": T_i, "T_e": T_e, "n_e": n_e, "ion": "p"}, {}, PhysicsWarning),
            ({"T_i": T_i, "T_e": T_e, "k": k_1, "ion": "p"}, {}, PhysicsWarning),
            ({"T_i": 5e11 * u.K, "T_e": 0 * u.K, "ion": "p"}, {}, RelativityWarning),
            (
                {"T_e": 1.2e6, "T_i": 0 * u.K, "n_e": n_e, "k": k_1, "ion": "p"},
                {"T_e": 1.2e6 * u.K, "T_i": 0 * u.K, "n_e": n_e, "k": k_1, "ion": "p"},
                u.UnitsWarning,
            ),
            (
                {"T_i": 1.3e6, "T_e": 0 * u.K, "n_e": n_e, "k": k_1, "ion": "p"},
                {"T_i": 1.3e6 * u.K, "T_e": 0 * u.K, "n_e": n_e, "k": k_1, "ion": "p"},
                u.UnitsWarning,
            ),
        ],
    )
    def test_warns(self, kwargs1, kwargs2, _warning) -> None:
        with pytest.warns(_warning):  # noqa: PT031
            val = ion_sound_speed(**kwargs1)
            if kwargs2 != {}:
                val == ion_sound_speed(**kwargs2)  # noqa: B015

    @pytest.mark.parametrize(
        ("args", "kwargs", "_error"),
        [
            (
                (),
                {
                    "T_i": T_i,
                    "T_e": T_e,
                    "n_e": n_e,
                    "k": k_1,
                    "ion": "p",
                    "gamma_i": np.inf,
                },
                RelativityError,
            ),
            (
                (),
                {
                    "T_i": np.array([5, 6, 5]) * u.K,
                    "T_e": np.array([3, 4]) * u.K,
                    "n_e": np.array([5, 6, 5]) * u.m**-3,
                    "k": np.array([3, 4]) * u.m**-3,
                    "ion": "p",
                },
                u.UnitTypeError,
            ),
            ((5 * u.T), {"ion": "p"}, TypeError),  # Is this test right??????
            ((), {"ion": "p"}, TypeError),
            (
                (),
                {"T_i": T_i, "T_e": 0 * u.K, "gamma_i": 0.9999, "ion": "p"},
                PhysicsError,
            ),
            (
                (),
                {"T_i": T_i, "T_e": 0 * u.K, "gamma_e": 0.9999, "ion": "p"},
                PhysicsError,
            ),
            (
                (),
                {"T_i": T_i, "T_e": 0 * u.K, "gamma_e": "sdjklsf", "ion": "p"},
                TypeError,
            ),
            (
                (),
                {"T_i": T_i, "T_e": 0 * u.K, "gamma_i": "fsdfas", "ion": "p"},
                TypeError,
            ),
            ((), {"T_i": T_i, "T_e": 0 * u.K, "ion": "cupcakes"}, InvalidParticleError),
            ((), {"T_i": -np.abs(T_i), "T_e": 0 * u.K, "ion": "p"}, ValueError),
            (
                (),
                {"T_i": T_i, "T_e": 0 * u.K, "n_e": -np.abs(n_e), "k": k_1, "ion": "p"},
                ValueError,
            ),
            (
                (),
                {"T_i": T_i, "T_e": 0 * u.K, "n_e": n_e, "k": -np.abs(k_1), "ion": "p"},
                ValueError,
            ),
            ((), {"T_i": 5e19 * u.K, "T_e": 0 * u.K, "ion": "p"}, RelativityError),
            (
                (),
                {"T_i": 5 * u.A, "T_e": 0 * u.K, "n_e": n_e, "k": k_1, "ion": "p"},
                u.UnitTypeError,
            ),
            (
                (),
                {"T_i": T_negarr, "T_e": 0 * u.K, "n_e": n_e, "k": k_1, "ion": "p"},
                ValueError,
            ),
            (
                (),
                {"T_e": T_negarr, "T_i": 0 * u.K, "n_e": n_e, "k": k_1, "ion": "p"},
                ValueError,
            ),
        ],
    )
    def test_raises(self, args, kwargs, _error) -> None:
        with pytest.raises(_error):
            ion_sound_speed(*args, **kwargs)

    @pytest.mark.parametrize(
        "kwargs",
        [
            ({"T_i": T_nanarr, "T_e": 0 * u.K, "n_e": n_e, "k": k_1, "ion": "p"}),
            ({"T_e": T_nanarr, "T_i": 0 * u.K, "n_e": n_e, "k": k_1, "ion": "p"}),
        ],
    )
    def test_nan_values(self, kwargs) -> None:
        np.isnan(ion_sound_speed(**kwargs)[1])

    def test_handle_nparrays(self) -> None:
        assert_can_handle_nparray(ion_sound_speed)

    @pytest.mark.parametrize(
        ("ion", "Z", "mass_numb", "expected_ion"),
        [
            ("H", 1, 2, "D+"),
            ("H+", None, 3, "T+"),
            ("He", 2, 3, "He-3 2+"),
            ("Fe", 3, 56, "Fe-56 3+"),
        ],
    )
    def test_mass_numb(self, ion, Z, mass_numb, expected_ion) -> None:
        """Test that ``mass_numb`` sets the isotope used for the ion mass."""
        T_e = 1.3e6 * u.K
        T_i = 0.7e6 * u.K
        isotope = Particle(expected_ion)

        # non-dispersive limit with the default gamma_e = 1 and gamma_i = 3
        expected = np.sqrt(
            k_B * (isotope.charge_number * T_e + 3 * T_i) / isotope.mass
        ).to(u.m / u.s)

        actual = ion_sound_speed(T_e, T_i, ion, Z=Z, mass_numb=mass_numb)

        assert_quantity_allclose(actual, expected, rtol=1e-12)

    @pytest.mark.parametrize(
        ("ion", "mass_numb", "exception"),
        [
            ("D+", 3, InvalidParticleError),
            ("H+", 2.5, TypeError),
        ],
    )
    def test_mass_numb_raises(self, ion, mass_numb, exception) -> None:
        """Test that conflicting or non-integer mass numbers are rejected."""
        with pytest.raises(exception):
            ion_sound_speed(T_e, T_i, ion, mass_numb=mass_numb)
