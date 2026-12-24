"""Test functionality of `plasmapy.formulary.collisions.helio.collisional_analysis`."""

import astropy.units as u
import numpy as np
import pytest
from astropy.constants.si import c

from plasmapy.formulary.collisions.helio import temp_ratio
from plasmapy.particles import Particle
from plasmapy.particles.exceptions import (
    InvalidIsotopeError,
    InvalidParticleError,
)

c_si_unitless = c.value

_equal_length_arrays = {
    "r_0": [0.1, 0.2, 0.1] * u.au,
    "r_n": [1.1, 0.9, 1.2] * u.au,
    "n_1": [300, 400, 500] * u.cm**-3,
    "n_2": [12, 18, 8] * u.cm**-3,
    "v_1": [450, 350, 400] * u.km / u.s,
    "T_1": [1.5e5, 2.1e5, 1.7e5] * u.K,
    "T_2": [2.5e6, 1.8e6, 2.8e6] * u.K,
}


class Testcollisional_thermalization:
    _kwargs_single_valued = {
        "r_0": [0.1, 0.1, 0.1] * u.au,
        "r_n": [1.0, 1.0, 1.0] * u.au,
        "n_1": [1, 2, 3] * u.cm**-3,
        "n_2": [0.5, 0.6, 0.4] * u.cm**-3,
        "v_1": [400, 500, 600] * u.m / u.s,
        "T_1": [50e3, 55e3, 60e3] * u.K,
        "T_2": [30e3, 40e3, 60e3] * u.K,
        "ions": [Particle("p+"), Particle("He-4++")],
        "n_step": 1000,
        "density_scale": -1.8,
        "velocity_scale": -0.2,
        "temperature_scale": -0.77,
        "verbose": False,
    }

    _kwargs_scalar_value = {
        "r_0": 0.1 * u.au,
        "r_n": 0.1 * u.au,
        "n_1": 1 * u.cm**-3,
        "n_2": 0.5 * u.cm**-3,
        "v_1": 500 * u.m / u.s,
        "T_1": 50 * 10**3 * u.K,
        "T_2": 800 * 10**3 * u.K,
        "ions": [Particle("p+"), Particle("He-4++")],
        "n_step": 1000,
        "density_scale": -1.8,
        "velocity_scale": -0.2,
        "temperature_scale": -0.77,
        "verbose": True,
    }

    @pytest.mark.parametrize(
        ("kwargs", "_error"),
        [
            ({**_kwargs_single_valued, "n_1": 2 * u.s}, u.UnitTypeError),
            ({**_kwargs_single_valued, "n_2": 2 * u.s}, u.UnitTypeError),
            ({**_kwargs_single_valued, "v_1": 2 * u.s}, u.UnitTypeError),
            ({**_kwargs_single_valued, "T_1": 2 * u.s}, u.UnitTypeError),
            ({**_kwargs_single_valued, "T_2": 2 * u.s}, u.UnitTypeError),
            (
                {
                    **_kwargs_single_valued,
                    "T_1": [2, 3] * u.K,
                    "v_1": [1, 2, 3] * u.m / u.s,
                },
                ValueError,
            ),
            ({**_kwargs_single_valued, "ions": [Particle("p+"), "He"]}, ValueError),
            (
                {**_kwargs_single_valued, "ions": [Particle("p+"), "not a particle"]},
                InvalidParticleError,
            ),
            ({**_kwargs_single_valued, "ions": [Particle("p+")]}, ValueError),
            ({**_kwargs_single_valued, "n_step": 4.5}, TypeError),
            ({**_kwargs_scalar_value, "n_1": 2 * u.s}, u.UnitTypeError),
            ({**_kwargs_scalar_value, "n_2": 2 * u.s}, u.UnitTypeError),
            ({**_kwargs_scalar_value, "v_1": 2 * u.s}, u.UnitTypeError),
            ({**_kwargs_scalar_value, "T_1": 2 * u.s}, u.UnitTypeError),
            ({**_kwargs_scalar_value, "T_2": 2 * u.s}, u.UnitTypeError),
            (
                {
                    **_kwargs_scalar_value,
                    "T_1": [2, 3] * u.K,
                    "v_1": [1, 2, 3] * u.m / u.s,
                },
                ValueError,
            ),
            ({**_kwargs_scalar_value, "ions": [Particle("p+"), "He"]}, ValueError),
            (
                {**_kwargs_scalar_value, "ions": [Particle("p+"), "not a particle"]},
                InvalidParticleError,
            ),
            ({**_kwargs_scalar_value, "ions": [Particle("p+")]}, ValueError),
            ({**_kwargs_scalar_value, "n_step": 4.5}, TypeError),
        ],
    )
    @pytest.mark.slow
    def test_raises(self, kwargs, _error) -> None:
        with pytest.raises(_error):
            temp_ratio(**kwargs)

    @pytest.mark.parametrize("n_step", [0, -5])
    def test_nonpositive_n_step(self, n_step) -> None:
        with pytest.raises(ValueError, match="'n_step' must be positive"):
            temp_ratio(**_equal_length_arrays, n_step=n_step)

    @pytest.mark.parametrize("name", list(_equal_length_arrays))
    @pytest.mark.parametrize("index", [slice(2), [0, 1, 2, 2]])
    def test_unequal_lengths(self, name, index) -> None:
        """Test when one argument is too short or too long."""
        kwargs = {**_equal_length_arrays, name: _equal_length_arrays[name][index]}
        with pytest.raises(ValueError, match="broadcast together"):
            temp_ratio(**kwargs)

    def test_scalars_match_arrays(self) -> None:
        """Test that scalars give the same results as elements of arrays."""
        from_scalars = [
            temp_ratio(**{name: arr[i] for name, arr in _equal_length_arrays.items()})
            for i in range(3)
        ]
        from_arrays = temp_ratio(**_equal_length_arrays)
        assert isinstance(from_arrays, np.ndarray)
        assert from_scalars == pytest.approx(from_arrays, rel=1e-12)

    @pytest.mark.parametrize("name", list(_equal_length_arrays))
    def test_scalar_with_arrays(self, name) -> None:
        """Test that a scalar is equivalent to an array of equal values."""
        value = _equal_length_arrays[name][0]
        from_scalar = temp_ratio(**{**_equal_length_arrays, name: value})
        repeated = u.Quantity([value, value, value])
        from_array = temp_ratio(**{**_equal_length_arrays, name: repeated})
        assert from_scalar == pytest.approx(from_array, rel=1e-12)

    def test_multidimensional_arrays(self) -> None:
        """Test broadcasting a column of positions with rows of the other arguments."""
        r_n = [0.9, 1.2] * u.au
        kwargs = {**_equal_length_arrays, "r_n": r_n[:, np.newaxis]}
        theta = temp_ratio(**kwargs)
        assert theta.shape == (2, 3)
        for i in range(2):
            expected = temp_ratio(**{**kwargs, "r_n": r_n[i]})
            assert theta[i] == pytest.approx(expected, rel=1e-12)

    def test_ion_without_mass_number(self) -> None:
        """Test that errors in the calculation are not reported as incompatible shapes."""
        with pytest.raises(InvalidIsotopeError):
            temp_ratio(**_equal_length_arrays, ions=["p+", "He 2+"])

    def test_verbose(self, caplog) -> None:
        """Test that progress is logged for each element of the arrays."""
        with caplog.at_level("INFO"):
            temp_ratio(**_equal_length_arrays, verbose=True)
        progress = [record.getMessage().strip() for record in caplog.records]
        assert progress == ["0.00 %", "33.33 %", "66.67 %"]
