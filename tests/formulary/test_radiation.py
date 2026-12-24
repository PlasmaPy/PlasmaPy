import astropy.units as u
import numpy as np
import pytest
from astropy.constants import hbar, k_B, m_e
from astropy.tests.helper import assert_quantity_allclose
from scipy.special import exp1

from plasmapy.formulary.radiation import thermal_bremsstrahlung
from plasmapy.utils.exceptions import PhysicsError


def test_thermal_bremsstrahlung() -> None:
    # Test correct spectrum created
    frequencies = (10 ** np.arange(15, 16, 0.01)) / u.s
    ne, Te = 1e22 * u.cm**-3, 1e2 * u.eV
    ion_species = "H+"

    spectrum = thermal_bremsstrahlung(frequencies, ne, Te, ion=ion_species)

    assert np.isclose(np.max(spectrum).value, 128.4, 1), (
        f"Spectrum maximum is {np.max(spectrum).value} instead of expected value 128.4"
    )

    # Test violates w > wpe limit
    small_frequencies = (10 ** np.arange(12, 16, 0.01)) / u.s
    with pytest.raises(PhysicsError):
        spectrum = thermal_bremsstrahlung(small_frequencies, ne, Te, ion=ion_species)

    # Test violates Rayleigh-Jeans limit
    small_Te = 1 * u.eV
    with pytest.raises(PhysicsError):
        spectrum = thermal_bremsstrahlung(frequencies, ne, small_Te, ion=ion_species)


def test_thermal_bremsstrahlung_kmax() -> None:
    """Test that the spectrum depends on ``kmax`` through the exponential integral."""
    frequency = 1e15 * u.Hz
    n_e = 1e19 / u.m**3
    T_e = 5e6 * u.K

    default = thermal_bremsstrahlung(frequency, n_e, T_e)

    # The default is the inverse of the electron de Broglie wavelength.
    default_kmax = (np.sqrt(m_e * k_B * T_e) / hbar).to(1 / u.m)
    result = thermal_bremsstrahlung(frequency, n_e, T_e, kmax=default_kmax)
    assert_quantity_allclose(result, default, rtol=1e-12)

    omega = 2 * np.pi * 1e15 / u.s
    y = (omega**2 * m_e / (2 * default_kmax**2 * k_B * T_e)).to_value(
        u.dimensionless_unscaled
    )
    result = thermal_bremsstrahlung(frequency, n_e, T_e, kmax=2 * default_kmax)
    assert_quantity_allclose(result / default, exp1(y / 4) / exp1(y), rtol=1e-12)


@pytest.mark.parametrize(
    ("frequencies", "n_e", "T_e"),
    [
        (1e15 * u.Hz, 1e22 / u.cm**3, [100, 200, 300] * u.eV),
        ([1e15, 2e15, 5e15] * u.Hz, 1e22 / u.cm**3, [100, 200, 300] * u.eV),
        ([1e15, 2e15, 5e15] * u.Hz, 1e22 / u.cm**3, [[100], [200]] * u.eV),
        (
            [1e15, 2e15, 5e15] * u.Hz,
            [[[1e20]], [[1e22]]] / u.cm**3,
            [[100], [200]] * u.eV,
        ),
    ],
    ids=["T_e", "paired", "spectrum for each T_e", "n_e and T_e"],
)
def test_thermal_bremsstrahlung_arrays(frequencies, n_e, T_e) -> None:
    """Test each element of the result against the result for scalars."""
    result = thermal_bremsstrahlung(frequencies, n_e, T_e, ion="He-4 2+")

    frequencies, n_e, T_e = np.broadcast_arrays(frequencies, n_e, T_e, subok=True)
    assert result.shape == T_e.shape
    for index in np.ndindex(T_e.shape):
        expected = thermal_bremsstrahlung(
            frequencies[index], n_e[index], T_e[index], ion="He-4 2+"
        )
        assert_quantity_allclose(result[index], expected, rtol=1e-12)


@pytest.mark.parametrize(
    ("frequencies", "n_e", "T_e", "message"),
    [
        # The plasma frequency is about 5.6e15 rad/s at 1e22 cm^-3.
        (
            [1e15, 1e14] * u.Hz,
            1e22 / u.cm**3,
            [100, 200] * u.eV,
            r"frequency 5\.6e\+15 rad / s, but min\(ω\) = 6\.3e\+14 rad / s",
        ),
        (
            [1e15, 1e14] * u.Hz,
            [1e18, 1e22] / u.cm**3,
            100 * u.eV,
            r"frequency 5\.6e\+15 rad / s, but min\(ω\) = 6\.3e\+14 rad / s",
        ),
        (1e15 * u.Hz, 1e22 / u.cm**3, [100, 1] * u.eV, "Rayleigh-Jeans"),
        ([1e15, 1e17] * u.Hz, 1e22 / u.cm**3, [100, 200] * u.eV, "Rayleigh-Jeans"),
    ],
)
def test_thermal_bremsstrahlung_one_invalid_element(
    frequencies, n_e, T_e, message
) -> None:
    """Test that one element outside the range of validity raises an exception."""
    with pytest.raises(PhysicsError, match=message):
        thermal_bremsstrahlung(frequencies, n_e, T_e)


def test_thermal_bremsstrahlung_checks_corresponding_elements() -> None:
    """
    Test that each frequency is compared with the plasma frequency and
    temperature of the same element.

    The lower frequency would be below the plasma frequency for the higher
    density, and the higher frequency would be outside the Rayleigh-Jeans
    limit for the lower temperature.
    """
    frequencies = [1e14, 1e17] * u.Hz
    n_e = [1e18, 1e22] / u.cm**3
    T_e = [5, 5000] * u.eV
    result = thermal_bremsstrahlung(frequencies, n_e, T_e)
    for index in range(2):
        expected = thermal_bremsstrahlung(frequencies[index], n_e[index], T_e[index])
        assert_quantity_allclose(result[index], expected, rtol=1e-12)
