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
