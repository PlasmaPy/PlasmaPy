"""Quantities associated with electromagnetic radiation."""

__all__ = [
    "thermal_bremsstrahlung",
]

__lazy_modules__ = ["scipy.special"]

import astropy.constants as const
import astropy.units as u
import numpy as np
from scipy.special import exp1

from plasmapy.formulary.frequencies import plasma_frequency
from plasmapy.particles.decorators import particle_input
from plasmapy.particles.particle_class import ParticleLike
from plasmapy.utils.decorators import validate_quantities
from plasmapy.utils.exceptions import PhysicsError


@validate_quantities(
    frequencies={"can_be_negative": False},
    n_e={"can_be_negative": False},
    n_i={"can_be_negative": False},
    T_e={"can_be_negative": False, "equivalencies": u.temperature_energy()},
)
@particle_input
def thermal_bremsstrahlung(  # noqa: PLR0917
    frequencies: u.Quantity[u.Hz],
    n_e: u.Quantity[u.m**-3],
    T_e: u.Quantity[u.K],
    n_i: u.Quantity[u.m**-3] = None,
    ion: ParticleLike = "p+",
    kmax: u.Quantity[1 / u.m] = None,
) -> u.Quantity[u.kg * u.m**-1 * u.s**-2]:
    r"""
    Calculate the bremsstrahlung emission spectrum for a Maxwellian
    plasma in the Rayleigh-Jeans limit :math:`ℏ ω ≪ k_B T_e`.

    .. math::
       \frac{dP}{dω} = \frac{8 \sqrt{2}}{3\sqrt{π}}
       \bigg ( \frac{e^2}{4 π ε_0} \bigg )^3
       \bigg ( m_e c^2 \bigg )^{-\frac{3}{2}}
       \bigg ( 1 - \frac{ω_{pe}^2}{ω^2} \bigg )^\frac{1}{2}
       \frac{Z_i^2 n_i n_e}{\sqrt(k_B T_e)}
       E_1(y)

    where :math:`E_1` is the exponential integral

    .. math::
        E_1 (y) = - \int_{-y}^∞ \frac{e^{-t}}{t}dt

    and :math:`y` is the dimensionless argument

    .. math::
        y = \frac{1}{2} \frac{ω^2 m_e}{k_{max}^2 k_B T_e}

    where :math:`k_{max}` is a maximum wavenumber approximated here as
    :math:`k_{max} = 1/λ_B` where  :math:`λ_B` is the electron de
    Broglie wavelength.

    Parameters
    ----------
    frequencies : `~astropy.units.Quantity`
        Array of frequencies over which the bremsstrahlung spectrum will be
        calculated (convertible to Hz).

    n_e : `~astropy.units.Quantity`
        Electron number density in the plasma (convertible to
        m\ :sup:`-3`\ ).

    T_e : `~astropy.units.Quantity`
        Temperature of the electrons (in K or convertible to eV).

    n_i : `~astropy.units.Quantity`, optional
        Ion number density in the plasma (convertible to
        m\ :sup:`-3`\ ). Defaults to the quasineutral condition
        :math:`n_i = n_e / Z`\ .

    ion : |particle-like|, default: ``"p+"``
        An instance of `~plasmapy.particles.particle_class.Particle`, or
        a string convertible to |Particle|.

    kmax : `~astropy.units.Quantity`, optional
        Cutoff wavenumber in units convertible to inverse meters.
        Defaults to the inverse of the electron de Broglie wavelength.

    Returns
    -------
    spectrum : `~astropy.units.Quantity`
        Computed bremsstrahlung spectrum over the frequencies provided.

    Raises
    ------
    `~plasmapy.utils.exceptions.PhysicsError`
        If any frequency is less than the corresponding electron plasma
        frequency, or does not satisfy the Rayleigh-Jeans limit for the
        corresponding electron temperature.

    Notes
    -----
    The arguments ``frequencies``, ``n_e``, ``T_e``, ``n_i``, and
    ``kmax`` are broadcast together. To calculate a spectrum for each of
    several temperatures, add an axis to ``T_e`` as in the last example
    below.

    For details, see :cite:t:`bekefi:1966`\ .

    Examples
    --------
    >>> import astropy.units as u
    >>> import numpy as np
    >>> thermal_bremsstrahlung(10**15 * u.Hz, 1e10 * u.cm**-3, 2e7 * u.K)  # solar flare
    <Quantity 8.175602...e-23 kg / (m s2)>
    >>> thermal_bremsstrahlung(
    ...     10 ** np.arange(15, 16, 0.1) * u.Hz, 1e22 * u.cm**-3, 1e2 * u.eV
    ... )
    <Quantity [ 79.59052..., 117.73282..., 127.85119..., 127.1250... ,
               121.01549..., 112.02367..., 101.45553...,  90.04503...,
                78.23475...,  66.32227...] kg / (m s2)>
    >>> thermal_bremsstrahlung(
    ...     1e17 * u.Hz, 1e16 * u.cm**-3, 1e4 * u.eV, ion="Fe-56 12+"
    ... )
    <Quantity 2.169328...e-10 kg / (m s2)>
    >>> frequencies = [1e15, 2e15, 5e15] * u.Hz
    >>> T_e = [100, 200] * u.eV
    >>> thermal_bremsstrahlung(frequencies, 1e22 * u.cm**-3, T_e[:, np.newaxis])
    <Quantity [[ 79.59052..., 127.08370...,  90.16519...],
               [ 68.29891..., 114.22345...,  90.31767...]] kg / (m s2)>
    """
    if n_i is None:  # default is quasineutrality
        n_i = n_e / ion.charge_number

    # Default value of kmax is the electron thermal de Broglie wavelength
    if kmax is None:
        kmax = (np.sqrt(const.m_e.si * const.k_B.si * T_e) / const.hbar.si).to(1 / u.m)

    ω = (frequencies * 2 * np.pi * u.rad).to(u.rad / u.s)
    ω_pe = plasma_frequency(n=n_e, particle="e-")

    # Check that ω > ω_pe for each element (this formula is only valid in
    # this limit)
    if np.any(ω < ω_pe):
        worst = np.argmin(ω - ω_pe)
        ω_worst, ω_pe_worst = (
            array.flat[worst] for array in np.broadcast_arrays(ω, ω_pe, subok=True)
        )
        raise PhysicsError(
            "Lowest frequency must be larger than the electron "
            f"plasma frequency {ω_pe_worst:.1e}, but min(ω) = {ω_worst:.1e}",
        )

    # Check that the parameters given fall within the Rayleigh-Jeans limit
    # hω << kT_e
    rj_const = np.max(ω * const.hbar.si / (2 * np.pi * u.rad * const.k_B.si * T_e)).to(
        u.dimensionless_unscaled
    )
    if rj_const.value > 0.1:
        raise PhysicsError(
            "Rayleigh-Jeans limit not satisfied: "
            f"ℏω/kT_e = {rj_const.value:.2e} > 0.1. "
            "Try lower ω or higher T_e.",
        )

    # Calculate the bremsstrahlung power spectral density in several steps
    c1 = (
        (8 / 3)
        * np.sqrt(2 / np.pi)
        * (const.e.si**2 / (4 * np.pi * const.eps0.si)) ** 3
        * 1
        / (const.m_e.si * const.c.si**2) ** 1.5
    )

    Zi = ion.charge_number
    c2 = np.sqrt(1 - ω_pe**2 / ω**2) * Zi**2 * n_i * n_e / np.sqrt(const.k_B.si * T_e)

    # Dimensionless argument for exponential integral
    arg = 0.5 * ω**2 * const.m_e.si / (kmax**2 * const.k_B.si * T_e) / u.rad**2
    # Remove units, get ndarray of values
    arg = (arg.to(u.dimensionless_unscaled)).value

    return c1 * c2 * exp1(arg)
