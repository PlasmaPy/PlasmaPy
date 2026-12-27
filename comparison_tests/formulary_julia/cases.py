"""Comparison cases between plasmapy.formulary and PlasmaFormulary.jl.

Each case provides a PlasmaPy callable and an equivalent Julia expression. Values
are compared as SI base-unit magnitudes (via astropy `.si` / Unitful `upreferred`).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import astropy.units as u

if TYPE_CHECKING:
    from collections.abc import Callable

from plasmapy.formulary import (
    Alfven_speed,
    Debye_length,
    gyrofrequency,
    inertial_length,
    ion_sound_speed,
    lower_hybrid_frequency,
    magnetic_pressure,
    plasma_frequency,
    thermal_pressure,
    thermal_speed,
    upper_hybrid_frequency,
)
from plasmapy.formulary import (
    beta as plasma_beta,
)
from plasmapy.particles import Particle


@dataclass(frozen=True, slots=True)
class Case:
    """A single PlasmaPy/PlasmaFormulary.jl comparison case."""

    name: str
    category: str
    plasmapy: Callable[[], u.Quantity]
    julia_expr: str
    rtol: float = 1e-9
    atol: float = 0.0
    note: str = ""


# Shared inputs (SI)
_B = 0.1 * u.T
_B2 = 0.2 * u.T
_n = 1e19 * u.m**-3
_n2 = 5e19 * u.m**-3
_T = 1e6 * u.K
_T_eV = 100 * u.eV


def _proton_mass_density() -> u.Quantity:
    # PlasmaPy Alfven_speed includes electron mass for quasineutrality when
    # given ion number density. Use the same total mass density on both sides
    # for an aligned comparison.
    p = Particle("p+")
    return _n * (p.mass + p.charge_number * Particle("e-").mass)


CASES: list[Case] = [
    Case(
        name="debye_length_electron_temperature",
        category="lengths",
        plasmapy=lambda: Debye_length(_T_eV, _n2),
        julia_expr='PlasmaFormulary.Debye_length(5e19u"m^-3", 100u"eV")',
        note="Debye_length(T_e, n_e) vs PlasmaFormulary.Debye_length(n, T).",
    ),
    Case(
        name="inertial_length_electron",
        category="lengths",
        plasmapy=lambda: inertial_length(_n2, particle="e-"),
        julia_expr='PlasmaFormulary.inertial_length(5e19u"m^-3", :e)',
    ),
    Case(
        name="inertial_length_proton",
        category="lengths",
        plasmapy=lambda: inertial_length(_n2, particle="p+"),
        julia_expr='PlasmaFormulary.inertial_length(5e19u"m^-3", :p)',
        rtol=5e-6,
        note="Small constant/mass-definition differences are tolerated.",
    ),
    Case(
        name="gyrofrequency_proton",
        category="frequencies",
        plasmapy=lambda: gyrofrequency(_B, "p+"),
        julia_expr='PlasmaFormulary.gyrofrequency(0.1u"T", :p)',
        rtol=5e-6,
        note="Angular frequency comparison (SI base: s^-1).",
    ),
    Case(
        name="gyrofrequency_electron",
        category="frequencies",
        plasmapy=lambda: gyrofrequency(_B, "e-"),
        julia_expr='PlasmaFormulary.gyrofrequency(0.1u"T", :e)',
        rtol=5e-6,
    ),
    Case(
        name="plasma_frequency_electron",
        category="frequencies",
        plasmapy=lambda: plasma_frequency(_n, particle="e-"),
        julia_expr='PlasmaFormulary.plasma_frequency(1e19u"m^-3")',
    ),
    Case(
        name="plasma_frequency_proton",
        category="frequencies",
        plasmapy=lambda: plasma_frequency(_n, particle="p+"),
        julia_expr='PlasmaFormulary.plasma_frequency(1e19u"m^-3", :p)',
        rtol=5e-6,
    ),
    Case(
        name="lower_hybrid_frequency_deuteron",
        category="frequencies",
        plasmapy=lambda: lower_hybrid_frequency(_B2, _n2, "D+"),
        julia_expr='PlasmaFormulary.lower_hybrid_frequency(0.2u"T", 5e19u"m^-3", "D+")',
        rtol=1e-5,
        note="Small mass-constant differences may accumulate.",
    ),
    Case(
        name="upper_hybrid_frequency",
        category="frequencies",
        plasmapy=lambda: upper_hybrid_frequency(_B2, _n2),
        julia_expr='PlasmaFormulary.upper_hybrid_frequency(0.2u"T", 5e19u"m^-3")',
        rtol=5e-6,
    ),
    Case(
        name="thermal_speed_electron",
        category="speeds",
        plasmapy=lambda: thermal_speed(_T, particle="e-"),
        julia_expr='PlasmaFormulary.thermal_speed(1e6u"K", :e)',
        rtol=5e-6,
        note="Compares default thermal speed conventions.",
    ),
    Case(
        name="thermal_speed_proton",
        category="speeds",
        plasmapy=lambda: thermal_speed(_T, particle="p+"),
        julia_expr='PlasmaFormulary.thermal_speed(1e6u"K", :p)',
        rtol=5e-6,
    ),
    Case(
        name="alfven_speed_mass_density_aligned",
        category="speeds",
        plasmapy=lambda: Alfven_speed(_B, density=_proton_mass_density()),
        julia_expr=(
            "PlasmaFormulary.Alfven_speed(0.1u\"T\", "
            "1e19u\"m^-3\" * (Unitful.mp + Unitful.me))"
        ),
        note=(
            "Aligned using explicit total mass density (includes electron mass)."
        ),
    ),
    Case(
        name="ion_sound_speed_proton",
        category="speeds",
        plasmapy=lambda: ion_sound_speed(_T, _T, "p+"),
        julia_expr='PlasmaFormulary.ion_sound_speed(1e6u"K", 1e6u"K", Unitful.mp, 1)',
        rtol=1e-5,
        note="Aligned with explicit proton mass and Z=1; default gamma assumptions may differ.",
    ),
    Case(
        name="magnetic_pressure",
        category="misc",
        plasmapy=lambda: magnetic_pressure(_B),
        julia_expr='PlasmaFormulary.magnetic_pressure(0.1u"T")',
    ),
    Case(
        name="thermal_pressure",
        category="misc",
        plasmapy=lambda: thermal_pressure(_T, _n),
        julia_expr='PlasmaFormulary.thermal_pressure(1e6u"K", 1e19u"m^-3")',
    ),
    Case(
        name="plasma_beta",
        category="dimensionless",
        plasmapy=lambda: plasma_beta(_T, _n, _B),
        julia_expr='PlasmaFormulary.plasma_beta(1e6u"K", 1e19u"m^-3", 0.1u"T")',
    ),
]


KNOWN_DIFFERENCES: list[dict[str, str]] = [
    {
        "name": "alfven_speed_ion_number_density",
        "summary": (
            "PlasmaPy Alfven_speed includes electron mass when converting ion "
            "number density to mass density (rho = n_i*(m_i + Z*m_e)); "
            "PlasmaFormulary.jl's mass-number Alfven_speed form uses mass_number*mp "
            "without electron mass. Compare using explicit mass density for alignment."
        ),
    },
    {
        "name": "thermal_speed_conventions",
        "summary": (
            "Thermal speed definitions vary by convention (most probable, rms, mean "
            "magnitude) and dimensionality. PlasmaPy exposes `method`/`ndim`; "
            "PlasmaFormulary.jl has its own default. Cases must compare convention-aligned forms."
        ),
    },
]
