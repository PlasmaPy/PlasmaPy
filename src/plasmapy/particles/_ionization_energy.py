"""
Functionality for loading ionization energy data from
:file:`src/plasmapy/particles/data/ionization_energy.json`.
"""

__all__ = [
    "data_about_ionization_energy",
    "ionization_energy_obj_hook",
]

import json
import pkgutil

import astropy.units as u

# Converting each value with `Quantity.to` is slow for thousands of
# values, so calculate the conversion factor only once.
_EV_TO_J: float = u.eV.to(u.J)


def ionization_energy_obj_hook(obj):
    """Provide an ``object_hook`` designed for `json.load` and `json.loads`."""
    return (
        u.Quantity(obj["ionization energy"] * _EV_TO_J, u.J)
        if "ionization energy" in obj
        else obj
    )


#: Dictionary of ionization energy data.
data_about_ionization_energy = json.loads(
    pkgutil.get_data("plasmapy", "particles/data/ionization_energy.json"),  # ty:ignore[invalid-argument-type]
    object_hook=ionization_energy_obj_hook,
)
