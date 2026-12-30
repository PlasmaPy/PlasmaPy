"""
Functionality for loading isotope data from
:file:`src/plasmapy/particles/data/isotopes.json`.
"""

__all__ = [
    "data_about_isotopes",
    "elements_with_isotopic_abundances",
    "isotope_obj_hook",
    "isotopes_by_element",
]

import json
import pkgutil
from collections import defaultdict
from functools import cache

import astropy.units as u

# this code was used to create the JSON file as per vn-ki on Matrix:
# https://matrix.to/#/!hkWCiyhQyxiYJlUtKF:matrix.org/
#    $1554667515670438wIKlP:matrix.org?via=matrix.org&via=cadair.com
#
# def _isotope_default(obj):
#     if isinstance(obj, u.Quantity):
#         return {
#             "unit": obj.unit.name,
#             "value": obj.value,
#         }
# with open("isotopes.json", "w") as f:
#     json.dump(_Isotopes, f, default=plasma_default, indent=2)


@cache
def _get_unit(name: str) -> u.UnitBase:
    """Return the unit with the given name, parsing each name only once."""
    return u.Unit(name)


def isotope_obj_hook(obj):
    """Provide an ``object_hook`` designed for `json.load` and `json.loads`."""
    return u.Quantity(obj["value"], _get_unit(obj["unit"])) if "unit" in obj else obj


#: Dictionary of isotope data.
data_about_isotopes = json.loads(
    pkgutil.get_data("plasmapy", "particles/data/isotopes.json"),  # ty:ignore[invalid-argument-type]
    object_hook=isotope_obj_hook,
)


def _element_of_isotope(isotope: str) -> str:
    """Return the symbol of the element for a key of `data_about_isotopes`."""
    return "H" if isotope in {"D", "T"} else isotope.split("-", maxsplit=1)[0]


#: Symbols of elements that have at least one isotope with an isotopic abundance.
elements_with_isotopic_abundances: frozenset[str] = frozenset(
    _element_of_isotope(isotope)
    for isotope, isotope_data in data_about_isotopes.items()
    if "abundance" in isotope_data
)


@cache
def isotopes_by_element() -> dict[str, tuple[str, ...]]:
    """
    Return the symbols of the known isotopes of each element, sorted by
    mass number.

    The returned `dict` is cached, so it must not be modified.
    """
    isotopes = defaultdict(list)
    for isotope in data_about_isotopes:
        if isotope != "n":  # the data include the free neutron
            isotopes[_element_of_isotope(isotope)].append(isotope)

    return {
        element: tuple(
            sorted(symbols, key=lambda s: data_about_isotopes[s]["mass number"])
        )
        for element, symbols in isotopes.items()
    }
