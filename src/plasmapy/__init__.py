"""
An open source Python package for plasma research and education.

For more information about the software, please check out `PlasmaPy's
online documentation <https://docs.plasmapy.org>`__ or use
`plasmapy.online_help`.

For more information about the PlasmaPy community, please check out
`PlasmaPy's website <https://www.plasmapy.org>`__.
"""

__all__ = [
    "__citation__",
    "__version__",
    "analysis",
    "diagnostics",
    "dispersion",
    "formulary",
    "online_help",
    "particles",
    "plasma",
    "simulation",
    "utils",
]

# Defer importing subpackages until they are first used. This has no effect
# on versions of Python before 3.15.
__lazy_modules__ = ["plasmapy"]

import sys

from plasmapy import (
    analysis,
    diagnostics,
    dispersion,
    formulary,
    particles,
    plasma,
    simulation,
    utils,
)

try:
    try:
        from plasmapy._dev.scm_version import version
    except ImportError:
        from plasmapy._version import (
            version,
        )
except Exception:  # coverage: ignore  # noqa: BLE001
    version = "0.0.0"  # package is not installed

    import warnings

    warnings.warn(
        message=(
            "plasmapy.__version__ was not automatically generated, so "
            f"it was set to {version} instead. The installation may "
            "be broken."
        ),
        stacklevel=1,
        category=ImportWarning,
    )

    del warnings

__version__ = version
"""The version of PlasmaPy."""

del version


__citation__ = (
    "Instructions on how to cite and acknowledge PlasmaPy are provided "
    "in the online documentation at: "
    "https://docs.plasmapy.org/en/stable/about/citation.html"
)
"""Describes how to cite and acknowledge PlasmaPy in publications."""


def online_help(query: str) -> None:  # coverage: ignore
    """
    Open a search page in |PlasmaPy's documentation|, or another page
    that contains relevant online help.

    This function requires an active internet connection, and will open
    the page in the default web browser.

    Parameters
    ----------
    query : str
        The search query.
    """
    import webbrowser  # noqa: PLC0415
    from urllib.parse import urlencode  # noqa: PLC0415

    url = (
        "http://docs.plasmapy.org/en/stable/search.html?"
        "{}&check_keywords=yes&area=default"
    ).format(urlencode({"q": query}))

    if query.lower() in {"unit", "units", "quantity", "quantities"}:
        url = "http://docs.astropy.org/en/stable/units"

    webbrowser.open(url)


del sys
