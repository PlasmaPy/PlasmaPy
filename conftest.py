"""Adds custom functionality to pytest."""

import os
import socket
from collections.abc import Generator
from typing import NoReturn

import pytest
from hypothesis import Verbosity, settings

settings.register_profile("ci", max_examples=1000)
settings.register_profile("dev", max_examples=10)
settings.register_profile("debug", max_examples=10, verbosity=Verbosity.verbose)
settings.load_profile(os.getenv("HYPOTHESIS_PROFILE", "default"))

collect_ignore = ["noxfile.py"]

# Force MPL to use non-gui backends for testing.
try:
    import matplotlib as mpl
except ImportError:
    pass
else:
    if "PLASMAPY_PLOT_TESTS" not in os.environ:
        mpl.use("Agg")


def _block_network(*_args: object, **_kwargs: object) -> NoReturn:
    """Raise an exception instead of looking up the address of a host."""
    raise RuntimeError(
        "A test attempted to use the network. Use local data or mock the "
        "request, or decorate the test with @pytest.mark.network if it needs "
        "an internet connection."
    )


@pytest.hookimpl(wrapper=True)
def pytest_runtest_protocol(item: pytest.Item) -> Generator[None, object, object]:
    """
    Prevent tests from using the network unless they are marked ``network``.

    This is a hook rather than a fixture so that it also applies while
    fixtures with a scope broader than a function are being set up. It
    does not apply to new processes started by a test.
    """
    if item.get_closest_marker("network") is not None:
        return (yield)

    with pytest.MonkeyPatch.context() as monkeypatch:
        monkeypatch.setattr(socket, "getaddrinfo", _block_network)
        return (yield)
