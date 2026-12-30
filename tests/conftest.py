"""Define pytest hooks that apply to all test modules."""

import os

import pytest

from plasmapy.utils.data.downloader import _api_connection_established


def pytest_runtest_setup(item: pytest.Item) -> None:
    """
    Skip tests marked as ``network`` if there is no connection.

    These tests fail instead in GitHub Actions, since otherwise a
    continuous integration check could pass without running them.

    The connection is checked only when a test that needs it is about to
    run, so no requests are made if these tests are deselected.
    """
    if (
        item.get_closest_marker("network") is not None
        and not _api_connection_established()
    ):
        reason = "failed to connect to data repository"
        if os.getenv("GITHUB_ACTIONS") == "true":
            pytest.fail(reason)
        pytest.skip(reason)
