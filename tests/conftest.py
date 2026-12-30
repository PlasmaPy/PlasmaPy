"""Define pytest hooks that apply to all test modules."""

import pytest

from plasmapy.utils.data.downloader import _api_connection_established


def pytest_runtest_setup(item: pytest.Item) -> None:
    """
    Skip tests marked as ``network`` if there is no connection.

    The connection is checked only when a test that needs it is about to
    run, so no requests are made if these tests are deselected.
    """
    if (
        item.get_closest_marker("network") is not None
        and not _api_connection_established()
    ):
        pytest.skip("failed to connect to data repository")
