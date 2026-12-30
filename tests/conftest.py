"""Define fixtures that are shared between test modules."""

import pytest

from plasmapy.utils.data.downloader import _api_connection_established


@pytest.fixture(scope="session")
def require_data_repository() -> None:
    """
    Skip a test if PlasmaPy's data repository cannot be reached.

    Because this check is in a fixture rather than in a `pytest.mark.skipif`
    condition, a request is made only by processes that run a test which
    needs the data repository, instead of whenever tests are collected.
    """
    if not _api_connection_established():
        pytest.skip("failed to connect to data repository")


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
