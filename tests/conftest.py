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
