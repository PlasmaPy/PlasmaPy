"""Test how tests are run with and without the ``network`` marker."""

import socket

import pytest
import requests

from tests import conftest


@pytest.fixture(scope="module")
def error_during_module_setup() -> str:
    """Return the error from using the network in a module-scoped fixture."""
    with pytest.raises(RuntimeError) as exc_info:
        socket.getaddrinfo("example.org", 443)
    return str(exc_info.value)


def test_network_is_blocked_without_marker() -> None:
    """Test that a request fails in a test without the ``network`` marker."""
    with pytest.raises(RuntimeError, match=r"pytest\.mark\.network"):
        requests.get("https://example.org", timeout=10)


def test_network_is_blocked_during_fixture_setup(
    error_during_module_setup: str,
) -> None:
    """Test that the network is blocked while broader fixtures are set up."""
    assert "pytest.mark.network" in error_during_module_setup


@pytest.mark.network
def test_network_is_available_with_marker() -> None:
    """Test that the ``network`` marker allows a test to use the network."""
    assert socket.getaddrinfo("api.github.com", 443)


@pytest.mark.parametrize(
    ("github_actions", "outcome"),
    [("true", pytest.fail.Exception), (None, pytest.skip.Exception)],
)
def test_network_test_without_connection(
    github_actions: str | None,
    outcome: type[BaseException],
    request: pytest.FixtureRequest,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Test that without a connection, a test with the ``network`` marker
    fails in GitHub Actions and is skipped elsewhere.
    """
    monkeypatch.setattr(conftest, "_api_connection_established", lambda: False)
    if github_actions is None:
        monkeypatch.delenv("GITHUB_ACTIONS", raising=False)
    else:
        monkeypatch.setenv("GITHUB_ACTIONS", github_actions)

    request.node.add_marker("network")
    with pytest.raises(outcome, match="failed to connect"):
        conftest.pytest_runtest_setup(request.node)
