import json
import os
import warnings
from pathlib import Path

import numpy as np
import pytest
import requests

from plasmapy.utils.data.downloader import Downloader, _api_connection_established


@pytest.mark.parametrize(("status_code", "expected"), [(200, True), (403, False)])
def test_api_connection_established(
    status_code: int, *, expected: bool, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Test that only a successful response counts as a connection."""
    response = requests.Response()
    response.status_code = status_code
    monkeypatch.setattr(requests, "get", lambda *_args, **_kwargs: response)

    # Use __wrapped__ to bypass the cache, which other tests rely on
    assert _api_connection_established.__wrapped__() is expected


@pytest.mark.parametrize(
    ("github_actions", "expected"),
    [("true", "Bearer not-a-real-token"), (None, None)],
)
def test_api_connection_token(
    github_actions: str | None, expected: str | None, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Test that the connection check uses ``GH_TOKEN`` only in GitHub Actions."""
    sent_headers = {}

    def get(_url: str, *, headers: dict[str, str], **_kwargs) -> requests.Response:
        sent_headers.update(headers)
        response = requests.Response()
        response.status_code = 200
        return response

    monkeypatch.setattr(requests, "get", get)
    monkeypatch.setenv("GH_TOKEN", "not-a-real-token")
    if github_actions is None:
        monkeypatch.delenv("GITHUB_ACTIONS", raising=False)
    else:
        monkeypatch.setenv("GITHUB_ACTIONS", github_actions)

    assert _api_connection_established.__wrapped__() is True
    assert sent_headers.get("authorization") == expected


@pytest.mark.parametrize(
    "exception",
    [requests.exceptions.ConnectionError, requests.exceptions.ReadTimeout],
)
def test_api_connection_not_established(
    exception: type[Exception],
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Test that a failure to connect is reported without raising an exception."""

    def get(*_args, **_kwargs) -> None:
        raise exception("no connection")

    monkeypatch.setattr(requests, "get", get)

    assert _api_connection_established.__wrapped__() is False
    assert "Failed to connect to GitHub API" in capsys.readouterr().out


@pytest.mark.parametrize(
    ("url", "token_sent"),
    [
        ("https://api.github.com/rate_limit", True),
        ("https://raw.githubusercontent.com/PlasmaPy/PlasmaPy-data/main/a.txt", True),
        ("http://api.github.com/rate_limit", False),
        ("https://github.com/PlasmaPy/PlasmaPy", False),
        ("https://example.org/api.github.com/", False),
        ("https://api.github.com.example.org/", False),
        ("https://api.github.com@example.org/", False),
        ("https://example.org\\@api.github.com/", False),
    ],
)
def test_token_sent_only_to_github(
    url: str, *, token_sent: bool, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Test that the API token is not sent to hosts that do not need it."""
    sent_headers = {}

    def get(_url: str, *, headers: dict[str, str], **_kwargs) -> requests.Response:
        sent_headers.update(headers)
        response = requests.Response()
        response.status_code = 200
        return response

    monkeypatch.setattr(requests, "get", get)

    downloader = Downloader(directory=tmp_path, api_token="not-a-real-token")  # noqa: S106
    downloader._http_request(url)

    expected = "Bearer not-a-real-token" if token_sent else None
    assert sent_headers.get("authorization") == expected


@pytest.mark.parametrize(
    ("github_actions", "api_token", "expected"),
    [
        ("true", None, "Bearer from-environment"),
        ("true", "from-argument", "Bearer from-argument"),
        (None, None, None),
        (None, "from-argument", "Bearer from-argument"),
    ],
)
def test_token_from_environment(
    github_actions: str | None,
    api_token: str | None,
    expected: str | None,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Test that ``GH_TOKEN`` is used only in GitHub Actions."""
    sent_headers = {}

    def get(_url: str, *, headers: dict[str, str], **_kwargs) -> requests.Response:
        sent_headers.update(headers)
        response = requests.Response()
        response.status_code = 200
        response._content = b"data"
        return response

    monkeypatch.setattr(requests, "get", get)
    monkeypatch.setenv("GH_TOKEN", "from-environment")
    if github_actions is None:
        monkeypatch.delenv("GITHUB_ACTIONS", raising=False)
    else:
        monkeypatch.setenv("GITHUB_ACTIONS", github_actions)

    downloader = Downloader(directory=tmp_path, validate=False, api_token=api_token)
    downloader.get_file("data.txt")

    assert sent_headers.get("authorization") == expected


@pytest.mark.parametrize("validate", [True, False])
@pytest.mark.parametrize(
    "filename",
    [
        "",
        ".",
        "..",
        "../outside.txt",
        "..\\outside.txt",
        "subdirectory/file.txt",
        "/etc/hostname",
        "C:file.txt",
        "//example.org/file.txt",
        "https://example.org/file.txt",
        "RESOURCE_BLOB_SHA.json",
        "resource_blob_sha.json",
    ],
)
def test_get_file_invalid_filename(
    filename: str, *, validate: bool, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Test that paths and URLs are rejected before accessing files or the network."""

    def get(*_args, **_kwargs) -> None:
        pytest.fail("A request was sent for an invalid filename.")

    monkeypatch.setattr(requests, "get", get)

    # This file exists, so it would be returned if the path were allowed
    (tmp_path / "outside.txt").write_text("outside of the download directory")
    downloader = Downloader(directory=tmp_path / "downloads", validate=validate)

    with pytest.raises(ValueError, match="Invalid filename"):
        downloader.get_file(filename)


DATA_CONTENTS = b"data from the repository\n"
# Found with `git hash-object`
DATA_SHA = "979d11af166486f4955942cd84e06c79a498475d"
DATA_URL = "https://raw.githubusercontent.com/PlasmaPy/PlasmaPy-data/main/data.txt"


@pytest.fixture
def mock_repository(monkeypatch: pytest.MonkeyPatch) -> dict[str, tuple[int, bytes]]:
    """
    Replace requests to GitHub with responses for a repository with one file.

    Returns the status code and content of the response for each URL, which
    tests can change.
    """
    rate_limit = {"resources": {"core": {"limit": 60, "used": 0}}}
    contents = [{"name": "data.txt", "sha": DATA_SHA, "download_url": DATA_URL}]
    responses = {
        "https://api.github.com/rate_limit": (200, json.dumps(rate_limit).encode()),
        Downloader._API_BASE_URL: (200, json.dumps(contents).encode()),
        DATA_URL: (200, DATA_CONTENTS),
    }

    def get(url: str, **_kwargs) -> requests.Response:
        response = requests.Response()
        response.url = url
        response.status_code, response._content = responses[url]
        return response

    monkeypatch.setattr(requests, "get", get)
    return responses


def test_validated_download(
    tmp_path: Path, mock_repository: dict[str, tuple[int, bytes]]
) -> None:
    """Test that a valid file is downloaded once and then reused."""
    path = Downloader(directory=tmp_path).get_file("data.txt")
    assert path == tmp_path / "data.txt"
    assert path.read_bytes() == DATA_CONTENTS

    # The file would not match if it were downloaded again
    mock_repository[DATA_URL] = (200, b"different")
    assert Downloader(directory=tmp_path).get_file("data.txt") == path
    assert path.read_bytes() == DATA_CONTENTS


def test_download_with_wrong_contents(
    tmp_path: Path, mock_repository: dict[str, tuple[int, bytes]]
) -> None:
    """Test that a download that does not match the repository is not saved."""
    mock_repository[DATA_URL] = (200, b"tampered")

    with pytest.raises(ValueError, match="do not match"):
        Downloader(directory=tmp_path).get_file("data.txt")

    assert [path.name for path in tmp_path.iterdir()] == ["RESOURCE_BLOB_SHA.json"]


@pytest.mark.usefixtures("mock_repository")
@pytest.mark.parametrize("local_contents", [b"changed", None])
def test_changed_or_deleted_file_is_replaced(
    local_contents: bytes | None, tmp_path: Path
) -> None:
    """Test that a file is downloaded again if it was changed or deleted."""
    downloader = Downloader(directory=tmp_path)
    path = downloader.get_file("data.txt")

    if local_contents is None:
        path.unlink()
    else:
        path.write_bytes(local_contents)

    assert downloader.get_file("data.txt") == path
    assert path.read_bytes() == DATA_CONTENTS


@pytest.mark.usefixtures("mock_repository")
@pytest.mark.parametrize("same_contents", [True, False])
def test_download_while_file_in_use(
    *, same_contents: bool, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """
    Test downloading a file that cannot be replaced because another process
    has it open on Windows, which is an error only if its contents differ.
    """
    downloader = Downloader(directory=tmp_path)
    path = tmp_path / "data.txt"
    path.write_bytes(b"outdated")

    def replace(_self: Path, target: Path) -> None:
        if same_contents and target == path:
            # Imitate another process downloading the file at the same time
            path.write_bytes(DATA_CONTENTS)
        raise PermissionError

    monkeypatch.setattr(Path, "replace", replace)

    if same_contents:
        assert downloader.get_file("data.txt").read_bytes() == DATA_CONTENTS
    else:
        with pytest.raises(PermissionError):
            downloader.get_file("data.txt")

    assert not list(tmp_path.glob("*.tmp"))


@pytest.mark.parametrize("validate", [True, False])
@pytest.mark.parametrize(
    ("status_code", "exception"),
    [
        (403, requests.HTTPError),
        (404, ValueError),
        (429, requests.HTTPError),
        (500, requests.HTTPError),
    ],
)
def test_error_page_is_not_saved(
    status_code: int,
    exception: type[Exception],
    *,
    validate: bool,
    tmp_path: Path,
    mock_repository: dict[str, tuple[int, bytes]],
) -> None:
    """Test that the contents of an error page are not saved as data."""
    mock_repository[DATA_URL] = (status_code, b"error page")

    with pytest.raises(exception):
        Downloader(directory=tmp_path, validate=validate).get_file("data.txt")

    assert not (tmp_path / "data.txt").exists()


def in_ci() -> bool:
    """
    Determine whether the test is being run on CI by checking for a variable
    always set by GitHub
    """
    return "GITHUB_ACTIONS" in os.environ


@pytest.fixture(scope="module")
def downloader_validated(tmpdir_factory) -> Downloader:
    api_token = os.environ["GH_TOKEN"] if in_ci() else None

    # tmpdir_factory creates a session-scoped temporary directory
    # while the tmp_path variable is function scoped
    #
    # Making this a session-scope directory means that other tests
    # initialized with it should be able to access files if they are
    # already downloaded by another test
    path = tmpdir_factory.mktemp("data")

    return Downloader(directory=path, api_token=api_token)


@pytest.mark.network
@pytest.mark.skipif(
    not in_ci(),
    reason="Tests only use authenticated API calls when run in CI.",
)
def test_api_token(downloader_validated: Downloader) -> None:
    """
    Test whether the API connection is valid
    """
    limit, _used = downloader_validated._api_usage
    # API limit is 5000/hr for auth user accounts, 60/hr without auth
    assert limit >= 5000


@pytest.fixture(scope="module")
def downloader_unvalidated(tmpdir_factory) -> Downloader:
    path = tmpdir_factory.mktemp("unvalidated")

    return Downloader(directory=path, validate=False)


test_urls = [
    # Test with a page we know is up if the tests are running
    ("https://github.com/PlasmaPy/PlasmaPy", None),
    # Test with a known 404
    ("https://www.google.com/404", ValueError),
]


@pytest.mark.network
@pytest.mark.parametrize(("url", "expected"), test_urls)
def test_http_request(
    downloader_validated: Downloader,
    url: str,
    expected: Exception | None,
) -> None:
    """
    Test exceptions from http downloader
    """
    if expected is None:
        downloader_validated._http_request(url)
    else:
        with pytest.raises(expected):  # ty:ignore[invalid-argument-type]
            downloader_validated._http_request(url)


def test_blob_file(downloader_validated: Downloader) -> None:
    """
    Test the read and write blob file routines
    """
    # Add a key to the blob file dict
    test_str = "abc123"
    downloader_validated._blob_dict["test_key"] = test_str
    # Write it to the file
    downloader_validated._write_blobfile()

    # Change the key but don't write to file again
    downloader_validated._blob_dict["test_key"] = "not the same string"

    # Read from file and confirm value was restored
    downloader_validated._read_blobfile()
    assert downloader_validated._blob_dict["test_key"] == test_str


def test_failed_write_preserves_blob_file(tmp_path: Path) -> None:
    """Test that a write that fails does not corrupt the blob file."""
    downloader = Downloader(directory=tmp_path, validate=False)
    downloader._update_blob_entry("f1", local_sha="1")
    downloader._write_blobfile()

    downloader._blob_dict["f2"] = object()  # cannot be converted to JSON
    with pytest.raises(TypeError):
        downloader._write_blobfile()

    expected = {"f1": {"local_sha": "1", "repo_sha": None, "download_url": None}}
    assert Downloader(directory=tmp_path, validate=False)._blob_dict == expected


def test_blob_file_in_use(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """
    Test that the blob file is kept, and the temporary file is removed,
    if the blob file cannot be replaced because it is open on Windows.
    """
    downloader = Downloader(directory=tmp_path, validate=False)

    def replace(_self: Path, _target: Path) -> None:
        raise PermissionError

    monkeypatch.setattr(Path, "replace", replace)
    downloader._update_blob_entry("f1", local_sha="1")
    downloader._write_blobfile()

    assert list(tmp_path.iterdir()) == [downloader._blob_file]
    assert Downloader(directory=tmp_path, validate=False)._blob_dict == {}


def test_update_blob_entry(downloader_validated) -> None:
    """
    Test the logic in the _update_blob_entry function
    """
    dl = downloader_validated

    # Initialize with all None
    dl._update_blob_entry("f1")
    assert "f1" in dl._blob_dict
    assert dl._blob_dict["f1"]["local_sha"] is None
    assert dl._blob_dict["f1"]["repo_sha"] is None
    assert dl._blob_dict["f1"]["download_url"] is None

    dl._update_blob_entry("f1", local_sha="1", repo_sha="2", download_url="3")
    assert "f1" in dl._blob_dict
    assert dl._blob_dict["f1"]["local_sha"] == "1"
    assert dl._blob_dict["f1"]["repo_sha"] == "2"
    assert dl._blob_dict["f1"]["download_url"] == "3"


test_files = [
    # Test downloading a file
    ("NIST_PSTAR_aluminum.txt", None),
    # Test with a different file type
    ("plasmapy_logo.png", None),
    # Test an h5 file
    ("test.h5", None),
    # Test that trying to download a file that doesn't exist raises an
    # exception.
    ("not-a-real-file.txt", ValueError),
]


@pytest.mark.parametrize(
    "downloader",
    ["downloader_validated", "downloader_unvalidated"],
)
@pytest.mark.parametrize(("filename", "expected"), test_files)
@pytest.mark.network
def test_get_file(
    filename: str,
    expected: Exception | None,
    downloader: Downloader,
    request,
) -> None:
    """Test the get_file function."""
    # Get the downloader fixture based on the string name provided
    dl = request.getfixturevalue(downloader)

    # Silence warnings from files not found on the repository
    warnings.filterwarnings("ignore", category=UserWarning)

    filepath = dl._filepath(filename)

    if expected is not None:
        with pytest.raises(expected):  # ty:ignore[invalid-argument-type]
            dl.get_file(filename)
    else:
        # Download data (or check that it already exists)
        assert dl.get_file(filename) == filepath

        # Get the file again, already existing so it doesn't download it again
        assert dl.get_file(filename) == filepath


@pytest.mark.parametrize(
    "downloader",
    ["downloader_validated", "downloader_unvalidated"],
)
@pytest.mark.network
def test_get_local_only_file(downloader: Downloader, request) -> None:
    """
    Test various file retrieval modes
    """
    # Get the downloader fixture based on the string name provided
    dl = request.getfixturevalue(downloader)

    # Find the folder used to save files for this downloader
    tmp_path = dl._download_directory

    # Silence warnings from files not found on the repository
    warnings.filterwarnings("ignore", category=UserWarning)

    # Retrieve a local file that isn't on the remote
    # First create the file
    filename = "not_on_the_repo.txt"
    filepath = Path(tmp_path, filename)
    with filepath.open("w") as f:
        f.write("Not data")

    # Try getting it now that it exists but isn't in the blob file
    assert dl.get_file(filename) == filepath

    # Add it to the blob file
    dl._update_blob_entry(filename, local_sha="123")
    dl._write_blobfile()

    # Now try retrieving it again
    assert dl.get_file(filename) == filepath

    # Error is raised when a file isn't local or on the remote
    with pytest.raises(ValueError):
        dl.get_file("not_anywhere.txt")


@pytest.mark.network
def test_get_file_NIST_PSTAR_datafile(downloader_validated) -> None:
    """Test getting a particular file and checking for known contents"""
    # Silence warnings from files not found on the repository
    warnings.filterwarnings("ignore", category=UserWarning)

    # Download data (or check that it already exists)
    path = downloader_validated.get_file("NIST_PSTAR_aluminum.txt")

    arr = np.loadtxt(path, skiprows=7)
    np.testing.assert_allclose(
        arr[0, :], np.array([1e-3, 1.043e2]), rtol=1e-5, atol=1e-8
    )


@pytest.mark.skip(
    "This test fails intermittently, but should be un-skipped when "
    "updating the downloader.",
)
@pytest.mark.network
def test_at_most_one_api_call(downloader_validated) -> None:
    """
    Test that at most one API call is made over multiple queries
    """
    # Silence warnings from files not found on the repository
    warnings.filterwarnings("ignore", category=UserWarning)

    files = ["NIST_PSTAR_aluminum.txt", "plasmapy_logo.png", "test.h5"]

    _limit0, used0 = downloader_validated._api_usage

    for file in files:
        downloader_validated.get_file(file)

    _limit1, used1 = downloader_validated._api_usage

    assert used1 <= used0 + 1


@pytest.mark.network
def test_creating_another_downloader(downloader_validated) -> None:
    """
    Test creating a second downloader in the same directory.
    This will test reading in the existing blob file.
    """
    dl2 = Downloader(directory=downloader_validated._download_directory)

    filename = "NIST_PSTAR_aluminum.txt"
    filepath = dl2._filepath(filename)

    assert dl2.get_file(filename) == filepath


@pytest.mark.network
def test_ensure_update_blob_dict_runs(downloader_validated: Downloader) -> None:
    """
    Ensure the _update_blob_dict method gets run if it hasn't already.
    """
    # Only run this test if the downloader fixture hasn't already updated
    # form the repo (so tests remain limited to 1 api call)
    # It seems that sometimes this can happen, in which case this test
    # is necessary to cover that method
    if not downloader_validated._updated_blob_file_from_repo:
        if downloader_validated._api_is_rate_limited:
            pytest.skip("The rate limit of the GitHub API has been exceeded.")

        # Reset timer so it doesn't prevent a dict update
        downloader_validated._blob_dict["_timestamp"] = 0

        # Update the dict
        downloader_validated._update_repo_blob_dict()
