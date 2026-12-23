"""
Check that a pull request has a valid changelog entry.

Running this script reads the number, title, author, and labels of a pull
request from the JSON file at ``GITHUB_EVENT_PATH``, and gets the files that
it changes from GitHub. The script then does the following:

#. Pass if the author is an excluded bot or the pull request has the "skip
   changelog checks" label.
#. Pass if the pull request only changes instructions for AI agents.
#. Pass if there is no changelog entry and the title matches a pattern for
   minor or automated changes, such as "fix typo". Try to add the "no
   changelog entry needed" label to the pull request on GitHub.
#. Otherwise, check that there is at least one changelog entry, and that the
   name of each entry has the pull request number and a type of change from
   the towncrier configuration in :file:`pyproject.toml`. If the pull request
   has the "no changelog entry needed" label, check instead that there are no
   entries. The contents of entries are not checked.

The "needs changelog entry" label turns off steps 2 and 3. If a check fails,
the script prints an error message that is shown on GitHub and exits with a
status of 1.

This script must be run from the top-level directory of the repository. It
needs the GitHub CLI to be authenticated (e.g., with ``GH_TOKEN``), and
``GITHUB_REPOSITORY`` to be set to the owner and name of the repository.

This script is run by :file:`.github/workflows/changelog.yml` with the
version of Python that is preinstalled on GitHub's Ubuntu runners. To
keep the check fast, use only the standard library and the GitHub CLI.
"""

# /// script
# requires-python = ">=3.15"
# dependencies = []
# ///

# The metadata above is used by tools like `uv run`. The workflow runs this
# script with `python3`, which ignores the metadata and may be an older version
# of Python, so avoid features that are not in Python 3.12.

# The tests of this script are not run in continuous integration. After changing
# this script, run them from the top-level directory of the repository with:
#
#     uv run pytest .github/scripts/tests

# ruff: noqa: T201

import json
import os
import pathlib
import re
import subprocess
import sys
import tomllib
from collections.abc import Collection, Iterable

SKIP_CHECKS_LABEL = "skip changelog checks"
NO_ENTRY_LABEL = "no changelog entry needed"
NEEDS_ENTRY_LABEL = "needs changelog entry"

EXCLUDED_AUTHORS = {"pre-commit-ci[bot]"}

# Pull requests with titles that match any of these patterns do not need
# a changelog entry, unless they have the "needs changelog entry" label.
TITLE_PATTERNS = (
    r"^bump .* from .* to .*",
    r"^fix (broken )?(hyper)?links?\b",
    r"^update bibliography",
    r"^update pre-commit hooks",
    r"^update release checklist",
    r"fix(ed)? (a )?typos?",
    r"pre-commit autoupdate",
    r"typo fix",
    r"update changelog entries",
    r"update changelog prior to",
    r"upgrade uv\.lock",
)

# Pull requests that only change files with instructions for AI agents do
# not need a changelog entry, unless they have the "needs changelog entry"
# label.
AGENT_FILES_PATTERN = (
    r"(.*/)?(AGENTS|CLAUDE|GEMINI)\.md"
    r"|\.(agents|claude|codex|cursor|gemini)/.*"
    r"|\.github/(copilot-instructions\.md|instructions/.*)"
)

GUIDE_URL = (
    "https://docs.plasmapy.org/en/latest/contributing/changelog_guide.html"
    "#adding-a-changelog-entry"
)


def title_needs_no_entry(title: str, labels: Collection[str]) -> bool:
    """Check if the title shows that no changelog entry is needed."""
    return NEEDS_ENTRY_LABEL not in labels and any(
        re.search(pattern, title, flags=re.IGNORECASE) for pattern in TITLE_PATTERNS
    )


def only_changes_agent_files(paths: Collection[str], labels: Collection[str]) -> bool:
    """Check if all of the changed files are instructions for AI agents."""
    return (
        NEEDS_ENTRY_LABEL not in labels
        and bool(paths)
        and all(re.fullmatch(AGENT_FILES_PATTERN, path) for path in paths)
    )


def get_entries(files: Iterable[str]) -> list[str]:
    """Get the files that are changelog entries, even if they are misnamed."""
    return [file for file in files if re.match(r"changelog/\d", file)]


def find_problems(
    pr_number: int,
    labels: Collection[str],
    files: Iterable[str],
    types: Collection[str],
) -> list[str]:
    """
    Find problems with the changelog entries in a pull request.

    Parameters
    ----------
    pr_number : int
        The number of the pull request.

    labels : collection of str
        The labels of the pull request.

    files : iterable of str
        The paths of the files that the pull request adds or changes,
        not including files that it deletes.

    types : collection of str
        The allowed types of changelog entries.

    Returns
    -------
    list of str
        A description of each problem, which is empty if there are none.
    """
    entries = get_entries(files)

    if NO_ENTRY_LABEL in labels:
        if NEEDS_ENTRY_LABEL in labels:
            return [
                f"Remove either the {NO_ENTRY_LABEL!r} or {NEEDS_ENTRY_LABEL!r} label."
            ]
        if entries:
            return [
                (
                    f"The {NO_ENTRY_LABEL!r} label is set, but there are changelog "
                    f"entries: {', '.join(entries)}"
                )
            ]
        return []

    if not entries:
        return ["No changelog entry was found."]

    problems = []
    for entry in entries:
        match = re.fullmatch(r"changelog/(\d+)\.([a-z]+)(\.\d+)?\.rst", entry)
        if match is None:
            problems.append(f"{entry!r} is not a valid name for a changelog entry.")
            continue
        number, entry_type = match[1], match[2]
        if number != str(pr_number):
            problems.append(f"{entry!r} does not begin with the number {pr_number}.")
        if entry_type not in types:
            problems.append(f"{entry!r} has an invalid type: {entry_type!r}.")
    return problems


def call_github_api(*args: str) -> str:
    """Call GitHub's REST API with the GitHub CLI."""
    result = subprocess.run(  # noqa: S603
        ["gh", "api", *args],  # noqa: S607
        check=True,
        stdout=subprocess.PIPE,
        text=True,
    )
    return result.stdout


def get_changed_files(repo: str, pr_number: int) -> list[dict[str, str]]:
    """Get information about each file that a pull request changes."""
    endpoint = f"repos/{repo}/pulls/{pr_number}/files?per_page=100"
    pages = json.loads(call_github_api("--paginate", "--slurp", endpoint))
    return [file for page in pages for file in page]


def add_no_entry_label(repo: str, pr_number: int) -> None:
    """Try to add the label for pull requests that do not need a changelog entry."""
    try:
        call_github_api(
            f"repos/{repo}/issues/{pr_number}/labels",
            "-f",
            f"labels[]={NO_ENTRY_LABEL}",
        )
    except subprocess.CalledProcessError:
        # The token is read-only for pull requests from forks.
        print(f"Unable to add the {NO_ENTRY_LABEL!r} label.")


def get_changelog_types() -> list[str]:
    """Get the types of changelog entries from the towncrier configuration."""
    config = tomllib.loads(pathlib.Path("pyproject.toml").read_text(encoding="utf-8"))
    return [
        entry_type["directory"] for entry_type in config["tool"]["towncrier"]["type"]
    ]


def report_problems(pr_number: int, problems: list[str], types: list[str]) -> None:
    """Show the problems and how to fix them as an error on GitHub."""
    message = "\n".join(
        [
            *problems,
            "",
            (
                f"Changelog entries need names like changelog/{pr_number}.TYPE.rst, "
                f"where TYPE is one of: {', '.join(types)}."
            ),
            "Trivial changes like typo fixes do not need a changelog entry.",
            f"For details, see: {GUIDE_URL}",
        ]
    )
    # Escape the characters that have a special meaning in workflow commands.
    message = message.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
    print(f"::error title=Missing or invalid changelog entry::{message}")


def main() -> None:
    """Check the changelog entries of the pull request that triggered the workflow."""
    event_path = pathlib.Path(os.environ["GITHUB_EVENT_PATH"])
    pull_request = json.loads(event_path.read_text(encoding="utf-8"))["pull_request"]
    repo = os.environ["GITHUB_REPOSITORY"]
    pr_number = pull_request["number"]
    labels = {label["name"] for label in pull_request["labels"]}
    author = pull_request["user"]["login"]

    if author in EXCLUDED_AUTHORS:
        print(f"Skipping the changelog check for pull requests from {author}.")
        return

    if SKIP_CHECKS_LABEL in labels:
        print(f"Skipping because the {SKIP_CHECKS_LABEL!r} label is set.")
        return

    changes = get_changed_files(repo, pr_number)
    files = [file["filename"] for file in changes if file["status"] != "removed"]

    # Include deleted files and the former names of renamed files. Do not add
    # a label, since later commits might change other files.
    paths = {file["filename"] for file in changes}
    paths |= {file.get("previous_filename", file["filename"]) for file in changes}
    if only_changes_agent_files(paths, labels):
        print("No changelog entry is needed for changes to agent instructions.")
        return

    # Pull requests with the "no changelog entry needed" label must not have
    # a changelog entry, so validate any entries instead of adding the label.
    if not get_entries(files) and title_needs_no_entry(pull_request["title"], labels):
        print("The title shows that no changelog entry is needed.")
        if NO_ENTRY_LABEL not in labels:
            add_no_entry_label(repo, pr_number)
        return

    types = get_changelog_types()
    if problems := find_problems(pr_number, labels, files, types):
        report_problems(pr_number, problems, types)
        sys.exit(1)

    print("The changelog check passed.")


if __name__ == "__main__":
    main()
