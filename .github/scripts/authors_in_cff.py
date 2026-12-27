"""Check that the authors of a PR are included in ``CITATION.cff``."""

# /// script
# requires-python = ">=3.14"
# dependencies = ["requests>=2.32"]
# ///

import logging
import os
import pathlib
import re
import sys

import requests

logging.basicConfig(level="INFO")

GITHUB_TOKEN = os.getenv("GITHUB_TOKEN")
PR_AUTHOR = os.getenv("PR_AUTHOR")
PR_NUMBER = os.environ["PR_NUMBER"]
REPO = os.environ["GITHUB_REPOSITORY"]

# Accounts of AI tools. Usernames ending in "[bot]" are also excluded.
excluded_authors = {"Copilot", "claude", "cursoragent", "sourcery-ai"}


# The authors of a commit include co-authors from "Co-authored-by" trailers,
# which are not provided by GitHub's REST API.
COMMIT_AUTHORS_QUERY = """
query($owner: String!, $name: String!, $number: Int!, $cursor: String) {
  repository(owner: $owner, name: $name) {
    pullRequest(number: $number) {
      commits(first: 100, after: $cursor) {
        pageInfo { hasNextPage endCursor }
        nodes { commit { authors(first: 100) { nodes { name user { login } } } } }
      }
    }
  }
}
"""


def get_commits_page(cursor: str | None) -> dict:
    """Get a page of up to 100 commits from the pull request."""
    owner, name = REPO.split("/")
    variables = {
        "owner": owner,
        "name": name,
        "number": int(PR_NUMBER),
        "cursor": cursor,
    }
    response = requests.post(
        "https://api.github.com/graphql",
        headers={"Authorization": f"Bearer {GITHUB_TOKEN}"},
        json={"query": COMMIT_AUTHORS_QUERY, "variables": variables},
        timeout=15,
    )
    response.raise_for_status()
    result = response.json()

    # GraphQL errors are reported in responses with a successful status code.
    if result.get("errors"):
        msg = f"GitHub's GraphQL API returned errors: {result['errors']}"
        raise RuntimeError(msg)

    return result["data"]["repository"]["pullRequest"]["commits"]


def warn_about_unlinked_authors(names: set[str]) -> None:
    """Show a warning on GitHub with names that have no GitHub username."""
    excluded_names = {author.lower() for author in excluded_authors}
    unlinked = sorted(
        name
        for name in names
        if name.lower() not in excluded_names and not name.endswith("[bot]")
    )

    if not unlinked:
        return

    msg = (
        "The email addresses of these commit authors are not linked to a GitHub "
        f"account: {', '.join(unlinked)}. Please check that they are included in "
        "CITATION.cff."
    )

    # Escape the characters that have a special meaning in workflow commands.
    msg = msg.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
    print(f"::warning title=Unlinked commit authors::{msg}")  # noqa: T201


def get_pr_authors() -> list[str]:
    """Get the usernames of the pull request's opener, authors, and co-authors."""
    # The user for a commit author is null if the author's email address is
    # not linked to a GitHub account, so always include whoever opened the
    # pull request.
    authors = {PR_AUTHOR} if PR_AUTHOR else set()
    unlinked_names = set()

    # The commits are split across multiple pages for large pull requests.
    cursor = None
    has_next_page = True
    while has_next_page:
        commits = get_commits_page(cursor)
        for node in commits["nodes"]:
            for author in node["commit"]["authors"]["nodes"]:
                if author["user"]:
                    authors.add(author["user"]["login"])
                else:
                    unlinked_names.add(author["name"])
        cursor = commits["pageInfo"]["endCursor"]
        has_next_page = commits["pageInfo"]["hasNextPage"]

    warn_about_unlinked_authors(unlinked_names)

    return sorted(
        author for author in authors - excluded_authors if not author.endswith("[bot]")
    )


def find_missing_github_usernames(authors: list[str]) -> list[str]:
    """Verify that all authors of a PR are included in :file:`CITATION.cff`."""
    with pathlib.Path("CITATION.cff").open() as file:
        aliases = set(re.findall(r"^[\s-]*alias:\s*(\S+)", file.read(), re.MULTILINE))
    return [author for author in authors if author not in aliases]


def main() -> None:
    """Check that all authors are included in CITATION.cff."""
    authors = get_pr_authors()
    missing_github_usernames = find_missing_github_usernames(authors)

    if not missing_github_usernames:
        msg = (
            f"The authors of pull request {PR_NUMBER} for {REPO} are: "
            f"{', '.join(sorted(authors))}. All authors are included "
            "in CITATION.cff. ✅️"
        )
        logging.info(msg)  # noqa: LOG015
        sys.exit(0)

    branch = os.getenv("GITHUB_HEAD_REF")
    username = missing_github_usernames[0]

    instructions_to_add_author = f"""

⚠️ To ensure that you get credit for your contribution, please add the
following authors to CITATION.cff: {", ".join(missing_github_usernames)!r}

This file can be edited at:

🔗️ https://github.com/{username}/PlasmaPy/edit/{branch}/CITATION.cff

Each entry should be of the form:

- given-names: <given names>
  family-names: <family names>
  affiliation: <affiliation>
  orcid: https://orcid.org/<ORCiD number>
  alias: {username}

All fields are optional except "alias", which is the GitHub username.

🏷️ We encourage all contributors to sign up for an ORCID iD: a unique,
persistent identifier used by researchers, authors, and open source
contributors. Sign up at: https://orcid.org/register

Thank you for contributing! 🌱️
"""

    logging.info(instructions_to_add_author)  # noqa: LOG015
    sys.exit(1)


if __name__ == "__main__":
    main()
