"""
Tests of the script that checks changelog entries of pull requests.

These tests are not run in continuous integration. After changing
:file:`.github/scripts/check_changelog_entry.py`, run them from the top-level
directory of the repository with::

    uv run pytest .github/scripts/tests
"""

import importlib.util
import json
import pathlib

import pytest

_ROOT = pathlib.Path(__file__).parents[3]
_SCRIPT = _ROOT / ".github" / "scripts" / "check_changelog_entry.py"

_spec = importlib.util.spec_from_file_location("check_changelog_entry", _SCRIPT)
assert _spec is not None
assert _spec.loader is not None
script = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(script)

_TYPES = ["feature", "doc", "bugfix"]


@pytest.mark.parametrize(
    ("labels", "files"),
    [
        ([], ["changelog/1198.doc.rst"]),
        ([], ["src/plasmapy/__init__.py", "changelog/1198.feature.rst"]),
        ([], ["changelog/1198.doc.1.rst", "changelog/1198.doc.2.rst"]),
        ([], ["changelog/1198.doc.rst", "changelog/README.rst"]),
        (["needs changelog entry"], ["changelog/1198.doc.rst"]),
        (["no changelog entry needed"], ["changelog/README.rst"]),
        (["no changelog entry needed"], ["changelog/1198.doc.rst"]),
        (
            ["no changelog entry needed", "needs changelog entry"],
            ["changelog/1198.doc.rst"],
        ),
    ],
)
def test_no_problems(labels, files) -> None:
    assert script.find_problems(1198, labels, files, _TYPES) == []


@pytest.mark.parametrize(
    ("labels", "files", "expected"),
    [
        ([], [], "No changelog entry"),
        ([], ["changelog/README.rst"], "No changelog entry"),
        ([], ["docs/changelog/1198.doc.rst"], "No changelog entry"),
        (["needs changelog entry"], ["README.md"], "No changelog entry"),
        ([], ["changelog/1199.doc.rst"], "does not begin with"),
        ([], ["changelog/11980.doc.rst"], "does not begin with"),
        ([], ["changelog/1198.docs.rst"], "invalid type"),
        ([], ["changelog/1198.doc"], "not a valid name"),
        ([], ["changelog/1198.doc.md"], "not a valid name"),
        ([], ["changelog/1198.rst"], "not a valid name"),
        ([], ["changelog/1198.doc.rst", "changelog/1198.x.rst"], "invalid type"),
        (["no changelog entry needed"], ["changelog/1199.doc.rst"], "does not begin"),
        (
            ["no changelog entry needed", "needs changelog entry"],
            [],
            "No changelog entry",
        ),
    ],
)
def test_problems(labels, files, expected) -> None:
    problems = script.find_problems(1198, labels, files, _TYPES)
    assert len(problems) == 1
    assert expected in problems[0]


@pytest.mark.parametrize(
    ("title", "labels", "expected"),
    [
        ("Bump actions/checkout from 6 to 7", [], True),
        ("Fix typo in docstring", [], True),
        ("Fixed a typo", [], True),
        ("[pre-commit.ci] pre-commit autoupdate", [], True),
        ("Fix hyperlinks prior to v2026.2.0 release", [], True),
        ("Fix broken link in contributor guide", [], True),
        ("Update bibliography entries", [], True),
        ("Update pre-commit hooks", [], True),
        ("Update release checklist after `v2026.2.0` release", [], True),
        ("Create pre-commit hook for bibtex-tidy", [], False),
        ("Fix linked particle lists", [], False),
        ("Fix typo in docstring", ["needs changelog entry"], False),
        ("Fix Alfvén speed", [], False),
        ("Don't bump numpy from 1 to 2", [], False),
    ],
)
def test_title_needs_no_entry(title, labels, expected) -> None:
    assert script.title_needs_no_entry(title, labels) is expected


@pytest.mark.parametrize(
    ("paths", "labels", "expected"),
    [
        (["AGENTS.md"], [], True),
        (["AGENTS.md", "CLAUDE.md", "GEMINI.md", ".gemini/settings.json"], [], True),
        (["docs/AGENTS.md", ".claude/skills/example/SKILL.md"], [], True),
        ([".github/copilot-instructions.md"], [], True),
        ([".github/labeler.yml", ".github/workflows/ci.yml"], [], True),
        ([".github/workflows/ci.yml", "AGENTS.md"], [], True),
        ([".github/workflows/ci.yml"], ["needs changelog entry"], False),
        ([".github/workflows/ci.yml", "noxfile.py"], [], False),
        ([".github/workflows/ci.yml", "changelog/1198.internal.rst"], [], False),
        (["docs/.github/example.yml"], [], False),
        ([".github_example/ci.yml"], [], False),
        ([".editorconfig"], [], True),
        ([".git-blame-ignore-revs"], [], True),
        ([".gitattributes"], [], True),
        ([".gitignore"], [], True),
        ([".mailmap"], [], True),
        ([".pre-commit-config.yaml"], [], True),
        ([".readthedocs.yml"], [], True),
        (["CITATION.cff"], [], True),
        (["CODEOWNERS"], [], True),
        (["_typos.toml"], [], True),
        (["codecov.yml"], [], True),
        (["uv.lock"], [], True),
        ([".readthedocs.yml", "CITATION.cff", ".github/labeler.yml"], [], True),
        (["CODEOWNERS"], ["needs changelog entry"], False),
        (["uv.lock", "pyproject.toml"], [], False),
        (["CITATION.cff", "src/plasmapy/__init__.py"], [], False),
        (["docs/uv.lock"], [], False),
        (["codecov_yml"], [], False),
        (["AGENTS.md"], ["needs changelog entry"], False),
        (["AGENTS.md", "noxfile.py"], [], False),
        (["AGENTS.md", "changelog/1198.doc.rst"], [], False),
        (["docs/OLD_AGENTS.md"], [], False),
        ([], [], False),
    ],
)
def test_only_changes_exempt_files(paths, labels, expected) -> None:
    assert script.only_changes_exempt_files(paths, labels) is expected


@pytest.fixture
def run_main(monkeypatch, tmp_path):
    """Run the script for a pull request without accessing the network."""

    def _run_main(
        files=(),
        *,
        title: str = "Add function",
        labels=(),
        author: str = "user",
        renamed_from=None,
    ) -> list[tuple[str, ...]]:
        calls = []

        def call_github_api(*args: str) -> str:
            calls.append(args)
            changes = [{"filename": f, "status": s} for f, s in files]
            for change in changes:
                if change["status"] == "renamed":
                    change["previous_filename"] = renamed_from
            return json.dumps([changes])

        pull_request = {
            "number": 1198,
            "title": title,
            "labels": [{"name": label} for label in labels],
            "user": {"login": author},
        }
        event_path = tmp_path / "event.json"
        event_path.write_text(json.dumps({"pull_request": pull_request}))
        monkeypatch.setenv("GITHUB_EVENT_PATH", str(event_path))
        monkeypatch.setenv("GITHUB_REPOSITORY", "PlasmaPy/PlasmaPy")
        monkeypatch.setattr(script, "call_github_api", call_github_api)
        monkeypatch.chdir(_ROOT)
        script.main()
        return calls

    return _run_main


def test_main_with_valid_entry(run_main) -> None:
    assert len(run_main([("changelog/1198.internal.rst", "added")])) == 1


def test_main_ignores_deleted_entry(run_main, capsys) -> None:
    with pytest.raises(SystemExit) as exc_info:
        run_main([("changelog/1198.internal.rst", "removed")])
    assert exc_info.value.code == 1
    output = capsys.readouterr().out
    assert output.startswith("::error title=Missing or invalid changelog entry::")
    assert output.count("\n") == 1  # newlines in the message must be escaped


@pytest.mark.parametrize(
    "kwargs", [{"labels": ["skip changelog checks"]}, {"author": "pre-commit-ci[bot]"}]
)
def test_main_skips_check(run_main, kwargs) -> None:
    assert run_main(**kwargs) == []


def test_main_passes_for_title(run_main, capsys) -> None:
    run_main([("README.md", "modified")], title="Fix typo")
    assert "The title shows" in capsys.readouterr().out


@pytest.mark.parametrize(
    "files",
    [
        [("AGENTS.md", "modified"), ("CLAUDE.md", "removed")],
        [(".github/labeler.yml", "modified"), (".github/old.yml", "removed")],
    ],
)
def test_main_passes_for_exempt_files(run_main, capsys, files) -> None:
    run_main(files)
    assert "No changelog entry is needed for the files" in capsys.readouterr().out


def test_main_validates_entry_with_github_files(run_main) -> None:
    with pytest.raises(SystemExit):
        run_main(
            [(".github/labeler.yml", "modified"), ("changelog/1.doc.rst", "added")]
        )


def test_main_needs_entry_if_other_file_is_deleted(run_main) -> None:
    with pytest.raises(SystemExit):
        run_main([("AGENTS.md", "modified"), ("noxfile.py", "removed")])


def test_main_needs_entry_if_other_file_is_renamed_to_agent_file(run_main) -> None:
    with pytest.raises(SystemExit):
        run_main([("AGENTS.md", "renamed")], renamed_from="noxfile.py")


def test_main_passes_if_agent_file_is_renamed(run_main) -> None:
    run_main([("AGENTS.md", "renamed")], renamed_from="CLAUDE.md")


def test_main_validates_entry_despite_title(run_main) -> None:
    with pytest.raises(SystemExit):
        run_main([("changelog/1199.doc.rst", "added")], title="Fix typo")
