# GitHub workflow scripts

The [`.github/scripts`](.) directory contains custom scripts to perform
various checks and updates as part of the workflows located in
[`.github/workflows`](../workflows).

- [`authors_in_cff.py`](./authors_in_cff.py) — check that the authors of a pull request are included in [`CITATION.cff`](../../CITATION.cff)
- [`check_changelog_entry.py`](./check_changelog_entry.py) — check that a pull request has a valid changelog entry
- [`citation_updater.py`](./citation_updater.py) — update citation information prior to a release

## Tests

The tests of `check_changelog_entry.py` are in [`tests`](./tests). They are not run in continuous integration, so run them after changing the script. In the top-level directory of the repository, run:

```shell
uv run pytest .github/scripts/tests
```
