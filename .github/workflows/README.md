# GitHub workflows

The [`.github/workflows`](.) directory contains [YAML] files that describe the [GitHub Actions] workflows used for during PlasmaPy development, including for continuous integration (CI) checks on pull requests (PRs).

## Workflows

### CI

- [`ci.yml`](./ci.yml) — perform standard continuous integration (CI) checks on PRs
- [`ci-comprehensive.yml`](./ci-comprehensive.yml) — run comprehensive tests, including tests that need an internet connection
- [`ci-network.yml`](./ci-network.yml) — run tests that need an internet connection on PRs that change relevant files
- [`ci-notebooks.yml`](./ci-notebooks.yml) — execute the example notebooks on PRs that change relevant files or are labeled with "re-execute notebooks"
- [`upstream-tests.yml`](./upstream-tests.yml) — test against unreleased versions of upstream dependencies to find breaking changes before they make their way into a release
- [`upstream-docs.yml`](./upstream-docs.yml) — build documentation against unreleased versions of upstream dependencies
- [`linkcheck.yml`](./linkcheck.yml) — check the documentation for broken hyperlinks

### Maintenance and triage

- [`bump-minimum-dependencies.yml`](./bump-minimum-dependencies.yml) — create a PR to bump the minimum allowed versions of dependencies
- [`upgrade-uv-lock.yml`](./upgrade-uv-lock.yml) — update the locked Python environments used in CI
- [`update-notebooks.yml`](./update-notebooks.yml) — execute the example notebooks each month, and create a PR if their stored outputs are outdated
- [`copilot-setup-steps.yml`](./copilot-setup-steps.yml) — set up the development environment for GitHub Copilot's cloud agent

### Release process

- [`create-release-issue.yml`](./create-release-issue.yml) — trigger manually to create an issue containing the [release checklist](../content/release-checklist.md)
- [`prepare-release-pr.yml`](./prepare-release-pr.yml) — trigger manually to prepare the repository for a release
- [`publish-to-pypi.yml`](./publish-to-pypi.yml) — automatically perform the official release to the Python Package Index (PyPI) after performing a release on GitHub

### Quality assurance

- [`changelog.yml`](./changelog.yml) — verify that a valid changelog entry exists, unless a PR is labeled with "no changelog entry needed", has a title for a minor or automated change (e.g., "Fix typo"), or only changes files in `.github/`, repository configuration files (e.g., `.pre-commit-config.yaml`), and instructions for AI agents (e.g., `AGENTS.md`)
- [`check-author-included.yml`](./check-author-included.yml) — verify that the author of a PR is included in [`CITATION.cff`](../../CITATION.cff)
- [`installability.yml`](./installability.yml) – test package installation from official channels
- [`pyhc-actions.yml`](./pyhc-actions.yml) – check for interoperability with the Python in Heliophysics Community (PyHC) environment

### Triage

- [`comment-on-pr.yml`](./comment-on-pr.yml) — comment on PRs with information on how to contribute
- [`labeler.yml`](./labeler.yml) — add labels to PRs
- [`stale.yml`](./stale.yml) — close issues and PRs that have been inactive for a very long time
- [`unlabel-pr-after-merge.yml`](./unlabel-pr-after-merge.yml) — remove certain labels from PRs after merging

[github actions]: https://docs.github.com/en/actions
[yaml]: https://en.wikipedia.org/wiki/YAML
