# /// script
# requires-python = ">=3.12"
# dependencies = ["nox", "nox-uv", "uv"]
# ///

"""
Nox is an automation tool used by PlasmaPy to run tests, build
documentation, and perform other checks. Nox sessions are defined in
noxfile.py.

Running `nox` without arguments will run tests with the version of
Python that `nox` is installed under, skipping slow tests and tests that
need an internet connection. To invoke a nox session, enter the
top-level directory of this repository and run `nox -s "<session>"`,
where <session> is replaced with the name of the session. To list
available sessions, run `nox -l`.

The tests can be run with the following options:

* "all": run all tests
* "skipslow": run tests, except tests decorated with `@pytest.mark.slow`
  or `@pytest.mark.network`
* "cov": run tests with code coverage checks, except tests decorated
  with `@pytest.mark.network`
* "network": run only tests decorated with `@pytest.mark.network`, which
  need an internet connection
* "lowest-direct" : run all tests with lowest versions of direct dependencies
* "lowest-direct-skipslow" : run the same tests as "skipslow" with lowest versions of direct dependencies

Doctests are run separately from other tests, in the ``doctests``
session, and only for the most recent versions of Python and
PlasmaPy dependencies.
Some of the checks require the most recent supported version of Python
to be installed.

Nox documentation: https://nox.thea.codes
"""

import datetime
import os
import pathlib
import re
import shutil
import sys

import nox
import nox.command
import nox_uv

# SPEC 0 indicates that scientific Python packages should support
# versions of Python that have been released in the last 3 years, or
# equivalently the most three recently released versions of Python.
# The minimum version of Python should be incremented immediately
# following the first release after October of each year.

SUPPORTED_PYTHON_VERSIONS: tuple[str, ...] = ("3.12", "3.13", "3.14", "3.15")
SUPPORTED_OPERATING_SYSTEMS: tuple[str, ...] = ("linux", "macos", "windows")

MAXPYTHON = max(SUPPORTED_PYTHON_VERSIONS)
MINPYTHON = min(SUPPORTED_PYTHON_VERSIONS)

ROOT_DIR = pathlib.Path(__file__).parent

CURRENT_PYTHON = f"{sys.version_info.major}.{sys.version_info.minor}"

# Define what sessions get run when running `nox` without a session

DEFAULT_TEST_PYTHON = (
    CURRENT_PYTHON if CURRENT_PYTHON in SUPPORTED_PYTHON_VERSIONS else MAXPYTHON
)

nox.options.sessions = [f"tests-{DEFAULT_TEST_PYTHON}(skipslow)"]

# The documentation should be build always using the same version of
# Python, which should be the latest version of Python supported by Read
# the Docs. Because Read the Docs takes some time to support new
# releases of Python, DOCPYTHON should stay independent of MAXPYTHON.
# Changing DOCPYTHON also requires updating .readthedocs.yml and the
# GitHub workflows for building the documentation.

DOCPYTHON = "3.14"

nox.options.default_venv_backend = "uv"

UV_SYNC = ("uv", "sync", "--no-progress", "--frozen")

RUNNING_ON_CI: bool = os.getenv("CI") is not None
RUNNING_ON_RTD: bool = os.getenv("READTHEDOCS") is not None


def _create_lockfile_pr_message(uv_output: str, session: nox.Session) -> None:
    """
    Create the pull request message during requirements updates.

    This function copies a GitHub flavored Markdown template to a new
    file and appends a table containing the updated requirements, with
    links to the corresponding PyPI pages. This file is then used as the
    body of the pull request message used in the workflow for updating
    requirements.

    ⚠️ This function requires that `uv.lock` existed before
    `uv lock --upgrade` was run.

    Parameters
    ----------
    uv_output : str
        The multi-line output of ``session.run(..., silent=True)``.

    session : nox.Session
        The Nox session, which is used to issue a warning for each line
        of ``uv_output`` that is not added to the table.
    """
    pr_template = pathlib.Path(
        ROOT_DIR / "./.github/content/upgrade-uv-lock-pr-template.md",
    )
    pr_message = pathlib.Path(ROOT_DIR / "./.github/content/upgrade-uv-lock-pr-body.md")

    shutil.copy(pr_template, pr_message)

    preamble = [
        "",
        "| package | old version | new version |",
        "| :-----: | :---------: | :---------: |",
    ]

    lines = []
    for line in uv_output.splitlines():
        if line.startswith("Resolved") or not line:
            continue

        if not line.startswith("Updated"):
            session.warn(f"Line not added to table: {line}")
            continue

        try:
            # An example line is "Updated nbsphinx v0.9.6 -> v0.9.7"
            _, package_name_, old_version_, _, new_version_ = line.strip().split()
        except ValueError:
            session.warn(f"Line not added to table: {line}:")
            continue

        old_version = f"{old_version_.removeprefix('v')}"
        new_version = f"{new_version_.removeprefix('v')}"

        pypi_link = f"https://pypi.org/project/{package_name_}/{new_version}"
        package_name = f"[`{package_name_}`]({pypi_link})"

        lines.append(f"| {package_name} | `{old_version}` | `{new_version}` |")

    table_of_package_upgrades = "\n".join(preamble + lines)
    with pr_message.open(mode="a") as file:
        file.write(table_of_package_upgrades)


@nox.session
def lock(session: nox.Session) -> None:
    """
    Upgrade Python environments used in CI, with a dependency cooldown.

    This session upgrades uv.lock: the cross-platform lockfile that
    defines the exact Python environments used when running tests,
    building documentation, and performing continuous integration (CI)
    checks.

    When run in CI, this session generates a file that contains the pull
    request message for the GitHub workflow that uses this session
    (:file:`.github/workflows/upgrade-uv-lock.yml`).
    """
    uv_lock = (
        "uv",
        "lock",
        "--upgrade",
        "--no-progress",
        *session.posargs,
    )
    try:
        # Use session.run() with silent=True to return the command output
        uv_output: str | bool | None = session.run(*uv_lock, silent=RUNNING_ON_CI)
    except nox.command.CommandFailed:
        session.error(
            "⚠️ Unable to update uv.lock. If uv.lock has a git merge "
            "conflict, replace it with the version from the base branch "
            "and regenerate it by running "
            "`git checkout upstream/main -- uv.lock` (using the name of "
            "your remote for PlasmaPy/PlasmaPy) and then `uv lock`. "
            "Then run this session again"
        )

    if RUNNING_ON_CI and isinstance(uv_output, str):
        session.log(uv_output)
        _create_lockfile_pr_message(uv_output=uv_output, session=session)


@nox.session
def validate_lockfile(session: nox.Session) -> None:
    """
    Ensure that uv.lock is consistent with pyproject.toml.

    This check is normally performed locally when running pre-commit or
    prek. Because pre-commit.ci blocks network access, this check is
    instead done in CI via a GitHub workflow that calls this session.

    In CI, this session fails if uv.lock is out of date. When run
    locally, this session updates uv.lock if it is out of date.
    """
    uv_lock_check = ("uv", "lock", "--check", "--no-progress")

    if RUNNING_ON_CI:
        try:
            session.run(*uv_lock_check)
        except nox.command.CommandFailed:
            session.error(
                "The Python environments in file 'uv.lock' are inconsistent "
                "with the requirements defined in 'pyproject.toml'. "
                "After installing Nox, this problem can be fixed by running "
                "`nox -s validate_lockfile` in the top-level directory of "
                "your clone of PlasmaPy, and then pushing the updated "
                "'uv.lock' to GitHub.",
            )
        return

    try:
        session.run(*uv_lock_check, silent=True)
    except nox.command.CommandFailed:
        pass
    else:
        session.log("✅ File 'uv.lock' is consistent with 'pyproject.toml'.")
        return

    try:
        session.run("uv", "lock", "--no-progress")
    except nox.command.CommandFailed:
        session.error(
            "File 'uv.lock' could not be updated because the requirements "
            "defined in 'pyproject.toml' could not be resolved.",
        )

    session.log(
        "🔄 File 'uv.lock' has been updated for consistency with the "
        "requirements defined in 'pyproject.toml'.",
    )


# Define pytest flags that are only sometimes used. Define flags that
# are always used in tool.pytest.addopts in pyproject.toml instead of
# noxfile.py, since that allows users to run `pytest` and get
# the same behavior.

WITH_DOCTESTS: tuple[str, ...] = ("--doctest-modules", "--doctest-continue-on-failure")

WITH_COVERAGE: tuple[str, ...] = (
    "--cov=plasmapy",
    "--cov-report=xml",
    "--cov-config=pyproject.toml",
    "--cov-append",
    "--cov-report",
    "xml:coverage.xml",
)

REPORT_WARNINGS_ONCE = ("-W", "once")

# If pytest is given multiple -m flags, then it uses only the last one, so
# conditions on markers must be combined into a single expression.

SKIP_SLOW_AND_NETWORK: tuple[str, ...] = ("-m", "not slow and not network")
SKIP_NETWORK: tuple[str, ...] = ("-m", "not network")
ONLY_NETWORK: tuple[str, ...] = ("-m", "network")

test_specifiers: list[nox._parametrize.Param] = [
    nox.param("run all tests", id="all"),
    nox.param("skip slow tests", id="skipslow"),
    nox.param("with code coverage", id="cov"),
    nox.param("network", id="network"),
    nox.param("lowest-direct", id="lowest-direct"),
    nox.param("lowest-direct-skipslow", id="lowest-direct-skipslow"),
]


@nox.session(python=SUPPORTED_PYTHON_VERSIONS)
@nox.parametrize("test_specifier", test_specifiers)
def tests(session: nox.Session, test_specifier: nox._parametrize.Param) -> None:
    """Run tests with pytest."""
    options: list[str] = []

    if test_specifier in {"skip slow tests", "lowest-direct-skipslow"}:
        options += SKIP_SLOW_AND_NETWORK

    if test_specifier == "with code coverage":
        options += WITH_COVERAGE
        options += SKIP_NETWORK

    if test_specifier == "network":
        options += ONLY_NETWORK

    # There may be some warnings that got fixed later with the oldest
    # allowed versions of dependencies
    if test_specifier in {"lowest-direct", "lowest-direct-skipslow"}:
        options += REPORT_WARNINGS_ONCE

    if gh_token := os.getenv("GH_TOKEN"):
        session.env["GH_TOKEN"] = gh_token

    match test_specifier:
        case "lowest-direct" | "lowest-direct-skipslow":
            session.install(
                ".",
                "--resolution=lowest-direct",
                # Use the oldest h5py with a wheel for this Python version,
                # since building h5py from source requires HDF5.
                "--only-binary=h5py",
                "--group=test",
            )
        case _:
            # From https://nox.thea.codes/en/stable/cookbook.html#using-a-lockfile
            # If we separate out the lowest-direct tests, then we can use
            # @nox_uv.session for tests too.
            session.run_install(
                *UV_SYNC,
                # The default dev group includes docs, which does not
                # support the oldest version of Python that we test.
                "--no-default-groups",
                "--group=test",
                f"--python={session.virtualenv.location}",
                env={"UV_PROJECT_ENVIRONMENT": session.virtualenv.location},
            )

    session.run("pytest", *options, *session.posargs)


@nox_uv.session(python=MAXPYTHON, uv_groups=["test"])
def doctests(session: nox.Session) -> None:
    """
    Run doctests separately from other tests.

    Doctests are only run with the most recent versions of Python and
    other dependencies because there may be subtle differences in the
    output between different versions of Python, NumPy, and Astropy.
    """
    if gh_token := os.getenv("GH_TOKEN"):
        session.env["GH_TOKEN"] = gh_token

    # Include the test helpers, whose docstrings contain doctests
    # that were previously collected along with the other tests.
    session.run(
        "pytest",
        *WITH_DOCTESTS,
        "src/plasmapy",
        "tests/_helpers/pytest_helpers.py",
        *session.posargs,
    )


@nox_uv.session(python=MAXPYTHON, uv_groups=["test"])
@nox.parametrize(
    ["package"],
    [
        nox.param("numpy", id="numpy"),
        nox.param("astropy", id="astropy"),
        nox.param("pandas", id="pandas"),
        nox.param("xarray", id="xarray"),
        nox.param("https://github.com/lmfit/lmfit-py", id="lmfit"),
    ],
)
def test_upstream(session: nox.Session, package: str) -> None:
    """
    Run tests against the development branch of an upstream dependency.

    Testing against unreleased versions of upstream dependencies helps
    us catch problems before they make it into an official release.
    Tests that need an internet connection are skipped.
    """
    if package.startswith("https"):
        session.install(f"git+{package}")
    else:
        session.run_install(
            "uv",
            "pip",
            "install",
            "--upgrade",
            package,
            env={
                "UV_INDEX": "https://pypi.anaconda.org/scientific-python-nightly-wheels/simple",
                "UV_INDEX_STRATEGY": "unsafe-best-match",
                "UV_PRERELEASE": "allow",
            },
        )
        session.run("uv", "pip", "show", package)

    session.run("pytest", *SKIP_NETWORK, *session.posargs)


if RUNNING_ON_RTD:
    rtd_output_path = pathlib.Path(os.environ.get("READTHEDOCS_OUTPUT")) / "html"  # ty:ignore[invalid-argument-type]
    rtd_output_path.mkdir(parents=True, exist_ok=True)
    doc_build_dir = str(rtd_output_path)
else:
    doc_build_dir = "docs/build/html"

SPHINX_BASE_COMMAND: list[str] = [
    "sphinx-build",
    "docs/source",
    doc_build_dir,
    "--nitpicky",
    "--quiet",
    "--keep-going",
]

if not RUNNING_ON_RTD:
    SPHINX_BASE_COMMAND.extend(["--fail-on-warning"])

BUILD_HTML: tuple[str, ...] = ("--builder", "html")
CHECK_HYPERLINKS: tuple[str, ...] = ("--builder", "linkcheck")

DOC_TROUBLESHOOTING_MESSAGE = """

📘 Tips for troubleshooting common documentation build failures are in
PlasmaPy's documentation guide at:

🔗 https://docs.plasmapy.org/en/latest/contributing/doc_guide.html#troubleshooting
"""


@nox_uv.session(python=DOCPYTHON, uv_groups=["docs"])
def docs(session: nox.Session) -> None:
    """
    Build documentation with Sphinx.

    This session may require installation of pandoc and graphviz.

    Configuration file: docs/source/conf.py
    """
    if RUNNING_ON_CI:
        session.log(DOC_TROUBLESHOOTING_MESSAGE)

    # Can we use pixi or conda to install graphviz and pandoc if they
    # are not installed?

    session.run_install("dot", "-V", external=True)
    session.run_install("pandoc", "--version", external=True)

    session.run(*SPHINX_BASE_COMMAND, *BUILD_HTML, *session.posargs)

    landing_page = pathlib.Path(doc_build_dir) / "index.html"
    if landing_page.exists():
        session.log(f"The documentation may be previewed at {landing_page}")
    else:
        session.error(f"Documentation preview landing page not found: {landing_page}")


@nox_uv.session(python=DOCPYTHON, uv_groups=["docs"])
def notebooks(session: nox.Session) -> None:
    """
    Execute example notebooks and compare them to their stored outputs.

    By default, this session fails only if a notebook raises an exception.
    To also fail if stored outputs are outdated, run
    `nox -s notebooks -- --check`. To update missing or outdated outputs,
    run `nox -s notebooks -- --write`. To select notebooks, add the paths
    of files or directories after `--`.
    """
    session.run("python", "tools/execute_notebooks.py", *session.posargs)


@nox_uv.session(python=DOCPYTHON, uv_groups=["docs"])
def htmlzip(session: nox.Session) -> None:
    """Bundle documentation build into a zip file on Read the Docs."""
    if not RUNNING_ON_RTD:
        session.error("This session must be run on Read the Docs.")

    html_build_dir = pathlib.Path(doc_build_dir)
    html_landing_page = (html_build_dir / "index.html").resolve()
    READTHEDOCS_OUTPUT = html_build_dir.parent
    if not html_landing_page.exists():
        session.error(
            f"No documentation build found at: {html_landing_page}\n"
            f"It appears the documentation has not been built.",
        )

    command = [
        "sphinx-build",
        "--show-traceback",
        "--doctree-dir",
        f"{html_build_dir / '.doctrees'}",
        "--builder",
        "singlehtml",
        "--define",
        "language=en",
        "./docs/source",  # source directory
        f"{READTHEDOCS_OUTPUT / 'htmlzip'}",  # output directory
    ]
    session.run(*command)

    # now build the zip file
    READTHEDOCS_PROJECT = os.environ.get("READTHEDOCS_PROJECT")
    READTHEDOCS_LANGUAGE = os.environ.get("READTHEDOCS_LANGUAGE")
    READTHEDOCS_VERSION = os.environ.get("READTHEDOCS_VERSION")

    # mimic RTD default naming convention
    zip_name = f"{READTHEDOCS_PROJECT}-{READTHEDOCS_LANGUAGE}-{READTHEDOCS_VERSION}.zip"

    cwd = pathlib.Path.cwd()
    session.chdir(f"{READTHEDOCS_OUTPUT / 'htmlzip'}")
    session.run("zip", "-r", "-m", f"{zip_name}", ".", external=True)
    session.chdir(f"{cwd}")

    session.log(f"The htmlzip was placed in: {READTHEDOCS_OUTPUT / 'htmlzip'}")


@nox_uv.session(python=DOCPYTHON, uv_groups=["docs"])
@nox.parametrize(
    ["site", "repositories"],
    [
        nox.param("github", ("sphinx-doc/sphinx",), id="sphinx"),
        nox.param("github", ("readthedocs/sphinx_rtd_theme",), id="sphinx_rtd_theme"),
        nox.param("github", ("spatialaudio/nbsphinx",), id="nbsphinx"),
        nox.param("github", ("plasmapy/plasmapy_sphinx",), id="plasmapy_sphinx"),
        nox.param(
            "github",
            ("sphinx-doc/sphinx", "plasmapy/plasmapy_sphinx"),
            id="sphinx-plasmapy_sphinx",
        ),
    ],
)
def docs_upstream(
    session: nox.Session,
    site: str,
    repositories: tuple[str, ...],
) -> None:
    """
    Build documentation against the development branches of upstream dependencies.

    The purpose of this session is to catch bugs and breaking changes
    so that they can be fixed or updated earlier rather than later.
    """
    install_targets = [
        f"git+https://{site}.com/{repository}" for repository in repositories
    ]
    session.install(*install_targets)
    packages = [repository.rsplit("/", maxsplit=1)[-1] for repository in repositories]
    session.run_install("uv", "pip", "show", *packages)
    session.run(*SPHINX_BASE_COMMAND, *BUILD_HTML, *session.posargs)


LINKCHECK_TROUBLESHOOTING = """
The Sphinx configuration variables `linkcheck_ignore` and
`linkcheck_allowed_redirects` in `docs/source/conf.py` can be used to specify
hyperlink patterns to be ignored along with allowed redirects. For more
information, see:

🔗 https://www.sphinx-doc.org/en/master/usage/configuration.html#confval-linkcheck_ignore
🔗 https://www.sphinx-doc.org/en/master/usage/configuration.html#confval-linkcheck_allowed_redirects

These variables are in the form of Python regular expressions:

🔗 https://docs.python.org/3/howto/regex.html
"""


@nox_uv.session(python=DOCPYTHON, uv_groups=["docs"])
def linkcheck(session: nox.Session) -> None:
    """Check hyperlinks in documentation."""
    if RUNNING_ON_CI:
        session.log(LINKCHECK_TROUBLESHOOTING)

    session.run(*SPHINX_BASE_COMMAND, *CHECK_HYPERLINKS, *session.posargs)


TY_TROUBLESHOOTING = (
    "\n\n"
    "For more details about specific static type checking errors, go to: "
    "🔗 https://docs.astral.sh/ty/reference/rules"
    "\n\n"
    "🛡 For an introduction to type annotations, check out: "
    "https://mypy.readthedocs.io/en/stable/cheat_sheet_py3.html"
    "\n\n"
    "🛠 Automatically add type annotations for common patterns with: "
    "nox -s 'autotyping(safe)'"
    "\n\n"
    "🪧 Particularly tricky errors can be ignored with an inline comment of "
    "the form: `# ty:ignore[error]`, where `error` is replaced with the "
    "ty error code. Please use sparingly!"
    "\n"
)


@nox_uv.session(python=MAXPYTHON, uv_groups=["type_check"])
def ty(session: nox.Session) -> None:
    """Perform static type checking with ty."""
    if RUNNING_ON_CI:
        session.log(TY_TROUBLESHOOTING)
    session.run("ty", "check", *session.posargs)


@nox.session(name="import")
def try_import(session: nox.Session) -> None:
    """Install PlasmaPy and import it."""
    session.install(".")
    session.run("python", "-c", "import plasmapy", *session.posargs)


@nox.session
def build(session: nox.Session) -> None:
    """
    Build the source distribution (sdist) and wheel.

    The sdist and wheel are deposited into the dist/ directory.
    """
    session.install("uv_build")
    session.run("uv", "build", *session.posargs)
    session.notify("check_build")


@nox.session
def check_build(session: nox.Session) -> None:
    """
    Validate the source distribution and wheel.

    This session requires that `nox -s build` has already been run.
    """
    session.install("twine")
    session.run("twine", "check", "dist/*")


@nox_uv.session(python=MAXPYTHON, uv_only_groups=["changelog"])
@nox.parametrize("final", [nox.param(False, id="draft"), nox.param(True, id="final")])
def changelog(session: nox.Session, final: str) -> None:
    """
    Build the changelog with towncrier.

     - 'final': build the combined changelog for the release, delete
       the individual changelog entries in `changelog`, and replace
       `CHANGELOG.rst`. Be sure to commit changes before running this
       session.
     - 'draft': print the draft changelog to standard output, without
       writing to files

    When executing this session, provide the version of the release, as
    in this example:

       nox -s 'changelog(final)' -- 2026.5.0
    """
    now = datetime.datetime.now(datetime.UTC)

    if len(session.posargs) != 1:
        raise TypeError(
            "Please provide the version of PlasmaPy to be released "
            f"(i.e., `nox -s changelog -- {now.year}.{now.month}.0`).",
        )

    version = session.posargs[0]
    year_pattern = r"(202[4-9]|20[3-9][0-9]|2[1-9][0-9]{2}|[3-9][0-9]{3,})"
    month_pattern = r"(1[0-2]|[1-9])"
    patch_pattern = r"(0?[0-9]|[1-9][0-9])"
    version_pattern = rf"^{year_pattern}\.{month_pattern}\.{patch_pattern}$"
    if not re.match(version_pattern, version):
        raise ValueError(
            "Please provide a version of the form YYYY.M.PATCH, where "
            "YYYY is he year, M is the one or two digit month, "
            "and PATCH is a non-negative integer.",
        )

    towncrier = ["towncrier", "build", "--version", version]

    if not final:
        session.run(*towncrier, "--draft", "--keep")
        return

    original_file = pathlib.Path(ROOT_DIR / "CHANGELOG.rst")
    original_file.unlink()

    session.run(*towncrier, "--yes")

    destination = pathlib.Path(ROOT_DIR / f"docs/source/changelog/{version}.rst")
    shutil.copy(original_file, destination)


AUTOTYPING_SAFE: tuple[str, ...] = (
    "--none-return",
    "--scalar-return",
    "--annotate-magics",
)
AUTOTYPING_RISKY: tuple[str, ...] = (
    *AUTOTYPING_SAFE,
    "--bool-param",
    "--int-param",
    "--float-param",
    "--str-param",
    "--bytes-param",
    "--annotate-imprecise-magics",
)


@nox_uv.session(
    python=MINPYTHON,
    uv_only_groups=["autotyping"],
    uv_no_install_project=True,
)
@nox.parametrize(
    "options",
    [
        nox.param(AUTOTYPING_SAFE, id="safe"),
        nox.param(AUTOTYPING_RISKY, id="aggressive"),
    ],
)
def autotyping(session: nox.Session, options: tuple[str, ...]) -> None:
    """
    Automatically add type annotations with autotyping.

    The `safe` option generates very few incorrect type annotations, and
    can be used in CI. The `aggressive` option may add type annotations
    that are incorrect, so please perform a careful code review when
    using this option.

    To check specific files, pass them after a `--`, such as:

        nox -s 'autotyping(safe)' -- noxfile.py
    """
    session.install("autotyping", "typing_extensions")
    default_paths = ("src", "tests", "tools", "*.py", ".github", "docs/source/*.py")
    paths = session.posargs or default_paths
    session.run("python", "-m", "autotyping", *options, *paths, *session.posargs)


@nox_uv.session(
    python=MAXPYTHON,
    uv_only_groups=["manifest"],
    uv_no_install_project=True,
)
def manifest(session: nox.Session) -> None:
    """
    Check for missing files in MANIFEST.in.

    When run outside of CI, this check may report files that were
    locally created but not included in version control. These false
    positives can be ignored by adding file patterns and paths to
    `ignore` under `[tool.check-manifest]` in `pyproject.toml`.
    """
    # check-manifest would be suitable as a pre-commit hook, except that
    # it requires ∼6 seconds to build the package, which would triple
    # the time needed to run pre-commit.
    session.install("check-manifest")
    session.run("check-manifest", *session.posargs)


@nox_uv.session(python=MAXPYTHON, uv_only_groups=["lint"], uv_no_install_project=True)
def lint(session: nox.Session) -> None:
    """Run all pre-commit hooks defined in .pre-commit-config.yaml."""
    session.run(
        "pre-commit",
        "run",
        "--all-files",
        *session.posargs,
    )


ZIZMOR_TROUBLESHOOTING_MESSAGE = """

🪧 Run this check locally with `nox -s zizmor` to find potential
security vulnerabilities in GitHub workflows and perform safe fixes.

🧰 Perform safe and unsafe fixes with `nox -s zizmor -- --fix=all`.

📜 Audit rules: https://woodruffw.github.io/zizmor/audits

🔗 If a reported potential vulnerability does not necessitate a fix,
then either append a comment like `# zizmor: ignore[unpinned-uses]` to
the reported line (replacing `unpinned-uses` with the audit rule code),
or add the appropriate configuration settings to: .github/zizmor.yml
"""


@nox_uv.session(python=MAXPYTHON, uv_only_groups=["zizmor"], uv_no_install_project=True)
def zizmor(session: nox.Session) -> None:
    """
    Find common security issues in GitHub workflows.

    Because some of the zizmor audit rules require a GitHub token,
    running this check locally may produce different results than
    running it in CI.

    If no positional arguments are provided, safe fixes will be applied.
    To perform unsafe fixes, run `nox -s zizmor -- --fix=unsafe-only`.

    Configuration file: .github/zizmor.yml
    """
    if RUNNING_ON_CI:
        session.log(ZIZMOR_TROUBLESHOOTING_MESSAGE)

    options = [
        "--persona=pedantic",
        "--show-audit-urls=always",
    ]

    if not RUNNING_ON_CI and not session.posargs:
        options.append("--quiet")

    options.extend(session.posargs or ["--fix=safe"])

    session.run("zizmor", ".github", *options)


@nox.session
def update_ionization_energies(session: nox.Session) -> None:
    """Update ionization energies from NIST."""
    session.log("This script is expected to raise exceptions, and will continue after.")
    session.run("uv", "run", "tools/export_ionization_energy.py")
    session.run(
        "uvx",
        "pre-commit",
        "run",
        "end-of-file-fixer",
        "--files",
        "src/plasmapy/particles/data/ionization_energy.json",
        success_codes=[0, 1],
    )


if __name__ == "__main__":
    nox.main()
