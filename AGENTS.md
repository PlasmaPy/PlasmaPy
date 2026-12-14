# AI Agent Instructions

This file provides context, rules, and guidelines for AI coding assistants working on this repository.

## Project overview

- `plasmapy` is a Python package that contains software tools for plasma science.
- Source code is located in `src/`.

## Architecture

- The `tests/` directory mirrors `src/plasmapy/`. For example, `plasmapy.formulary.speeds` is in `src/plasmapy/formulary/speeds.py` and its tests are in `tests/formulary/test_speeds.py`.
- In `plasmapy.formulary`, aliases are short names that end with an underscore (e.g., `cwp_`). Modules list them in `__aliases__`, which is appended to `__all__`. Optimized versions of functions, called lite-functions, are listed in `__lite_funcs__`. `src/plasmapy/formulary/__init__.py` collects both lists from each module automatically. See "Aliases" and "Lite Functions" in `docs/contributing/coding_guide.rst`.
- `@particle_input` is defined in `src/plasmapy/particles/decorators.py`, and `@validate_quantities` is defined in `src/plasmapy/utils/decorators/validators.py`.
- Shared test helpers are in `src/plasmapy/utils/_pytest_helpers/` and `src/plasmapy/tests/_helpers/`.

## Development environment

- Set up the development environment with `uv sync`.
- If there is a merge conflict in `uv.lock`, run `uv lock`. If that doesn't work, run `uvx nox --session lock`.

## Contributor guide

- PlasmaPy's contributor guide is located in `docs/contributing/`.
- Coding guidelines are in `docs/contributing/coding_guide.rst`.
- Documentation guidelines are in `docs/contributing/doc_guide.rst`.
- Testing guidelines are in `docs/contributing/testing_guide.rst`.
- Changelog instructions are in `changelog/README.rst`.
- Start every commit message with the name of the coding agent in square brackets (e.g., `[Gemini]`, `[Claude]` or `[Copilot]`).

## Style

- Lint changed files with `uvx pre-commit run --files <files>`, or every file with `uvx pre-commit run --all-files`.

## Units and particles

- Use SI units.
- Represent physical quantities with `astropy.units` (usually imported as
  `u`; e.g., `5 * u.m`). Keep operations unit-aware and convert with
  `.to(...)`.
- The eV is a unit of energy, so a temperature given in eV must be
  converted with `u.temperature_energy()`. For temperature arguments that
  accept energy units, add a temperature-energy equivalency to that
  parameter in `@validate_quantities`, e.g.,
  `T={"equivalencies": u.temperature_energy()}`.
- Use `Particle` for known species and `CustomParticle` for species with
  specified mass or charge (e.g., an average ion). Use `ParticleList` to
  collect particles.
- Use `@particle_input` when a function should accept particle-like
  values and convert them to particle objects. Annotate each relevant
  parameter with `ParticleLike` or `ParticleListLike`; use `require`,
  `any_of`, or `exclude` for category constraints. Don't add default
  values such as `"p+"` to new particle parameters.
- Use `@validate_quantities` to validate units and value constraints and
  convert `Quantity` arguments or configured return values to requested
  units. Prefer type annotations for expected units (e.g.,
  `B: u.Quantity[u.T]` and `-> u.Quantity[u.m / u.s]`), and use decorator
  options for additional value constraints or equivalencies.

## Documentation

- The documentation is written in reStructuredText, built with Sphinx, and hosted on Read the Docs.
- The documentation is built with `uvx nox --session docs`.
- Use numpydoc style docstrings.

## Changelog

- Add a changelog entry for each pull request, except very minor changes, following `changelog/README.rst`. The file name needs the pull request number. If no pull request exists yet, say so rather than guessing a number.

## Testing instructions

- Find the CI plan in `.github/workflows/`, with Nox sessions defined in `noxfile.py`. The list of Nox sessions can be found by running `uvx nox --list`.
- The full test suite is run with `uvx nox --session 'tests-3.14(all)'` in the top-level directory, which invokes the `tests` session defined in `noxfile.py`. Here, 3.14 is the newest version in `SUPPORTED_PYTHON_VERSIONS` in `noxfile.py`.
- Use pytest to run small numbers of tests when trying to fix failing tests. For example, use `uv run pytest tests/particles/test_atomic.py::test_half_life` to run the test named `test_half_life` in `tests/particles/test_atomic.py`, or use `uv run pytest tests/formulary/test_lengths.py` to run all tests in `tests/formulary/test_lengths.py`.
- Tests run in parallel by default because `addopts` in `pyproject.toml` includes `--numprocesses=auto`. Add `-n 0` to run serially, such as when using `--pdb`.
- Add `-m "not slow"` to skip tests marked with `@pytest.mark.slow`.
- Doctests run only when `--doctest-modules` is given, e.g., `uv run pytest --doctest-modules src/plasmapy/formulary/speeds.py`. The `tests` Nox session runs doctests only with the newest supported version of Python.
- Warnings are treated as errors during tests (see `filterwarnings` in `pyproject.toml`), so a new warning will make a test fail.
- Fix test failures caused by your changes. Don't loosen tolerances or change expected values only to make a test pass. Report test failures that existed before your changes rather than fixing them unasked.

## Static type checking

- Static type checking is performed with `uvx nox --session ty`.
- Fix static type checking errors when possible, but use `# ty:ignore[rule-name]` with the specific rule name if necessary.
