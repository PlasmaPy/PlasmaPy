# AI Agent Instructions

This file provides context, rules, and guidelines for AI coding assistants working on this repository.

## Project overview

- `plasmapy` is a Python package that contains software tools for plasma science and education.

## Architecture

- The `tests/` directory mirrors `src/plasmapy/`. For example, `plasmapy.formulary.speeds` is in `src/plasmapy/formulary/speeds.py` and its tests are in `tests/formulary/test_speeds.py`.
- In `plasmapy.formulary`, aliases are short names that end with an underscore (e.g., `cwp_`). Modules list them in `__aliases__`, which is appended to `__all__`. Optimized versions of functions, called lite-functions, are listed in `__lite_funcs__`. When adding a public name to a module, also add it to the imports and `__all__` in `src/plasmapy/formulary/__init__.py`, and to `__aliases__` or `__lite_funcs__` in that file if it is an alias or lite-function. For a module in `plasmapy.formulary.collisions`, update `src/plasmapy/formulary/collisions/__init__.py` too. See "Aliases" and "Lite Functions" in `docs/source/contributing/coding_guide.rst`. Don't create aliases or lite-functions unless asked to.
- `@particle_input` is defined in `src/plasmapy/particles/decorators.py`, and `@validate_quantities` is defined in `src/plasmapy/utils/decorators/validators.py`.
- Shared test helpers are in `tests/_helpers/`. Don't use them in new tests; use `pytest.mark.parametrize`, `pytest.raises`, `pytest.warns` and `astropy.tests.helper.assert_quantity_allclose` instead. Existing tests that use them don't need to be rewritten.
- Prefix helpers, module-level constants and data paths that aren't meant for users with an underscore, and list every public name in `__all__`.
- Read data files shipped with the package with `importlib.resources.files`, e.g., `files("plasmapy.utils.data").joinpath(name).read_text(encoding="utf-8")`. Use `importlib.resources.as_file` only when a real filesystem path is needed. If only some functions need the data, load it on first use in a private function decorated with `functools.cache` instead of when the module is imported, and don't modify the cached object. Data needed by most of a subpackage, such as the particle data in `plasmapy.particles`, may be loaded at import.

## Development environment

- The commands in this file use uv (`uv` and `uvx`). If uv isn't installed, ask the contributor before installing it on their machine; install it following https://docs.astral.sh/uv/getting-started/installation (see "Install uv" in `docs/source/contributing/getting_ready.rst`) or with `python -m pip install uv`.
- Set up the development environment with `uv sync --python 3.15`, where 3.15 is the newest version in `SUPPORTED_PYTHON_VERSIONS` in `noxfile.py`.
- If `uv.lock` has a merge conflict, replace it with the version from the base branch and regenerate it: `git checkout upstream/main -- uv.lock` (using the name of your remote for PlasmaPy/PlasmaPy), then `uv lock` and `git add uv.lock`. Don't use `uvx nox --session lock`, which upgrades every locked package.
- Change dependencies with `uv add` or `uv remove`, or edit `pyproject.toml` and then run `uv lock`. Commit the updated `uv.lock`, and never edit it by hand.

## Contributor guide

- PlasmaPy's contributor guide is located in `docs/source/contributing/`.
- Coding guidelines are in `docs/source/contributing/coding_guide.rst`.
- Documentation guidelines are in `docs/source/contributing/doc_guide.rst`.
- Testing guidelines are in `docs/source/contributing/testing_guide.rst`.
- Changelog instructions are in `changelog/README.rst`.
- Each pull request author's GitHub username must appear in `CITATION.cff` as `alias: <username>`, which is checked by `.github/workflows/check-author-included.yml`. When adding an author, follow the format in `docs/source/contributing/workflow.rst`. Ask the contributor whether they want to include their given and family names, affiliation, and ORCID iD, and mention that the project encourages contributors to get an ORCID iD. Never guess or look up these details. If you can't ask, add only the `alias` entry and say in the pull request description that the other fields can be added.
- Before opening a pull request, check whether an open pull request already addresses the same issue or changes the same function, and mention any overlap in the description.
- When opening a pull request, use the sections in `.github/PULL_REQUEST_TEMPLATE.md`. Fill in "AI Usage Disclosure" as required by the AI Contribution Policy in `docs/source/contributing/index.rst`: which AI tools were used, which parts of the contribution they helped with, and how. Leave the "Contribution Checklist" boxes for the human contributor to check.
- Keep each pull request focused on one change; large AI-assisted pull requests take longer to review.
- When fixing a bug, provide a minimum reproducible example of the bug in the PR description.
- In the pull request description, list any changes to existing behavior: numerical results (and by how much), return types, exceptions, and the results of other functions that call the changed code. Add a `breaking` changelog entry if users would need to change their code.

## Style

- Lint changed files with `uvx pre-commit run --files <files>`, or every file with `uvx pre-commit run --all-files`.

## Units and particles

- Use SI units.
- Represent physical quantities with `astropy.units`, imported as `u`.
- Plasma temperatures are often given in eV, meaning the energy k_B T (1 eV corresponds to about 11604.518 K). Convert between them with `u.temperature_energy()`, and for temperature arguments that accept energy units, add a temperature-energy equivalency to that parameter in `@validate_quantities`, e.g., `T={"equivalencies": u.temperature_energy()}`.
- Use `Particle` for known species and `CustomParticle` for species with specified mass or charge (e.g., an average ion). Use `ParticleList` for multiple particles.
- Use `@particle_input` when a function should accept particle-like values and convert them to particle objects. Annotate each relevant parameter with `ParticleLike` or `ParticleListLike`; use `require`, `any_of`, or `exclude` for category constraints. Don't add default values such as `"p+"` to new particle parameters.
- Use `@validate_quantities` to validate units and value constraints and convert `u.Quantity` arguments or configured return values to requested units. Prefer type annotations for expected units (e.g., `B: u.Quantity[u.T]` and `-> u.Quantity[u.m / u.s]`), and use decorator options for additional value constraints or equivalencies.
- `@validate_quantities` converts arguments to the annotated units, so don't convert them again in the function body. Use `astropy.constants` or `Particle` properties instead of hard-coded values such as 1836.15 for the proton-to-electron mass ratio.
- Some NumPy and SciPy functions and operations silently drop Astropy units, including `numpy.array`, `scipy.integrate.cumulative_trapezoid`, `scipy.interpolate.interp1d`, and assigning a `Quantity` to elements of an array of floats. Check whether each function that is given a `Quantity` drops its units. If it does, convert to the expected units first with `u.Quantity(x, unit).value`, and reattach units to the result. This also applies to dimensionless arguments, which can have scaled units: `200 * u.percent` is equal to 2, but `np.array(200 * u.percent)` is 200.
- Make functions work with array inputs as well as scalars, and broadcast arguments together when each could reasonably be an array. Use `np.any` or `np.all` in conditions, and `np.where` to choose between formulas for different elements. The last axis of an array of vectors contains the components, so calculate magnitudes with `axis=-1, keepdims=True`. Treat arrays of scalar quantities (e.g., charge) as having one value per vector.

## Documentation

- The documentation is written in reStructuredText and built with Sphinx.
- The documentation is built with `uvx nox --session docs`.
- Use [numpydoc](https://numpydoc.readthedocs.io/en/latest/format.html) style docstrings.
- Describe a `u.Quantity` parameter as being "in units convertible to <unit>" (e.g., "in units convertible to tesla"). Use a raw string (`r"""`) for a docstring that contains a backslash, such as a LaTeX command (e.g., `\omega`) or an escaped space after a reStructuredText role (e.g., `` :math:`n_e`\ . ``). Otherwise, Python treats the backslash as the start of an escape sequence (e.g., `\t` becomes a tab), and ruff reports rule D301.
- If a parameter can be an array of vectors, give its shape (e.g., `(..., 3)`), say which parameters are broadcast together, and include an example with multiple vectors.
- Write documentation and notebooks in plain, precise scientific prose. Avoid dramatic wording, heavy use of bold text, and headings that read like marketing. Don't put author names in notebooks or modules; authors are credited in `CITATION.cff`.
- For a physics formula, cite its source in the docstring with the reStructuredText role `:cite:t:` (e.g., `` :cite:t:`nrlformulary:2019` ``) and an entry in `docs/source/bibliography.bib`. Give an equation number only after checking it in the source. Prefer sources with permanent links. State the regime in which the formula is valid (e.g., the energy range or the state of matter), and say whether frequencies are angular frequencies.

## Changelog

- Add a changelog entry for each pull request, except very minor changes and pull requests that only change files in `.github/`, repository configuration files (e.g., `.pre-commit-config.yaml`, `CITATION.cff` or `uv.lock`, but not `pyproject.toml` or `noxfile.py`), and instructions for AI agents (e.g., `AGENTS.md`), following `changelog/README.rst`. The file name needs the pull request number. Link to functions and modules by their full namespace in single backticks, e.g., `` `~plasmapy.formulary.speeds.Alfven_speed` ``.

- If no pull request exists yet, predict its number with the command below, which adds one to the highest number used so far by an issue, pull request or discussion (they share one sequence). If the prediction fails (for example, if `gh` isn't installed or logged in, or there's no network access), the command prints the placeholder `TBD` instead. The command works in POSIX shells and fish (`env` lets fish print `TBD` when `gh` isn't installed). Tell the user that the number is a prediction or placeholder, and after opening the pull request, rename the changelog file if its name doesn't match the pull request number.

  ```sh
  env gh api graphql -f query='{repository(owner:"PlasmaPy",name:"PlasmaPy"){
    issues(first:1,orderBy:{field:CREATED_AT,direction:DESC}){nodes{number}}
    pullRequests(first:1,orderBy:{field:CREATED_AT,direction:DESC}){nodes{number}}
    discussions(first:1,orderBy:{field:CREATED_AT,direction:DESC}){nodes{number}}}}' \
      --jq '[.data.repository[].nodes[0].number] | max + 1' 2>/dev/null | grep -x '[0-9][0-9]*' || echo TBD
  ```

## Testing instructions

- List Nox sessions with `uvx nox --list`.
- The full test suite is run with `uvx nox --session 'tests-3.15(all)'` in the top-level directory, which invokes the `tests` session defined in `noxfile.py`. Here, 3.15 is the newest version in `SUPPORTED_PYTHON_VERSIONS` in `noxfile.py`.
- Run individual tests with `uv run pytest`, e.g., `uv run pytest tests/particles/test_atomic.py::test_half_life`.
- Tests run in parallel by default because `addopts` in `pyproject.toml` includes `--numprocesses=auto`. Add `-n 0` to run serially, such as when using `--pdb`.
- Add `-m "not slow and not network"` to skip tests marked with `@pytest.mark.slow` or `@pytest.mark.network` (tests that need an internet connection).
- Doctests run only when `--doctest-modules` is given, e.g., `uv run pytest --doctest-modules src/plasmapy/formulary/speeds.py`. The `doctests` Nox session runs them with the newest supported version of Python.
- Warnings are treated as errors during tests (see `filterwarnings` in `pyproject.toml`), so a new warning will make a test fail.
- Add tests for new or changed behavior. In the pull request's AI Usage Disclosure, say which tests were written with AI so that the contributor can review them.
- Test public functions rather than private helpers. Compare results against expected values, such as analytic solutions or published values, not only `numpy.isfinite` or the shape of the output. Avoid input values of 1, which can hide missing factors. Test each exception a function raises with `pytest.raises`.
- Test array inputs by comparing each element with the result for scalars, using different values for each element. For functions of vectors, test arrays of three vectors, for which broadcasting mistakes can give incorrect results without an error, and arrays with a different number of vectors. Also test a scalar or single vector combined with an array.
- Test that equivalent values in different units give the same result (e.g., `1 * u.m` and `100 * u.cm`). For an argument that should be a dimensionless number, test that `x` and `100 * x * u.percent` give the same result, and that units that are not dimensionless raise an exception.
- Fix test failures caused by your changes. Don't loosen tolerances or change expected values only to make a test pass. Report test failures that existed before your changes rather than fixing them unasked.
- Test formulas against known limits (e.g., low and high density), not only values calculated with the same code. If an existing formula appears to be incorrect, don't change it as part of another pull request. Tell the contributor, and offer to create an issue with the `needs subject matter expert` label.

## Static type checking

- Static type checking is performed with `uvx nox --session ty`.
- If a type checking error can't be fixed, use `# ty:ignore[rule-name]` with the specific rule name.
