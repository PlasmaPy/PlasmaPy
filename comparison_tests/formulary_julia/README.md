# PlasmaFormulary.jl comparison tests

This directory contains cross-package checks that compare `plasmapy.formulary`
results with the Julia package [PlasmaFormulary.jl](https://github.com/JuliaPlasma/PlasmaFormulary.jl).

The goal is to catch numerical bugs and to make definition/assumption
differences explicit.

## Running locally

Prerequisites:

- Julia installed and available as `julia` (or set `JULIA=/path/to/julia`)
- Python environment with PlasmaPy test dependencies

Run the pinned comparison suite via Nox:

```bash
nox -s "compare_formulary(pinned)"
```

Or run pytest directly after instantiating the Julia environment:

```bash
julia --project=comparison_tests/formulary_julia/juliaenv -e 'using Pkg; Pkg.instantiate()'
pytest comparison_tests/formulary_julia -v
```

## Adding cases

Add a `Case` entry in `cases.py` with:

- a PlasmaPy callable returning an `astropy.units.Quantity`
- a Julia expression returning a `Unitful` quantity
- the output unit for comparison
- tolerances and a note describing any convention alignment

If a difference is definitional (not a bug), record it in
`known_differences.toml` and prefer an aligned comparison case when possible.
