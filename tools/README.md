# PlasmaPy Tools

This directory contains utility code that isn't part of the package, but
that is important for compiling data and keeping the package maintained.

- [`execute_notebooks.py`](./execute_notebooks.py) — execute the example notebooks, compare them to their stored outputs, and update outdated outputs. Run it with `nox -s notebooks`. Its tests are in [`tests/tools`](../tests/tools).
- [`export_ionization_energy.py`](./export_ionization_energy.py) — retrieve ionization energies from NIST. Run it with `nox -s update_ionization_energies`.
