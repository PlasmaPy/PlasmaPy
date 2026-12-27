"""Run PlasmaFormulary.jl cases in a batch Julia process and return numeric results."""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_JULIA_ENV = HERE / "juliaenv"


def get_julia_env() -> Path:
    override = os.environ.get("PLASMAPY_FORMULARY_JULIA_ENV")
    return Path(override) if override else DEFAULT_JULIA_ENV


class JuliaComparisonError(RuntimeError):
    """Raised when the Julia comparison runner fails."""


def find_julia() -> str:
    julia = os.environ.get("JULIA", "julia")
    if shutil.which(julia) is None:
        msg = (
            "Julia executable not found. Install Julia or set the JULIA environment "
            "variable to run PlasmaFormulary.jl comparison tests."
        )
        raise JuliaComparisonError(msg)
    return julia


def ensure_julia_env(julia: str, project_dir: Path | None = None) -> None:
    """Instantiate the Julia environment for PlasmaFormulary.jl."""
    project_dir = project_dir or get_julia_env()
    cmd = [
        julia,
        f"--project={project_dir}",
        "-e",
        ("using Pkg; Pkg.instantiate()"),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        msg = (
            "Failed to instantiate Julia environment for PlasmaFormulary comparisons.\n"
            f"Command: {' '.join(cmd)}\n"
            f"stdout:\n{proc.stdout}\n"
            f"stderr:\n{proc.stderr}"
        )
        raise JuliaComparisonError(msg)


def evaluate_cases(
    cases: dict[str, str],
    *,
    julia: str | None = None,
    timeout: int = 600,
) -> dict[str, float]:
    """
    Evaluate Julia cases.

    Parameters
    ----------
    cases
        Mapping of case name to a Julia expression that evaluates to a Unitful
        quantity. Each expression is converted to SI base units with
        ``upreferred`` before stripping the numeric value.
    julia
        Julia executable. Defaults to ``$JULIA`` or ``julia``.
    timeout
        Timeout in seconds for the Julia process.

    Returns
    -------
    dict[str, float]
        Mapping of case name to numeric value in SI base units.
    """
    julia = find_julia() if julia is None else julia
    project_dir = get_julia_env()
    ensure_julia_env(julia, project_dir)

    lines = [
        f"import Pkg; Pkg.activate(raw\"{project_dir}\")",
        "using PlasmaFormulary",
        "using Unitful",
        "using Unitful: ustrip, upreferred",
    ]
    for name, expr in cases.items():
        # Evaluate each case independently so one failure is reported clearly.
        name_lit = '"' + name.replace("\\", "\\\\").replace('"', '\\"') + '"'
        lines.append("try")
        lines.append(f"    val = Float64(ustrip(upreferred({expr})))")
        lines.append('    println("__RESULT__")')
        lines.append(f"    println({name_lit})")
        lines.append("    println(string(val))")
        lines.append("catch err")
        lines.append('    println("__ERROR__")')
        lines.append(f"    println({name_lit})")
        lines.append("    println(sprint(showerror, err))")
        lines.append("end")

    script = "\n".join(lines) + "\n"
    proc = subprocess.run(
        [julia, f"--project={project_dir}", "-e", script],
        capture_output=True,
        text=True,
        check=False,
        timeout=timeout,
    )
    if proc.returncode != 0:
        msg = (
            "Julia case evaluation failed.\n"
            f"stdout:\n{proc.stdout}\n"
            f"stderr:\n{proc.stderr}"
        )
        raise JuliaComparisonError(msg)

    results: dict[str, float] = {}
    errors: dict[str, str] = {}
    output_lines = proc.stdout.splitlines()
    i = 0
    while i < len(output_lines):
        line = output_lines[i].strip()
        if line == "__RESULT__":
            name = output_lines[i + 1]
            value = float(output_lines[i + 2])
            results[name] = value
            i += 3
            continue
        if line == "__ERROR__":
            name = output_lines[i + 1]
            errors[name] = output_lines[i + 2]
            i += 3
            continue
        i += 1

    if errors:
        details = "\n".join(f"- {k}: {v}" for k, v in errors.items())
        msg = f"Julia evaluation errors:\n{details}"
        raise JuliaComparisonError(msg)

    return results
