"""
Execute the example notebooks and compare the results to stored outputs.

The outputs of some example notebooks are stored in the repository so that
the notebooks do not need to be executed during each documentation build.
This script finds notebooks that no longer run or that have outdated
outputs, and can update them. Run it with Nox:

.. code-block:: shell

   nox -s notebooks -- [--check | --write] [paths ...]

Without an option, notebooks are executed and differences are reported, but
only errors make the script fail. With ``--check``, differences make it fail
too. With ``--write``, notebooks are updated if their outputs are missing or
differ from the new outputs.

Differences that do not matter are ignored, such as memory addresses, process
identifiers, progress bars, and very small differences in numbers and images.

This script is excluded from built distributions of PlasmaPy.
"""

import argparse
import base64
import io
import json
import math
import os
import platform
import re
import sys
import time
from collections import Counter
from collections.abc import Iterable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
from PIL import Image

__all__ = ["compare_outputs", "find_notebooks", "main", "process_notebook"]

_ROOT = Path(__file__).resolve().parents[1]
_NOTEBOOK_DIRECTORY = _ROOT / "docs" / "source" / "notebooks"

# Numbers are considered equal if their relative difference is at most this
# value, because results can depend on the processor and on dependencies.
_NUMBER_TOLERANCE = 1e-6

# Images are considered equal if the mean absolute difference between pixel
# values, which range from 0 to 255, is at most this value.
_IMAGE_TOLERANCE = 0.1

# Types of images that are compared by pixel
_IMAGE_TYPES = ("image/png", "image/jpeg")

_NUMBER = re.compile(r"(?<![\w.])[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?(?![\w.])")

# NumPy and OpenBLAS choose code for the processor that they are run on, which
# changes roundoff errors. Use code that works on nearly all x86-64 processors,
# without AVX-512. Unknown names of features are ignored by NumPy.
_PROCESSOR_SETTINGS = {
    "NPY_DISABLE_CPU_FEATURES": "X86_V4 AVX512_ICL AVX512_SPR",
    "OPENBLAS_CORETYPE": "Haswell",
}

# Paths that depend on where a notebook was executed
_PATH_REPLACEMENTS = (
    (re.compile(r"\S*ipykernel_\d+[/\\]\d+\.py"), "<cell>"),
    (re.compile(r"[^\s'\"]*[/\\](?=(?:site-packages|src)[/\\])"), ""),
)

# Each pattern is replaced so that differences that do not matter are ignored
_REPLACEMENTS = (
    (re.compile(r"\x1b\[[0-9;]*m"), ""),  # colors in tracebacks
    (re.compile(r"\b0x[0-9a-fA-F]+\b"), "0x..."),  # memory addresses
    *_PATH_REPLACEMENTS,
)

# Parts of SVG figures made by Matplotlib that change with each execution
_SVG_METADATA = re.compile(r"<metadata>.*?</metadata>", flags=re.DOTALL)
_SVG_IDENTIFIER = re.compile(r"""(?<=["#])([A-Za-z_]\w*?)[0-9a-f]{10}(?=[")])""")

# Lines that contain a progress bar made by tqdm
_PROGRESS_BAR = re.compile(r"\d+%\|.*\|")


@dataclass
class _Result:
    """The result of executing one notebook."""

    path: Path
    status: str  # "failed", "changed", "missing" or "unchanged"
    details: list[str] = field(default_factory=list)
    seconds: float = 0.0


def _normalize_text(text: str) -> str:
    """Remove the parts of a text output that change with each execution."""
    for pattern, replacement in _REPLACEMENTS:
        text = pattern.sub(replacement, text)
    lines = [
        # A carriage return moves to the start of the line, so only the text
        # after the last one is shown
        line.rstrip().rsplit("\r", maxsplit=1)[-1]
        for line in text.split("\n")
        if not _PROGRESS_BAR.search(line)
    ]
    return "\n".join(lines).strip()


def _texts_match(old: str, new: str) -> bool:
    """Compare text, allowing for small differences between numbers."""
    old, new = _normalize_text(old), _normalize_text(new)
    if old == new:
        return True
    # Compare words so that changes in the alignment of arrays are ignored
    if _NUMBER.sub("#", old).split() != _NUMBER.sub("#", new).split():
        return False
    return all(
        math.isclose(float(a), float(b), rel_tol=_NUMBER_TOLERANCE)
        for a, b in zip(_NUMBER.findall(old), _NUMBER.findall(new), strict=True)
    )


def _images_match(old: str, new: str) -> bool:
    """Compare two base64-encoded images."""
    if old == new:
        return True
    old_pixels, new_pixels = (
        np.asarray(
            Image.open(io.BytesIO(base64.b64decode(data))).convert("RGBA"), dtype=float
        )
        for data in (old, new)
    )
    if old_pixels.shape != new_pixels.shape:
        return False
    return bool(np.mean(np.abs(old_pixels - new_pixels)) <= _IMAGE_TOLERANCE)


def _svgs_match(old: str, new: str) -> bool:
    """
    Compare two SVG images as text, allowing for small differences.

    The metadata contains the date, and the identifiers of elements such as
    markers and clip paths are random.
    """
    old, new = (
        _SVG_IDENTIFIER.sub(r"\1", _SVG_METADATA.sub("", svg)) for svg in (old, new)
    )
    return _texts_match(old, new)


def _join(text: str | list[str]) -> str:
    """Join text that may be stored in a notebook as a list of lines."""
    return text if isinstance(text, str) else "".join(text)


# How to compare images, with the preferred types first
_COMPARISONS = {
    **dict.fromkeys(_IMAGE_TYPES, _images_match),
    "image/svg+xml": _svgs_match,
}


def _simplify_outputs(cell: dict[str, Any]) -> list[tuple[str, str]]:
    """
    Convert the outputs of a cell to pairs of the type and content.

    Text that was printed in multiple pieces is combined, since how it is
    divided depends on timing.
    """
    streams: dict[str, str] = {}
    others: list[tuple[str, str]] = []
    for output in cell["outputs"]:
        match output["output_type"]:
            case "stream":
                name = output["name"]
                streams[name] = streams.get(name, "") + _join(output["text"])
            case "error":
                others.append(("error", f"{output['ename']}: {output['evalue']}"))
            case _:
                data = output["data"]
                # Prefer images, because the text that accompanies an image
                # only describes the figure
                preferred = [k for k in (*_COMPARISONS, "text/plain") if k in data]
                key = next(iter(preferred or data), None)
                if key is not None:
                    content = data[key]
                    if isinstance(content, dict):
                        content = json.dumps(content, sort_keys=True)
                    others.append((key, _join(content)))
    printed = [(name, text) for name, text in streams.items() if _normalize_text(text)]
    return sorted(printed) + others


def _code_cells(notebook: dict[str, Any]) -> list[dict[str, Any]]:
    return [cell for cell in notebook["cells"] if cell["cell_type"] == "code"]


def _has_outputs(notebook: dict[str, Any]) -> bool:
    """Check if a notebook is stored with outputs, like nbsphinx does."""
    return any(
        cell.get("outputs") or cell.get("execution_count")
        for cell in _code_cells(notebook)
    )


def compare_outputs(old: dict[str, Any], new: dict[str, Any]) -> list[str]:
    """
    Compare the outputs of two versions of a notebook.

    Parameters
    ----------
    old, new : `dict`
        The contents of the notebooks, which must have the same code cells.

    Returns
    -------
    `list` of `str`
        A description of each difference, which is empty if there are none.
    """
    differences = []
    cells = zip(_code_cells(old), _code_cells(new), strict=True)
    for number, (old_cell, new_cell) in enumerate(cells, start=1):
        old_outputs = _simplify_outputs(old_cell)
        new_outputs = _simplify_outputs(new_cell)
        old_types = [kind for kind, _ in old_outputs]
        new_types = [kind for kind, _ in new_outputs]
        if old_types != new_types:
            differences.append(
                f"code cell {number}: outputs changed from "
                f"{old_types or 'none'} to {new_types or 'none'}"
            )
            continue
        for (kind, old_content), (_, new_content) in zip(
            old_outputs, new_outputs, strict=True
        ):
            matches = _COMPARISONS.get(kind, _texts_match)
            if not matches(old_content, new_content):
                differences.append(f"code cell {number}: {kind} changed")
    return differences


def find_notebooks(paths: Iterable[Path]) -> list[Path]:
    """
    Find the notebooks in files and directories.

    When searching directories, checkpoints and notebooks with names that
    begin with an underscore are excluded.

    Raises
    ------
    FileNotFoundError
        If a path does not exist or a file is not a notebook.
    """
    notebooks: set[Path] = set()
    for path in paths:
        if path.is_dir():
            notebooks.update(
                notebook.resolve()
                for notebook in path.rglob("*.ipynb")
                if not notebook.name.startswith("_")
                and ".ipynb_checkpoints" not in notebook.parts
            )
        elif path.is_file() and path.suffix == ".ipynb":
            notebooks.add(path.resolve())
        else:
            raise FileNotFoundError(f"Not a notebook or directory: {path}")
    return sorted(notebooks)


def _remove_local_paths(notebook: dict[str, Any], root: Path = _ROOT) -> None:
    """
    Shorten paths in printed text that depend on where a notebook was executed.

    Warnings contain the path of the file that caused them, which may be in
    the repository, an installed package or a temporary file for a cell.
    """
    for cell in _code_cells(notebook):
        for output in cell["outputs"]:
            if output["output_type"] == "stream":
                text = _join(output["text"])
                text = text.replace(f"{root}{os.sep}", "")
                for pattern, replacement in _PATH_REPLACEMENTS:
                    text = pattern.sub(replacement, text)
                output["text"] = text


def _execute(path: Path, timeout: int) -> Any:  # noqa: ANN401
    """Execute a notebook without changing the file, and return the result."""
    # Import these here so that the functions that compare notebooks can be
    # tested without the dependencies needed to execute notebooks
    import nbformat  # noqa: PLC0415
    from nbclient import NotebookClient  # noqa: PLC0415

    notebook = nbformat.read(path, as_version=4)
    kernelspec = notebook.metadata.get("kernelspec")
    client = NotebookClient(
        notebook,
        timeout=timeout,
        # Ignore the kernel name in the notebook, which might not be installed
        kernel_name="python3",
        # Do not store timestamps in the notebook
        record_timing=False,
        coalesce_streams=True,
        resources={"metadata": {"path": str(path.parent)}},
        # Hide the warning that the kernel uses unencrypted communication,
        # which does not leave this computer
        extra_arguments=["--IPKernelApp.log_level=ERROR"],
    )
    client.execute()
    if kernelspec is not None:
        notebook.metadata["kernelspec"] = kernelspec
    return notebook


def _write(notebook: Any, path: Path) -> None:  # noqa: ANN401
    import nbformat  # noqa: PLC0415

    nbformat.write(notebook, path)


def process_notebook(path: Path, *, write: bool, timeout: int) -> _Result:
    """
    Execute a notebook, compare its outputs, and optionally update it.

    Exceptions are reported in the result, so that a problem with one
    notebook does not prevent others from being executed.
    """
    start = time.monotonic()
    try:
        old = json.loads(path.read_text(encoding="utf-8"))
        new = _execute(path, timeout)
        if _has_outputs(old):
            details = compare_outputs(old, new)
            status = "changed" if details else "unchanged"
        else:
            details, status = [], "missing"
        if write and status != "unchanged":
            _remove_local_paths(new)
            _write(new, path)
    except Exception as exc:  # noqa: BLE001
        message = _REPLACEMENTS[0][0].sub("", str(exc)).strip()
        details, status = [f"{type(exc).__name__}: {message}"], "failed"
    return _Result(path, status, details, time.monotonic() - start)


def _display_path(path: Path) -> str:
    return (path.relative_to(_ROOT) if path.is_relative_to(_ROOT) else path).as_posix()


def _describe(result: _Result, *, write: bool) -> str:
    return {
        "failed": "FAILED",
        "changed": "updated" if write else "outputs changed",
        "missing": "added outputs" if write else "ran, no stored outputs",
        "unchanged": "unchanged",
    }[result.status]


def _report(result: _Result, *, write: bool) -> None:
    """Print the result of executing a notebook."""
    description = _describe(result, write=write)
    print(f"{_display_path(result.path)}: {description} ({result.seconds:.0f} s)")  # noqa: T201
    for detail in result.details:
        print("    " + detail.replace("\n", "\n    "))  # noqa: T201
    sys.stdout.flush()


def _count_results(results: Sequence[_Result]) -> str:
    counts = Counter(result.status for result in results)
    return (
        f"{len(results)} notebooks: {counts['failed']} failed, "
        f"{counts['changed']} with changed outputs, "
        f"{counts['missing']} without stored outputs, "
        f"{counts['unchanged']} unchanged"
    )


def _create_summary(results: Sequence[_Result], *, write: bool) -> str:
    """Summarize the results in Markdown, omitting unchanged notebooks."""
    lines = ["## Example notebooks", "", _count_results(results), ""]
    for result in results:
        if result.status == "unchanged":
            continue
        name = _display_path(result.path)
        lines.append(f"- `{name}`: {_describe(result, write=write)}")
        if result.details:
            # Use a long fence in case an error message contains a code block
            details = "\n".join(result.details).splitlines()
            lines += ["", *(f"  {x}" for x in ("`````text", *details, "`````")), ""]
    return "\n".join(lines).rstrip() + "\n"


def _parse_arguments(arguments: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="execute_notebooks.py",
        description="Execute example notebooks and compare them to stored outputs.",
    )
    parser.add_argument(
        "paths",
        nargs="*",
        type=Path,
        default=[_NOTEBOOK_DIRECTORY],
        help="notebooks or directories (default: all example notebooks)",
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--check", action="store_true", help="fail if stored outputs are outdated"
    )
    mode.add_argument(
        "--write", action="store_true", help="update missing or outdated outputs"
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=min(3, os.cpu_count() or 1),
        help="number of notebooks to execute at once (default: %(default)s)",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=600,
        help="time limit for each cell in seconds (default: %(default)s)",
    )
    parser.add_argument(
        "--summary",
        type=Path,
        metavar="FILE",
        help="append a summary in Markdown to this file",
    )
    return parser.parse_args(arguments)


def main(arguments: Sequence[str] | None = None) -> int:
    """
    Run the command line interface.

    Returns
    -------
    `int`
        The exit code, which is 1 if a notebook could not be executed, or
        if stored outputs are outdated and ``--check`` was given.
    """
    options = _parse_arguments(arguments)
    notebooks = find_notebooks(options.paths)

    # Kernels inherit these, so that the order of sets and roundoff errors are
    # reproducible
    os.environ["PYTHONHASHSEED"] = "0"
    if platform.machine().lower() in {"amd64", "x86_64"}:
        os.environ.update(_PROCESSOR_SETTINGS)

    with ThreadPoolExecutor(max_workers=options.jobs) as executor:
        futures = [
            executor.submit(
                process_notebook, path, write=options.write, timeout=options.timeout
            )
            for path in notebooks
        ]
        results = []
        for future in futures:
            results.append(future.result())
            _report(results[-1], write=options.write)

    print(f"\n{_count_results(results)}")  # noqa: T201
    if options.summary is not None:
        with options.summary.open("a", encoding="utf-8") as file:
            file.write(_create_summary(results, write=options.write))

    statuses = {result.status for result in results}
    return int("failed" in statuses or (options.check and "changed" in statuses))


if __name__ == "__main__":
    sys.exit(main())
