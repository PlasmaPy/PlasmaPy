"""Tests of the script that executes the example notebooks."""

import base64
import copy
import io
import json
import os
import platform
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from PIL import Image

from tools import execute_notebooks
from tools.execute_notebooks import compare_outputs, find_notebooks, main

ROOT = Path(execute_notebooks.__file__).parents[1]


def stream(text: str, name: str = "stdout") -> dict[str, Any]:
    return {"output_type": "stream", "name": name, "text": text}


def result(text: str) -> dict[str, Any]:
    return {"output_type": "execute_result", "data": {"text/plain": text}}


def figure(
    pixels: np.ndarray, description: str = "<Figure size 640x480>"
) -> dict[str, Any]:
    buffer = io.BytesIO()
    Image.fromarray(pixels.astype(np.uint8)).save(buffer, format="PNG")
    png = base64.b64encode(buffer.getvalue()).decode()
    data = {"text/plain": description, "image/png": png}
    return {"output_type": "display_data", "data": data}


def notebook(*cells: list[dict[str, Any]]) -> dict[str, Any]:
    """Create a notebook from the outputs of each code cell."""
    code_cells = [
        {
            "cell_type": "code",
            "execution_count": number if outputs else None,
            "metadata": {},
            "outputs": outputs,
            "source": "",
        }
        for number, outputs in enumerate(cells, start=1)
    ]
    markdown = {"cell_type": "markdown", "metadata": {}, "source": "text"}
    return {
        "cells": [markdown, *code_cells],
        "metadata": {},
        "nbformat": 4,
        "nbformat_minor": 4,
    }


GRAY = np.full((20, 30, 3), 100)


@pytest.mark.parametrize(
    ("old", "new"),
    [
        pytest.param([], [], id="no outputs"),
        pytest.param(
            [result("<Legend at 0x7fb38b3b46e0>")],
            [result("<Legend at 0x7ff2b1b586e0>")],
            id="memory address",
        ),
        pytest.param(
            [stream("/temp/ipykernel_12/345.py:2: UserWarning: a", "stderr")],
            [stream("/temp/ipykernel_67/345.py:2: UserWarning: a", "stderr")],
            id="process identifier",
        ),
        pytest.param(
            [stream("/home/a/PlasmaPy/src/plasmapy/x.py:3: UserWarning", "stderr")],
            [stream("/home/b/src/plasmapy/x.py:3: UserWarning", "stderr")],
            id="location of repository",
        ),
        pytest.param(
            [stream("start\n 10%|#    | 1/10\r 20%|##   | 2/10\ndone")],
            [stream("start\n 90%|#### | 9/10\ndone")],
            id="progress bar",
        ),
        pytest.param(
            [stream("one\ntwo\n")],
            [stream("one\n"), stream("two\n")],
            id="stream in pieces",
        ),
        pytest.param(
            [stream(["one\n", "two\n"])],  # ty:ignore[invalid-argument-type]
            [stream("one\ntwo\n")],
            id="list of lines",
        ),
        pytest.param(
            [result("[ 0.6000000 -2.5e-12]")],
            [result("[ 0.60000001 -2.5000001e-12]")],
            id="roundoff",
        ),
        pytest.param([figure(GRAY)], [figure(GRAY, "<Figure>")], id="same image"),
    ],
)
def test_equivalent_outputs(old: list, new: list) -> None:
    assert compare_outputs(notebook(old), notebook(new)) == []


@pytest.mark.parametrize(
    ("old", "new", "expected"),
    [
        pytest.param([result("a")], [result("b")], "text/plain changed", id="text"),
        pytest.param(
            [result("n = 2.5 m")], [result("n = 2.6 m")], "text/plain", id="number"
        ),
        pytest.param(
            [result("2.5e-20")], [result("2.6e-20")], "text/plain", id="small number"
        ),
        pytest.param(
            [result("[1.5 2.5]")], [result("[1.5 2.5 3.5]")], "text/plain", id="length"
        ),
        pytest.param([stream("a")], [stream("b")], "stdout changed", id="stream"),
        pytest.param(
            [stream("a")],
            [stream("a"), stream("warning", "stderr")],
            "outputs changed from",
            id="new warning",
        ),
        pytest.param([result("a")], [], "to none", id="removed output"),
        pytest.param(
            [figure(GRAY)], [figure(GRAY + 5)], "image/png changed", id="color"
        ),
        pytest.param(
            [figure(GRAY)], [figure(GRAY[:-1])], "image/png changed", id="image size"
        ),
    ],
)
def test_different_outputs(old: list, new: list, expected: str) -> None:
    """Test that a difference is attributed to the correct cell."""
    same = [result("same")]
    differences = compare_outputs(notebook(same, old), notebook(same, new))
    assert len(differences) == 1
    assert differences[0].startswith("code cell 2: ")
    assert expected in differences[0]


def test_image_with_one_different_pixel() -> None:
    """Test that tiny differences between images are ignored."""
    changed = GRAY.copy()
    changed[0, 0, 0] += 10
    assert compare_outputs(notebook([figure(GRAY)]), notebook([figure(changed)])) == []


def test_find_notebooks(tmp_path: Path) -> None:
    names = ["b.ipynb", "sub/a.ipynb", "_c.ipynb", ".ipynb_checkpoints/d.ipynb", "e.py"]
    for name in names:
        path = tmp_path / name
        path.parent.mkdir(exist_ok=True)
        path.touch()

    expected = [(tmp_path / name).resolve() for name in ("b.ipynb", "sub/a.ipynb")]
    assert find_notebooks([tmp_path, tmp_path / "b.ipynb"]) == expected
    assert find_notebooks([tmp_path / "_c.ipynb"]) == [
        (tmp_path / "_c.ipynb").resolve()
    ]


@pytest.mark.parametrize("name", ["missing.ipynb", "script.py"])
def test_find_notebooks_exception(tmp_path: Path, name: str) -> None:
    (tmp_path / "script.py").touch()
    with pytest.raises(FileNotFoundError, match="Not a notebook"):
        find_notebooks([tmp_path / name])


@pytest.fixture
def notebooks(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """
    Create notebooks, and replace functions that need a Jupyter kernel.

    Executing any of these notebooks gives an output of ``"new"``, except
    that ``broken.ipynb`` raises an exception.
    """
    # Restore these environment variables after main() changes them
    for name in ("PYTHONHASHSEED", "NPY_DISABLE_CPU_FEATURES", "OPENBLAS_CORETYPE"):
        monkeypatch.setenv(name, "0")

    stored = {
        "changed": [result("old")],
        "missing": [],
        "unchanged": [result("new")],
        "broken": [result("old")],
    }
    for name, outputs in stored.items():
        (tmp_path / f"{name}.ipynb").write_text(json.dumps(notebook(outputs)))

    def execute(path: Path, timeout: int) -> dict[str, Any]:  # noqa: ARG001
        if path.stem == "broken":
            raise RuntimeError("\x1b[31mproblem\x1b[0m")
        return copy.deepcopy(notebook([result("new")]))

    def write(contents: dict[str, Any], path: Path) -> None:
        path.write_text(json.dumps(contents))

    monkeypatch.setattr(execute_notebooks, "_execute", execute)
    monkeypatch.setattr(execute_notebooks, "_write", write)
    return tmp_path


@pytest.mark.parametrize(
    ("option", "name", "exit_code"),
    [
        ([], "unchanged", 0),
        ([], "changed", 0),
        ([], "missing", 0),
        ([], "broken", 1),
        (["--check"], "unchanged", 0),
        (["--check"], "changed", 1),
        (["--check"], "missing", 0),
        (["--check"], "broken", 1),
        (["--write"], "unchanged", 0),
        (["--write"], "changed", 0),
        (["--write"], "missing", 0),
        (["--write"], "broken", 1),
    ],
)
def test_main(notebooks: Path, option: list[str], name: str, exit_code: int) -> None:
    """Test exit codes, and that files are changed only when they should be."""
    path = notebooks / f"{name}.ipynb"
    before = path.read_text()
    assert main([*option, str(path)]) == exit_code

    if option == ["--write"] and name in ("changed", "missing"):
        assert json.loads(path.read_text()) == notebook([result("new")])
    else:
        assert path.read_text() == before


def test_main_continues_after_failure(
    notebooks: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Test that other notebooks are still updated if one of them fails."""
    assert main(["--write", str(notebooks)]) == 1
    output = capsys.readouterr().out
    assert "RuntimeError: problem" in output
    assert (
        "4 notebooks: 1 failed, 1 with changed outputs, "
        "1 without stored outputs, 1 unchanged"
    ) in output
    for name in ("changed", "missing"):
        contents = json.loads((notebooks / f"{name}.ipynb").read_text())
        assert contents == notebook([result("new")])


def test_summary(notebooks: Path, tmp_path: Path) -> None:
    """Test that the summary is appended and describes each problem."""
    summary = tmp_path / "summary.md"
    summary.write_text("existing text\n")
    main(["--summary", str(summary), str(notebooks)])
    text = summary.read_text()
    assert text.startswith("existing text\n## Example notebooks\n")
    assert "4 notebooks: 1 failed" in text
    assert "broken.ipynb`: FAILED" in text
    assert "  RuntimeError: problem\n" in text
    assert "changed.ipynb`: outputs changed" in text
    assert "  code cell 1: text/plain changed\n" in text
    assert "unchanged.ipynb" not in text


@pytest.mark.parametrize(
    ("path", "expected"),
    [
        (ROOT / "src" / "plasmapy" / "a.py", Path("src/plasmapy/a.py")),
        (ROOT / "docs" / "a.py", Path("docs/a.py")),
        (ROOT / ".venv" / "lib" / "site-packages" / "a.py", Path("site-packages/a.py")),
        (Path("/tmp/ipykernel_123/456.py"), "<cell>"),  # noqa: S108
    ],
)
def test_write_removes_local_paths(
    path: Path, expected: Path | str, notebooks: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Test that only the paths in printed text are changed when stored."""
    text = "{}:1: \x1b[31mUserWarning\x1b[0m: 0x7f3a 1.50\n"
    contents = notebook([stream(text.format(path), "stderr")])
    monkeypatch.setattr(execute_notebooks, "_execute", lambda *_: contents)
    file = notebooks / "changed.ipynb"
    assert main(["--write", str(file)]) == 0

    stored = json.loads(file.read_text())["cells"][1]["outputs"][0]["text"]
    assert stored == text.format(expected)


def svg_output(*, date: str, identifier: str, height: float) -> dict[str, Any]:
    """Create an output with an SVG figure like those made by Matplotlib."""
    svg = f"""<svg>
     <metadata><dc:date>{date}</dc:date></metadata>
     <path d="M 57.6 {height}" clip-path="url(#p{identifier})"/>
     <clipPath id="p{identifier}"/>
    </svg>"""
    return {
        "output_type": "display_data",
        "data": {"image/svg+xml": svg, "text/plain": "<Figure size 640x480>"},
        "metadata": {},
    }


@pytest.mark.parametrize(
    ("height", "expected"),
    [(307.584, []), (369.1008, ["code cell 1: image/svg+xml changed"])],
)
def test_compare_svg(height: float, expected: list[str]) -> None:
    """Test that only the date and identifiers of SVG figures are ignored."""
    old = svg_output(date="2026-12-31", identifier="0123456789", height=307.584)
    new = svg_output(date="2027-01-02", identifier="abcdef0123", height=height)
    assert compare_outputs(notebook([old]), notebook([new])) == expected


@pytest.mark.parametrize(
    ("machine", "expected"),
    [("x86_64", "Haswell"), ("AMD64", "Haswell"), ("arm64", "0")],
)
def test_processor_settings(
    machine: str, expected: str, notebooks: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Test that settings for x86-64 processors are only used with them."""
    monkeypatch.setattr(platform, "machine", lambda: machine)
    main([str(notebooks / "unchanged.ipynb")])
    assert os.environ["OPENBLAS_CORETYPE"] == expected
