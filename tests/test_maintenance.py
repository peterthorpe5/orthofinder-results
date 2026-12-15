"""Protect documentation contracts and the displayed GitHub measurement."""

import ast
import json
import runpy
import sys
from importlib import import_module
from importlib.metadata import version
from pathlib import Path
from xml.etree import ElementTree

import pytest

ROOT = Path(__file__).resolve().parents[1]


def test_biopython_extensions() -> None:
    """Load the binary modules used by alignment, structure and tree readers.

    Returns:
        None. A broken binary fails here even if pip's dependency checks pass.
    """
    if sys.platform == "darwin" and sys.version_info[:2] == (3, 12):
        assert version("biopython") == "1.86"
    for name in ("Bio.Align._aligncore", "Bio.PDB.ccealign", "Bio.Nexus.cnexus"):
        import_module(name=name)


def test_documented_parameters_and_results() -> None:
    """Enforce input names and an explicit return or yield contract on production Python."""
    errors = []
    for directory in ("src", "scripts"):
        for path in sorted((ROOT / directory).rglob("*.py")):
            for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
                if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    continue
                docs = ast.get_docstring(node) or ""
                args = node.args
                for parameter in [
                    *args.posonlyargs,
                    *args.args,
                    *args.kwonlyargs,
                    args.vararg,
                    args.kwarg,
                ]:
                    if (
                        parameter
                        and parameter.arg not in {"self", "cls"}
                        and ("Args:" not in docs or parameter.arg + ":" not in docs)
                    ):
                        errors.append(f"{path.name}.{node.name}: {parameter.arg}")
                if "Returns:" not in docs and "Yields:" not in docs:
                    errors.append(f"{path.name}.{node.name}: result")
    assert not errors, errors


def test_measured_badge(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Combine executed statements and branch outcomes, rejecting line-only reports."""
    main = runpy.run_path(str(ROOT / "scripts/coverage_badge.py"))["main"]
    report = tmp_path / "coverage.json"
    badge = tmp_path / "coverage.svg"
    summary = tmp_path / "summary"
    monkeypatch.setenv("GITHUB_STEP_SUMMARY", str(summary))
    for taken, status in ((19, 0), (17, 1), (22, 2)):
        report.write_text(
            json.dumps(
                {
                    "totals": {
                        "num_statements": 80,
                        "num_branches": 20,
                        "covered_lines": 78,
                        "covered_branches": taken,
                        "percent_covered": 78 + taken,
                    }
                }
            )
        )
        assert main(argv=["--report", str(report), "--badge", str(badge)]) == status
        if status != 2:
            assert f"{78 + taken}.00%" in ElementTree.parse(badge).getroot().attrib["aria-label"]
            assert f"{taken}/20" in summary.read_text()
