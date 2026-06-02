"""End-to-end tests for `clonalkin compare` and PDF handling (CLAUDE.md §6, §7)."""

import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from clonalkin.cli import app
from clonalkin.models import PairResult

runner = CliRunner()
EXAMPLES = Path(__file__).parent.parent / "data" / "examples"


def _compare(example: str, tmp_path: Path, assay: str, genome: str = "grch38") -> PairResult:
    src = EXAMPLES / example
    out = tmp_path / example
    result = runner.invoke(
        app,
        [
            "compare",
            "--sample-a",
            str(src / "sample_a.maf"),
            "--sample-b",
            str(src / "sample_b.maf"),
            "--seg-a",
            str(src / "sample_a.seg"),
            "--seg-b",
            str(src / "sample_b.seg"),
            "--assay",
            assay,
            "--genome",
            genome,
            "--out",
            str(out),
            "--format",
            "html,json",
        ],
    )
    assert result.exit_code == 0, result.output
    assert (out / "report.html").exists()
    assert (out / "result.json").exists()
    return PairResult.model_validate_json((out / "result.json").read_text())


def test_compare_related_example(tmp_path: Path) -> None:
    res = _compare("related", tmp_path, "tumor-normal")
    assert res.verdict.value == "related"
    assert res.copy_number is not None


def test_compare_independent_example(tmp_path: Path) -> None:
    res = _compare("independent", tmp_path, "tumor-only")
    assert res.verdict.value == "independent"


def test_compare_low_power_example(tmp_path: Path) -> None:
    res = _compare("low_power", tmp_path, "tumor-only", genome="grch37")
    assert res.verdict.value == "indeterminate"
    assert "power" in res.power_note.lower()


def test_compare_germline_confounded_does_not_call_related(tmp_path: Path) -> None:
    res = _compare("germline_confounded", tmp_path, "tumor-only")
    assert res.verdict.value != "related"
    assert res.germline  # predisposition/common germline surfaced


def test_report_html_self_contained(tmp_path: Path) -> None:
    _compare("related", tmp_path, "tumor-normal")
    html = (tmp_path / "related" / "report.html").read_text()
    assert "Not a validated IVD" in html
    assert 'src="http' not in html


def test_pdf_requires_weasyprint(tmp_path: Path) -> None:
    from importlib.util import find_spec

    from clonalkin.report.pdf import render_pdf

    if find_spec("weasyprint") is None:
        with pytest.raises(RuntimeError, match="weasyprint"):
            render_pdf("<html></html>", tmp_path / "x.pdf")


def test_result_json_is_valid_json(tmp_path: Path) -> None:
    _compare("related", tmp_path, "tumor-normal")
    data = json.loads((tmp_path / "related" / "result.json").read_text())
    assert data["verdict"] == "related"
    assert "posterior" in data and "bayes_factor" in data
