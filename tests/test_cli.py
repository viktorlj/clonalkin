"""Smoke tests for the typer CLI surface (CLAUDE.md §7)."""

from pathlib import Path

from typer.testing import CliRunner

from clonalkin.cli import app

runner = CliRunner()


def test_help_lists_all_commands() -> None:
    result = runner.invoke(app, ["--help"])
    assert result.exit_code == 0
    for cmd in ("compare", "batch", "make-reference", "simulate"):
        assert cmd in result.output


def test_version() -> None:
    result = runner.invoke(app, ["--version"])
    assert result.exit_code == 0
    assert "clonalkin" in result.output


def test_simulate_command_writes_files(tmp_path: Path) -> None:
    out = tmp_path / "sim"
    result = runner.invoke(
        app,
        [
            "simulate",
            "--mode",
            "related",
            "--n-shared",
            "5",
            "--n-private",
            "10",
            "--out",
            str(out),
            "--seed",
            "1",
        ],
    )
    assert result.exit_code == 0, result.output
    assert (out / "sample_a.maf").exists()
    assert (out / "sample_b.maf").exists()
    assert (out / "sample_a.seg").exists()
    assert (out / "truth.json").exists()


def test_unimplemented_command_errors_clearly() -> None:
    result = runner.invoke(
        app,
        [
            "compare",
            "--sample-a",
            "a.maf",
            "--sample-b",
            "b.maf",
            "--assay",
            "tumor-normal",
            "--genome",
            "grch38",
            "--out",
            "out",
        ],
    )
    assert result.exit_code != 0
    assert isinstance(result.exception, NotImplementedError)
