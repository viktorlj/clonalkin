"""Tests for the cohort batch runner (CLAUDE.md §7)."""

from pathlib import Path

import pytest
from typer.testing import CliRunner

from clonalkin.batch import BatchError, run_batch
from clonalkin.cli import app
from clonalkin.models import ScoringConfig

runner = CliRunner()
EXAMPLES = Path(__file__).parent.parent / "data" / "examples"
CONFIG = ScoringConfig()

_HEADER = "pair_id\tsample_a\tsample_b\tseg_a\tseg_b\tassay\tgenome\n"


def _row(pair_id: str, example: str, assay: str, genome: str = "grch38") -> str:
    d = EXAMPLES / example
    return (
        f"{pair_id}\t{d / 'sample_a.maf'}\t{d / 'sample_b.maf'}\t"
        f"{d / 'sample_a.seg'}\t{d / 'sample_b.seg'}\t{assay}\t{genome}\n"
    )


def _manifest(tmp_path: Path, *rows: str) -> Path:
    m = tmp_path / "pairs.tsv"
    m.write_text(_HEADER + "".join(rows))
    return m


def test_batch_runs_all_pairs(tmp_path: Path) -> None:
    manifest = _manifest(
        tmp_path,
        _row("p_related", "related", "tumor-normal"),
        _row("p_indep", "independent", "tumor-only"),
    )
    out = tmp_path / "results"
    summary = run_batch(manifest, out, config=CONFIG, jobs=1)
    assert summary.n_total == 2
    assert summary.n_completed == 2 and summary.n_failed == 0
    assert (out / "p_related" / "result.json").exists()
    assert (out / "p_indep" / "result.json").exists()
    assert (out / "batch_status.tsv").exists()
    verdicts = {o.pair_id: o.verdict for o in summary.outcomes}
    assert verdicts["p_related"] == "related"
    assert verdicts["p_indep"] == "independent"


def test_batch_is_resumable(tmp_path: Path) -> None:
    manifest = _manifest(tmp_path, _row("p1", "related", "tumor-normal"))
    out = tmp_path / "results"
    run_batch(manifest, out, config=CONFIG, jobs=1)
    marker = out / "p1" / "result.json"
    mtime = marker.stat().st_mtime_ns

    summary = run_batch(manifest, out, config=CONFIG, jobs=1)  # second run
    assert summary.n_skipped == 1 and summary.n_completed == 0
    assert marker.stat().st_mtime_ns == mtime  # not rewritten

    forced = run_batch(manifest, out, config=CONFIG, jobs=1, force=True)
    assert forced.n_completed == 1 and forced.n_skipped == 0


def test_one_bad_pair_does_not_sink_the_run(tmp_path: Path) -> None:
    bad = f"p_bad\t{tmp_path / 'nope_a.maf'}\t{tmp_path / 'nope_b.maf'}\t\t\ttumor-only\tgrch38\n"
    manifest = _manifest(tmp_path, _row("p_ok", "related", "tumor-normal"), bad)
    out = tmp_path / "results"
    summary = run_batch(manifest, out, config=CONFIG, jobs=1)
    assert summary.n_completed == 1 and summary.n_failed == 1
    by_id = {o.pair_id: o for o in summary.outcomes}
    assert by_id["p_ok"].status == "completed"
    assert by_id["p_bad"].status == "failed" and by_id["p_bad"].message


def test_row_missing_assay_is_failed_not_fatal(tmp_path: Path) -> None:
    m = tmp_path / "pairs.tsv"
    d = EXAMPLES / "related"
    m.write_text(
        f"pair_id\tsample_a\tsample_b\np_noassay\t{d / 'sample_a.maf'}\t{d / 'sample_b.maf'}\n"
    )
    out = tmp_path / "results"
    summary = run_batch(m, out, config=CONFIG, jobs=1)  # no --assay/--genome default
    assert summary.n_failed == 1
    assert "assay" in summary.outcomes[0].message


def test_status_log_in_manifest_order(tmp_path: Path) -> None:
    manifest = _manifest(
        tmp_path,
        _row("zeta", "related", "tumor-normal"),
        _row("alpha", "independent", "tumor-only"),
    )
    out = tmp_path / "results"
    run_batch(manifest, out, config=CONFIG, jobs=1)
    lines = (out / "batch_status.tsv").read_text().splitlines()
    assert lines[0].split("\t")[0] == "pair_id"
    assert lines[1].startswith("zeta\t")  # manifest order preserved, not sorted
    assert lines[2].startswith("alpha\t")


def test_missing_manifest_raises_batch_error(tmp_path: Path) -> None:
    with pytest.raises(BatchError, match="not found"):
        run_batch(tmp_path / "absent.tsv", tmp_path / "out", config=CONFIG)


def test_duplicate_pair_id_raises(tmp_path: Path) -> None:
    manifest = _manifest(
        tmp_path,
        _row("dup", "related", "tumor-normal"),
        _row("dup", "independent", "tumor-only"),
    )
    with pytest.raises(BatchError, match="duplicate"):
        run_batch(manifest, tmp_path / "out", config=CONFIG)


def test_deterministic_results(tmp_path: Path) -> None:
    manifest = _manifest(tmp_path, _row("p1", "related", "tumor-normal"))
    run_batch(manifest, tmp_path / "r1", config=CONFIG, jobs=1)
    run_batch(manifest, tmp_path / "r2", config=CONFIG, jobs=1)
    a = (tmp_path / "r1" / "p1" / "result.json").read_text()
    b = (tmp_path / "r2" / "p1" / "result.json").read_text()
    assert a == b


def test_parallel_matches_serial(tmp_path: Path) -> None:
    rows = [
        _row("p_rel", "related", "tumor-normal"),
        _row("p_ind", "independent", "tumor-only"),
    ]
    serial = run_batch(_manifest(tmp_path, *rows), tmp_path / "s", config=CONFIG, jobs=1)
    parallel = run_batch(_manifest(tmp_path, *rows), tmp_path / "p", config=CONFIG, jobs=2)
    assert parallel.n_completed == serial.n_completed == 2
    s_json = (tmp_path / "s" / "p_rel" / "result.json").read_text()
    p_json = (tmp_path / "p" / "p_rel" / "result.json").read_text()
    assert s_json == p_json  # deterministic regardless of worker count


def test_cli_batch_exit_codes(tmp_path: Path) -> None:
    # All good → exit 0.
    ok = _manifest(tmp_path, _row("p_ok", "related", "tumor-normal"))
    r = runner.invoke(
        app, ["batch", "--manifest", str(ok), "--out-root", str(tmp_path / "o1"), "--jobs", "1"]
    )
    assert r.exit_code == 0, r.output

    # One bad pair → exit 1.
    bad = tmp_path / "bad.tsv"
    bad.write_text(
        _HEADER + f"p_bad\t{tmp_path / 'x.maf'}\t{tmp_path / 'y.maf'}\t\t\ttumor-only\tgrch38\n"
    )
    r = runner.invoke(
        app, ["batch", "--manifest", str(bad), "--out-root", str(tmp_path / "o2"), "--jobs", "1"]
    )
    assert r.exit_code == 1

    # Missing manifest → exit 2.
    r = runner.invoke(
        app,
        ["batch", "--manifest", str(tmp_path / "absent.tsv"), "--out-root", str(tmp_path / "o3")],
    )
    assert r.exit_code == 2
