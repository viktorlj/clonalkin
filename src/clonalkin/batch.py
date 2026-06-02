"""Cohort batch runner for HPC (CLAUDE.md §7).

`run_batch` processes a TSV manifest (one tumour pair per row): embarrassingly
parallel, **resumable** (pairs with existing complete output are skipped), with a
per-pair status log, and it **never crashes the whole run on one bad pair** — a
failing pair is recorded and the rest proceed. Results are deterministic given the
inputs + config; the status log is written in manifest order regardless of
completion order.

Manifest columns (tab-separated, header row):
  required: ``pair_id``, ``sample_a``, ``sample_b``
  optional: ``seg_a``, ``seg_b``, ``assay``, ``genome``, ``reference``
Relative sample/seg/reference paths resolve against the manifest's directory.
``assay``/``genome``/``reference`` fall back to the batch-level defaults if absent.

Exit-code policy is set by the CLI: 0 = no failures, 1 = >=1 pair failed, 2 = a
manifest/setup error (raised here as :class:`BatchError`).
"""

from __future__ import annotations

import concurrent.futures as cf
import os
from functools import lru_cache
from pathlib import Path

import polars as pl
from pydantic import BaseModel, ConfigDict

from clonalkin.models import AssayType, Genome, ScoringConfig
from clonalkin.pipeline import (
    compare_samples,
    load_reference_or_bundled,
    read_sample,
    write_outputs,
)

_REQUIRED_COLUMNS = ("pair_id", "sample_a", "sample_b")


class BatchError(Exception):
    """A fatal manifest/setup error (maps to exit code 2)."""


class PairTask(BaseModel):
    """A fully-resolved unit of work for one pair (picklable across processes)."""

    model_config = ConfigDict(frozen=True)

    pair_id: str
    sample_a: Path
    sample_b: Path
    seg_a: Path | None
    seg_b: Path | None
    assay: AssayType
    genome: Genome
    reference: Path | None
    out_dir: Path
    formats: tuple[str, ...]
    config: ScoringConfig


class PairOutcome(BaseModel):
    """The result of attempting one pair."""

    pair_id: str
    status: str  # "completed" | "skipped" | "failed"
    verdict: str | None = None
    posterior: float | None = None
    message: str = ""


class BatchSummary(BaseModel):
    n_total: int
    n_completed: int
    n_skipped: int
    n_failed: int
    outcomes: list[PairOutcome]


@lru_cache(maxsize=8)
def _load_freq_cached(reference: str | None):
    """Load (and cache per process) the frequency table for a reference path."""
    return load_reference_or_bundled(reference)


def _process_pair(task: PairTask) -> PairOutcome:
    """Run one pair end-to-end. Catches everything so one bad pair can't sink the run."""
    try:
        frequencies = _load_freq_cached(str(task.reference) if task.reference else None)
        sa = read_sample(task.sample_a, genome=task.genome, assay=task.assay, seg=task.seg_a)
        sb = read_sample(task.sample_b, genome=task.genome, assay=task.assay, seg=task.seg_b)
        result = compare_samples(sa, sb, frequencies=frequencies, config=task.config)
        write_outputs(result, sa.segments, sb.segments, task.out_dir, task.formats)
        return PairOutcome(
            pair_id=task.pair_id,
            status="completed",
            verdict=result.verdict.value,
            posterior=result.posterior,
            message=result.power_note,
        )
    except Exception as exc:
        return PairOutcome(
            pair_id=task.pair_id, status="failed", message=f"{type(exc).__name__}: {exc}"
        )


def _resolve(base: Path, value: str | None) -> Path | None:
    if value is None or value.strip() in ("", ".", "NA"):
        return None
    p = Path(value)
    return p if p.is_absolute() else (base / p)


def _read_manifest(manifest: Path) -> list[dict[str, str | None]]:
    if not manifest.exists():
        raise BatchError(f"manifest not found: {manifest}")
    df = pl.read_csv(
        manifest, separator="\t", comment_prefix="#", infer_schema_length=0, null_values=[]
    )
    missing = [c for c in _REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        raise BatchError(f"manifest missing required column(s): {missing}; saw {df.columns}")
    rows = [
        {k: (None if v is None or str(v).strip() == "" else str(v)) for k, v in row.items()}
        for row in df.iter_rows(named=True)
    ]
    if not rows:
        raise BatchError("manifest has no data rows")
    ids = [r["pair_id"] for r in rows]
    dupes = {i for i in ids if i is not None and ids.count(i) > 1}
    if dupes:
        raise BatchError(f"duplicate pair_id(s) in manifest: {sorted(dupes)}")
    if any(r["pair_id"] is None for r in rows):
        raise BatchError("every row must have a pair_id")
    return rows


def _build_task(
    row: dict[str, str | None],
    *,
    base: Path,
    out_root: Path,
    config: ScoringConfig,
    default_assay: AssayType | None,
    default_genome: Genome | None,
    reference: Path | None,
    formats: tuple[str, ...],
) -> PairTask:
    """Resolve one manifest row into a PairTask, raising ValueError on a row-level problem."""
    pair_id = row["pair_id"]
    assert pair_id is not None
    assay_s = row.get("assay") or (default_assay.value if default_assay else None)
    genome_s = row.get("genome") or (default_genome.value if default_genome else None)
    if assay_s is None:
        raise ValueError("no assay (provide column 'assay' or --assay)")
    if genome_s is None:
        raise ValueError("no genome (provide column 'genome' or --genome)")
    sample_a = _resolve(base, row.get("sample_a"))
    sample_b = _resolve(base, row.get("sample_b"))
    if sample_a is None or sample_b is None:
        raise ValueError("sample_a and sample_b are required")
    row_ref = _resolve(base, row.get("reference"))
    return PairTask(
        pair_id=pair_id,
        sample_a=sample_a,
        sample_b=sample_b,
        seg_a=_resolve(base, row.get("seg_a")),
        seg_b=_resolve(base, row.get("seg_b")),
        assay=AssayType(assay_s),
        genome=Genome(genome_s),
        reference=row_ref if row_ref is not None else reference,
        out_dir=out_root / pair_id,
        formats=formats,
        config=config,
    )


def run_batch(
    manifest: str | Path,
    out_root: str | Path,
    *,
    config: ScoringConfig,
    default_assay: AssayType | None = None,
    default_genome: Genome | None = None,
    reference: Path | None = None,
    formats: tuple[str, ...] = ("html", "json"),
    jobs: int = 0,
    force: bool = False,
) -> BatchSummary:
    """Run every pair in ``manifest``; write outputs under ``out_root`` and a status log."""
    manifest = Path(manifest)
    out_root = Path(out_root)
    out_root.mkdir(parents=True, exist_ok=True)
    base = manifest.resolve().parent

    rows = _read_manifest(manifest)
    order = [r["pair_id"] for r in rows]

    tasks: list[PairTask] = []
    outcomes: dict[str, PairOutcome] = {}
    for row in rows:
        pair_id = row["pair_id"]
        assert pair_id is not None
        try:
            task = _build_task(
                row,
                base=base,
                out_root=out_root,
                config=config,
                default_assay=default_assay,
                default_genome=default_genome,
                reference=reference,
                formats=formats,
            )
        except ValueError as exc:
            outcomes[pair_id] = PairOutcome(pair_id=pair_id, status="failed", message=str(exc))
            continue
        # Resumable: skip pairs whose machine-readable output already exists.
        if not force and (task.out_dir / "result.json").exists():
            outcomes[pair_id] = PairOutcome(
                pair_id=pair_id, status="skipped", message="result.json already present"
            )
            continue
        tasks.append(task)

    workers = jobs if jobs and jobs > 0 else (os.cpu_count() or 1)
    if workers <= 1 or len(tasks) <= 1:
        for task in tasks:
            outcomes[task.pair_id] = _process_pair(task)
    else:
        with cf.ProcessPoolExecutor(max_workers=workers) as pool:
            for outcome in pool.map(_process_pair, tasks):
                outcomes[outcome.pair_id] = outcome

    ordered = [outcomes[pid] for pid in order if pid is not None and pid in outcomes]
    _write_status(out_root / "batch_status.tsv", ordered)

    return BatchSummary(
        n_total=len(ordered),
        n_completed=sum(o.status == "completed" for o in ordered),
        n_skipped=sum(o.status == "skipped" for o in ordered),
        n_failed=sum(o.status == "failed" for o in ordered),
        outcomes=ordered,
    )


def _write_status(path: Path, outcomes: list[PairOutcome]) -> None:
    df = pl.DataFrame(
        {
            "pair_id": [o.pair_id for o in outcomes],
            "status": [o.status for o in outcomes],
            "verdict": [o.verdict or "" for o in outcomes],
            "posterior": ["" if o.posterior is None else f"{o.posterior:.4f}" for o in outcomes],
            "message": [o.message.replace("\t", " ").replace("\n", " ") for o in outcomes],
        },
        schema=dict.fromkeys(("pair_id", "status", "verdict", "posterior", "message"), pl.Utf8),
    )
    df.write_csv(path, separator="\t", quote_style="never")
