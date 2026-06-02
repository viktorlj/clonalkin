"""``.seg`` copy-number reading and writing (CLAUDE.md §5).

Reads IGV/GISTIC-style segmentation (``ID, chrom, loc.start, loc.end, num.mark,
seg.mean``) into :class:`~clonalkin.models.CopySegment`. Column names are matched
flexibly (dots, spaces, case, common synonyms). Gaps/overlaps between segments are
left intact — they are a concern for the binning step in
:mod:`clonalkin.scoring.copynumber`, not the parser. Segments are read verbatim;
downstream code never mutates them.
"""

from __future__ import annotations

from pathlib import Path

import polars as pl

from clonalkin.io.normalize import normalize_chrom
from clonalkin.models import CopySegment

# Map normalised header tokens -> our field. First match wins per field.
_ID_KEYS = ("id", "sample", "sample_id")
_CHROM_KEYS = ("chrom", "chromosome", "chr")
_START_KEYS = ("loc_start", "start", "start_position")
_END_KEYS = ("loc_end", "end", "end_position")
_NUMMARK_KEYS = ("num_mark", "num_marks", "num_probes", "probes")
_SEGMEAN_KEYS = ("seg_mean", "segment_mean", "mean", "log2", "log2ratio")


def _norm_header(name: str) -> str:
    return name.strip().lower().replace(".", "_").replace(" ", "_")


def _find(colmap: dict[str, str], keys: tuple[str, ...]) -> str | None:
    for k in keys:
        if k in colmap:
            return colmap[k]
    return None


def read_seg(path: str | Path, *, sample_id: str | None = None) -> list[CopySegment]:
    """Read a ``.seg`` file. If ``sample_id`` is given, return only that sample's rows."""
    df = pl.read_csv(
        path,
        separator="\t",
        comment_prefix="#",
        infer_schema_length=0,
        null_values=[],
    )
    # original-name lookup keyed by normalised token
    colmap = {_norm_header(c): c for c in df.columns}

    id_col = _find(colmap, _ID_KEYS)
    chrom_col = _find(colmap, _CHROM_KEYS)
    start_col = _find(colmap, _START_KEYS)
    end_col = _find(colmap, _END_KEYS)
    mean_col = _find(colmap, _SEGMEAN_KEYS)
    mark_col = _find(colmap, _NUMMARK_KEYS)

    missing = [
        name
        for name, col in (
            ("chrom", chrom_col),
            ("start", start_col),
            ("end", end_col),
            ("seg.mean", mean_col),
        )
        if col is None
    ]
    if missing or chrom_col is None or start_col is None or end_col is None or mean_col is None:
        raise ValueError(f".seg is missing required column(s): {missing}; saw {df.columns}")

    segments: list[CopySegment] = []
    for row in df.iter_rows(named=True):
        sid = str(row[id_col]) if id_col else "sample"
        if sample_id is not None and sid != sample_id:
            continue
        mark_raw = row.get(mark_col) if mark_col else None
        segments.append(
            CopySegment(
                sample_id=sid,
                chrom=normalize_chrom(str(row[chrom_col])),
                start=int(float(row[start_col])),
                end=int(float(row[end_col])),
                num_mark=int(float(mark_raw)) if mark_raw not in (None, "", ".") else None,
                seg_mean=float(row[mean_col]),
            )
        )
    return segments


_SEG_COLUMNS = ("ID", "chrom", "loc.start", "loc.end", "num.mark", "seg.mean")


def write_seg(segments: list[CopySegment], path: str | Path) -> None:
    """Write segments to a standard IGV/GISTIC ``.seg`` file."""
    rows = [
        {
            "ID": s.sample_id,
            "chrom": s.chrom,
            "loc.start": str(s.start),
            "loc.end": str(s.end),
            "num.mark": "" if s.num_mark is None else str(s.num_mark),
            "seg.mean": repr(s.seg_mean),
        }
        for s in segments
    ]
    df = pl.DataFrame(rows, schema=dict.fromkeys(_SEG_COLUMNS, pl.Utf8))
    df.write_csv(path, separator="\t", quote_style="never")
