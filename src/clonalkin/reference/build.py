"""Build the GENIE-derived frequency parquet (CLAUDE.md §8).

Reads a GENIE mutation export (MAF-style TSV), counts how many distinct samples
carry each variant at exact / amino-acid / gene granularity, flags recurrent
hotspots, and writes a self-describing parquet via
:meth:`clonalkin.reference.frequencies.FrequencyTable.write_parquet`. Provenance
(GENIE version, panel, cohort size) is recorded in the table metadata.

**Coverage caveat (v1).** ``f_v`` should use *samples with adequate coverage at the
locus* as the denominator, which is panel-dependent (panel bias is a real confounder).
A panel BED, if given, restricts *which loci* enter the table, but the denominator is
currently the full cohort size ``N`` for every locus. True per-locus, panel-aware
coverage (from GENIE's assay/sample tables) is a documented TODO for Phase 8. This is
recorded in ``findings.md``.

polars is imported lazily; this is a CLI-only builder, never imported by the core.
"""

from __future__ import annotations

import bisect
from pathlib import Path

from clonalkin.io.normalize import canonical_key
from clonalkin.reference.frequencies import FrequencyTable, _aa_key

_NULL = frozenset({"", ".", "NA", "na", "-", "None"})


def _is_null(value: object) -> bool:
    return value is None or str(value).strip() in _NULL


def _opt(value: object) -> str | None:
    if value is None:
        return None
    s = str(value).strip()
    return None if s in _NULL else s


def _load_bed(path: str | Path) -> dict[str, tuple[list[int], list[int]]]:
    """Parse a BED into per-chrom (sorted starts, matching ends) for bisect lookup."""
    from clonalkin.io.normalize import normalize_chrom

    intervals: dict[str, list[tuple[int, int]]] = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        chrom = normalize_chrom(parts[0])
        intervals.setdefault(chrom, []).append((int(parts[1]), int(parts[2])))

    out: dict[str, tuple[list[int], list[int]]] = {}
    for chrom, ivs in intervals.items():
        ivs.sort()
        out[chrom] = ([s for s, _ in ivs], [e for _, e in ivs])
    return out


def _covered(bed: dict[str, tuple[list[int], list[int]]], chrom: str, pos: int) -> bool:
    """True if 1-based ``pos`` lies in any BED interval (0-based half-open) on ``chrom``."""
    from clonalkin.io.normalize import normalize_chrom

    entry = bed.get(normalize_chrom(chrom))
    if entry is None:
        return False
    starts, ends = entry
    # rightmost interval whose start <= pos-1
    idx = bisect.bisect_right(starts, pos - 1) - 1
    return idx >= 0 and (pos - 1) < ends[idx]


def build_reference(
    genie_mutations: str | Path,
    panel_bed: str | Path | None,
    out: str | Path,
    *,
    genie_version: str | None = None,
    panel_name: str | None = None,
    hotspot_min_freq: float = 0.01,
    hotspot_min_count: int = 2,
) -> FrequencyTable:
    """Build a frequency parquet from a GENIE export intersected with an optional panel."""
    import polars as pl

    df = pl.read_csv(
        genie_mutations,
        separator="\t",
        comment_prefix="#",
        infer_schema_length=0,
        null_values=[],
    )
    bed = _load_bed(panel_bed) if panel_bed is not None else None

    exact: dict[str, set[str]] = {}
    aa: dict[str, set[str]] = {}
    gene_tbl: dict[str, set[str]] = {}
    all_samples: set[str] = set()

    for row in df.iter_rows(named=True):
        chrom = _opt(row.get("Chromosome"))
        start = _opt(row.get("Start_Position"))
        alt_raw = row.get("Tumor_Seq_Allele2")
        barcode = _opt(row.get("Tumor_Sample_Barcode")) or "__nobarcode__"
        if chrom is None or start is None or _is_null(alt_raw):
            continue
        all_samples.add(barcode)

        start_i = int(float(start))
        ref_raw = row.get("Reference_Allele")
        if bed is not None and not _covered(bed, chrom, start_i):
            continue

        src_pos = start_i + 1 if _is_null(ref_raw) else start_i
        key = canonical_key(chrom, src_pos, str(ref_raw or "-"), str(alt_raw))
        exact.setdefault(key, set()).add(barcode)

        gene = _opt(row.get("Hugo_Symbol"))
        hgvsp = _opt(row.get("HGVSp_Short"))
        if gene:
            gene_tbl.setdefault(gene, set()).add(barcode)
            if hgvsp:
                aa.setdefault(_aa_key(gene, hgvsp), set()).add(barcode)

    n_total = len(all_samples)
    hotspot_keys = {
        key
        for key, samples in exact.items()
        if len(samples) >= hotspot_min_count
        and (n_total > 0 and len(samples) / n_total >= hotspot_min_freq)
    }

    table = FrequencyTable(
        exact={k: (len(s), n_total) for k, s in exact.items()},
        aa={k: (len(s), n_total) for k, s in aa.items()},
        gene={k: (len(s), n_total) for k, s in gene_tbl.items()},
        hotspot_keys=frozenset(hotspot_keys),
        n_total=n_total,
        meta={
            "reference_name": "GENIE",
            "genie_version": genie_version,
            "panel": panel_name or (str(panel_bed) if panel_bed else None),
            "hotspot_min_freq": hotspot_min_freq,
            "hotspot_min_count": hotspot_min_count,
        },
    )
    table.write_parquet(out)
    return table
