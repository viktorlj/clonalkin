"""MAF reading and writing (CLAUDE.md §5).

Parses GDC/Broad-style MAF into :class:`~clonalkin.models.SampleVariants`, storing
each variant in canonical (normalised) coordinates with its match ``key``. The MAF
indel *coordinate* convention is reconciled with VCF here so the two formats agree
base-for-base: a MAF insertion records ``Start_Position`` as the base *before* the
insertion, so the anchor-free position is ``Start_Position + 1``; a MAF deletion's
``Start_Position`` already equals the first deleted base.

polars is used for the tabular read. The numeric core never touches this module, so
polars stays on the CLI side only.
"""

from __future__ import annotations

from pathlib import Path

import polars as pl

from clonalkin.io.normalize import canonical_key, normalize_alleles, normalize_chrom
from clonalkin.models import (
    AssayType,
    CopySegment,
    Genome,
    SampleVariants,
    Variant,
)

# Null tokens that mean "no value" in a MAF cell.
_NULL = frozenset({"", ".", "NA", "na", "-", "None"})

# Candidate population-AF columns (gnomAD POPMAX et al.), in preference order (§3.1).
_POP_AF_COLUMNS = (
    "gnomAD_AF_popmax",
    "gnomADg_AF_popmax",
    "gnomAD_AF",
    "AF_popmax",
    "ExAC_AF",
    "AF",
)


def _opt_str(value: object) -> str | None:
    if value is None:
        return None
    s = str(value).strip()
    return None if s in _NULL else s


def _opt_int(value: object) -> int | None:
    s = _opt_str(value)
    if s is None:
        return None
    try:
        return int(float(s))
    except ValueError:
        return None


def _opt_count(value: object) -> int | None:
    """Parse a non-negative depth/count; treat negative sentinels (e.g. GENIE -1) as missing."""
    n = _opt_int(value)
    return None if n is None or n < 0 else n


def _opt_float(value: object) -> float | None:
    s = _opt_str(value)
    if s is None:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def _opt_af(value: object) -> float | None:
    """Parse a population AF in [0, 1]; out-of-range sentinels (e.g. -1) become missing."""
    f = _opt_float(value)
    return None if f is None or not (0.0 <= f <= 1.0) else f


def _is_null_allele(allele: object) -> bool:
    return _opt_str(allele) is None


def read_maf(
    path: str | Path,
    *,
    genome: Genome,
    assay: AssayType,
    sample_id: str | None = None,
    panel: str | None = None,
    caller: str | None = None,
    segments: list[CopySegment] | None = None,
) -> SampleVariants:
    """Read a single-sample MAF into a :class:`SampleVariants`.

    If the MAF contains more than one ``Tumor_Sample_Barcode`` and ``sample_id`` is
    not given, a ``ValueError`` is raised — clonalkin operates on one sample at a
    time and silently merging tumours would be a correctness hazard.
    """
    df = pl.read_csv(
        path,
        separator="\t",
        comment_prefix="#",
        infer_schema_length=0,  # read everything as Utf8; we cast deliberately
        null_values=[],
    )
    cols = set(df.columns)

    barcode_col = "Tumor_Sample_Barcode"
    if barcode_col in cols:
        barcodes = [b for b in df[barcode_col].unique().to_list() if b is not None]
        if sample_id is None:
            if len(barcodes) > 1:
                raise ValueError(
                    f"MAF contains multiple samples {sorted(barcodes)}; pass sample_id="
                )
            resolved_id = barcodes[0] if barcodes else "sample"
        else:
            resolved_id = sample_id
            df = df.filter(pl.col(barcode_col) == sample_id)
            if df.height == 0:
                raise ValueError(f"sample_id={sample_id!r} not found in MAF")
    else:
        resolved_id = sample_id or "sample"

    pop_af_col = next((c for c in _POP_AF_COLUMNS if c in cols), None)

    variants: list[Variant] = []
    for row in df.iter_rows(named=True):
        chrom = _opt_str(row.get("Chromosome"))
        start = _opt_int(row.get("Start_Position"))
        ref_raw = row.get("Reference_Allele")
        alt_raw = row.get("Tumor_Seq_Allele2")
        if chrom is None or start is None or alt_raw is None:
            continue

        # Reconcile MAF insertion coordinate with the anchor-free convention.
        src_pos = start + 1 if _is_null_allele(ref_raw) else start
        npos, nref, nalt = normalize_alleles(src_pos, str(ref_raw or "-"), str(alt_raw))
        key = canonical_key(chrom, src_pos, str(ref_raw or "-"), str(alt_raw))

        variants.append(
            Variant(
                chrom=normalize_chrom(chrom),
                pos=npos,
                ref=nref,
                alt=nalt,
                key=key,
                gene=_opt_str(row.get("Hugo_Symbol")),
                hgvsp=_opt_str(row.get("HGVSp_Short")),
                variant_classification=_opt_str(row.get("Variant_Classification")),
                t_depth=_opt_count(row.get("t_depth")),
                t_ref_count=_opt_count(row.get("t_ref_count")),
                t_alt_count=_opt_count(row.get("t_alt_count")),
                pop_af=_opt_af(row.get(pop_af_col)) if pop_af_col else None,
            )
        )

    return SampleVariants(
        sample_id=resolved_id,
        genome=genome,
        assay=assay,
        variants=variants,
        segments=segments or [],
        panel=panel,
        caller=caller,
    )


# Column order written by :func:`write_maf`.
_WRITE_COLUMNS = (
    "Hugo_Symbol",
    "Chromosome",
    "Start_Position",
    "End_Position",
    "Reference_Allele",
    "Tumor_Seq_Allele2",
    "Variant_Classification",
    "HGVSp_Short",
    "t_depth",
    "t_ref_count",
    "t_alt_count",
    "gnomAD_AF",
    "Tumor_Sample_Barcode",
)


def _to_maf_row(v: Variant, sample_id: str) -> dict[str, str]:
    """Convert a canonical (anchor-free) variant back to MAF-native coordinates."""
    if v.alt == "":  # deletion
        start, end = v.pos, v.pos + len(v.ref) - 1
        ref_out, alt_out = v.ref, "-"
    elif v.ref == "":  # insertion
        start, end = v.pos - 1, v.pos
        ref_out, alt_out = "-", v.alt
    else:  # SNV / MNV
        start, end = v.pos, v.pos + len(v.ref) - 1
        ref_out, alt_out = v.ref, v.alt

    def s(x: object) -> str:
        return "" if x is None else str(x)

    return {
        "Hugo_Symbol": s(v.gene),
        "Chromosome": v.chrom,
        "Start_Position": str(start),
        "End_Position": str(end),
        "Reference_Allele": ref_out,
        "Tumor_Seq_Allele2": alt_out,
        "Variant_Classification": s(v.variant_classification),
        "HGVSp_Short": s(v.hgvsp),
        "t_depth": s(v.t_depth),
        "t_ref_count": s(v.t_ref_count),
        "t_alt_count": s(v.t_alt_count),
        "gnomAD_AF": s(v.pop_af),
        "Tumor_Sample_Barcode": sample_id,
    }


def write_maf(sample: SampleVariants, path: str | Path) -> None:
    """Write a :class:`SampleVariants` to a minimal, valid MAF."""
    rows = [_to_maf_row(v, sample.sample_id) for v in sample.variants]
    df = (
        pl.DataFrame(rows, schema=dict.fromkeys(_WRITE_COLUMNS, pl.Utf8))
        if rows
        else pl.DataFrame(schema=dict.fromkeys(_WRITE_COLUMNS, pl.Utf8))
    )
    Path(path).write_text("#version 2.4\n")
    with Path(path).open("a") as fh:
        df.write_csv(fh, separator="\t", quote_style="never")
