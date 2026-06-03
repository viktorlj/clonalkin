"""VCF reading and writing (CLAUDE.md §5).

VCF carries ``##`` meta lines and per-sample ``FORMAT`` columns, so it is not
cleanly rectangular; we parse the body line-by-line with the stdlib (pure and
Pyodide-safe). Multiallelic sites are split into one :class:`Variant` per ALT and
each is normalised to the same anchor-free key used by the MAF parser, so a
deletion called in VCF and in MAF collapse to one key (§3.5).

Annotations: SnpEff ``ANN`` is parsed directly; VEP ``CSQ`` is parsed using the
field order declared in its ``##INFO=<ID=CSQ,...Format: ...>`` header line.

When writing indels we emit a synthetic ``N`` anchor base (no reference FASTA is
loaded); because the anchor is identical in REF and ALT it is trimmed away on
re-parse, so keys round-trip. Real VCFs carry the true anchor and parse the same.
"""

from __future__ import annotations

from pathlib import Path

from clonalkin.io.normalize import canonical_key, normalize_alleles, normalize_chrom
from clonalkin.models import (
    AssayType,
    CopySegment,
    Genome,
    SampleVariants,
    Variant,
)

_SKIP_ALT = frozenset({"*", ".", ""})


def _parse_ann(info: str, alt: str) -> tuple[str | None, str | None, str | None]:
    """Parse a SnpEff ``ANN=`` entry → (gene, hgvsp, effect) for the given ALT."""
    for field in info.split(";"):
        if not field.startswith("ANN="):
            continue
        annotations = field[4:].split(",")
        chosen = next((a for a in annotations if a.split("|", 1)[0] == alt), annotations[0])
        parts = chosen.split("|")
        effect = parts[1] or None if len(parts) > 1 else None
        gene = parts[3] or None if len(parts) > 3 else None
        hgvsp = parts[10] or None if len(parts) > 10 else None
        return gene, hgvsp, effect
    return None, None, None


def _parse_csq(info: str, alt: str, csq_fields: list[str]) -> tuple[str | None, str | None]:
    """Parse a VEP ``CSQ=`` entry using the field order from the header."""
    try:
        sym_i = csq_fields.index("SYMBOL")
    except ValueError:
        sym_i = -1
    hgvsp_i = csq_fields.index("HGVSp") if "HGVSp" in csq_fields else -1
    for field in info.split(";"):
        if not field.startswith("CSQ="):
            continue
        annotations = field[4:].split(",")
        chosen = next((a for a in annotations if a.split("|", 1)[0] == alt), annotations[0])
        parts = chosen.split("|")
        gene = parts[sym_i] or None if 0 <= sym_i < len(parts) else None
        hgvsp = parts[hgvsp_i] or None if 0 <= hgvsp_i < len(parts) else None
        # VEP HGVSp is often "ENSP..:p.Xxx"; keep the protein-change tail.
        if hgvsp and ":" in hgvsp:
            hgvsp = hgvsp.split(":", 1)[1]
        return gene, hgvsp
    return None, None


def _opt_int(token: str) -> int | None:
    token = token.strip()
    if token in {"", ".", "NA"}:
        return None
    try:
        return int(token)
    except ValueError:
        return None


def read_vcf(
    path: str | Path,
    *,
    genome: Genome,
    assay: AssayType,
    sample_id: str | None = None,
    panel: str | None = None,
    caller: str | None = None,
    segments: list[CopySegment] | None = None,
) -> SampleVariants:
    """Read one sample's calls from a (possibly multi-sample) VCF.

    With more than one sample column and no ``sample_id`` given, raises
    ``ValueError`` rather than guessing which is the tumour.
    """
    lines = Path(path).read_text().splitlines()
    samples: list[str] = []
    csq_fields: list[str] = []
    data_lines: list[str] = []

    for line in lines:
        if line.startswith("##"):
            if "ID=CSQ" in line and "Format:" in line:
                fmt = line.split("Format:", 1)[1].strip().rstrip('">')
                csq_fields = fmt.split("|")
        elif line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]
        elif line.strip():
            data_lines.append(line)

    sample_idx: int | None = None
    if samples:
        if sample_id is not None:
            if sample_id not in samples:
                raise ValueError(f"sample_id={sample_id!r} not found in VCF samples {samples}")
            sample_idx = samples.index(sample_id)
            resolved_id = sample_id
        elif len(samples) == 1:
            sample_idx = 0
            resolved_id = samples[0]
        else:
            raise ValueError(f"VCF contains multiple samples {samples}; pass sample_id=")
    else:
        resolved_id = sample_id or "sample"

    variants: list[Variant] = []
    for line in data_lines:
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 8:
            continue
        chrom, pos_s, _id, ref, alt_field, _qual, _filter, info = cols[:8]
        pos = int(pos_s)

        fmt_keys: list[str] = []
        sample_vals: list[str] = []
        if len(cols) >= 10 and sample_idx is not None:
            fmt_keys = cols[8].split(":")
            sample_col = cols[9 + sample_idx]
            sample_vals = sample_col.split(":")
        fmt = dict(zip(fmt_keys, sample_vals, strict=False))

        ad = fmt.get("AD")
        ad_parts = [_opt_int(x) for x in ad.split(",")] if ad else []
        dp = _opt_int(fmt["DP"]) if "DP" in fmt else None

        for alt_index, alt in enumerate(alt_field.split(",")):
            if alt in _SKIP_ALT:
                continue
            npos, nref, nalt = normalize_alleles(pos, ref, alt)
            key = canonical_key(chrom, pos, ref, alt)

            ref_count = ad_parts[0] if ad_parts else None
            alt_count = ad_parts[alt_index + 1] if len(ad_parts) > alt_index + 1 else None
            depth = dp
            if depth is None and ad_parts and all(x is not None for x in ad_parts):
                depth = sum(x for x in ad_parts if x is not None)
            # Treat negative sentinels (e.g. -1 for missing) as absent.
            ref_count = None if ref_count is not None and ref_count < 0 else ref_count
            alt_count = None if alt_count is not None and alt_count < 0 else alt_count
            depth = None if depth is not None and depth < 0 else depth

            gene, hgvsp, effect = _parse_ann(info, alt)
            if gene is None and csq_fields:
                gene, hgvsp = _parse_csq(info, alt, csq_fields)

            variants.append(
                Variant(
                    chrom=normalize_chrom(chrom),
                    pos=npos,
                    ref=nref,
                    alt=nalt,
                    key=key,
                    gene=gene,
                    hgvsp=hgvsp,
                    variant_classification=effect,
                    t_depth=depth,
                    t_ref_count=ref_count,
                    t_alt_count=alt_count,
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


_VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=ANN,Number=.,Type=String,Description="SnpEff functional annotations">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths (ref,alt)">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total depth">\n'
)


def _ann_field(alt_out: str, v: Variant) -> str:
    if v.gene is None and v.hgvsp is None:
        return "."
    parts = [""] * 16
    parts[0] = alt_out
    parts[1] = v.variant_classification or ""
    parts[3] = v.gene or ""
    parts[10] = v.hgvsp or ""
    return "ANN=" + "|".join(parts)


def write_vcf(sample: SampleVariants, path: str | Path) -> None:
    """Write a :class:`SampleVariants` to a minimal, valid VCF (synthetic anchor for indels)."""
    header_cols = f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample.sample_id}\n"
    out = [_VCF_HEADER, header_cols]
    for v in sample.variants:
        if v.ref == "" or v.alt == "":  # indel: add a synthetic anchor base
            pos_out = v.pos - 1
            ref_out = "N" + v.ref
            alt_out = "N" + v.alt
        else:
            pos_out = v.pos
            ref_out = v.ref
            alt_out = v.alt

        info = _ann_field(alt_out, v)
        if v.t_alt_count is not None or v.t_ref_count is not None or v.t_depth is not None:
            ad = f"{v.t_ref_count or 0},{v.t_alt_count or 0}"
            depth = (
                v.t_depth if v.t_depth is not None else (v.t_ref_count or 0) + (v.t_alt_count or 0)
            )
            fmt = "GT:AD:DP"
            sample_col = f"0/1:{ad}:{depth}"
        else:
            fmt = "GT"
            sample_col = "0/1"

        out.append(
            f"{v.chrom}\t{pos_out}\t.\t{ref_out}\t{alt_out}\t.\tPASS\t{info}\t{fmt}\t{sample_col}\n"
        )

    Path(path).write_text("".join(out))
