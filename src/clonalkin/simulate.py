"""Synthetic tumour-pair generator — the ground truth for testing (CLAUDE.md §11).

We build two flavours of pair:

- **related**: a shared somatic *trunk* (identical keys in both samples) plus
  independent private branches in each.
- **independent**: two disjoint somatic draws (no shared trunk by construction).

Into *both* flavours we inject shared confounders so later phases can prove they
do not fake clonality:

- **common germline SNPs** — high population AF (caught by the gnomAD filter, §3.1).
- **rare pathogenic predisposition variants** — low AF but in syndrome genes
  (Lynch/LFS/FAP/BRCA), caught by clinical-significance routing, not AF (§1).
- **recurrent hotspots** — KRAS G12D etc., shared yet weak evidence (§2.2).

The module is pure/numpy (Pyodide-safe); writing to disk lives in
:func:`write_pair`, which is the only side-effecting function here.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from pydantic import BaseModel, ConfigDict

from clonalkin.io.maf import write_maf
from clonalkin.io.normalize import canonical_key
from clonalkin.io.seg import write_seg
from clonalkin.io.vcf import write_vcf
from clonalkin.models import (
    AssayType,
    CopySegment,
    Genome,
    SampleVariants,
    Variant,
    VariantOrigin,
)

_BASES = ("A", "C", "G", "T")
_AUTOSOMES = tuple(str(i) for i in range(1, 23))
_POS_MAX = 240_000_000

# (gene, chrom, pos, ref, alt, hgvsp) — recurrent oncogenic hotspots (~GRCh37 coords).
_HOTSPOTS: tuple[tuple[str, str, int, str, str, str], ...] = (
    ("KRAS", "12", 25398284, "C", "T", "p.G12D"),
    ("BRAF", "7", 140453136, "A", "T", "p.V600E"),
    ("PIK3CA", "3", 178936091, "G", "A", "p.E545K"),
    ("TP53", "17", 7578406, "C", "T", "p.R175H"),
)

# Rare pathogenic predisposition variants (syndrome genes) — low AF, P/LP.
_PATHOGENIC: tuple[tuple[str, str, int, str, str, str, float], ...] = (
    ("MLH1", "3", 37067240, "G", "A", "p.Q197*", 2e-4),
    ("BRCA1", "17", 41245466, "G", "A", "p.R1443*", 3e-4),
    ("APC", "5", 112175240, "C", "T", "p.R1450*", 1e-4),
    ("TP53", "17", 7577559, "G", "A", "p.R248Q", 5e-5),
)

# Common germline SNP loci in panel genes — high population AF.
_COMMON_GERMLINE_GENES = ("EGFR", "PTEN", "PIK3CA", "APC", "KIT", "MET", "FGFR2", "ATM")


class SimulatedPair(BaseModel):
    """A simulated pair plus the ground-truth key sets that define it."""

    model_config = ConfigDict(arbitrary_types_allowed=True)

    mode: str
    sample_a: SampleVariants
    sample_b: SampleVariants
    shared_somatic_keys: set[str]
    germline_common_keys: set[str]
    germline_pathogenic_keys: set[str]
    hotspot_keys: set[str]


def _rand_base(rng: np.random.Generator) -> str:
    return _BASES[int(rng.integers(0, 4))]


def _rand_alt(rng: np.random.Generator, ref: str) -> str:
    alt = ref
    while alt == ref:
        alt = _rand_base(rng)
    return alt


def _depth_and_counts(rng: np.random.Generator, vaf: float) -> tuple[int, int, int]:
    depth = int(rng.integers(150, 400))
    alt = round(vaf * depth)
    return depth, depth - alt, alt


def _make_somatic(rng: np.random.Generator, used: set[tuple[str, int]], vaf: float) -> Variant:
    """A unique random somatic SNV with a fresh genomic locus."""
    while True:
        chrom = _AUTOSOMES[int(rng.integers(0, len(_AUTOSOMES)))]
        pos = int(rng.integers(1, _POS_MAX))
        if (chrom, pos) not in used:
            used.add((chrom, pos))
            break
    ref = _rand_base(rng)
    alt = _rand_alt(rng, ref)
    depth, ref_c, alt_c = _depth_and_counts(rng, vaf)
    gene_pool = ("APC", "SMAD4", "FBXW7", "ARID1A", "RNF43", "PTPRD", "NF1", "RB1")
    return Variant(
        chrom=chrom,
        pos=pos,
        ref=ref,
        alt=alt,
        key=canonical_key(chrom, pos, ref, alt),
        gene=gene_pool[int(rng.integers(0, len(gene_pool)))],
        variant_classification="Missense_Mutation",
        t_depth=depth,
        t_ref_count=ref_c,
        t_alt_count=alt_c,
        origin=VariantOrigin.SOMATIC,
    )


def _make_hotspot(rng: np.random.Generator, spec: tuple) -> Variant:
    gene, chrom, pos, ref, alt, hgvsp = spec
    depth, ref_c, alt_c = _depth_and_counts(rng, 0.32)
    return Variant(
        chrom=chrom,
        pos=pos,
        ref=ref,
        alt=alt,
        key=canonical_key(chrom, pos, ref, alt),
        gene=gene,
        hgvsp=hgvsp,
        variant_classification="Missense_Mutation",
        t_depth=depth,
        t_ref_count=ref_c,
        t_alt_count=alt_c,
        is_hotspot=True,
        origin=VariantOrigin.SOMATIC,
    )


def _make_pathogenic(rng: np.random.Generator, spec: tuple) -> Variant:
    gene, chrom, pos, ref, alt, hgvsp, af = spec
    depth, ref_c, alt_c = _depth_and_counts(rng, 0.5)  # heterozygous germline
    return Variant(
        chrom=chrom,
        pos=pos,
        ref=ref,
        alt=alt,
        key=canonical_key(chrom, pos, ref, alt),
        gene=gene,
        hgvsp=hgvsp,
        variant_classification="Nonsense_Mutation",
        t_depth=depth,
        t_ref_count=ref_c,
        t_alt_count=alt_c,
        pop_af=af,
        clinical_significance="Pathogenic",
    )


def _make_common_germline(rng: np.random.Generator, used: set[tuple[str, int]]) -> Variant:
    while True:
        chrom = _AUTOSOMES[int(rng.integers(0, len(_AUTOSOMES)))]
        pos = int(rng.integers(1, _POS_MAX))
        if (chrom, pos) not in used:
            used.add((chrom, pos))
            break
    ref = _rand_base(rng)
    alt = _rand_alt(rng, ref)
    depth, ref_c, alt_c = _depth_and_counts(rng, 0.5)
    gene = _COMMON_GERMLINE_GENES[int(rng.integers(0, len(_COMMON_GERMLINE_GENES)))]
    return Variant(
        chrom=chrom,
        pos=pos,
        ref=ref,
        alt=alt,
        key=canonical_key(chrom, pos, ref, alt),
        gene=gene,
        variant_classification="Missense_Mutation",
        t_depth=depth,
        t_ref_count=ref_c,
        t_alt_count=alt_c,
        pop_af=float(rng.uniform(0.05, 0.45)),
    )


def _make_segments(
    rng: np.random.Generator, sample_id: str, shared_levels: dict[str, float] | None
) -> list[CopySegment]:
    """One coarse segment per autosome; if ``shared_levels`` is given, anchor to it."""
    segs: list[CopySegment] = []
    for i, chrom in enumerate(_AUTOSOMES):
        if shared_levels is not None:
            base = shared_levels[chrom]
            mean = float(base + rng.normal(0, 0.05))  # related: correlated jitter
        else:
            mean = float(rng.normal(0, 0.4))  # independent
        segs.append(
            CopySegment(
                sample_id=sample_id,
                chrom=chrom,
                start=1 + i * 1000,
                end=(i + 1) * 1_000_000,
                num_mark=int(rng.integers(50, 300)),
                seg_mean=round(mean, 4),
            )
        )
    return segs


def simulate_pair(
    mode: str,
    *,
    n_shared: int,
    n_private: int,
    n_germline: int = 2,
    n_pathogenic: int = 1,
    n_hotspots: int = 1,
    seed: int = 0,
    genome: Genome,
    assay: AssayType,
) -> SimulatedPair:
    """Generate a related or independent pair with shared confounders.

    Each sample carries ``n_shared + n_private`` somatic variants. In ``related``
    mode the ``n_shared`` trunk variants are identical across samples; in
    ``independent`` mode all somatic loci are disjoint. Injected germline and
    hotspot variants are shared in both modes.
    """
    if mode not in ("related", "independent"):
        raise ValueError(f"mode must be 'related' or 'independent', got {mode!r}")
    if n_hotspots > len(_HOTSPOTS) or n_pathogenic > len(_PATHOGENIC):
        raise ValueError("requested more hotspot/pathogenic variants than available")

    rng = np.random.default_rng(seed)
    used: set[tuple[str, int]] = set()

    # --- shared confounders (same objects in both samples) ---
    hotspots = [_make_hotspot(rng, _HOTSPOTS[i]) for i in range(n_hotspots)]
    pathogenic = [_make_pathogenic(rng, _PATHOGENIC[i]) for i in range(n_pathogenic)]
    common_germ = [_make_common_germline(rng, used) for _ in range(n_germline)]
    for v in hotspots + pathogenic:
        used.add((v.chrom, v.pos))
    confounders = hotspots + pathogenic + common_germ

    # --- somatic content ---
    if mode == "related":
        trunk = [
            _make_somatic(rng, used, vaf=float(rng.uniform(0.30, 0.50))) for _ in range(n_shared)
        ]
        priv_a = [
            _make_somatic(rng, used, vaf=float(rng.uniform(0.08, 0.30))) for _ in range(n_private)
        ]
        priv_b = [
            _make_somatic(rng, used, vaf=float(rng.uniform(0.08, 0.30))) for _ in range(n_private)
        ]
        soma_a = trunk + priv_a
        soma_b = [v.model_copy(deep=True) for v in trunk] + priv_b
        shared_keys = {v.key for v in trunk}
    else:
        soma_a = [
            _make_somatic(rng, used, vaf=float(rng.uniform(0.10, 0.50)))
            for _ in range(n_shared + n_private)
        ]
        soma_b = [
            _make_somatic(rng, used, vaf=float(rng.uniform(0.10, 0.50)))
            for _ in range(n_shared + n_private)
        ]
        shared_keys = set()

    # --- copy number (always generated; writing is controlled by write_pair) ---
    if mode == "related":
        levels = {c: float(rng.choice([-0.6, 0.0, 0.0, 0.5])) for c in _AUTOSOMES}
        seg_a = _make_segments(rng, "sample_a", levels)
        seg_b = _make_segments(rng, "sample_b", levels)
    else:
        seg_a = _make_segments(rng, "sample_a", None)
        seg_b = _make_segments(rng, "sample_b", None)

    sample_a = SampleVariants(
        sample_id="sample_a",
        genome=genome,
        assay=assay,
        variants=soma_a + [v.model_copy(deep=True) for v in confounders],
        segments=seg_a,
        panel="synthetic",
        caller="clonalkin.simulate",
    )
    sample_b = SampleVariants(
        sample_id="sample_b",
        genome=genome,
        assay=assay,
        variants=soma_b + [v.model_copy(deep=True) for v in confounders],
        segments=seg_b,
        panel="synthetic",
        caller="clonalkin.simulate",
    )

    return SimulatedPair(
        mode=mode,
        sample_a=sample_a,
        sample_b=sample_b,
        shared_somatic_keys=shared_keys,
        germline_common_keys={v.key for v in common_germ},
        germline_pathogenic_keys={v.key for v in pathogenic},
        hotspot_keys={v.key for v in hotspots},
    )


def write_pair(
    pair: SimulatedPair, out_dir: str | Path, *, fmt: str = "maf", with_seg: bool = False
) -> None:
    """Write a simulated pair to ``out_dir`` as MAF/VCF (+ optional SEG) and ``truth.json``."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    ext = "maf" if fmt == "maf" else "vcf"
    writer = write_maf if fmt == "maf" else write_vcf
    writer(pair.sample_a, out / f"sample_a.{ext}")
    writer(pair.sample_b, out / f"sample_b.{ext}")

    if with_seg and pair.sample_a.segments:
        write_seg(pair.sample_a.segments, out / "sample_a.seg")
        write_seg(pair.sample_b.segments, out / "sample_b.seg")

    truth = {
        "mode": pair.mode,
        "shared_somatic_keys": sorted(pair.shared_somatic_keys),
        "germline_common_keys": sorted(pair.germline_common_keys),
        "germline_pathogenic_keys": sorted(pair.germline_pathogenic_keys),
        "hotspot_keys": sorted(pair.hotspot_keys),
    }
    (out / "truth.json").write_text(json.dumps(truth, indent=2))
