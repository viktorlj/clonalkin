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

import itertools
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
from clonalkin.reference.known import HOTSPOTS as _HOTSPOTS
from clonalkin.reference.known import PATHOGENIC as _PATHOGENIC

_BASES = ("A", "C", "G", "T")
_AUTOSOMES = tuple(str(i) for i in range(1, 23))
_POS_MAX = 240_000_000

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


# Approximate GRCh38 autosome lengths (bp), chr1..chr22.
_CHROM_LEN: dict[str, int] = dict(
    zip(
        _AUTOSOMES,
        (
            248_956_422,
            242_193_529,
            198_295_559,
            190_214_555,
            181_538_259,
            170_805_979,
            159_345_973,
            145_138_636,
            138_394_717,
            133_797_422,
            135_086_622,
            133_275_309,
            114_364_328,
            107_043_718,
            101_991_189,
            90_338_345,
            83_257_441,
            80_373_285,
            58_617_616,
            64_444_167,
            46_709_983,
            50_818_468,
        ),
        strict=True,
    )
)

# Per-segment log2 levels: mostly neutral, with occasional focal gains/losses.
_CN_LEVELS = (0.0, 0.0, 0.0, 0.0, 0.5, -0.5, 0.7, -0.6)

# A profile is chrom -> list of (start, end, level) segments.
_Profile = dict[str, list[tuple[int, int, float]]]


def _random_profile(rng: np.random.Generator) -> _Profile:
    """A random per-chromosome segmentation with 0-2 internal breakpoints each."""
    profile: _Profile = {}
    for chrom, length in _CHROM_LEN.items():
        n_internal = int(rng.integers(0, 3))
        cuts = sorted({int(rng.integers(5_000_000, length - 5_000_000)) for _ in range(n_internal)})
        bounds = [1, *cuts, length]
        segs: list[tuple[int, int, float]] = []
        for start, end in itertools.pairwise(bounds):
            level = float(_CN_LEVELS[int(rng.integers(0, len(_CN_LEVELS)))])
            segs.append((start, end + 1, level))
        profile[chrom] = segs
    return profile


def _profile_to_segments(
    profile: _Profile, sample_id: str, rng: np.random.Generator, jitter: float
) -> list[CopySegment]:
    """Materialise a profile into CopySegments, adding small per-sample level jitter."""
    segs: list[CopySegment] = []
    for chrom, chrom_segs in profile.items():
        for start, end, level in chrom_segs:
            mean = level + (float(rng.normal(0, jitter)) if jitter else 0.0)
            segs.append(
                CopySegment(
                    sample_id=sample_id,
                    chrom=chrom,
                    start=start,
                    end=end,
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
    ``independent`` mode all somatic loci are disjoint.

    Shared **hotspots** (somatic events) are injected in both assay types. Shared
    **germline** (common SNPs + rare pathogenic predisposition) is injected **only for
    tumour-only** data: with a matched normal those are subtracted upstream, so a
    realistic tumour-normal somatic call set is germline-free. This is why the
    germline-confounding scenario is a tumour-only concern (§3.1).
    """
    if mode not in ("related", "independent"):
        raise ValueError(f"mode must be 'related' or 'independent', got {mode!r}")
    if n_hotspots > len(_HOTSPOTS) or n_pathogenic > len(_PATHOGENIC):
        raise ValueError("requested more hotspot/pathogenic variants than available")

    rng = np.random.default_rng(seed)
    used: set[tuple[str, int]] = set()
    inject_germline = assay is AssayType.TUMOR_ONLY

    # --- shared confounders (same objects in both samples) ---
    hotspots = [_make_hotspot(rng, _HOTSPOTS[i]) for i in range(n_hotspots)]
    pathogenic = (
        [_make_pathogenic(rng, _PATHOGENIC[i]) for i in range(n_pathogenic)]
        if inject_germline
        else []
    )
    common_germ = (
        [_make_common_germline(rng, used) for _ in range(n_germline)] if inject_germline else []
    )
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
    # Related: both samples share one CN skeleton (same breakpoints + levels) with small
    # per-sample jitter → high correlation, shared breakpoints. Independent: disjoint profiles.
    if mode == "related":
        skeleton = _random_profile(rng)
        seg_a = _profile_to_segments(skeleton, "sample_a", rng, jitter=0.05)
        seg_b = _profile_to_segments(skeleton, "sample_b", rng, jitter=0.05)
    else:
        seg_a = _profile_to_segments(_random_profile(rng), "sample_a", rng, jitter=0.0)
        seg_b = _profile_to_segments(_random_profile(rng), "sample_b", rng, jitter=0.0)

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
