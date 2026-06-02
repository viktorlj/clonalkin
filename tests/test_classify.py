"""Tests for variant classification (CLAUDE.md §3).

Required proofs:
- high-pop-AF tumour-only variants are excluded from the somatic set;
- predisposition-gene P/LP variants are routed to germline, not scored;
- CHIP-gene low-VAF variants are flagged.
"""

from clonalkin.classify import classify_sample
from clonalkin.io.normalize import canonical_key
from clonalkin.models import (
    AssayType,
    Genome,
    SampleVariants,
    ScoringConfig,
    Variant,
    VariantOrigin,
)
from clonalkin.reference.frequencies import bundled_fallback
from clonalkin.reference.known import PATHOGENIC
from clonalkin.simulate import simulate_pair

CONFIG = ScoringConfig()
FREQ = bundled_fallback()


def _sample(assay: AssayType, variants: list[Variant]) -> SampleVariants:
    return SampleVariants(sample_id="s", genome=Genome.GRCH37, assay=assay, variants=variants)


def _classify(assay: AssayType, variants: list[Variant]) -> dict[str, Variant]:
    out = classify_sample(_sample(assay, variants), config=CONFIG, frequencies=FREQ)
    return {v.key: v for v in out.variants}


def test_tumor_only_high_pop_af_excluded_from_somatic() -> None:
    v = Variant(
        chrom="7",
        pos=500,
        ref="A",
        alt="G",
        key="7:500:A:G",
        gene="EGFR",
        pop_af=0.25,
        t_depth=200,
        t_alt_count=100,
    )
    out = _classify(AssayType.TUMOR_ONLY, [v])["7:500:A:G"]
    assert out.origin is VariantOrigin.GERMLINE
    assert not out.is_somatic


def test_tumor_only_pathogenic_predisposition_routed_to_germline() -> None:
    gene, chrom, pos, ref, alt, hgvsp, _af = PATHOGENIC[0]  # MLH1
    key = canonical_key(chrom, pos, ref, alt)
    v = Variant(
        chrom=chrom,
        pos=pos,
        ref=ref,
        alt=alt,
        key=key,
        gene=gene,
        hgvsp=hgvsp,
        pop_af=2e-4,
        t_depth=200,
        t_alt_count=100,
    )  # rare: AF below threshold
    out = _classify(AssayType.TUMOR_ONLY, [v])[key]
    assert out.origin is VariantOrigin.GERMLINE


def test_tumor_normal_trusts_filter_even_with_high_pop_af() -> None:
    v = Variant(
        chrom="7",
        pos=500,
        ref="A",
        alt="G",
        key="7:500:A:G",
        gene="EGFR",
        pop_af=0.25,
        t_depth=200,
        t_alt_count=100,
    )
    out = _classify(AssayType.TUMOR_NORMAL, [v])["7:500:A:G"]
    assert out.origin is VariantOrigin.SOMATIC


def test_tumor_normal_still_routes_pathogenic_predisposition_to_germline() -> None:
    gene, chrom, pos, ref, alt, hgvsp, _af = PATHOGENIC[1]  # BRCA1
    key = canonical_key(chrom, pos, ref, alt)
    v = Variant(
        chrom=chrom,
        pos=pos,
        ref=ref,
        alt=alt,
        key=key,
        gene=gene,
        hgvsp=hgvsp,
        t_depth=200,
        t_alt_count=100,
    )
    out = _classify(AssayType.TUMOR_NORMAL, [v])[key]
    assert out.origin is VariantOrigin.GERMLINE


def test_tumor_only_chip_gene_low_vaf_flagged() -> None:
    v = Variant(
        chrom="2",
        pos=25457000,
        ref="C",
        alt="T",
        key="2:25457000:C:T",
        gene="DNMT3A",
        t_depth=400,
        t_alt_count=12,
    )  # VAF 0.03 < 0.10
    out = _classify(AssayType.TUMOR_ONLY, [v])["2:25457000:C:T"]
    assert out.origin is VariantOrigin.CHIP


def test_chip_gene_high_vaf_is_somatic() -> None:
    v = Variant(
        chrom="2",
        pos=25457000,
        ref="C",
        alt="T",
        key="2:25457000:C:T",
        gene="DNMT3A",
        t_depth=400,
        t_alt_count=160,
    )  # VAF 0.40
    out = _classify(AssayType.TUMOR_ONLY, [v])["2:25457000:C:T"]
    assert out.origin is VariantOrigin.SOMATIC


def test_hotspot_flagged() -> None:
    key = canonical_key("12", 25398284, "C", "T")  # KRAS G12D
    v = Variant(
        chrom="12",
        pos=25398284,
        ref="C",
        alt="T",
        key=key,
        gene="KRAS",
        hgvsp="p.G12D",
        t_depth=300,
        t_alt_count=100,
    )
    out = _classify(AssayType.TUMOR_ONLY, [v])[key]
    assert out.is_hotspot
    assert out.origin is VariantOrigin.SOMATIC  # hotspots are somatic, just down-weighted


def test_end_to_end_on_simulated_tumor_only_pair() -> None:
    pair = simulate_pair(
        "related",
        n_shared=6,
        n_private=10,
        n_germline=2,
        n_pathogenic=2,
        n_hotspots=2,
        seed=11,
        genome=Genome.GRCH37,
        assay=AssayType.TUMOR_ONLY,
    )
    classified = classify_sample(pair.sample_a, config=CONFIG, frequencies=FREQ)
    by_key = {v.key: v for v in classified.variants}

    for k in pair.germline_common_keys:
        assert by_key[k].origin is VariantOrigin.GERMLINE
    for k in pair.germline_pathogenic_keys:
        assert by_key[k].origin is VariantOrigin.GERMLINE
    for k in pair.hotspot_keys:
        assert by_key[k].is_hotspot
    for k in pair.shared_somatic_keys:
        assert by_key[k].origin is VariantOrigin.SOMATIC
