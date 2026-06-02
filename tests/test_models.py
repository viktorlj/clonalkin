"""Contract tests for the pydantic domain models."""

from clonalkin.models import (
    AssayType,
    Genome,
    PairResult,
    Provenance,
    ScoringConfig,
    Variant,
    VariantOrigin,
    Verdict,
)


def test_variant_effective_vaf_prefers_explicit_value() -> None:
    v = Variant(chrom="1", pos=100, ref="A", alt="T", vaf=0.42, t_alt_count=1, t_depth=100)
    assert v.effective_vaf == 0.42


def test_variant_effective_vaf_derived_from_counts() -> None:
    v = Variant(chrom="1", pos=100, ref="A", alt="T", t_alt_count=30, t_depth=120)
    assert v.effective_vaf == 0.25


def test_variant_effective_vaf_none_when_unknown() -> None:
    v = Variant(chrom="1", pos=100, ref="A", alt="T")
    assert v.effective_vaf is None


def test_variant_origin_flags() -> None:
    germ = Variant(chrom="1", pos=1, ref="A", alt="T", origin=VariantOrigin.GERMLINE)
    chip = Variant(chrom="1", pos=2, ref="A", alt="T", origin=VariantOrigin.CHIP)
    som = Variant(chrom="1", pos=3, ref="A", alt="T", origin=VariantOrigin.SOMATIC)
    assert germ.is_germline and not germ.is_somatic
    assert chip.is_chip and not chip.is_somatic
    assert som.is_somatic and not som.is_germline


def test_pair_result_round_trips_through_json() -> None:
    result = PairResult(
        sample_a="A",
        sample_b="B",
        assay=AssayType.TUMOR_NORMAL,
        verdict=Verdict.RELATED,
        posterior=0.99,
        bayes_factor=120.0,
        explain_score=15.3,
        n_shared=5,
        config=ScoringConfig(),
        provenance=Provenance(clonalkin_version="0.1.0", genome=Genome.GRCH38),
    )
    dumped = result.model_dump_json()
    restored = PairResult.model_validate_json(dumped)
    assert restored == result
