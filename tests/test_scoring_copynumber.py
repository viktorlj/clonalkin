"""Tests for copy-number concordance (CLAUDE.md §2.5).

CN is a *separate supporting* channel: these metrics never feed the mutation Bayes
factor. We test binned correlation, gain/loss Jaccard, and shared-breakpoint
detection on hand-built and simulated SEG pairs.
"""

from clonalkin.models import AssayType, ConcordanceLevel, CopySegment, Genome, ScoringConfig
from clonalkin.scoring.copynumber import copy_number_concordance
from clonalkin.simulate import simulate_pair

CONFIG = ScoringConfig()


def _seg(chrom: str, start: int, end: int, mean: float, sid: str = "s") -> CopySegment:
    return CopySegment(sample_id=sid, chrom=chrom, start=start, end=end, seg_mean=mean)


# --- correlation & Jaccard ----------------------------------------------------


def test_identical_profiles_perfectly_concordant() -> None:
    a = [_seg("1", 1, 10_000_000, 0.5), _seg("1", 10_000_001, 20_000_000, -0.6)]
    b = [_seg("1", 1, 10_000_000, 0.5), _seg("1", 10_000_001, 20_000_000, -0.6)]
    m = copy_number_concordance(a, b, config=CONFIG)
    assert m.pearson is not None and m.pearson > 0.99
    assert m.jaccard == 1.0
    assert m.level is ConcordanceLevel.HIGH
    assert m.n_bins >= 2


def test_swapped_profiles_discordant() -> None:
    # Opposite calls AND different breakpoints (13 Mb vs 10 Mb) → genuinely discordant.
    a = [_seg("1", 1, 10_000_000, 0.5), _seg("1", 10_000_001, 20_000_000, -0.6)]
    b = [_seg("1", 1, 13_000_000, -0.6), _seg("1", 13_000_001, 20_000_000, 0.5)]
    m = copy_number_concordance(a, b, config=CONFIG)
    assert m.pearson is not None and m.pearson < -0.3
    assert m.shared_breakpoints == 0
    assert m.level is ConcordanceLevel.LOW


def test_binning_assigns_segment_values() -> None:
    # A flat neutral profile vs a flat neutral profile → no alteration, low/NA-ish.
    a = [_seg("1", 1, 5_000_000, 0.0)]
    b = [_seg("1", 1, 5_000_000, 0.0)]
    m = copy_number_concordance(a, b, config=CONFIG)
    assert m.n_bins >= 1
    assert (m.jaccard or 0.0) == 0.0  # nothing altered


# --- shared breakpoints -------------------------------------------------------


def test_shared_breakpoint_within_window_detected() -> None:
    a = [_seg("1", 1, 10_000_000, 0.5), _seg("1", 10_000_001, 20_000_000, -0.5)]
    b = [_seg("1", 1, 10_000_050, 0.5), _seg("1", 10_000_051, 20_000_000, -0.5)]  # 50 bp off
    m = copy_number_concordance(a, b, config=CONFIG)
    assert m.shared_breakpoints == 1


def test_distant_breakpoint_not_shared() -> None:
    a = [_seg("1", 1, 10_000_000, 0.5), _seg("1", 10_000_001, 20_000_000, -0.5)]
    b = [_seg("1", 1, 10_500_000, 0.5), _seg("1", 10_500_001, 20_000_000, -0.5)]  # 500 kb off
    m = copy_number_concordance(a, b, config=CONFIG)
    assert m.shared_breakpoints == 0


def test_no_internal_breakpoints_when_single_segment() -> None:
    a = [_seg("1", 1, 20_000_000, 0.5)]
    b = [_seg("1", 1, 20_000_000, 0.5)]
    m = copy_number_concordance(a, b, config=CONFIG)
    assert m.shared_breakpoints == 0


# --- simulated pairs ----------------------------------------------------------


def test_related_simulated_seg_concordant() -> None:
    pair = simulate_pair(
        "related",
        n_shared=8,
        n_private=20,
        seed=1,
        genome=Genome.GRCH38,
        assay=AssayType.TUMOR_NORMAL,
    )
    m = copy_number_concordance(pair.sample_a.segments, pair.sample_b.segments, config=CONFIG)
    assert m.pearson is not None and m.pearson > 0.8
    assert m.level is not ConcordanceLevel.LOW


def test_independent_simulated_seg_discordant() -> None:
    pair = simulate_pair(
        "independent",
        n_shared=8,
        n_private=20,
        seed=2,
        genome=Genome.GRCH38,
        assay=AssayType.TUMOR_ONLY,
    )
    m = copy_number_concordance(pair.sample_a.segments, pair.sample_b.segments, config=CONFIG)
    assert m.level is ConcordanceLevel.LOW


def test_empty_segments_not_assessed() -> None:
    m = copy_number_concordance([], [], config=CONFIG)
    assert m.level is ConcordanceLevel.NA
    assert m.n_bins == 0
