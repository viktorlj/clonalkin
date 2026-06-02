"""Copy-number concordance — a separate, supporting evidence channel (CLAUDE.md §2.5).

STUB — implemented in Phase 4. Bins the genome, computes Pearson/Spearman and
altered-bin-weighted correlation of log2 ratios, gain/loss Jaccard at a threshold,
and shared-breakpoint detection within a position window. It must NOT be naively
multiplied into the mutation Bayes factor (double-counting fabricates confidence).
"""

from __future__ import annotations

from clonalkin.models import CopyNumberMetrics, CopySegment, ScoringConfig


def copy_number_concordance(
    segments_a: list[CopySegment],
    segments_b: list[CopySegment],
    *,
    config: ScoringConfig,
) -> CopyNumberMetrics:
    """Return copy-number concordance metrics for two segmented samples."""
    raise NotImplementedError("copy_number_concordance is implemented in Phase 4")
