"""Optional combined heuristic over mutation + copy-number channels (CLAUDE.md §2.5).

STUB — implemented in a later phase, behind a flag and OFF by default. The mutation
Bayes factor remains the verdict driver; copy-number stays a qualitative supporting
channel. This module exists only to host an explicitly-opt-in combined view.
"""

from __future__ import annotations

from clonalkin.models import CopyNumberMetrics, PairResult


def combine_evidence(
    result: PairResult,
    copy_number: CopyNumberMetrics | None,
) -> PairResult:
    """Attach copy-number metrics to the result (no naive BF multiplication)."""
    raise NotImplementedError("combine_evidence is implemented in a later phase")
