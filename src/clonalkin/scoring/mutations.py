"""Mutation-based clonal-relatedness scoring (CLAUDE.md §2.3, §2.4).

STUB — implemented in Phase 3. Two layers:

1. Explainable additive layer ``w_v = log(theta / f_v)`` summed over shared variants.
2. Rigorous Ostrovnaya-2015 marginal-likelihood / LRT -> Bayes factor, then the
   posterior with a prior and the verdict + hard power gate.
"""

from __future__ import annotations

from clonalkin.models import PairResult, SampleVariants, ScoringConfig
from clonalkin.reference.frequencies import FrequencyTable


def score_pair(
    sample_a: SampleVariants,
    sample_b: SampleVariants,
    *,
    frequencies: FrequencyTable,
    config: ScoringConfig,
) -> PairResult:
    """Score a classified pair and return the full :class:`PairResult` (mutation channel)."""
    raise NotImplementedError("score_pair is implemented in Phase 3")
