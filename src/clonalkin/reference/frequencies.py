"""Background variant-frequency lookup ``f_v`` (CLAUDE.md §2.2, §8).

STUB — implemented in Phase 2. Provides multi-granularity resolution
(exact variant -> AA change -> gene), Laplace/Jeffreys smoothing, and a floor
``f_min`` for unseen variants, with a per-variant weight cap.
"""

from __future__ import annotations

from pathlib import Path

from clonalkin.models import ScoringConfig, Variant


class FrequencyTable:
    """Resolves a variant to its background frequency ``f_v`` at the best granularity."""

    def lookup(self, variant: Variant, *, config: ScoringConfig) -> float:
        """Return ``f_v`` in (0, 1) for ``variant``, falling back to ``config.f_min``."""
        raise NotImplementedError("FrequencyTable.lookup is implemented in Phase 2")


def load_frequencies(path: str | Path) -> FrequencyTable:
    """Load a frequency parquet produced by :mod:`clonalkin.reference.build`."""
    raise NotImplementedError("load_frequencies is implemented in Phase 2")


def bundled_fallback() -> FrequencyTable:
    """Return the tiny bundled fallback table so the tool runs without a GENIE export."""
    raise NotImplementedError("bundled_fallback is implemented in Phase 2")
