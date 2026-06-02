"""Variant classification: germline / somatic / CHIP / hotspot tagging (CLAUDE.md §3).

STUB — implemented in Phase 2. Responsibilities:

- Tumour-normal: trust the upstream somatic filter.
- Tumour-only: flag likely-germline by population AF (gnomAD POPMAX > threshold)
  and by known pathogenic status in predisposition genes; route them to the
  germline report and exclude from scoring.
- Flag CHIP-gene low-VAF variants; flag hotspots (for down-weighting, not removal).
"""

from __future__ import annotations

from clonalkin.models import SampleVariants, ScoringConfig


def classify_sample(sample: SampleVariants, *, config: ScoringConfig) -> SampleVariants:
    """Return a copy of ``sample`` with each variant's ``origin``/``is_hotspot`` set."""
    raise NotImplementedError("classify_sample is implemented in Phase 2")
