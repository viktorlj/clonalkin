"""Build the GENIE-derived frequency parquet (CLAUDE.md §8).

STUB — implemented in Phase 2. Intersects a GENIE mutation export with a panel
BED, computes counts / coverage / smoothed ``f_v`` keyed at exact-variant, AA-change
and gene granularity, and records GENIE version + panel intersection in the file
metadata.
"""

from __future__ import annotations

from pathlib import Path


def build_reference(
    genie_mutations: str | Path,
    panel_bed: str | Path | None,
    out: str | Path,
    *,
    genie_version: str | None = None,
) -> None:
    """Write a frequency parquet from a GENIE export intersected with a panel."""
    raise NotImplementedError("build_reference is implemented in Phase 2")
