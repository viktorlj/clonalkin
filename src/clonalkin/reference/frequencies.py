"""Background variant-frequency lookup ``f_v`` (CLAUDE.md §2.2, §8).

``f_v`` is the probability an arbitrary tumour independently carries a given variant.
It is resolved at decreasing granularity — exact ``chrom:pos:ref:alt`` → amino-acid
change ``gene|HGVSp`` → gene-level rate — and falls back to a floor ``f_min`` for
variants unseen in the reference (unseen ≈ rare ≈ informative). Counts are smoothed
(Jeffreys, +0.5) and clamped to ``[f_min, 1)``.

The lookup hot path is pure dict/arithmetic (Pyodide-safe). polars is imported
lazily, only inside the parquet (de)serialisation helpers, so importing this module
does not pull polars into the browser build.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

from clonalkin.io.normalize import canonical_key
from clonalkin.models import ScoringConfig, Variant
from clonalkin.reference.known import HOTSPOT_KEYS, HOTSPOTS

# (count, n_covered) entries.
_Entry = tuple[int, int]


def _aa_key(gene: str, hgvsp: str) -> str:
    return f"{gene}|{hgvsp}"


@dataclass(frozen=True)
class FrequencyTable:
    """Multi-granularity ``f_v`` resolver backed by count/coverage tables."""

    exact: dict[str, _Entry]
    aa: dict[str, _Entry]
    gene: dict[str, _Entry]
    hotspot_keys: frozenset[str]
    n_total: int
    meta: dict[str, object] = field(default_factory=dict)

    def _smoothed(self, count: int, n_covered: int, config: ScoringConfig) -> float:
        f = (count + 0.5) / (n_covered + 1.0)
        return min(max(f, config.f_min), 1.0 - 1e-9)

    def lookup(self, variant: Variant, *, config: ScoringConfig) -> float:
        """Return ``f_v`` for ``variant`` at the best available granularity, else ``f_min``."""
        entry = self.exact.get(variant.key)
        if entry is not None:
            return self._smoothed(entry[0], entry[1], config)

        if variant.gene and variant.hgvsp:
            entry = self.aa.get(_aa_key(variant.gene, variant.hgvsp))
            if entry is not None:
                return self._smoothed(entry[0], entry[1], config)

        if variant.gene:
            entry = self.gene.get(variant.gene)
            if entry is not None:
                return self._smoothed(entry[0], entry[1], config)

        return config.f_min

    def is_hotspot(self, variant: Variant) -> bool:
        return variant.key in self.hotspot_keys

    # ----- serialisation (CLI side; polars imported lazily) -----------------

    def write_parquet(self, path: str | Path) -> None:
        """Persist the table to a single self-describing parquet (incl. provenance)."""
        import polars as pl

        rows: list[dict[str, object]] = []
        for k, (c, n) in self.exact.items():
            rows.append(self._row("exact", k, c, n, k in self.hotspot_keys))
        for k, (c, n) in self.aa.items():
            rows.append(self._row("aa", k, c, n, False))
        for k, (c, n) in self.gene.items():
            rows.append(self._row("gene", k, c, n, False))
        rows.append(
            {
                "level": "__meta__",
                "lookup_key": json.dumps({**self.meta, "n_total": self.n_total}),
                "count": self.n_total,
                "n_covered": self.n_total,
                "f_v": 0.0,
                "hotspot": False,
            }
        )
        schema = {
            "level": pl.Utf8,
            "lookup_key": pl.Utf8,
            "count": pl.Int64,
            "n_covered": pl.Int64,
            "f_v": pl.Float64,
            "hotspot": pl.Boolean,
        }
        pl.DataFrame(rows, schema=schema).write_parquet(path)

    @staticmethod
    def _row(level: str, key: str, count: int, n_covered: int, hotspot: bool) -> dict[str, object]:
        return {
            "level": level,
            "lookup_key": key,
            "count": count,
            "n_covered": n_covered,
            "f_v": (count + 0.5) / (n_covered + 1.0),
            "hotspot": hotspot,
        }


def load_frequencies(path: str | Path) -> FrequencyTable:
    """Load a frequency table written by :meth:`FrequencyTable.write_parquet`."""
    import polars as pl

    df = pl.read_parquet(path)
    exact: dict[str, _Entry] = {}
    aa: dict[str, _Entry] = {}
    gene: dict[str, _Entry] = {}
    hotspot_keys: set[str] = set()
    meta: dict[str, object] = {}
    n_total = 0

    for row in df.iter_rows(named=True):
        level = row["level"]
        if level == "__meta__":
            meta = json.loads(row["lookup_key"])
            n_total = int(row["count"])
            continue
        entry = (int(row["count"]), int(row["n_covered"]))
        key = row["lookup_key"]
        if level == "exact":
            exact[key] = entry
            if row["hotspot"]:
                hotspot_keys.add(key)
        elif level == "aa":
            aa[key] = entry
        elif level == "gene":
            gene[key] = entry

    return FrequencyTable(exact, aa, gene, frozenset(hotspot_keys), n_total, meta)


def bundled_fallback() -> FrequencyTable:
    """Tiny bundled table so the tool runs without a GENIE export (clearly weaker).

    Only the canonical hotspots carry a meaningful (elevated) ``f_v``; everything else
    falls to the floor. Real per-variant frequencies require ``make-reference``.
    """
    # Approximate cohort recurrence for the bundled hotspots (~5%, realistic for
    # canonical pan-cancer hotspots and far above the floor).
    n_covered = 10_000
    count = 500
    entry: _Entry = (count, n_covered)
    exact: dict[str, _Entry] = dict.fromkeys(HOTSPOT_KEYS, entry)
    aa: dict[str, _Entry] = {
        _aa_key(gene, hgvsp): entry for gene, _chrom, _pos, _ref, _alt, hgvsp in HOTSPOTS
    }
    return FrequencyTable(
        exact=exact,
        aa=aa,
        gene={},
        hotspot_keys=HOTSPOT_KEYS,
        n_total=n_covered,
        meta={"reference_name": "bundled-fallback", "reference_version": "v1", "weak": True},
    )


# Re-exported for convenience / discoverability.
__all__ = ["FrequencyTable", "bundled_fallback", "canonical_key", "load_frequencies"]
