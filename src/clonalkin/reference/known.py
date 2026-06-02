"""Bundled canonical biological knowledge (CLAUDE.md §3).

This is the single source of truth for the small set of "known" variants/genes the
tool reasons about without an external database loaded:

- **Hotspots** — recurrent oncogenic variants (KRAS G12D, BRAF V600E, ...). Shared
  hotspots are weak evidence; flagged and down-weighted (§2.2, §3.2).
- **Pathogenic predisposition variants** — specific P/LP germline alleles in syndrome
  genes. Rare (low population AF) so *not* caught by the gnomAD filter; routed to the
  germline report by known-status, never scored (§1, §3.1).
- **Predisposition genes** — Lynch/MMR, BRCA1/2, TP53/Li-Fraumeni, APC/FAP, ...
- **CHIP genes** — clonal-haematopoiesis drivers; low-VAF calls here in tumour-only
  data are flagged as possible blood contamination (§3.3).

The simulator (:mod:`clonalkin.simulate`) draws its injected confounders from the
same ``HOTSPOTS``/``PATHOGENIC`` lists, so classification recognises simulated loci
end-to-end. Pure/stdlib — Pyodide-safe.
"""

from __future__ import annotations

from dataclasses import dataclass

from clonalkin.io.normalize import canonical_key

# (gene, chrom, pos, ref, alt, hgvsp) — recurrent oncogenic hotspots (~GRCh37 coords).
HOTSPOTS: tuple[tuple[str, str, int, str, str, str], ...] = (
    ("KRAS", "12", 25398284, "C", "T", "p.G12D"),
    ("BRAF", "7", 140453136, "A", "T", "p.V600E"),
    ("PIK3CA", "3", 178936091, "G", "A", "p.E545K"),
    ("TP53", "17", 7578406, "C", "T", "p.R175H"),
)

# (gene, chrom, pos, ref, alt, hgvsp, approx_population_af) — rare P/LP predisposition.
PATHOGENIC: tuple[tuple[str, str, int, str, str, str, float], ...] = (
    ("MLH1", "3", 37067240, "G", "A", "p.Q197*", 2e-4),
    ("BRCA1", "17", 41245466, "G", "A", "p.R1443*", 3e-4),
    ("APC", "5", 112175240, "C", "T", "p.R1450*", 1e-4),
    ("TP53", "17", 7577559, "G", "A", "p.R248Q", 5e-5),
)

# Cancer-predisposition / syndrome genes (Lynch/MMR, HBOC, LFS, FAP, PTEN, etc.).
PREDISPOSITION_GENES: frozenset[str] = frozenset(
    {
        "MLH1",
        "MSH2",
        "MSH6",
        "PMS2",
        "EPCAM",  # Lynch / MMR
        "BRCA1",
        "BRCA2",
        "PALB2",
        "ATM",
        "CHEK2",  # HBOC and related
        "TP53",  # Li-Fraumeni
        "APC",
        "MUTYH",  # FAP / MAP
        "PTEN",
        "STK11",
        "SMAD4",
        "BMPR1A",  # hamartomatous
        "CDH1",  # HDGC
        "VHL",
        "RET",
        "NF1",
        "NF2",
        "RB1",
        "SDHB",
        "SDHD",  # other syndromes
    }
)

# Clonal-haematopoiesis driver genes (CHIP), per common panels (§3.3).
CHIP_GENES: frozenset[str] = frozenset(
    {
        "DNMT3A",
        "TET2",
        "ASXL1",
        "PPM1D",
        "JAK2",
        "TP53",
        "SF3B1",
        "SRSF2",
        "GNB1",
        "CBL",
        "GNAS",
        "IDH1",
        "IDH2",
    }
)

# Population AF above which an unmatched call is treated as a benign P/LP "pathogenic"
# annotation that we accept verbatim. (Used only when a clinical_significance string is
# present on the variant; see classify.)
PATHOGENIC_SIGNIFICANCE: frozenset[str] = frozenset(
    {
        "pathogenic",
        "likely pathogenic",
        "pathogenic/likely pathogenic",
    }
)


def _keys(rows: tuple[tuple, ...]) -> frozenset[str]:
    return frozenset(canonical_key(chrom, pos, ref, alt) for _g, chrom, pos, ref, alt, *_ in rows)


HOTSPOT_KEYS: frozenset[str] = _keys(HOTSPOTS)
PATHOGENIC_KEYS: frozenset[str] = _keys(PATHOGENIC)


@dataclass(frozen=True)
class KnownVariants:
    """Membership queries over the bundled (or a custom) knowledge base."""

    hotspot_keys: frozenset[str]
    pathogenic_keys: frozenset[str]
    predisposition_genes: frozenset[str]
    chip_genes: frozenset[str]

    def is_hotspot_key(self, key: str) -> bool:
        return key in self.hotspot_keys

    def is_known_pathogenic_key(self, key: str) -> bool:
        return key in self.pathogenic_keys

    def is_predisposition_gene(self, gene: str | None) -> bool:
        return gene is not None and gene in self.predisposition_genes

    def is_chip_gene(self, gene: str | None) -> bool:
        return gene is not None and gene in self.chip_genes


def bundled_known() -> KnownVariants:
    """Return the bundled knowledge base (canonical hotspots + predisposition + CHIP)."""
    return KnownVariants(
        hotspot_keys=HOTSPOT_KEYS,
        pathogenic_keys=PATHOGENIC_KEYS,
        predisposition_genes=PREDISPOSITION_GENES,
        chip_genes=CHIP_GENES,
    )
