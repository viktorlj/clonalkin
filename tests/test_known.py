"""Tests for the bundled canonical biological knowledge (CLAUDE.md §3)."""

from clonalkin.io.normalize import canonical_key
from clonalkin.reference.known import (
    HOTSPOTS,
    PATHOGENIC,
    bundled_known,
)


def test_bundled_known_recognises_hotspot_loci() -> None:
    known = bundled_known()
    for gene, chrom, pos, ref, alt, _hgvsp in HOTSPOTS:
        key = canonical_key(chrom, pos, ref, alt)
        assert known.is_hotspot_key(key), f"{gene} {key} should be a known hotspot"


def test_bundled_known_recognises_pathogenic_predisposition_loci() -> None:
    known = bundled_known()
    for gene, chrom, pos, ref, alt, _hgvsp, _af in PATHOGENIC:
        key = canonical_key(chrom, pos, ref, alt)
        assert known.is_known_pathogenic_key(key), f"{gene} {key} should be known pathogenic"
        assert known.is_predisposition_gene(gene), f"{gene} should be a predisposition gene"


def test_chip_genes_present() -> None:
    known = bundled_known()
    for gene in ("DNMT3A", "TET2", "ASXL1", "PPM1D", "JAK2"):
        assert known.is_chip_gene(gene)


def test_predisposition_genes_include_lynch_and_brca() -> None:
    known = bundled_known()
    for gene in ("MLH1", "MSH2", "MSH6", "PMS2", "BRCA1", "BRCA2", "APC", "TP53"):
        assert known.is_predisposition_gene(gene)
