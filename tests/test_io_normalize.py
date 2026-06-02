"""Tests for variant normalisation — the canonical match key (CLAUDE.md §3.5).

The key must be *representation-invariant*: the same underlying variant written
with redundant flanking bases, different chrom prefixes, or MAF-vs-VCF indel
conventions must collapse to one key.
"""

import pytest

from clonalkin.io.normalize import canonical_key, normalize_alleles

# --- SNV / MNV ----------------------------------------------------------------


def test_snv_unchanged() -> None:
    assert normalize_alleles(100, "A", "T") == (100, "A", "T")


def test_snv_key_strips_chr_prefix() -> None:
    assert canonical_key("chr1", 100, "A", "T") == canonical_key("1", 100, "A", "T")


def test_chrM_and_MT_unify() -> None:
    assert canonical_key("chrM", 5, "A", "G") == canonical_key("MT", 5, "A", "G")


def test_mnv_no_shared_bases_unchanged() -> None:
    assert normalize_alleles(100, "AC", "GT") == (100, "AC", "GT")


def test_alleles_uppercased() -> None:
    assert canonical_key("1", 100, "a", "t") == "1:100:A:T"


# --- Trimming (parsimony) -----------------------------------------------------


def test_shared_suffix_trimmed() -> None:
    # ATC>AGC is really pos+1 T>G after suffix+prefix trim.
    assert normalize_alleles(100, "ATC", "AGC") == (101, "T", "G")


def test_redundant_flanking_snv_collapses() -> None:
    # Same SNV with extra shared flanks must give the same key (differs at pos 101).
    assert canonical_key("1", 100, "GATAC", "GTTAC") == canonical_key("1", 101, "A", "T")


# --- Indels: anchor-free representation ---------------------------------------


def test_vcf_style_deletion_to_anchorfree() -> None:
    # VCF deletion pos=100 AT>A  ==> delete the T at pos 101.
    assert normalize_alleles(100, "AT", "A") == (101, "T", "")


def test_maf_style_deletion_matches_vcf() -> None:
    # MAF deletion records the deleted base directly (ref=T, alt="-" -> "").
    assert canonical_key("1", 100, "AT", "A") == canonical_key("1", 101, "T", "-")


def test_empty_allele_rendered_as_dash() -> None:
    assert canonical_key("1", 101, "T", "") == "1:101:T:-"
    assert canonical_key("1", 101, "-", "G") == "1:101:-:G"


def test_vcf_style_insertion_to_anchorfree() -> None:
    # VCF insertion pos=100 A>AT ==> insert T at pos 101.
    assert normalize_alleles(100, "A", "AT") == (101, "", "T")


def test_left_align_not_required_for_simple_trim() -> None:
    # A repeat-expansion style call that is just trimmable (no reference needed).
    assert normalize_alleles(100, "AAT", "AT") == (100, "A", "")


@pytest.mark.parametrize(
    ("pos", "ref", "alt"),
    [
        (100, "A", "T"),
        (100, "AT", "A"),
        (100, "A", "AT"),
        (100, "ACGT", "A"),
    ],
)
def test_normalisation_is_idempotent(pos: int, ref: str, alt: str) -> None:
    once = normalize_alleles(pos, ref, alt)
    twice = normalize_alleles(*once)
    assert once == twice
