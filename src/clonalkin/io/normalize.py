"""Variant normalisation to a canonical, representation-invariant match key.

The matcher compares two tumours by string-equality of a *canonical key*. To make
that sound we collapse equivalent representations of the same variant (CLAUDE.md
§3.5): different chromosome prefixes, case, and — critically — indels written with
redundant flanking bases or in MAF-vs-VCF conventions.

## What we do (and what we cannot)

We apply **parsimony trimming** to an *anchor-free* minimal form: strip shared
suffix bases, then shared prefix bases (advancing the position). This is
reference-free and deterministic. After trimming:

- SNV/MNV  -> non-empty ref and alt of equal-or-mixed length, e.g. ``1:100:A:T``
- deletion -> empty alt, e.g. ``1:101:T:-`` (the deleted bases live in ref)
- insertion-> empty ref, e.g. ``1:101:-:T`` (the inserted bases live in alt)

True **left-alignment within tandem repeats** (e.g. shifting ``CAG`` repeats)
requires the reference FASTA and is *not* performed here. clonalkin recommends
uniform calling of both samples (same caller/reference), under which both samples
emit the same representation and trimming suffices. The format parsers
(:mod:`clonalkin.io.maf`, :mod:`clonalkin.io.vcf`) reconcile the MAF/VCF indel
*coordinate* conventions before calling :func:`canonical_key` so the two formats
agree base-for-base. This behaviour and its limits are recorded in ``findings.md``.

This module is pure and Pyodide-safe — no I/O, stdlib only.
"""

from __future__ import annotations

# Tokens used by MAF/VCF to denote an absent allele.
_NULL_ALLELE_TOKENS = frozenset({"-", "", ".", "*"})


def normalize_chrom(chrom: str) -> str:
    """Canonicalise a chromosome name: drop ``chr`` prefix, upper-case, unify mito.

    ``chr1`` -> ``1``; ``chrX`` -> ``X``; ``chrM``/``M`` -> ``MT``.
    """
    c = chrom.strip()
    if c[:3].lower() == "chr":
        c = c[3:]
    c = c.upper()
    if c == "M":
        c = "MT"
    return c


def _clean_allele(allele: str) -> str:
    """Map null tokens to the empty string and upper-case real sequence."""
    a = allele.strip()
    if a in _NULL_ALLELE_TOKENS:
        return ""
    return a.upper()


def normalize_alleles(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Trim a (pos, ref, alt) triple to its anchor-free minimal form.

    Shared suffix bases are removed first, then shared prefix bases (advancing
    ``pos`` by one per trimmed prefix base). Either allele may end up empty for
    pure indels. The operation is idempotent.

    Null tokens (``-``, ``.``, ``*``, empty) are treated as empty alleles, so a
    MAF-style ``ref="-"`` insertion and a trimmed VCF insertion converge.
    """
    r = _clean_allele(ref)
    a = _clean_allele(alt)

    # Trim shared suffix while both alleles still have a base to compare.
    while r and a and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]

    # Trim shared prefix, advancing position for each removed reference base.
    while r and a and r[0] == a[0]:
        r, a = r[1:], a[1:]
        pos += 1

    return pos, r, a


def canonical_key(chrom: str, pos: int, ref: str, alt: str) -> str:
    """Build the canonical match key ``CHROM:POS:REF:ALT``.

    Chromosome is canonicalised; alleles are normalised to anchor-free form; an
    empty allele is rendered as ``-``.
    """
    c = normalize_chrom(chrom)
    npos, nref, nalt = normalize_alleles(pos, ref, alt)
    return f"{c}:{npos}:{nref or '-'}:{nalt or '-'}"
