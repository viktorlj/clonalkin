"""Tests for the background-frequency lookup f_v (CLAUDE.md §2.2)."""

import pytest

from clonalkin.io.normalize import canonical_key
from clonalkin.models import ScoringConfig, Variant
from clonalkin.reference.frequencies import FrequencyTable, bundled_fallback

CONFIG = ScoringConfig()


def _v(key: str, gene: str | None = None, hgvsp: str | None = None) -> Variant:
    chrom, pos, ref, alt = key.split(":")
    return Variant(
        chrom=chrom,
        pos=int(pos),
        ref="" if ref == "-" else ref,
        alt="" if alt == "-" else alt,
        key=key,
        gene=gene,
        hgvsp=hgvsp,
    )


def test_unseen_variant_gets_floor() -> None:
    ft = FrequencyTable(exact={}, aa={}, gene={}, hotspot_keys=frozenset(), n_total=10_000)
    assert ft.lookup(_v("1:999:A:T"), config=CONFIG) == CONFIG.f_min


def test_exact_lookup_uses_smoothed_frequency() -> None:
    ft = FrequencyTable(
        exact={"1:100:A:T": (30, 1000)}, aa={}, gene={}, hotspot_keys=frozenset(), n_total=1000
    )
    # Jeffreys smoothing: (30 + 0.5) / (1000 + 1)
    assert ft.lookup(_v("1:100:A:T"), config=CONFIG) == pytest.approx(30.5 / 1001)


def test_resolution_falls_back_exact_then_aa_then_gene() -> None:
    ft = FrequencyTable(
        exact={"1:100:A:T": (50, 1000)},
        aa={"KRAS|p.G12D": (40, 1000)},
        gene={"KRAS": (200, 1000)},
        hotspot_keys=frozenset(),
        n_total=1000,
    )
    exact = ft.lookup(_v("1:100:A:T", gene="KRAS", hgvsp="p.G12D"), config=CONFIG)
    aa = ft.lookup(_v("1:200:C:G", gene="KRAS", hgvsp="p.G12D"), config=CONFIG)
    gene = ft.lookup(_v("1:300:C:G", gene="KRAS", hgvsp="p.Q61H"), config=CONFIG)
    assert exact == pytest.approx(50.5 / 1001)
    assert aa == pytest.approx(40.5 / 1001)
    assert gene == pytest.approx(200.5 / 1001)


def test_covered_but_never_seen_clamps_to_floor() -> None:
    ft = FrequencyTable(
        exact={"1:100:A:T": (0, 1_000_000)},
        aa={},
        gene={},
        hotspot_keys=frozenset(),
        n_total=1_000_000,
    )
    # 0.5 / 1_000_001 is below f_min, so it clamps up to the floor.
    assert ft.lookup(_v("1:100:A:T"), config=CONFIG) == CONFIG.f_min


def test_frequency_never_reaches_one() -> None:
    ft = FrequencyTable(
        exact={"1:100:A:T": (1000, 1000)}, aa={}, gene={}, hotspot_keys=frozenset(), n_total=1000
    )
    assert ft.lookup(_v("1:100:A:T"), config=CONFIG) < 1.0


def test_bundled_fallback_hotspot_much_more_frequent_than_unseen() -> None:
    ft = bundled_fallback()
    kras = canonical_key("12", 25398284, "C", "T")  # KRAS G12D hotspot
    f_hot = ft.lookup(_v(kras, gene="KRAS", hgvsp="p.G12D"), config=CONFIG)
    f_rare = ft.lookup(_v("1:12345:A:T"), config=CONFIG)
    assert ft.is_hotspot(_v(kras))
    assert f_hot > 100 * f_rare
    assert f_rare == CONFIG.f_min
