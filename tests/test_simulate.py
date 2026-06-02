"""Tests for the synthetic data generator (CLAUDE.md §11).

The simulator is the ground truth for every later phase, so its invariants must be
nailed down: related pairs share a somatic trunk, independent pairs share none,
and injected germline + hotspot variants are shared in *both* modes (so Phase 3
can prove they don't flip an independent pair to related).
"""

from pathlib import Path

from clonalkin.io.maf import read_maf
from clonalkin.models import AssayType, Genome
from clonalkin.simulate import simulate_pair, write_pair


def _somatic_only(pair, keys_attr: str) -> set[str]:
    injected = pair.germline_common_keys | pair.germline_pathogenic_keys | pair.hotspot_keys
    sample = getattr(pair, keys_attr)
    return {v.key for v in sample.variants} - injected


def test_related_pair_shares_somatic_trunk() -> None:
    pair = simulate_pair(
        "related",
        n_shared=8,
        n_private=20,
        n_germline=2,
        n_pathogenic=1,
        n_hotspots=1,
        seed=1,
        genome=Genome.GRCH38,
        assay=AssayType.TUMOR_NORMAL,
    )
    assert len(pair.shared_somatic_keys) == 8
    a_keys = {v.key for v in pair.sample_a.variants}
    b_keys = {v.key for v in pair.sample_b.variants}
    assert pair.shared_somatic_keys <= a_keys
    assert pair.shared_somatic_keys <= b_keys


def test_independent_pair_shares_no_somatic() -> None:
    pair = simulate_pair(
        "independent",
        n_shared=8,
        n_private=20,
        n_germline=2,
        n_pathogenic=1,
        n_hotspots=2,
        seed=2,
        genome=Genome.GRCH38,
        assay=AssayType.TUMOR_ONLY,
    )
    assert pair.shared_somatic_keys == set()
    a_soma = _somatic_only(pair, "sample_a")
    b_soma = _somatic_only(pair, "sample_b")
    assert a_soma.isdisjoint(b_soma)


def test_injected_germline_and_hotspots_shared_in_both_modes() -> None:
    for mode, assay in (("related", AssayType.TUMOR_NORMAL), ("independent", AssayType.TUMOR_ONLY)):
        pair = simulate_pair(
            mode,
            n_shared=5,
            n_private=10,
            n_germline=3,
            n_pathogenic=2,
            n_hotspots=2,
            seed=7,
            genome=Genome.GRCH37,
            assay=assay,
        )
        a_keys = {v.key for v in pair.sample_a.variants}
        b_keys = {v.key for v in pair.sample_b.variants}
        injected = pair.germline_common_keys | pair.germline_pathogenic_keys | pair.hotspot_keys
        assert len(pair.hotspot_keys) == 2
        assert injected <= a_keys
        assert injected <= b_keys


def test_germline_carry_population_af_and_hotspots_flagged() -> None:
    pair = simulate_pair(
        "related",
        n_shared=3,
        n_private=5,
        n_germline=2,
        n_pathogenic=1,
        n_hotspots=2,
        seed=3,
        genome=Genome.GRCH37,
        assay=AssayType.TUMOR_ONLY,
    )
    by_key = {v.key: v for v in pair.sample_a.variants}
    for k in pair.germline_common_keys:
        af = by_key[k].pop_af
        assert af is not None and af > 0.01
    for k in pair.hotspot_keys:
        assert by_key[k].is_hotspot


def test_simulation_is_deterministic() -> None:
    p1 = simulate_pair(
        "related",
        n_shared=6,
        n_private=12,
        n_germline=2,
        n_pathogenic=1,
        n_hotspots=1,
        seed=42,
        genome=Genome.GRCH38,
        assay=AssayType.TUMOR_NORMAL,
    )
    p2 = simulate_pair(
        "related",
        n_shared=6,
        n_private=12,
        n_germline=2,
        n_pathogenic=1,
        n_hotspots=1,
        seed=42,
        genome=Genome.GRCH38,
        assay=AssayType.TUMOR_NORMAL,
    )
    assert [v.key for v in p1.sample_a.variants] == [v.key for v in p2.sample_a.variants]
    assert [v.model_dump() for v in p1.sample_b.variants] == [
        v.model_dump() for v in p2.sample_b.variants
    ]


def test_write_pair_round_trips_keys(tmp_path: Path) -> None:
    pair = simulate_pair(
        "related",
        n_shared=8,
        n_private=15,
        n_germline=2,
        n_pathogenic=1,
        n_hotspots=1,
        seed=5,
        genome=Genome.GRCH38,
        assay=AssayType.TUMOR_NORMAL,
    )
    write_pair(pair, tmp_path, fmt="maf", with_seg=True)
    assert (tmp_path / "sample_a.maf").exists()
    assert (tmp_path / "sample_b.maf").exists()
    assert (tmp_path / "sample_a.seg").exists()
    assert (tmp_path / "truth.json").exists()

    parsed_a = read_maf(
        tmp_path / "sample_a.maf", genome=Genome.GRCH38, assay=AssayType.TUMOR_NORMAL
    )
    assert {v.key for v in parsed_a.variants} == {v.key for v in pair.sample_a.variants}
