"""Tests for mutation-based clonal-relatedness scoring (CLAUDE.md §2.3, §2.4)."""

import math

from clonalkin.classify import classify_sample
from clonalkin.models import (
    AssayType,
    Genome,
    SampleVariants,
    ScoringConfig,
    Variant,
    VariantOrigin,
    Verdict,
)
from clonalkin.reference.frequencies import FrequencyTable, bundled_fallback
from clonalkin.scoring.mutations import score_pair
from clonalkin.simulate import simulate_pair

CONFIG = ScoringConfig()
FREQ = bundled_fallback()


def _som(key: str, *, gene: str = "TP53", vaf: float = 0.3, hotspot: bool = False) -> Variant:
    chrom, pos, ref, alt = key.split(":")
    return Variant(
        chrom=chrom,
        pos=int(pos),
        ref=ref,
        alt=alt,
        key=key,
        gene=gene,
        t_depth=200,
        t_alt_count=round(vaf * 200),
        t_ref_count=200 - round(vaf * 200),
        origin=VariantOrigin.SOMATIC,
        is_hotspot=hotspot,
    )


def _sample(sid: str, variants: list[Variant]) -> SampleVariants:
    return SampleVariants(
        sample_id=sid, genome=Genome.GRCH38, assay=AssayType.TUMOR_NORMAL, variants=variants
    )


def _empty_freq() -> FrequencyTable:
    """All variants unseen → f_v = f_min (maximally informative / rare)."""
    return FrequencyTable(exact={}, aa={}, gene={}, hotspot_keys=frozenset(), n_total=10_000)


# --- explainable layer --------------------------------------------------------


def test_explain_weight_is_log_theta_over_fv() -> None:
    key = "1:1000:A:T"
    a = _sample("A", [_som(key)])
    b = _sample("B", [_som(key)])
    res = score_pair(a, b, frequencies=_empty_freq(), config=CONFIG)
    row = res.shared[0]
    assert row.f_v == CONFIG.f_min
    assert row.weight == math.log(CONFIG.theta / CONFIG.f_min)
    assert res.explain_score == row.weight


def test_weight_is_capped() -> None:
    cfg = ScoringConfig(f_min=1e-9, max_weight=5.0)  # log(0.9/1e-9) ~ 20 >> 5
    key = "1:1000:A:T"
    res = score_pair(
        _sample("A", [_som(key)]), _sample("B", [_som(key)]), frequencies=_empty_freq(), config=cfg
    )
    assert res.shared[0].weight == 5.0


def test_shared_hotspot_weight_much_smaller_than_shared_rare() -> None:
    from clonalkin.io.normalize import canonical_key

    hot_key = canonical_key("12", 25398284, "C", "T")  # KRAS G12D, elevated f_v in bundled
    rare_key = "1:55555:A:G"
    a = _sample("A", [_som(hot_key, gene="KRAS", hotspot=True), _som(rare_key)])
    b = _sample("B", [_som(hot_key, gene="KRAS", hotspot=True), _som(rare_key)])
    res = score_pair(a, b, frequencies=FREQ, config=CONFIG)
    by_key = {r.key: r for r in res.shared}
    assert by_key[hot_key].is_hotspot
    assert by_key[hot_key].weight < 0.5 * by_key[rare_key].weight


def test_explain_score_monotonic_in_number_of_rare_shared() -> None:
    prev_explain = -1.0
    prev_logbf = -1e18
    base_private = [_som(f"3:{i + 1}:A:T") for i in range(5)]
    for n_shared in range(1, 6):
        shared = [_som(f"1:{1000 + i}:A:T") for i in range(n_shared)]
        a = _sample("A", shared + base_private)
        b = _sample(
            "B",
            [v.model_copy(deep=True) for v in shared] + [_som(f"4:{i + 1}:A:T") for i in range(5)],
        )
        res = score_pair(a, b, frequencies=_empty_freq(), config=CONFIG)
        logbf = math.log(max(res.bayes_factor, 1e-300))
        assert res.explain_score > prev_explain
        assert logbf > prev_logbf
        prev_explain, prev_logbf = res.explain_score, logbf


# --- verdict + power gate -----------------------------------------------------


def test_related_simulated_pair_scores_high() -> None:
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
    a = classify_sample(pair.sample_a, config=CONFIG, frequencies=FREQ)
    b = classify_sample(pair.sample_b, config=CONFIG, frequencies=FREQ)
    res = score_pair(a, b, frequencies=FREQ, config=CONFIG)
    assert res.verdict is Verdict.RELATED
    assert res.posterior > 0.95


def test_independent_simulated_pair_scores_low() -> None:
    pair = simulate_pair(
        "independent",
        n_shared=8,
        n_private=20,
        n_germline=2,
        n_pathogenic=1,
        n_hotspots=1,
        seed=2,
        genome=Genome.GRCH38,
        assay=AssayType.TUMOR_NORMAL,
    )
    a = classify_sample(pair.sample_a, config=CONFIG, frequencies=FREQ)
    b = classify_sample(pair.sample_b, config=CONFIG, frequencies=FREQ)
    res = score_pair(a, b, frequencies=FREQ, config=CONFIG)
    assert res.verdict is Verdict.INDEPENDENT
    assert res.posterior < 0.05


def test_power_gate_forces_indeterminate() -> None:
    # Two shared rare variants — strong per-variant, but below min_informative=3.
    shared = [_som("1:1:A:T"), _som("1:2:A:T")]
    a = _sample("A", shared)
    b = _sample("B", [v.model_copy(deep=True) for v in shared])
    res = score_pair(a, b, frequencies=_empty_freq(), config=ScoringConfig(min_informative=3))
    assert res.verdict is Verdict.INDETERMINATE
    assert res.n_informative == 2
    assert "power" in res.power_note.lower()


def test_germline_excluded_and_routed_to_report() -> None:
    # A pathogenic predisposition variant shared by both, plus too-few somatic.
    from clonalkin.io.normalize import canonical_key
    from clonalkin.reference.known import PATHOGENIC

    gene, chrom, pos, ref, alt, hgvsp, _af = PATHOGENIC[0]
    gkey = canonical_key(chrom, pos, ref, alt)
    germ = Variant(
        chrom=chrom,
        pos=pos,
        ref=ref,
        alt=alt,
        key=gkey,
        gene=gene,
        hgvsp=hgvsp,
        t_depth=200,
        t_alt_count=100,
        pop_af=2e-4,
    )
    a = SampleVariants(
        sample_id="A",
        genome=Genome.GRCH37,
        assay=AssayType.TUMOR_ONLY,
        variants=[germ, _som("9:9:A:T")],
    )
    b = SampleVariants(
        sample_id="B",
        genome=Genome.GRCH37,
        assay=AssayType.TUMOR_ONLY,
        variants=[germ.model_copy(deep=True), _som("9:9:A:T")],
    )
    a = classify_sample(a, config=CONFIG, frequencies=FREQ)
    b = classify_sample(b, config=CONFIG, frequencies=FREQ)
    res = score_pair(a, b, frequencies=FREQ, config=CONFIG)
    assert any(r.key == gkey for r in res.germline)
    assert all(r.key != gkey for r in res.shared)  # not scored


def test_shared_germline_and_hotspots_do_not_flip_independent() -> None:
    pair = simulate_pair(
        "independent",
        n_shared=8,
        n_private=20,
        n_germline=3,
        n_pathogenic=2,
        n_hotspots=2,
        seed=5,
        genome=Genome.GRCH38,
        assay=AssayType.TUMOR_ONLY,
    )
    a = classify_sample(pair.sample_a, config=CONFIG, frequencies=FREQ)
    b = classify_sample(pair.sample_b, config=CONFIG, frequencies=FREQ)
    res = score_pair(a, b, frequencies=FREQ, config=CONFIG)
    assert res.verdict is not Verdict.RELATED


# --- calibration & cross-layer agreement -------------------------------------


def _score_sim(mode: str, assay: AssayType, seed: int, **kw: int):
    pair = simulate_pair(mode, seed=seed, genome=Genome.GRCH38, assay=assay, **kw)
    a = classify_sample(pair.sample_a, config=CONFIG, frequencies=FREQ)
    b = classify_sample(pair.sample_b, config=CONFIG, frequencies=FREQ)
    return score_pair(a, b, frequencies=FREQ, config=CONFIG)


def test_calibration_related_high_independent_low() -> None:
    related = [
        _score_sim("related", AssayType.TUMOR_NORMAL, s, n_shared=8, n_private=20, n_hotspots=1)
        for s in range(15)
    ]
    independent = [
        _score_sim("independent", AssayType.TUMOR_NORMAL, s, n_shared=8, n_private=20, n_hotspots=1)
        for s in range(15)
    ]
    assert all(r.verdict is Verdict.RELATED for r in related)
    assert all(r.verdict is Verdict.INDEPENDENT for r in independent)
    assert min(r.posterior for r in related) > 0.95
    assert max(r.posterior for r in independent) < 0.05


def test_confounded_independent_never_flips_to_related() -> None:
    for s in range(15):
        res = _score_sim(
            "independent",
            AssayType.TUMOR_ONLY,
            s,
            n_shared=8,
            n_private=20,
            n_germline=3,
            n_pathogenic=2,
            n_hotspots=2,
        )
        assert res.verdict is not Verdict.RELATED


def test_explainable_and_rigorous_layers_rank_agree() -> None:
    explain: list[float] = []
    logbf: list[float] = []
    for s in range(10):
        for mode in ("related", "independent"):
            res = _score_sim(
                mode, AssayType.TUMOR_NORMAL, s, n_shared=6, n_private=15, n_hotspots=1
            )
            explain.append(res.explain_score)
            logbf.append(math.log(max(res.bayes_factor, 1e-300)))
    rho = _spearman(explain, logbf)
    assert rho > 0.8


def _spearman(x: list[float], y: list[float]) -> float:
    import numpy as np

    def rank(v: list[float]):
        order = np.argsort(v)
        r = np.empty(len(v))
        r[order] = np.arange(len(v))
        return r

    rx, ry = rank(x), rank(y)
    return float(np.corrcoef(rx, ry)[0, 1])
