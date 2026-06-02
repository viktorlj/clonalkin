"""Tests for the HTML report (CLAUDE.md §6)."""

from clonalkin.classify import classify_sample
from clonalkin.models import AssayType, Genome, PairResult, ScoringConfig
from clonalkin.reference.frequencies import bundled_fallback
from clonalkin.report.html import DISCLAIMER, render_html
from clonalkin.scoring.copynumber import copy_number_concordance
from clonalkin.scoring.mutations import score_pair
from clonalkin.simulate import simulate_pair

CONFIG = ScoringConfig()
FREQ = bundled_fallback()


def _scored(mode: str, assay: AssayType, seed: int):
    pair = simulate_pair(
        mode, n_shared=8, n_private=20, n_hotspots=1, seed=seed, genome=Genome.GRCH38, assay=assay
    )
    a = classify_sample(pair.sample_a, config=CONFIG, frequencies=FREQ)
    b = classify_sample(pair.sample_b, config=CONFIG, frequencies=FREQ)
    res = score_pair(a, b, frequencies=FREQ, config=CONFIG)
    cn = copy_number_concordance(a.segments, b.segments, config=CONFIG)
    res = res.model_copy(update={"copy_number": cn})
    return res, a.segments, b.segments


def test_render_html_is_self_contained() -> None:
    import re

    res, sa, sb = _scored("related", AssayType.TUMOR_NORMAL, 1)
    html = render_html(res, segments_a=sa, segments_b=sb)
    assert html.lstrip().startswith("<!DOCTYPE html")
    assert "<style>" in html
    # No external resource LOADS (no stylesheet/script/font/image fetch).
    assert "<link" not in html
    assert "<script" not in html
    assert 'src="http' not in html
    assert "@import" not in html
    # The only external hyperlink is the molpath.tools brand link in the footer.
    assert re.findall(r'href="(https?://[^"]+)"', html) == ["https://molpath.tools"]


def test_render_html_has_required_sections_and_disclaimer() -> None:
    res, sa, sb = _scored("related", AssayType.TUMOR_NORMAL, 1)
    html = render_html(res, segments_a=sa, segments_b=sb)
    assert DISCLAIMER in html
    assert "Not a validated IVD" in DISCLAIMER
    for heading in (
        "Verdict",
        "Evidence summary",
        "Shared somatic",
        "Private",
        "Germline",
        "Copy number",
        "Methods",
    ):
        assert heading in html
    assert res.verdict.value in html.lower()
    assert res.sample_a in html and res.sample_b in html


def test_shared_table_sorted_by_weight_descending() -> None:
    res, _sa, _sb = _scored("related", AssayType.TUMOR_NORMAL, 1)
    weights = [r.weight for r in res.shared]
    assert weights == sorted(weights, reverse=True)
    # The rendered rows follow result.shared order, so the keys appear in that order.
    html = render_html(res)
    positions = [html.index(r.key) for r in res.shared]
    assert positions == sorted(positions)


def test_germline_section_lists_predisposition_in_tumor_only() -> None:
    res, sa, sb = _scored("independent", AssayType.TUMOR_ONLY, 4)
    html = render_html(res, segments_a=sa, segments_b=sb)
    # The germline caveat text must be present, and any germline rows shown.
    assert "shared by construction" in html.lower()
    assert res.germline  # tumour-only sim injects germline


def test_result_json_round_trips() -> None:
    res, _sa, _sb = _scored("related", AssayType.TUMOR_NORMAL, 1)
    restored = PairResult.model_validate_json(res.model_dump_json())
    assert restored == res
