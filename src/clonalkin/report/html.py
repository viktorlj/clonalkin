"""Self-contained single-file HTML report (CLAUDE.md §6).

Pure stdlib + f-strings + hand-rolled inline SVG (no Jinja2, no matplotlib) so the
exact same renderer runs in the browser (Pyodide) and on the CLI. The output is one
file with inline CSS and inline SVG — no external resources are referenced.

Sections, in §6 order: verdict banner; evidence summary; shared somatic table (sorted
by ``w_v`` descending); private A/B (collapsible); germline/predisposition (with the
"shared by construction" caveat); CHIP/hotspot caveats; copy-number (metrics + aligned
genome-wide log2 track); methods & limitations + the clinical disclaimer.
"""

from __future__ import annotations

import html as _html

from clonalkin.models import (
    ConcordanceLevel,
    CopySegment,
    EvidenceRow,
    PairResult,
    Verdict,
)

DISCLAIMER = (
    "Research / decision-support only. Not a validated IVD. Output must be interpreted by a "
    "molecular pathologist in clinical context and requires local validation before any "
    "clinical use."
)

GERMLINE_CAVEAT = (
    "Germline / predisposition variants are shared by construction between any two samples from "
    "the same patient and are excluded from the relatedness score. They do not count as evidence "
    "of a clonal relationship."
)

# Core methodology references (as recorded in CLAUDE.md §13). Exact bibliographic
# details to be verified via PubMed in Phase 8 before any clinical use.
_REFERENCES = (
    "Ostrovnaya I, Olshen AB, Seshan VE, Orlow I, Albertson DG, Begg CB. A metastasis or a second "
    "independent cancer? Evaluating the clonal origin of tumors using array copy number data. "
    "Stat Med, 2010.",
    "Ostrovnaya I, Seshan VE, Olshen AB, Begg CB. Clonality: an R package for testing clonal "
    "relatedness of two tumors from the same patient based on their genomic profiles. "
    "Bioinformatics, 2011.",
    "Ostrovnaya I, Seshan VE, Begg CB. Using somatic mutation data to test tumors for clonal "
    "relatedness. (mutation-based likelihood method.)",
)

_VERDICT_LABEL = {
    Verdict.RELATED: "Supports clonal relationship",
    Verdict.INDEPENDENT: "Supports independent primaries",
    Verdict.INDETERMINATE: "Indeterminate",
}
_VERDICT_CLASS = {
    Verdict.RELATED: "related",
    Verdict.INDEPENDENT: "independent",
    Verdict.INDETERMINATE: "indeterminate",
}

_CSS = """
:root { --fg:#1a1a1a; --muted:#666; --line:#ddd; --bg:#fff;
        --related:#1b7837; --independent:#2166ac; --indeterminate:#8a6d00;
        --gain:#c0392b; --loss:#2166ac; --neutral:#aaa; }
* { box-sizing:border-box; }
body { font:14px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif;
       color:var(--fg); background:#f7f7f5; margin:0; padding:2rem; }
.container { max-width:900px; margin:0 auto; background:var(--bg); padding:2.5rem;
             border:1px solid var(--line); border-radius:4px; }
h1 { font-size:1.5rem; margin:0 0 .2rem; font-weight:600; letter-spacing:-.01em; }
h2 { font-size:1.05rem; margin:2rem 0 .6rem; padding-bottom:.3rem;
     border-bottom:1px solid var(--line); font-weight:600; }
.sub { color:var(--muted); font-size:.85rem; margin:0 0 1.2rem; }
.disclaimer { background:#fff8e1; border:1px solid #e6d28a; color:#5c4d00;
              padding:.7rem .9rem; border-radius:3px; font-size:.82rem; margin:1rem 0; }
.banner { padding:1.1rem 1.3rem; border-radius:4px; color:#fff; margin:1rem 0; }
.banner.related { background:var(--related); }
.banner.independent { background:var(--independent); }
.banner.indeterminate { background:var(--indeterminate); }
.banner .verdict { font-size:1.25rem; font-weight:700; }
.banner .metrics { font-size:.9rem; opacity:.95; margin-top:.3rem; }
.power { font-size:.85rem; color:var(--muted); margin:.4rem 0 0; }
table { border-collapse:collapse; width:100%; font-size:.85rem; margin:.4rem 0; }
th,td { text-align:left; padding:.35rem .5rem; border-bottom:1px solid var(--line); }
th { color:var(--muted); font-weight:600; }
td.num { text-align:right; font-variant-numeric:tabular-nums; }
.tag { display:inline-block; font-size:.7rem; padding:.05rem .4rem; border-radius:3px;
       background:#eee; color:#555; }
.tag.hot { background:#fde2cf; color:#9c4221; }
.summary td:first-child { color:var(--muted); width:55%; }
details { margin:.5rem 0; }
summary { cursor:pointer; font-weight:600; }
.cn-level { font-weight:600; }
.foot { color:var(--muted); font-size:.78rem; margin-top:.4rem; }
.refs { font-size:.78rem; color:#444; }
.refs li { margin-bottom:.4rem; }
svg { max-width:100%; height:auto; border:1px solid var(--line); border-radius:3px; }
"""


def _e(value: object) -> str:
    return _html.escape("" if value is None else str(value))


def _fmt_p(p: float) -> str:
    return f"{p:.3f}"


def _fmt_bf(bf: float) -> str:
    if bf >= 1e300:
        return "&gt; 1e300"
    if bf == 0 or bf >= 1e4 or bf < 1e-2:
        return f"{bf:.2e}"
    return f"{bf:.2f}"


def _fmt_vaf(v: float | None) -> str:
    return "—" if v is None else f"{v:.2f}"


def _fmt_fv(v: float) -> str:
    return f"{v:.2e}"


def _fmt_w(w: float) -> str:
    return f"{w:+.2f}"


# --------------------------------------------------------------------------- #
# Sections
# --------------------------------------------------------------------------- #


def _header(result: PairResult) -> str:
    p = result.provenance
    ref = _e(p.reference_name or "—")
    if p.reference_version:
        ref += f" ({_e(p.reference_version)})"
    return (
        f"<h1>clonalkin — clonal kinship report</h1>"
        f'<p class="sub">{_e(result.sample_a)} vs {_e(result.sample_b)} &middot; '
        f"assay: {_e(result.assay.value)} &middot; genome: {_e(p.genome.value)} &middot; "
        f"reference: {ref} &middot; clonalkin {_e(p.clonalkin_version)}</p>"
        f'<div class="disclaimer"><strong>Disclaimer.</strong> {_e(DISCLAIMER)}</div>'
    )


def _banner(result: PairResult) -> str:
    cls = _VERDICT_CLASS[result.verdict]
    label = _VERDICT_LABEL[result.verdict]
    return (
        f'<div class="banner {cls}">'
        f'<div class="verdict">{_e(label)}</div>'
        f'<div class="metrics">P(clonally related) = {_fmt_p(result.posterior)} &middot; '
        f"Bayes factor = {_fmt_bf(result.bayes_factor)} &middot; "
        f"explainable score = {result.explain_score:.1f}</div>"
        f"</div>"
        f'<p class="power">{_e(result.power_note)}</p>'
    )


def _summary(result: PairResult) -> str:
    cn = result.copy_number
    cn_level = cn.level.value if cn else ConcordanceLevel.NA.value
    rows = [
        ("Shared somatic variants", result.n_shared),
        (f"Private to {result.sample_a}", result.n_private_a),
        (f"Private to {result.sample_b}", result.n_private_b),
        ("Informative variants (power)", result.n_informative),
        ("Germline / predisposition", len(result.germline)),
        ("CHIP-flagged", len(result.chip_flagged)),
        ("Copy-number concordance", cn_level),
    ]
    body = "".join(f"<tr><td>{_e(k)}</td><td class='num'>{_e(v)}</td></tr>" for k, v in rows)
    return f'<h2>Evidence summary</h2><table class="summary">{body}</table>'


def _evidence_table(rows: list[EvidenceRow], *, shared: bool) -> str:
    if not rows:
        return "<p class='foot'>None.</p>"
    head = (
        "<tr><th>Gene</th><th>HGVSp</th><th>Variant</th>"
        + (
            "<th class='num'>VAF A</th><th class='num'>VAF B</th>"
            if shared
            else "<th class='num'>VAF</th>"
        )
        + "<th class='num'>f_v</th><th class='num'>w_v</th><th>flags</th></tr>"
    )
    body = []
    for r in rows:
        hot = '<span class="tag hot">hotspot</span>' if r.is_hotspot else ""
        if shared:
            vaf_cells = (
                f"<td class='num'>{_fmt_vaf(r.vaf_a)}</td><td class='num'>{_fmt_vaf(r.vaf_b)}</td>"
            )
        else:
            v = r.vaf_a if r.vaf_a is not None else r.vaf_b
            vaf_cells = f"<td class='num'>{_fmt_vaf(v)}</td>"
        body.append(
            f"<tr><td>{_e(r.gene)}</td><td>{_e(r.hgvsp)}</td><td>{_e(r.key)}</td>"
            f"{vaf_cells}<td class='num'>{_fmt_fv(r.f_v)}</td>"
            f"<td class='num'>{_fmt_w(r.weight)}</td><td>{hot}</td></tr>"
        )
    return f"<table>{head}{''.join(body)}</table>"


def _shared_section(result: PairResult) -> str:
    return (
        "<h2>Shared somatic variants</h2>"
        "<p class='foot'>Sorted by evidence weight w_v = log(theta / f_v); rare shared variants "
        "(large w_v) are strong evidence, shared hotspots (small w_v) are weak.</p>"
        + _evidence_table(result.shared, shared=True)
    )


def _private_section(result: PairResult) -> str:
    return (
        "<h2>Private variants</h2>"
        f"<details><summary>Private to {_e(result.sample_a)} ({result.n_private_a})</summary>"
        f"{_evidence_table(result.private_a, shared=False)}</details>"
        f"<details><summary>Private to {_e(result.sample_b)} ({result.n_private_b})</summary>"
        f"{_evidence_table(result.private_b, shared=False)}</details>"
    )


def _germline_section(result: PairResult) -> str:
    return (
        "<h2>Germline / predisposition</h2>"
        f"<p class='foot'>{_e(GERMLINE_CAVEAT)}</p>" + _evidence_table(result.germline, shared=True)
    )


def _caveats_section(result: PairResult) -> str:
    shared_hot = [r for r in result.shared if r.is_hotspot]
    parts = ["<h2>CHIP / hotspot caveats</h2>"]
    if shared_hot:
        names = ", ".join(_e(r.gene or r.key) for r in shared_hot)
        parts.append(
            f"<p class='foot'>{len(shared_hot)} shared variant(s) are recurrent hotspots "
            f"({names}); these arise independently in unrelated tumours and are down-weighted.</p>"
        )
    if result.chip_flagged:
        parts.append(
            "<p class='foot'>Low-VAF variants in clonal-haematopoiesis genes flagged as possible "
            "blood contamination (excluded from scoring):</p>"
        )
        parts.append(_evidence_table(result.chip_flagged, shared=True))
    if not shared_hot and not result.chip_flagged:
        parts.append("<p class='foot'>No shared hotspots or CHIP-flagged variants.</p>")
    return "".join(parts)


def _copy_number_section(
    result: PairResult, segments_a: list[CopySegment] | None, segments_b: list[CopySegment] | None
) -> str:
    cn = result.copy_number
    if cn is None or cn.level is ConcordanceLevel.NA:
        return "<h2>Copy number</h2><p class='foot'>No copy-number data provided.</p>"

    def f(x: float | None) -> str:
        return "—" if x is None else f"{x:.3f}"

    rows = [
        ("Concordance level", f'<span class="cn-level">{_e(cn.level.value)}</span>'),
        ("Pearson (binned log2)", f(cn.pearson)),
        ("Spearman", f(cn.spearman)),
        ("Altered-bin-weighted correlation", f(cn.altered_weighted_corr)),
        ("Gain/loss Jaccard", f(cn.jaccard)),
        ("Shared breakpoints", str(cn.shared_breakpoints)),
        ("Bins compared", str(cn.n_bins)),
    ]
    body = "".join(f"<tr><td>{_e(k)}</td><td class='num'>{v}</td></tr>" for k, v in rows)
    track = ""
    if segments_a and segments_b:
        track = _genome_track_svg(segments_a, segments_b, result.sample_a, result.sample_b)
    note = (
        "<p class='foot'>Copy number is a separate supporting channel; it is not multiplied into "
        "the mutation Bayes factor. Shared focal breakpoints are hard-to-fake evidence.</p>"
    )
    return f'<h2>Copy number</h2><table class="summary">{body}</table>{note}{track}'


def _methods_section(result: PairResult) -> str:
    c = result.config
    params = (
        f"theta={c.theta}, f_min={c.f_min:.1e}, prior={c.prior}, "
        f"min_informative={c.min_informative}, p_related={c.p_related}, "
        f"p_independent={c.p_independent}, gnomad_af_threshold={c.gnomad_af_threshold}, "
        f"cn_log2_threshold={c.cn_log2_threshold}, cn_breakpoint_window={c.cn_breakpoint_window}"
    )
    refs = "".join(f"<li>{_e(r)}</li>" for r in _REFERENCES)
    return (
        "<h2>Methods &amp; limitations</h2>"
        "<p class='foot'>Each shared somatic variant is weighted by how surprising it is "
        "(w_v = log(theta / f_v), background frequency f_v from the reference cohort). The "
        "verdict is driven by a marginal-likelihood Bayes factor that models shared and private "
        "variants against the background-frequency distribution (Ostrovnaya-style); copy number "
        "is reported as a separate supporting channel. Germline and CHIP variants are excluded "
        "from scoring.</p>"
        f"<p class='foot'>Parameters: {_e(params)}</p>"
        "<p class='foot'>Limitations: panel size limits power (see the power line); background "
        "frequencies depend on the reference cohort and its panel coverage; indel matching "
        "assumes uniform calling of both samples. Verdict thresholds are report-only, not "
        "clinical cutoffs.</p>"
        "<p class='foot'>References (to be verified before clinical use):</p>"
        f"<ol class='refs'>{refs}</ol>"
        f'<div class="disclaimer">{_e(DISCLAIMER)}</div>'
    )


# --------------------------------------------------------------------------- #
# Genome-wide log2 track (inline SVG)
# --------------------------------------------------------------------------- #


def _chrom_sort_key(c: str) -> tuple[int, int]:
    c = c.upper()
    if c.isdigit():
        return (0, int(c))
    return (1, {"X": 1, "Y": 2, "MT": 3}.get(c, 99))


def _genome_track_svg(
    segments_a: list[CopySegment],
    segments_b: list[CopySegment],
    label_a: str,
    label_b: str,
) -> str:
    by_chrom: dict[str, int] = {}
    for s in (*segments_a, *segments_b):
        by_chrom[s.chrom] = max(by_chrom.get(s.chrom, 0), s.end)
    chroms = sorted(by_chrom, key=_chrom_sort_key)
    if not chroms:
        return ""

    width, gap = 880.0, 2.0
    total_len = sum(by_chrom[c] for c in chroms)
    avail = width - gap * (len(chroms) - 1)
    x0: dict[str, float] = {}
    w: dict[str, float] = {}
    x = 0.0
    for c in chroms:
        cw = avail * by_chrom[c] / total_len
        x0[c], w[c] = x, cw
        x += cw + gap

    band_h, pad_top, row_gap, lab_h = 54.0, 22.0, 16.0, 16.0
    clamp = 1.5

    def y_for(value: float, band_top: float) -> float:
        v = max(-clamp, min(clamp, value))
        return band_top + band_h / 2 - (v / clamp) * (band_h / 2)

    def draw_band(segments: list[CopySegment], band_top: float, label: str) -> str:
        parts = [
            f'<rect x="0" y="{band_top:.1f}" width="{width:.1f}" height="{band_h:.1f}" '
            f'fill="#fafafa"/>',
            f'<line x1="0" y1="{band_top + band_h / 2:.1f}" x2="{width:.1f}" '
            f'y2="{band_top + band_h / 2:.1f}" stroke="#ccc" stroke-dasharray="3,3"/>',
            f'<text x="2" y="{band_top + 11:.1f}" font-size="10" fill="#666">{_e(label)}</text>',
        ]
        for s in segments:
            if s.chrom not in w:
                continue
            cx = x0[s.chrom]
            cw = w[s.chrom]
            ext = by_chrom[s.chrom] or 1
            sx = cx + cw * s.start / ext
            ex = cx + cw * min(s.end, by_chrom[s.chrom]) / ext
            color = "#c0392b" if s.seg_mean > 0.3 else "#2166ac" if s.seg_mean < -0.3 else "#aaa"
            yy = y_for(s.seg_mean, band_top)
            parts.append(
                f'<line x1="{sx:.1f}" y1="{yy:.1f}" x2="{max(ex, sx + 0.6):.1f}" y2="{yy:.1f}" '
                f'stroke="{color}" stroke-width="2.2"/>'
            )
        return "".join(parts)

    band_a_top = pad_top
    band_b_top = pad_top + band_h + row_gap
    height = band_b_top + band_h + lab_h + 6

    sep = []
    for c in chroms:
        cx = x0[c]
        sep.append(
            f'<text x="{cx + w[c] / 2:.1f}" y="{height - 4:.1f}" font-size="9" '
            f'fill="#888" text-anchor="middle">{_e(c)}</text>'
        )

    return (
        f'<svg viewBox="0 0 {width:.0f} {height:.0f}" '
        f'xmlns="http://www.w3.org/2000/svg" role="img" '
        f'aria-label="Genome-wide log2 copy-number track">'
        f"{draw_band(segments_a, band_a_top, label_a)}"
        f"{draw_band(segments_b, band_b_top, label_b)}"
        f"{''.join(sep)}</svg>"
    )


# --------------------------------------------------------------------------- #
# Top-level
# --------------------------------------------------------------------------- #


def render_html(
    result: PairResult,
    *,
    segments_a: list[CopySegment] | None = None,
    segments_b: list[CopySegment] | None = None,
) -> str:
    """Return a self-contained HTML document string for ``result`` (§6)."""
    body = (
        _header(result)
        + _banner(result)
        + _summary(result)
        + _shared_section(result)
        + _private_section(result)
        + _germline_section(result)
        + _caveats_section(result)
        + _copy_number_section(result, segments_a, segments_b)
        + _methods_section(result)
    )
    return (
        "<!DOCTYPE html>\n"
        '<html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        "<title>clonalkin report</title>"
        f"<style>{_CSS}</style></head>"
        f'<body><div class="container">{body}</div></body></html>'
    )
