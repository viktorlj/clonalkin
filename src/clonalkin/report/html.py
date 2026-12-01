"""Self-contained single-file HTML report (CLAUDE.md §6) in the molpath.tools design.

Pure stdlib + f-strings + hand-rolled inline SVG (no Jinja2, no matplotlib) so the
exact same renderer runs on the CLI and in the browser (Pyodide). The output is one
file with inline CSS and inline SVG — **no external resources** (no Google Fonts
fetch, no `<link>`/`<script src>`), which keeps a patient-genomic report offline and
privacy-preserving.

Visual language matches the molpath.tools design system (`molpath-design/molpath.css`):
the ``--mp-*`` steel-blue token palette, JetBrains Mono type (referenced by family
name with a monospace fallback — not fetched), `.mp-panel` cards, `.mp-eyebrow`
labels, `.mp-alert-*` banners, and the shared footer disclaimer. The served web demo
(Phase 7) links the canonical `molpath.css` + fonts like the other apps; this offline
report inlines an equivalent token subset.

Sections follow §6 order: verdict banner; evidence summary; shared somatic table
(sorted by ``w_v`` descending); private A/B (collapsible); germline/predisposition
(with the "shared by construction" caveat); CHIP/hotspot caveats; copy-number
(metrics + aligned genome-wide log2 track); methods & limitations + disclaimer.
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
    "For research use and clinical decision-support only. Not a validated IVD or standalone "
    "diagnostic device. Output may be incomplete or incorrect, must be interpreted by a qualified "
    "molecular pathologist in the full clinical, laboratory, and histopathological context, and "
    "requires local validation before any clinical use. The authors assume no responsibility for "
    "clinical decisions or other consequences of use."
)

GERMLINE_CAVEAT = (
    "Germline / predisposition variants are shared by construction between any two samples from "
    "the same patient and are excluded from the relatedness score. They do not count as evidence "
    "of a clonal relationship."
)

# Core methodology + clinical references, bibliographic details verified via PubMed.
# The mutation-based method clonalkin implements is Ostrovnaya 2015 (Ann Appl Stat);
# the reference implementation is the Clonality R package (Mauguen 2019 update).
_REFERENCES = (
    "Ostrovnaya I, Seshan VE, Begg CB. Using somatic mutation data to test tumors for clonal "
    "relatedness. Ann Appl Stat. 2015;9(3):1533-1548. doi:10.1214/15-AOAS836",
    "Mauguen A, Seshan VE, Begg CB, Ostrovnaya I. Testing clonal relatedness of two tumors from "
    "the same patient based on their mutational profiles: update of the Clonality R package. "
    "Bioinformatics. 2019;35(22):4776-4778. doi:10.1093/bioinformatics/btz486",
    "Ostrovnaya I, Olshen AB, Seshan VE, Orlow I, Albertson DG, Begg CB. A metastasis or a second "
    "independent cancer? Evaluating the clonal origin of tumors using array copy number data. "
    "Stat Med. 2010;29(15):1608-1621. doi:10.1002/sim.3866",
    "Ostrovnaya I, Seshan VE, Olshen AB, Begg CB. Clonality: an R package for testing clonal "
    "relatedness of two tumors from the same patient based on their genomic profiles. "
    "Bioinformatics. 2011;27(12):1698-1699. doi:10.1093/bioinformatics/btr267",
    "Anglesio MS, Wang YK, Maassen M, et al. Synchronous endometrial and ovarian carcinomas: "
    "evidence of clonality. J Natl Cancer Inst. 2016;108(6):djv428. doi:10.1093/jnci/djv428",
    "Girard N, Deshpande C, Azzoli CG, et al. Use of EGFR/KRAS mutation testing to define clonal "
    "relationships among multiple lung adenocarcinomas. Chest. 2009;137(1):46-52. "
    "doi:10.1378/chest.09-0325",
)

_VERDICT_LABEL = {
    Verdict.RELATED: "Supports clonal relationship",
    Verdict.INDEPENDENT: "Supports independent primaries",
    Verdict.INDETERMINATE: "Indeterminate",
}
# Map verdicts onto the shared molpath semantic-alert classes.
_VERDICT_ALERT = {
    Verdict.RELATED: "mp-alert-success",
    Verdict.INDEPENDENT: "mp-alert-info",
    Verdict.INDETERMINATE: "mp-alert-warning",
}

# Inline subset of molpath.css tokens + the components this report uses. Kept in sync
# with molpath-design/molpath.css (refined Nordic steel palette, DM Sans + JetBrains Mono).
_CSS = """
:root{
  --mp-bg-1:#f6f5f2; --mp-bg-2:#eceae4; --mp-surface-subtle:#eff3f6; --mp-panel:#ffffff;
  --mp-ink:#1b2d40; --mp-ink-soft:#485e72;
  --mp-accent:#3d6480; --mp-accent-hover:#2d4d64; --mp-accent-2:#89aebc; --mp-accent-live:#2a7470;
  --mp-border:#d8e1e8; --mp-border-strong:#94b4c1; --mp-danger:#8f1f1f;
  --mp-success-bg:#e8f5e9; --mp-success-border:#4caf50; --mp-success-ink:#1b5e20;
  --mp-info-bg:#e3f2fd; --mp-info-border:#2196f3; --mp-info-ink:#0d47a1;
  --mp-warning-bg:#fff3e0; --mp-warning-border:#ff9800; --mp-warning-ink:#e65100;
  --mp-sans:"DM Sans",-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;
  --mp-font:var(--mp-sans);
  --mp-mono:"JetBrains Mono",ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
  --mp-fs-xs:0.8125rem; --mp-fs-sm:0.875rem; --mp-fs-base:1rem; --mp-fs-lg:1.25rem;
  --mp-radius-sm:8px; --mp-radius-md:12px; --mp-radius-lg:16px;
  --mp-shadow-card:0 1px 2px rgba(27,45,64,.04),0 6px 20px rgba(27,45,64,.04);
}
*,*::before,*::after{box-sizing:border-box;}
body{margin:0;min-height:100vh;font-family:var(--mp-sans);font-size:var(--mp-fs-base);
  color:var(--mp-ink);background:var(--mp-bg-1);line-height:1.6;
  -webkit-font-smoothing:antialiased;}
.mp-background-glow{position:fixed;width:44vw;height:44vw;right:-12vw;bottom:-16vw;
  background:radial-gradient(circle,rgba(61,100,128,.1),transparent 62%);
  pointer-events:none;z-index:-1;}
.mp-layout{width:94vw;max-width:920px;margin:28px auto 40px;display:grid;gap:20px;}
.mp-panel{background:var(--mp-panel);border:1px solid var(--mp-border);
  border-radius:var(--mp-radius-lg);padding:24px 30px;box-shadow:var(--mp-shadow-card);}
h1{margin:0;font-size:clamp(1.5rem,2.4vw,2rem);font-weight:600;
  letter-spacing:-.025em;line-height:1.15;}
h2{margin:0 0 10px;font-size:var(--mp-fs-lg);font-weight:600;letter-spacing:-.02em;}
.mp-eyebrow{margin:0 0 4px;font-family:var(--mp-mono);font-size:var(--mp-fs-xs);
  font-weight:500;letter-spacing:.06em;text-transform:uppercase;color:var(--mp-accent);}
.mp-subtitle{margin:6px 0 0;color:var(--mp-ink-soft);font-size:var(--mp-fs-sm);}
.mp-soft{color:var(--mp-ink-soft);}
.mp-section-note{font-size:var(--mp-fs-xs);color:var(--mp-ink-soft);margin:0 0 10px;}
.brand{display:flex;align-items:center;gap:10px;}
.brand-mark{display:inline-grid;place-items:center;min-inline-size:36px;block-size:32px;
  padding-inline:6px;border-radius:var(--mp-radius-sm);background:var(--mp-ink);color:#fff;
  font-family:var(--mp-mono);font-weight:600;font-size:.8125rem;letter-spacing:-.02em;}
.brand-name{font-weight:600;letter-spacing:-.02em;}
.mp-alert{border-radius:var(--mp-radius-md);padding:16px 18px;border:1px solid;}
.mp-alert-success{background:var(--mp-success-bg);border-color:var(--mp-success-border);
  color:var(--mp-success-ink);}
.mp-alert-info{background:var(--mp-info-bg);border-color:var(--mp-info-border);
  color:var(--mp-info-ink);}
.mp-alert-warning{background:var(--mp-warning-bg);border-color:var(--mp-warning-border);
  color:var(--mp-warning-ink);}
.verdict-label{font-size:1.3rem;font-weight:600;margin:.1rem 0;letter-spacing:-.02em;}
.verdict-metrics{font-family:var(--mp-mono);font-variant-numeric:tabular-nums;
  font-size:var(--mp-fs-sm);opacity:.95;}
.power{font-size:var(--mp-fs-xs);color:var(--mp-ink-soft);margin:.5rem 0 0;}
.mp-bar-track{height:7px;background:var(--mp-surface-subtle);border-radius:4px;
  overflow:hidden;margin:.6rem 0 .2rem;}
.mp-bar-fill{height:100%;border-radius:4px;background:var(--mp-accent);}
.stats{display:flex;flex-wrap:wrap;gap:22px;margin-top:6px;}
.stat{display:flex;flex-direction:column;}
.stat-value{font-family:var(--mp-mono);font-variant-numeric:tabular-nums;
  font-size:1.35rem;font-weight:600;line-height:1;}
.stat-label{font-size:var(--mp-fs-xs);color:var(--mp-ink-soft);margin-top:4px;}
table{border-collapse:collapse;width:100%;font-size:var(--mp-fs-sm);margin-top:4px;}
th,td{text-align:left;padding:7px 8px;border-bottom:1px solid var(--mp-border);}
th{color:var(--mp-ink-soft);font-weight:600;font-size:var(--mp-fs-xs);}
td.num{text-align:right;font-family:var(--mp-mono);font-variant-numeric:tabular-nums;}
.tag{display:inline-block;font-family:var(--mp-mono);font-size:.72rem;
  padding:.05rem .45rem;border-radius:6px;background:var(--mp-surface-subtle);
  color:var(--mp-accent);border:1px solid var(--mp-border-strong);}
.tag.hot{background:#fff3e0;color:var(--mp-warning-ink);border-color:var(--mp-warning-border);}
.tag.germ{background:#fdecef;color:#9b1c31;border-color:#f3b8c2;}
.summary td:first-child{color:var(--mp-ink-soft);width:55%;}
details{margin:.5rem 0;}
summary{cursor:pointer;font-weight:600;color:var(--mp-accent);}
svg{max-width:100%;height:auto;border:1px solid var(--mp-border);
  border-radius:var(--mp-radius-sm);background:#fff;}
ol.refs{font-size:var(--mp-fs-xs);color:var(--mp-ink-soft);padding-left:1.2rem;}
ol.refs li{margin-bottom:.4rem;}
.site-footer{font-size:var(--mp-fs-xs);color:var(--mp-ink-soft);line-height:1.6;}
.site-footer a{color:var(--mp-accent);}
@keyframes mp-fade-up{from{opacity:0;transform:translateY(12px);}to{opacity:1;transform:none;}}
.mp-animate-in{animation:mp-fade-up .46s cubic-bezier(.22,1,.36,1) both;}
@media (prefers-reduced-motion:reduce){.mp-animate-in{animation:none;}}
@media (max-width:700px){.mp-panel{padding:16px 18px;}}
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


def _fmt_af(v: float | None) -> str:
    return "—" if v is None else f"{v:.1e}"


# --------------------------------------------------------------------------- #
# Sections
# --------------------------------------------------------------------------- #


def _header(result: PairResult) -> str:
    p = result.provenance
    ref = _e(p.reference_name or "—")
    if p.reference_version:
        ref += f" ({_e(p.reference_version)})"
    return (
        '<section class="mp-panel">'
        '<div class="brand"><span class="brand-mark">CK</span>'
        '<span class="brand-name">clonalkin</span></div>'
        '<p class="mp-eyebrow" style="margin-top:14px;">Clonal kinship report</p>'
        f"<h1>{_e(result.sample_a)} &middot; {_e(result.sample_b)}</h1>"
        f'<p class="mp-subtitle">Do these two tumours share a clonal origin? &nbsp;|&nbsp; '
        f"assay: {_e(result.assay.value)} &nbsp;|&nbsp; genome: {_e(p.genome.value)} "
        f"&nbsp;|&nbsp; reference: {ref} &nbsp;|&nbsp; clonalkin {_e(p.clonalkin_version)}</p>"
        "</section>"
    )


def _banner(result: PairResult) -> str:
    alert = _VERDICT_ALERT[result.verdict]
    label = _VERDICT_LABEL[result.verdict]
    pct = max(0.0, min(1.0, result.posterior)) * 100.0
    return (
        '<section class="mp-panel">'
        '<p class="mp-eyebrow">Verdict</p>'
        f'<div class="mp-alert {alert}">'
        f'<div class="verdict-label">{_e(label)}</div>'
        f'<div class="verdict-metrics">P(clonally related) = {_fmt_p(result.posterior)} '
        f"&middot; Bayes factor = {_fmt_bf(result.bayes_factor)} "
        f"&middot; explainable score = {result.explain_score:.1f}</div>"
        f'<div class="mp-bar-track"><div class="mp-bar-fill" style="width:{pct:.1f}%"></div></div>'
        '<div class="verdict-metrics mp-soft">0 (independent) &mdash; '
        "thresholds 0.05 / 0.95 &mdash; 1 (related)</div>"
        "</div>"
        f'<p class="power">{_e(result.power_note)}</p>'
        "</section>"
    )


def _summary(result: PairResult) -> str:
    cn = result.copy_number
    cn_level = cn.level.value if cn else ConcordanceLevel.NA.value
    stats = [
        (result.n_shared, "Shared somatic"),
        (result.n_private_a, f"Private {result.sample_a}"),
        (result.n_private_b, f"Private {result.sample_b}"),
        (result.n_informative, "Informative"),
    ]
    stat_html = "".join(
        f'<div class="stat"><span class="stat-value">{_e(v)}</span>'
        f'<span class="stat-label">{_e(label)}</span></div>'
        for v, label in stats
    )
    extra = (
        f'<p class="mp-subtitle">Germline / predisposition: {len(result.germline)} '
        f"&middot; CHIP-flagged: {len(result.chip_flagged)} "
        f"&middot; copy-number concordance: <strong>{_e(cn_level)}</strong></p>"
    )
    return (
        '<section class="mp-panel"><h2>Evidence summary</h2>'
        f'<div class="stats">{stat_html}</div>{extra}</section>'
    )


def _evidence_table(rows: list[EvidenceRow], *, shared: bool) -> str:
    if not rows:
        return '<p class="mp-section-note">None.</p>'
    vaf_head = (
        "<th class='num'>VAF A</th><th class='num'>VAF B</th>"
        if shared
        else "<th class='num'>VAF</th>"
    )
    head = (
        f"<tr><th>Gene</th><th>HGVSp</th><th>Variant</th>{vaf_head}"
        "<th class='num'>f_v</th><th class='num'>w_v</th>"
        "<th class='num'>gnomAD AF</th><th>flags</th></tr>"
    )
    body = []
    for r in rows:
        flags = '<span class="tag hot">hotspot</span>' if r.is_hotspot else ""
        # Present in gnomAD at any AF is a germline cue; in the *shared somatic* table this
        # marks a variant that may be uncaught (rare) germline rather than clonal evidence.
        if r.pop_af is not None and r.shared:
            flags += '<span class="tag germ">gnomAD&#8201;→&#8201;germline?</span>'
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
            f"<td class='num'>{_fmt_w(r.weight)}</td>"
            f"<td class='num'>{_fmt_af(r.pop_af)}</td><td>{flags}</td></tr>"
        )
    return f"<table>{head}{''.join(body)}</table>"


def _shared_section(result: PairResult) -> str:
    return (
        '<section class="mp-panel"><h2>Shared somatic variants</h2>'
        '<p class="mp-section-note">Sorted by evidence weight w_v = log(theta / f_v): rare shared '
        "variants (large w_v) are strong evidence, shared hotspots (small w_v) are weak. "
        "A <span class='tag germ'>gnomAD&#8201;→&#8201;germline?</span> flag marks a variant "
        "present in gnomAD at any frequency: in tumour-only data (no matched normal) this may be "
        "uncaught rare <em>germline</em> — shared by construction — rather than clonal evidence, "
        "especially at VAF≈0.5. Such variants inflate the score; weigh the verdict on the "
        "unflagged shared variants.</p>"
        f"{_evidence_table(result.shared, shared=True)}</section>"
    )


def _private_section(result: PairResult) -> str:
    return (
        '<section class="mp-panel"><h2>Private variants</h2>'
        f"<details><summary>Private to {_e(result.sample_a)} ({result.n_private_a})</summary>"
        f"{_evidence_table(result.private_a, shared=False)}</details>"
        f"<details><summary>Private to {_e(result.sample_b)} ({result.n_private_b})</summary>"
        f"{_evidence_table(result.private_b, shared=False)}</details></section>"
    )


def _germline_section(result: PairResult) -> str:
    return (
        '<section class="mp-panel"><h2>Germline / predisposition</h2>'
        f'<p class="mp-section-note">{_e(GERMLINE_CAVEAT)}</p>'
        f"{_evidence_table(result.germline, shared=True)}</section>"
    )


def _caveats_section(result: PairResult) -> str:
    shared_hot = [r for r in result.shared if r.is_hotspot]
    parts = ['<section class="mp-panel"><h2>CHIP / hotspot caveats</h2>']
    if shared_hot:
        names = ", ".join(_e(r.gene or r.key) for r in shared_hot)
        parts.append(
            f'<p class="mp-section-note">{len(shared_hot)} shared variant(s) are recurrent '
            f"hotspots ({names}); these arise independently in unrelated tumours and are "
            "down-weighted.</p>"
        )
    if result.chip_flagged:
        parts.append(
            '<p class="mp-section-note">Low-VAF variants in clonal-haematopoiesis genes flagged '
            "as possible blood contamination (excluded from scoring):</p>"
        )
        parts.append(_evidence_table(result.chip_flagged, shared=True))
    if not shared_hot and not result.chip_flagged:
        parts.append('<p class="mp-section-note">No shared hotspots or CHIP-flagged variants.</p>')
    parts.append("</section>")
    return "".join(parts)


def _copy_number_section(
    result: PairResult, segments_a: list[CopySegment] | None, segments_b: list[CopySegment] | None
) -> str:
    cn = result.copy_number
    if cn is None or cn.level is ConcordanceLevel.NA:
        return (
            '<section class="mp-panel"><h2>Copy number</h2>'
            '<p class="mp-section-note">No copy-number data provided.</p></section>'
        )

    def f(x: float | None) -> str:
        return "—" if x is None else f"{x:.3f}"

    rows = [
        ("Concordance level", _e(cn.level.value)),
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
        '<p class="mp-section-note">Copy number is a separate supporting channel; it is not '
        "multiplied into the mutation Bayes factor. Shared focal breakpoints are hard-to-fake "
        "evidence.</p>"
    )
    return (
        '<section class="mp-panel"><h2>Copy number</h2>'
        f'<table class="summary">{body}</table>{note}{track}</section>'
    )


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
        '<section class="mp-panel"><h2>Methods &amp; limitations</h2>'
        '<p class="mp-section-note">Each shared somatic variant is weighted by how surprising it '
        "is (w_v = log(theta / f_v), background frequency f_v from the reference cohort). The "
        "verdict is driven by a marginal-likelihood Bayes factor that models shared and private "
        "variants against the background-frequency distribution (Ostrovnaya-style); copy number "
        "is reported as a separate supporting channel. Germline and CHIP variants are excluded "
        "from scoring.</p>"
        f'<p class="mp-section-note">Parameters: {_e(params)}</p>'
        '<p class="mp-section-note">Limitations: panel size limits power (see the power line); '
        "background frequencies depend on the reference cohort and its panel coverage; indel "
        "matching assumes uniform calling of both samples. Verdict thresholds are report-only, "
        "not clinical cutoffs.</p>"
        '<p class="mp-section-note">References:</p>'
        f'<ol class="refs">{refs}</ol></section>'
    )


def _footer(result: PairResult) -> str:
    return (
        '<footer class="mp-panel site-footer">'
        f"clonalkin {_e(result.provenance.clonalkin_version)}. {_e(DISCLAIMER)}<br>"
        'Part of <a href="https://molpath.tools">molpath.tools</a>.'
        "</footer>"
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

    width, gap = 860.0, 2.0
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
    # molpath palette: amplification = danger red, deletion = accent steel, neutral = accent-2.
    gain, loss, neutral = "#8f1f1f", "#547792", "#94b4c1"

    def y_for(value: float, band_top: float) -> float:
        v = max(-clamp, min(clamp, value))
        return band_top + band_h / 2 - (v / clamp) * (band_h / 2)

    def draw_band(segments: list[CopySegment], band_top: float, label: str) -> str:
        parts = [
            f'<rect x="0" y="{band_top:.1f}" width="{width:.1f}" height="{band_h:.1f}" '
            f'fill="#fbfaf8"/>',
            f'<line x1="0" y1="{band_top + band_h / 2:.1f}" x2="{width:.1f}" '
            f'y2="{band_top + band_h / 2:.1f}" stroke="#d8d4cc" stroke-dasharray="3,3"/>',
            f'<text x="3" y="{band_top + 11:.1f}" font-size="10" fill="#3d5468" '
            f'font-family="monospace">{_e(label)}</text>',
        ]
        for s in segments:
            if s.chrom not in w:
                continue
            cx, cw = x0[s.chrom], w[s.chrom]
            ext = by_chrom[s.chrom] or 1
            sx = cx + cw * s.start / ext
            ex = cx + cw * min(s.end, by_chrom[s.chrom]) / ext
            color = gain if s.seg_mean > 0.3 else loss if s.seg_mean < -0.3 else neutral
            yy = y_for(s.seg_mean, band_top)
            parts.append(
                f'<line x1="{sx:.1f}" y1="{yy:.1f}" x2="{max(ex, sx + 0.6):.1f}" y2="{yy:.1f}" '
                f'stroke="{color}" stroke-width="2.4"/>'
            )
        return "".join(parts)

    band_a_top = pad_top
    band_b_top = pad_top + band_h + row_gap
    height = band_b_top + band_h + lab_h + 6

    sep = [
        f'<text x="{x0[c] + w[c] / 2:.1f}" y="{height - 4:.1f}" font-size="9" '
        f'fill="#7a8898" text-anchor="middle" font-family="monospace">{_e(c)}</text>'
        for c in chroms
    ]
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
    """Return a self-contained HTML document string for ``result`` (§6, molpath design)."""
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
        + _footer(result)
    )
    return (
        "<!DOCTYPE html>\n"
        '<html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        "<title>clonalkin report</title>"
        f"<style>{_CSS}</style></head>"
        '<body><div class="mp-background-glow"></div>'
        f'<main class="mp-layout mp-animate-in">{body}</main>'
        "</body></html>"
    )
