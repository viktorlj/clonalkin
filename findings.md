# findings.md — clonalkin

Validated conclusions, design decisions, benchmark numbers, and gotchas. Append as the project
grows; keep entries dated.

---

## 2026-06-02 — Phase 0 + Phase 1

### Synthetic generative model (`simulate.py`) — the ground truth

`simulate_pair(mode, ...)` produces two `SampleVariants` plus the exact key sets that define the
truth. This is what every later phase is validated against, so the contract is fixed here:

- **Each sample carries `n_shared + n_private` somatic SNVs** drawn at unique random autosomal loci
  (no accidental key collisions: a shared `used` position set is threaded through generation).
- **`related`**: the `n_shared` *trunk* variants are byte-identical (same keys, deep-copied objects)
  in both samples; `n_private` differ per sample. Trunk VAFs are higher (clonal, U(0.30–0.50));
  private VAFs lower (subclonal, U(0.08–0.30)).
- **`independent`**: all somatic loci are disjoint by construction → `shared_somatic_keys == ∅`.
- **Injected shared confounders in BOTH modes** (this is the point — they must not fake clonality):
  - `n_germline` **common germline SNPs**: high `pop_af` (U(0.05–0.45)), random loci. Caught by the
    gnomAD AF filter (§3.1).
  - `n_pathogenic` **rare pathogenic predisposition variants**: fixed loci in Lynch/LFS/FAP/BRCA
    genes (`MLH1, BRCA1, APC, TP53`), low `pop_af` (5e-5–3e-4), `clinical_significance="Pathogenic"`.
    These are *not* caught by AF (they are rare) — they must be routed by clinical-significance /
    known-gene logic (Phase 2). This is the dangerous case from §1.
  - `n_hotspots` **recurrent hotspots**: fixed loci (`KRAS G12D, BRAF V600E, PIK3CA E545K,
    TP53 R175H`), `is_hotspot=True`. Shared yet weak evidence (down-weighted via `f_v`, §2.2).
- **Copy number** is always generated; writing to disk is gated by `write_pair(..., with_seg=)`.
  (The CN generative model was upgraded in Phase 4 — see that entry; the original coarse
  one-segment-per-chromosome version is superseded.)
- **Deterministic** given `seed` (numpy `default_rng`). Verified by test.

Hotspot/predisposition coordinates are approximate GRCh37 positions chosen for realism; for v1 the
*exact* coordinates only need to be internally consistent (the Phase-2 bundled known-variant table
will recognise these same loci). **TODO (Phase 2):** make the bundled predisposition/hotspot table
contain exactly `simulate._PATHOGENIC` and `_HOTSPOTS` so classify recognises them end-to-end.

Committed example pairs (`data/examples/`): `related`, `independent`, `low_power`,
`germline_confounded`. Small test fixture: `tests/data/related_small`, guarded against drift by
`tests/test_fixtures.py`.

### Variant normalisation — canonical key (`io/normalize.py`)

Matching uses string-equality of a canonical key `CHROM:POS:REF:ALT`. Construction:

1. `normalize_chrom`: drop `chr` prefix, upper-case, unify `M`/`chrM` → `MT`.
2. `normalize_alleles`: **anchor-free parsimony trim** — strip shared suffix bases, then shared
   prefix bases (advancing POS per trimmed prefix base). Either allele may become empty for pure
   indels; rendered as `-` in the key.
   - SNV/MNV → `1:100:A:T`
   - deletion → empty alt, e.g. `17:7577100:AT:-`
   - insertion → empty ref, e.g. `7:55248001:-:TTG`

**GOTCHA — left-alignment is NOT done.** Pure trimming is provably representation-invariant for
substitutions/MNVs and for indels whose boundary base is not part of a flanking repeat. Fully
resolving an indel inside a tandem repeat / homopolymer (e.g. *where* in a run of A's an inserted A
"really" sits) requires **left-alignment against the reference FASTA**, which we do not load.
Counter-example found by hypothesis: `ins A at 100` vs the same call padded into an upstream `A`
normalises to pos 99 vs 100. clonalkin instead relies on **uniform calling of both samples** (same
caller + reference → same representation), which README must recommend (§3.4). The property test
`test_normalize_property.py` is therefore scoped to primitive cores (distinct first/last base),
the regime where invariance holds exactly. Revisit if cross-caller indel matching becomes a real
requirement → would need a reference-FASTA left-align step (out of the pure Pyodide core, or a
bundled per-locus repeat table).

### MAF ↔ VCF indel coordinate reconciliation

The two formats disagree on indel coordinates; reconciled so the **same indel collapses to one key**
across formats (proved by `test_indel_matching_invariant_across_maf_and_vcf`):

- **MAF deletion**: `Start_Position` = first deleted base = anchor-free POS. No adjustment.
- **MAF insertion**: `Start_Position` = base *before* the insertion; anchor-free POS = `Start + 1`.
  The MAF parser applies the `+1` when `Reference_Allele` is a null token (`-`).
- **VCF (any indel)**: anchored (REF/ALT share an anchor base); plain `normalize_alleles(POS, REF,
  ALT)` trims the anchor away — no special-casing.

### Writer conventions / gotchas

- **VCF indel writing uses a synthetic `N` anchor base** (no reference FASTA loaded). Because the
  anchor is identical in REF and ALT it is trimmed on re-parse, so keys round-trip. Real VCFs carry
  the true anchor and parse identically. Synthetic data only.
- **MAF writer adds a `gnomAD_AF` column** so `pop_af` survives round-trip (needed for tumour-only
  germline detection). Empty cells are written unquoted (`quote_style="never"`).
- Variant model stores **canonical (normalised, anchor-free) coordinates**, not raw input coords;
  human-readable display is via `gene`/`hgvsp`. (Updated the model docstring to match reality.)

### Open / deferred

- **polars-under-Pyodide is UNVERIFIED.** Decision deferred to Phase 7 (§4 says verify early). The
  numeric core is numpy-only and parsers are thin, so swapping polars for a JS/Pyodide parser in the
  web build is feasible if polars is heavy. **TODO:** test `polars` wheel availability in Pyodide
  before committing the client-side path.
- Cross-check of the rigorous scorer vs R `Clonality` — Phase 8.

---

## 2026-06-02 — Phase 2 (classification & reference frequencies)

### Single source of canonical knowledge (`reference/known.py`)

Moved the hotspot and pathogenic-predisposition locus lists out of `simulate.py` into
`reference/known.py`; the simulator now imports them. So the bundled knowledge base and the
simulator are guaranteed consistent — **classify recognises every simulated confounder locus
end-to-end** (resolves the Phase-1 TODO). `known.py` holds: `HOTSPOTS`, `PATHOGENIC`,
`PREDISPOSITION_GENES`, `CHIP_GENES`, derived key sets, and a `KnownVariants` membership object.

### Classification logic (`classify.py`)

`classify_sample(sample, *, config, frequencies, known=None)` sets `origin` and `is_hotspot`:

- **`is_hotspot`** comes from the frequency reference (recurrence), independent of origin.
- **Pathogenic predisposition → GERMLINE in both assays.** Triggered by a known P/LP locus *or* a
  P/LP `clinical_significance` string, **and** membership in a predisposition gene. Requiring the
  gene check stops somatic oncogenic drivers (e.g. somatic *KRAS*) from being mislabelled germline.
  Critically this path is AF-independent, so it catches the rare pathogenic germline alleles the
  gnomAD filter misses (§1). Verified to work even from disk MAF (no `clinical_significance` column)
  because the bundled known-pathogenic *keys* match.
- **Tumour-normal otherwise trusts the upstream filter → SOMATIC** (per §3.1), *even for high
  population AF*. This is a deliberate spec choice; documented so it's not surprising.
- **Tumour-only**: high `pop_af` (> `gnomad_af_threshold`) → GERMLINE; CHIP-gene call with VAF <
  `chip_vaf_threshold` → CHIP; else SOMATIC. Precedence: pathogenic → pop-AF → CHIP → somatic.

Only `SOMATIC` enters the relatedness test (Phase 3); GERMLINE/CHIP are surfaced separately.

### Background frequency `f_v` (`reference/frequencies.py`)

- **Granularity fallback**: exact `chrom:pos:ref:alt` → `gene|HGVSp` → gene → floor `f_min`.
- **Smoothing**: Jeffreys (+0.5): `f = (count + 0.5)/(n_covered + 1)`, clamped to `[f_min, 1)`.
  A covered-but-never-seen locus clamps up to `f_min`; a saturated locus never reaches 1.0.
- **Hot path is pure** (dict + arithmetic, no numpy/polars) → Pyodide-safe. polars is imported
  **lazily** only inside `write_parquet`/`load_frequencies`, so importing the module for scoring
  does not pull polars into the browser build. (This is the pattern to keep using for the core.)
- **Bundled fallback** (`bundled_fallback()`): in-memory, code-generated — no file to ship. Gives
  the canonical hotspots an elevated `f_v` (~2%, count 200 / 10 000) and floors everything else, so
  the tool runs without a GENIE export (clearly labelled `weak: true` in its meta).

### `make-reference` / `build.py`

Builds the parquet from a GENIE mutation export (MAF-style TSV): counts distinct samples per
variant at exact/AA/gene granularity, flags hotspots, records provenance. CLI wired:
`clonalkin make-reference --genie … [--panel …] --out freq.parquet [--genie-version …]`.

- **Parquet is self-describing**: one row per (level, key) with count/n_covered/f_v/hotspot, plus a
  single `__meta__` row carrying provenance JSON (genie_version, panel, n_total, hotspot thresholds).
  Avoids a pyarrow dependency and keeps it one file. `load_frequencies` reconstructs the table.
- **Hotspot rule**: `count ≥ hotspot_min_count` (default 2) **and** `count/N ≥ hotspot_min_freq`
  (default 0.01). The absolute-count floor lets tiny test cohorts behave sanely; the frequency
  threshold is the real criterion on GENIE-scale N.
- **Panel BED** (optional) restricts which loci enter the table (bisect-based interval membership,
  0-based half-open). 

**GOTCHA / TODO (coverage denominator).** `f_v`'s denominator should be *samples with adequate
coverage at the locus*, which is panel-dependent — this is the panel-bias confounder. v1 uses the
full cohort size `N` for every locus (a panel BED only filters loci, it does not yet adjust the
denominator). This **inflates rarity** for loci not on every panel, overstating evidence. Proper
per-locus panel-aware coverage needs GENIE's `genomic_information` + `data_clinical_sample` tables;
deferred to Phase 8 with the real GENIE v18 export. Flagged here so the rigorous-scoring calibration
in Phase 3 is interpreted with this in mind.

---

## 2026-06-02 — Phase 3 (scoring & verdict)

### The rigorous Bayes factor (Ostrovnaya-style marginal likelihood)

`scoring/mutations.py` implements two layers over the **somatic** shared/private sets:

- **Explainable layer**: additive `w_v = log(theta / f_v)` per shared variant (capped at
  `max_weight`); `explain_score = Σ w_v`. This is the readable "why" column.
- **Rigorous layer (drives the verdict)**: a marginal-likelihood Bayes factor that models *both*
  shared and private loci against background frequencies. For each locus mutated in ≥1 tumour with
  per-tumour occurrence `p = f_v` (clamped), the coincidental-sharing probability under independence
  conditioned on "mutated in ≥1" is `a = p/(2−p)`. Under relatedness a latent truncal-sharing
  fraction `psi` is added: `P_R(shared) = psi + (1−psi)·a`, `P_R(private) = (1−psi)(1−a)`. H_I is
  nested at `psi = 0`. `BF = ∫₀¹ [L_R(psi)/L_I]·Beta(psi;α,β) dpsi`, integrated numerically in
  log-space (overflow-safe; posterior via log-odds so astronomically large BFs stay finite).

**Why this resists the confounders (no double-counting):** sharing a *hotspot* is already expected
under H_I (large `a`), so it barely moves the BF; sharing a *rare* variant is highly unexpected
under H_I (tiny `a`), so it moves it a lot. Private variants pull `psi` (and the BF) down, which is
why many-private/few-shared correctly favours independence. The explainable and rigorous layers
**rank-agree** (tested, Spearman > 0.8 across mixed pairs).

**Power gate (§2.4):** `n_informative` = somatic union variants excluding hotspots. Below
`min_informative` → `INDETERMINATE — insufficient power`, regardless of posterior.

**TODO (Phase 8):** cross-validate this BF against the R `Clonality` package on identical inputs.
Interface: `score_pair` + the per-locus `f_v` table; the documented knobs to reconcile are the
`psi` Beta prior and the `a = p/(2−p)` conditioning.

### Calibration (40 simulated pairs/condition, bundled fallback table)

| Condition                                   | verdict        | posterior |
|---------------------------------------------|----------------|-----------|
| related, TN (8 shared, 20 private, 1 hot)   | RELATED ×40    | ~1.000    |
| independent, TN (8/20, 1 hot)               | INDEPENDENT ×40| ~0.028    |
| independent, TO + 3 germ + 2 path + 2 hot   | INDETERMINATE  | ~0.052    |
| related, TN, low signal (3 shared, 30 priv) | RELATED        | ~1.000    |

Related pairs never flip to INDEPENDENT; **confounded independent pairs never flip to RELATED**
(the two shared hotspots only nudge the posterior from ~0.028 to ~0.052, i.e. honest
INDETERMINATE — the model declines to confidently call independence when canonical hotspots are
shared, rather than being fooled into relatedness). With the **bundled** fallback table all
non-hotspot somatic variants share `f_v = f_min`, so the posterior depends only on the *counts*
(`n_shared`, `n_private`, `n_hotspots`) — hence identical values across seeds. A real GENIE table
will introduce per-locus frequency variation; recalibrate then (Phase 8).

### Realism fix to the simulator (important)

`simulate_pair` now injects shared **germline** (common SNPs + pathogenic predisposition) **only for
tumour-only** assays. Rationale: with a matched normal, germline is subtracted upstream, so a
realistic tumour-normal *somatic* call set is germline-free — and `classify` (per §3.1) trusts that
filter. Previously injecting germline into tumour-normal pairs made `classify` treat shared common
germline as shared rare somatic, which flipped independent pairs to RELATED. The germline-confounding
scenario is therefore inherently a **tumour-only** concern, matching §3.1. Hotspots (real somatic
events) are still injected in both assays. Example fixtures regenerated accordingly (the
tumour-normal `related` example now has no germline section; `germline_confounded` is tumour-only).

---

## 2026-06-02 — Phase 4 (copy-number concordance)

### `scoring/copynumber.py` — a separate, supporting channel

`copy_number_concordance(segments_a, segments_b, *, config) -> CopyNumberMetrics`. **Never** feeds
the mutation Bayes factor (`score_pair` has no CN input — separation enforced by construction, since
the two signals are correlated and double-counting fabricates confidence, §2.5).

Method: fix-bin the genome (`cn_bin_size`, default 1 Mb), assign each bin the log2 of the segment
over its midpoint per sample, then over bins covered in *both* samples compute:
- **Pearson** and **Spearman** correlation of binned log2 ratios;
- **altered-bin-weighted** correlation (weights = `max(|log2_a|, |log2_b|)`) so the flat baseline
  doesn't dominate — this is the discriminating statistic;
- **Jaccard** of *concordant* gains/losses at `cn_log2_threshold` (intersection = same-direction
  altered bins, union = bins altered in either);
- **shared breakpoints** = internal segment junctions coinciding within `cn_breakpoint_window`
  (default 10 kb), excluding outermost coverage edges. Surfaced prominently (focal coincident
  breakpoints are strong, hard-to-fake evidence).
- A qualitative `ConcordanceLevel` (HIGH / MODERATE / LOW / NA) from corr + Jaccard + shared
  breakpoints (>=3 shared breakpoints alone -> HIGH).

### Simulator CN model upgraded (needed for meaningful separation)

The previous one-segment-per-chromosome model gave only ~22 independent values, so independent
pairs showed spurious moderate correlation. Replaced with a **profile model**: each chromosome
(approx GRCh38 lengths) gets 0-2 internal breakpoints and per-segment log2 levels (mostly neutral,
occasional +/-0.5-0.7). **Related** pairs share one CN skeleton (same breakpoints + levels) with
small per-sample jitter (sigma=0.05); **independent** pairs draw disjoint profiles. This also makes
the shared-breakpoint signal demonstrable in the example reports.

### Separation (20 simulated pairs/condition)

| Condition   | median Pearson | median shared breakpoints | levels                  |
|-------------|----------------|---------------------------|-------------------------|
| related     | 0.987          | 21                        | HIGH x20                |
| independent | -0.002         | 0                         | LOW x17, MODERATE x3    |

Related never reads LOW; independent never reads HIGH (a few borderline MODERATE from chance
altered-bin overlap, which is honest). Fixtures regenerated with the new CN profiles.

---

## 2026-06-02 — Phase 5 (report & compare)

### `report/html.py` — self-contained single-file report

Pure stdlib + f-strings + hand-rolled inline SVG (no Jinja2, no matplotlib) so the same renderer
runs on the CLI and in the browser (Pyodide). Output is one file with inline CSS and inline SVG —
no external resources (test asserts no `src="http`, `href="http`, `<link>`, or `<script src>`).
Sections follow §6 order; shared table sorted by `w_v` descending; genome-wide log2 track drawn as
aligned per-chromosome SVG bands (gain red / loss blue / neutral grey). The clinical disclaimer and
the germline "shared by construction" caveat are embedded; reference provenance (name + version)
appears in the header and methods.

- `result.json` = `PairResult.model_dump_json(indent=2)` — round-trips (the pipeline interface, §6).
- `report/pdf.py` — optional, lazy-imports weasyprint; raises a clear actionable error if absent;
  `compare` downgrades a `--format pdf` request to a warning rather than crashing.

### `clonalkin compare` wired end-to-end (§7)

Reads MAF/VCF (format inferred from extension) + optional `.seg`, loads the reference (`--reference`
parquet, else the bundled fallback; `--reference none` also → bundled), classifies, scores, attaches
CN concordance, and writes `report.html` / `result.json` / `report.pdf` per `--format`. `--gnomad`
external annotation is accepted but deferred to Phase 8 (a notice is printed; `pop_af` from the input
is used meanwhile).

### Example reports (committed under `data/examples/*/`)

| Example             | assay        | verdict       | P(related) | note                                       |
|---------------------|--------------|---------------|------------|--------------------------------------------|
| related             | tumor-normal | RELATED       | 1.000      | BF~1e33, CN HIGH, ~shared breakpoints       |
| independent         | tumor-only   | INDEPENDENT   | 0.028      | CN LOW                                      |
| low_power           | tumor-only   | INDETERMINATE | 1.000      | **gate overrides**: only 2 informative (<3) |
| germline_confounded | tumor-only   | INDETERMINATE | 0.089      | shared germline+hotspots excluded; not RELATED |

`low_power` is the key honesty demonstration: posterior is 1.000 yet the verdict is INDETERMINATE
because only 2 informative variants clear the panel — the power gate refuses to manufacture
confidence (§2.4).

---

## 2026-06-02 — molpath.tools design sync

Aligned clonalkin with the molpath.tools suite (read `../molpath/CLAUDE.md` and
`../molpath/molpath-design/molpath.css`).

- **Report restyled** to the molpath design language: `--mp-*` steel-blue token palette, JetBrains
  Mono, `.mp-panel` cards, `.mp-eyebrow` labels, verdict mapped to `.mp-alert-success` (related) /
  `.mp-alert-info` (independent) / `.mp-alert-warning` (indeterminate), `CK` brand mark, posterior
  bar, and the shared footer disclaimer + "Part of molpath.tools" link.
- **Self-containment preserved over fidelity.** The other molpath apps load JetBrains Mono from
  Google Fonts via `<link>`; the clonalkin CLI report deliberately does **not** — it is a
  downloadable patient-genomic artifact that must render offline and not phone home. We reference
  the JetBrains Mono *family name* (monospace fallback) and inline a `--mp-*` token subset. The only
  external reference is the molpath.tools brand *hyperlink* in the footer (navigational, not an
  auto-loaded resource); the self-containment test now asserts exactly that (no `<link>`/`<script>`/
  `src="http"`/`@import`, sole external href = molpath.tools). The served web demo (Phase 7) will
  link the canonical `molpath.css` + fonts like the other apps.
- **Disclaimer wording** harmonised to the suite's footer voice while keeping the spec's verbatim
  "Not a validated IVD" (§1).
- **Vendored** `molpath-design/molpath.css` → `web/frontend/molpath.css` (manual sync per the
  molpath architecture) for the Phase-7 web demo, with a note recording its origin.
- **Homepage registry**: added a `clonalkin` entry to `molpath-homepage/src/data/tools.ts`
  (category "Cancer genomics", kind "both", no live URL yet). That is a separate git repo — the
  edit is left **uncommitted** there for review.

---

## 2026-06-02 — Phase 6 (batch / HPC)

### Shared pipeline + `clonalkin batch`

Factored the single-pair flow into `pipeline.py` (`read_sample` → `compare_samples` →
`write_outputs`, plus `load_reference_or_bundled`), now shared by `compare` and `batch` so they
cannot drift. `batch.py` runs a TSV manifest (one pair per row): required `pair_id, sample_a,
sample_b`; optional `seg_a, seg_b, assay, genome, reference` (relative paths resolve to the manifest
dir; assay/genome/reference fall back to batch-level defaults).

- **Embarrassingly parallel** via `ProcessPoolExecutor` (`--jobs`, 0 = all CPUs); `jobs<=1` runs
  serially. Per-process `lru_cache` loads each reference table once per worker.
- **Resumable**: a pair whose `out/<pair_id>/result.json` exists is skipped unless `--force`.
- **Never crashes on one bad pair**: each pair is wrapped; failures are recorded (status `failed`
  with message) and the run continues. Row-level problems (missing assay/genome, bad paths) are
  per-pair failures, not fatal.
- **Status log** `batch_status.tsv` (pair_id, status, verdict, posterior, message) written in
  **manifest order** regardless of completion order.
- **Exit codes** (CLI): 0 = no failures, 1 = ≥1 pair failed, 2 = manifest/setup error (`BatchError`:
  missing file, missing required column, no rows, duplicate `pair_id`).

### GOTCHA fixed — non-deterministic report row order across processes

The parallel-vs-serial test caught it: `result.json` differed between `--jobs 1` and `--jobs 2` for
the same pair. Cause: shared/private rows were built from **set** intersections, and Python's `str`
hash randomisation (`PYTHONHASHSEED`, which differs per worker process) made set iteration order
differ; combined with **tied weights** (all rare variants share `f_v = f_min`, so equal `w_v`), the
`sort(key=weight)` left ties in a process-dependent order. The Bayes factor was unaffected
(sum/product are commutative), but the serialised report was not reproducible.

Fix: iterate keys in `sorted()` order and sort every evidence list by `(-weight, key)` (a stable
total order). `result.json` is now byte-identical regardless of worker count — verified by
`test_parallel_matches_serial`. This matters for the project's reproducibility contract; worth
remembering for any future set-derived ordering.

---

## 2026-06-02 — Phase 7 (client-side web demo)

### VERIFIED: polars *is* available in Pyodide (assumption corrected)

The spec said to verify polars-under-Pyodide first. Ran Pyodide 0.27.2 in Node:
**numpy, polars (1.18 wasm wheel), and pydantic v2 all load**. My earlier Phase-1 assumption that
polars wouldn't be available was **wrong** — so the full core, including the polars MAF/SEG parsers,
runs in the browser. No TS/JS parser fork or pre-serialised-JSON workaround is needed.

Then ran the **actual `compare_samples` + `render_html` pipeline inside Pyodide** on the bundled
examples → correct verdicts (related/independent/indeterminate×2). Reproducible via
`web/verify_pyodide.mjs` (Node + Pyodide).

### Architecture: source-mount, not micropip-install

micropip refused our wheel because it re-resolves dependency pins: `numpy>=2.4.6` /
`polars>=1.41.2` aren't satisfiable against Pyodide's bundled numpy 2.x / polars 1.18, and even
`deps=false` validates the *installed* versions against the wheel's `Requires-Dist`. Fix: the app
`loadPackage(["numpy","polars","pydantic"])` (Pyodide's versions) and **mounts the package source**
(`pyodide.unpackArchive(clonalkin_pkg.zip)` → `/home/pyodide`, added to `sys.path`). No metadata,
no version-pin conflicts. (Gotcha: `unpackArchive` needs a `Uint8Array`, not a Node `Buffer`.)

### Deliverables

- `web/frontend/` — `index.html` (molpath design, links `molpath.css` + JetBrains Mono like the
  other apps), `app.js` (Pyodide orchestration; example picker + paste-your-own MAF; report shown
  in an iframe `srcdoc` for CSS isolation), vendored `molpath.css`.
- `web/build.py` — assembles `web/frontend/dist/` (static files + `clonalkin_pkg.zip` of the package
  source + the four synthetic example pairs + `examples/index.json` with per-example assay/genome).
  Output is gitignored; Cloudflare Pages build command = `uv run python web/build.py`.
- `web/verify_pyodide.mjs` — committed reproducible end-to-end check.
- `web/backend/main.py` — optional internal-only FastAPI target (in-memory via `BytesIO`, no disk,
  no content logging, request-size limits, PHI banner). Behind the `web` optional-dependency extra.
- Test `test_web_build.py` proves the bundled source is complete and importable (the browser-load
  property) without needing a browser.

### Privacy posture

All patient data stays in the browser; only code (Pyodide + wheels) and synthetic examples are
fetched from the network. The backend is opt-in, internal-only, and never persists or logs content.

---

## 2026-06-02 — Phase 8 (validation)

### Citations verified (PubMed)

All CLAUDE.md §13 references confirmed via the PubMed connector; the two it left open are resolved:

- **Mutation method clonalkin implements** — Ostrovnaya I, Seshan VE, Begg CB. *Using somatic
  mutation data to test tumors for clonal relatedness.* **Ann Appl Stat. 2015**;9(3):1533-1548.
  doi:10.1214/15-AOAS836 (PMID 26594266).
- **Reference implementation (R Clonality mutation test)** — Mauguen A, Seshan VE, Begg CB,
  Ostrovnaya I. *…update of the Clonality R package.* Bioinformatics. 2019;35(22):4776-4778.
  doi:10.1093/bioinformatics/btz486 (PMID 31198957). This is the exact software to cross-check against.
- CN method: Ostrovnaya et al. Stat Med 2010;29(15):1608-21. doi:10.1002/sim.3866 (PMID 20205270).
- R package (orig.): Ostrovnaya et al. Bioinformatics 2011;27(12):1698-9.
  doi:10.1093/bioinformatics/btr267 (PMID 21546399).
- EC+ovarian anchor: Anglesio MS et al. *Synchronous endometrial and ovarian carcinomas: evidence
  of clonality.* JNCI 2016;108(6):djv428. doi:10.1093/jnci/djv428 (PMID 26832771).
- Lung anchor: Girard N et al. Chest 2009;137(1):46-52. doi:10.1378/chest.09-0325 (PMID 19376842).

The report's reference list (`report/html.py`) was updated with these verified citations + DOIs and
the "to be verified" hedge removed.

### R `Clonality` cross-check — DEFERRED (no R in this environment)

R / Bioconductor `Clonality` is not installed here, so the numeric cross-check could not be run.
Status and harness recorded for when R is available:

- **Target**: `Clonality` mutation test (Mauguen 2019 update of Ostrovnaya 2015 AAS). Our
  `scoring.mutations` is an **Ostrovnaya-style** marginal-likelihood Bayes factor with a latent
  truncal-sharing parameter ψ integrated over a Beta prior and per-locus coincidence
  `a = f_v/(2−f_v)`; it is faithful to the *structure* of the AAS-2015 method but is **not** a
  bit-exact reimplementation. Expect rank-agreement and same verdicts; constants (ψ prior, exact
  marginal-frequency estimation) are the knobs to reconcile.
- **Harness**: feed identical inputs — for each pair, the shared/private somatic key sets and their
  per-locus `f_v` (export from `score_pair`/the frequency table) → R `Clonality` mutation test →
  compare log-BF rank correlation and verdict concordance; record agreement/divergence here.

### Calibration (synthetic) — recap

Phase-3 calibration (bundled table, 40 pairs/condition): related→RELATED (P≈1.0),
independent→INDEPENDENT (P≈0.028), confounded-independent (germline + 2 hotspots)→INDETERMINATE
(P≈0.052, never RELATED). Explainable and rigorous layers rank-agree (Spearman > 0.8). Power gate
overrides a high posterior when < `min_informative` informative variants (the `low_power` example:
P=1.000 but INDETERMINATE).

### Real-data validation on AACR GENIE v18

Built a **real frequency table from the full GENIE mutations export** (200,292 samples, 998,177
variant keys, 884,625 AA changes, 19 hotspots; 15 s). This addresses the bundled-table caveat —
posteriors now vary per-pair on actual variant rarity. Scored same-panel two-sample patient pairs,
stratified by broad CANCER_TYPE concordance (reproducible: `scripts/genie_validation.py`).

| Stratum (≈300/arm)                | median P | mean P | independent (P≤.05) | indeterminate |
|-----------------------------------|----------|--------|---------------------|---------------|
| same broad cancer type            | 1.000    | ~0.90  | ~1%                 | ~25%          |
| different broad cancer type       | 1.000    | ~0.71  | ~7–9%               | ~35%          |

**Interpretation.** Both strata skew related because GENIE same-patient multi-samples are
*predominantly clonally related* (repeat biopsy / primary + metastasis), and a cross-site metastasis
is frequently relabelled with a different CANCER_TYPE — so the label is **not** clonal ground truth.
The method nonetheless **discriminates in the right direction**: different-type pairs get a markedly
lower mean posterior (0.71 vs 0.90) and ~10× more independent calls. Shared variants driving related
calls are overwhelmingly **non-hotspot** (mean shared-hotspot count 0.1–0.3), i.e. genuinely shared
rare somatic variants — exactly the intended signal.

Illustrative pairs (GENIE de-identified IDs):
- **Related, P=1.000** — Glioma/Glioma, 311 shared / 31 private (one tumour sampled twice).
- **Related, P=1.000** — NSCLC (metastasis) + **Cancer of Unknown Primary**, 180 shared → resolves
  the CUP as the lung cancer's metastasis. A textbook clonalkin use case.
- **Independent, P=0.012** — NSCLC + Bladder Cancer (both primary), **0 shared / 79 private**.
- **Independent, P≈0.018–0.020** — Colorectal + CNS; CUP + Endometrial; **0 shared**.

So on real data the method calls overwhelming shared-variant pairs related (correct) and zero-shared
cross-organ pairs independent (correct), with honest indeterminates in between.

### Known limitations (consolidated)

1. **No clean ground truth for accuracy** — synthetic calibration is exact; GENIE has only weak
   semi-labels (CANCER_TYPE ≠ clonal status). A labelled clinical series is needed for sensitivity/
   specificity.
2. **R `Clonality` numeric cross-check still pending** (no R here). Our BF is Ostrovnaya-*style*,
   not bit-exact.
3. **Coverage denominator** — `f_v` uses cohort size N, not panel-aware per-locus coverage; inflates
   rarity for off-panel loci (Phase-2 TODO; needs GENIE assay/coverage tables).
4. **Small panels are underpowered** — few informative variants → the power gate returns
   INDETERMINATE (by design); shared moderate-frequency drivers carry more weight when private
   counts are tiny.
5. **Indel left-alignment** is reference-free (trim only); relies on uniform calling of both samples
   (Phase-1 caveat).
6. **Differential coverage between samples** (the "private" trap) is only partially mitigated; the
   README recommends uniform calling and same-panel comparison (as enforced in the GENIE validation).
7. **CHIP / germline flagging** depends on input annotation (gnomAD AF, gene membership); tumour-only
   without population AF leans on the bundled known-variant lists.
8. Verdict thresholds (0.95 / 0.05) are **report-only**, not clinically validated cutoffs.

---

## 2026-06-03 — Pan-cancer real-data clonality survey (AACR GENIE v18, MSK-IMPACT)

Extended the Phase-8 GENIE validation to a per-cancer-type survey, restricted to **MSK-IMPACT**
panels (deep, uniform coverage) and **same-panel** same-patient pairs (so private calls are not just
coverage differences). Scored with the full GENIE frequency reference (200k samples). Reproducible:
`scripts/genie_clonality_hunt.py`. A parser robustness fix came out of this run (GENIE encodes
missing counts as `-1`; the MAF/VCF parsers now map negative sentinels to `None`).

### Verdict distribution by tumour type (≤500 same-panel pairs/type)

| Cancer type                 |   n | related% | independent% | indeterminate% |
|-----------------------------|----:|---------:|-------------:|---------------:|
| Non-Small Cell Lung Cancer  | 456 |       62 |          **9** |             29 |
| Endometrial Cancer          |  99 |       84 |          **5** |             11 |
| Colorectal Cancer           | 305 |       85 |            3 |             12 |
| Melanoma                    | 105 |       84 |            3 |             13 |
| Bladder Cancer              | 476 |       91 |            1 |              8 |
| Pancreatic Cancer           | 166 |       66 |            1 |             33 |
| Prostate Cancer             | 287 |       67 |            1 |             32 |
| Breast Cancer               | 463 |       76 |            0 |             24 |
| Glioma                      | 249 |       74 |            0 |             26 |
| Ovarian Cancer              |  65 |       60 |            0 |             40 |

### Findings

1. **Same-patient, same-type pairs are predominantly RELATED (60–91%)** — expected, since repeat
   sampling of one cancer (primary + metastasis / recurrence) dominates multi-sampling. The method
   does not over-call independence.
2. **The independent fraction is highest exactly where multiple primaries are a known clinical
   entity**: **lung (~9%)** — field cancerisation / multiple primary lung cancer — and
   **endometrial (~5%)** — multifocal / synchronous disease. This matches the §1 motivating
   scenarios and is a non-trivial, biologically-aligned signal.
3. **The indeterminate fraction tracks tumour mutational burden / panel informativeness**: high in
   low-TMB types (ovarian 40%, pancreatic 33%, prostate 32%), low in high-TMB types (bladder 8%,
   CRC 12%). This is the **power gate behaving correctly** — it refuses to decide when too few
   informative variants clear the panel, rather than guessing.
4. **Independent calls are corroborated by driver discordance.** Every per-type independent exemplar
   carried **mutually-exclusive driver genes** between the two tumours (e.g. lung EGFR vs KRAS,
   ALK/ROS1 vs RET). That is biological evidence of independence beyond the unreliable clinical
   label — so these are not circular re-statements of the label.

### Lung deep-dive (the §1 headline scenario)

All MSK-IMPACT NSCLC same-panel pairs (n=1,791; 1,634 scored): **1,036 related / 443 indeterminate /
155 independent**. The 155 independent pairs are candidate **second primary lung cancers**. The
canonical example — two LUAD *primaries*, one **EGFR**-mutant and one **KRAS**-mutant (mutually
exclusive lung-adeno drivers, so clonally impossible) — scores 0/61 shared → **INDEPENDENT
(P=0.016)**, directly reproducing Girard et al. (Chest 2009, the paper clonalkin cites). A
primary + metastasis from the same patient/panel scores **RELATED (P=1.000, BF≈1e178)**. So on
identical inputs the tool separates a second primary from an intrapulmonary metastasis — the exact
clinical decision the tool targets. (Reports rendered ad hoc; not committed — real-patient-derived.)

### Caveats specific to this survey

- **No clonal ground truth**; the labels (CANCER_TYPE / primary-vs-met) are not clonal status. The
  driver-discordance corroboration is the strongest available independent evidence.
- The "**0% independent**" types here (breast, glioma, ovarian) reflect *this same-type same-patient
  slice* being dominated by genuinely related pairs — **not** a method limitation. The classic
  independent breast scenario (contralateral primaries) was not specifically targeted and would
  require pairing across laterality.
- Tumour-only, GRCh37, full-cohort `f_v` (the panel-aware coverage caveat still applies).

---

## 2026-06-03 — Breast experiment: contralateral / independent primaries

The public GENIE release has **no laterality field**, so true contralateral pairs can't be selected
directly. Two proxies were used on MSK-IMPACT same-panel breast pairs: (a) **sample-type** —
Primary-Primary pairs are enriched for bilateral/multifocal independent primaries, Primary-Metastasis
for clonally related; (b) **histology** in `CANCER_TYPE_DETAILED` — a pair that is one **IDC**
(ductal) and one **ILC** (lobular) is very likely independent.

### Sample-type stratification

| Stratum                       |   n | related | independent | indeterminate | median P |
|-------------------------------|----:|--------:|------------:|--------------:|---------:|
| Primary-Primary               | 204 |     54% |        ~0%  |          45%  |     1.00 |
| Primary-Metastasis            | 295 |     77% |         1%  |          22%  |     1.00 |

Primary-Primary pairs are **less related and far more indeterminate** than Primary-Metastasis — the
right direction (they are more ambiguous and less often a clear metastasis). Few are *confidently*
independent, for two honest reasons: most "two Primary breast samples" are re-samples of the **same**
tumour (genuinely related), and breast's **low mutational burden** underpowers many pairs → the power
gate returns INDETERMINATE rather than guessing.

### Histology signal — the cleaner test (evidence level)

| Pairs                              |   n | **0-shared somatic** | verdicts                                  |
|------------------------------------|----:|---------------------:|-------------------------------------------|
| **IDC vs ILC (discordant histo.)** |  13 |              **77%** | 23% related, 69% indeterminate, 8% indep. |
| same histology (concordant)        | 276 |               **6%** | 71% related, 29% indeterminate, ~0% indep.|

This is the striking finding: at the **evidence** level the method tracks the biology almost
perfectly — discordant-histotype pairs share **zero** somatic variants 77% of the time vs 6% for
concordant pairs (different histotype ⇒ no shared clonal ancestry). The *verdict* is appropriately
conservative: most discordant pairs are INDETERMINATE (breast low TMB → too few informative variants
for a confident call), but the well-powered ones are correctly INDEPENDENT.

**Exemplar (rendered report):** GENIE-MSK-P-0020551 — two Primary breast tumours, one **ILC** and one
**IDC**, **0 shared / 41 private**, discordant drivers incl. **CDH1** (the lobular hallmark) →
**INDEPENDENT (P=0.023)**. The breast analogue of the lung EGFR-vs-KRAS case.

### Takeaways

1. The method's **evidence** (shared-variant count) cleanly separates independent from related breast
   pairs by histology (0-shared 77% vs 6%).
2. The **power gate is the right behaviour on low-TMB breast**: it returns INDETERMINATE when too few
   markers exist rather than over-calling — exactly what a pathologist needs ("the panel can't tell").
   It would benefit most from a larger panel / WES on these tumours.
3. Without a laterality field, ground truth is still a proxy; histology + driver + zero-sharing
   triangulate the genuine independent primaries (e.g. the ILC/IDC case).
