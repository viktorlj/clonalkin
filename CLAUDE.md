# CLAUDE.md — `clonalkin`

> **Working name:** `clonalkin` (clonal **kin**ship between two tumours). Rename freely — it
> appears only in `pyproject.toml`, the package dir, and the CLI entrypoint. This is the next
> tool in the **molpath.tools** family (cf. Tumor Likelihood Tool, the two-hit TSG tool).

This file is the durable contract for the project. Read it fully before writing code. Keep it in
sync as decisions change. Maintain `logbook.md` (chronological narrative of what was done and why)
and `findings.md` (validated conclusions, benchmark numbers, gotchas) alongside it, per the usual
convention.

---

## 1. What this tool does

A patient has **two tumours** and we don't know how they relate:

- **Clonally related** — one is a metastasis/recurrence of the other (shared origin), **or**
- **Independent primaries** — two separately arising cancers.

This distinction changes staging and treatment (e.g. second-primary lung cancer vs intrapulmonary
metastasis; synchronous endometrial + ovarian carcinoma; multifocal/contralateral breast;
Lynch-associated multiple primaries). The question is routinely answerable from **panel
sequencing** if done carefully.

`clonalkin` takes the variant calls from two tumour samples of the same patient and produces a
**decision-support report** answering: *do these two tumours share a clonal origin?* It quantifies
the evidence, lists the shared and private variants driving the conclusion, and is explicit about
the two things that wreck naive comparisons:

1. **Germline variants** — shared by *every* pair of samples from one patient by construction, and
   especially dangerous in **predisposition syndromes** (Lynch/MMR, *TP53*/Li-Fraumeni, *BRCA1/2*,
   *APC*) where a pathogenic germline allele sits in both tumours and masquerades as clonal evidence.
2. **Recurrent hotspots** — *KRAS* G12D, *BRAF* V600E, *PIK3CA* E545K, *TP53* R175H etc. arise
   *independently* in unrelated tumours often enough that "they both have it" is weak evidence. The
   scoring weights every shared variant by how surprising it is.

**Two delivery targets, one core:**
- **CLI** for the HPC bioinformatics pipeline (batchable, JSON sidecar, reproducible). Primary.
- **Web demo** for teaching/showcasing. Privacy-first (see §9). Secondary.

> **Disclaimer to embed in every report and the README:** research / decision-support only. Not a
> validated IVD. Output must be interpreted by a molecular pathologist in clinical context and
> requires local validation before any clinical use.

---

## 2. Scientific method (read this carefully — it's the whole point)

### 2.1 The core idea
If two tumours descend from a common ancestral cell, they will share the somatic mutations that
were present in that ancestor (the "trunk"). The strength of evidence from a shared mutation is
**inversely related to how often that mutation occurs by chance**: a shared rare passenger is strong
evidence; a shared canonical hotspot is weak. This is the Ostrovnaya/Begg framework (refs in §13);
we implement it in Python rather than depending on the R `Clonality` package, and cross-validate
against it.

### 2.2 Variant background frequency `f_v`
For each candidate somatic variant `v`, define `f_v ∈ (0,1)`: the probability that an arbitrary
tumour (of the relevant context/panel) **independently** carries that exact variant.

- Estimate from a **reference cohort** — default **AACR GENIE** (you already use GENIE v18 for the
  Tumor Likelihood and TOO tools; reuse that export). `f_v ≈ (#samples with v) / (#samples with
  adequate coverage at the locus)`, with Laplace/Jeffreys smoothing.
- Resolve at multiple granularities and fall back: exact `(chrom,pos,ref,alt)` → same codon/AA
  change → gene-level mutation rate. Hotspots inherit large `f_v` automatically.
- Variants unseen in the reference get a **floor** `f_min` (config; default ~1e-4–1e-5, optionally
  refined by trinucleotide-context background rate × locus). Unseen ≈ rare ≈ informative — but cap
  the per-variant weight so a single dubious call can't dominate.

### 2.3 Hypotheses and per-variant evidence
- `H_R`: clonally related (common ancestor).  `H_I`: independent primaries.

After harmonisation (§5) we have somatic sets `M_A`, `M_B`; shared `S = M_A ∩ M_B` (exact,
post-normalisation); private `P_A`, `P_B`.

**Explainable layer (default, always shown).** Each shared variant contributes an additive
log-weight:

```
w_v = log( theta / f_v )          # theta ~ P(a truncal clonal mutation is shared | H_R), default 0.9
S_explain = sum_{v in S} w_v
```

Rare shared variant → large positive `w_v`. Hotspot (`f_v` large) → ~0 or negative. This is the
column users actually read in the report ("why did it decide this").

**Rigorous layer.** Implement the **Ostrovnaya et al. 2015 marginal likelihood / LRT** faithfully
(it models both shared *and* private counts against the background frequency distribution, not just
shared). Produce a Bayes factor `BF = L(H_R)/L(H_I)`. Treat §2.3-explainable as the interpretable
approximation; the rigorous layer is the number that drives the verdict. **Cross-check**: on the
same inputs the two should rank-agree, and `BF` should match the R `Clonality` package within
tolerance — record this in `findings.md`.

**Posterior.** With prior `π = P(H_R)` (config; default 0.5, but allow scenario priors, e.g. lower
for two histologically distinct sites):

```
P(H_R | data) = BF * pi / ( BF * pi + (1 - pi) )
```

### 2.4 Verdict and the honest "indeterminate"
Defaults (tunable, report-only — **not** clinical cutoffs):
- `P ≥ 0.95` → *Supports clonal relationship*
- `P ≤ 0.05` → *Supports independent primaries*
- otherwise → *Indeterminate*

**Hard gate:** if the number of *informative* variants (shared + private after germline/hotspot
handling) is below `min_informative` (config), return **Indeterminate — insufficient power**
regardless of `P`, and say so plainly. Panels are small; for many pairs the correct answer is "the
data can't tell." Report the count and a crude power note. Never manufacture confidence.

### 2.5 Copy number concordance (`.seg`, optional)
Treated as **separate, supporting** evidence — *do not* naively multiply into the mutation BF (the
two signals are correlated; double-counting fabricates confidence). Parse the seg, bin the genome
(gene-level over the panel, or fixed bins), and report:
- Correlation (Pearson + Spearman) of binned log2 ratios, and a version weighted toward altered bins.
- **Jaccard** of called gains/losses at a log2 threshold (config, e.g. ±0.3).
- **Shared breakpoints** within a position window — focal breakpoints coinciding to the base are
  strong, hard-to-fake evidence; surface these prominently.
Summarise as a qualitative CN concordance level (high / moderate / low) and weave into the
narrative. An *optional* combined heuristic may exist behind a flag, off by default.

### 2.6 Direction (which is the primary?) — exploratory only
If related, the lineage with fewer private/ancestral-looking mutations and the VAF structure can
*suggest* primary vs metastasis, but this is fragile on panels. Offer as a clearly-labelled
exploratory note, never a headline.

---

## 3. The confounders, as code-level requirements

These are non-negotiable behaviours, not nice-to-haves:

1. **Germline must be removed from the somatic test and reported separately.**
   - Matched-normal available (tumour-normal MAF, or VCF with a normal sample) → trust the somatic
     filter.
   - **Tumour-only** → flag likely-germline by population AF (gnomAD POPMAX above threshold, config
     default ~0.001) and known germline status; **exclude from scoring**.
   - Always show a dedicated **Germline / predisposition** report section listing any P/LP germline
     variants (ClinVar / known syndrome genes) with the explicit statement: *shared by construction,
     does not count as evidence of clonal relatedness.*
2. **Hotspots** are not excluded but are down-weighted via `f_v`, and flagged in the shared table.
3. **CHIP**: in tumour-only data, clonal-haematopoiesis variants (*DNMT3A*, *TET2*, *ASXL1*, *PPM1D*,
   *JAK2*, *TP53* in blood, …) can appear "shared" because both tumours are contaminated by the same
   blood. Flag low-VAF variants in CHIP genes and offer to exclude.
4. **The "private" trap — differential coverage.** A variant called only in A may simply be
   *undercovered or unfiltered* in B, not truly absent. If depth columns are available (MAF
   `t_depth`/`t_ref_count`/`t_alt_count`, or VCF FORMAT DP/AD), check the locus in the other sample
   before calling a variant truly private; otherwise emit a caveat. Differential calling between
   samples (different callers/filters) is the most common artefact — README must recommend uniform
   calling.
5. **Indel/MNV representation.** Left-align and normalise (bcftools-norm semantics) **before**
   matching, or true shared indels will be missed.

---

## 4. Architecture

Monorepo, single source of truth in a pure-Python core that both the CLI and the web demo call.

```
clonalkin/
├── CLAUDE.md  BOOTSTRAP_PROMPT.md  README.md  logbook.md  findings.md
├── pyproject.toml                      # uv-managed, src layout
├── src/clonalkin/
│   ├── models.py                       # pydantic v2 domain models (Variant, Sample, PairResult, ...)
│   ├── io/  vcf.py  maf.py  seg.py  normalize.py
│   ├── reference/  frequencies.py  build.py     # GENIE-derived f_v lookup + builder
│   ├── classify.py                     # germline / somatic / CHIP / hotspot tagging
│   ├── scoring/  mutations.py  copynumber.py  combine.py
│   ├── report/  html.py  pdf.py  templates/      # self-contained single-file HTML
│   ├── simulate.py                     # synthetic related/independent pairs
│   └── cli.py                          # typer app
├── web/   backend/ (FastAPI)  frontend/          # see §9 — prefer client-side
├── notebooks/  *.py                    # marimo only (never Jupyter)
├── tests/  test_io_*.py test_scoring_*.py test_classify_*.py data/
└── data/examples/                      # synthetic demo pairs (safe to publish)
```

**Hard rule:** `src/clonalkin/` (everything except `report.pdf` and `web/backend`) must be **pure,
side-effect-free, and import-light** so it runs identically on the HPC (CLI) and in the browser
(Pyodide). Keep the numeric hot path on **numpy** (Pyodide-friendly); use **polars** for tabular
I/O on the CLI side. Verify polars-under-Pyodide early; if it's heavy, keep parsers thin enough to
swap for a JS/Pyodide parser in the web build. Record the decision in `findings.md`.

---

## 5. Inputs

Accept either as the per-sample variant source:
- **MAF** (preferred when available — implies somatic filtering done; standard GDC/Broad columns:
  `Hugo_Symbol, Chromosome, Start_Position, Reference_Allele, Tumor_Seq_Allele2, HGVSp_Short,
  Variant_Classification, t_depth, t_alt_count, ...`).
- **VCF** (single- or multi-sample; SnpEff/VEP/ANN annotations parsed if present). Must normalise.

Optional copy number: **`.seg`** (IGV/GISTIC: `ID, chrom, loc.start, loc.end, num.mark, seg.mean`).

Capture assay metadata: `--assay tumor-only|tumor-normal`, panel id / BED, caller. These change
germline handling and coverage assumptions and **must appear in the report header**.

Build the genome to GRCh37/38 explicitly (`--genome`); never guess. Reference `f_v` table and gnomAD
must match the build.

---

## 6. Output / report

Three artefacts written to `--out`:
- **`report.html`** — single self-contained file (inline CSS/JS, plots as inline SVG or base64).
  Minimal academic aesthetic consistent with molpath.tools / viktorljungstrom.com.
- **`result.json`** — machine-readable: verdict, posterior, BF, per-variant table with weights,
  CN metrics, all params, software + reference versions. This is the pipeline interface.
- **`report.pdf`** — optional (`--format pdf`), rendered from the HTML.

Report sections, in order:
1. **Verdict banner** — Related / Independent / Indeterminate, posterior `P(H_R)`, BF, and a power
   line (#informative variants).
2. **Evidence summary** — counts: shared somatic, private A, private B; CN concordance level.
3. **Shared somatic variants** table — gene, HGVSp, VAF_A, VAF_B, `f_v`, weight `w_v`, hotspot flag.
   Sorted by `w_v` descending (the strongest evidence at top).
4. **Private variants** (A; B) — collapsible.
5. **Germline / predisposition** — flagged, excluded from scoring, with the explicit caveat text.
6. **CHIP / hotspot caveats**.
7. **Copy number** (if seg) — correlation, Jaccard, shared-breakpoint list, genome-wide log2 track
   for A and B aligned.
8. **Methods & limitations** — model, params, references, the clinical disclaimer.

---

## 7. CLI design (typer)

```
clonalkin compare \
  --sample-a A.maf --sample-b B.maf \
  [--seg-a A.seg --seg-b B.seg] \
  --assay tumor-only|tumor-normal \
  --genome grch38 \
  [--reference genie_freq.parquet] [--gnomad gnomad_af.parquet] \
  [--gnomad-af-threshold 0.001] [--prior 0.5] [--min-informative 3] \
  --out out/ --format html,json[,pdf]

clonalkin batch --manifest pairs.tsv --out-root results/   # cohort/HPC; one row per pair
clonalkin make-reference --genie genie_mutations.txt --panel panel.bed --out genie_freq.parquet
clonalkin simulate --mode related|independent --n-shared 8 --n-private 20 --out sim/   # test data
```

`batch` must be embarrassingly parallel and resumable (skip pairs with existing complete output),
log per-pair status, and never crash the whole run on one bad pair. Exit codes meaningful for
pipeline use. Deterministic given inputs + seed.

---

## 8. Reference frequency table (`make-reference`)

Reuse your GENIE export. Produce a parquet keyed for fast lookup at exact-variant, AA-change, and
gene granularity, storing `count`, `n_covered`, smoothed `f_v`, and a `hotspot` boolean (e.g. recurrence
above a percentile). Record GENIE version and panel intersection in the file metadata; the report
must cite which reference + version produced `f_v`. Allow `--reference none` to fall back to a pure
trinucleotide-context background model (clearly labelled as weaker).

---

## 9. Web demo — privacy first

This is **patient genomic data**. The public demo must not exfiltrate it.

- **Preferred: fully client-side.** Parse and score in the browser (Pyodide running the same core,
  or a thin TS reimplementation of parsing with Pyodide for scoring). Nothing uploaded, nothing
  logged, nothing persisted. Ship only synthetic example pairs from `data/examples/`. Host as a
  static bundle on Cloudflare Pages (consistent with your current hosting).
- **Alternative: FastAPI backend** for an internal/authenticated deployment only — then: in-memory
  only, never write uploads to disk, never log variant content, set aggressive request limits, and
  show a prominent "de-identified / demo data only — do not upload PHI" banner.

Default the repo toward the client-side path; keep `web/backend` as an optional internal target.

---

## 10. Tech stack & conventions

- **Python 3.12+**, **uv** for everything (`uv run`, `uv add`), src layout.
- **polars** (not pandas) for tabular I/O; **numpy** for the numeric core (Pyodide-safe).
- **pydantic v2** for all domain models and config.
- **typer** CLI; **FastAPI** only if the backend target is built.
- **marimo** for exploratory notebooks (`notebooks/*.py`). **Never Jupyter.**
- **ruff** (lint+format), **pyright** or **mypy**, **pytest** (+ `hypothesis` for property tests).
- Reports: lightweight templating (Jinja2 or f-strings), plots as inline SVG or matplotlib→base64;
  PDF via weasyprint or headless print. Keep core deps minimal for Pyodide.
- pre-commit; conventional commits; small reviewable PRs.

---

## 11. Testing & validation

- **Simulation-first** (`simulate.py`): a shared trunk of somatic variants sampled from the GENIE
  frequency distribution + independent private branches with controlled overlap → ground-truth
  *related*; two fully independent draws → ground-truth *independent*. Inject shared germline and
  shared hotspots to confirm they **don't** flip an independent pair to related.
- **Parser unit tests**: multiallelic sites, indel left-alignment, MNVs, VCF from ≥2 callers, MAF
  column variants, seg edge cases (gaps, overlaps, sex chromosomes).
- **Property tests**: score monotonic increasing in #rare shared variants; hotspot sharing yields
  ≈0 weight; germline correctly excluded; `result.json` round-trips.
- **Cross-validation**: run the rigorous scorer and the R `Clonality` package on identical inputs;
  agreement (and any divergence) goes in `findings.md`.
- **Calibration**: over many simulated pairs, the posterior should be well-calibrated; plot it.

---

## 12. Build order (phases)

0. Repo skeleton, `uv` env, models, CI, pre-commit, `simulate` + synthetic examples.
1. IO + normalisation (VCF/MAF/SEG) with tests.
2. `classify` (germline/somatic/CHIP/hotspot) + reference frequency lookup + `make-reference`.
3. Mutation scoring: explainable layer first, then rigorous Ostrovnaya layer; verdict + power gate.
4. CN concordance.
5. Report (HTML → JSON → PDF) + `compare` CLI end-to-end on synthetic data.
6. `batch` for HPC.
7. Web demo (client-side).
8. Validation write-up in `findings.md`; cross-check vs R `Clonality`.

Each phase: tests green, `logbook.md` updated, commit.

---

## 13. References

Verify exact bibliographic details before citing in the report — **do not fabricate**. You have the
**PubMed** and **Scholar Gateway** connectors; use them to confirm/expand. Core methodology:

- Ostrovnaya I, Olshen AB, Seshan VE, Orlow I, Albertson DG, Begg CB. *A metastasis or a second
  independent cancer? Evaluating the clonal origin of tumors using array copy number data.* Stat Med, 2010.
- Ostrovnaya I, Seshan VE, Olshen AB, Begg CB. *Clonality: an R package for testing clonal
  relatedness of two tumors from the same patient based on their genomic profiles.* Bioinformatics, 2011.
- Ostrovnaya I, Seshan VE, Begg CB. *Using somatic mutation data to test tumors for clonal
  relatedness.* (mutation-based likelihood method) — confirm year/journal via PubMed.
- Begg CB, Ostrovnaya I, et al. — several applications (contralateral breast, multiple primaries);
  confirm specific citations as needed.

Clinical scenario anchors (confirm before citing):
- Girard N, et al. — comprehensive histologic assessment to separate multiple lung primaries from
  metastases (Am J Surg Pathol).
- Synchronous endometrial + ovarian carcinoma clonality (Anglesio et al. / Schultheis et al., JNCI
  2016 — confirm which) — directly relevant given your EC subtyping work.

Resources: AACR GENIE (frequencies), gnomAD (germline AF), ClinVar/OncoKB/CIViC (annotation),
COSMIC (hotspots). For the "is this even decidable" framing, mutational-signature concordance
(COSMIC SBS) is a possible **future** secondary line — panel data is usually too sparse; note as
out-of-scope for v1.
