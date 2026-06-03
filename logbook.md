# logbook.md — clonalkin

Chronological narrative of what was done and why. Newest entries at the bottom.

---

## 2026-06-02 — Phase 0 (skeleton & test data) + Phase 1 (IO & normalisation)

**Objective.** Bootstrap the project per `CLAUDE.md` §12 phases 0–1: repo skeleton, domain models,
synthetic data generator, CLI scaffold, and the full variant I/O + normalisation layer with tests.
Stop after Phase 1 for review.

**Approach.** TDD throughout for logic-bearing code (normalisation, parsers, simulator); pydantic
models and stubs treated as scaffolding. Built in dependency order (`normalize` → `maf`/`vcf`/`seg`
→ `simulate` → `cli`), which interleaves the two phases naturally since `simulate` depends on the
writers and `normalize`.

**What was built.**

- **Project setup.** `uv init --package` (src layout). `pyproject.toml`: runtime deps
  `numpy, polars, pydantic>=2, typer`; dev `ruff, pyright, pytest, hypothesis`. Configured ruff
  (E/F/I/UP/B/C4/SIM/RUF, line-length 100), pyright (standard mode), pytest (`filterwarnings=error`).
  Console entrypoint `clonalkin = clonalkin.cli:app`. README with the §1 not-IVD disclaimer.
  `.pre-commit-config.yaml` (ruff + hygiene + large-file guard) and a GitHub Actions CI workflow
  (uv sync → ruff → ruff format --check → pyright → pytest). `.gitignore` extended to block large
  genomic data / built reference parquets / caches.
- **`models.py`.** Pydantic v2 containers: `Genome`, `AssayType`, `VariantOrigin`, `Verdict`,
  `ConcordanceLevel` (all `StrEnum`); `Variant` (canonical coords + key + annotation + depth +
  `pop_af` + origin/hotspot/clinsig, with `effective_vaf` and origin-flag properties); `CopySegment`;
  `SampleVariants`; `ScoringConfig` (all §2/§3 tunables with sane, report-only defaults);
  `EvidenceRow`, `CopyNumberMetrics`, `Provenance`, `PairResult`.
- **`io/normalize.py`.** Anchor-free parsimony trimming → canonical key. (Details + the
  left-alignment caveat in `findings.md`.)
- **`io/maf.py`, `io/vcf.py`, `io/seg.py`.** polars for MAF/SEG (tabular), stdlib line-parsing for
  VCF (`##` headers + per-sample FORMAT aren't rectangular). MAF/VCF indel coordinate conventions
  reconciled so a deletion called in either format collapses to one key. Multiallelic VCF split per
  ALT; SnpEff `ANN` + VEP `CSQ` annotation parsing; AD/DP → depth/VAF. Round-trip writers for all
  three formats.
- **`simulate.py`.** `simulate_pair` (related/independent + injected germline/pathogenic/hotspot
  confounders, deterministic) and `write_pair` (MAF/VCF + SEG + `truth.json`). Generative model
  documented in `findings.md`.
- **`cli.py`.** typer app: `simulate` fully wired; `compare`, `batch`, `make-reference` scaffolded
  with the documented option surface and a clear `NotImplementedError`. `--version`, `--help`.
- **Stubs.** `classify.py`, `reference/{frequencies,build}.py`, `scoring/{mutations,copynumber,
  combine}.py`, `report/{html,pdf}.py` — typed signatures + docstrings + `NotImplementedError`.
- **Examples & fixtures.** `data/examples/{related,independent,low_power,germline_confounded}` and
  `tests/data/related_small`, the latter guarded by `test_fixtures.py`.

**Results.** 51 tests pass; `ruff check` clean; `ruff format --check` clean; `pyright` 0 errors.
Test coverage spans: normalisation (incl. hypothesis property test, scoped to the
representation-invariant regime), MAF/VCF/SEG parse + round-trip + cross-format indel matching,
simulator invariants (trunk sharing, independent disjointness, shared confounders, determinism,
disk round-trip), CLI smoke, and fixture/truth consistency.

**Interpretation.** The matching foundation is sound for the realistic uniform-calling case; the
honest limitation (no reference-FASTA left-alignment for repeat-context indels) is documented and
test-scoped rather than papered over. The simulator gives controlled ground truth with the two key
confounders (shared germline, shared hotspots) baked in, so Phase 3 can prove they don't flip an
independent pair.

**Next steps.** Await review. Then Phase 2: `classify` (germline/somatic/CHIP/hotspot) + `f_v`
frequency lookup + `make-reference` + bundled fallback table (must recognise the simulator's
`_PATHOGENIC`/`_HOTSPOTS` loci end-to-end). Also: verify polars-under-Pyodide before the web phase.

---

## 2026-06-02 — Phase 2 (classification & reference frequencies)

**Objective.** Implement variant classification (§3) and the background-frequency machinery
(`f_v` lookup, `make-reference`, bundled fallback) per §2.2/§8, with the three required proofs:
high-pop-AF tumour-only excluded from somatic; predisposition P/LP routed to germline; CHIP low-VAF
flagged.

**Approach.** TDD per module. First refactored the canonical hotspot/pathogenic locus lists into a
new single-source module `reference/known.py` (imported by both the simulator and classify), which
makes "classify recognises simulator loci" true by construction and resolves the Phase-1 TODO.

**What was built.**

- **`reference/known.py`** — bundled biological knowledge: `HOTSPOTS`, `PATHOGENIC`,
  `PREDISPOSITION_GENES`, `CHIP_GENES`, derived key sets, `KnownVariants` membership object,
  `bundled_known()`. `simulate.py` refactored to import `HOTSPOTS`/`PATHOGENIC` from here.
- **`reference/frequencies.py`** — `FrequencyTable` with exact→AA→gene→floor resolution, Jeffreys
  smoothing, `[f_min, 1)` clamp; `is_hotspot`; self-describing parquet (de)serialisation with a
  `__meta__` provenance row (polars imported lazily so the scoring hot path stays Pyodide-light);
  `bundled_fallback()` in-memory table; `load_frequencies()`.
- **`classify.py`** — `classify_sample` with the precedence pathogenic→pop-AF→CHIP→somatic, the
  tumour-normal "trust the filter" rule, and hotspot flagging from the frequency reference.
- **`reference/build.py` + `make-reference` CLI** — build the frequency parquet from a GENIE export
  (count distinct samples per variant at three granularities, hotspot flagging, optional panel-BED
  locus restriction via bisect, provenance metadata).

**Results.** 73 tests pass (22 new); ruff + format + pyright clean. End-to-end smoke on the
`germline_confounded` disk example (tumour-only): 23 somatic / 5 germline (3 common + 2 pathogenic),
2 hotspots flagged, pathogenic predisposition correctly routed to germline despite MAF carrying no
`clinical_significance` column (matched via bundled known-pathogenic keys).

**Interpretation.** The classifier cleanly separates the scoreable somatic set from the two
dangerous confounders, and `f_v` gives rare variants high informativeness while hotspots get a much
larger (down-weighting) frequency. The one honest weakness — `f_v` uses cohort size `N` as the
coverage denominator rather than panel-aware per-locus coverage — is documented and deferred to
Phase 8; it inflates rarity for off-panel loci, which Phase 3 calibration must keep in mind.

**Next steps.** Phase 3: scoring (`scoring/mutations.py`) — explainable additive `w_v = log(theta/f_v)`
layer, then the rigorous Ostrovnaya-2015 marginal-likelihood/LRT → Bayes factor → posterior +
verdict + power gate; calibration over simulations; prove shared germline/hotspots don't flip an
independent pair.

---

## 2026-06-02 — Phase 3 (scoring & verdict)

**Objective.** Implement `scoring/mutations.py`: explainable additive layer, rigorous
marginal-likelihood Bayes factor, posterior + verdict + power gate; demonstrate calibration and that
the confounders don't flip the verdict.

**Approach.** TDD. Designed the rigorous layer as an Ostrovnaya-style marginal-likelihood BF with a
latent truncal-sharing parameter `psi` (H_I nested at `psi=0`), integrated over a Beta prior in
log-space. Full model + equations documented in the module docstring and `findings.md`.

**What was built.**
- `ScoringConfig` gained `psi_prior_alpha/beta` and `psi_grid_size`.
- `scoring/mutations.py`: `score_pair(classified_a, classified_b, *, frequencies, config)` →
  `PairResult`. Explainable `w_v=log(theta/f_v)` (capped); rigorous BF via `a=p/(2−p)` per-locus
  conditioning and numerical ψ-integration; posterior via log-odds; verdict + hard power gate
  (`n_informative` = somatic union minus hotspots); builds sorted shared / private / germline / CHIP
  evidence rows and provenance. numpy-only (Pyodide-safe).

**Key correctness finding.** An independent tumour-normal pair initially scored RELATED. Root cause:
the simulator injected shared common germline into tumour-normal samples, which `classify` (correctly
trusting the matched-normal filter, §3.1) treated as shared rare somatic → BF exploded. Fix: the
simulator now injects germline only for **tumour-only** assays (matched-normal subtracts germline in
reality). This made the germline-confounding scenario a tumour-only concern, exactly per §3.1.
Regenerated example fixtures accordingly.

**Results.** 85 tests pass (12 new); ruff + format + pyright clean. Calibration over 40 pairs/condition
(table in `findings.md`): related→RELATED (~1.0), independent→INDEPENDENT (~0.028), confounded
independent (3 germline + 2 pathogenic + 2 hotspots, TO)→INDETERMINATE (~0.052) — never RELATED. The
explainable and rigorous layers rank-agree (Spearman > 0.8). Bumped the bundled hotspot `f_v` to a
realistic ~5%.

**Interpretation.** The verdict driver behaves as intended: rare shared variants drive relatedness,
hotspots are nearly inert, private counts pull toward independence, germline/CHIP are excluded. The
honest INDETERMINATE for "independent + shared hotspots" is a feature, not a miss. Two caveats carry
forward: (1) bundled-table posteriors depend only on counts (no per-locus frequency variation) until a
real GENIE table is built; (2) the `f_v` coverage-denominator simplification (Phase-2 TODO) still
applies. Both feed the Phase-8 cross-check vs R `Clonality`, for which the interface + knobs are noted.

**Next steps.** Phase 4: `scoring/copynumber.py` — binned log2 correlation, gain/loss Jaccard,
shared-breakpoint detection, kept as a separate evidence channel (no BF multiplication).

---

## 2026-06-02 — Phase 4 (copy-number concordance)

**Objective.** Implement `scoring/copynumber.py` (§2.5) as a separate supporting channel: binned
log2 correlation (Pearson/Spearman + altered-bin-weighted), gain/loss Jaccard, shared-breakpoint
detection — never multiplied into the mutation BF.

**Approach.** TDD. Fix-bin the genome, midpoint-assign segment log2 per bin, compute metrics over
bins covered in both samples; detect shared breakpoints from coinciding internal segment junctions.

**What was built.**
- `ScoringConfig.cn_bin_size` (default 1 Mb).
- `scoring/copynumber.py`: `copy_number_concordance(...)` → `CopyNumberMetrics` (Pearson, Spearman,
  altered-bin-weighted correlation, concordant gain/loss Jaccard, shared-breakpoint count, n_bins,
  qualitative `ConcordanceLevel`). numpy-only, pure.
- **Simulator CN upgraded** to a realistic profile model (per-chromosome breakpoints + levels;
  related pairs share a CN skeleton with small jitter, independent draw disjoint profiles), because
  the old one-segment-per-chromosome model gave too few independent values for meaningful
  correlation. Example fixtures regenerated.

**Results.** 94 tests pass (9 new); ruff + format + pyright clean. CN separation over 20 pairs/
condition (table in `findings.md`): related median Pearson 0.987, ~21 shared breakpoints, all HIGH;
independent median Pearson −0.002, 0 shared breakpoints, mostly LOW (never HIGH).

**Interpretation.** The CN channel cleanly separates related from independent and surfaces shared
focal breakpoints (the hard-to-fake signal), while remaining architecturally independent of the
mutation verdict — exactly the §2.5 contract. The altered-bin-weighted correlation is the key
statistic; raw Pearson over a mostly-flat genome would be dominated by the neutral baseline.

**Next steps.** Phase 5: `report/html.py` (self-contained single file, §6 section order, shared
table sorted by w_v), then `result.json`, optional `report/pdf.py`, and wire `clonalkin compare`
end-to-end to generate the four example reports.

---

## 2026-06-02 — Phase 5 (report & compare)

**Objective.** Self-contained HTML report (§6 order, shared table sorted by w_v), `result.json`,
optional PDF, and `clonalkin compare` end-to-end producing the four example reports.

**What was built.**
- `report/html.py`: `render_html(result, *, segments_a, segments_b)` — pure stdlib + f-strings +
  hand-rolled inline SVG genome-wide log2 track (no Jinja2/matplotlib → Pyodide-safe, no external
  resources). All §6 sections, disclaimer + germline caveat embedded, provenance in header/methods.
- `report/pdf.py`: optional `render_pdf` (lazy weasyprint; clear error if absent).
- `clonalkin compare` wired: read MAF/VCF (+seg), load reference or bundled fallback, classify,
  score, attach CN concordance, write html/json/(pdf). `--gnomad` accepted but deferred (Phase 8).
- Generated + committed the four example reports under `data/examples/*/`.

**Results.** 106 tests pass (21 new); ruff + format + pyright clean. Example verdicts: related→
RELATED (P=1.000, BF~1e33, CN HIGH), independent→INDEPENDENT (0.028, CN LOW), low_power→
INDETERMINATE (P=1.000 but only 2 informative → power gate overrides), germline_confounded→
INDETERMINATE (0.089; shared germline+hotspots excluded, not RELATED).

**Interpretation.** End-to-end pipeline works on synthetic data and the report communicates the
"why" (sorted weights, explicit caveats, power line). `low_power` is the clearest honesty demo: a
posterior of 1.000 is still reported INDETERMINATE because the panel cleared only 2 markers.

**Next steps.** Phase 6: `clonalkin batch --manifest pairs.tsv` — parallel, resumable, per-pair
status, never crash the run on one bad pair, meaningful exit codes, deterministic.

---

## 2026-06-02 — Phase 6 (batch / HPC)

**Objective.** `clonalkin batch --manifest pairs.tsv`: parallel, resumable, per-pair status log,
never crash the run on one bad pair, meaningful exit codes, deterministic.

**Approach.** TDD. First extracted the single-pair flow into `pipeline.py` and refactored
`compare` onto it (tests stayed green), so `batch` reuses the exact same code path.

**What was built.**
- `pipeline.py`: `read_sample`, `compare_samples`, `write_outputs`, `load_reference_or_bundled`.
- `batch.py`: `run_batch` + `PairTask`/`PairOutcome`/`BatchSummary`/`BatchError`. ProcessPool
  parallelism (`--jobs`), resumable skip on existing `result.json`, per-pair exception isolation,
  manifest-order `batch_status.tsv`, path resolution relative to the manifest, per-row assay/genome/
  reference with batch-level defaults.
- `clonalkin batch` CLI with exit-code policy (0 / 1 / 2).
- `data/examples/pairs.tsv` demo manifest; README updated.

**Results.** 115 tests pass (10 new, minus the now-obsolete "unimplemented command" test); ruff +
format + pyright clean. Parallel and serial runs produce byte-identical `result.json`.

**Key correctness finding.** The parallel-vs-serial test exposed non-deterministic report row
ordering: rows came from set intersections (str-hash-seed-dependent iteration) with tied weights, so
order varied per process. Fixed by sorting keys and breaking weight ties by key — `result.json` is
now reproducible regardless of `--jobs`. (Details in findings.md.)

**Next steps.** Phase 7: client-side web demo (Pyodide running the same core; verify
polars-under-Pyodide first), synthetic examples only, static bundle for Cloudflare Pages; keep
`web/backend` as an optional internal-only FastAPI target with the PHI banner.

---

## 2026-06-02 — Phase 7 (client-side web demo)

**Objective.** Privacy-first client-side demo running the same core via Pyodide; verify
polars-under-Pyodide first; synthetic examples only; static bundle for Cloudflare Pages; keep an
optional internal FastAPI backend.

**Approach.** Verified the Pyodide story empirically in Node before writing any app code (node is
available). Found polars/numpy/pydantic all load in Pyodide 0.27, and ran the real pipeline inside
Pyodide end-to-end. Chose source-mount over micropip to dodge version-pin resolution.

**What was built.**
- `web/frontend/{index.html,app.js}` + vendored `molpath.css`; `web/build.py` assembling a static
  `dist/`; `web/verify_pyodide.mjs` (committed e2e check); `web/backend/main.py` (optional internal
  FastAPI, in-memory, PHI banner); pyproject `web`/`pdf` optional extras; `.gitignore` for dist.
- `test_web_build.py` proving bundle completeness/importability.

**Results.** 117 tests pass (2 new); ruff + format + pyright clean. `web/verify_pyodide.mjs` runs all
four bundled examples through the real core in Pyodide and the verdicts are correct
(related/independent/indeterminate×2). `app.js`/verifier syntax-checked with node.

**Interpretation.** The recommended privacy-first path works with the unmodified core — patient data
never leaves the browser. The earlier worry about polars-in-Pyodide was unfounded; verifying it
first (as the spec instructed) saved building an unnecessary TS parser fork.

**Next steps.** Phase 8: cross-check the rigorous scorer vs the R `Clonality` package on identical
inputs; verify §13 citations via PubMed/Scholar; write up calibration + limitations; optionally test
on GENIE v18 multi-sample patients.

---

## 2026-06-02 — Phase 8 (validation)

**Objective.** Cross-check vs R `Clonality`; verify §13 citations; write up calibration + limitations;
validate on GENIE v18 multi-sample patients.

**What was done.**
- **Citations verified via the PubMed connector** — all §13 references confirmed; resolved the two
  open ones: the mutation method is Ostrovnaya 2015 *Ann Appl Stat* (doi:10.1214/15-AOAS836) and the
  reference implementation is the Mauguen 2019 Clonality R-package update
  (doi:10.1093/bioinformatics/btz486). Updated `report/html.py` references with verified citations +
  DOIs; removed the "to be verified" hedge.
- **R cross-check**: R/Bioconductor not installed here → deferred; documented the harness and the
  precise relationship between our Ostrovnaya-style BF and the AAS-2015 / 2019 R method in findings.
- **GENIE v18 real-data validation**: built a real frequency table from the full mutations export
  (200k samples, ~1M variant keys, 15 s — also addresses the bundled-table caveat), then scored
  same-panel two-sample pairs stratified by broad CANCER_TYPE. Committed
  `scripts/genie_validation.py`. Result: the method discriminates in the right direction
  (different-type mean P 0.71 vs same-type 0.90; ~10× more independent calls), driven by genuinely
  shared *rare* (non-hotspot) variants. Concrete wins: an NSCLC metastasis labelled "Cancer of
  Unknown Primary" with 180 shared variants → related (resolves the CUP); NSCLC + bladder primaries
  with 0 shared → independent (P=0.012).
- Consolidated **known limitations** (8 points) in findings.md.

**Results.** Tests still green; ruff + pyright clean. Real-data behaviour is sensible and honest;
no clean accuracy claim is made (GENIE labels are not clonal ground truth).

**Status.** Phases 0–8 complete. Outstanding: the numeric R `Clonality` cross-check (needs R), the
panel-aware coverage denominator, and a labelled clinical series for true sensitivity/specificity.

---

## 2026-06-03 — Pan-cancer GENIE clonality survey + parser fix

**Objective.** Hunt interesting real cases (esp. independent same-type tumours) across tumour types
on MSK-IMPACT, and write it up.

**What was done.**
- Found a real-data parser bug (GENIE uses `-1` as a missing-count sentinel → violated the model's
  `ge=0`); MAF/VCF parsers now map negative count/AF sentinels to `None`. Tested; committed.
- Built `scripts/genie_clonality_hunt.py` — per-cancer-type verdict distribution over same-panel
  MSK-IMPACT pairs, with driver-discordance exemplars for independent calls.
- Surveyed 10 tumour types (~2,600 pairs). Same-type pairs are predominantly related (60–91%);
  independent fraction highest in lung (~9%) and endometrial (~5%) — the known multiple-primary
  settings; indeterminate fraction tracks TMB/panel power (ovarian 40% … bladder 8%). Independent
  calls corroborated by mutually-exclusive driver discordance.
- Lung deep-dive: 1,634 scored NSCLC pairs → 155 independent (candidate second primaries); the
  EGFR-vs-KRAS exemplar reproduces Girard 2009. Rendered example reports (related vs independent vs
  CUP-resolution) — surfaced to the user, not committed (real-patient-derived).
- Wrote it up in `findings.md` (pan-cancer survey table + interpretation + caveats).

**Results.** All gates green. The method behaves sensibly and discriminates on real pan-cancer data,
with biological corroboration; no clean accuracy claim made (no clonal ground truth).
