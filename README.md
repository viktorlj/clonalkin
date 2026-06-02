# clonalkin

**Clonal kinship between two tumours.** Given variant calls from two tumour samples of the same
patient, `clonalkin` produces a decision-support report answering: *do these two tumours share a
clonal origin (metastasis/recurrence) or are they independent primaries?*

It scores shared somatic variants by how *surprising* they are (a shared rare passenger is strong
evidence; a shared canonical hotspot is weak), and is explicit about the two things that wreck
naive comparisons: **germline variants** (shared by every pair from one patient — dangerous in
predisposition syndromes) and **recurrent hotspots** (arise independently often enough that "they
both have it" is weak).

Part of **[molpath.tools](https://molpath.tools)** — a suite of clinical decision-support tools for
molecular pathology. Reports use the shared molpath design language.

> ## ⚠️ Disclaimer
> For research use and clinical decision-support only. Not a validated IVD or standalone diagnostic
> device. Output may be incomplete or incorrect, must be interpreted by a qualified molecular
> pathologist in the full clinical, laboratory, and histopathological context, and requires local
> validation before any clinical use. The authors assume no responsibility for clinical decisions or
> other consequences of use.

---

## Status

Active development. Build proceeds in phases (see `CLAUDE.md` §12). Currently implemented:

- **Phase 0–1** — skeleton, domain models, synthetic simulator; variant I/O + normalisation
  (MAF / VCF / SEG), round-trip tested.
- **Phase 2** — germline / somatic / CHIP / hotspot classification; GENIE-derived background
  frequency table (`make-reference`) + bundled fallback.
- **Phase 3** — mutation scoring: explainable `w_v = log(theta/f_v)` layer + rigorous
  marginal-likelihood Bayes factor, posterior, verdict, and an honest power gate.
- **Phase 4** — copy-number concordance (separate supporting channel).
- **Phase 5** — self-contained HTML / JSON / PDF report and `clonalkin compare` end-to-end. See
  example reports under `data/examples/*/report.html`.
- **Phase 6** — `clonalkin batch` cohort runner (parallel, resumable, deterministic).
- **Phase 7** — privacy-first client-side web demo (`web/frontend`): the same core runs in the
  browser via Pyodide; nothing is uploaded or logged. Verified end-to-end (`web/verify_pyodide.mjs`).
- **Phase 8** — validation: §13 citations verified (PubMed); calibration + known limitations in
  `findings.md`; real-data sanity check on AACR GENIE v18 (`scripts/genie_validation.py`). The
  numeric R `Clonality` cross-check is set up but pending an R environment.

## Install (dev)

```bash
uv sync            # create .venv and install runtime + dev deps
uv run clonalkin --help
```

## Quick start

```bash
# Generate a synthetic clonally-related pair (MAF + SEG) for testing
uv run clonalkin simulate --mode related --n-shared 8 --n-private 20 --out sim/

# Compare two samples → report.html + result.json (+ optional PDF)
uv run clonalkin compare \
    --sample-a sim/sample_a.maf --sample-b sim/sample_b.maf \
    --seg-a sim/sample_a.seg --seg-b sim/sample_b.seg \
    --assay tumor-normal --genome grch38 --out out/ --format html,json

# Build a background-frequency table from a GENIE export (optional; a bundled
# fallback is used when --reference is omitted)
uv run clonalkin make-reference --genie genie_mutations.txt --out genie_freq.parquet

# Cohort / HPC: one pair per row, parallel + resumable (see data/examples/pairs.tsv)
uv run clonalkin batch --manifest pairs.tsv --out-root results/ --jobs 8
```

The `batch` manifest is a TSV with `pair_id, sample_a, sample_b` (required) and
`seg_a, seg_b, assay, genome, reference` (optional; relative paths resolve against the manifest's
directory). It is embarrassingly parallel, resumable (pairs with existing `result.json` are
skipped unless `--force`), writes a `batch_status.tsv` log, and never aborts the whole run on one
bad pair. Exit codes: `0` all clear, `1` at least one pair failed, `2` manifest/setup error.

The report (`out/report.html`) is a single self-contained file in the molpath.tools design — no
external resources are fetched, so it is safe to open offline.

## Inputs

- **MAF** (preferred) or **VCF** per sample — see `CLAUDE.md` §5.
- Optional **`.seg`** copy-number files.
- Assay metadata (`--assay`, `--genome`, panel, caller) is required and appears in every report.

## Privacy

This is patient genomic data. The web demo is privacy-first (client-side only, nothing uploaded or
logged); see `CLAUDE.md` §9.

## Development

- `uv` for everything; Python 3.12+, src layout.
- `polars` (tabular I/O), `numpy` (numeric core), `pydantic` v2 (models), `typer` (CLI).
- The core (`src/clonalkin/`, excluding `web/backend` and PDF rendering) stays pure and
  Pyodide-compatible.
- `ruff` + `pyright` + `pytest` (+ `hypothesis`). Tests green and lint/type clean before any step
  is "done".

```bash
uv run ruff check . && uv run ruff format --check .
uv run pyright
uv run pytest
```

See `CLAUDE.md` for the full specification, `logbook.md` for the chronological narrative, and
`findings.md` for validated results and gotchas.
