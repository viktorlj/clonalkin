# clonalkin

**Clonal kinship between two tumours.** Given variant calls from two tumour samples of the same
patient, `clonalkin` produces a decision-support report answering: *do these two tumours share a
clonal origin (metastasis/recurrence) or are they independent primaries?*

It scores shared somatic variants by how *surprising* they are (a shared rare passenger is strong
evidence; a shared canonical hotspot is weak), and is explicit about the two things that confound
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

## Features

- **Variant I/O & normalisation:** Reads MAF, VCF (VEP `CSQ` and SnpEff `ANN`), and optional `.seg` copy-number files, with a synthetic pair simulator (`clonalkin simulate`) for testing.
- **Germline, CHIP, and hotspot filtering:** Separates germline/predisposition variants, flags clonal hematopoiesis (CHIP) and canonical hotspots, and weights shared somatic variants against AACR GENIE-derived background frequencies (`make-reference` or bundled fallback).
- **Bayesian mutation scoring & power gate:** Combines an interpretable per-variant log-likelihood layer (`w_v = log(theta/f_v)`) with marginal-likelihood Bayes factor, posterior probability, verdict, and an explicit power gate for low-information pairs.
- **Copy-number concordance channel:** Evaluates genome-wide log2 segment concordance alongside somatic mutations as a separate supporting channel.
- **Self-contained reports:** Generates single-file offline HTML (`report.html`), structured JSON (`result.json`), and optional PDF reports via `clonalkin compare`. Example reports live under `data/examples/*/report.html`.
- **Cohort / HPC batch mode:** Parallel, resumable, deterministic cohort processing via `clonalkin batch`.
- **Client-side web app (`web/frontend`):** Runs the pure-Python core directly in the browser via Pyodide — no patient data is uploaded or logged.

## Install

```bash
uv sync            # create .venv and install runtime + dev deps
uv run clonalkin --help
```

## Quick start

```bash
# Generate a synthetic clonally-related pair (MAF + SEG) for testing
uv run clonalkin simulate --mode related --n-shared 8 --n-private 20 --out sim/

# Compare two samples -> report.html + result.json (+ optional PDF)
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

- **MAF** (preferred) or **VCF** (VEP `CSQ` / SnpEff `ANN`) per sample, with genomic coordinates, alleles, variant classification/consequence, and depth/VAF fields where available.
- Optional **`.seg`** copy-number segmentation files (`chrom`, `loc.start`, `loc.end`, `seg.mean`).
- Assay metadata (`--assay`, `--genome`, panel, caller) is required and recorded in every report.

## Privacy

`clonalkin` is designed for sensitive patient genomic data. Both the CLI and the browser web app
(`web/frontend`, running client-side via Pyodide) execute locally without uploading, logging, or
storing sample data on external servers. Self-contained HTML reports fetch zero external assets.

## Development

- `uv` for dependency management; Python 3.12+, `src/` layout.
- `polars` (tabular I/O), `numpy` (numeric core), `pydantic` v2 (models), `typer` (CLI).
- The core (`src/clonalkin/`, excluding PDF rendering) stays pure Python and Pyodide-compatible.
- `ruff` + `pyright` + `pytest` (+ `hypothesis`) for linting, typing, and testing.

```bash
uv run ruff check . && uv run ruff format --check .
uv run pyright
uv run pytest
```
