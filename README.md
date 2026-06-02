# clonalkin

**Clonal kinship between two tumours.** Given variant calls from two tumour samples of the same
patient, `clonalkin` produces a decision-support report answering: *do these two tumours share a
clonal origin (metastasis/recurrence) or are they independent primaries?*

It scores shared somatic variants by how *surprising* they are (a shared rare passenger is strong
evidence; a shared canonical hotspot is weak), and is explicit about the two things that wreck
naive comparisons: **germline variants** (shared by every pair from one patient — dangerous in
predisposition syndromes) and **recurrent hotspots** (arise independently often enough that "they
both have it" is weak).

Part of the **molpath.tools** family.

> ## ⚠️ Disclaimer
> **Research / decision-support only. Not a validated IVD.** Output must be interpreted by a
> molecular pathologist in clinical context and requires local validation before any clinical use.

---

## Status

Early development. Build proceeds in phases (see `CLAUDE.md` §12). Currently implemented:

- **Phase 0** — project skeleton, domain models, synthetic data simulator, CLI scaffold.
- **Phase 1** — variant I/O and normalisation (MAF / VCF / SEG), left-alignment, round-trip tested.

## Install (dev)

```bash
uv sync            # create .venv and install runtime + dev deps
uv run clonalkin --help
```

## Quick start

```bash
# Generate a synthetic clonally-related pair (MAF + SEG) for testing
uv run clonalkin simulate --mode related --n-shared 8 --n-private 20 --out sim/

# (later phases) compare two samples
uv run clonalkin compare --sample-a A.maf --sample-b B.maf \
    --assay tumor-normal --genome grch38 --out out/
```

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
