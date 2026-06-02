"""Single-pair pipeline orchestration shared by `compare` and `batch`.

This is CLI-side glue (file I/O + report writing), not part of the pure Pyodide
core. It wires the core steps — read → classify → score → copy-number → render —
into one reusable place so the one-pair CLI and the cohort batch runner cannot
drift apart.
"""

from __future__ import annotations

from pathlib import Path

from clonalkin.classify import classify_sample
from clonalkin.models import AssayType, Genome, PairResult, SampleVariants, ScoringConfig
from clonalkin.reference.frequencies import FrequencyTable, bundled_fallback, load_frequencies
from clonalkin.scoring.copynumber import copy_number_concordance
from clonalkin.scoring.mutations import score_pair


def load_reference_or_bundled(reference: str | Path | None) -> FrequencyTable:
    """Load a frequency parquet, or the bundled fallback when ``reference`` is unset/``none``."""
    if reference is None or str(reference).lower() == "none":
        return bundled_fallback()
    return load_frequencies(reference)


def read_sample(
    path: str | Path,
    *,
    genome: Genome,
    assay: AssayType,
    seg: str | Path | None = None,
) -> SampleVariants:
    """Read a per-sample MAF/VCF (format inferred from extension) plus optional ``.seg``."""
    from clonalkin.io.maf import read_maf
    from clonalkin.io.seg import read_seg
    from clonalkin.io.vcf import read_vcf

    path = Path(path)
    segments = read_seg(seg) if seg is not None else []
    is_vcf = path.suffix.lower() == ".vcf" or path.name.lower().endswith(".vcf.gz")
    reader = read_vcf if is_vcf else read_maf
    return reader(path, genome=genome, assay=assay, segments=segments)


def compare_samples(
    sample_a: SampleVariants,
    sample_b: SampleVariants,
    *,
    frequencies: FrequencyTable,
    config: ScoringConfig,
) -> PairResult:
    """Classify both samples, score the pair, and attach copy-number concordance if available."""
    ca = classify_sample(sample_a, config=config, frequencies=frequencies)
    cb = classify_sample(sample_b, config=config, frequencies=frequencies)
    result = score_pair(ca, cb, frequencies=frequencies, config=config)
    if sample_a.segments and sample_b.segments:
        cn = copy_number_concordance(sample_a.segments, sample_b.segments, config=config)
        result = result.model_copy(update={"copy_number": cn})
    return result


def write_outputs(
    result: PairResult,
    segments_a: list,  # list[CopySegment]
    segments_b: list,
    out_dir: str | Path,
    formats: set[str] | tuple[str, ...],
) -> list[str]:
    """Write requested artefacts (json/html/pdf) into ``out_dir``; return what was written.

    PDF is best-effort: if weasyprint is unavailable it is skipped (not in the returned
    list) rather than raising, so a missing optional dependency never fails a run.
    """
    from clonalkin.report.html import render_html

    formats = set(formats)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    written: list[str] = []

    if "json" in formats:
        (out_dir / "result.json").write_text(result.model_dump_json(indent=2))
        written.append("json")

    html = ""
    if "html" in formats or "pdf" in formats:
        html = render_html(result, segments_a=segments_a, segments_b=segments_b)
    if "html" in formats:
        (out_dir / "report.html").write_text(html)
        written.append("html")
    if "pdf" in formats:
        from clonalkin.report.pdf import render_pdf

        try:
            render_pdf(html, out_dir / "report.pdf")
            written.append("pdf")
        except RuntimeError:
            pass  # weasyprint not installed — skip silently; caller may warn

    return written
