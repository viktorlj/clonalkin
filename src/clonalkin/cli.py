"""clonalkin command-line interface (CLAUDE.md §7).

Commands: ``compare`` (one pair), ``batch`` (cohort/HPC), ``make-reference``
(build the GENIE frequency table), and ``simulate`` (synthetic test data).
Only ``simulate`` is implemented in Phase 0/1; the others are scaffolded so the
CLI surface and ``--help`` are complete, and raise a clear error if invoked.
"""

from __future__ import annotations

from enum import StrEnum
from pathlib import Path

import typer

from clonalkin import __version__
from clonalkin.models import AssayType, Genome
from clonalkin.simulate import simulate_pair, write_pair

app = typer.Typer(
    add_completion=False,
    no_args_is_help=True,
    help="clonalkin — clonal kinship between two tumours. Research use only; not an IVD.",
)


class SimMode(StrEnum):
    related = "related"
    independent = "independent"


class OutFormat(StrEnum):
    maf = "maf"
    vcf = "vcf"


@app.command()
def compare(  # one option per documented CLI flag (§7)
    sample_a: Path = typer.Option(..., "--sample-a", help="Sample A MAF/VCF"),
    sample_b: Path = typer.Option(..., "--sample-b", help="Sample B MAF/VCF"),
    assay: AssayType = typer.Option(..., "--assay", help="Assay design"),
    genome: Genome = typer.Option(..., "--genome", help="Reference build (never inferred)"),
    out: Path = typer.Option(..., "--out", help="Output directory"),
    seg_a: Path | None = typer.Option(None, "--seg-a", help="Sample A .seg"),
    seg_b: Path | None = typer.Option(None, "--seg-b", help="Sample B .seg"),
    reference: Path | None = typer.Option(None, "--reference", help="GENIE frequency parquet"),
    gnomad: Path | None = typer.Option(None, "--gnomad", help="gnomAD AF parquet"),
    gnomad_af_threshold: float = typer.Option(1e-3, "--gnomad-af-threshold"),
    prior: float = typer.Option(0.5, "--prior"),
    min_informative: int = typer.Option(3, "--min-informative"),
    out_format: str = typer.Option("html,json", "--format", help="html,json[,pdf]"),
) -> None:
    """Compare two tumour samples and emit a decision-support report."""
    from clonalkin.classify import classify_sample
    from clonalkin.models import ScoringConfig
    from clonalkin.reference.frequencies import bundled_fallback, load_frequencies
    from clonalkin.reference.known import bundled_known
    from clonalkin.report.html import render_html
    from clonalkin.scoring.copynumber import copy_number_concordance
    from clonalkin.scoring.mutations import score_pair

    config = ScoringConfig(
        prior=prior,
        min_informative=min_informative,
        gnomad_af_threshold=gnomad_af_threshold,
    )
    if gnomad is not None:
        typer.echo(
            "note: --gnomad external annotation is deferred (Phase 8); using pop_af "
            "from the input where present."
        )

    sa = _read_sample(sample_a, genome, assay, seg_a)
    sb = _read_sample(sample_b, genome, assay, seg_b)

    if reference is None or str(reference).lower() == "none":
        frequencies = bundled_fallback()
    else:
        frequencies = load_frequencies(reference)
    known = bundled_known()

    ca = classify_sample(sa, config=config, frequencies=frequencies, known=known)
    cb = classify_sample(sb, config=config, frequencies=frequencies, known=known)
    result = score_pair(ca, cb, frequencies=frequencies, config=config)
    if sa.segments and sb.segments:
        cn = copy_number_concordance(sa.segments, sb.segments, config=config)
        result = result.model_copy(update={"copy_number": cn})

    out.mkdir(parents=True, exist_ok=True)
    formats = {f.strip().lower() for f in out_format.split(",") if f.strip()}

    if "json" in formats:
        (out / "result.json").write_text(result.model_dump_json(indent=2))
    html = ""
    if "html" in formats or "pdf" in formats:
        html = render_html(result, segments_a=sa.segments, segments_b=sb.segments)
    if "html" in formats:
        (out / "report.html").write_text(html)
    if "pdf" in formats:
        from clonalkin.report.pdf import render_pdf

        try:
            render_pdf(html, out / "report.pdf")
        except RuntimeError as exc:
            typer.echo(f"warning: skipping PDF — {exc}")

    typer.echo(
        f"{result.verdict.value.upper()} — P(related)={result.posterior:.3f}, "
        f"BF={result.bayes_factor:.3g}, informative={result.n_informative}. "
        f"Wrote {sorted(formats)} to {out}"
    )


def _read_sample(
    path: Path, genome: Genome, assay: AssayType, seg: Path | None
):  # -> SampleVariants
    """Read a per-sample MAF/VCF (format inferred from extension) plus optional .seg."""
    from clonalkin.io.maf import read_maf
    from clonalkin.io.seg import read_seg
    from clonalkin.io.vcf import read_vcf

    segments = read_seg(seg) if seg is not None else []
    is_vcf = path.suffix.lower() == ".vcf" or path.name.lower().endswith(".vcf.gz")
    reader = read_vcf if is_vcf else read_maf
    return reader(path, genome=genome, assay=assay, segments=segments)


@app.command()
def batch(
    manifest: Path = typer.Option(..., "--manifest", help="TSV, one pair per row"),
    out_root: Path = typer.Option(..., "--out-root", help="Results root directory"),
) -> None:
    """Run many pairs (HPC): parallel, resumable, never crashing on one bad pair."""
    raise NotImplementedError("batch is implemented in Phase 6")


@app.command(name="make-reference")
def make_reference(
    genie: Path = typer.Option(..., "--genie", help="GENIE mutations export"),
    panel: Path | None = typer.Option(None, "--panel", help="Panel BED"),
    out: Path = typer.Option(..., "--out", help="Output frequency parquet"),
    genie_version: str | None = typer.Option(None, "--genie-version", help="Recorded in metadata"),
) -> None:
    """Build the GENIE-derived background-frequency table."""
    from clonalkin.reference.build import build_reference

    table = build_reference(genie, panel, out, genie_version=genie_version)
    typer.echo(
        f"Wrote frequency table to {out} "
        f"(samples={table.n_total}, exact={len(table.exact)}, hotspots={len(table.hotspot_keys)})"
    )


@app.command()
def simulate(
    mode: SimMode = typer.Option(..., "--mode", help="related | independent"),
    out: Path = typer.Option(..., "--out", help="Output directory"),
    n_shared: int = typer.Option(8, "--n-shared", help="Shared somatic trunk size"),
    n_private: int = typer.Option(20, "--n-private", help="Private variants per sample"),
    n_germline: int = typer.Option(2, "--n-germline", help="Shared common germline SNPs"),
    n_pathogenic: int = typer.Option(1, "--n-pathogenic", help="Shared P/LP predisposition"),
    n_hotspots: int = typer.Option(1, "--n-hotspots", help="Shared recurrent hotspots"),
    seed: int = typer.Option(0, "--seed"),
    genome: Genome = typer.Option(Genome.GRCH38, "--genome"),
    assay: AssayType = typer.Option(AssayType.TUMOR_NORMAL, "--assay"),
    out_format: OutFormat = typer.Option(OutFormat.maf, "--format", help="maf | vcf"),
    with_seg: bool = typer.Option(True, "--seg/--no-seg", help="Also write .seg files"),
) -> None:
    """Emit a synthetic related/independent pair as MAF (+ optional SEG) for testing."""
    pair = simulate_pair(
        mode.value,
        n_shared=n_shared,
        n_private=n_private,
        n_germline=n_germline,
        n_pathogenic=n_pathogenic,
        n_hotspots=n_hotspots,
        seed=seed,
        genome=genome,
        assay=assay,
    )
    write_pair(pair, out, fmt=out_format.value, with_seg=with_seg)
    typer.echo(
        f"Wrote {mode.value} pair to {out} "
        f"(shared trunk={len(pair.shared_somatic_keys)}, "
        f"germline={len(pair.germline_common_keys) + len(pair.germline_pathogenic_keys)}, "
        f"hotspots={len(pair.hotspot_keys)}, format={out_format.value}, seg={with_seg})"
    )


@app.callback(invoke_without_command=True)
def main(
    version: bool = typer.Option(False, "--version", help="Show version and exit"),
) -> None:
    if version:
        typer.echo(f"clonalkin {__version__}")
        raise typer.Exit


if __name__ == "__main__":
    app()
