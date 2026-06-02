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
    from clonalkin.models import ScoringConfig
    from clonalkin.pipeline import (
        compare_samples,
        load_reference_or_bundled,
        read_sample,
        write_outputs,
    )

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

    sa = read_sample(sample_a, genome=genome, assay=assay, seg=seg_a)
    sb = read_sample(sample_b, genome=genome, assay=assay, seg=seg_b)
    frequencies = load_reference_or_bundled(reference)
    result = compare_samples(sa, sb, frequencies=frequencies, config=config)

    formats = {f.strip().lower() for f in out_format.split(",") if f.strip()}
    written = write_outputs(result, sa.segments, sb.segments, out, formats)
    if "pdf" in formats and "pdf" not in written:
        typer.echo("warning: skipping PDF — optional 'weasyprint' package not installed.")

    typer.echo(
        f"{result.verdict.value.upper()} — P(related)={result.posterior:.3f}, "
        f"BF={result.bayes_factor:.3g}, informative={result.n_informative}. "
        f"Wrote {sorted(written)} to {out}"
    )


@app.command()
def batch(
    manifest: Path = typer.Option(..., "--manifest", help="TSV manifest, one pair per row"),
    out_root: Path = typer.Option(..., "--out-root", help="Results root directory"),
    assay: AssayType | None = typer.Option(None, "--assay", help="Default assay if not per-row"),
    genome: Genome | None = typer.Option(None, "--genome", help="Default genome if not per-row"),
    reference: Path | None = typer.Option(
        None, "--reference", help="Default GENIE frequency parquet"
    ),
    out_format: str = typer.Option("html,json", "--format", help="html,json[,pdf]"),
    jobs: int = typer.Option(0, "--jobs", "-j", help="Parallel workers (0 = all CPUs)"),
    prior: float = typer.Option(0.5, "--prior"),
    min_informative: int = typer.Option(3, "--min-informative"),
    gnomad_af_threshold: float = typer.Option(1e-3, "--gnomad-af-threshold"),
    force: bool = typer.Option(False, "--force", help="Re-run pairs even if output exists"),
) -> None:
    """Run many pairs (HPC): embarrassingly parallel, resumable, never crashing on one bad pair."""
    from clonalkin.batch import BatchError, run_batch
    from clonalkin.models import ScoringConfig

    config = ScoringConfig(
        prior=prior, min_informative=min_informative, gnomad_af_threshold=gnomad_af_threshold
    )
    formats = tuple(f.strip().lower() for f in out_format.split(",") if f.strip())
    try:
        summary = run_batch(
            manifest,
            out_root,
            config=config,
            default_assay=assay,
            default_genome=genome,
            reference=reference,
            formats=formats,
            jobs=jobs,
            force=force,
        )
    except BatchError as exc:
        typer.echo(f"error: {exc}", err=True)
        raise typer.Exit(2) from exc

    typer.echo(
        f"batch done: {summary.n_completed} completed, {summary.n_skipped} skipped, "
        f"{summary.n_failed} failed of {summary.n_total}. Status -> {out_root}/batch_status.tsv"
    )
    if summary.n_failed:
        raise typer.Exit(1)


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
