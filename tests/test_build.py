"""Tests for building the GENIE-derived frequency table (CLAUDE.md §8)."""

from pathlib import Path

from typer.testing import CliRunner

from clonalkin.cli import app
from clonalkin.io.normalize import canonical_key
from clonalkin.models import ScoringConfig, Variant
from clonalkin.reference.build import build_reference
from clonalkin.reference.frequencies import load_frequencies

CONFIG = ScoringConfig()

_GENIE = (
    "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\t"
    "Tumor_Seq_Allele2\tHGVSp_Short\tTumor_Sample_Barcode\n"
    "KRAS\t12\t25398284\t25398284\tC\tT\tp.G12D\tS1\n"
    "KRAS\t12\t25398284\t25398284\tC\tT\tp.G12D\tS2\n"
    "KRAS\t12\t25398284\t25398284\tC\tT\tp.G12D\tS3\n"
    "TP53\t17\t7577559\t7577559\tG\tA\tp.R248Q\tS1\n"
    "BRAF\t7\t140453136\t140453136\tA\tT\tp.V600E\tS4\n"
)


def _v(chrom: str, pos: int, ref: str, alt: str, gene: str, hgvsp: str | None = None) -> Variant:
    return Variant(
        chrom=chrom,
        pos=pos,
        ref=ref,
        alt=alt,
        key=canonical_key(chrom, pos, ref, alt),
        gene=gene,
        hgvsp=hgvsp,
    )


def test_build_counts_and_hotspot_flag(tmp_path: Path) -> None:
    genie = tmp_path / "genie.txt"
    genie.write_text(_GENIE)
    out = tmp_path / "freq.parquet"
    build_reference(genie, None, out, genie_version="v18")

    ft = load_frequencies(out)
    assert ft.n_total == 4
    assert ft.meta.get("genie_version") == "v18"

    kras = _v("12", 25398284, "C", "T", "KRAS", "p.G12D")
    tp53 = _v("17", 7577559, "G", "A", "TP53", "p.R248Q")
    f_kras = ft.lookup(kras, config=CONFIG)
    f_tp53 = ft.lookup(tp53, config=CONFIG)
    assert f_kras > f_tp53  # recurrent > singleton
    assert ft.is_hotspot(kras)
    assert not ft.is_hotspot(tp53)


def test_aa_and_gene_granularity_present(tmp_path: Path) -> None:
    genie = tmp_path / "genie.txt"
    genie.write_text(_GENIE)
    out = tmp_path / "freq.parquet"
    build_reference(genie, None, out)
    ft = load_frequencies(out)

    # A different nucleotide change at an unseen locus but same gene+AA resolves via AA.
    aa_hit = _v("12", 99999, "G", "A", "KRAS", "p.G12D")
    gene_hit = _v("12", 88888, "G", "A", "KRAS", "p.Q61H")
    assert ft.lookup(aa_hit, config=CONFIG) > CONFIG.f_min
    assert ft.lookup(gene_hit, config=CONFIG) > CONFIG.f_min


def test_panel_bed_restricts_table(tmp_path: Path) -> None:
    genie = tmp_path / "genie.txt"
    genie.write_text(_GENIE)
    bed = tmp_path / "panel.bed"
    bed.write_text("12\t25398200\t25398300\n")  # covers only the KRAS locus
    out = tmp_path / "freq.parquet"
    build_reference(genie, bed, out)
    ft = load_frequencies(out)

    kras = _v("12", 25398284, "C", "T", "KRAS", "p.G12D")
    braf = _v("7", 140453136, "A", "T", "BRAF", "p.V600E")
    assert ft.lookup(kras, config=CONFIG) > CONFIG.f_min
    assert ft.lookup(braf, config=CONFIG) == CONFIG.f_min  # outside panel → unseen


def test_make_reference_cli(tmp_path: Path) -> None:
    genie = tmp_path / "genie.txt"
    genie.write_text(_GENIE)
    out = tmp_path / "freq.parquet"
    result = CliRunner().invoke(app, ["make-reference", "--genie", str(genie), "--out", str(out)])
    assert result.exit_code == 0, result.output
    assert out.exists()
    assert load_frequencies(out).n_total == 4
