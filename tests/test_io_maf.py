"""Tests for MAF parsing/writing (CLAUDE.md §5)."""

from pathlib import Path

import pytest

from clonalkin.io.maf import read_maf, write_maf
from clonalkin.models import AssayType, CopySegment, Genome, SampleVariants, Variant


def _write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def test_reads_basic_snv(tmp_path: Path) -> None:
    maf = _write(
        tmp_path / "a.maf",
        "#version 2.4\n"
        "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\t"
        "Tumor_Seq_Allele2\tVariant_Classification\tHGVSp_Short\tt_depth\tt_ref_count\t"
        "t_alt_count\tTumor_Sample_Barcode\n"
        "KRAS\t12\t25398284\t25398284\tC\tT\tMissense_Mutation\tp.G12D\t200\t150\t50\tTUM_A\n",
    )
    sv = read_maf(maf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL)
    assert sv.sample_id == "TUM_A"
    assert len(sv.variants) == 1
    v = sv.variants[0]
    assert v.gene == "KRAS"
    assert v.hgvsp == "p.G12D"
    assert v.key == "12:25398284:C:T"
    assert v.t_depth == 200
    assert v.t_alt_count == 50
    assert v.effective_vaf == pytest.approx(0.25)


def test_maf_deletion_key(tmp_path: Path) -> None:
    # MAF deletion: Reference_Allele holds deleted bases, alt is "-", Start = first deleted base.
    maf = _write(
        tmp_path / "d.maf",
        "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\t"
        "Tumor_Seq_Allele2\tTumor_Sample_Barcode\n"
        "TP53\t17\t7577100\t7577101\tAT\t-\tTUM_A\n",
    )
    sv = read_maf(maf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL)
    assert sv.variants[0].key == "17:7577100:AT:-"


def test_maf_insertion_coordinate_adjusted_to_match_vcf(tmp_path: Path) -> None:
    # MAF insertion: Start = base before insertion. Anchor-free pos is Start+1.
    maf = _write(
        tmp_path / "i.maf",
        "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\t"
        "Tumor_Seq_Allele2\tTumor_Sample_Barcode\n"
        "EGFR\t7\t55248000\t55248001\t-\tTTG\tTUM_A\n",
    )
    sv = read_maf(maf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL)
    assert sv.variants[0].key == "7:55248001:-:TTG"


def test_multiple_samples_requires_sample_id(tmp_path: Path) -> None:
    maf = _write(
        tmp_path / "m.maf",
        "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\t"
        "Tumor_Seq_Allele2\tTumor_Sample_Barcode\n"
        "KRAS\t12\t1\t1\tC\tT\tTUM_A\n"
        "BRAF\t7\t2\t2\tA\tG\tTUM_B\n",
    )
    with pytest.raises(ValueError, match="multiple"):
        read_maf(maf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL)
    sv = read_maf(maf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL, sample_id="TUM_B")
    assert sv.sample_id == "TUM_B"
    assert sv.variants[0].gene == "BRAF"


def test_maf_round_trip_preserves_keys_and_annotation(tmp_path: Path) -> None:
    sv = SampleVariants(
        sample_id="TUM_A",
        genome=Genome.GRCH38,
        assay=AssayType.TUMOR_NORMAL,
        variants=[
            Variant(
                chrom="12",
                pos=25398284,
                ref="C",
                alt="T",
                gene="KRAS",
                hgvsp="p.G12D",
                variant_classification="Missense_Mutation",
                t_depth=200,
                t_ref_count=150,
                t_alt_count=50,
                key="12:25398284:C:T",
            ),
            Variant(
                chrom="17",
                pos=7577100,
                ref="AT",
                alt="",
                gene="TP53",
                variant_classification="Frame_Shift_Del",
                t_depth=100,
                t_ref_count=80,
                t_alt_count=20,
                key="17:7577100:AT:-",
            ),
            Variant(
                chrom="7",
                pos=55248001,
                ref="",
                alt="TTG",
                gene="EGFR",
                t_depth=90,
                t_ref_count=60,
                t_alt_count=30,
                key="7:55248001:-:TTG",
            ),
        ],
    )
    out = tmp_path / "rt.maf"
    write_maf(sv, out)
    parsed = read_maf(out, genome=Genome.GRCH38, assay=AssayType.TUMOR_NORMAL)

    def fingerprint(s: SampleVariants) -> set[tuple]:
        return {
            (v.key, v.gene, v.variant_classification, v.t_depth, v.t_alt_count) for v in s.variants
        }

    assert fingerprint(parsed) == fingerprint(sv)


def test_negative_count_sentinels_become_none(tmp_path: Path) -> None:
    # GENIE and some callers use -1 as a "missing" sentinel for count/depth fields.
    maf = _write(
        tmp_path / "neg.maf",
        "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\t"
        "Tumor_Seq_Allele2\tt_depth\tt_ref_count\tt_alt_count\tgnomAD_AF\tTumor_Sample_Barcode\n"
        "KRAS\t12\t25398284\t25398284\tC\tT\t-1\t-1\t-1\t-1\tTUM_A\n",
    )
    v = read_maf(maf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL).variants[0]
    assert v.t_depth is None and v.t_ref_count is None and v.t_alt_count is None
    assert v.pop_af is None
    assert v.key == "12:25398284:C:T"


def test_segments_attached_when_provided(tmp_path: Path) -> None:
    # read_maf should accept pre-parsed segments to bundle into SampleVariants.
    maf = _write(
        tmp_path / "s.maf",
        "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\t"
        "Tumor_Seq_Allele2\tTumor_Sample_Barcode\nKRAS\t12\t1\t1\tC\tT\tTUM_A\n",
    )
    segs = [CopySegment(sample_id="TUM_A", chrom="12", start=1, end=1000, seg_mean=0.5)]
    sv = read_maf(maf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL, segments=segs)
    assert sv.segments == segs
