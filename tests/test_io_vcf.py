"""Tests for VCF parsing/writing (CLAUDE.md §5)."""

from pathlib import Path

import pytest

from clonalkin.io.maf import read_maf
from clonalkin.io.vcf import read_vcf, write_vcf
from clonalkin.models import AssayType, Genome, SampleVariants, Variant

_HDR = (
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=ANN,Number=.,Type=String,Description="Functional annotations">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
)


def _write(path: Path, body: str, samples: str = "TUM_A") -> Path:
    path.write_text(
        _HDR + f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n" + body
    )
    return path


def test_reads_basic_snv_with_depth(tmp_path: Path) -> None:
    vcf = _write(
        tmp_path / "a.vcf",
        "12\t25398284\t.\tC\tT\t.\tPASS\t.\tGT:AD:DP\t0/1:150,50:200\n",
    )
    sv = read_vcf(vcf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL)
    assert len(sv.variants) == 1
    v = sv.variants[0]
    assert v.key == "12:25398284:C:T"
    assert v.t_alt_count == 50
    assert v.t_ref_count == 150
    assert v.t_depth == 200
    assert v.effective_vaf == pytest.approx(0.25)


def test_vcf_deletion_matches_maf_deletion(tmp_path: Path) -> None:
    # VCF anchored deletion AT>A at pos 7577099 == MAF deletion of T at 7577100.
    vcf = _write(
        tmp_path / "d.vcf",
        "17\t7577099\t.\tAT\tA\t.\tPASS\t.\tGT\t0/1\n",
    )
    sv = read_vcf(vcf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL)
    assert sv.variants[0].key == "17:7577100:T:-"


def test_multiallelic_site_splits(tmp_path: Path) -> None:
    vcf = _write(
        tmp_path / "m.vcf",
        "5\t100\t.\tA\tT,TG\t.\tPASS\t.\tGT:AD:DP\t1/2:50,30,20:100\n",
    )
    sv = read_vcf(vcf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL)
    keys = {v.key: v for v in sv.variants}
    assert set(keys) == {"5:100:A:T", "5:100:A:TG"}
    assert keys["5:100:A:T"].t_alt_count == 30
    assert keys["5:100:A:TG"].t_alt_count == 20


def test_ann_annotation_parsed(tmp_path: Path) -> None:
    ann = (
        "ANN=T|missense_variant|MODERATE|KRAS|ENSG|transcript|ENST|"
        "protein_coding|1/1|c.35G>A|p.Gly12Asp|"
    )
    vcf = _write(
        tmp_path / "ann.vcf",
        f"12\t25398284\t.\tC\tT\t.\tPASS\t{ann}\tGT\t0/1\n",
    )
    sv = read_vcf(vcf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL)
    v = sv.variants[0]
    assert v.gene == "KRAS"
    assert v.hgvsp == "p.Gly12Asp"


def test_csq_pop_af_and_clin_sig_parsed(tmp_path: Path) -> None:
    # Real VEP CSQ exposes population AF (gnomAD_AF, MAX_AF/popmax) and CLIN_SIG;
    # these drive tumour-only germline filtering (§3.1) and must reach the Variant.
    csq_hdr = (
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations '
        "from Ensembl VEP. Format: Allele|Consequence|SYMBOL|HGVSp|gnomAD_AF|MAX_AF|"
        'CLIN_SIG">\n'
    )
    hdr = _HDR + csq_hdr + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUM_A\n"
    # MAX_AF (popmax) should win over the lower gnomAD_AF.
    body = (
        "20\t57484420\t.\tC\tT\t.\tPASS\t"
        "CSQ=T|synonymous_variant|GNAS|p.Pro465%3D|0.001845|0.03174|benign\t"
        "GT:AD:DP\t0/1:90,10:100\n"
    )
    vcf = tmp_path / "csq.vcf"
    vcf.write_text(hdr + body)
    sv = read_vcf(vcf, genome=Genome.GRCH37, assay=AssayType.TUMOR_ONLY)
    v = sv.variants[0]
    assert v.gene == "GNAS"
    assert v.hgvsp == "p.Pro465%3D"
    assert v.pop_af == pytest.approx(0.03174)  # popmax preferred over gnomAD_AF
    assert v.clinical_significance == "benign"


def test_csq_pop_af_falls_back_to_gnomad_when_no_max_af(tmp_path: Path) -> None:
    csq_hdr = (
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: '
        'Allele|Consequence|SYMBOL|HGVSp|gnomAD_AF|MAX_AF|CLIN_SIG">\n'
    )
    hdr = _HDR + csq_hdr + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUM_A\n"
    body = "1\t100\t.\tC\tT\t.\tPASS\tCSQ=T|missense_variant|FOO|p.X|0.0021||\tGT\t0/1\n"
    vcf = tmp_path / "csq2.vcf"
    vcf.write_text(hdr + body)
    v = read_vcf(vcf, genome=Genome.GRCH37, assay=AssayType.TUMOR_ONLY).variants[0]
    assert v.pop_af == pytest.approx(0.0021)
    assert v.clinical_significance is None


def test_multi_sample_requires_sample_id(tmp_path: Path) -> None:
    vcf = _write(
        tmp_path / "ms.vcf",
        "12\t1\t.\tC\tT\t.\tPASS\t.\tGT:AD:DP\t0/1:10,5:15\t0/0:20,0:20\n",
        samples="TUMOR\tNORMAL",
    )
    with pytest.raises(ValueError, match=r"multiple|sample"):
        read_vcf(vcf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL)
    sv = read_vcf(vcf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL, sample_id="TUMOR")
    assert sv.variants[0].t_alt_count == 5


def test_vcf_round_trip_preserves_keys(tmp_path: Path) -> None:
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
                hgvsp="p.Gly12Asp",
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
    out = tmp_path / "rt.vcf"
    write_vcf(sv, out)
    parsed = read_vcf(out, genome=Genome.GRCH38, assay=AssayType.TUMOR_NORMAL)

    def fp(s: SampleVariants) -> set[tuple]:
        return {(v.key, v.gene, v.hgvsp, v.t_depth, v.t_alt_count) for v in s.variants}

    assert fp(parsed) == fp(sv)


def test_indel_matching_invariant_across_maf_and_vcf(tmp_path: Path) -> None:
    """The same deletion via MAF and via VCF must yield the same key (§3.5)."""
    maf = tmp_path / "x.maf"
    maf.write_text(
        "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\t"
        "Tumor_Seq_Allele2\tTumor_Sample_Barcode\nTP53\t17\t7577100\t7577100\tT\t-\tS\n"
    )
    vcf = _write(tmp_path / "x.vcf", "17\t7577099\t.\tAT\tA\t.\tPASS\t.\tGT\t0/1\n")
    mk = read_maf(maf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL).variants[0].key
    vk = read_vcf(vcf, genome=Genome.GRCH37, assay=AssayType.TUMOR_NORMAL).variants[0].key
    assert mk == vk == "17:7577100:T:-"
