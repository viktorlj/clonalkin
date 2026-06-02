"""Tests for .seg copy-number parsing/writing (CLAUDE.md §5)."""

from pathlib import Path

from clonalkin.io.seg import read_seg, write_seg
from clonalkin.models import CopySegment


def _write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def test_reads_standard_seg(tmp_path: Path) -> None:
    seg = _write(
        tmp_path / "a.seg",
        "ID\tchrom\tloc.start\tloc.end\tnum.mark\tseg.mean\n"
        "TUM_A\t1\t1000\t50000\t120\t0.45\n"
        "TUM_A\tX\t1\t9999\t40\t-0.80\n",
    )
    segs = read_seg(seg)
    assert len(segs) == 2
    assert segs[0].sample_id == "TUM_A"
    assert segs[0].chrom == "1"
    assert segs[0].start == 1000
    assert segs[0].end == 50000
    assert segs[0].num_mark == 120
    assert segs[0].seg_mean == 0.45
    assert segs[1].chrom == "X"  # sex chromosome preserved


def test_chr_prefix_normalised(tmp_path: Path) -> None:
    seg = _write(
        tmp_path / "c.seg",
        "ID\tchrom\tloc.start\tloc.end\tseg.mean\nS\tchr7\t1\t100\t1.2\n",
    )
    assert read_seg(seg)[0].chrom == "7"


def test_alternative_column_names(tmp_path: Path) -> None:
    seg = _write(
        tmp_path / "alt.seg",
        "Sample\tChromosome\tStart\tEnd\tSeg.Mean\nS\t3\t10\t20\t0.1\n",
    )
    s = read_seg(seg)[0]
    assert s.sample_id == "S" and s.chrom == "3" and s.seg_mean == 0.1


def test_filter_by_sample_id(tmp_path: Path) -> None:
    seg = _write(
        tmp_path / "m.seg",
        "ID\tchrom\tloc.start\tloc.end\tseg.mean\nA\t1\t1\t100\t0.1\nB\t1\t1\t100\t0.9\n",
    )
    segs = read_seg(seg, sample_id="B")
    assert len(segs) == 1 and segs[0].sample_id == "B" and segs[0].seg_mean == 0.9


def test_seg_round_trip(tmp_path: Path) -> None:
    segs = [
        CopySegment(sample_id="S", chrom="1", start=1, end=1000, num_mark=50, seg_mean=0.3),
        CopySegment(sample_id="S", chrom="2", start=2000, end=3000, num_mark=None, seg_mean=-0.5),
    ]
    out = tmp_path / "rt.seg"
    write_seg(segs, out)
    parsed = read_seg(out)
    assert [(s.chrom, s.start, s.end, s.seg_mean) for s in parsed] == [
        ("1", 1, 1000, 0.3),
        ("2", 2000, 3000, -0.5),
    ]
