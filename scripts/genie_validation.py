"""Real-data validation of clonalkin on AACR GENIE multi-sample patients (Phase 8).

GENIE patients with two same-panel samples are scored and stratified by broad
CANCER_TYPE concordance — a *weak* semi-label: same-type pairs are enriched for
clonally-related sampling (primary + metastasis / repeat biopsy), different-type
pairs are enriched for independent primaries. There is no clean ground truth (a
cross-site metastasis is often relabelled with a different CANCER_TYPE), so this
checks behaviour and discrimination, not accuracy.

Builds (or reuses) a GENIE-derived frequency table, then reports per-stratum
posterior summaries plus illustrative pairs.

    uv run python scripts/genie_validation.py --genie /path/to/Genie_V18 [--cap 300]
"""

from __future__ import annotations

import argparse
import io
import statistics as st
from collections import Counter
from pathlib import Path

import polars as pl

from clonalkin.classify import classify_sample
from clonalkin.io.maf import read_maf
from clonalkin.models import AssayType, Genome, ScoringConfig
from clonalkin.reference.build import build_reference
from clonalkin.reference.frequencies import load_frequencies
from clonalkin.scoring.mutations import score_pair

_MAF_COLUMNS = [
    "Hugo_Symbol",
    "Chromosome",
    "Start_Position",
    "Reference_Allele",
    "Tumor_Seq_Allele2",
    "Variant_Classification",
    "HGVSp_Short",
    "t_depth",
    "t_ref_count",
    "t_alt_count",
    "Tumor_Sample_Barcode",
]


def _select_pairs(genie: Path, cap: int) -> list[tuple[str, str, bool]]:
    cs = pl.read_csv(
        genie / "data_clinical_sample.txt",
        separator="\t",
        comment_prefix="#",
        infer_schema_length=0,
    )
    grp = (
        cs.group_by(["PATIENT_ID", "SEQ_ASSAY_ID"])
        .agg(pl.col("SAMPLE_ID"), pl.col("CANCER_TYPE"))
        .filter(pl.col("SAMPLE_ID").list.len() == 2)
    )
    same: list[tuple[str, str, bool]] = []
    diff: list[tuple[str, str, bool]] = []
    for r in grp.iter_rows(named=True):
        a, b = r["SAMPLE_ID"]
        ca, cb = r["CANCER_TYPE"]
        if not ca or not cb:
            continue
        (same if ca == cb else diff).append((a, b, ca == cb))
    return same[:cap] + diff[:cap]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genie", required=True, type=Path, help="GENIE release directory")
    ap.add_argument("--cap", type=int, default=300, help="max pairs per stratum")
    ap.add_argument(
        "--reference", type=Path, default=Path("/tmp/clonalkin_genie/genie_freq.parquet")
    )
    args = ap.parse_args()
    cfg = ScoringConfig()

    if not args.reference.exists():
        args.reference.parent.mkdir(parents=True, exist_ok=True)
        print("building GENIE frequency table…")
        build_reference(
            args.genie / "data_mutations_extended.txt",
            None,
            args.reference,
            genie_version="18.0-public",
        )
    freq = load_frequencies(args.reference)

    pairs = _select_pairs(args.genie, args.cap)
    barcodes = {s for a, b, _ in pairs for s in (a, b)}
    mut = pl.read_csv(
        args.genie / "data_mutations_extended.txt",
        separator="\t",
        comment_prefix="#",
        infer_schema_length=0,
        columns=_MAF_COLUMNS,
    ).filter(pl.col("Tumor_Sample_Barcode").is_in(list(barcodes)))
    by_bc = {
        (k[0] if isinstance(k, tuple) else k): df
        for k, df in mut.partition_by("Tumor_Sample_Barcode", as_dict=True).items()
    }

    def sample_for(bc: str):
        df = by_bc.get(bc)
        if df is None:
            return None
        buf = io.BytesIO()
        df.write_csv(buf, separator="\t")
        buf.seek(0)
        sv = read_maf(buf, genome=Genome.GRCH37, assay=AssayType.TUMOR_ONLY)
        return classify_sample(sv, config=cfg, frequencies=freq)

    posteriors: dict[bool, list[float]] = {True: [], False: []}
    verdicts: dict[bool, Counter[str]] = {True: Counter(), False: Counter()}
    for a, b, same_type in pairs:
        sa, sb = sample_for(a), sample_for(b)
        if sa is None or sb is None:
            continue
        r = score_pair(sa, sb, frequencies=freq, config=cfg)
        posteriors[same_type].append(r.posterior)
        verdicts[same_type][r.verdict.value] += 1

    for same_type, label in ((True, "SAME broad cancer type"), (False, "DIFFERENT cancer type")):
        p = posteriors[same_type]
        if not p:
            print(f"{label}: no pairs")
            continue
        print(
            f"{label}: n={len(p)} medianP={st.median(p):.3f} meanP={st.mean(p):.3f} "
            f"related(P>=.95)={sum(x >= 0.95 for x in p)} "
            f"indep(P<=.05)={sum(x <= 0.05 for x in p)} {dict(verdicts[same_type])}"
        )


if __name__ == "__main__":
    main()
