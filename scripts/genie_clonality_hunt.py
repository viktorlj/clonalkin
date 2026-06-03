"""Pan-cancer clonality hunt on AACR GENIE (Phase 8 real-data validation).

For each cancer type, finds same-patient pairs sequenced on the **same MSK-IMPACT
panel** (so private calls are not just coverage differences) and scores them. Prints
a per-type verdict distribution and, for independent calls, an example pair with its
discordant driver genes — independent primaries of the same type should carry
mutually-exclusive drivers (e.g. EGFR vs KRAS in lung), which corroborates the call
beyond the (unreliable) clinical label.

    uv run python scripts/genie_clonality_hunt.py --genie /path/to/Genie_V18 [--cap 500]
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
from clonalkin.reference.frequencies import load_frequencies
from clonalkin.scoring.mutations import score_pair

_TYPES = [
    "Non-Small Cell Lung Cancer",
    "Colorectal Cancer",
    "Breast Cancer",
    "Melanoma",
    "Pancreatic Cancer",
    "Glioma",
    "Bladder Cancer",
    "Prostate Cancer",
    "Endometrial Cancer",
    "Ovarian Cancer",
]
_DRIVERS = {
    "KRAS",
    "EGFR",
    "BRAF",
    "NRAS",
    "HRAS",
    "TP53",
    "APC",
    "PIK3CA",
    "PTEN",
    "IDH1",
    "IDH2",
    "ALK",
    "RET",
    "ROS1",
    "MET",
    "ERBB2",
    "CDH1",
    "VHL",
    "KEAP1",
    "STK11",
    "SMAD4",
    "GNAS",
    "CTNNB1",
    "FBXW7",
    "NF1",
    "RB1",
    "ARID1A",
    "AKT1",
    "FGFR2",
    "FGFR3",
    "KIT",
    "ESR1",
}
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


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genie", required=True, type=Path)
    ap.add_argument("--cap", type=int, default=500, help="max pairs per cancer type")
    ap.add_argument(
        "--reference", type=Path, default=Path("/tmp/clonalkin_genie/genie_freq.parquet")
    )
    args = ap.parse_args()
    cfg = ScoringConfig()
    freq = load_frequencies(args.reference)

    cs = pl.read_csv(
        args.genie / "data_clinical_sample.txt",
        separator="\t",
        comment_prefix="#",
        infer_schema_length=0,
    ).filter(pl.col("SEQ_ASSAY_ID").str.starts_with("MSK-IMPACT"))

    type_pairs: dict[str, list[tuple[str, str]]] = {}
    for ct in _TYPES:
        grp = (
            cs.filter(pl.col("CANCER_TYPE") == ct)
            .group_by(["PATIENT_ID", "SEQ_ASSAY_ID"])
            .agg(pl.col("SAMPLE_ID"))
            .filter(pl.col("SAMPLE_ID").list.len() >= 2)
        )
        type_pairs[ct] = [
            (r["SAMPLE_ID"][0], r["SAMPLE_ID"][1]) for r in grp.iter_rows(named=True)
        ][: args.cap]

    barcodes = {s for prs in type_pairs.values() for p in prs for s in p}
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

    print(
        f"{'cancer type':30s} {'n':>4} {'rel%':>5} {'ind%':>5} {'indet%':>6} {'medP':>5}  example"
    )
    for ct in _TYPES:
        posteriors: list[float] = []
        verd: Counter[str] = Counter()
        exemplar: tuple[float, list[str], int] | None = None
        for a, b in type_pairs[ct]:
            sa, sb = sample_for(a), sample_for(b)
            if sa is None or sb is None:
                continue
            r = score_pair(sa, sb, frequencies=freq, config=cfg)
            posteriors.append(r.posterior)
            verd[r.verdict.value] += 1
            if r.verdict.value == "independent" and r.n_shared == 0:
                da = {v.gene for v in sa.variants if v.gene in _DRIVERS}
                db = {v.gene for v in sb.variants if v.gene in _DRIVERS}
                disc = sorted(da ^ db)
                if exemplar is None or len(disc) > len(exemplar[1]):
                    exemplar = (r.posterior, disc, r.n_private_a + r.n_private_b)
        n = len(posteriors)
        if not n:
            continue
        ex = (
            f"P={exemplar[0]:.3f} priv={exemplar[2]} drivers±={exemplar[1][:6]}"
            if exemplar
            else "(no independent)"
        )
        print(
            f"{ct:30s} {n:>4} {100 * verd['related'] / n:>5.0f} "
            f"{100 * verd['independent'] / n:>5.0f} {100 * verd['indeterminate'] / n:>6.0f} "
            f"{st.median(posteriors):>5.2f}  {ex}"
        )


if __name__ == "__main__":
    main()
