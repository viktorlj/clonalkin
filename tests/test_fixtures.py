"""Guard the committed ground-truth fixtures against drift.

The synthetic pairs under ``tests/data`` are the reference every later phase is
tested against. These tests assert the on-disk MAFs are parseable and agree with
their ``truth.json`` (shared trunk present in both samples; injected confounders
present in both).
"""

import json
from pathlib import Path

from clonalkin.io.maf import read_maf
from clonalkin.models import AssayType, Genome

FIXTURE = Path(__file__).parent / "data" / "related_small"


def test_fixture_parses_and_matches_truth() -> None:
    truth = json.loads((FIXTURE / "truth.json").read_text())
    a = read_maf(FIXTURE / "sample_a.maf", genome=Genome.GRCH38, assay=AssayType.TUMOR_NORMAL)
    b = read_maf(FIXTURE / "sample_b.maf", genome=Genome.GRCH38, assay=AssayType.TUMOR_NORMAL)
    a_keys = {v.key for v in a.variants}
    b_keys = {v.key for v in b.variants}

    shared = set(truth["shared_somatic_keys"])
    assert shared, "related fixture must have a shared trunk"
    assert shared <= a_keys and shared <= b_keys

    injected = (
        set(truth["germline_common_keys"])
        | set(truth["germline_pathogenic_keys"])
        | set(truth["hotspot_keys"])
    )
    assert injected <= a_keys and injected <= b_keys
