"""Variant classification: germline / somatic / CHIP / hotspot tagging (CLAUDE.md §3).

Sets each variant's ``origin`` (somatic / germline / CHIP) and ``is_hotspot`` flag.
The downstream scorer trusts these: only ``SOMATIC`` variants enter the relatedness
test; ``GERMLINE`` and ``CHIP`` are surfaced separately and excluded.

Decision logic
--------------
Hotspots are flagged from the frequency reference (recurrence) regardless of origin.
Origin is then decided:

1. **Pathogenic predisposition** (known P/LP locus, or a P/LP ``clinical_significance``
   string, in a predisposition gene) → **GERMLINE** in *both* assay types. These are
   rare (low AF) so the population-AF filter would miss them — this is the dangerous
   shared-germline case from §1.
2. **Tumour-normal**: otherwise trust the upstream somatic filter → **SOMATIC**.
3. **Tumour-only**:
   - population AF above ``gnomad_af_threshold`` → **GERMLINE** (common SNP, §3.1);
   - CHIP-gene call with VAF below ``chip_vaf_threshold`` → **CHIP** (§3.3);
   - otherwise → **SOMATIC**.

Pure/stdlib — Pyodide-safe (the frequency lookup it uses is also pure).
"""

from __future__ import annotations

from clonalkin.models import AssayType, SampleVariants, ScoringConfig, Variant, VariantOrigin
from clonalkin.reference.frequencies import FrequencyTable
from clonalkin.reference.known import PATHOGENIC_SIGNIFICANCE, KnownVariants, bundled_known


def _is_pathogenic_predisposition(variant: Variant, known: KnownVariants) -> bool:
    if not known.is_predisposition_gene(variant.gene):
        return False
    if known.is_known_pathogenic_key(variant.key):
        return True
    sig = (variant.clinical_significance or "").strip().lower()
    return sig in PATHOGENIC_SIGNIFICANCE


def _decide_origin(
    variant: Variant,
    assay: AssayType,
    config: ScoringConfig,
    known: KnownVariants,
) -> VariantOrigin:
    if _is_pathogenic_predisposition(variant, known):
        return VariantOrigin.GERMLINE

    if assay is AssayType.TUMOR_NORMAL:
        return VariantOrigin.SOMATIC

    # Tumour-only:
    if variant.pop_af is not None and variant.pop_af > config.gnomad_af_threshold:
        return VariantOrigin.GERMLINE

    vaf = variant.effective_vaf
    if known.is_chip_gene(variant.gene) and vaf is not None and vaf < config.chip_vaf_threshold:
        return VariantOrigin.CHIP

    return VariantOrigin.SOMATIC


def classify_sample(
    sample: SampleVariants,
    *,
    config: ScoringConfig,
    frequencies: FrequencyTable,
    known: KnownVariants | None = None,
) -> SampleVariants:
    """Return a copy of ``sample`` with each variant's ``origin``/``is_hotspot`` set."""
    known = known or bundled_known()
    classified: list[Variant] = []
    for v in sample.variants:
        is_hotspot = frequencies.is_hotspot(v) or v.is_hotspot
        origin = _decide_origin(v, sample.assay, config, known)
        classified.append(v.model_copy(update={"origin": origin, "is_hotspot": is_hotspot}))
    return sample.model_copy(update={"variants": classified})
