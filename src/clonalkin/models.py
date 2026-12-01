"""Pydantic v2 domain models for clonalkin.

These are pure, side-effect-free data containers shared by the CLI and the
(future) Pyodide web build. No I/O, no heavy imports. Variant *normalisation*
lives in :mod:`clonalkin.io.normalize`; scoring lives in :mod:`clonalkin.scoring`.
Models here only hold state and expose cheap derived properties.
"""

from __future__ import annotations

from enum import StrEnum

from pydantic import BaseModel, ConfigDict, Field

# --------------------------------------------------------------------------- #
# Enumerations
# --------------------------------------------------------------------------- #


class Genome(StrEnum):
    """Reference genome build. Never inferred — always supplied explicitly (§5)."""

    GRCH37 = "grch37"
    GRCH38 = "grch38"


class AssayType(StrEnum):
    """Sequencing assay design. Drives germline handling (§3.1)."""

    TUMOR_ONLY = "tumor-only"
    TUMOR_NORMAL = "tumor-normal"


class VariantOrigin(StrEnum):
    """How a variant is treated after classification (§3).

    A variant carries at most one *primary* origin for scoring purposes.
    ``hotspot`` is orthogonal (a somatic variant can also be a hotspot) and is
    tracked by the boolean flag on :class:`Variant`, not here.
    """

    SOMATIC = "somatic"
    GERMLINE = "germline"
    CHIP = "chip"
    UNKNOWN = "unknown"


class Verdict(StrEnum):
    """Final decision-support verdict (§2.4)."""

    RELATED = "related"
    INDEPENDENT = "independent"
    INDETERMINATE = "indeterminate"


class ConcordanceLevel(StrEnum):
    """Qualitative copy-number concordance summary (§2.5)."""

    HIGH = "high"
    MODERATE = "moderate"
    LOW = "low"
    NA = "not-assessed"


# --------------------------------------------------------------------------- #
# Variant
# --------------------------------------------------------------------------- #


class Variant(BaseModel):
    """A single small variant (SNV/indel/MNV) from one tumour sample.

    ``chrom/pos/ref/alt`` are stored in *canonical anchor-free* coordinates (see
    :mod:`clonalkin.io.normalize`): chromosome with no ``chr`` prefix, alleles
    trimmed of shared flanks, and an empty ``ref``/``alt`` string for pure
    insertions/deletions. ``key`` is the string form of that identity (e.g.
    ``"1:12345:A:T"``) used for matching between samples; human-readable display
    uses ``gene``/``hgvsp``. The parsers set both consistently.
    """

    model_config = ConfigDict(frozen=False, extra="forbid")

    # Canonical anchor-free coordinates (see clonalkin.io.normalize).
    chrom: str
    pos: int = Field(gt=0)
    ref: str  # may be "" for a pure insertion
    alt: str  # may be "" for a pure deletion

    # Canonical match key, e.g. "1:12345:A:T". Empty only before normalisation.
    key: str = ""

    # Annotation (optional — depends on input).
    gene: str | None = None
    hgvsp: str | None = None
    variant_classification: str | None = None

    # Quantitative support (optional — depends on input).
    vaf: float | None = Field(default=None, ge=0.0, le=1.0)
    t_depth: int | None = Field(default=None, ge=0)
    t_alt_count: int | None = Field(default=None, ge=0)
    t_ref_count: int | None = Field(default=None, ge=0)

    # Population frequency (gnomAD POPMAX), used for tumour-only germline flagging (§3.1).
    pop_af: float | None = Field(default=None, ge=0.0, le=1.0)

    # Classification outcome (§3). Set by classify.py; defaults to UNKNOWN pre-classification.
    origin: VariantOrigin = VariantOrigin.UNKNOWN
    is_hotspot: bool = False
    # Clinical significance string from ClinVar/OncoKB if available (e.g. "Pathogenic").
    clinical_significance: str | None = None

    @property
    def effective_vaf(self) -> float | None:
        """VAF as given, else derived from alt/depth counts when available."""
        if self.vaf is not None:
            return self.vaf
        if self.t_alt_count is not None and self.t_depth and self.t_depth > 0:
            return self.t_alt_count / self.t_depth
        return None

    @property
    def is_germline(self) -> bool:
        return self.origin is VariantOrigin.GERMLINE

    @property
    def is_chip(self) -> bool:
        return self.origin is VariantOrigin.CHIP

    @property
    def is_somatic(self) -> bool:
        return self.origin is VariantOrigin.SOMATIC


# --------------------------------------------------------------------------- #
# Copy number
# --------------------------------------------------------------------------- #


class CopySegment(BaseModel):
    """One segment from a ``.seg`` file (IGV/GISTIC layout, §5)."""

    model_config = ConfigDict(extra="forbid")

    sample_id: str
    chrom: str
    start: int = Field(ge=0)
    end: int = Field(ge=0)
    num_mark: int | None = Field(default=None, ge=0)
    seg_mean: float  # log2 ratio


# --------------------------------------------------------------------------- #
# Sample bundle
# --------------------------------------------------------------------------- #


class SampleVariants(BaseModel):
    """All parsed evidence for one tumour sample plus its provenance."""

    model_config = ConfigDict(extra="forbid")

    sample_id: str
    genome: Genome
    assay: AssayType
    variants: list[Variant] = Field(default_factory=list)
    segments: list[CopySegment] = Field(default_factory=list)

    # Provenance that must surface in the report header (§5).
    panel: str | None = None
    caller: str | None = None


# --------------------------------------------------------------------------- #
# Scoring configuration
# --------------------------------------------------------------------------- #


class ScoringConfig(BaseModel):
    """All tunable parameters. Report-only defaults — NOT clinical cutoffs (§2.4)."""

    model_config = ConfigDict(extra="forbid")

    # Explainable layer (§2.3).
    theta: float = Field(default=0.9, gt=0.0, lt=1.0)
    # Background-frequency floor for unseen variants (§2.2).
    f_min: float = Field(default=1e-5, gt=0.0, lt=1.0)
    # Cap on per-variant weight so one dubious call can't dominate (§2.2).
    max_weight: float = Field(default=12.0, gt=0.0)

    # Prior P(H_R) (§2.3).
    prior: float = Field(default=0.5, gt=0.0, lt=1.0)

    # Beta prior on the latent truncal-sharing fraction psi in the rigorous marginal
    # likelihood (§2.3). Beta(1,1) = uniform; H_I is nested at psi=0.
    psi_prior_alpha: float = Field(default=1.0, gt=0.0)
    psi_prior_beta: float = Field(default=1.0, gt=0.0)
    # Grid resolution for the 1-D numerical integration over psi.
    psi_grid_size: int = Field(default=2000, ge=64)

    # Verdict thresholds on the posterior (§2.4).
    p_related: float = Field(default=0.95, gt=0.5, lt=1.0)
    p_independent: float = Field(default=0.05, gt=0.0, lt=0.5)

    # Hard power gate (§2.4).
    min_informative: int = Field(default=3, ge=0)

    # Tumour-only germline flagging (§3.1).
    gnomad_af_threshold: float = Field(default=1e-3, gt=0.0, lt=1.0)
    # CHIP low-VAF flag threshold (§3.3).
    chip_vaf_threshold: float = Field(default=0.10, gt=0.0, lt=1.0)

    # Copy-number concordance (§2.5).
    cn_log2_threshold: float = Field(default=0.3, gt=0.0)
    cn_breakpoint_window: int = Field(default=10_000, ge=0)
    cn_bin_size: int = Field(default=1_000_000, gt=0)

    seed: int = 0


# --------------------------------------------------------------------------- #
# Results
# --------------------------------------------------------------------------- #


class EvidenceRow(BaseModel):
    """One row of the shared/private evidence table (§6.3)."""

    model_config = ConfigDict(extra="forbid")

    key: str
    gene: str | None = None
    hgvsp: str | None = None
    vaf_a: float | None = None
    vaf_b: float | None = None
    f_v: float
    weight: float
    is_hotspot: bool = False
    shared: bool = True
    # Population-AF / clinical evidence behind germline calls and germline-suspect flags
    # (§3.1). Present in gnomAD at *any* AF is a germline cue, especially at VAF≈0.5 in
    # tumour-only data where it cannot be cleanly separated from a somatic call.
    pop_af: float | None = None
    clinical_significance: str | None = None


class CopyNumberMetrics(BaseModel):
    """Copy-number concordance summary — a *separate* evidence channel (§2.5)."""

    model_config = ConfigDict(extra="forbid")

    pearson: float | None = None
    spearman: float | None = None
    altered_weighted_corr: float | None = None
    jaccard: float | None = None
    shared_breakpoints: int = 0
    n_bins: int = 0
    level: ConcordanceLevel = ConcordanceLevel.NA


class Provenance(BaseModel):
    """Software + reference versions for reproducibility (§6, §8)."""

    model_config = ConfigDict(extra="forbid")

    clonalkin_version: str
    genome: Genome
    reference_name: str | None = None
    reference_version: str | None = None
    gnomad_version: str | None = None


class PairResult(BaseModel):
    """Complete machine-readable result for one tumour pair (drives result.json)."""

    model_config = ConfigDict(extra="forbid")

    sample_a: str
    sample_b: str
    assay: AssayType

    verdict: Verdict
    posterior: float = Field(ge=0.0, le=1.0)
    bayes_factor: float = Field(ge=0.0)
    explain_score: float  # additive sum of w_v (§2.3)

    # Power / counts.
    n_shared: int = 0
    n_private_a: int = 0
    n_private_b: int = 0
    n_informative: int = 0
    power_note: str = ""

    # Evidence tables.
    shared: list[EvidenceRow] = Field(default_factory=list)
    private_a: list[EvidenceRow] = Field(default_factory=list)
    private_b: list[EvidenceRow] = Field(default_factory=list)
    germline: list[EvidenceRow] = Field(default_factory=list)
    chip_flagged: list[EvidenceRow] = Field(default_factory=list)

    copy_number: CopyNumberMetrics | None = None

    config: ScoringConfig
    provenance: Provenance
