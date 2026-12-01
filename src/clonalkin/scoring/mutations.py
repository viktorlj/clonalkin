"""Mutation-based clonal-relatedness scoring (CLAUDE.md §2.3, §2.4).

Two layers over the *somatic* shared/private variant sets (germline & CHIP are
excluded upstream by :mod:`clonalkin.classify`):

Explainable layer (always shown)
--------------------------------
Each shared variant gets an additive log-weight ``w_v = log(theta / f_v)`` (capped
at ``config.max_weight``). ``explain_score`` is their sum. Rare shared variants
dominate; shared hotspots (large ``f_v``) contribute little. This is the column a
pathologist reads to see *why*.

Rigorous layer (drives the verdict)
-----------------------------------
An Ostrovnaya-style marginal-likelihood Bayes factor that models *both* shared and
private loci against the background-frequency distribution. For every locus mutated
in at least one tumour, with per-tumour occurrence probability ``p = f_v`` (clamped),
the coincidental-sharing probability under **independence** (H_I), conditioned on
"mutated in ≥1", is

    a = P_I(shared | ≥1) = p / (2 - p)        (and P_I(private | ≥1) = 1 - a).

Under **relatedness** (H_R) we add a latent truncal-sharing fraction ``psi`` — a
locus is shared either because it is truncal (prob ``psi``) or by the same background
coincidence (prob ``(1-psi)·a``):

    P_R(shared | ≥1)  = psi + (1-psi)·a
    P_R(private | ≥1) = (1-psi)·(1-a)

H_I is nested at ``psi = 0``. The Bayes factor marginalises ``psi`` over a Beta prior:

    BF = ∫_0^1  [ L_R(psi) / L_I ] · Beta(psi; alpha, beta)  dpsi

computed by 1-D numerical integration in log-space (overflow-safe). This is why
shared *hotspots* barely move the verdict (their ``a`` is large, so sharing them is
already expected under H_I) while shared *rare* variants move it a lot — without any
naive multiplication of correlated signals.

The posterior follows §2.3: ``P(H_R|data) = BF·prior / (BF·prior + (1-prior))``,
computed via the log-odds to stay finite for astronomical BFs.

NOTE (Phase 8): cross-validate this BF against the R ``Clonality`` package on
identical inputs and record agreement/divergence in ``findings.md``. The interface
for that is ``score_pair`` + the per-locus ``f_v`` table; the model constants
(``psi`` prior, the ``a = p/(2-p)`` conditioning) are the documented knobs to reconcile.

numpy-only numerics → Pyodide-safe.
"""

from __future__ import annotations

import math

import numpy as np
from numpy.typing import NDArray

from clonalkin.models import (
    EvidenceRow,
    PairResult,
    Provenance,
    SampleVariants,
    ScoringConfig,
    Variant,
    VariantOrigin,
    Verdict,
)
from clonalkin.reference.frequencies import FrequencyTable


def _explain_weight(f_v: float, config: ScoringConfig) -> float:
    """Additive evidence weight ``w_v = log(theta / f_v)``, capped above (§2.3)."""
    return min(math.log(config.theta / f_v), config.max_weight)


def _beta_logpdf(x: NDArray[np.float64], alpha: float, beta: float) -> NDArray[np.float64]:
    """log Beta(x; alpha, beta) density (vectorised). Beta(1,1) → 0 everywhere."""
    log_b = math.lgamma(alpha) + math.lgamma(beta) - math.lgamma(alpha + beta)
    return (alpha - 1.0) * np.log(x) + (beta - 1.0) * np.log1p(-x) - log_b


def _log_bayes_factor(
    shared_fv: NDArray[np.float64],
    private_fv: NDArray[np.float64],
    config: ScoringConfig,
) -> float:
    """log of the marginal-likelihood Bayes factor BF = L(H_R)/L(H_I) (see module docstring)."""
    a_shared = shared_fv / (2.0 - shared_fv)
    a_private = private_fv / (2.0 - private_fv)

    # H_I log-likelihood (constant in psi).
    log_li = float(np.sum(np.log(a_shared)) + np.sum(np.log1p(-a_private)))

    # Grid over psi in (0, 1), excluding the exact endpoints.
    n = config.psi_grid_size
    psi = (np.arange(n, dtype=np.float64) + 0.5) / n
    dpsi = 1.0 / n

    # log L_R(psi): shared term varies per locus; private term is sum log((1-psi)(1-a)).
    if a_shared.size:
        shared_term = np.log(psi[:, None] + (1.0 - psi)[:, None] * a_shared[None, :]).sum(axis=1)
    else:
        shared_term = np.zeros_like(psi)
    private_term = a_private.size * np.log1p(-psi) + float(np.sum(np.log1p(-a_private)))
    log_lr = shared_term + private_term

    d = log_lr - log_li + _beta_logpdf(psi, config.psi_prior_alpha, config.psi_prior_beta)
    # BF = sum_k exp(d_k) * dpsi  → logsumexp for stability.
    m = float(np.max(d))
    return m + math.log(float(np.sum(np.exp(d - m))) * dpsi)


def _posterior_from_logbf(log_bf: float, prior: float) -> float:
    """P(H_R|data) via log-odds (finite even for astronomically large BF)."""
    log_odds = log_bf + math.log(prior / (1.0 - prior))
    # logistic, computed stably
    if log_odds >= 0:
        return 1.0 / (1.0 + math.exp(-log_odds))
    e = math.exp(log_odds)
    return e / (1.0 + e)


def _row(
    key: str,
    a: Variant | None,
    b: Variant | None,
    f_v: float,
    weight: float,
    *,
    shared: bool,
) -> EvidenceRow:
    ref = a or b
    assert ref is not None
    pop_af = next((v.pop_af for v in (a, b) if v is not None and v.pop_af is not None), None)
    clin = next(
        (v.clinical_significance for v in (a, b) if v is not None and v.clinical_significance),
        None,
    )
    return EvidenceRow(
        key=key,
        gene=ref.gene,
        hgvsp=ref.hgvsp,
        vaf_a=a.effective_vaf if a else None,
        vaf_b=b.effective_vaf if b else None,
        f_v=f_v,
        weight=weight,
        is_hotspot=bool((a and a.is_hotspot) or (b and b.is_hotspot)),
        shared=shared,
        pop_af=pop_af,
        clinical_significance=clin,
    )


def score_pair(
    sample_a: SampleVariants,
    sample_b: SampleVariants,
    *,
    frequencies: FrequencyTable,
    config: ScoringConfig,
    clonalkin_version: str | None = None,
) -> PairResult:
    """Score a *classified* pair → :class:`PairResult` (mutation channel).

    ``sample_a``/``sample_b`` must already be classified (origins set); only
    ``SOMATIC`` variants enter the test, ``GERMLINE``/``CHIP`` go to their report
    sections.
    """
    som_a = {v.key: v for v in sample_a.variants if v.origin is VariantOrigin.SOMATIC}
    som_b = {v.key: v for v in sample_b.variants if v.origin is VariantOrigin.SOMATIC}

    # Iterate keys in sorted order: set iteration depends on PYTHONHASHSEED, so this
    # (plus the tie-break below) makes row order — and result.json — deterministic
    # across processes.
    shared_keys = sorted(som_a.keys() & som_b.keys())
    private_a_keys = sorted(som_a.keys() - som_b.keys())
    private_b_keys = sorted(som_b.keys() - som_a.keys())

    def hot(v: Variant) -> bool:
        return v.is_hotspot or frequencies.is_hotspot(v)

    shared_rows: list[EvidenceRow] = []
    shared_fv: list[float] = []
    for k in shared_keys:
        va, vb = som_a[k], som_b[k]
        f_v = frequencies.lookup(va, config=config)
        shared_fv.append(f_v)
        row = _row(k, va, vb, f_v, _explain_weight(f_v, config), shared=True)
        row.is_hotspot = hot(va) or hot(vb)
        shared_rows.append(row)
    # Strongest evidence first; ties broken by key for a stable, reproducible order.
    shared_rows.sort(key=lambda r: (-r.weight, r.key))

    private_fv: list[float] = []
    private_a_rows: list[EvidenceRow] = []
    for k in private_a_keys:
        va = som_a[k]
        f_v = frequencies.lookup(va, config=config)
        private_fv.append(f_v)
        r = _row(k, va, None, f_v, _explain_weight(f_v, config), shared=False)
        r.is_hotspot = hot(va)
        private_a_rows.append(r)
    private_a_rows.sort(key=lambda r: (-r.weight, r.key))
    private_b_rows: list[EvidenceRow] = []
    for k in private_b_keys:
        vb = som_b[k]
        f_v = frequencies.lookup(vb, config=config)
        private_fv.append(f_v)
        r = _row(k, None, vb, f_v, _explain_weight(f_v, config), shared=False)
        r.is_hotspot = hot(vb)
        private_b_rows.append(r)
    private_b_rows.sort(key=lambda r: (-r.weight, r.key))

    explain_score = float(sum(r.weight for r in shared_rows))
    log_bf = _log_bayes_factor(
        np.asarray(shared_fv, dtype=np.float64),
        np.asarray(private_fv, dtype=np.float64),
        config,
    )
    posterior = _posterior_from_logbf(log_bf, config.prior)
    bayes_factor = math.exp(log_bf) if log_bf < 700.0 else 1e300

    # Informative = somatic union variants excluding hotspots (§2.4 "after hotspot handling").
    all_rows = shared_rows + private_a_rows + private_b_rows
    n_informative = sum(1 for r in all_rows if not r.is_hotspot)

    if n_informative < config.min_informative:
        verdict = Verdict.INDETERMINATE
        power_note = (
            f"Indeterminate — insufficient power: {n_informative} informative somatic "
            f"variant(s) (shared+private, excluding hotspots); {config.min_informative} required. "
            f"Panel too small to decide for this pair."
        )
    else:
        if posterior >= config.p_related:
            verdict = Verdict.RELATED
        elif posterior <= config.p_independent:
            verdict = Verdict.INDEPENDENT
        else:
            verdict = Verdict.INDETERMINATE
        power_note = f"{n_informative} informative somatic variant(s) (shared+private)."

    germline_rows = _origin_rows(sample_a, sample_b, VariantOrigin.GERMLINE, frequencies, config)
    chip_rows = _origin_rows(sample_a, sample_b, VariantOrigin.CHIP, frequencies, config)

    meta = frequencies.meta
    provenance = Provenance(
        clonalkin_version=clonalkin_version or _version(),
        genome=sample_a.genome,
        reference_name=_meta_str(meta, "reference_name"),
        reference_version=_meta_str(meta, "reference_version") or _meta_str(meta, "genie_version"),
    )

    return PairResult(
        sample_a=sample_a.sample_id,
        sample_b=sample_b.sample_id,
        assay=sample_a.assay,
        verdict=verdict,
        posterior=posterior,
        bayes_factor=bayes_factor,
        explain_score=explain_score,
        n_shared=len(shared_keys),
        n_private_a=len(private_a_keys),
        n_private_b=len(private_b_keys),
        n_informative=n_informative,
        power_note=power_note,
        shared=shared_rows,
        private_a=private_a_rows,
        private_b=private_b_rows,
        germline=germline_rows,
        chip_flagged=chip_rows,
        copy_number=None,
        config=config,
        provenance=provenance,
    )


def _origin_rows(
    sample_a: SampleVariants,
    sample_b: SampleVariants,
    origin: VariantOrigin,
    frequencies: FrequencyTable,
    config: ScoringConfig,
) -> list[EvidenceRow]:
    """Build report rows for a non-scored origin (germline / CHIP), unioned across samples."""
    by_a = {v.key: v for v in sample_a.variants if v.origin is origin}
    by_b = {v.key: v for v in sample_b.variants if v.origin is origin}
    rows: list[EvidenceRow] = []
    for k in sorted(by_a.keys() | by_b.keys()):
        va, vb = by_a.get(k), by_b.get(k)
        ref = va or vb
        assert ref is not None
        f_v = frequencies.lookup(ref, config=config)
        rows.append(
            _row(k, va, vb, f_v, _explain_weight(f_v, config), shared=k in by_a and k in by_b)
        )
    return rows


def _version() -> str:
    from clonalkin import __version__

    return __version__


def _meta_str(meta: dict[str, object], key: str) -> str | None:
    value = meta.get(key)
    return str(value) if isinstance(value, str) else None
