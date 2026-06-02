"""Copy-number concordance — a separate, supporting evidence channel (CLAUDE.md §2.5).

This is deliberately **not** multiplied into the mutation Bayes factor: the two
signals are correlated and double-counting fabricates confidence. ``score_pair`` has
no copy-number input; the verdict comes from mutations alone. These metrics are
woven into the narrative qualitatively (and an opt-in combined heuristic, off by
default, may live in :mod:`clonalkin.scoring.combine`).

We bin the genome into fixed bins, assign each bin the log2 ratio of the segment
covering its midpoint (per sample), then over the bins covered in *both* samples:

- Pearson and Spearman correlation of binned log2 ratios;
- an **altered-bin-weighted** correlation (weights = max(|log2_a|, |log2_b|)) so
  concordance in the flat baseline doesn't dominate;
- **Jaccard** of concordant gains/losses called at ``cn_log2_threshold``;
- **shared breakpoints**: internal segment junctions coinciding within
  ``cn_breakpoint_window`` — focal coincident breakpoints are strong, hard-to-fake
  evidence and are surfaced prominently.

A qualitative ``ConcordanceLevel`` summarises the channel. numpy-only → Pyodide-safe.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from clonalkin.io.normalize import normalize_chrom
from clonalkin.models import ConcordanceLevel, CopyNumberMetrics, CopySegment, ScoringConfig

# Qualitative-level thresholds (interpretive, not clinical).
_HIGH_CORR = 0.7
_HIGH_JACCARD = 0.5
_LOW_CORR = 0.3
_LOW_JACCARD = 0.2


def _by_chrom(segments: list[CopySegment]) -> dict[str, list[CopySegment]]:
    out: dict[str, list[CopySegment]] = {}
    for s in segments:
        out.setdefault(normalize_chrom(s.chrom), []).append(s)
    for segs in out.values():
        segs.sort(key=lambda s: s.start)
    return out


def _bin_values(
    by_chrom: dict[str, list[CopySegment]], bin_size: int
) -> dict[tuple[str, int], float]:
    """Map each covered bin (chrom, bin_index) → log2 of the segment over its midpoint."""
    values: dict[tuple[str, int], float] = {}
    for chrom, segs in by_chrom.items():
        max_end = max(s.end for s in segs)
        k = 0
        while k * bin_size <= max_end:
            mid = k * bin_size + bin_size // 2
            for s in segs:
                if s.start <= mid <= s.end:
                    values[(chrom, k)] = s.seg_mean
                    break
            k += 1
    return values


def _breakpoints(by_chrom: dict[str, list[CopySegment]]) -> dict[str, list[int]]:
    """Internal segment junctions per chrom (excludes the outermost coverage edges)."""
    out: dict[str, list[int]] = {}
    for chrom, segs in by_chrom.items():
        bps = [segs[i].end for i in range(len(segs) - 1)]
        if bps:
            out[chrom] = sorted(bps)
    return out


def _pearson(a: NDArray[np.float64], b: NDArray[np.float64]) -> float | None:
    if a.size < 2 or a.std() == 0 or b.std() == 0:
        return None
    r = float(np.corrcoef(a, b)[0, 1])
    return None if np.isnan(r) else r


def _spearman(a: NDArray[np.float64], b: NDArray[np.float64]) -> float | None:
    if a.size < 2:
        return None
    ra = np.argsort(np.argsort(a)).astype(np.float64)
    rb = np.argsort(np.argsort(b)).astype(np.float64)
    return _pearson(ra, rb)


def _weighted_corr(
    a: NDArray[np.float64], b: NDArray[np.float64], w: NDArray[np.float64]
) -> float | None:
    if a.size < 2 or w.sum() <= 0:
        return None
    ma = float(np.sum(w * a) / np.sum(w))
    mb = float(np.sum(w * b) / np.sum(w))
    cov = float(np.sum(w * (a - ma) * (b - mb)))
    va = float(np.sum(w * (a - ma) ** 2))
    vb = float(np.sum(w * (b - mb) ** 2))
    if va <= 0 or vb <= 0:
        return None
    return cov / np.sqrt(va * vb)


def _calls(values: NDArray[np.float64], threshold: float) -> NDArray[np.int8]:
    """+1 gain, -1 loss, 0 neutral."""
    calls = np.zeros(values.shape, dtype=np.int8)
    calls[values > threshold] = 1
    calls[values < -threshold] = -1
    return calls


def _jaccard(calls_a: NDArray[np.int8], calls_b: NDArray[np.int8]) -> float | None:
    altered = (calls_a != 0) | (calls_b != 0)
    union = int(np.sum(altered))
    if union == 0:
        return None
    concordant = int(np.sum((calls_a == calls_b) & (calls_a != 0)))
    return concordant / union


def _count_shared_breakpoints(
    bps_a: dict[str, list[int]], bps_b: dict[str, list[int]], window: int
) -> int:
    shared = 0
    for chrom, positions_a in bps_a.items():
        positions_b = bps_b.get(chrom)
        if not positions_b:
            continue
        arr_b = np.asarray(positions_b)
        for p in positions_a:
            if np.any(np.abs(arr_b - p) <= window):
                shared += 1
    return shared


def _level(
    weighted_corr: float | None,
    jaccard: float | None,
    shared_breakpoints: int,
    n_bins: int,
) -> ConcordanceLevel:
    if n_bins < 2 and shared_breakpoints == 0:
        return ConcordanceLevel.NA
    corr = weighted_corr if weighted_corr is not None else 0.0
    jac = jaccard if jaccard is not None else 0.0
    if (corr >= _HIGH_CORR and jac >= _HIGH_JACCARD) or shared_breakpoints >= 3:
        return ConcordanceLevel.HIGH
    if corr < _LOW_CORR and jac < _LOW_JACCARD and shared_breakpoints == 0:
        return ConcordanceLevel.LOW
    return ConcordanceLevel.MODERATE


def copy_number_concordance(
    segments_a: list[CopySegment],
    segments_b: list[CopySegment],
    *,
    config: ScoringConfig,
) -> CopyNumberMetrics:
    """Return copy-number concordance metrics for two segmented samples (separate channel)."""
    if not segments_a or not segments_b:
        return CopyNumberMetrics(level=ConcordanceLevel.NA)

    by_a = _by_chrom(segments_a)
    by_b = _by_chrom(segments_b)
    vals_a = _bin_values(by_a, config.cn_bin_size)
    vals_b = _bin_values(by_b, config.cn_bin_size)

    common = sorted(vals_a.keys() & vals_b.keys())
    a = np.asarray([vals_a[k] for k in common], dtype=np.float64)
    b = np.asarray([vals_b[k] for k in common], dtype=np.float64)
    n_bins = len(common)

    shared_bp = _count_shared_breakpoints(
        _breakpoints(by_a), _breakpoints(by_b), config.cn_breakpoint_window
    )

    if n_bins == 0:
        return CopyNumberMetrics(
            shared_breakpoints=shared_bp,
            n_bins=0,
            level=_level(None, None, shared_bp, 0),
        )

    weights = np.maximum(np.abs(a), np.abs(b))
    calls_a = _calls(a, config.cn_log2_threshold)
    calls_b = _calls(b, config.cn_log2_threshold)

    pearson = _pearson(a, b)
    spearman = _spearman(a, b)
    weighted = _weighted_corr(a, b, weights)
    jaccard = _jaccard(calls_a, calls_b)

    return CopyNumberMetrics(
        pearson=pearson,
        spearman=spearman,
        altered_weighted_corr=weighted,
        jaccard=jaccard,
        shared_breakpoints=shared_bp,
        n_bins=n_bins,
        level=_level(weighted, jaccard, shared_bp, n_bins),
    )
