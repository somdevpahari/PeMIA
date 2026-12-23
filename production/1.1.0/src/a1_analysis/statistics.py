"""Shared finite-value, blocking, ratio, and uncertainty estimators."""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np


def contiguous_blocks(nframes: int, nblocks: int) -> list[np.ndarray]:
    """Return contiguous index blocks that retain every frame and remainder."""
    if nblocks < 2:
        raise ValueError("nblocks must be >= 2")
    if nframes < nblocks:
        raise ValueError("number of frames must be >= nblocks")
    return [np.asarray(x, dtype=int) for x in np.array_split(np.arange(nframes), nblocks)]


def finite_mean(values) -> float:
    """Mean of finite values, or NaN without NumPy empty-slice warnings."""
    data = np.asarray(values, dtype=float).reshape(-1)
    data = data[np.isfinite(data)]
    return float(data.mean()) if data.size else float("nan")


def finite_minmax(values) -> tuple[float, float]:
    """Finite minimum and maximum, or ``(nan, nan)``."""
    data = np.asarray(values, dtype=float).reshape(-1)
    data = data[np.isfinite(data)]
    if not data.size:
        return float("nan"), float("nan")
    return float(data.min()), float(data.max())


def count_valid_blocks(block_values) -> int:
    """Count finite block estimates."""
    return int(np.count_nonzero(np.isfinite(np.asarray(block_values, dtype=float))))


def sem_from_block_values(block_values, min_valid: int | None = None) -> float:
    """SEM over already-computed block estimates.

    ``min_valid`` implements the rev4/rev5 strict validity contract: a derived
    ratio can withhold its error bar when even one requested block is undefined.
    """
    values = np.asarray(block_values, dtype=float).reshape(-1)
    finite = values[np.isfinite(values)]
    required = 2 if min_valid is None else int(min_valid)
    if finite.size < max(2, required):
        return float("nan")
    return float(finite.std(ddof=1) / np.sqrt(finite.size))


def series_block_means(values, nblocks: int) -> np.ndarray:
    """Mean each original contiguous time block without compacting NaNs."""
    data = np.asarray(values, dtype=float).reshape(-1)
    if data.size < nblocks or nblocks < 2:
        return np.full(max(nblocks, 0), np.nan, dtype=float)
    means = []
    for block in np.array_split(data, nblocks):
        finite = block[np.isfinite(block)]
        means.append(float(finite.mean()) if finite.size else np.nan)
    return np.asarray(means, dtype=float)


def series_block_sem(values, nblocks: int, require_all: bool = False) -> float:
    """Contiguous-block SEM while preserving temporal block boundaries."""
    means = series_block_means(values, nblocks)
    return sem_from_block_values(means, min_valid=nblocks if require_all else None)


def summarize_series(values, nblocks: int, require_all: bool = False) -> tuple[float, float]:
    """Return finite mean and contiguous-block SEM."""
    return finite_mean(values), series_block_sem(values, nblocks, require_all)


def ratio_of_means(numerator, denominator, nblocks: int,
                   require_all: bool = True) -> tuple[float, float, int]:
    """Estimate ``mean(numerator) / mean(denominator)`` with block SEM.

    Zero denominator *frames* remain honest zeros in the denominator average;
    they are never dropped.  A block whose mean denominator is zero is
    undefined.  By default its presence withholds the SEM while retaining the
    full-sample point estimate, exactly matching the validated rev6 contract.
    """
    num = np.asarray(numerator, dtype=float).reshape(-1)
    den = np.asarray(denominator, dtype=float).reshape(-1)
    if num.size != den.size:
        raise ValueError("numerator and denominator must have identical lengths")
    finite = np.isfinite(num) & np.isfinite(den)
    if not np.any(finite):
        return float("nan"), float("nan"), 0

    def estimate(mask) -> float:
        if not np.any(mask):
            return float("nan")
        denominator_mean = float(den[mask].mean())
        return (float(num[mask].mean() / denominator_mean)
                if denominator_mean > 0 else float("nan"))

    value = estimate(finite)
    if num.size < nblocks or nblocks < 2:
        return value, float("nan"), 0
    estimates = []
    for indices in contiguous_blocks(num.size, nblocks):
        block_mask = np.zeros(num.size, dtype=bool)
        block_mask[indices] = True
        estimates.append(estimate(block_mask & finite))
    n_valid = count_valid_blocks(estimates)
    sem = sem_from_block_values(estimates, min_valid=nblocks if require_all else None)
    return value, sem, n_valid


def instantaneous_mole_fraction_enrichment(near_counts, far_counts) -> dict[str, float]:
    """Diagnostic single-frame ``x_near/x_far``; never average its outputs."""
    names = sorted(set(near_counts) | set(far_counts))
    total_near = float(sum(near_counts.get(name, 0.0) for name in names))
    total_far = float(sum(far_counts.get(name, 0.0) for name in names))
    result = {}
    for name in names:
        if total_near <= 0 or total_far <= 0:
            result[name] = float("nan")
            continue
        x_near = float(near_counts.get(name, 0.0)) / total_near
        x_far = float(far_counts.get(name, 0.0)) / total_far
        result[name] = x_near / x_far if x_far > 0 else float("nan")
    return result


def demixing_ratio_of_mean_mole_fractions(
    near_counts: Mapping[str, np.ndarray],
    far_counts: Mapping[str, np.ndarray],
    nblocks: int,
    require_all: bool = True,
) -> dict[str, tuple[float, float, int]]:
    """Return ``<x_near(species)>/<x_far(species)>`` and strict block SEM.

    The average-before-division ordering prevents frame-selection bias when a
    rare lipid is absent from the far annulus in individual frames.  A frame
    with zero species count contributes zero; a frame with zero *total* lipid
    count makes composition undefined and raises rather than disappearing.
    """
    if set(near_counts) != set(far_counts):
        raise ValueError("near_counts and far_counts must contain identical species")
    names = sorted(near_counts)
    if not names:
        raise ValueError("demixing requires at least one lipid species")
    near = {name: np.asarray(near_counts[name], dtype=float).reshape(-1)
            for name in names}
    far = {name: np.asarray(far_counts[name], dtype=float).reshape(-1)
           for name in names}
    lengths = {arr.size for arr in (*near.values(), *far.values())}
    if len(lengths) != 1 or next(iter(lengths)) < 1:
        raise ValueError("all species count arrays must have one common positive length")
    if any(np.any(~np.isfinite(arr)) or np.any(arr < 0)
           for arr in (*near.values(), *far.values())):
        raise ValueError("lipid counts must be finite and non-negative")
    total_near = sum(near.values())
    total_far = sum(far.values())
    if np.any(total_near <= 0) or np.any(total_far <= 0):
        raise ValueError("total lipid count is zero in at least one annulus/frame")
    result = {}
    for name in names:
        x_near = near[name] / total_near
        x_far = far[name] / total_far
        result[name] = ratio_of_means(x_near, x_far, nblocks, require_all)
    return result
