"""Typed data exchanged by dense-series readers and estimators."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np


@dataclass(slots=True)
class SampledSeries:
    """A finite, uniformly sampled coordinate series in native GROMACS units."""

    times_ps: np.ndarray
    values_nm: np.ndarray
    dt_fs: float
    metadata: dict[str, Any] = field(default_factory=dict)


@dataclass(slots=True)
class CorrelationOutput:
    """Autocorrelation plus execution provenance."""

    values: np.ndarray
    backend: str
    algorithm: str
    nfft: int | None
    estimated_peak_mib: float
    fallback_reason: str | None = None


@dataclass(slots=True)
class IntegrationResult:
    """Trapezoidal position-ACF integral and its stopping point."""

    integral_A2_fs: float
    last_index: int
    last_lag_ps: float
    cutoff: float
    cutoff_reached: bool


@dataclass(slots=True)
class DsFitResult:
    """VACF-derived D(s) intercept with fit-quality diagnostics."""

    intercept_A2_fs: float
    slope: float
    r2: float
    legacy_r2: float
    curvature_min: float
    roots_fs_inv: tuple[float, float]
    fit_range_fs_inv: tuple[float, float]
    s_values_fs_inv: np.ndarray = field(default_factory=lambda: np.empty(0))
    ds_values_A2_fs: np.ndarray = field(default_factory=lambda: np.empty(0))
    evaluations: int = 0
