"""Typed contracts for compact ACF diagnostic calculations."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np


@dataclass(frozen=True)
class ACFDiagnosticConfig:
    """Scientific, input, execution, and plotting choices."""

    windows_path: Path
    output_prefix: Path
    pmf_path: Path | None = None
    path_root: Path | None = None
    begin_ns: float | None = None
    end_ns: float | None = None
    nblocks: int = 4
    full_max_lag_ps: float = 5000.0
    block_max_lag_ps: float = 2000.0
    pacf_cutoff: float = 0.01
    core_xi_nm: float = 0.0
    surface_xi_nm: float | None = None
    solvent_xi_nm: float = 5.0
    core_window_label: str | None = None
    surface_window_label: str | None = None
    solvent_window_label: str | None = None
    pmf_x_sign: str = "auto"
    plot_points: int = 2500
    plot_formats: tuple[str, ...] = ("png", "pdf")
    make_plots: bool = True
    plot_full_series: bool = False
    plot_window_labels: bool = False
    pull_column: int = 2
    series_format: str = "gromacs"
    coordinate_scale_to_nm: float | None = None
    series_time_origin_ps: float = 0.0
    sample_dt_fs: float | None = None
    dt_relative_tolerance: float = 1.0e-6
    strict_series: bool = True
    max_coordinate_jump_nm: float | None = 0.5
    stationarity_segments: int = 10
    stationarity_threshold_sigma: float = 1.0
    tail_threshold: float = 0.02
    diffusion_mode: str = "corrected"
    block_boundaries: str = "half-open"
    correlation_method: str = "fft"
    correlation_backend: str = "auto"
    allow_cpu_fallback: bool = False
    gpu_device: int = 0
    fft_workers: int = 1
    fft_chunk_samples: int | None = None
    memory_limit_mib: int = 2048
    direct_max_operations: int = 50_000_000


@dataclass(frozen=True)
class WindowCandidate:
    """One row from a PeMIA master table."""

    label: str
    xi_nm: float
    pullx: Path


@dataclass(frozen=True)
class RepresentativeWindow:
    """A uniquely selected core, surface, or solvent window."""

    region: str
    target_xi_nm: float
    label: str
    xi_nm: float
    pullx: Path


@dataclass(frozen=True)
class DecimatedCurve:
    """Plot-sized normalized PACF and its running diffusion estimate."""

    lag_ps: np.ndarray
    normalized_pacf: np.ndarray
    running_diffusion_cm2_s: np.ndarray


@dataclass(frozen=True)
class BlockDiagnostic:
    """One non-overlapping time-block correlation result."""

    block: int
    start_time_ps: float
    end_time_ps: float
    n_samples: int
    curve: DecimatedCurve
    cutoff_last_lag_ps: float
    cutoff_reached: bool
    diffusion_cm2_s: float
    tail_ratio: float
    backend: str
    algorithm: str
    estimated_peak_mib: float
    fallback_reason: str | None


@dataclass(frozen=True)
class RegionDiagnostic:
    """Full and block PACF diagnostics for one representative region."""

    representative: RepresentativeWindow
    dt_fs: float
    n_samples: int
    selected_first_time_ps: float
    selected_last_time_ps: float
    full_curve: DecimatedCurve
    full_cutoff_last_lag_ps: float
    full_cutoff_reached: bool
    full_diffusion_cm2_s: float
    full_tail_ratio: float
    full_lag_truncated_by_series: bool
    full_estimated_peak_mib: float
    blocks: tuple[BlockDiagnostic, ...]
    stationarity_range_sigma: float
    stationarity_warning: bool
    backend: str
    algorithm: str
    fallback_reason: str | None
    estimated_peak_mib: float
    elapsed_seconds: float
    samples_per_second: float
    source_metadata: dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class ACFDiagnosticRun:
    """Complete three-region diagnostic result."""

    config: ACFDiagnosticConfig
    regions: tuple[RegionDiagnostic, ...]
    surface_target_source: str
    pmf_sign_applied: str | None
    warnings: tuple[str, ...]
    input_provenance: dict[str, Any]
