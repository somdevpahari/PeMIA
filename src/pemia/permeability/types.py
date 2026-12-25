"""Typed data contracts for permeability post-processing."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np


@dataclass(frozen=True)
class PermeabilityConfig:
    """All choices that can change a resistance or permeability result."""

    pmf_path: Path
    windows_path: Path
    output_prefix: Path
    path_mode: str
    estimators: tuple[str, ...] = ("pacf",)
    diffusion_blocks_path: Path | None = None
    pmf_bootstrap_path: Path | None = None
    pmf_histogram_path: Path | None = None
    metadata_path: Path | None = None
    temperature_K: float | None = None
    energy_unit: str = "auto"
    pmf_x_sign: str = "auto"
    pmf_zero: str = "bulk"
    bulk_min_nm: float = 4.7
    interpolation: str = "log-linear"
    coverage_policy: str = "strict"
    endpoint_tolerance_nm: float = 0.001
    max_support_extension_nm: float = 0.12
    min_histogram_relative_count: float = 0.01
    min_histogram_contributors: int = 1
    xi_min_nm: float | None = None
    xi_max_nm: float | None = None
    max_diffusion_gap_nm: float = 0.25
    max_pmf_gap_nm: float = 0.05
    pacf_sensitivity_cutoff: float | None = None
    min_valid_blocks: int | None = None
    confidence: float = 0.95
    qc_policy: str = "warn"
    vacf_min_r2: float = 0.5


@dataclass(frozen=True)
class PMFData:
    """One PMF plus optional correlated bootstrap PMF profiles."""

    xi_raw_nm: np.ndarray
    energy_raw: np.ndarray
    bootstrap_raw: np.ndarray | None
    detected_energy_unit: str | None
    detected_temperature_K: float | None
    header: str


@dataclass(frozen=True)
class HistogramData:
    """A GROMACS WHAM coordinate grid and per-window histogram counts."""

    xi_raw_nm: np.ndarray
    counts_by_window: np.ndarray
    header: str


@dataclass(frozen=True)
class DiffusionProvenance:
    """Input selection actually used for one estimator."""

    diffusion_source: str = "master_table"
    primary_cutoff: float | None = None
    requested_cutoff: float | None = None
    applied_cutoff: float | None = None
    minimum_required_profiles: int | None = None
    excluded_block_ids: tuple[int, ...] = ()
    block_exclusions: tuple[dict[str, Any], ...] = ()
    lag_diagnostics: str = "unavailable"
    primary_lag_cap_blocks: int | None = None


@dataclass(frozen=True)
class DiffusionSeries:
    """One estimator's point profile and correlated time-block profiles."""

    estimator: str
    labels: tuple[str, ...]
    xi_nm: np.ndarray
    point_cm2_s: np.ndarray
    block_ids: tuple[int, ...]
    blocks_cm2_s: np.ndarray | None
    qc_counts: dict[str, int]
    qc_messages: tuple[str, ...]
    provenance: DiffusionProvenance = field(default_factory=DiffusionProvenance)


@dataclass(frozen=True)
class PermeabilityResult:
    """Point profile, uncertainty ensemble, and scalar result for one estimator."""

    estimator: str
    xi_nm: np.ndarray
    pmf_kcal_mol: np.ndarray
    diffusion_cm2_s: np.ndarray
    resistance_density_s_cm2: np.ndarray
    log10_resistance_density_s_cm2: np.ndarray
    cumulative_resistance_fraction: np.ndarray
    resistance_s_cm: float
    log10_resistance_s_cm: float
    permeability_cm_s: float
    log10_permeability_cm_s: float
    profile_quantiles: dict[str, np.ndarray]
    draws: tuple[dict[str, Any], ...]
    scalar_uncertainty: dict[str, float]
    dominant_xi_nm: float
    cumulative_50_xi_nm: float
    cumulative_05_xi_nm: float
    cumulative_95_xi_nm: float
    diffusion_block_ids: tuple[int, ...]
    diffusion_endpoint_extended: np.ndarray
    coverage_sensitivity: dict[str, Any] = field(default_factory=dict)
    provenance: DiffusionProvenance = field(default_factory=DiffusionProvenance)


@dataclass(frozen=True)
class PermeabilityRun:
    """Complete multi-estimator result plus provenance and QC."""

    config: PermeabilityConfig
    temperature_K: float
    energy_unit_input: str
    pmf_sign_applied: str
    pmf_zero_offset_kcal_mol: float
    pmf_bootstrap_count: int
    effective_xi_min_nm: float
    effective_xi_max_nm: float
    path_factor: float
    results: tuple[PermeabilityResult, ...]
    coverage_diagnostics: dict[str, Any] = field(default_factory=dict)
    qc_counts: dict[str, int] = field(default_factory=dict)
    qc_messages: tuple[str, ...] = ()
    provisional: bool = False
    uncertainty_sources: tuple[str, ...] = ()
    input_hashes: dict[str, str] = field(default_factory=dict)
