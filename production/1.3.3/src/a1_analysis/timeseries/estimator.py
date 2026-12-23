"""Block-resolved restrained-diffusion estimators over a sampled coordinate."""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Any, Callable

import numpy as np

from ..errors import EstimatorError
from ..models import AnalysisConfig
from ..statistics import finite_mean, sem_from_block_values
from .correlation import autocorrelation, central_velocity, subtract_mean
from .fitting import DsFitConfig, fit_ds_intercept
from .integration import integrate_until_cutoff, pacf_diffusion_cm2_s
from .types import SampledSeries


KB_J_K = 1.38064852e-23
R_J_MOL_K = 8.314
AMU_KG = 1.66054e-27
CM2_S_TO_NM2_NS = 1.0e5


@dataclass(slots=True)
class DiffusionStageOutput:
    """Dense-series contribution merged into a window result."""

    coordinate_mean_nm: float
    coordinate_sem_nm: float
    nsamples: int
    series: dict[str, tuple[float, float]] = field(default_factory=dict)
    blocks: dict[str, np.ndarray] = field(default_factory=dict)
    diagnostics: dict[str, Any] = field(default_factory=dict)
    raw: dict[str, np.ndarray] = field(default_factory=dict)


def block_slices(length: int, nblocks: int, policy: str,
                 mode: str) -> list[slice]:
    """Return corrected half-open or historical shared-boundary blocks."""
    if length < nblocks or nblocks < 2:
        raise EstimatorError("sample count must be at least nblocks >= 2")
    if policy == "auto":
        policy = "inclusive-legacy" if mode == "python-legacy" else "half-open"
    if policy == "half-open":
        edges = np.linspace(0, length, nblocks + 1, dtype=np.int64)
        return [slice(int(edges[index]), int(edges[index + 1]))
                for index in range(nblocks)]
    if policy == "inclusive-legacy":
        edges = np.linspace(0, length - 1, nblocks + 1, dtype=np.int64)
        return [slice(int(edges[index]), int(edges[index + 1]) + 1)
                for index in range(nblocks)]
    raise EstimatorError(f"unknown block-boundary policy: {policy}")


def _harmonic_targets(config: AnalysisConfig) -> tuple[float, float] | None:
    if config.spring_k_kj_mol_nm2 <= 0:
        return None
    if config.mass_amu is None or config.temperature_K is None:
        raise EstimatorError(
            "--spring-k-kj-mol-nm2 requires explicit --mass-amu and --temperature-k")
    if config.mass_amu <= 0 or config.temperature_K <= 0:
        raise EstimatorError("harmonic mass and temperature must be positive")
    # kJ mol^-1 nm^-2 -> J mol^-1 A^-2: multiply by 1000 / 100.
    k_j_mol_A2 = config.spring_k_kj_mol_nm2 * 10.0
    variance_A2 = R_J_MOL_K * config.temperature_K / k_j_mol_A2
    mass_kg = AMU_KG * config.mass_amu
    velocity_variance = 1.0e-10 * KB_J_K * config.temperature_K / mass_kg
    return float(variance_A2), float(velocity_variance)


def _rescale_correlations(acf: np.ndarray | None, vacf: np.ndarray | None,
                          targets: tuple[float, float] | None,
                          variance: float,
                          velocity_variance: float) -> tuple[float, float]:
    if targets is None:
        return variance, velocity_variance
    target_variance, target_velocity_variance = targets
    if acf is not None:
        if acf[0] == 0:
            raise EstimatorError("cannot harmonically rescale a zero-variance position ACF")
        acf *= target_variance / acf[0]
    if vacf is not None:
        if vacf[0] == 0:
            raise EstimatorError("cannot harmonically rescale a zero-variance VACF")
        vacf *= target_velocity_variance / vacf[0]
    return target_variance, target_velocity_variance


def _correlation_pair(position_A: np.ndarray, dt_fs: float,
    selected: frozenset[str], config: AnalysisConfig):
    centered, removed_mean = subtract_mean(position_A)
    velocity = (central_velocity(centered, dt_fs)
                if "diffusion-vacf" in selected else None)
    aligned_position = centered[:-2] if config.diffusion_mode == "cpp-legacy" \
        else centered[1:-1]
    requested_n_corr = max(2, int(config.max_lag_ps * 1000.0 / dt_fs))
    n_corr = min(aligned_position.size, requested_n_corr)
    common = dict(
        method=config.correlation_method, backend=config.correlation_backend,
        mode=config.diffusion_mode, workers=config.fft_workers,
        memory_limit_mib=config.memory_limit_mib,
        chunk_samples=config.fft_chunk_samples, gpu_device=config.gpu_device,
        allow_cpu_fallback=config.allow_cpu_fallback,
        direct_max_operations=config.direct_max_operations)
    acf_output = (autocorrelation(aligned_position, n_corr, **common)
                  if "diffusion-pacf" in selected else None)
    vacf_output = (autocorrelation(velocity, n_corr, **common)
                   if "diffusion-vacf" in selected else None)
    variance = float(np.mean(aligned_position * aligned_position))
    velocity_variance = (float(np.mean(velocity * velocity))
                         if velocity is not None else float("nan"))
    variance, velocity_variance = _rescale_correlations(
        None if acf_output is None else acf_output.values,
        None if vacf_output is None else vacf_output.values,
        _harmonic_targets(config), variance, velocity_variance)
    return {
        "mean_A": removed_mean, "variance_A2": variance,
        "velocity_variance_A2_fs2": velocity_variance, "n_corr": n_corr,
        "requested_n_corr": requested_n_corr,
        "acf": acf_output, "vacf": vacf_output,
    }


def _fit_config(config: AnalysisConfig) -> DsFitConfig:
    return DsFitConfig(
        mode=config.diffusion_mode, s_start=config.ds_s_start,
        s_end=config.ds_s_end, s_increment=config.ds_s_increment,
        root_scan_points=config.ds_root_scan_points,
        fit_points=config.ds_fit_points, save_curve=config.save_ds_curves)


def _estimate_one(position_A: np.ndarray, dt_fs: float,
                  selected: frozenset[str], config: AnalysisConfig,
                  ds_progress: Callable[[int], None] | None = None) -> dict[str, Any]:
    pair = _correlation_pair(position_A, dt_fs, selected, config)
    result: dict[str, Any] = {
        "n_samples": int(position_A.size), "n_corr": pair["n_corr"],
        "correlation_last_lag_ps": (pair["n_corr"] - 1) * dt_fs / 1000.0,
        "correlation_lag_truncated_by_block": bool(
            pair["n_corr"] < pair["requested_n_corr"]),
        "mean_A": pair["mean_A"], "variance_A2": pair["variance_A2"],
        "velocity_variance_A2_fs2": pair["velocity_variance_A2_fs2"],
        "pacf_status": "not-requested", "vacf_status": "not-requested",
    }
    acf_output = pair["acf"]
    if acf_output is not None:
        acf = acf_output.values
        result.update({
            "correlation_backend": acf_output.backend,
            "correlation_algorithm": acf_output.algorithm,
            "correlation_nfft": acf_output.nfft,
            "correlation_peak_mib": acf_output.estimated_peak_mib,
            "correlation_fallback_reason": acf_output.fallback_reason,
            "acf_tail_ratio": (float(acf[-1] / acf[0])
                               if acf[0] != 0 else float("nan")),
        })
        try:
            integration = integrate_until_cutoff(acf, dt_fs, config.pacf_cutoff)
            result.update({
                "pacf_status": "ok",
                "pacf_D_cm2_s": pacf_diffusion_cm2_s(pair["variance_A2"], integration),
                "pacf_integral_A2_fs": integration.integral_A2_fs,
                "pacf_cutoff_last_index": integration.last_index,
                "pacf_cutoff_last_lag_ps": integration.last_lag_ps,
                "pacf_cutoff_reached": integration.cutoff_reached,
            })
            sensitivity = {}
            for cutoff in config.sensitivity_cutoffs:
                try:
                    value = pacf_diffusion_cm2_s(
                        pair["variance_A2"], integrate_until_cutoff(acf, dt_fs, cutoff))
                except EstimatorError:
                    value = float("nan")
                sensitivity[f"{cutoff:g}"] = value
            result["pacf_sensitivity_cm2_s"] = sensitivity
        except EstimatorError as exc:
            result.update({"pacf_status": "failed", "pacf_error": str(exc),
                           "pacf_D_cm2_s": float("nan")})
    vacf_output = pair["vacf"]
    if vacf_output is not None:
        vacf = vacf_output.values
        result.setdefault("correlation_backend", vacf_output.backend)
        result.setdefault("correlation_algorithm", vacf_output.algorithm)
        result.setdefault("correlation_nfft", vacf_output.nfft)
        result.setdefault("correlation_peak_mib", vacf_output.estimated_peak_mib)
        result.setdefault("correlation_fallback_reason", vacf_output.fallback_reason)
        result["vacf_tail_ratio"] = (float(vacf[-1] / vacf[0])
                                    if vacf[0] != 0 else float("nan"))
        try:
            fit = fit_ds_intercept(
                vacf, dt_fs, pair["variance_A2"],
                pair["velocity_variance_A2_fs2"], _fit_config(config), ds_progress)
            result.update({
                "vacf_status": "ok", "vacf_D_cm2_s": fit.intercept_A2_fs * 0.1,
                "vacf_intercept_A2_fs": fit.intercept_A2_fs,
                "vacf_slope": fit.slope, "vacf_r2": fit.r2,
                "vacf_legacy_r2": fit.legacy_r2,
                "vacf_curvature_min": fit.curvature_min,
                "vacf_roots_fs_inv": fit.roots_fs_inv,
                "vacf_fit_range_fs_inv": fit.fit_range_fs_inv,
                "vacf_evaluations": fit.evaluations,
                "ds_s_values_fs_inv": fit.s_values_fs_inv,
                "ds_values_A2_fs": fit.ds_values_A2_fs,
            })
        except (EstimatorError, RuntimeError, ValueError, FloatingPointError) as exc:
            result.update({"vacf_status": "failed", "vacf_error": str(exc),
                           "vacf_D_cm2_s": float("nan")})
    result["acf"] = None if acf_output is None else acf_output.values
    result["vacf"] = None if vacf_output is None else vacf_output.values
    return result


def _block_sem(values: np.ndarray, minimum: int) -> float:
    return sem_from_block_values(values, min_valid=minimum)


def analyze_diffusion_series(series: SampledSeries,
                             selected_analyses: tuple[str, ...],
                             config: AnalysisConfig,
                             progress: Callable[[str, int, int, str], None] | None = None
                             ) -> DiffusionStageOutput:
    """Run selected estimators independently over contiguous time blocks."""
    selected = frozenset(selected_analyses)
    if not selected or not selected <= {"diffusion-pacf", "diffusion-vacf"}:
        raise EstimatorError("dense-series stage received invalid analysis names")
    slices = block_slices(series.values_nm.size, config.nblocks,
                          config.block_boundaries, config.diffusion_mode)
    if any(block.stop - block.start < 4 for block in slices):
        raise EstimatorError(
            "each diffusion block needs at least four coordinate samples")
    estimates: list[dict[str, Any]] = []
    total_jobs = len(slices) + int(config.compute_full_series)
    ds_per_job = ((10_500 + 2_000) if config.diffusion_mode != "corrected"
                  else (2 * config.ds_root_scan_points + 4 * config.ds_fit_points + 500))

    def run_one(values_nm: np.ndarray, job_index: int) -> dict[str, Any]:
        def ds_update(evaluations: int) -> None:
            if progress is not None:
                progress("diffusion-vacf-fit",
                         min(job_index * ds_per_job + evaluations,
                             total_jobs * ds_per_job),
                         total_jobs * ds_per_job, "laplace-evals")
        output = _estimate_one(values_nm * 10.0, series.dt_fs, selected, config,
                               ds_update if "diffusion-vacf" in selected else None)
        if progress is not None:
            progress("diffusion-correlation", job_index + 1, total_jobs, "blocks")
        return output

    for block_index, block_slice in enumerate(slices):
        block = run_one(series.values_nm[block_slice], block_index)
        block["block"] = block_index
        block["start_index"] = int(block_slice.start)
        block["stop_index_exclusive"] = int(block_slice.stop)
        block["start_time_ps"] = float(series.times_ps[block_slice.start])
        block["end_time_ps"] = float(series.times_ps[block_slice.stop - 1])
        estimates.append(block)
    full = (run_one(series.values_nm, len(slices))
            if config.compute_full_series else None)

    pacf = np.asarray([item.get("pacf_D_cm2_s", np.nan) for item in estimates])
    vacf = np.asarray([item.get("vacf_D_cm2_s", np.nan) for item in estimates])
    block_coordinate_means = np.asarray([
        float(series.values_nm[block_slice].mean()) for block_slice in slices])
    output = DiffusionStageOutput(
        coordinate_mean_nm=float(series.values_nm.mean()),
        coordinate_sem_nm=_block_sem(block_coordinate_means, 2),
        nsamples=int(series.values_nm.size))
    if "diffusion-pacf" in selected:
        output.series["diffusion_pacf_cm2_s"] = (
            finite_mean(pacf), _block_sem(pacf, config.min_valid_blocks))
        output.series["diffusion_pacf_nm2_ns"] = (
            finite_mean(pacf) * CM2_S_TO_NM2_NS,
            _block_sem(pacf, config.min_valid_blocks) * CM2_S_TO_NM2_NS)
        output.blocks["diffusion_pacf_cm2_s"] = pacf
    if "diffusion-vacf" in selected:
        output.series["diffusion_vacf_cm2_s"] = (
            finite_mean(vacf), _block_sem(vacf, config.min_valid_blocks))
        output.series["diffusion_vacf_nm2_ns"] = (
            finite_mean(vacf) * CM2_S_TO_NM2_NS,
            _block_sem(vacf, config.min_valid_blocks) * CM2_S_TO_NM2_NS)
        output.blocks["diffusion_vacf_cm2_s"] = vacf

    failures = sum(item.get(f"{name}_status") == "failed"
                   for item in estimates for name in ("pacf", "vacf")
                   if f"diffusion-{name}" in selected)
    selected_count = len(estimates) * len(selected)
    status = "ok" if failures == 0 else ("failed" if failures == selected_count else "partial")
    if config.require_all_estimators and failures:
        details = [f"block {item['block']} {name}: {item.get(name + '_error')}"
                   for item in estimates for name in ("pacf", "vacf")
                   if item.get(name + "_status") == "failed"]
        raise EstimatorError("one or more requested diffusion estimates failed: "
                             + "; ".join(details))
    segment_means = np.asarray(series.metadata["stationarity_segment_means_nm"])
    standard_deviation = math.sqrt(float(series.metadata["coordinate_variance_nm2"]))
    stationarity_range_sigma = ((float(np.ptp(segment_means)) / standard_deviation)
                                if standard_deviation > 0 else float("inf"))
    tail_values = [abs(float(item[key])) for item in estimates
                   for key in ("acf_tail_ratio", "vacf_tail_ratio")
                   if key in item and math.isfinite(float(item[key]))]
    output.diagnostics.update({
        "diffusion_status": status,
        "diffusion_partial": status != "ok",
        "diffusion_failed_block_estimators": int(failures),
        "diffusion_valid_pacf_blocks": int(np.count_nonzero(np.isfinite(pacf))),
        "diffusion_valid_vacf_blocks": int(np.count_nonzero(np.isfinite(vacf))),
        "diffusion_dt_fs": float(series.dt_fs),
        "diffusion_samples": int(series.values_nm.size),
        "diffusion_max_lag_ps": float(config.max_lag_ps),
        "diffusion_mode": config.diffusion_mode,
        "diffusion_block_boundaries": (
            "inclusive-legacy" if config.block_boundaries == "auto"
            and config.diffusion_mode == "python-legacy" else
            "half-open" if config.block_boundaries == "auto" else config.block_boundaries),
        "diffusion_tail_warning": bool(
            tail_values and max(tail_values) > config.tail_threshold),
        "diffusion_tail_threshold": float(config.tail_threshold),
        "diffusion_max_abs_tail_ratio": max(tail_values, default=float("nan")),
        "diffusion_stationarity_mean_range_sigma": stationarity_range_sigma,
        "diffusion_stationarity_warning": bool(
            stationarity_range_sigma > config.stationarity_threshold_sigma),
        "diffusion": {
            "status": status, "input": series.metadata,
            "blocks": [{key: value for key, value in item.items()
                        if key not in ("acf", "vacf", "ds_s_values_fs_inv",
                                       "ds_values_A2_fs")} for item in estimates],
            "full": ({key: value for key, value in full.items()
                      if key not in ("acf", "vacf", "ds_s_values_fs_inv",
                                     "ds_values_A2_fs")} if full else None),
        },
    })
    if full is not None:
        if full.get("acf") is not None and config.save_correlation_curves:
            output.raw["diffusion_lag_ps"] = (
                np.arange(full["n_corr"], dtype=np.float64) * series.dt_fs / 1000.0)
            output.raw["diffusion_acf_A2"] = full["acf"]
        if full.get("vacf") is not None and config.save_correlation_curves:
            output.raw.setdefault("diffusion_lag_ps",
                                  np.arange(full["n_corr"], dtype=np.float64)
                                  * series.dt_fs / 1000.0)
            output.raw["diffusion_vacf_A2_fs2"] = full["vacf"]
        if config.save_ds_curves and full.get("ds_s_values_fs_inv") is not None:
            output.raw["diffusion_ds_s_fs_inv"] = full["ds_s_values_fs_inv"]
            output.raw["diffusion_ds_A2_fs"] = full["ds_values_A2_fs"]
    if config.per_window:
        output.raw["pull_time_ps"] = series.times_ps
        output.raw["pull_coordinate_nm"] = series.values_nm
    return output
