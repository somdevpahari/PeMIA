"""Compute full-series and non-overlapping-block PACF diagnostics."""

from __future__ import annotations

import math
import time
from typing import Callable

import numpy as np

from ..errors import ConfigurationError, EstimatorError
from ..timeseries.correlation import autocorrelation, subtract_mean
from ..timeseries.estimator import block_slices
from ..timeseries.integration import integrate_until_cutoff, pacf_diffusion_cm2_s
from ..timeseries.types import SampledSeries
from .types import (
    ACFDiagnosticConfig,
    BlockDiagnostic,
    DecimatedCurve,
    RegionDiagnostic,
    RepresentativeWindow,
)


def diagnostic_indices(length: int, maximum_points: int,
                       required: tuple[int, ...] = ()) -> np.ndarray:
    """Retain early-time detail and uniform long-time coverage."""
    if length <= maximum_points:
        return np.arange(length, dtype=np.int64)
    half = max(2, maximum_points // 2)
    linear = np.linspace(0, length - 1, half, dtype=np.int64)
    geometric = np.geomspace(1, length - 1, half, dtype=np.int64)
    indices = np.unique(np.concatenate((linear, geometric,
                                        np.asarray(required, dtype=np.int64))))
    indices = indices[(indices >= 0) & (indices < length)]
    return indices


def _running_diffusion(acf: np.ndarray, variance_A2: float,
                       dt_fs: float) -> np.ndarray:
    integral = np.empty(acf.size, dtype=float)
    integral[0] = 0.0
    integral[1:] = np.cumsum(0.5 * (acf[:-1] + acf[1:]) * dt_fs)
    result = np.full(acf.size, np.nan, dtype=float)
    valid = np.isfinite(integral) & (integral > 0)
    result[valid] = variance_A2 * variance_A2 / integral[valid] * 0.1
    return result


def _one_curve(position_nm: np.ndarray, dt_fs: float, max_lag_ps: float,
               config: ACFDiagnosticConfig) -> tuple[DecimatedCurve, dict]:
    centered, _ = subtract_mean(np.asarray(position_nm, dtype=float) * 10.0)
    aligned = (centered[:-2] if config.diffusion_mode == "cpp-legacy"
               else centered[1:-1])
    requested = max(2, int(max_lag_ps * 1000.0 / dt_fs))
    n_corr = min(requested, aligned.size)
    output = autocorrelation(
        aligned, n_corr, method=config.correlation_method,
        backend=config.correlation_backend, mode=config.diffusion_mode,
        workers=config.fft_workers, memory_limit_mib=config.memory_limit_mib,
        chunk_samples=config.fft_chunk_samples, gpu_device=config.gpu_device,
        allow_cpu_fallback=config.allow_cpu_fallback,
        direct_max_operations=config.direct_max_operations)
    acf = output.values
    if acf[0] <= 0 or not np.isfinite(acf[0]):
        raise EstimatorError("position ACF has non-positive zero-lag variance")
    variance = float(np.mean(aligned * aligned))
    integration = integrate_until_cutoff(acf, dt_fs, config.pacf_cutoff)
    diffusion = pacf_diffusion_cm2_s(variance, integration)
    indices = diagnostic_indices(
        acf.size, config.plot_points, (integration.last_index,))
    lag = np.arange(acf.size, dtype=float) * dt_fs / 1000.0
    running = _running_diffusion(acf, variance, dt_fs)
    curve = DecimatedCurve(
        lag_ps=lag[indices], normalized_pacf=(acf / acf[0])[indices],
        running_diffusion_cm2_s=running[indices])
    metadata = {
        "n_corr": int(acf.size),
        "requested_n_corr": int(requested),
        "last_lag_ps": float(lag[-1]),
        "lag_truncated_by_series": bool(acf.size < requested),
        "cutoff_last_lag_ps": float(integration.last_lag_ps),
        "cutoff_reached": integration.cutoff_reached,
        "diffusion_cm2_s": diffusion,
        "tail_ratio": float(acf[-1] / acf[0]),
        "backend": output.backend,
        "algorithm": output.algorithm,
        "nfft": output.nfft,
        "estimated_peak_mib": output.estimated_peak_mib,
        "fallback_reason": output.fallback_reason,
    }
    return curve, metadata


def calculate_region(representative: RepresentativeWindow,
                     series: SampledSeries,
                     config: ACFDiagnosticConfig,
                     progress: Callable[[str, int, int], None] | None = None
                     ) -> RegionDiagnostic:
    """Calculate one representative full curve and its independent blocks."""
    started = time.monotonic()
    slices = block_slices(
        series.values_nm.size, config.nblocks, config.block_boundaries,
        config.diffusion_mode)
    minimum_block_samples = min(item.stop - item.start for item in slices)
    minimum_block_duration_ps = (minimum_block_samples - 1) * series.dt_fs / 1000.0
    if config.block_max_lag_ps > minimum_block_duration_ps / 2.0:
        raise ConfigurationError(
            f"block max lag {config.block_max_lag_ps:g} ps exceeds half the "
            f"shortest block duration ({minimum_block_duration_ps:g} ps)")
    full_curve, full_meta = _one_curve(
        series.values_nm, series.dt_fs, config.full_max_lag_ps, config)
    total_steps = config.nblocks + 1
    if progress is not None:
        progress("full series", 1, total_steps)
    blocks = []
    peak = float(full_meta["estimated_peak_mib"])
    for block_index, block_slice in enumerate(slices):
        curve, metadata = _one_curve(
            series.values_nm[block_slice], series.dt_fs,
            config.block_max_lag_ps, config)
        peak = max(peak, float(metadata["estimated_peak_mib"]))
        blocks.append(BlockDiagnostic(
            block=block_index,
            start_time_ps=float(series.times_ps[block_slice.start]),
            end_time_ps=float(series.times_ps[block_slice.stop - 1]),
            n_samples=int(block_slice.stop - block_slice.start),
            curve=curve,
            cutoff_last_lag_ps=float(metadata["cutoff_last_lag_ps"]),
            cutoff_reached=bool(metadata["cutoff_reached"]),
            diffusion_cm2_s=float(metadata["diffusion_cm2_s"]),
            tail_ratio=float(metadata["tail_ratio"]),
            backend=str(metadata["backend"]),
            algorithm=str(metadata["algorithm"]),
            estimated_peak_mib=float(metadata["estimated_peak_mib"]),
            fallback_reason=metadata["fallback_reason"]))
        if progress is not None:
            progress(f"block {block_index + 1}/{config.nblocks}",
                     block_index + 2, total_steps)
    segment_means = np.asarray(series.metadata["stationarity_segment_means_nm"])
    standard_deviation = math.sqrt(float(series.metadata["coordinate_variance_nm2"]))
    stationarity = (float(np.ptp(segment_means)) / standard_deviation
                    if standard_deviation > 0 else float("inf"))
    elapsed = time.monotonic() - started
    return RegionDiagnostic(
        representative=representative,
        dt_fs=float(series.dt_fs),
        n_samples=int(series.values_nm.size),
        selected_first_time_ps=float(series.times_ps[0]),
        selected_last_time_ps=float(series.times_ps[-1]),
        full_curve=full_curve,
        full_cutoff_last_lag_ps=float(full_meta["cutoff_last_lag_ps"]),
        full_cutoff_reached=bool(full_meta["cutoff_reached"]),
        full_diffusion_cm2_s=float(full_meta["diffusion_cm2_s"]),
        full_tail_ratio=float(full_meta["tail_ratio"]),
        full_lag_truncated_by_series=bool(
            full_meta["lag_truncated_by_series"]),
        full_estimated_peak_mib=float(full_meta["estimated_peak_mib"]),
        blocks=tuple(blocks),
        stationarity_range_sigma=stationarity,
        stationarity_warning=bool(
            stationarity > config.stationarity_threshold_sigma),
        backend=str(full_meta["backend"]),
        algorithm=str(full_meta["algorithm"]),
        fallback_reason=full_meta["fallback_reason"],
        estimated_peak_mib=peak,
        elapsed_seconds=elapsed,
        samples_per_second=(series.values_nm.size / elapsed
                            if elapsed > 0 else float("inf")),
        source_metadata=series.metadata)
