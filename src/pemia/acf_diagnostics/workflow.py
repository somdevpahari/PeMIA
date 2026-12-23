"""Orchestrate representative selection, series reading, and PACF diagnostics."""

from __future__ import annotations

import logging
import math
from pathlib import Path
import time

from ..errors import ConfigurationError
from ..io_utils import sha256_file
from ..timeseries.readers import read_series
from .calculation import calculate_region
from .selection import (
    read_window_candidates,
    resolve_surface_target,
    select_representatives,
)
from .types import ACFDiagnosticConfig, ACFDiagnosticRun


def _validate(config: ACFDiagnosticConfig) -> None:
    errors = []
    if not config.windows_path.is_file():
        errors.append(f"windows table does not exist: {config.windows_path}")
    if config.pmf_path is not None and not config.pmf_path.is_file():
        errors.append(f"PMF does not exist: {config.pmf_path}")
    if config.begin_ns is not None and config.end_ns is not None \
            and config.end_ns <= config.begin_ns:
        errors.append("end must be greater than begin")
    if config.nblocks < 2:
        errors.append("nblocks must be >=2")
    if not math.isfinite(config.full_max_lag_ps) or config.full_max_lag_ps <= 0:
        errors.append("full-max-lag-ps must be finite and >0")
    if not math.isfinite(config.block_max_lag_ps) or config.block_max_lag_ps <= 0:
        errors.append("block-max-lag-ps must be finite and >0")
    if not 0 <= config.pacf_cutoff < 1:
        errors.append("pacf-cutoff must lie in [0,1)")
    if config.plot_points < 200:
        errors.append("plot-points must be >=200")
    if config.pmf_x_sign not in {"auto", "as-is", "negate"}:
        errors.append("pmf-x-sign must be auto, as-is, or negate")
    if config.series_format not in {"gromacs", "general", "charmm", "namd"}:
        errors.append("unsupported series format")
    if config.diffusion_mode not in {"corrected", "python-legacy", "cpp-legacy"}:
        errors.append("unsupported diffusion mode")
    if config.block_boundaries not in {"half-open", "inclusive-legacy", "auto"}:
        errors.append("unsupported block-boundary policy")
    if config.correlation_method not in {"fft", "direct"}:
        errors.append("correlation-method must be fft or direct")
    if config.correlation_backend not in {"auto", "cpu", "gpu"}:
        errors.append("backend must be auto, cpu, or gpu")
    if config.fft_workers < 1:
        errors.append("fft-workers must be >=1")
    if config.memory_limit_mib < 64:
        errors.append("memory-limit-mib must be >=64")
    if config.stationarity_segments < 2:
        errors.append("stationarity-segments must be >=2")
    if config.stationarity_threshold_sigma <= 0:
        errors.append("stationarity threshold must be >0")
    if config.tail_threshold <= 0:
        errors.append("tail threshold must be >0")
    if errors:
        raise ConfigurationError("invalid ACF diagnostic configuration:\n- "
                                 + "\n- ".join(errors))


def _file_signature(path: Path) -> dict[str, int | str]:
    stat = path.stat()
    return {"path": str(path), "size_bytes": stat.st_size,
            "mtime_ns": stat.st_mtime_ns}


def run_acf_diagnostics(config: ACFDiagnosticConfig,
                        logger: logging.Logger | None = None) -> ACFDiagnosticRun:
    """Calculate three compact SI-oriented PACF diagnostic datasets."""
    _validate(config)
    logger = logger or logging.getLogger("pemia")
    candidates = read_window_candidates(
        config.windows_path, config.path_root)
    surface_target, surface_source, pmf_sign = resolve_surface_target(
        candidates, config.pmf_path, config.surface_xi_nm, config.pmf_x_sign)
    representatives = select_representatives(
        candidates, config.core_xi_nm, surface_target,
        config.solvent_xi_nm, {
            "core": config.core_window_label,
            "surface": config.surface_window_label,
            "solvent": config.solvent_window_label,
        })
    logger.info(
        "ACF representatives: %s",
        "; ".join(
            f"{item.region}={item.label} xi={item.xi_nm:+.4f} nm "
            f"(target {item.target_xi_nm:+.4f})" for item in representatives))

    regions = []
    warnings: list[str] = []
    pullx_signatures = []
    for index, representative in enumerate(representatives, 1):
        if not representative.pullx.is_file():
            raise ConfigurationError(
                f"selected {representative.region} pullx does not exist: "
                f"{representative.pullx}; run from the simulation root or pass --path-root")
        logger.info(
            "ACF [%d/3] reading %s window %s (%s)", index,
            representative.region, representative.label,
            representative.pullx)
        read_started = time.monotonic()
        series = read_series(
            representative.pullx, series_format=config.series_format,
            column=config.pull_column,
            begin_ps=(None if config.begin_ns is None
                      else config.begin_ns * 1000.0),
            end_ps=(None if config.end_ns is None else config.end_ns * 1000.0),
            dt_fs=config.sample_dt_fs,
            coordinate_scale_to_nm=config.coordinate_scale_to_nm,
            time_origin_ps=config.series_time_origin_ps,
            dt_relative_tolerance=config.dt_relative_tolerance,
            strict=config.strict_series,
            max_coordinate_jump_nm=config.max_coordinate_jump_nm,
            stationarity_segments=config.stationarity_segments,
            memory_limit_mib=config.memory_limit_mib)
        logger.info(
            "ACF [%d/3] loaded %d samples in %.2f s; calculating full %.3g ps "
            "and %d non-overlapping blocks at %.3g ps",
            index, series.values_nm.size, time.monotonic() - read_started,
            config.full_max_lag_ps, config.nblocks,
            config.block_max_lag_ps)
        calculation_started = time.monotonic()

        def progress(step: str, completed: int, total: int) -> None:
            elapsed = time.monotonic() - calculation_started
            eta = elapsed / completed * (total - completed)
            logger.info(
                "ACF [%d/3] %s: %s complete (%d/%d); elapsed %.1f s, "
                "estimated remaining %.1f s",
                index, representative.region, step, completed, total,
                elapsed, eta)

        region = calculate_region(
            representative, series, config, progress=progress)
        regions.append(region)
        selected_duration_ps = (
            region.selected_last_time_ps - region.selected_first_time_ps)
        block_duration_ps = min(
            block.end_time_ps - block.start_time_ps for block in region.blocks)
        if config.full_max_lag_ps > 0.2001 * selected_duration_ps:
            warnings.append(
                f"{representative.region}: full lag is "
                f"{config.full_max_lag_ps / selected_duration_ps:.1%} of the "
                "selected duration (>20%)")
        if region.full_lag_truncated_by_series:
            warnings.append(
                f"{representative.region}: requested full lag "
                f"{config.full_max_lag_ps:g} ps was truncated to "
                f"{region.full_curve.lag_ps[-1]:g} ps by the selected series")
        if config.block_max_lag_ps > 0.2001 * block_duration_ps:
            warnings.append(
                f"{representative.region}: block lag is "
                f"{config.block_max_lag_ps / block_duration_ps:.1%} of the shortest "
                "block duration (>20%)")
        if not region.full_cutoff_reached:
            warnings.append(
                f"{representative.region}: full PACF did not reach cutoff "
                f"{config.pacf_cutoff:g} within {config.full_max_lag_ps:g} ps")
        block_caps = sum(not block.cutoff_reached for block in region.blocks)
        if block_caps:
            warnings.append(
                f"{representative.region}: {block_caps}/{len(region.blocks)} block "
                "PACFs did not reach the cutoff before the block lag cap")
        if abs(region.full_tail_ratio) > config.tail_threshold:
            warnings.append(
                f"{representative.region}: |full PACF tail|="
                f"{abs(region.full_tail_ratio):.4g} exceeds "
                f"{config.tail_threshold:g}")
        if region.stationarity_warning:
            warnings.append(
                f"{representative.region}: stationarity mean range is "
                f"{region.stationarity_range_sigma:.3g} sigma")
        fallback_steps = []
        if region.fallback_reason:
            fallback_steps.append("full series")
        fallback_steps.extend(
            f"block {block.block}" for block in region.blocks
            if block.fallback_reason)
        if fallback_steps:
            warnings.append(
                f"{representative.region}: GPU-to-CPU fallback in "
                + ", ".join(fallback_steps))
        logger.info(
            "ACF [%d/3] %s finished in %.2f s (%.3g samples/s); cutoff %.3g ps, "
            "D=%.4g cm^2/s, tail=%+.4g, backend=%s, algorithm=%s",
            index, representative.region, region.elapsed_seconds,
            region.samples_per_second, region.full_cutoff_last_lag_ps,
            region.full_diffusion_cm2_s, region.full_tail_ratio,
            region.backend, region.algorithm)
        pullx_signatures.append(_file_signature(representative.pullx))

    for warning in warnings:
        logger.warning("ACF diagnostic: %s", warning)
    provenance = {
        "windows_sha256": sha256_file(config.windows_path),
        "pmf_sha256": (sha256_file(config.pmf_path)
                       if config.pmf_path is not None else None),
        "pullx_files": pullx_signatures,
    }
    return ACFDiagnosticRun(
        config=config, regions=tuple(regions),
        surface_target_source=surface_source,
        pmf_sign_applied=pmf_sign,
        warnings=tuple(warnings), input_provenance=provenance)
