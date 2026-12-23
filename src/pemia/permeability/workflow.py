"""End-to-end permeability workflow over existing PeMIA and WHAM outputs."""

from __future__ import annotations

import logging
import time

import numpy as np

from ..errors import ConfigurationError
from ..io_utils import sha256_file
from .core import (
    assess_histogram_support,
    coordinate_at_fraction,
    endpoint_diffusion_bounds,
    endpoint_extension_lengths,
    energy_factor_to_kcal,
    integrate_resistance,
    interpolate_diffusion,
    resolve_pmf_sign,
    select_integration_grid,
    zero_pmf_profiles,
)
from .readers import read_diffusion_series, read_histogram, read_metadata, read_pmf
from .types import PermeabilityConfig, PermeabilityResult, PermeabilityRun
from .uncertainty import propagate_uncertainty


def _validate_config(config: PermeabilityConfig) -> None:
    errors = []
    if config.path_mode not in {"half", "symmetric-full", "full"}:
        errors.append("path must be half, symmetric-full, or full")
    if not config.estimators or set(config.estimators) - {"pacf", "vacf"}:
        errors.append("estimators must contain pacf and/or vacf")
    if config.energy_unit not in {"auto", "kcal", "kj"}:
        errors.append("energy-unit must be auto, kcal, or kj")
    if config.pmf_x_sign not in {"auto", "as-is", "negate"}:
        errors.append("pmf-x-sign must be auto, as-is, or negate")
    if config.pmf_zero not in {"bulk", "right", "left", "none"}:
        errors.append("pmf-zero must be bulk, right, left, or none")
    if config.interpolation not in {"log-linear", "linear"}:
        errors.append("interpolation must be log-linear or linear")
    if config.coverage_policy not in {"strict", "overlap", "snap", "support-clamp"}:
        errors.append("coverage-policy must be strict, overlap, snap, or support-clamp")
    if config.coverage_policy == "support-clamp" and config.pmf_histogram_path is None:
        errors.append("coverage-policy support-clamp requires --pmf-histogram")
    if config.qc_policy not in {"warn", "strict", "ignore"}:
        errors.append("qc-policy must be warn, strict, or ignore")
    if not 0 < config.confidence < 1:
        errors.append("confidence must be between 0 and 1")
    if config.temperature_K is not None and config.temperature_K <= 0:
        errors.append("temperature-k must be >0")
    if config.max_diffusion_gap_nm <= 0 or config.max_pmf_gap_nm <= 0:
        errors.append("maximum grid gaps must be >0")
    if config.endpoint_tolerance_nm <= 0:
        errors.append("endpoint-tolerance-nm must be >0")
    if config.max_support_extension_nm <= 0:
        errors.append("max-support-extension-nm must be >0")
    if not 0 <= config.min_histogram_relative_count <= 1:
        errors.append("min-histogram-relative-count must be between 0 and 1")
    if config.min_histogram_contributors < 1:
        errors.append("min-histogram-contributors must be >=1")
    if config.min_valid_blocks is not None and config.min_valid_blocks < 2:
        errors.append("min-valid-blocks must be >=2")
    for path, label in (
            (config.pmf_path, "PMF"), (config.windows_path, "windows"),
            (config.diffusion_blocks_path, "diffusion blocks"),
            (config.pmf_bootstrap_path, "PMF bootstrap"),
            (config.pmf_histogram_path, "PMF histogram"),
            (config.metadata_path, "metadata")):
        if path is not None and not path.is_file():
            errors.append(f"{label} file does not exist: {path}")
    if errors:
        raise ConfigurationError("invalid permeability configuration:\n- "
                                 + "\n- ".join(errors))


def _merge_counts(target: dict[str, int], source: dict[str, int],
                  estimator: str) -> None:
    shared = {"tail_warning_windows", "stationarity_warning_windows"}
    for key, value in source.items():
        output_key = key if key in shared else f"{estimator}_{key}"
        if key in shared:
            target[output_key] = max(target.get(output_key, 0), int(value))
        else:
            target[output_key] = target.get(output_key, 0) + int(value)


def run_permeability(config: PermeabilityConfig,
                     logger: logging.Logger | None = None) -> PermeabilityRun:
    """Calculate one or both estimator-specific permeability profiles."""
    _validate_config(config)
    logger = logger or logging.getLogger("pemia")
    started = time.monotonic()
    logger.info("permeability: reading PMF and PeMIA diffusion outputs")
    metadata = read_metadata(config.metadata_path)
    pmf = read_pmf(config.pmf_path, config.pmf_bootstrap_path)
    first_series = read_diffusion_series(
        config.windows_path, config.diffusion_blocks_path,
        config.estimators[0], metadata, config.pacf_sensitivity_cutoff,
        config.vacf_min_r2)

    detected_unit = pmf.detected_energy_unit
    energy_unit = detected_unit if config.energy_unit == "auto" else config.energy_unit
    if energy_unit is None:
        raise ConfigurationError(
            "could not infer PMF energy unit from XVG; pass --energy-unit kcal or kj")
    temperature = (config.temperature_K if config.temperature_K is not None
                   else pmf.detected_temperature_K)
    if temperature is None:
        raise ConfigurationError(
            "could not infer temperature from the PMF command header; pass --temperature-k")
    qc_messages: list[str] = []
    if (config.temperature_K is not None and pmf.detected_temperature_K is not None
            and not np.isclose(config.temperature_K, pmf.detected_temperature_K,
                               rtol=0.0, atol=0.01)):
        qc_messages.append(
            f"requested temperature {config.temperature_K:g} K differs from PMF-header "
            f"temperature {pmf.detected_temperature_K:g} K")
    if (config.energy_unit != "auto" and detected_unit is not None
            and config.energy_unit != detected_unit):
        qc_messages.append(
            f"requested energy unit {config.energy_unit} overrides PMF-header unit "
            f"{detected_unit}")

    sign, pmf_xi, order = resolve_pmf_sign(
        pmf.xi_raw_nm, first_series.xi_nm, config.pmf_x_sign)
    factor = energy_factor_to_kcal(energy_unit)
    point_full = pmf.energy_raw[order] * factor
    bootstrap_full = (None if pmf.bootstrap_raw is None else
                      pmf.bootstrap_raw[:, order] * factor)
    point_full, point_offsets = zero_pmf_profiles(
        pmf_xi, point_full, config.pmf_zero, config.bulk_min_nm)
    if bootstrap_full is not None:
        bootstrap_full, _ = zero_pmf_profiles(
            pmf_xi, bootstrap_full, config.pmf_zero, config.bulk_min_nm)

    target_xi, pmf_mask, coverage_messages = select_integration_grid(
        pmf_xi, first_series.xi_nm, config.xi_min_nm, config.xi_max_nm,
        config.coverage_policy, config.max_pmf_gap_nm,
        config.max_diffusion_gap_nm, config.endpoint_tolerance_nm,
        config.max_support_extension_nm)
    qc_messages.extend(coverage_messages)
    lower_extension, upper_extension = endpoint_extension_lengths(
        target_xi, first_series.xi_nm)
    extended_mask = (
        (target_xi < first_series.xi_nm[0] - 1.0e-12)
        | (target_xi > first_series.xi_nm[-1] + 1.0e-12))
    endpoint_mode = (
        "constant" if config.coverage_policy in {"snap", "support-clamp"}
        else "reject")
    histogram_support = None
    if config.coverage_policy == "support-clamp":
        # Validation requires this path for support-clamp.
        histogram = read_histogram(config.pmf_histogram_path)  # type: ignore[arg-type]
        histogram_support = assess_histogram_support(
            histogram.xi_raw_nm, histogram.counts_by_window, sign,
            target_xi, first_series.xi_nm,
            config.min_histogram_relative_count,
            config.min_histogram_contributors)
        if np.any(extended_mask):
            qc_messages.append(
                "WHAM-supported constant endpoint D extension accepted: "
                f"{histogram_support['extended_pmf_points']} PMF point(s), minimum "
                f"relative histogram count "
                f"{histogram_support['minimum_relative_count_in_extension']:.6g}, "
                f"minimum contributing windows "
                f"{histogram_support['minimum_contributors_in_extension']}")
            logger.info(
                "permeability: histogram support accepted for %d extended point(s); "
                "min relative count=%.6g, min contributors=%d",
                histogram_support["extended_pmf_points"],
                histogram_support["minimum_relative_count_in_extension"],
                histogram_support["minimum_contributors_in_extension"])
    coverage_diagnostics = {
        "policy": config.coverage_policy,
        "diffusion_endpoint_mode": endpoint_mode,
        "diffusion_xi_min_nm": float(first_series.xi_nm[0]),
        "diffusion_xi_max_nm": float(first_series.xi_nm[-1]),
        "lower_extension_nm": lower_extension,
        "upper_extension_nm": upper_extension,
        "extended_pmf_points": int(np.count_nonzero(extended_mask)),
        "histogram_support": histogram_support,
        "sensitivity_contract": (
            "point-estimate endpoint D bounded by the first two measured windows; "
            "reported separately from PMF-bootstrap x diffusion-block uncertainty"
            if np.any(extended_mask) else None),
    }
    point_pmf = point_full[pmf_mask]
    bootstrap_pmf = (None if bootstrap_full is None
                     else bootstrap_full[:, pmf_mask])
    path_factor = 2.0 if config.path_mode == "symmetric-full" else 1.0
    min_valid_blocks = config.min_valid_blocks
    if min_valid_blocks is None:
        value = metadata.get("config", {}).get("min_valid_blocks", 2)
        min_valid_blocks = int(value) if value is not None else 2

    logger.info(
        "permeability: xi %.6g..%.6g nm, sign=%s, PMF unit=%s, T=%.4g K, path=%s",
        target_xi[0], target_xi[-1], sign, energy_unit, temperature,
        config.path_mode)
    results: list[PermeabilityResult] = []
    qc_counts: dict[str, int] = {}
    any_diffusion_blocks = False
    for estimator_index, estimator in enumerate(config.estimators):
        series = (first_series if estimator_index == 0 else read_diffusion_series(
            config.windows_path, config.diffusion_blocks_path, estimator,
            metadata, config.pacf_sensitivity_cutoff, config.vacf_min_r2))
        if not np.allclose(series.xi_nm, first_series.xi_nm,
                           rtol=0.0, atol=1.0e-12):
            raise ConfigurationError(
                f"{estimator.upper()} diffusion coordinates differ from the first "
                "requested estimator")
        _merge_counts(qc_counts, series.qc_counts, estimator)
        qc_messages.extend(series.qc_messages)
        point_diffusion = interpolate_diffusion(
            series.xi_nm, series.point_cm2_s, target_xi,
            config.interpolation, endpoint_mode=endpoint_mode)
        block_diffusion = None
        if series.blocks_cm2_s is not None:
            if len(series.block_ids) < min_valid_blocks:
                raise ConfigurationError(
                    f"{estimator.upper()} has {len(series.block_ids)} complete block "
                    f"profiles; min-valid-blocks is {min_valid_blocks}")
            block_diffusion = interpolate_diffusion(
                series.xi_nm, series.blocks_cm2_s, target_xi,
                config.interpolation, endpoint_mode=endpoint_mode)
            any_diffusion_blocks = True
            if config.pacf_sensitivity_cutoff is None:
                block_mean = np.mean(series.blocks_cm2_s, axis=0)
                relative = np.max(np.abs(block_mean - series.point_cm2_s)
                                  / series.point_cm2_s)
                if relative > 1.0e-6:
                    qc_messages.append(
                        f"{estimator.upper()} master-table means differ from block means "
                        f"by up to {relative:.3g} relative")
        elif config.diffusion_blocks_path is not None:
            raise ConfigurationError(
                f"no complete correlated {estimator.upper()} block profiles remain")

        point_calculation = integrate_resistance(
            target_xi, point_pmf, point_diffusion, temperature, path_factor)
        coverage_sensitivity: dict[str, object] = {}
        if np.any(extended_mask):
            diffusion_low, diffusion_high = endpoint_diffusion_bounds(
                series.xi_nm, series.point_cm2_s, target_xi,
                config.interpolation)
            low_calculation = integrate_resistance(
                target_xi, point_pmf, diffusion_low, temperature, path_factor)
            high_calculation = integrate_resistance(
                target_xi, point_pmf, diffusion_high, temperature, path_factor)
            lower_p = min(low_calculation.permeability,
                          high_calculation.permeability)
            upper_p = max(low_calculation.permeability,
                          high_calculation.permeability)
            lower_log = min(low_calculation.log10_permeability,
                            high_calculation.log10_permeability)
            upper_log = max(low_calculation.log10_permeability,
                            high_calculation.log10_permeability)
            coverage_sensitivity = {
                "method": "endpoint D bounded by first two measured windows",
                "permeability_low_cm_s": lower_p,
                "permeability_high_cm_s": upper_p,
                "log10_permeability_low": lower_log,
                "log10_permeability_high": upper_log,
                "span_factor": upper_p / lower_p,
            }
            logger.info(
                "permeability: %s endpoint-model sensitivity P=%.6g..%.6g cm/s "
                "(span %.4g-fold)", estimator.upper(), lower_p, upper_p,
                upper_p / lower_p)
        pmf_draw_profiles = (bootstrap_pmf if bootstrap_pmf is not None
                             else point_pmf[None, :])
        diffusion_draw_profiles = (block_diffusion if block_diffusion is not None
                                   else point_diffusion[None, :])
        draws, scalar_uncertainty, profile_quantiles = propagate_uncertainty(
            target_xi, pmf_draw_profiles, diffusion_draw_profiles,
            temperature, path_factor, config.confidence,
            pmf_is_uncertain=bootstrap_pmf is not None,
            diffusion_is_uncertain=block_diffusion is not None,
            diffusion_block_ids=series.block_ids)
        dominant = float(target_xi[np.argmax(
            point_calculation.log10_resistance_density)])
        result = PermeabilityResult(
            estimator=estimator,
            xi_nm=target_xi.copy(),
            pmf_kcal_mol=point_pmf.copy(),
            diffusion_cm2_s=point_diffusion,
            resistance_density_s_cm2=point_calculation.resistance_density,
            log10_resistance_density_s_cm2=(
                point_calculation.log10_resistance_density),
            cumulative_resistance_fraction=(
                point_calculation.cumulative_fraction),
            resistance_s_cm=point_calculation.resistance,
            log10_resistance_s_cm=point_calculation.log10_resistance,
            permeability_cm_s=point_calculation.permeability,
            log10_permeability_cm_s=point_calculation.log10_permeability,
            profile_quantiles=profile_quantiles,
            draws=draws,
            scalar_uncertainty=scalar_uncertainty,
            dominant_xi_nm=dominant,
            cumulative_50_xi_nm=coordinate_at_fraction(
                target_xi, point_calculation.cumulative_fraction, 0.50),
            cumulative_05_xi_nm=coordinate_at_fraction(
                target_xi, point_calculation.cumulative_fraction, 0.05),
            cumulative_95_xi_nm=coordinate_at_fraction(
                target_xi, point_calculation.cumulative_fraction, 0.95),
            diffusion_block_ids=series.block_ids,
            diffusion_endpoint_extended=extended_mask.copy(),
            coverage_sensitivity=coverage_sensitivity)
        results.append(result)
        logger.info(
            "permeability: %s P=%.6g cm/s (log10 P=%.6f), draws=%d",
            estimator.upper(), result.permeability_cm_s,
            result.log10_permeability_cm_s, len(draws))

    qc_messages = list(dict.fromkeys(qc_messages))
    if config.qc_policy == "strict" and qc_messages:
        raise ConfigurationError(
            "strict permeability QC rejected the inputs:\n- "
            + "\n- ".join(qc_messages))
    provisional = config.qc_policy == "warn" and bool(qc_messages)
    if provisional:
        for message in qc_messages:
            logger.warning("permeability QC: %s", message)
    sources = []
    if bootstrap_pmf is not None:
        sources.append("correlated PMF bootstrap profiles")
    if any_diffusion_blocks:
        sources.append("correlated diffusion time-block profiles")
    input_paths = [config.pmf_path, config.windows_path]
    input_paths.extend(path for path in (
        config.pmf_bootstrap_path, config.diffusion_blocks_path,
        config.pmf_histogram_path, config.metadata_path) if path is not None)
    hashes = {str(path): sha256_file(path) for path in input_paths}
    logger.info("permeability: completed %d estimator(s) in %.3f s",
                len(results), time.monotonic() - started)
    return PermeabilityRun(
        config=config,
        temperature_K=float(temperature),
        energy_unit_input=energy_unit,
        pmf_sign_applied=sign,
        pmf_zero_offset_kcal_mol=float(point_offsets[0]),
        pmf_bootstrap_count=(0 if bootstrap_pmf is None
                             else int(bootstrap_pmf.shape[0])),
        effective_xi_min_nm=float(target_xi[0]),
        effective_xi_max_nm=float(target_xi[-1]),
        path_factor=path_factor,
        results=tuple(results),
        coverage_diagnostics=coverage_diagnostics,
        qc_counts=qc_counts,
        qc_messages=tuple(qc_messages),
        provisional=provisional,
        uncertainty_sources=tuple(sources),
        input_hashes=hashes)
