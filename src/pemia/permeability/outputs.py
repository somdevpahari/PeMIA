"""Auditable tables, metadata, summaries, and figures for permeability."""

from __future__ import annotations

import csv
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path
import platform
import shlex
import sys

import numpy as np
import scipy

from .. import __version__
from ..io_utils import atomic_text, source_tree_hash, write_json
from ..outputs import numeric_text
from .plotting import plot_result
from .types import PermeabilityResult, PermeabilityRun


def _quantile(result: PermeabilityResult, key: str, size: int) -> np.ndarray:
    value = result.profile_quantiles.get(key)
    return np.full(size, np.nan) if value is None else value


def write_profile(path: str | Path, result: PermeabilityResult) -> None:
    """Write the point and interval profile underlying every plot."""
    keys = (
        "pmf_low", "pmf_median", "pmf_high",
        "diffusion_low", "diffusion_median", "diffusion_high",
        "log10_resistance_density_low", "log10_resistance_density_median",
        "log10_resistance_density_high", "cumulative_low",
        "cumulative_median", "cumulative_high")
    header = [
        "xi_nm", "pmf_kcal_mol", "diffusion_cm2_s",
        "resistance_density_s_cm2",
        "log10_resistance_density_s_cm2",
        "cumulative_resistance_s_cm",
        "cumulative_resistance_fraction_low_to_high",
        "diffusion_endpoint_extended", *keys]
    arrays = {key: _quantile(result, key, result.xi_nm.size) for key in keys}
    with atomic_text(path) as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for index, xi in enumerate(result.xi_nm):
            row = [
                xi, result.pmf_kcal_mol[index], result.diffusion_cm2_s[index],
                result.resistance_density_s_cm2[index],
                result.log10_resistance_density_s_cm2[index],
                result.resistance_s_cm * result.cumulative_resistance_fraction[index],
                result.cumulative_resistance_fraction[index],
                "true" if result.diffusion_endpoint_extended[index] else "false"]
            row.extend(arrays[key][index] for key in keys)
            writer.writerow([
                value if isinstance(value, str) else numeric_text(value)
                for value in row])


def write_draws(path: str | Path, result: PermeabilityResult) -> None:
    """Write every PMF-profile x diffusion-block scalar draw."""
    fields = [
        "pmf_profile", "diffusion_block", "resistance_s_cm",
        "log10_resistance_s_cm", "permeability_cm_s",
        "log10_permeability_cm_s"]
    with atomic_text(path) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for draw in result.draws:
            writer.writerow({
                key: ("" if draw[key] is None else
                      numeric_text(draw[key]) if isinstance(draw[key], float)
                      else draw[key])
                for key in fields})


def _summary_row(run: PermeabilityRun,
                 result: PermeabilityResult) -> dict[str, object]:
    uncertainty = result.scalar_uncertainty
    coverage = run.coverage_diagnostics
    support = coverage.get("histogram_support") or {}
    sensitivity = result.coverage_sensitivity
    return {
        "estimator": result.estimator,
        "status": "provisional" if run.provisional else "complete",
        "path_mode": run.config.path_mode,
        "path_factor": run.path_factor,
        "temperature_K": run.temperature_K,
        "xi_min_nm": run.effective_xi_min_nm,
        "xi_max_nm": run.effective_xi_max_nm,
        "coverage_policy": coverage.get("policy", run.config.coverage_policy),
        "lower_endpoint_extension_nm": coverage.get("lower_extension_nm", 0.0),
        "upper_endpoint_extension_nm": coverage.get("upper_extension_nm", 0.0),
        "extended_pmf_points": coverage.get("extended_pmf_points", 0),
        "histogram_min_relative_count": (
            support.get("minimum_relative_count_in_extension")
            if support.get("minimum_relative_count_in_extension") is not None
            else np.nan),
        "histogram_min_contributors": (
            support.get("minimum_contributors_in_extension")
            if support.get("minimum_contributors_in_extension") is not None
            else np.nan),
        "resistance_s_cm": result.resistance_s_cm,
        "log10_resistance_s_cm": result.log10_resistance_s_cm,
        "permeability_cm_s": result.permeability_cm_s,
        "log10_permeability_cm_s": result.log10_permeability_cm_s,
        "uncertainty_draws": uncertainty.get("draw_count", 0),
        "permeability_low_cm_s": uncertainty.get("permeability_low_cm_s", np.nan),
        "permeability_median_cm_s": uncertainty.get(
            "permeability_median_cm_s", np.nan),
        "permeability_high_cm_s": uncertainty.get("permeability_high_cm_s", np.nan),
        "log10_permeability_low": uncertainty.get(
            "log10_permeability_low", np.nan),
        "log10_permeability_median": uncertainty.get(
            "log10_permeability_median", np.nan),
        "log10_permeability_high": uncertainty.get(
            "log10_permeability_high", np.nan),
        "coverage_sensitivity_permeability_low_cm_s": sensitivity.get(
            "permeability_low_cm_s", np.nan),
        "coverage_sensitivity_permeability_high_cm_s": sensitivity.get(
            "permeability_high_cm_s", np.nan),
        "coverage_sensitivity_span_factor": sensitivity.get(
            "span_factor", np.nan),
        "dominant_resistance_xi_nm": result.dominant_xi_nm,
        "cumulative_05_xi_nm": result.cumulative_05_xi_nm,
        "cumulative_50_xi_nm": result.cumulative_50_xi_nm,
        "cumulative_95_xi_nm": result.cumulative_95_xi_nm,
    }


def _json_result(result: PermeabilityResult) -> dict:
    return {
        "estimator": result.estimator,
        **asdict(result.provenance),
        "resistance_s_cm": result.resistance_s_cm,
        "log10_resistance_s_cm": result.log10_resistance_s_cm,
        "permeability_cm_s": result.permeability_cm_s,
        "log10_permeability_cm_s": result.log10_permeability_cm_s,
        "scalar_uncertainty": result.scalar_uncertainty,
        "dominant_resistance_xi_nm": result.dominant_xi_nm,
        "cumulative_05_xi_nm": result.cumulative_05_xi_nm,
        "cumulative_50_xi_nm": result.cumulative_50_xi_nm,
        "cumulative_95_xi_nm": result.cumulative_95_xi_nm,
        "diffusion_block_ids": result.diffusion_block_ids,
        "complete_profiles": len(result.diffusion_block_ids),
        "coverage_sensitivity": result.coverage_sensitivity,
    }


def write_permeability_outputs(
        run: PermeabilityRun,
        requested_argv: list[str],
        plot_formats: tuple[str, ...] = ("png", "pdf"),
        make_plots: bool = True,
        log_file: str | None = None) -> dict[str, str]:
    """Write all permeability artifacts and return their stable path mapping."""
    prefix = str(run.config.output_prefix)
    paths: dict[str, str] = {}
    for result in run.results:
        name = result.estimator
        profile_path = f"{prefix}_{name}_permeability_profile.tsv"
        write_profile(profile_path, result)
        paths[f"{name}_profile"] = profile_path
        if result.draws:
            draws_path = f"{prefix}_{name}_permeability_draws.tsv"
            write_draws(draws_path, result)
            paths[f"{name}_draws"] = draws_path
        if make_plots:
            for image_format in plot_formats:
                figure_path = f"{prefix}_{name}_permeability_overview.{image_format}"
                plot_result(figure_path, run, result, image_format)
                paths[f"{name}_figure_{image_format}"] = figure_path

    summary_rows = [_summary_row(run, result) for result in run.results]
    summary_path = f"{prefix}_permeability_summary.tsv"
    with atomic_text(summary_path) as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(summary_rows[0]), delimiter="\t",
            lineterminator="\n")
        writer.writeheader()
        for row in summary_rows:
            writer.writerow({key: (value if isinstance(value, str)
                                   else numeric_text(value))
                             for key, value in row.items()})
    paths["summary_tsv"] = summary_path

    report_path = f"{prefix}_permeability_summary.txt"
    with atomic_text(report_path) as handle:
        handle.write(f"PeMIA permeability post-processing {__version__}\n")
        handle.write(f"status\t{'PROVISIONAL' if run.provisional else 'COMPLETE'}\n")
        handle.write(f"path_mode\t{run.config.path_mode}\n")
        handle.write(f"path_factor\t{run.path_factor:g}\n")
        handle.write(f"temperature_K\t{run.temperature_K:.8g}\n")
        handle.write(f"pmf_energy_unit_input\t{run.energy_unit_input}\n")
        handle.write(f"pmf_sign_applied\t{run.pmf_sign_applied}\n")
        handle.write(f"pmf_zero_mode\t{run.config.pmf_zero}\n")
        handle.write(
            f"pmf_zero_offset_kcal_mol\t{run.pmf_zero_offset_kcal_mol:.17g}\n")
        handle.write(f"pmf_bootstrap_profiles\t{run.pmf_bootstrap_count}\n")
        handle.write(
            f"integration_interval_nm\t{run.effective_xi_min_nm:.8g}\t"
            f"{run.effective_xi_max_nm:.8g}\n")
        coverage = run.coverage_diagnostics
        handle.write("\n[COVERAGE]\n")
        handle.write(f"policy\t{coverage.get('policy')}\n")
        handle.write(
            f"diffusion_endpoint_mode\t{coverage.get('diffusion_endpoint_mode')}\n")
        handle.write(
            f"diffusion_interval_nm\t{coverage.get('diffusion_xi_min_nm'):.8g}\t"
            f"{coverage.get('diffusion_xi_max_nm'):.8g}\n")
        handle.write(
            f"endpoint_extension_nm\t{coverage.get('lower_extension_nm', 0):.8g}\t"
            f"{coverage.get('upper_extension_nm', 0):.8g}\n")
        handle.write(
            f"extended_pmf_points\t{coverage.get('extended_pmf_points', 0)}\n")
        support = coverage.get("histogram_support")
        if support:
            for key, value in support.items():
                handle.write(f"histogram_{key}\t{value}\n")
        handle.write(
            "uncertainty_sources\t"
            + ("; ".join(run.uncertainty_sources) or "none") + "\n")
        for result in run.results:
            handle.write(f"\n[{result.estimator.upper()}]\n")
            if result.provenance.requested_cutoff is not None:
                source = result.provenance
                handle.write(f"diffusion_source\t{source.diffusion_source}\n")
                handle.write(f"requested_cutoff\t{source.requested_cutoff}\n")
                handle.write(f"applied_cutoff\t{source.applied_cutoff}\n")
                handle.write(f"lag_diagnostics\t{source.lag_diagnostics}\n")
            handle.write(f"resistance_s_cm\t{result.resistance_s_cm:.17g}\n")
            handle.write(
                f"log10_resistance_s_cm\t{result.log10_resistance_s_cm:.17g}\n")
            handle.write(f"permeability_cm_s\t{result.permeability_cm_s:.17g}\n")
            handle.write(
                f"log10_permeability_cm_s\t{result.log10_permeability_cm_s:.17g}\n")
            for key, value in result.scalar_uncertainty.items():
                handle.write(f"{key}\t{value:.17g}\n")
            if result.coverage_sensitivity:
                for key, value in result.coverage_sensitivity.items():
                    handle.write(f"coverage_sensitivity_{key}\t{value}\n")
            handle.write(f"dominant_resistance_xi_nm\t{result.dominant_xi_nm:.8g}\n")
            handle.write(
                f"central_90pct_resistance_interval_nm\t"
                f"{result.cumulative_05_xi_nm:.8g}\t"
                f"{result.cumulative_95_xi_nm:.8g}\n")
        if run.qc_messages:
            handle.write("\n[QC]\n")
            for message in run.qc_messages:
                handle.write(f"warning\t{message}\n")
    paths["summary_txt"] = report_path

    metadata_path = f"{prefix}_permeability_metadata.json"
    paths["metadata"] = metadata_path
    if log_file:
        paths["log"] = log_file
    package_root = Path(__file__).resolve().parents[1]
    payload = {
        "schema_version": 2,
        "suite_version": __version__,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "command": shlex.join([sys.executable, "-m", "pemia", *requested_argv]),
        "requested_argv": requested_argv,
        "scientific_contract": {
            "model": "inhomogeneous solubility-diffusion",
            "local_resistance_density": "exp(W/(R*T))/D; units s cm^-2",
            "integrated_resistance": "integral r(xi) dxi; xi converted nm to cm",
            "permeability": "1/integrated_resistance; units cm s^-1",
            "quadrature": "trapezoidal, evaluated in log space",
            "uncertainty": (
                "Cartesian product of whole PMF bootstrap profiles and whole "
                "diffusion block profiles; spatial covariance retained"),
            "symmetric_full": "doubles supplied half-path resistance",
            "support_clamp": (
                "outside the measured D-coordinate range, hold D at the nearest "
                "endpoint only after WHAM-histogram support and extension limits pass"),
            "coverage_sensitivity": (
                "separate deterministic range obtained by bounding extended D with "
                "the first two measured windows; not part of the statistical interval"),
        },
        "config": asdict(run.config),
        "resolved": {
            "temperature_K": run.temperature_K,
            "energy_unit_input": run.energy_unit_input,
            "pmf_sign_applied": run.pmf_sign_applied,
            "pmf_zero_offset_kcal_mol": run.pmf_zero_offset_kcal_mol,
            "pmf_bootstrap_count": run.pmf_bootstrap_count,
            "effective_xi_min_nm": run.effective_xi_min_nm,
            "effective_xi_max_nm": run.effective_xi_max_nm,
            "path_factor": run.path_factor,
            "coverage": run.coverage_diagnostics,
        },
        "status": "provisional" if run.provisional else "complete",
        "qc_counts": run.qc_counts,
        "qc_messages": run.qc_messages,
        "uncertainty_sources": run.uncertainty_sources,
        "results": [_json_result(result) for result in run.results],
        "input_sha256": run.input_hashes,
        "dependencies": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "source_tree_sha256": source_tree_hash(package_root),
        "outputs": paths,
    }
    write_json(metadata_path, payload)
    return paths
