"""Auditable tables, metadata, reports, and figures for ACF diagnostics."""

from __future__ import annotations

import csv
from dataclasses import asdict
from datetime import datetime, timezone
import logging
from pathlib import Path
import platform
import shlex
import sys

import numpy as np
import scipy

from .. import __version__
from ..io_utils import atomic_text, source_tree_hash, write_json
from ..outputs import numeric_text
from .plotting import acf_lag_limit_ps, plot_combined, plot_region
from .types import ACFDiagnosticRun, DecimatedCurve, RegionDiagnostic


def _number(value) -> str:
    return numeric_text(value)


def write_curve_table(path: str | Path, run: ACFDiagnosticRun) -> None:
    """Write the decimated data underlying all ACF diagnostic plots."""
    fields = [
        "region", "target_xi_nm", "label", "xi_nm", "scope", "block",
        "block_start_ns", "block_end_ns", "lag_ps", "normalized_pacf",
        "running_diffusion_cm2_s"]
    with atomic_text(path) as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for region in run.regions:
            representative = region.representative

            def emit(curve: DecimatedCurve, scope: str, block: str,
                     start_ps: float, end_ps: float) -> None:
                for lag, acf, diffusion in zip(
                        curve.lag_ps, curve.normalized_pacf,
                        curve.running_diffusion_cm2_s):
                    writer.writerow({
                        "region": representative.region,
                        "target_xi_nm": _number(representative.target_xi_nm),
                        "label": representative.label,
                        "xi_nm": _number(representative.xi_nm),
                        "scope": scope, "block": block,
                        "block_start_ns": _number(start_ps / 1000.0),
                        "block_end_ns": _number(end_ps / 1000.0),
                        "lag_ps": _number(lag),
                        "normalized_pacf": _number(acf),
                        "running_diffusion_cm2_s": _number(diffusion),
                    })

            emit(region.full_curve, "full", "",
                 region.selected_first_time_ps, region.selected_last_time_ps)
            for block in region.blocks:
                emit(block.curve, "block", str(block.block),
                     block.start_time_ps, block.end_time_ps)


def _summary_rows(run: ACFDiagnosticRun) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for region in run.regions:
        representative = region.representative
        common = {
            "region": representative.region,
            "target_xi_nm": representative.target_xi_nm,
            "label": representative.label,
            "xi_nm": representative.xi_nm,
            "dt_fs": region.dt_fs,
            "stationarity_range_sigma": region.stationarity_range_sigma,
            "stationarity_warning": region.stationarity_warning,
        }
        rows.append({
            **common, "scope": "full", "block": "",
            "start_time_ns": region.selected_first_time_ps / 1000.0,
            "end_time_ns": region.selected_last_time_ps / 1000.0,
            "n_samples": region.n_samples,
            "correlation_last_lag_ps": region.full_curve.lag_ps[-1],
            "cutoff_last_lag_ps": region.full_cutoff_last_lag_ps,
            "cutoff_reached": region.full_cutoff_reached,
            "diffusion_cm2_s": region.full_diffusion_cm2_s,
            "tail_ratio": region.full_tail_ratio,
            "backend": region.backend,
            "algorithm": region.algorithm,
            "estimated_peak_mib": region.full_estimated_peak_mib,
            "fallback_reason": region.fallback_reason,
        })
        for block in region.blocks:
            rows.append({
                **common, "scope": "block", "block": block.block,
                "start_time_ns": block.start_time_ps / 1000.0,
                "end_time_ns": block.end_time_ps / 1000.0,
                "n_samples": block.n_samples,
                "correlation_last_lag_ps": block.curve.lag_ps[-1],
                "cutoff_last_lag_ps": block.cutoff_last_lag_ps,
                "cutoff_reached": block.cutoff_reached,
                "diffusion_cm2_s": block.diffusion_cm2_s,
                "tail_ratio": block.tail_ratio,
                "backend": block.backend,
                "algorithm": block.algorithm,
                "estimated_peak_mib": block.estimated_peak_mib,
                "fallback_reason": block.fallback_reason,
            })
    return rows


def write_summary_table(path: str | Path, run: ACFDiagnosticRun) -> None:
    rows = _summary_rows(run)
    with atomic_text(path) as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), delimiter="\t",
            lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                key: (str(value).lower() if isinstance(value, bool)
                      else "" if value is None
                      else value if isinstance(value, str)
                      else _number(value))
                for key, value in row.items()})


def write_summary_report(path: str | Path, run: ACFDiagnosticRun) -> None:
    with atomic_text(path) as handle:
        handle.write(f"A1 autocorrelation diagnostics {__version__}\n")
        handle.write("correlation\tnormalized restrained-coordinate position ACF\n")
        handle.write(
            "uncertainty_blocks\tnon-overlapping; overlapping rolling windows are "
            "not treated as independent replicates\n")
        handle.write(
            f"full_max_lag_ps\t{run.config.full_max_lag_ps:.17g}\n")
        handle.write(
            f"block_max_lag_ps\t{run.config.block_max_lag_ps:.17g}\n")
        handle.write(f"nblocks\t{run.config.nblocks}\n")
        handle.write(f"pacf_cutoff\t{run.config.pacf_cutoff:.17g}\n")
        handle.write(f"surface_target_source\t{run.surface_target_source}\n")
        if run.pmf_sign_applied is not None:
            handle.write(f"pmf_sign_applied\t{run.pmf_sign_applied}\n")
        for region in run.regions:
            representative = region.representative
            block_values = np.asarray(
                [block.diffusion_cm2_s for block in region.blocks], dtype=float)
            block_sem = (float(np.std(block_values, ddof=1)
                               / np.sqrt(block_values.size))
                         if block_values.size > 1 else float("nan"))
            handle.write(f"\n[{representative.region.upper()}]\n")
            handle.write(f"window\t{representative.label}\n")
            handle.write(f"target_xi_nm\t{representative.target_xi_nm:.8g}\n")
            handle.write(f"selected_xi_nm\t{representative.xi_nm:.8g}\n")
            handle.write(f"samples\t{region.n_samples}\n")
            handle.write(f"dt_fs\t{region.dt_fs:.8g}\n")
            handle.write(
                f"full_cutoff_last_lag_ps\t{region.full_cutoff_last_lag_ps:.8g}\n")
            handle.write(
                f"full_cutoff_reached\t{str(region.full_cutoff_reached).lower()}\n")
            handle.write(
                f"full_diffusion_cm2_s\t{region.full_diffusion_cm2_s:.17g}\n")
            handle.write(f"full_tail_ratio\t{region.full_tail_ratio:.8g}\n")
            handle.write(f"block_diffusion_sem_cm2_s\t{block_sem:.17g}\n")
            handle.write(
                f"stationarity_range_sigma\t{region.stationarity_range_sigma:.8g}\n")
            handle.write(f"backend\t{region.backend}\n")
            handle.write(f"algorithm\t{region.algorithm}\n")
            if region.fallback_reason:
                handle.write(f"fallback_reason\t{region.fallback_reason}\n")
        if run.warnings:
            handle.write("\n[WARNINGS]\n")
            for warning in run.warnings:
                handle.write(f"warning\t{warning}\n")


def _region_metadata(region: RegionDiagnostic) -> dict:
    representative = region.representative
    return {
        "region": representative.region,
        "target_xi_nm": representative.target_xi_nm,
        "label": representative.label,
        "xi_nm": representative.xi_nm,
        "pullx": representative.pullx,
        "dt_fs": region.dt_fs,
        "n_samples": region.n_samples,
        "selected_first_time_ps": region.selected_first_time_ps,
        "selected_last_time_ps": region.selected_last_time_ps,
        "full": {
            "correlation_last_lag_ps": region.full_curve.lag_ps[-1],
            "cutoff_last_lag_ps": region.full_cutoff_last_lag_ps,
            "cutoff_reached": region.full_cutoff_reached,
            "diffusion_cm2_s": region.full_diffusion_cm2_s,
            "tail_ratio": region.full_tail_ratio,
            "lag_truncated_by_series": region.full_lag_truncated_by_series,
            "backend": region.backend,
            "algorithm": region.algorithm,
            "estimated_peak_mib": region.full_estimated_peak_mib,
            "fallback_reason": region.fallback_reason,
        },
        "blocks": [{
            "block": block.block,
            "start_time_ps": block.start_time_ps,
            "end_time_ps": block.end_time_ps,
            "n_samples": block.n_samples,
            "correlation_last_lag_ps": block.curve.lag_ps[-1],
            "cutoff_last_lag_ps": block.cutoff_last_lag_ps,
            "cutoff_reached": block.cutoff_reached,
            "diffusion_cm2_s": block.diffusion_cm2_s,
            "tail_ratio": block.tail_ratio,
            "backend": block.backend,
            "algorithm": block.algorithm,
            "estimated_peak_mib": block.estimated_peak_mib,
            "fallback_reason": block.fallback_reason,
        } for block in region.blocks],
        "stationarity_range_sigma": region.stationarity_range_sigma,
        "stationarity_warning": region.stationarity_warning,
        "backend": region.backend,
        "algorithm": region.algorithm,
        "fallback_reason": region.fallback_reason,
        "estimated_peak_mib": region.estimated_peak_mib,
        "elapsed_seconds": region.elapsed_seconds,
        "samples_per_second": region.samples_per_second,
        "source_metadata": region.source_metadata,
    }


def write_acf_diagnostic_outputs(
        run: ACFDiagnosticRun, requested_argv: list[str],
        log_file: str | None = None) -> dict[str, str]:
    """Write all diagnostics and return their stable path mapping."""
    prefix = str(run.config.output_prefix)
    paths: dict[str, str] = {}
    curve_path = f"{prefix}_acf_curves.tsv"
    write_curve_table(curve_path, run)
    paths["curves"] = curve_path
    table_path = f"{prefix}_acf_summary.tsv"
    write_summary_table(table_path, run)
    paths["summary_tsv"] = table_path
    report_path = f"{prefix}_acf_summary.txt"
    write_summary_report(report_path, run)
    paths["summary_txt"] = report_path

    if run.config.make_plots:
        solvent = next(
            (region for region in run.regions
             if region.representative.region.casefold() == "solvent"), None)
        if solvent is not None:
            maximum_lag_ps = max(
                float(block.curve.lag_ps[-1]) for block in solvent.blocks)
            if run.config.plot_full_series:
                maximum_lag_ps = max(
                    maximum_lag_ps, float(solvent.full_curve.lag_ps[-1]))
            display_lag_ps = acf_lag_limit_ps(
                solvent, maximum_lag_ps, run.config.plot_full_series)
            logging.getLogger("a1").info(
                "solvent ACF display range=0--%.6g ns in combined and "
                "individual figures (calculation lag remains %.6g ns)",
                display_lag_ps / 1000.0, maximum_lag_ps / 1000.0)
        for image_format in run.config.plot_formats:
            combined = f"{prefix}_acf_regions.{image_format}"
            plot_combined(combined, run, image_format)
            paths[f"combined_{image_format}"] = combined
            for region in run.regions:
                name = region.representative.region
                figure = f"{prefix}_acf_{name}.{image_format}"
                plot_region(figure, run, region, image_format)
                paths[f"{name}_{image_format}"] = figure

    metadata_path = f"{prefix}_acf_metadata.json"
    paths["metadata"] = metadata_path
    if log_file:
        paths["log"] = log_file
    package_root = Path(__file__).resolve().parents[1]
    payload = {
        "schema_version": 1,
        "suite_version": __version__,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "command": shlex.join(
            [sys.executable, "-m", "a1_analysis", *requested_argv]),
        "requested_argv": requested_argv,
        "scientific_contract": {
            "correlation": (
                "normalized autocorrelation of the mean-centered restrained "
                "pull coordinate after corrected central-difference alignment"),
            "full_series_role": (
                "long-lag visualization and tail/plateau diagnostic; not an "
                "independent uncertainty replicate"),
            "block_role": (
                "non-overlapping blocks provide approximately independent "
                "replicates for stability and uncertainty assessment"),
            "overlapping_windows": (
                "excluded from uncertainty because shared samples create "
                "correlated pseudo-replicates"),
            "running_diffusion": (
                "variance squared divided by the cumulative PACF trapezoid "
                "integral, converted from Angstrom^2/fs to cm^2/s"),
            "cutoff_integration": (
                "the trapezoid ending at the first sampled normalized ACF "
                "value at or below the requested cutoff is included; every "
                "later lag is excluded; an unreached cutoff integrates to the "
                "lag cap and is explicitly flagged"),
            "figure_scope": (
                "figures show non-overlapping block curves by default; the "
                "long full-series curve is drawn only with --plot-full-series; "
                "the solvent ACF uses the same cutoff-focused lag range as "
                "running D in both the combined overview and individual "
                "figure; core and surface retain the configured block lag"),
            "saved_curves": (
                "losslessly calculated correlations decimated only for table "
                "and plotting size; cutoff indices are always retained"),
        },
        "config": asdict(run.config),
        "resolved": {
            "surface_target_source": run.surface_target_source,
            "pmf_sign_applied": run.pmf_sign_applied,
        },
        "warnings": run.warnings,
        "regions": [_region_metadata(region) for region in run.regions],
        "input_provenance": run.input_provenance,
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
