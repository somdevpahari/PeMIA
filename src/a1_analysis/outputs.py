"""Combined tables, XVG curves, profiles, summaries, raw data, and metadata."""

from __future__ import annotations

import csv
from datetime import datetime, timezone
import os
from pathlib import Path
import platform
import shlex
import sys
from typing import Iterable

import numpy as np
import scipy

from . import __version__
from .crossovers import crossover_points
from .electrostatics import KCAL_PER_VOLT_PER_CHARGE
from .io_utils import atomic_text, safe_label, source_tree_hash, write_json
from .mda_support import versions as mda_versions
from .models import AnalysisConfig, WindowResult
from .statistics import count_valid_blocks, sem_from_block_values


def numeric_text(value: float, digits: int = 17) -> str:
    """Stable numeric TSV text, preserving NaN as an explicit diagnostic."""
    value = float(value)
    return "nan" if not np.isfinite(value) else f"{value:.{digits}g}"


def bulk_reference(values, sems, xis, bulk_min: float):
    """Return bulk mean plus legacy and heterogeneity-aware SEMs.

    The heterogeneity-aware variance is the within-window variance of the mean
    plus any excess between-window variance beyond the average reported
    within-window variance.  Both estimates are exported so regression against
    xi rev6 and publication-grade post-analysis remain distinguishable.
    """
    values = np.asarray(values, dtype=float)
    sems = np.asarray(sems, dtype=float)
    xis = np.asarray(xis, dtype=float)
    mask = xis >= bulk_min
    finite = mask & np.isfinite(values)
    if not np.any(finite):
        raise ValueError(f"no finite window has xi >= bulk-min {bulk_min:g} nm")
    sample = values[finite]
    errors = sems[finite]
    n = sample.size
    mean = float(sample.mean())
    if np.any(~np.isfinite(errors)):
        within_variance = float("nan")
        legacy_sem = float("nan")
    else:
        within_variance = float(np.sum(errors**2) / n**2)
        legacy_sem = float(np.sqrt(within_variance))
    observed_variance = float(np.var(sample, ddof=1)) if n >= 2 else 0.0
    mean_reported_variance = (float(np.mean(errors**2))
                              if np.all(np.isfinite(errors)) else float("nan"))
    excess_variance_of_mean = (
        max(observed_variance - mean_reported_variance, 0.0) / n
        if np.isfinite(mean_reported_variance) else float("nan"))
    robust_sem = float(np.sqrt(within_variance + excess_variance_of_mean))
    return mean, legacy_sem, robust_sem, finite


def electrostatic_columns(results: list[WindowResult], bulk_min: float):
    """Derive explicitly named z-referenced and two bulk-relative quantities."""
    if not results or "uelec_1d_zref_eV" not in results[0].series:
        return {}, {}
    xis = np.asarray([result.xi for result in results])
    u = np.asarray([result.series["uelec_1d_zref_eV"][0] for result in results]) \
        * KCAL_PER_VOLT_PER_CHARGE
    u_sem = np.asarray([result.series["uelec_1d_zref_eV"][1] for result in results]) \
        * KCAL_PER_VOLT_PER_CHARGE
    point = np.asarray([result.series["uelec_point_zref_eV"][0] for result in results]) \
        * KCAL_PER_VOLT_PER_CHARGE
    point_sem = np.asarray([result.series["uelec_point_zref_eV"][1] for result in results]) \
        * KCAL_PER_VOLT_PER_CHARGE
    u_bulk, u_bulk_legacy, u_bulk_robust, mask = bulk_reference(
        u, u_sem, xis, bulk_min)
    p_bulk, p_bulk_legacy, p_bulk_robust, _ = bulk_reference(
        point, point_sem, xis, bulk_min)
    columns = {
        "U_elec_1D_zref_kcal_mean": u,
        "U_elec_1D_zref_kcal_sem": u_sem,
        "U_point_zref_kcal_mean": point,
        "U_point_zref_kcal_sem": point_sem,
        "U_elec_1D_bulkrel_legacy_kcal_mean": u - u_bulk,
        "U_elec_1D_bulkrel_legacy_kcal_sem": np.sqrt(u_sem**2 + u_bulk_legacy**2),
        "U_point_bulkrel_legacy_kcal_mean": point - p_bulk,
        "U_point_bulkrel_legacy_kcal_sem": np.sqrt(point_sem**2 + p_bulk_legacy**2),
        "U_elec_1D_bulkrel_robust_kcal_mean": u - u_bulk,
        "U_elec_1D_bulkrel_robust_kcal_sem": np.sqrt(u_sem**2 + u_bulk_robust**2),
        "U_point_bulkrel_robust_kcal_mean": point - p_bulk,
        "U_point_bulkrel_robust_kcal_sem": np.sqrt(point_sem**2 + p_bulk_robust**2),
    }
    metadata = {
        "bulk_window_count": int(np.count_nonzero(mask)),
        "U_elec_1D_bulk_kcal": u_bulk,
        "U_elec_1D_bulk_sem_legacy_kcal": u_bulk_legacy,
        "U_elec_1D_bulk_sem_robust_kcal": u_bulk_robust,
        "U_point_bulk_kcal": p_bulk,
        "U_point_bulk_sem_legacy_kcal": p_bulk_legacy,
        "U_point_bulk_sem_robust_kcal": p_bulk_robust,
    }
    return columns, metadata


def write_xvg(path: str | Path, title: str, yaxis: str, xis,
              columns: Iterable[tuple[str, np.ndarray, np.ndarray]],
              notes: Iterable[str] = ()) -> None:
    """Write Grace multi-set xydy data with one dataset per metric."""
    columns = list(columns)
    with atomic_text(path) as handle:
        handle.write(f'@ title "{title}"\n')
        handle.write('@ xaxis label "measured xi (nm)"\n')
        handle.write(f'@ yaxis label "{yaxis}"\n')
        handle.write('@ type xydy\n')
        for note in notes:
            handle.write(f"# {note}\n")
        for index, (name, _, _) in enumerate(columns):
            handle.write(f'@ s{index} legend "{name}"\n')
        for name, means, sems in columns:
            handle.write(f"# series: {name}\n")
            for x, mean, sem in zip(xis, means, sems):
                handle.write(
                    f"{numeric_text(x)}\t{numeric_text(mean)}\t{numeric_text(sem)}\n")
            handle.write("&\n")


def _series_columns(results: list[WindowResult], predicate):
    keys = sorted({key for result in results for key in result.series if predicate(key)})
    columns = []
    for key in keys:
        means = np.asarray([result.series.get(key, (np.nan, np.nan))[0]
                            for result in results])
        sems = np.asarray([result.series.get(key, (np.nan, np.nan))[1]
                           for result in results])
        columns.append((key, means, sems))
    return columns


def write_window_table(path: str | Path, results: list[WindowResult],
                       derived: dict[str, np.ndarray]) -> None:
    """Lossless numeric master table with stable mean/SEM pair columns."""
    series_keys = sorted({key for result in results for key in result.series})
    diagnostic_keys = sorted({key for result in results
                              for key, value in result.diagnostics.items()
                              if isinstance(value, (int, float, np.number, bool))})
    derived_keys = list(derived)
    header = ["label", "topology", "trajectory", "pullx", "xi_measured_nm",
              "xi_sem_nm", "nframes", "nsamples", "elapsed_s",
              "frames_per_s", "samples_per_s"]
    for key in series_keys:
        header.extend((f"{key}_mean", f"{key}_sem"))
    header.extend(derived_keys)
    header.extend(diagnostic_keys)
    with atomic_text(path) as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for index, result in enumerate(results):
            row = [result.label, result.topology or "", result.trajectory or "",
                   result.pullx or "",
                   numeric_text(result.xi), numeric_text(result.xi_sem),
                   result.nframes, result.nsamples,
                   numeric_text(result.elapsed_seconds),
                   numeric_text(result.frames_per_second),
                   numeric_text(result.samples_per_second)]
            for key in series_keys:
                mean, sem = result.series.get(key, (np.nan, np.nan))
                row.extend((numeric_text(mean), numeric_text(sem)))
            row.extend(numeric_text(derived[key][index]) for key in derived_keys)
            for key in diagnostic_keys:
                value = result.diagnostics.get(key, np.nan)
                row.append(str(value).lower() if isinstance(value, bool)
                           else numeric_text(value))
            writer.writerow(row)


def _mean_sem_cell(mean: float, sem: float, decimals: int) -> str:
    if not np.isfinite(mean):
        return "NA"
    if not np.isfinite(sem):
        return f"{mean:.{decimals}f} +/- NA"
    return f"{mean:.{decimals}f} +/- {sem:.{decimals}f}"


def write_word_table(path: str | Path, results: list[WindowResult],
                     derived: dict[str, np.ndarray], decimals: int) -> None:
    """Presentation-ready tab table with explicit ``mean +/- SEM`` cells."""
    series_keys = sorted({key for result in results for key in result.series})
    derived_pairs = []
    for key in derived:
        if not key.endswith("_mean"):
            continue
        stem = key[:-5]
        sem_key = stem + "_sem"
        if sem_key in derived:
            derived_pairs.append((stem, key, sem_key))
    header = ["label", "xi_measured_nm"] + series_keys + [
        stem for stem, _, _ in derived_pairs]
    with atomic_text(path) as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for index, result in enumerate(results):
            row = [result.label, f"{result.xi:.{decimals}f}"]
            for key in series_keys:
                row.append(_mean_sem_cell(
                    *result.series.get(key, (np.nan, np.nan)), decimals))
            for _, mean_key, sem_key in derived_pairs:
                row.append(_mean_sem_cell(
                    derived[mean_key][index], derived[sem_key][index], decimals))
            writer.writerow(row)


def write_profile(path: str | Path, results: list[WindowResult],
                  axis_key: str, value_key: str, description: str) -> None:
    """Write xi-by-z profile blocks separated by blank lines."""
    with atomic_text(path) as handle:
        handle.write(f"# {description}\n# columns: z_nm value\n")
        for result in results:
            if axis_key not in result.profiles or value_key not in result.profiles:
                continue
            handle.write(f"# window {result.label} xi_measured_nm {result.xi:+.8f}\n")
            for z, value in zip(result.profiles[axis_key], result.profiles[value_key]):
                handle.write(f"{numeric_text(z)}\t{numeric_text(value)}\n")
            handle.write("\n")


def write_raw_arrays(prefix: str, results: list[WindowResult]) -> list[str]:
    """Write compressed, lossless per-window arrays when explicitly requested."""
    directory = Path(f"{prefix}_raw")
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    for result in results:
        if not result.raw:
            continue
        path = directory / f"{safe_label(result.label)}.npz"
        temporary = path.with_name(path.name + f".tmp.{os.getpid()}.npz")
        np.savez_compressed(temporary, **result.raw)
        temporary.replace(path)
        paths.append(str(path))
    return paths


def write_diffusion_blocks(path: str | Path,
                           results: list[WindowResult]) -> bool:
    """Write one auditable row per time block and estimator status."""
    fields = [
        "label", "xi_nm", "block", "start_index", "stop_index_exclusive",
        "start_time_ps", "end_time_ps", "n_samples", "pacf_status",
        "pacf_error", "pacf_D_cm2_s", "pacf_integral_A2_fs",
        "pacf_cutoff_last_lag_ps", "acf_tail_ratio", "vacf_status",
        "vacf_error", "vacf_D_cm2_s", "vacf_intercept_A2_fs", "vacf_slope",
        "vacf_r2", "vacf_legacy_r2", "vacf_curvature_min",
        "vacf_roots_fs_inv", "vacf_fit_range_fs_inv", "vacf_tail_ratio",
        "correlation_backend", "correlation_algorithm", "correlation_nfft",
        "correlation_peak_mib", "correlation_last_lag_ps",
        "correlation_lag_truncated_by_block", "correlation_fallback_reason"]
    rows = []
    for result in results:
        for block in result.diagnostics.get("diffusion", {}).get("blocks", []):
            row = {name: block.get(name, "") for name in fields}
            row["label"], row["xi_nm"] = result.label, numeric_text(result.xi)
            for name in fields:
                value = row[name]
                if isinstance(value, (tuple, list, np.ndarray)):
                    row[name] = ",".join(numeric_text(item) for item in value)
                elif isinstance(value, (float, np.floating)):
                    row[name] = numeric_text(value)
            rows.append(row)
    if not rows:
        return False
    with atomic_text(path) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return True


def write_diffusion_curves(prefix: str,
                           results: list[WindowResult]) -> list[str]:
    """Write requested full-series correlation and D(s) curves as physical axes."""
    directory = Path(f"{prefix}_diffusion_curves")
    paths: list[str] = []
    for result in results:
        lag = result.raw.get("diffusion_lag_ps")
        acf = result.raw.get("diffusion_acf_A2")
        vacf = result.raw.get("diffusion_vacf_A2_fs2")
        if lag is not None and (acf is not None or vacf is not None):
            directory.mkdir(parents=True, exist_ok=True)
            path = directory / f"{safe_label(result.label)}_correlation.tsv"
            with atomic_text(path) as handle:
                handle.write("lag_ps\tacf_A2\tvacf_A2_fs2\n")
                for index, value in enumerate(lag):
                    handle.write(
                        f"{numeric_text(value)}\t"
                        f"{numeric_text(acf[index]) if acf is not None else 'nan'}\t"
                        f"{numeric_text(vacf[index]) if vacf is not None else 'nan'}\n")
            paths.append(str(path))
        s_values = result.raw.get("diffusion_ds_s_fs_inv")
        ds_values = result.raw.get("diffusion_ds_A2_fs")
        if s_values is not None and ds_values is not None and s_values.size:
            directory.mkdir(parents=True, exist_ok=True)
            path = directory / f"{safe_label(result.label)}_ds.tsv"
            with atomic_text(path) as handle:
                handle.write("s_fs_inv\tD_A2_fs\n")
                for s_value, ds_value in zip(s_values, ds_values):
                    handle.write(f"{numeric_text(s_value)}\t{numeric_text(ds_value)}\n")
            paths.append(str(path))
    return paths


def _central_electrostatic_diagnostics(results: list[WindowResult], bulk_min: float):
    if not results or "uelec_1d_eV" not in results[0].blocks:
        return {}
    xis = np.asarray([result.xi for result in results])
    mask = xis >= bulk_min
    central_index = int(np.argmin(np.abs(xis)))
    shapes = {result.blocks["uelec_1d_eV"].shape for result in results}
    if len(shapes) != 1 or not np.any(mask):
        return {}
    u = np.asarray([result.blocks["uelec_1d_eV"] for result in results]) \
        * KCAL_PER_VOLT_PER_CHARGE
    point = np.asarray([result.blocks["uelec_point_eV"] for result in results]) \
        * KCAL_PER_VOLT_PER_CHARGE
    u_rel = u[central_index] - u[mask].mean(axis=0)
    point_rel = point[central_index] - point[mask].mean(axis=0)
    u_full = (
        results[central_index].series["uelec_1d_zref_eV"][0]
        - np.mean([result.series["uelec_1d_zref_eV"][0]
                   for result, is_bulk in zip(results, mask) if is_bulk])) \
        * KCAL_PER_VOLT_PER_CHARGE
    point_full = (
        results[central_index].series["uelec_point_zref_eV"][0]
        - np.mean([result.series["uelec_point_zref_eV"][0]
                   for result, is_bulk in zip(results, mask) if is_bulk])) \
        * KCAL_PER_VOLT_PER_CHARGE
    difference = u_rel - point_rel
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(np.abs(point_rel) > 1e-12, u_rel / point_rel, np.nan)
    nblocks = ratio.size
    point_mean = float(point_full)
    point_sem = sem_from_block_values(point_rel)
    denominator_resolved = bool(
        np.isfinite(point_sem) and point_sem >= 0
        and abs(point_mean) > point_sem)
    return {
        "central_label": results[central_index].label,
        "central_xi_nm": float(xis[central_index]),
        "U_minus_U_point_mean_kcal": float(u_full - point_full),
        "U_minus_U_point_sem_kcal": sem_from_block_values(
            difference, min_valid=nblocks),
        "coupling_efficiency": (float(u_full / point_full)
                                if abs(point_full) > 1e-12 else float("nan")),
        "coupling_efficiency_sem": sem_from_block_values(ratio, min_valid=nblocks),
        "coupling_efficiency_valid_blocks": count_valid_blocks(ratio),
        "coupling_denominator_mean_kcal": point_mean,
        "coupling_denominator_sem_kcal": point_sem,
        "coupling_denominator_resolved_1sem": denominator_resolved,
    }


def write_outputs(prefix: str, results: list[WindowResult],
                  config: AnalysisConfig, selected_analyses: tuple[str, ...],
                  requested_argv: list[str], failures: list[dict[str, str]],
                  proximal_windows_checked: int) -> dict[str, str]:
    """Write all requested outputs after every successful result is available."""
    results = sorted(results, key=lambda result: result.xi)
    xis = np.asarray([result.xi for result in results])
    paths: dict[str, str] = {}
    derived, electro_metadata = electrostatic_columns(results, config.bulk_min)
    paths["windows"] = f"{prefix}_windows.tsv"
    write_window_table(paths["windows"], results, derived)
    paths["word_table"] = f"{prefix}_word_table.tsv"
    write_word_table(
        paths["word_table"], results, derived, config.table_decimals)

    groups = [
        ("desolvation", lambda key: key.startswith("desolv_") or key.startswith("deform_"),
         "Desolvation and membrane deformation", "count / nm"),
        ("hbond", lambda key: key.startswith("hb_"),
         "Peptide hydrogen bonds", "count"),
        ("coordination", lambda key: key.startswith("coord_"),
         "Cationic side-chain phosphate coordination", "occupancy / count"),
        ("ion_density", lambda key: key.startswith("ion_interfacial_") and "density" in key,
         "Interfacial ion surface density", "density (nm^-2)"),
        ("ion_ratio", lambda key: key.startswith("ion_interfacial_") and "over_far" in key,
         "Interfacial ion near/far ratio", "dimensionless"),
        ("demix", lambda key: key.startswith("demix_"),
         "Lipid mole-fraction enrichment", "dimensionless"),
        ("conformation", lambda key: key == "alpha_basin",
         "Backbone alpha-basin occupancy", "fraction"),
        ("diffusion_cm2_s", lambda key: key.startswith("diffusion_")
         and key.endswith("_cm2_s"),
         "Restrained diffusion estimates", "cm^2 s^-1"),
        ("diffusion_nm2_ns", lambda key: key.startswith("diffusion_")
         and key.endswith("_nm2_ns"),
         "Restrained diffusion estimates", "nm^2 ns^-1"),
    ]
    for suffix, predicate, title, yaxis in groups:
        columns = _series_columns(results, predicate)
        if columns:
            paths[suffix] = f"{prefix}_{suffix}.xvg"
            notes = []
            if suffix == "ion_ratio":
                notes.append("interfacial slab observable; not peptide-centered chloride release")
            if suffix == "demix":
                notes.append("ratio of averaged mole fractions with strict block validity")
            write_xvg(paths[suffix], title, yaxis, xis, columns, notes)
    if derived:
        paths["electrostatics"] = f"{prefix}_electrostatics.xvg"
        write_xvg(
            paths["electrostatics"], "Mean-field electrostatic coupling",
            "kcal mol^-1", xis,
            [("U_elec_1D robust bulk-relative",
              derived["U_elec_1D_bulkrel_robust_kcal_mean"],
              derived["U_elec_1D_bulkrel_robust_kcal_sem"]),
             ("U_point robust bulk-relative",
              derived["U_point_bulkrel_robust_kcal_mean"],
              derived["U_point_bulkrel_robust_kcal_sem"])],
            notes=["U_elec_1D is a mean-field coupling, not a PMF component",
                   "window table also retains z-referenced and rev6-compatible legacy SEMs"])

    profile_specs = [
        ("desolvation_fixed_profile", "desolvation_z_nm",
         "desolvation_fixed_density_nm3", "fixed-cylinder water density (nm^-3)"),
        ("desolvation_adaptive_profile", "desolvation_z_nm",
         "desolvation_adaptive_count_per_bin", "adaptive water count per bin"),
        ("desolvation_local_profile", "desolvation_z_nm",
         "desolvation_local_density_nm3", "local-midplane water density (nm^-3)"),
        ("rho_env", "electrostatics_z_nm", "rho_env_e_nm3",
         "environment charge density (e nm^-3)"),
        ("psi_env_raw", "electrostatics_z_nm", "psi_env_raw_V",
         "raw environment potential (V)"),
        ("psi_env_sym", "electrostatics_z_nm", "psi_env_sym_V",
         "symmetrized environment potential (V)"),
    ]
    for suffix, axis, value, description in profile_specs:
        if any(value in result.profiles for result in results):
            paths[suffix] = f"{prefix}_{suffix}.dat"
            write_profile(paths[suffix], results, axis, value, description)

    crossings = []
    if results and all("hb_water_minus_phosphate" in result.series for result in results):
        difference = np.asarray([
            result.series["hb_water_minus_phosphate"][0] for result in results])
        errors = np.asarray([
            result.series["hb_water_minus_phosphate"][1] for result in results])
        crossings = crossover_points(
            xis, difference, errors, config.crossover_lo, config.crossover_hi,
            config.crossover_nsigma)
    central_diagnostics = _central_electrostatic_diagnostics(
        results, config.bulk_min)
    paths["summary"] = f"{prefix}_summary.txt"
    with atomic_text(paths["summary"]) as handle:
        handle.write(f"A1 analysis suite {__version__}\n")
        handle.write(f"windows_successful\t{len(results)}\n")
        handle.write(f"windows_failed\t{len(failures)}\n")
        handle.write(f"frames_total\t{sum(result.nframes for result in results)}\n")
        handle.write(f"samples_total\t{sum(result.nsamples for result in results)}\n")
        handle.write(
            f"diffusion_partial_windows\t{sum(bool(result.diagnostics.get('diffusion_partial')) for result in results)}\n")
        handle.write(
            f"diffusion_failed_windows\t{sum(result.diagnostics.get('diffusion_status') == 'failed' for result in results)}\n")
        handle.write(f"proximal_windows_checked\t{proximal_windows_checked}\n")
        for key, value in electro_metadata.items():
            handle.write(f"{key}\t{numeric_text(value)}\n")
        for key, value in central_diagnostics.items():
            handle.write(f"{key}\t{value if isinstance(value, (str, bool)) else numeric_text(value)}\n")
        if crossings:
            for crossing, sem in crossings:
                handle.write(
                    f"water_phosphate_crossover_nm\t{crossing:+.6f}\t{sem:.6f}\n")
            if len(crossings) > 1:
                handle.write("warning_multiple_hbond_crossovers\ttrue\n")
        else:
            handle.write("water_phosphate_crossover_resolved\tfalse\n")

    if failures:
        paths["failures"] = f"{prefix}_failures.tsv"
        with atomic_text(paths["failures"]) as handle:
            writer = csv.DictWriter(
                handle, fieldnames=["label", "error"], delimiter="\t",
                lineterminator="\n")
            writer.writeheader()
            writer.writerows(failures)
    if any(result.diagnostics.get("diffusion") for result in results):
        block_path = f"{prefix}_diffusion_blocks.tsv"
        if write_diffusion_blocks(block_path, results):
            paths["diffusion_blocks"] = block_path
    raw_paths = (write_raw_arrays(prefix, results)
                 if config.per_window or config.save_correlation_curves
                 or config.save_ds_curves else [])
    curve_paths = (write_diffusion_curves(prefix, results)
                   if config.save_correlation_curves or config.save_ds_curves else [])

    paths["metadata"] = f"{prefix}_metadata.json"
    if config.log_file:
        paths["log"] = config.log_file
    package_root = Path(__file__).resolve().parent
    metadata = {
        "schema_version": 2,
        "suite_version": __version__,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "command": shlex.join([sys.executable, "-m", "a1_analysis", *requested_argv]),
        "requested_argv": requested_argv,
        "resolved_analyses": list(selected_analyses),
        "config": config.to_dict(),
        "coordinate_convention": {
            "xi_measured_nm": "z(COM_peptide)-z(COM_membrane); positive toward bulk",
            "diffusion_only_xi_nm": "mean selected pull-coordinate column in native nm",
            "pmf_import_rule": "xi_measured = -xi_PMF",
        },
        "parallelism": {
            "workers": config.workers,
            "start_method": config.start_method,
            "unit": "independent umbrella windows",
            "universe_policy": "fresh MDAnalysis Universe inside each process",
        },
        "dependencies": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "cupy": (getattr(sys.modules.get("cupy"), "__version__", None)
                     if "cupy" in sys.modules else None),
            **mda_versions(),
        },
        "source_tree_sha256": source_tree_hash(package_root),
        "electrostatic_bulk_reference": electro_metadata,
        "central_electrostatic_diagnostics": central_diagnostics,
        "hbond_crossovers_nm": crossings,
        "windows": [{
            "label": result.label, "topology": result.topology,
            "trajectory": result.trajectory, "pullx": result.pullx,
            "xi_measured_nm": result.xi,
            "xi_sem_nm": result.xi_sem, "nframes": result.nframes,
            "nsamples": result.nsamples,
            "elapsed_seconds": result.elapsed_seconds,
            "frames_per_second": result.frames_per_second,
            "samples_per_second": result.samples_per_second,
            "diagnostics": result.diagnostics,
        } for result in results],
        "failures": failures,
        "outputs": {**paths, "raw": raw_paths, "diffusion_curves": curve_paths},
    }
    write_json(paths["metadata"], metadata)
    return paths
