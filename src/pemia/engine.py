"""One-Universe, one-frame-pass execution engine for a single window."""

from __future__ import annotations

import logging
import math
import time

import numpy as np

from .geometry import (guarded_reaction_coordinate, validate_lateral_radii,
                       validate_orthorhombic_box)
from .mda_support import require_mdanalysis
from .models import AnalysisConfig, WindowResult, WindowSpec
from .plugins import build_plugins
from .plugins.base import FrameContext, WindowResources
from .progress import ProgressEvent
from .registry import split_analysis_stages
from .selections import report_peptide, require_group
from .statistics import summarize_series
from .timeseries import analyze_diffusion_series, inspect_series, read_series
from .windows import frame_slice_indices


def _merge_unique(target: dict, source: dict, kind: str, plugin: str) -> None:
    overlap = set(target) & set(source)
    if overlap:
        raise RuntimeError(
            f"plugin {plugin} attempted to overwrite {kind}: {sorted(overlap)}")
    target.update(source)


def _estimated_dense_selection(preview: dict, begin_ns: float | None,
                               end_ns: float | None) -> int:
    """Estimate selected rows for the input-phase progress denominator."""
    first = float(preview["first_time_ps"])
    last = float(preview["last_time_ps"])
    step = float(preview["inferred_dt_fs"]) / 1000.0
    begin = first if begin_ns is None else begin_ns * 1000.0
    end = last if end_ns is None else end_ns * 1000.0
    lo = max(first, begin)
    hi = min(last, end)
    return max(0, int(math.floor((hi - lo) / step + 1.0e-8)) + 1)


def _active_lateral_radii(config: AnalysisConfig,
                           selected_analyses: frozenset[str]) -> dict[str, float]:
    """Return only radii consumed by the selected feature set."""
    radii: dict[str, float] = {}
    if "desolvation" in selected_analyses:
        radii.update({
            "--radius": config.cylinder_radius,
            "--adaptive-radius": config.adaptive_radius,
        })
    if selected_analyses & {"ions", "demixing"}:
        radii.update({
            "--near-radius": config.near_radius,
            "--far-radius": config.far_radius,
        })
    return radii


def _frame_context(resources: WindowResources, ordinal: int,
                   frame_index: int) -> FrameContext:
    universe = resources.universe
    universe.trajectory[int(frame_index)]
    box = np.asarray(universe.dimensions, dtype=float).copy()
    validate_orthorhombic_box(box, resources.window.label)
    lx, ly, lz = map(float, box[:3])
    lateral_half_box_nm = validate_lateral_radii(
        lx, ly,
        _active_lateral_radii(resources.config, resources.selected_analyses),
        resources.window.label, int(frame_index))
    peptide_positions = resources.peptide.unwrap(
        compound="fragments", inplace=False)
    peptide_com = np.average(
        peptide_positions, axis=0, weights=resources.peptide.masses)
    membrane_z = float(resources.membrane.center_of_mass()[2])
    xi = guarded_reaction_coordinate(
        peptide_com[2] - membrane_z, lz,
        resources.config.xi_box_margin, resources.window.label)
    return FrameContext(
        ordinal=ordinal, frame_index=int(frame_index),
        time_ns=float(universe.trajectory.ts.time) / 1000.0, box=box,
        lx=lx, ly=ly, lz=lz, area_nm2=lx * ly / 100.0,
        lateral_half_box_nm=lateral_half_box_nm,
        peptide_positions=peptide_positions, peptide_com=peptide_com,
        membrane_z=membrane_z, xi_nm=xi)


def _analyze_trajectory_window(window: WindowSpec, config: AnalysisConfig,
                               selected_analyses: tuple[str, ...], progress_sink=None,
                               verbose: bool = False,
                               mark_done: bool = True) -> WindowResult:
    """Run only the sparse MDAnalysis trajectory stage."""
    if not window.has_trajectory:
        raise RuntimeError(f"[{window.label}] trajectory analyses require topology and trajectory")
    mda = require_mdanalysis()
    started = time.monotonic()
    universe = mda.Universe(window.topology, window.trajectory)
    universe.trajectory[0]
    validate_orthorhombic_box(universe.dimensions, window.label)
    peptide = require_group(
        universe.select_atoms(config.peptide), "peptide", window.label)
    membrane = require_group(
        universe.select_atoms(config.membrane), "membrane", window.label)
    logger = logging.getLogger("pemia")
    peptide_summary = report_peptide(
        peptide, universe, window.label, logger, verbose=verbose,
        log_warnings=verbose)
    indices = frame_slice_indices(
        universe.trajectory, config.begin_ns, config.end_ns, config.stride)
    if indices.size < config.nblocks:
        raise RuntimeError(
            f"[{window.label}] {indices.size} analyzed frames is fewer than "
            f"nblocks={config.nblocks}")
    if progress_sink is not None:
        progress_sink.put(ProgressEvent(window.label, 0, int(indices.size),
                                        phase="trajectory", unit="frames"))
    resources = WindowResources(
        universe=universe, config=config, window=window, peptide=peptide,
        membrane=membrane, frame_indices=indices,
        selected_analyses=frozenset(selected_analyses))
    plugins = build_plugins(selected_analyses)
    for plugin in plugins:
        plugin.prepare(resources)

    xi = np.zeros(indices.size, dtype=float)
    times_ns = np.zeros(indices.size, dtype=float)
    minimum_box_nm = np.full(3, np.inf, dtype=float)
    minimum_lateral_half_box_nm = np.inf
    last_progress = 0.0
    for ordinal, frame_index in enumerate(indices):
        frame = _frame_context(resources, ordinal, int(frame_index))
        xi[ordinal] = frame.xi_nm
        times_ns[ordinal] = frame.time_ns
        minimum_box_nm = np.minimum(minimum_box_nm, frame.box[:3] / 10.0)
        minimum_lateral_half_box_nm = min(
            minimum_lateral_half_box_nm, frame.lateral_half_box_nm)
        for plugin in plugins:
            plugin.sample(frame)
        now = time.monotonic()
        if progress_sink is not None and (
                now - last_progress >= config.progress_interval
                or ordinal + 1 == indices.size):
            progress_sink.put(ProgressEvent(
                window.label, ordinal + 1, int(indices.size),
                done=(mark_done and ordinal + 1 == indices.size),
                phase="trajectory", unit="frames"))
            last_progress = now

    series: dict[str, tuple[float, float]] = {}
    profiles, blocks, diagnostics, raw = {}, {}, {}, {}
    for plugin in plugins:
        output = plugin.finalize()
        _merge_unique(series, output.series, "series", plugin.name)
        _merge_unique(profiles, output.profiles, "profiles", plugin.name)
        _merge_unique(blocks, output.blocks, "blocks", plugin.name)
        _merge_unique(diagnostics, output.diagnostics, "diagnostics", plugin.name)
        _merge_unique(raw, output.raw, "raw arrays", plugin.name)
    diagnostics["peptide"] = peptide_summary
    diagnostics["selection_atom_counts"] = {
        key: int(group.n_atoms) for key, group in sorted(resources.cache.items())
        if hasattr(group, "n_atoms")}
    diagnostics["first_frame_index"] = int(indices[0])
    diagnostics["last_frame_index"] = int(indices[-1])
    diagnostics["first_time_ns"] = float(times_ns[0])
    diagnostics["last_time_ns"] = float(times_ns[-1])
    diagnostics["minimum_box_lengths_nm"] = minimum_box_nm.tolist()
    diagnostics["minimum_lateral_half_box_nm"] = float(
        minimum_lateral_half_box_nm)
    diagnostics["configured_lateral_radii_nm"] = _active_lateral_radii(
        config, resources.selected_analyses)
    if config.per_window:
        raw["frame_index"] = indices.copy()
        raw["time_ns"] = times_ns
        raw["xi_nm"] = xi
    elapsed = time.monotonic() - started
    return WindowResult(
        label=window.label, topology=window.topology,
        trajectory=window.trajectory, xi=float(xi.mean()),
        xi_sem=summarize_series(xi, config.nblocks)[1],
        nframes=int(indices.size), elapsed_seconds=elapsed,
        series=series, profiles=profiles, blocks=blocks,
        diagnostics=diagnostics, raw=raw, pullx=window.pullx)


def analyze_window(window: WindowSpec, config: AnalysisConfig,
                   selected_analyses: tuple[str, ...], progress_sink=None,
                   verbose: bool = False) -> WindowResult:
    """Run sparse trajectory and/or dense pullx stages in one window worker."""
    started = time.monotonic()
    trajectory_selected, diffusion_selected = split_analysis_stages(selected_analyses)
    result = (_analyze_trajectory_window(
        window, config, trajectory_selected, progress_sink, verbose,
        mark_done=not diffusion_selected) if trajectory_selected else None)
    if diffusion_selected:
        if not window.has_pullx:
            raise RuntimeError(
                f"[{window.label}] diffusion analyses require a pull-coordinate XVG file")
        preview = inspect_series(
            window.pullx, series_format=config.series_format,
            column=config.pull_column, dt_fs=config.sample_dt_fs,
            coordinate_scale_to_nm=config.coordinate_scale_to_nm,
            time_origin_ps=config.series_time_origin_ps,
            strict=config.strict_series)
        if progress_sink is not None:
            progress_sink.put(ProgressEvent(
                window.label, 0, _estimated_dense_selection(
                    preview, config.begin_ns, config.end_ns),
                phase="diffusion-input", unit="samples"))
        dense = read_series(
            window.pullx, series_format=config.series_format,
            column=config.pull_column,
            begin_ps=None if config.begin_ns is None else config.begin_ns * 1000.0,
            end_ps=None if config.end_ns is None else config.end_ns * 1000.0,
            dt_fs=config.sample_dt_fs,
            coordinate_scale_to_nm=config.coordinate_scale_to_nm,
            time_origin_ps=config.series_time_origin_ps,
            dt_relative_tolerance=config.dt_relative_tolerance,
            strict=config.strict_series,
            max_coordinate_jump_nm=config.max_coordinate_jump_nm,
            stationarity_segments=config.stationarity_segments,
            memory_limit_mib=config.memory_limit_mib)
        if progress_sink is not None:
            progress_sink.put(ProgressEvent(
                window.label, dense.values_nm.size, dense.values_nm.size,
                phase="diffusion-input", unit="samples"))

        def dense_progress(phase: str, completed: int, total: int, unit: str) -> None:
            if progress_sink is not None:
                progress_sink.put(ProgressEvent(
                    window.label, completed, total, phase=phase, unit=unit))

        diffusion = analyze_diffusion_series(
            dense, diffusion_selected, config, dense_progress)
        if result is None:
            result = WindowResult(
                label=window.label, topology=window.topology,
                trajectory=window.trajectory, xi=diffusion.coordinate_mean_nm,
                xi_sem=diffusion.coordinate_sem_nm, nframes=0,
                elapsed_seconds=0.0, pullx=window.pullx,
                nsamples=diffusion.nsamples)
        else:
            result.diagnostics["pull_coordinate_mean_nm"] = diffusion.coordinate_mean_nm
            result.diagnostics["pull_coordinate_sem_nm"] = diffusion.coordinate_sem_nm
            result.diagnostics["trajectory_minus_pull_coordinate_nm"] = (
                result.xi - diffusion.coordinate_mean_nm)
            result.pullx = window.pullx
            result.nsamples = diffusion.nsamples
        _merge_unique(result.series, diffusion.series, "series", "diffusion")
        _merge_unique(result.blocks, diffusion.blocks, "blocks", "diffusion")
        _merge_unique(result.diagnostics, diffusion.diagnostics,
                      "diagnostics", "diffusion")
        _merge_unique(result.raw, diffusion.raw, "raw arrays", "diffusion")
        if progress_sink is not None:
            progress_sink.put(ProgressEvent(
                window.label, diffusion.nsamples, diffusion.nsamples, done=True,
                phase="diffusion", unit="samples"))
    if result is None:
        raise RuntimeError(f"[{window.label}] no executable analysis stage was selected")
    result.elapsed_seconds = time.monotonic() - started
    return result


def _inspect_trajectory_window(window: WindowSpec, config: AnalysisConfig,
                               selected_analyses: tuple[str, ...]) -> dict[str, object]:
    """Load and sample one trajectory frame without aggregation."""
    if not window.has_trajectory:
        raise RuntimeError(f"[{window.label}] trajectory inspection needs topology and trajectory")
    mda = require_mdanalysis()
    universe = mda.Universe(window.topology, window.trajectory)
    universe.trajectory[0]
    peptide = require_group(universe.select_atoms(config.peptide), "peptide", window.label)
    membrane = require_group(universe.select_atoms(config.membrane), "membrane", window.label)
    peptide_summary = report_peptide(
        peptide, universe, window.label, logging.getLogger("pemia"), verbose=True)
    indices = frame_slice_indices(
        universe.trajectory, config.begin_ns, config.end_ns, config.stride)
    if indices.size < config.nblocks:
        raise RuntimeError(
            f"[{window.label}] {indices.size} analyzed frames is fewer than "
            f"nblocks={config.nblocks}")
    resources = WindowResources(
        universe=universe, config=config, window=window, peptide=peptide,
        membrane=membrane, frame_indices=indices,
        selected_analyses=frozenset(selected_analyses))
    plugins = build_plugins(selected_analyses)
    for plugin in plugins:
        plugin.prepare(resources)
    frame = _frame_context(resources, 0, int(indices[0]))
    for plugin in plugins:
        plugin.sample(frame)
    plugin_inspection = {
        plugin.name: plugin.inspection() for plugin in plugins
    }
    inspection_issues = [
        f"{name}: {issue}"
        for name, details in plugin_inspection.items()
        for issue in details.get("issues", [])
    ]
    return {
        "label": window.label,
        "topology": window.topology,
        "trajectory": window.trajectory,
        "selected_analyses": list(selected_analyses),
        "plugins": [plugin.name for plugin in plugins],
        "plugin_inspection": plugin_inspection,
        "ready": not inspection_issues,
        "issues": inspection_issues,
        "analyzed_frames": int(indices.size),
        "first_frame_index": int(indices[0]),
        "first_frame_time_ns": frame.time_ns,
        "first_frame_xi_nm": frame.xi_nm,
        "first_frame_box_lengths_nm": (frame.box[:3] / 10.0).tolist(),
        "first_frame_lateral_radius_limit_nm": frame.lateral_half_box_nm,
        "configured_lateral_radii_nm": _active_lateral_radii(
            config, resources.selected_analyses),
        "peptide_atoms": int(peptide.n_atoms),
        "peptide_residues": int(peptide.n_residues),
        "peptide": peptide_summary,
        "membrane_atoms": int(membrane.n_atoms),
        "selection_atom_counts": {
            key: int(group.n_atoms) for key, group in sorted(resources.cache.items())
            if hasattr(group, "n_atoms")},
    }


def inspect_window(window: WindowSpec, config: AnalysisConfig,
                   selected_analyses: tuple[str, ...]) -> dict[str, object]:
    """Dry-run both input stages without computing full correlations."""
    trajectory_selected, diffusion_selected = split_analysis_stages(selected_analyses)
    report = (_inspect_trajectory_window(window, config, trajectory_selected)
              if trajectory_selected else {
                  "label": window.label, "topology": window.topology,
                  "trajectory": window.trajectory, "ready": True, "issues": [],
                  "selected_analyses": list(selected_analyses)})
    report["selected_analyses"] = list(selected_analyses)
    if diffusion_selected:
        if not window.has_pullx:
            report["ready"] = False
            report["issues"].append("diffusion analyses require a pullx file")
        else:
            try:
                dense = inspect_series(
                    window.pullx, series_format=config.series_format,
                    column=config.pull_column, dt_fs=config.sample_dt_fs,
                    coordinate_scale_to_nm=config.coordinate_scale_to_nm,
                    time_origin_ps=config.series_time_origin_ps,
                    strict=config.strict_series)
                report["pullx"] = window.pullx
                report["dense_series"] = dense
                report["dense_estimators"] = list(diffusion_selected)
                report["dense_selected_time_ps"] = [
                    None if config.begin_ns is None else config.begin_ns * 1000.0,
                    None if config.end_ns is None else config.end_ns * 1000.0]
                dense_issues = []
                first, last = float(dense["first_time_ps"]), float(dense["last_time_ps"])
                begin = first if config.begin_ns is None else config.begin_ns * 1000.0
                end = last if config.end_ns is None else config.end_ns * 1000.0
                if begin < first:
                    dense_issues.append(
                        f"requested start {begin:g} ps precedes file start {first:g} ps")
                if end > last:
                    dense_issues.append(
                        f"requested end {end:g} ps exceeds file end {last:g} ps")
                if config.sample_dt_fs is not None:
                    inferred = float(dense["inferred_dt_fs"])
                    relative = abs(config.sample_dt_fs - inferred) / inferred
                    if relative > config.dt_relative_tolerance:
                        dense_issues.append(
                            f"sample timestep assertion {config.sample_dt_fs:g} fs "
                            f"disagrees with {inferred:g} fs")
                estimated = _estimated_dense_selection(
                    dense, config.begin_ns, config.end_ns)
                report["dense_selected_samples_estimated"] = estimated
                if estimated < config.nblocks * 4:
                    dense_issues.append(
                        f"estimated {estimated} samples cannot supply four samples to "
                        f"each of {config.nblocks} blocks")
                report["issues"].extend(
                    f"diffusion input: {issue}" for issue in dense_issues)
                report["ready"] = report["ready"] and not dense_issues
            except Exception as exc:
                report["ready"] = False
                report["issues"].append(f"diffusion input: {exc}")
    return report
