"""Input-format dispatch for GROMACS and retained legacy text formats."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np

from ..errors import SeriesFormatError
from .types import SampledSeries
from .xvg import inspect_xvg, read_xvg


def _read_untimed_values(path: Path, series_format: str, column: int,
                         strict: bool) -> tuple[np.ndarray, int]:
    values: list[float] = []
    skipped = 0
    fixed_start = 23 * (column - 1) + 15
    with path.open(encoding="utf-8", errors="strict" if strict else "replace") as handle:
        for lineno, raw in enumerate(handle, 1):
            stripped = raw.strip()
            if not stripped or stripped.startswith(("#", "@")):
                continue
            try:
                if series_format == "namd":
                    if len(raw) < fixed_start + 1:
                        raise ValueError("fixed-width row is too short")
                    token = raw[fixed_start:fixed_start + 21]
                else:
                    fields = stripped.split()
                    index = 0 if series_format == "charmm" else column - 1
                    if index >= len(fields):
                        raise ValueError(f"row has only {len(fields)} fields")
                    token = fields[index]
                value = float(token)
                if not math.isfinite(value):
                    raise ValueError("value is non-finite")
                values.append(value)
            except (ValueError, IndexError) as exc:
                if strict:
                    raise SeriesFormatError(f"{path}:{lineno}: {exc}") from exc
                skipped += 1
    if len(values) < 2:
        raise SeriesFormatError(f"{path}: need at least two usable coordinate rows")
    return np.asarray(values, dtype=np.float64), skipped


def inspect_series(path: str | Path, *, series_format: str = "gromacs",
                   column: int = 2, dt_fs: float | None = None,
                   coordinate_scale_to_nm: float | None = None,
                   time_origin_ps: float = 0.0,
                   strict: bool = True) -> dict[str, Any]:
    """Inspect any supported series format without running a correlation."""
    if series_format == "gromacs":
        result = inspect_xvg(path, column)
        result["series_format"] = "gromacs"
        return result
    if series_format not in ("general", "charmm", "namd"):
        raise SeriesFormatError(f"unsupported series format: {series_format}")
    if dt_fs is None or dt_fs <= 0 or not math.isfinite(dt_fs):
        raise SeriesFormatError(f"{series_format} input requires a positive explicit timestep")
    if coordinate_scale_to_nm is None or coordinate_scale_to_nm <= 0 or \
            not math.isfinite(coordinate_scale_to_nm):
        raise SeriesFormatError(
            f"{series_format} input requires a positive coordinate scale to nm")
    path = Path(path)
    values, skipped = _read_untimed_values(path, series_format, column, strict)
    return {
        "path": str(path), "series_format": series_format, "column": int(column),
        "first_time_ps": float(time_origin_ps),
        "last_time_ps": float(time_origin_ps + (values.size - 1) * dt_fs / 1000.0),
        "first_value_nm": float(values[0] * coordinate_scale_to_nm),
        "last_value_nm": float(values[-1] * coordinate_scale_to_nm),
        "inferred_dt_fs": float(dt_fs), "estimated_rows": int(values.size),
        "skipped_data_rows": int(skipped),
    }


def read_series(path: str | Path, *, series_format: str = "gromacs",
                column: int = 2, begin_ps: float | None = None,
                end_ps: float | None = None, dt_fs: float | None = None,
                coordinate_scale_to_nm: float | None = None,
                time_origin_ps: float = 0.0,
                dt_relative_tolerance: float = 1.0e-6,
                strict: bool = True,
                max_coordinate_jump_nm: float | None = 0.5,
                stationarity_segments: int = 10,
                memory_limit_mib: int = 2048) -> SampledSeries:
    """Read a supported format into one explicit, uniformly sampled series."""
    if series_format == "gromacs":
        return read_xvg(
            path, column=column, begin_ps=begin_ps, end_ps=end_ps, dt_fs=dt_fs,
            dt_relative_tolerance=dt_relative_tolerance, strict=strict,
            max_coordinate_jump_nm=max_coordinate_jump_nm,
            stationarity_segments=stationarity_segments,
            memory_limit_mib=memory_limit_mib)
    if series_format not in ("general", "charmm", "namd"):
        raise SeriesFormatError(f"unsupported series format: {series_format}")
    if dt_fs is None or dt_fs <= 0 or not math.isfinite(dt_fs):
        raise SeriesFormatError(f"{series_format} input requires a positive explicit timestep")
    if coordinate_scale_to_nm is None or coordinate_scale_to_nm <= 0 or \
            not math.isfinite(coordinate_scale_to_nm):
        raise SeriesFormatError(
            f"{series_format} input requires a positive coordinate scale to nm")
    path = Path(path)
    raw, skipped = _read_untimed_values(path, series_format, column, strict)
    metadata = {
        "path": str(path), "series_format": series_format, "column": int(column),
        "first_time_ps": float(time_origin_ps),
        "last_time_ps": float(time_origin_ps + (raw.size - 1) * dt_fs / 1000.0),
        "first_value_nm": float(raw[0] * coordinate_scale_to_nm),
        "last_value_nm": float(raw[-1] * coordinate_scale_to_nm),
        "inferred_dt_fs": float(dt_fs), "estimated_rows": int(raw.size),
        "skipped_data_rows": int(skipped),
    }
    values = raw * float(coordinate_scale_to_nm)
    times = time_origin_ps + np.arange(values.size, dtype=np.float64) * float(dt_fs) / 1000.0
    if begin_ps is not None and begin_ps < times[0]:
        raise SeriesFormatError(
            f"{path}: requested start {begin_ps:g} ps precedes synthetic series start "
            f"{times[0]:g} ps")
    if end_ps is not None and end_ps > times[-1]:
        raise SeriesFormatError(
            f"{path}: requested end {end_ps:g} ps exceeds synthetic series end "
            f"{times[-1]:g} ps")
    lo = 0 if begin_ps is None else int(np.searchsorted(times, begin_ps, side="left"))
    hi = times.size if end_ps is None else int(np.searchsorted(times, end_ps, side="right"))
    if hi <= lo:
        raise SeriesFormatError(
            f"{path}: empty time selection {begin_ps}-{end_ps} ps; synthetic times span "
            f"{times[0]:g}-{times[-1]:g} ps")
    times, values = times[lo:hi], values[lo:hi]
    required_mib = (times.nbytes + values.nbytes) / 2**20
    if required_mib > memory_limit_mib:
        raise SeriesFormatError(
            f"selected series needs {required_mib:.1f} MiB, exceeding "
            f"--memory-limit-mib={memory_limit_mib}")
    jumps = np.abs(np.diff(values))
    maximum_jump = float(jumps.max(initial=0.0))
    if max_coordinate_jump_nm is not None and maximum_jump > max_coordinate_jump_nm:
        raise SeriesFormatError(
            f"{path}: coordinate jump {maximum_jump:g} nm exceeds "
            f"--max-coordinate-jump-nm={max_coordinate_jump_nm:g}")
    segments = max(1, min(int(stationarity_segments), int(values.size)))
    parts = np.array_split(values, segments)
    metadata.update({
        "selected_rows": int(values.size),
        "selected_first_time_ps": float(times[0]),
        "selected_last_time_ps": float(times[-1]), "actual_dt_fs": float(dt_fs),
        "maximum_dt_relative_error": 0.0,
        "maximum_coordinate_jump_nm": maximum_jump,
        "skipped_data_rows": int(skipped), "strict": bool(strict),
        "stationarity_segment_means_nm": np.asarray([part.mean() for part in parts]),
        "stationarity_segment_variances_nm2": np.asarray([part.var() for part in parts]),
        "coordinate_mean_nm": float(values.mean()),
        "coordinate_variance_nm2": float(values.var()),
    })
    return SampledSeries(times, values, float(dt_fs), metadata)
