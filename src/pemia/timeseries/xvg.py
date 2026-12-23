"""Strict, time-aware and range-efficient GROMACS XVG reader."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np

from ..errors import SeriesFormatError
from .types import SampledSeries


def _tokens(raw: str) -> list[str]:
    return raw.strip().split()


def _data_pair(raw: str, column: int, path: Path, lineno: int) -> tuple[float, float]:
    fields = _tokens(raw)
    if len(fields) < column:
        raise SeriesFormatError(
            f"{path}:{lineno}: requested column {column}, but row has {len(fields)} fields")
    try:
        time_ps = float(fields[0])
        value_nm = float(fields[column - 1])
    except ValueError as exc:
        raise SeriesFormatError(f"{path}:{lineno}: non-numeric data row") from exc
    if not math.isfinite(time_ps) or not math.isfinite(value_nm):
        raise SeriesFormatError(f"{path}:{lineno}: non-finite time or coordinate")
    return time_ps, value_nm


def _first_two(path: Path, column: int) -> tuple[int, tuple[float, float], tuple[float, float]]:
    first_line = -1
    pairs: list[tuple[float, float]] = []
    with path.open(encoding="utf-8", errors="strict") as handle:
        for lineno, raw in enumerate(handle, 1):
            stripped = raw.lstrip()
            if not stripped.strip() or stripped.startswith(("#", "@")):
                continue
            pair = _data_pair(raw, column, path, lineno)
            if first_line < 0:
                first_line = lineno - 1
            pairs.append(pair)
            if len(pairs) == 2:
                break
    if len(pairs) < 2:
        raise SeriesFormatError(f"{path}: need at least two numeric data rows")
    return first_line, pairs[0], pairs[1]


def _last_pair(path: Path, column: int) -> tuple[float, float]:
    """Read the last numeric row without scanning a multi-gigabyte file."""
    with path.open("rb") as handle:
        handle.seek(0, 2)
        position = handle.tell()
        remainder = b""
        while position > 0:
            size = min(65536, position)
            position -= size
            handle.seek(position)
            remainder = handle.read(size) + remainder
            lines = remainder.splitlines()
            if position > 0 and lines:
                remainder = lines[0]
                lines = lines[1:]
            for raw in reversed(lines):
                stripped = raw.lstrip()
                if not stripped.strip() or stripped.startswith((b"#", b"@")):
                    continue
                try:
                    return _data_pair(raw.decode("utf-8"), column, path, -1)
                except UnicodeDecodeError as exc:
                    raise SeriesFormatError(f"{path}: data are not UTF-8 text") from exc
        if remainder.strip() and not remainder.lstrip().startswith((b"#", b"@")):
            return _data_pair(remainder.decode("utf-8"), column, path, 1)
    raise SeriesFormatError(f"{path}: no numeric data rows")


def inspect_xvg(path: str | Path, column: int = 2) -> dict[str, Any]:
    """Inspect sampling metadata without loading the coordinate array."""
    path = Path(path)
    if column < 2:
        raise SeriesFormatError(
            "GROMACS column 1 is time; choose the pull coordinate with --pull-column >= 2")
    if not path.is_file():
        raise SeriesFormatError(f"pull-coordinate file does not exist: {path}")
    first_line, first, second = _first_two(path, column)
    last = _last_pair(path, column)
    dt_ps = second[0] - first[0]
    if not math.isfinite(dt_ps) or dt_ps <= 0:
        raise SeriesFormatError(f"{path}: first timestamp interval must be finite and positive")
    span_steps = (last[0] - first[0]) / dt_ps
    estimated_rows = int(round(span_steps)) + 1
    if estimated_rows < 2 or last[0] <= first[0]:
        raise SeriesFormatError(f"{path}: last timestamp does not follow the first")
    return {
        "path": str(path), "column": int(column), "first_data_line": first_line + 1,
        "first_time_ps": first[0], "last_time_ps": last[0],
        "first_value_nm": first[1], "last_value_nm": last[1],
        "inferred_dt_fs": dt_ps * 1000.0, "estimated_rows": estimated_rows,
    }


def _validate_uniform_times(times: np.ndarray, dt_ps: float, tolerance: float,
                            path: Path) -> float:
    maximum_relative_error = 0.0
    for start in range(1, times.size, 1_000_000):
        stop = min(start + 1_000_000, times.size)
        previous = times[start - 1:stop]
        differences = np.diff(previous)
        if np.any(~np.isfinite(differences)) or np.any(differences <= 0):
            bad = int(np.flatnonzero((~np.isfinite(differences)) | (differences <= 0))[0])
            raise SeriesFormatError(
                f"{path}: duplicate, decreasing, or non-finite timestamp near selected row "
                f"{start + bad}")
        relative = np.abs(differences - dt_ps) / dt_ps
        maximum_relative_error = max(maximum_relative_error, float(relative.max()))
        if np.any(relative > tolerance):
            bad = int(np.flatnonzero(relative > tolerance)[0])
            raise SeriesFormatError(
                f"{path}: nonuniform timestamp interval near selected row {start + bad}; "
                f"expected {dt_ps:g} ps, found {differences[bad]:g} ps")
    return maximum_relative_error


def _stream_nonstrict(path: Path, column: int, begin_ps: float | None,
                      end_ps: float | None) -> tuple[np.ndarray, np.ndarray, int]:
    times, values = [], []
    skipped = 0
    with path.open(encoding="utf-8", errors="replace") as handle:
        for lineno, raw in enumerate(handle, 1):
            stripped = raw.lstrip()
            if not stripped.strip() or stripped.startswith(("#", "@")):
                continue
            try:
                time_ps, value_nm = _data_pair(raw, column, path, lineno)
            except SeriesFormatError:
                skipped += 1
                continue
            if begin_ps is not None and time_ps < begin_ps:
                continue
            if end_ps is not None and time_ps > end_ps:
                continue
            times.append(time_ps)
            values.append(value_nm)
    return np.asarray(times, dtype=np.float64), np.asarray(values, dtype=np.float64), skipped


def read_xvg(path: str | Path, column: int = 2, begin_ps: float | None = None,
             end_ps: float | None = None, dt_fs: float | None = None,
             dt_relative_tolerance: float = 1.0e-6, strict: bool = True,
             max_coordinate_jump_nm: float | None = 0.5,
             stationarity_segments: int = 10,
             memory_limit_mib: int = 2048) -> SampledSeries:
    """Read a selected XVG range and validate timestamps, values, and jumps.

    Strict mode computes row indices from the file timestamps and asks NumPy to
    parse only the selected range.  This keeps a 40 ns slice of a 1 GB pullx
    file from first materializing the unused 60 ns prefix.
    """
    path = Path(path)
    preloaded = None
    if strict:
        metadata = inspect_xvg(path, column)
    else:
        if column < 2:
            raise SeriesFormatError(
                "GROMACS column 1 is time; choose the pull coordinate with --pull-column >= 2")
        times, values, skipped = _stream_nonstrict(
            path, column, begin_ps, end_ps)
        if times.size < 2:
            raise SeriesFormatError(f"{path}: fewer than two usable selected rows")
        inferred = (times[1] - times[0]) * 1000.0
        metadata = {
            "path": str(path), "column": int(column), "first_data_line": None,
            "first_time_ps": float(times[0]), "last_time_ps": float(times[-1]),
            "first_value_nm": float(values[0]), "last_value_nm": float(values[-1]),
            "inferred_dt_fs": float(inferred), "estimated_rows": int(times.size),
        }
        preloaded = (times, values, skipped)
    if dt_relative_tolerance <= 0 or not math.isfinite(dt_relative_tolerance):
        raise SeriesFormatError("timestamp tolerance must be finite and positive")
    inferred_dt_fs = float(metadata["inferred_dt_fs"])
    effective_dt_fs = inferred_dt_fs if dt_fs is None else float(dt_fs)
    if not math.isfinite(effective_dt_fs) or effective_dt_fs <= 0:
        raise SeriesFormatError("sample timestep must be finite and positive")
    mismatch = abs(effective_dt_fs - inferred_dt_fs) / inferred_dt_fs
    if dt_fs is not None and mismatch > dt_relative_tolerance:
        raise SeriesFormatError(
            f"{path}: --sample-dt-fs={effective_dt_fs:g} disagrees with timestamps "
            f"({inferred_dt_fs:g} fs; relative difference {mismatch:.3g})")
    if begin_ps is not None and end_ps is not None and end_ps < begin_ps:
        raise SeriesFormatError("selected end time precedes start time")
    bound_tolerance_ps = inferred_dt_fs / 1000.0 * dt_relative_tolerance
    if strict and begin_ps is not None and \
            begin_ps < float(metadata["first_time_ps"]) - bound_tolerance_ps:
        raise SeriesFormatError(
            f"{path}: requested start {begin_ps:g} ps precedes file start "
            f"{metadata['first_time_ps']:g} ps")
    if strict and end_ps is not None and \
            end_ps > float(metadata["last_time_ps"]) + bound_tolerance_ps:
        raise SeriesFormatError(
            f"{path}: requested end {end_ps:g} ps exceeds file end "
            f"{metadata['last_time_ps']:g} ps; input may be incomplete")

    skipped = 0
    if strict:
        t0 = float(metadata["first_time_ps"])
        dt_ps = inferred_dt_fs / 1000.0
        total = int(metadata["estimated_rows"])
        epsilon = dt_relative_tolerance
        lo = 0 if begin_ps is None else max(0, int(math.ceil((begin_ps - t0) / dt_ps - epsilon)))
        hi = total - 1 if end_ps is None else min(
            total - 1, int(math.floor((end_ps - t0) / dt_ps + epsilon)))
        if hi < lo:
            raise SeriesFormatError(
                f"{path}: empty time selection {begin_ps}-{end_ps} ps; file spans "
                f"{metadata['first_time_ps']:g}-{metadata['last_time_ps']:g} ps")
        count = hi - lo + 1
        input_mib = count * 16.0 / 2**20
        if input_mib > memory_limit_mib:
            raise SeriesFormatError(
                f"selected time/value columns need about {input_mib:.1f} MiB, exceeding "
                f"--memory-limit-mib={memory_limit_mib}; shorten the time range")
        try:
            loaded = np.loadtxt(
                path, dtype=np.float64, comments=("#", "@"),
                usecols=(0, column - 1),
                skiprows=int(metadata["first_data_line"]) - 1 + lo,
                max_rows=count, ndmin=2)
        except (ValueError, OSError) as exc:
            raise SeriesFormatError(f"{path}: failed strict numeric parse: {exc}") from exc
        if loaded.shape != (count, 2):
            raise SeriesFormatError(
                f"{path}: expected {count} selected rows, parsed {loaded.shape[0]}; "
                "the file may contain a restart, a missing row, or malformed data")
        times = loaded[:, 0]
        values = loaded[:, 1]
        expected_first = t0 + lo * dt_ps
        if not np.isclose(times[0], expected_first, rtol=dt_relative_tolerance,
                          atol=dt_ps * dt_relative_tolerance):
            raise SeriesFormatError(
                f"{path}: selected first timestamp {times[0]:g} ps does not match "
                f"expected {expected_first:g} ps")
    else:
        times, values, skipped = preloaded

    if np.any(~np.isfinite(values)):
        raise SeriesFormatError(f"{path}: selected coordinate contains non-finite values")
    maximum_dt_error = _validate_uniform_times(
        times, inferred_dt_fs / 1000.0, dt_relative_tolerance, path)
    jumps = np.abs(np.diff(values))
    maximum_jump = float(jumps.max(initial=0.0))
    if max_coordinate_jump_nm is not None and maximum_jump > max_coordinate_jump_nm:
        index = int(np.argmax(jumps))
        raise SeriesFormatError(
            f"{path}: coordinate jump {maximum_jump:g} nm at {times[index]:g}-"
            f"{times[index + 1]:g} ps exceeds --max-coordinate-jump-nm="
            f"{max_coordinate_jump_nm:g}; unwrap/reconstruct the pull coordinate or raise "
            "the threshold only after inspection")

    segments = max(1, min(int(stationarity_segments), int(values.size)))
    segment_means = np.asarray([part.mean() for part in np.array_split(values, segments)])
    segment_variances = np.asarray([part.var() for part in np.array_split(values, segments)])
    metadata.update({
        "selected_rows": int(values.size), "selected_first_time_ps": float(times[0]),
        "selected_last_time_ps": float(times[-1]), "actual_dt_fs": effective_dt_fs,
        "dt_override_relative_difference": mismatch,
        "maximum_dt_relative_error": maximum_dt_error,
        "maximum_coordinate_jump_nm": maximum_jump, "skipped_data_rows": skipped,
        "strict": bool(strict), "stationarity_segment_means_nm": segment_means,
        "stationarity_segment_variances_nm2": segment_variances,
        "coordinate_mean_nm": float(values.mean()),
        "coordinate_variance_nm2": float(values.var()),
    })
    return SampledSeries(times, values, effective_dt_fs, metadata)
