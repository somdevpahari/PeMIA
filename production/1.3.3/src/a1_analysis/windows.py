"""Window-list parsing, path validation, and timestamp slicing."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .errors import ConfigurationError
from .io_utils import safe_label
from .models import WindowSpec


def _validate_labels(windows: list[WindowSpec], path: Path) -> list[WindowSpec]:
    """Apply the common identity and filename-collision contract."""
    if not windows:
        raise ConfigurationError(f"{path}: no windows found")
    labels = [window.label for window in windows]
    duplicates = sorted({label for label in labels if labels.count(label) > 1})
    if duplicates:
        raise ConfigurationError("duplicate window labels: " + ", ".join(duplicates))
    filename_labels = [safe_label(label) for label in labels]
    collisions = sorted({label for label in filename_labels
                         if filename_labels.count(label) > 1})
    if collisions:
        raise ConfigurationError(
            "window labels collide after filename sanitization: "
            + ", ".join(collisions))
    return windows


def read_window_list(path: str | Path) -> list[WindowSpec]:
    """Read ``topology trajectory [label]`` rows; comments and blanks are ignored."""
    path = Path(path)
    windows = []
    with path.open(encoding="utf-8") as handle:
        for lineno, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) not in (2, 3):
                raise ConfigurationError(
                    f"{path}:{lineno}: expected '<topology> <trajectory> [label]'")
            label = fields[2] if len(fields) == 3 else f"w{len(windows):03d}"
            windows.append(WindowSpec(fields[0], fields[1], label))
    return _validate_labels(windows, path)


def read_series_window_list(path: str | Path) -> list[WindowSpec]:
    """Read dense-series rows in ``pullx [label]`` format."""
    path = Path(path)
    windows: list[WindowSpec] = []
    with path.open(encoding="utf-8") as handle:
        for lineno, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) not in (1, 2):
                raise ConfigurationError(
                    f"{path}:{lineno}: expected '<pullx> [label]'")
            label = fields[1] if len(fields) == 2 else f"w{len(windows):03d}"
            windows.append(WindowSpec(None, None, label, pullx=fields[0]))
    return _validate_labels(windows, path)


def attach_pullx_list(windows: list[WindowSpec], path: str | Path) -> list[WindowSpec]:
    """Attach ``pullx label`` rows to trajectory windows by exact label."""
    series = read_series_window_list(path)
    mapping = {window.label: window.pullx for window in series}
    labels = {window.label for window in windows}
    missing = sorted(labels - set(mapping))
    extra = sorted(set(mapping) - labels)
    if missing or extra:
        details = []
        if missing:
            details.append("missing labels: " + ", ".join(missing))
        if extra:
            details.append("unknown labels: " + ", ".join(extra))
        raise ConfigurationError(f"{path}: pullx mapping mismatch ({'; '.join(details)})")
    return [WindowSpec(window.topology, window.trajectory, window.label,
                       pullx=mapping[window.label]) for window in windows]


def frame_slice_indices(trajectory, begin_ns: float | None,
                        end_ns: float | None, stride: int) -> np.ndarray:
    """Return inclusive time-selected trajectory indices.

    MDAnalysis timestamps are in ps.  The trajectory is rewound after the scan
    so selection validation and the first analyzed frame are deterministic.
    """
    if stride < 1:
        raise ConfigurationError("stride must be >= 1")
    times = np.asarray([ts.time for ts in trajectory], dtype=float) / 1000.0
    trajectory.rewind()
    if not times.size:
        raise ConfigurationError("trajectory contains no frames")
    if np.any(~np.isfinite(times)) or np.any(np.diff(times) < 0):
        raise ConfigurationError("trajectory timestamps must be finite and non-decreasing")
    lo = 0 if begin_ns is None else int(np.searchsorted(times, begin_ns, side="left"))
    hi = times.size if end_ns is None else int(np.searchsorted(times, end_ns, side="right"))
    if hi <= lo:
        raise ConfigurationError(
            f"empty time selection {begin_ns}-{end_ns} ns; trajectory spans "
            f"{times[0]:.3f}-{times[-1]:.3f} ns")
    return np.arange(lo, hi, stride, dtype=int)
