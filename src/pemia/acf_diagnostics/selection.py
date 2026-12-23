"""Select unique core, surface, and solvent representatives from PeMIA output."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from ..errors import ConfigurationError
from ..permeability.core import resolve_pmf_sign
from ..permeability.readers import read_pmf
from .types import RepresentativeWindow, WindowCandidate


def _resolve_pullx(raw: str, windows_path: Path,
                   path_root: Path | None) -> Path:
    path = Path(raw)
    if path.is_absolute():
        return path
    candidates = []
    if path_root is not None:
        candidates.append(path_root / path)
    candidates.extend((Path.cwd() / path, windows_path.parent / path))
    for candidate in candidates:
        if candidate.is_file():
            return candidate.resolve()
    # Return the most intentional candidate so the later error is actionable.
    return (candidates[0] if candidates else path).resolve()


def read_window_candidates(windows_path: str | Path,
                           path_root: str | Path | None = None
                           ) -> tuple[WindowCandidate, ...]:
    """Read labels, measured xi, and pullx paths from a PeMIA master table."""
    windows_path = Path(windows_path)
    root = None if path_root is None else Path(path_root)
    with windows_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = set(reader.fieldnames or ())
        xi_field = "xi_measured_nm" if "xi_measured_nm" in fields else "xi_nm"
        required = {"label", "pullx", xi_field}
        missing = required - fields
        if missing:
            raise ConfigurationError(
                f"{windows_path} lacks columns: {', '.join(sorted(missing))}")
        values = []
        for line_number, row in enumerate(reader, 2):
            label, pullx = row["label"].strip(), row["pullx"].strip()
            if not label or not pullx:
                raise ConfigurationError(
                    f"{windows_path}:{line_number}: label and pullx are required")
            try:
                xi = float(row[xi_field])
            except ValueError as exc:
                raise ConfigurationError(
                    f"{windows_path}:{line_number}: invalid {xi_field}") from exc
            if not np.isfinite(xi):
                raise ConfigurationError(
                    f"{windows_path}:{line_number}: non-finite {xi_field}")
            values.append(WindowCandidate(
                label, xi, _resolve_pullx(pullx, windows_path, root)))
    if len(values) < 3:
        raise ConfigurationError("ACF diagnostics require at least three windows")
    labels = [value.label for value in values]
    if len(set(labels)) != len(labels):
        raise ConfigurationError("window labels must be unique")
    return tuple(values)


def resolve_surface_target(candidates: tuple[WindowCandidate, ...],
                           pmf_path: Path | None,
                           requested_surface_xi_nm: float | None,
                           pmf_x_sign: str
                           ) -> tuple[float, str, str | None]:
    """Use an explicit target, the PMF minimum, or a documented 2 nm fallback."""
    if requested_surface_xi_nm is not None:
        return float(requested_surface_xi_nm), "explicit --surface-xi", None
    if pmf_path is None:
        return 2.0, "default 2.0 nm (no PMF supplied)", None
    pmf = read_pmf(pmf_path)
    diffusion_xi = np.asarray([candidate.xi_nm for candidate in candidates])
    sign, transformed, order = resolve_pmf_sign(
        pmf.xi_raw_nm, diffusion_xi, pmf_x_sign)
    energy = pmf.energy_raw[order]
    target = float(transformed[int(np.argmin(energy))])
    return target, "PMF global minimum", sign


def select_representatives(candidates: tuple[WindowCandidate, ...],
                           core_xi_nm: float, surface_xi_nm: float,
                           solvent_xi_nm: float,
                           pinned_labels: dict[str, str | None] | None = None,
                           ) -> tuple[RepresentativeWindow, ...]:
    """Select three distinct windows, honoring exact label overrides first."""
    regions = ("core", "surface", "solvent")
    targets = np.asarray([core_xi_nm, surface_xi_nm, solvent_xi_nm], dtype=float)
    xis = np.asarray([candidate.xi_nm for candidate in candidates], dtype=float)
    if np.any(~np.isfinite(targets)):
        raise ConfigurationError("core/surface/solvent targets must be finite")
    requested = {
        region: label for region, label in (pinned_labels or {}).items()
        if label is not None
    }
    unknown_regions = set(requested) - set(regions)
    if unknown_regions:
        raise ConfigurationError(
            "unknown representative regions: " + ", ".join(sorted(unknown_regions)))
    label_to_index = {
        candidate.label: index for index, candidate in enumerate(candidates)}
    missing = {
        region: label for region, label in requested.items()
        if label not in label_to_index
    }
    if missing:
        details = ", ".join(
            f"{region}={label!r}" for region, label in sorted(missing.items()))
        raise ConfigurationError(
            f"requested representative window label not found: {details}")
    if len(set(requested.values())) != len(requested):
        raise ConfigurationError(
            "core, surface, and solvent representative labels must be distinct")

    mapping = {
        regions.index(region): label_to_index[label]
        for region, label in requested.items()
    }
    remaining_rows = [index for index in range(len(regions)) if index not in mapping]
    used_columns = set(mapping.values())
    remaining_columns = [
        index for index in range(len(candidates)) if index not in used_columns]
    if len(remaining_columns) < len(remaining_rows):
        raise ConfigurationError(
            "not enough distinct windows after applying representative overrides")
    if remaining_rows:
        costs = np.abs(
            targets[np.asarray(remaining_rows), None]
            - xis[np.asarray(remaining_columns)][None, :])
        assigned_rows, assigned_columns = linear_sum_assignment(costs)
        for row, column in zip(assigned_rows, assigned_columns):
            mapping[remaining_rows[int(row)]] = remaining_columns[int(column)]

    selected = []
    for index, (region, target) in enumerate(zip(regions, targets)):
        candidate = candidates[mapping[index]]
        selected.append(RepresentativeWindow(
            region, float(target), candidate.label, candidate.xi_nm,
            candidate.pullx))
    return tuple(selected)
