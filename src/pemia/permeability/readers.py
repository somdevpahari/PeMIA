"""Readers for GROMACS PMFs and PeMIA diffusion output tables."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import re

import numpy as np

from ..errors import ConfigurationError
from .types import DiffusionSeries, HistogramData, PMFData


def read_xvg_sets(path: str | Path, minimum_columns: int = 2) -> tuple[str, list[np.ndarray]]:
    """Read numeric XVG datasets separated by ``&`` while retaining headers."""
    path = Path(path)
    header: list[str] = []
    datasets: list[list[list[float]]] = []
    current: list[list[float]] = []
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith(("#", "@")):
                header.append(line.rstrip("\n"))
                continue
            if stripped == "&":
                if current:
                    datasets.append(current)
                    current = []
                continue
            try:
                row = [float(item) for item in stripped.split()]
            except ValueError as exc:
                raise ConfigurationError(
                    f"{path}:{line_number}: non-numeric XVG data row") from exc
            if len(row) < minimum_columns:
                raise ConfigurationError(
                    f"{path}:{line_number}: expected at least {minimum_columns} columns")
            if not np.all(np.isfinite(row)):
                raise ConfigurationError(f"{path}:{line_number}: non-finite XVG value")
            current.append(row)
    if current:
        datasets.append(current)
    if not datasets:
        raise ConfigurationError(f"no numeric datasets found in {path}")
    try:
        arrays = [np.asarray(dataset, dtype=float) for dataset in datasets]
    except ValueError as exc:
        raise ConfigurationError(
            f"{path}: inconsistent XVG column count within a dataset") from exc
    return "\n".join(header), arrays


def _detect_energy_unit(header: str) -> str | None:
    lower = header.lower()
    if "kcal" in lower:
        return "kcal"
    if re.search(r"(?:\bkj\b|kj\\s|kj/mol|kilojoule)", lower):
        return "kj"
    return None


def _detect_temperature(header: str) -> float | None:
    match = re.search(
        r"(?:^|\s)-temp(?:erature)?\s+([0-9]+(?:\.[0-9]*)?(?:[eE][+-]?[0-9]+)?)",
        header)
    return float(match.group(1)) if match else None


def read_pmf(pmf_path: str | Path,
             bootstrap_path: str | Path | None = None) -> PMFData:
    """Read a primary two-column PMF and optional correlated XVG profiles."""
    header, datasets = read_xvg_sets(pmf_path, minimum_columns=2)
    if len(datasets) != 1:
        raise ConfigurationError(
            f"primary PMF must contain exactly one dataset, found {len(datasets)}")
    primary = datasets[0]
    xi = primary[:, 0]
    energy = primary[:, 1]
    if xi.size < 2 or np.unique(xi).size != xi.size:
        raise ConfigurationError("primary PMF coordinates must be unique and contain >=2 points")
    bootstrap = None
    if bootstrap_path is not None:
        _, bootstrap_sets = read_xvg_sets(bootstrap_path, minimum_columns=2)
        if not bootstrap_sets:
            raise ConfigurationError("PMF bootstrap file contains no profiles")
        profiles = []
        for index, dataset in enumerate(bootstrap_sets):
            if dataset.shape[0] != xi.size:
                raise ConfigurationError(
                    f"PMF bootstrap profile {index} has {dataset.shape[0]} points; "
                    f"expected {xi.size}")
            # gmx wham may print bsProfs coordinates with one fewer decimal
            # than the primary profile (observed differences ~1e-7 nm).
            if not np.allclose(dataset[:, 0], xi, rtol=0.0, atol=1.0e-6):
                raise ConfigurationError(
                    f"PMF bootstrap profile {index} has a different coordinate grid")
            profiles.append(dataset[:, 1])
        bootstrap = np.asarray(profiles, dtype=float)
    return PMFData(
        xi_raw_nm=xi,
        energy_raw=energy,
        bootstrap_raw=bootstrap,
        detected_energy_unit=_detect_energy_unit(header),
        detected_temperature_K=_detect_temperature(header),
        header=header)


def read_histogram(path: str | Path) -> HistogramData:
    """Read the one-table, multi-window XVG written by ``gmx wham -hist``."""
    header, datasets = read_xvg_sets(path, minimum_columns=2)
    if len(datasets) != 1:
        raise ConfigurationError(
            f"WHAM histogram must contain exactly one table, found {len(datasets)}")
    table = datasets[0]
    xi = table[:, 0]
    counts = table[:, 1:]
    if xi.size < 2 or np.unique(xi).size != xi.size:
        raise ConfigurationError(
            "WHAM histogram coordinates must be unique and contain >=2 points")
    if counts.shape[1] < 1:
        raise ConfigurationError("WHAM histogram contains no window-count columns")
    if np.any(counts < 0):
        raise ConfigurationError("WHAM histogram counts must be non-negative")
    if not np.any(counts > 0):
        raise ConfigurationError("WHAM histogram contains no sampled counts")
    return HistogramData(xi_raw_nm=xi, counts_by_window=counts, header=header)


def _read_tsv(path: str | Path) -> tuple[list[str], list[dict[str, str]]]:
    path = Path(path)
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ConfigurationError(f"missing TSV header in {path}")
        rows = list(reader)
    if not rows:
        raise ConfigurationError(f"no data rows in {path}")
    return list(reader.fieldnames), rows


def _float_cell(row: dict[str, str], name: str, context: str) -> float:
    try:
        value = float(row[name])
    except (KeyError, ValueError) as exc:
        raise ConfigurationError(f"{context}: missing or invalid {name}") from exc
    return value


def _true(value: str | None) -> bool:
    return str(value).strip().lower() in {"1", "true", "yes", "y"}


def read_metadata(path: str | Path | None) -> dict:
    """Read optional PeMIA metadata JSON."""
    if path is None:
        return {}
    try:
        with Path(path).open(encoding="utf-8") as handle:
            value = json.load(handle)
    except (json.JSONDecodeError, OSError) as exc:
        raise ConfigurationError(f"cannot read metadata JSON {path}: {exc}") from exc
    if not isinstance(value, dict):
        raise ConfigurationError("metadata JSON root must be an object")
    return value


def _sensitivity_blocks(metadata: dict, labels: tuple[str, ...], cutoff: float) -> dict:
    by_label = {str(window.get("label")): window for window in metadata.get("windows", [])}
    result: dict[str, dict[int, float]] = {}
    for label in labels:
        if label not in by_label:
            raise ConfigurationError(
                f"metadata lacks label {label!r} required for PACF sensitivity cutoff")
        blocks = by_label[label].get("diagnostics", {}).get("diffusion", {}).get("blocks", [])
        values: dict[int, float] = {}
        for block in blocks:
            sensitivity = block.get("pacf_sensitivity_cm2_s", {})
            matches = [value for key, value in sensitivity.items()
                       if np.isclose(float(key), cutoff, rtol=0.0, atol=1.0e-12)]
            if not matches:
                raise ConfigurationError(
                    f"metadata label {label!r} block {block.get('block')} lacks "
                    f"PACF sensitivity cutoff {cutoff:g}")
            values[int(block["block"])] = float(matches[0])
        result[label] = values
    return result


def read_diffusion_series(
        windows_path: str | Path,
        blocks_path: str | Path | None,
        estimator: str,
        metadata: dict,
        pacf_sensitivity_cutoff: float | None,
        vacf_min_r2: float) -> DiffusionSeries:
    """Read one PeMIA estimator and preserve each block as a profile across xi."""
    fields, rows = _read_tsv(windows_path)
    xi_field = "xi_measured_nm" if "xi_measured_nm" in fields else "xi_nm"
    value_field = f"diffusion_{estimator}_cm2_s_mean"
    if value_field not in fields:
        raise ConfigurationError(
            f"{windows_path} does not contain estimator column {value_field}")
    labels = tuple(row.get("label", row.get("window", "")) for row in rows)
    if any(not label for label in labels) or len(set(labels)) != len(labels):
        raise ConfigurationError("window labels must be non-empty and unique")
    xi = np.asarray([_float_cell(row, xi_field, label)
                     for label, row in zip(labels, rows)])
    point = np.asarray([_float_cell(row, value_field, label)
                        for label, row in zip(labels, rows)])
    order = np.argsort(xi)
    xi = xi[order]
    point = point[order]
    labels = tuple(labels[index] for index in order)
    if np.any(~np.isfinite(xi)) or np.any(np.diff(xi) <= 0):
        raise ConfigurationError("diffusion xi coordinates must be finite and strictly increasing")
    if np.any(~np.isfinite(point)) or np.any(point <= 0):
        bad = [label for label, value in zip(labels, point)
               if not np.isfinite(value) or value <= 0]
        raise ConfigurationError(
            f"{estimator.upper()} point diffusion is non-positive/non-finite for: "
            + ", ".join(bad[:10]))

    qc_counts = {
        "tail_warning_windows": sum(_true(row.get("diffusion_tail_warning")) for row in rows),
        "stationarity_warning_windows": sum(
            _true(row.get("diffusion_stationarity_warning")) for row in rows),
        "invalid_block_rows": 0,
        "low_vacf_r2_blocks": 0,
        "pacf_cutoff_at_lag_cap_blocks": 0,
        "dropped_incomplete_block_profiles": 0,
    }
    block_ids: tuple[int, ...] = ()
    block_matrix = None
    if blocks_path is not None:
        block_fields, block_rows = _read_tsv(blocks_path)
        required = {"label", "block", f"{estimator}_status", f"{estimator}_D_cm2_s"}
        missing = required - set(block_fields)
        if missing:
            raise ConfigurationError(
                f"{blocks_path} lacks columns: {', '.join(sorted(missing))}")
        sensitivity = None
        if estimator == "pacf" and pacf_sensitivity_cutoff is not None:
            if not metadata:
                raise ConfigurationError(
                    "--pacf-sensitivity-cutoff requires --metadata")
            sensitivity = _sensitivity_blocks(metadata, labels, pacf_sensitivity_cutoff)
        candidates: dict[int, dict[str, float]] = {}
        label_set = set(labels)
        for row in block_rows:
            label = row.get("label", "")
            if label not in label_set:
                continue
            block = int(row["block"])
            status = row[f"{estimator}_status"].strip().lower()
            if status != "ok":
                qc_counts["invalid_block_rows"] += 1
                continue
            value = (sensitivity[label][block] if sensitivity is not None
                     else float(row[f"{estimator}_D_cm2_s"]))
            if not np.isfinite(value) or value <= 0:
                qc_counts["invalid_block_rows"] += 1
                continue
            candidates.setdefault(block, {})[label] = value
            if estimator == "vacf":
                try:
                    r2 = float(row.get("vacf_r2", "nan"))
                except ValueError:
                    r2 = float("nan")
                if not np.isfinite(r2) or r2 < vacf_min_r2:
                    qc_counts["low_vacf_r2_blocks"] += 1
            else:
                try:
                    cutoff_lag = float(row.get("pacf_cutoff_last_lag_ps", "nan"))
                    last_lag = float(row.get("correlation_last_lag_ps", "nan"))
                except ValueError:
                    cutoff_lag = last_lag = float("nan")
                if (np.isfinite(cutoff_lag) and np.isfinite(last_lag)
                        and cutoff_lag >= last_lag - max(1.0e-9, abs(last_lag) * 1.0e-9)):
                    qc_counts["pacf_cutoff_at_lag_cap_blocks"] += 1
        complete = []
        complete_ids = []
        for block in sorted(candidates):
            values = candidates[block]
            if set(values) != label_set:
                qc_counts["dropped_incomplete_block_profiles"] += 1
                continue
            complete_ids.append(block)
            complete.append([values[label] for label in labels])
        if complete:
            block_ids = tuple(complete_ids)
            block_matrix = np.asarray(complete, dtype=float)
            if sensitivity is not None:
                # The master table contains the run's primary cutoff. An
                # alternate saved cutoff changes the point and block profiles.
                point = np.mean(block_matrix, axis=0)

    messages = []
    human = {
        "tail_warning_windows": "windows have an ACF/VACF tail warning",
        "stationarity_warning_windows": "windows have a stationarity warning",
        "invalid_block_rows": f"{estimator.upper()} block rows are invalid",
        "low_vacf_r2_blocks": f"VACF blocks have R² below {vacf_min_r2:g}",
        "pacf_cutoff_at_lag_cap_blocks": "PACF blocks reach the configured lag cap",
        "dropped_incomplete_block_profiles": "incomplete correlated block profiles were dropped",
    }
    for key, count in qc_counts.items():
        if count:
            messages.append(f"{count} {human[key]}")
    return DiffusionSeries(
        estimator=estimator, labels=labels, xi_nm=xi, point_cm2_s=point,
        block_ids=block_ids, blocks_cm2_s=block_matrix,
        qc_counts=qc_counts, qc_messages=tuple(messages))
