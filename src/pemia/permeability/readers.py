"""Readers for GROMACS PMFs and PeMIA diffusion output tables."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import re

import numpy as np

from ..errors import ConfigurationError
from .cutoffs import resolve_cutoff, saved_diffusion, validate_request
from .types import DiffusionProvenance, DiffusionSeries, HistogramData, PMFData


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
    if not path.is_file():
        raise ConfigurationError(f"missing table: {path}")
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ConfigurationError(f"missing TSV header in {path}")
        if len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ConfigurationError(f"duplicate TSV column in {path}")
        rows = list(reader)
    if not rows:
        raise ConfigurationError(f"no data rows in {path}")
    return list(reader.fieldnames), rows


def _float_cell(row: dict[str, str], name: str, context: str) -> float:
    try:
        value = float(row[name])
    except (KeyError, TypeError, ValueError) as exc:
        raise ConfigurationError(f"{context}: missing or invalid {name}") from exc
    return value


def _true(value: str | None) -> bool:
    return str(value).strip().lower() in {"1", "true", "yes", "y"}


def _unique_object(pairs: list[tuple[str, object]]) -> dict:
    result = {}
    for key, value in pairs:
        if key in result:
            raise ConfigurationError(f"duplicate metadata key {key!r}")
        result[key] = value
    return result


def read_metadata(path: str | Path | None, *, unique_keys: bool = False) -> dict:
    """Read optional metadata. Never collapse duplicate saved cutoff keys."""
    if path is None:
        return {}
    try:
        with Path(path).open(encoding="utf-8") as handle:
            value = json.load(handle, object_pairs_hook=_unique_object if unique_keys else None)
    except (json.JSONDecodeError, OSError) as exc:
        raise ConfigurationError(f"cannot read metadata JSON {path}: {exc}") from exc
    if not isinstance(value, dict):
        raise ConfigurationError("metadata JSON root must be an object")
    return value


def _block_id(raw: object, label: str) -> int:
    if not re.fullmatch(r"[0-9]+", str(raw).strip()):
        raise ConfigurationError(f"label {label!r}: invalid block ID {raw!r}")
    return int(raw)


def _check_number(raw: object, expected: object, name: str, context: str, *,
                  abs_tol: float = 1e-12) -> None:
    """Compare the same measurement across lossless PeMIA table and JSON fields."""
    try:
        left, right = float(raw), float(expected)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ConfigurationError(f"{context}: invalid {name}") from exc
    if (not math.isfinite(left) or not math.isfinite(right)
            or not math.isclose(left, right, rel_tol=1e-10, abs_tol=abs_tol)):
        raise ConfigurationError(f"{context}: conflicting {name} ({left} vs {right})")


def _index_block_rows(rows: list[dict[str, str]], windows: dict[str, float]
                      ) -> dict[tuple[str, int], dict[str, str]]:
    """Reject duplicate participating keys before filtering by status or estimator."""
    indexed = {}
    for row in rows:
        label = row.get("label", "")
        if label not in windows:
            continue
        number = _block_id(row["block"], label)
        key = label, number
        if key in indexed:
            raise ConfigurationError(f"duplicate diffusion table label {label!r} block {number}")
        indexed[key] = row
    return indexed


def _sensitivity_blocks(metadata: dict, windows: dict[str, float],
                        rows: dict[tuple[str, int], dict[str, str]]) -> dict[tuple[str, int], dict]:
    """Join participating rows by identity before judging numerical eligibility."""
    saved = {}
    matched = set()
    records = metadata.get("windows")
    if not isinstance(records, list):
        raise ConfigurationError("PACF sensitivity requires a metadata windows list")
    for window in records:
        if not isinstance(window, dict):
            raise ConfigurationError("invalid metadata window")
        label = str(window.get("label", ""))
        if label not in windows:
            continue
        if label in matched:
            raise ConfigurationError(f"duplicate metadata label {label!r}")
        matched.add(label)
        if "xi_measured_nm" in window:
            _check_number(window["xi_measured_nm"], windows[label],
                          "xi_measured_nm", f"metadata label {label!r}")
        try:
            blocks = window["diagnostics"]["diffusion"]["blocks"]
        except (KeyError, TypeError) as exc:
            raise ConfigurationError(f"metadata label {label!r} lacks diffusion blocks") from exc
        if not isinstance(blocks, list) or not blocks:
            raise ConfigurationError(f"metadata label {label!r} has no diffusion blocks")
        for block in blocks:
            if not isinstance(block, dict):
                raise ConfigurationError(f"metadata label {label!r}: invalid block record")
            key = (label, _block_id(block.get("block"), label))
            if key in saved:
                raise ConfigurationError(f"duplicate metadata label {label!r} block {key[1]}")
            saved[key] = block
    if matched != windows.keys():
        raise ConfigurationError(f"metadata lacks required labels {sorted(windows.keys() - matched)}")

    for key, row in rows.items():
        label, number = key
        context = f"label {label!r} block {number}"
        if key not in saved:
            raise ConfigurationError(f"metadata lacks {context}")
        block = saved[key]
        for name in ("xi_nm", "xi_measured_nm"):
            if name in row:
                _check_number(row[name], windows[label], name, context)
        status = (row["pacf_status"] or "").strip().lower()
        if not status or ("pacf_status" in block
                          and str(block["pacf_status"]).strip().lower() != status):
            raise ConfigurationError(f"{context}: missing or conflicting PACF status")
        # Earlier formats need not have every field. Compare the ones shared.
        for name in ("start_index", "stop_index_exclusive", "n_samples",
                     "start_time_ps", "end_time_ps"):
            if name in row and name in block:
                _check_number(row[name], block[name], name, context)
        if status == "ok" and "pacf_D_cm2_s" in block:
            _check_number(row["pacf_D_cm2_s"], block["pacf_D_cm2_s"],
                          "primary PACF D", context, abs_tol=0.0)
    if rows.keys() != saved.keys():
        label, number = min(saved.keys() - rows.keys())
        raise ConfigurationError(f"diffusion table lacks label {label!r} block {number}")
    return saved


def _at_lag_cap(row: dict[str, str]) -> bool | None:
    try:
        lag = float(row["pacf_cutoff_last_lag_ps"])
        last = float(row["correlation_last_lag_ps"])
    except (KeyError, TypeError, ValueError):
        return None
    if not math.isfinite(lag) or not math.isfinite(last):
        return None
    return lag >= last - max(1.0e-9, abs(last) * 1.0e-9)


def _minimum_profiles(config: dict, override: int | None) -> int:
    count = override if override is not None else config.get("min_valid_blocks")
    if count is None:
        return 2
    if isinstance(count, str) and count.isdecimal():
        count = int(count)
    if not isinstance(count, int) or count < 2:
        raise ConfigurationError("min-valid-blocks must be an integer >= 2")
    return count


def read_diffusion_series(
        windows_path: str | Path,
        blocks_path: str | Path | None,
        estimator: str,
        metadata: dict,
        pacf_sensitivity_cutoff: float | None,
        vacf_min_r2: float, *, min_valid_blocks: int | None = None) -> DiffusionSeries:
    """Read one PeMIA estimator and preserve each block as a profile across xi."""
    cutoff = pacf_sensitivity_cutoff
    validate_request(cutoff, (estimator,), has_blocks=blocks_path is not None,
                     has_metadata=bool(metadata))
    if cutoff is not None:
        cutoff = resolve_cutoff(metadata, cutoff)
    config = metadata.get("config", {})
    if not isinstance(config, dict):
        raise ConfigurationError("metadata config must be an object")
    primary = config.get("pacf_cutoff") if estimator == "pacf" else None
    if primary is not None:
        try:
            primary = float(primary)
        except (ValueError, TypeError, OverflowError) as exc:
            raise ConfigurationError("invalid primary PACF cutoff in metadata") from exc
        if not 0 <= primary < 1:
            raise ConfigurationError("primary PACF cutoff must lie in [0, 1)")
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
    excluded = set()
    exclusions = []
    primary_caps = []
    required_count = None
    if blocks_path is not None:
        required_count = _minimum_profiles(config, min_valid_blocks)
        block_fields, block_rows = _read_tsv(blocks_path)
        required = {"label", "block", f"{estimator}_status", f"{estimator}_D_cm2_s"}
        missing = required - set(block_fields)
        if missing:
            raise ConfigurationError(
                f"{blocks_path} lacks columns: {', '.join(sorted(missing))}")
        depths = dict(zip(labels, xi))
        indexed = _index_block_rows(block_rows, depths)
        saved = (_sensitivity_blocks(metadata, depths, indexed)
                 if cutoff is not None else None)
        candidates: dict[int, dict[str, float]] = {}
        for (label, block), row in indexed.items():
            status = (row[f"{estimator}_status"] or "").strip().lower()
            context = f"label {label!r} block {block}"
            reason = None
            cap = None
            if status != "ok":
                reason = f"{estimator}_status={status}"
            else:
                if estimator == "pacf":
                    cap = _at_lag_cap(row)
                    if cap is not None:
                        primary_caps.append(cap)
                if saved is not None:
                    value = saved_diffusion(
                        saved[label, block].get("pacf_sensitivity_cm2_s"), cutoff,
                        context=f"metadata {context}", has_grid="sensitivity_cutoffs" in config)
                else:
                    value = _float_cell(row, f"{estimator}_D_cm2_s", context)
                if value is None:
                    reason = "unavailable diffusion"
                elif not math.isfinite(value) or value <= 0:
                    reason = "non-positive or non-finite diffusion"
                elif saved is not None and cutoff == primary:
                    _check_number(value, row["pacf_D_cm2_s"], "same-cutoff PACF D",
                                  context, abs_tol=0.0)
            if reason:
                qc_counts["invalid_block_rows"] += 1
                excluded.add(block)
                exclusions.append({"label": label, "block": block, "reason": reason})
                continue
            candidates.setdefault(block, {})[label] = value
            if estimator == "vacf":
                try:
                    r2 = float(row.get("vacf_r2", "nan"))
                except (TypeError, ValueError):
                    r2 = float("nan")
                if not np.isfinite(r2) or r2 < vacf_min_r2:
                    qc_counts["low_vacf_r2_blocks"] += 1
            elif (cutoff is None or cutoff == primary) and cap:
                qc_counts["pacf_cutoff_at_lag_cap_blocks"] += 1
        complete = []
        complete_ids = []
        explained = {(entry["label"], entry["block"]) for entry in exclusions}
        for block in sorted(candidates):
            values = candidates[block]
            if values.keys() != depths.keys():
                excluded.add(block)
                for label in sorted(depths.keys() - values.keys()):
                    if (label, block) not in explained:
                        exclusions.append({"label": label, "block": block,
                                           "reason": "missing block row"})
                continue
            complete_ids.append(block)
            complete.append([values[label] for label in labels])
        qc_counts["dropped_incomplete_block_profiles"] = len(excluded)
        if len(complete) < required_count:
            name = estimator.upper() if cutoff is None else f"PACF cutoff {cutoff}"
            raise ConfigurationError(
                f"{name} has {len(complete)} complete block profiles, "
                f"min-valid-blocks is {required_count}. Excluded block IDs: {sorted(excluded)}")
        if complete:
            block_ids = tuple(complete_ids)
            block_matrix = np.asarray(complete, dtype=float)
            if cutoff is not None:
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
    # Legacy block tables carry primary lag diagnostics only. Keep them
    # separately even when a different saved cutoff supplies the estimates.
    provenance = DiffusionProvenance(
        diffusion_source="saved_sensitivity" if cutoff is not None else "master_table",
        primary_cutoff=primary, requested_cutoff=pacf_sensitivity_cutoff,
        applied_cutoff=cutoff if cutoff is not None else primary,
        minimum_required_profiles=required_count,
        excluded_block_ids=tuple(sorted(excluded)),
        block_exclusions=tuple(exclusions),
        lag_diagnostics=("primary" if primary_caps and (cutoff is None or cutoff == primary)
                         else "unavailable"),
        primary_lag_cap_blocks=sum(primary_caps) if primary_caps else None)
    return DiffusionSeries(
        provenance=provenance,
        estimator=estimator, labels=labels, xi_nm=xi, point_cm2_s=point,
        block_ids=block_ids, blocks_cm2_s=block_matrix,
        qc_counts=qc_counts, qc_messages=tuple(messages))
