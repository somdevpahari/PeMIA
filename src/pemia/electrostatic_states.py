"""Window identity and paired, bulk-relative electrostatic uncertainties."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
import math

import numpy as np

from .electrostatics import KCAL_PER_VOLT_PER_CHARGE
from .errors import ConfigurationError
from .models import WindowResult
from .statistics import count_valid_blocks, sem_from_block_values


def nearest_zero_labels(windows: Iterable[tuple[str, float]]) -> list[str]:
    """Return every exact tie in signed-depth order, then label order."""
    rows = list(windows)
    if not rows:
        return []
    if len({label for label, _ in rows}) != len(rows):
        raise ConfigurationError("duplicate electrostatic window label")
    if any(not label or not math.isfinite(xi) for label, xi in rows):
        raise ConfigurationError("each electrostatic window needs a label and finite depth")
    distance = min(abs(xi) for _, xi in rows)
    return [label for xi, label in sorted((xi, label) for label, xi in rows
                                         if abs(xi) == distance)]


def paired_difference_sem(metadata_by_system: Mapping[str, dict], system: str,
                          label: str, estimator: str = "U_minus_U_point") -> float | None:
    """Read an exact, same-system paired SEM (kcal/mol) from current or older JSON.

    Each value in metadata_by_system must be one run's metadata. Legacy runs
    recorded paired uncertainties only for the geometric diagnostic.
    """
    if estimator != "U_minus_U_point" or not system or not label:
        return None
    data = metadata_by_system.get(system)
    if not isinstance(data, dict):
        return None
    if "electrostatic_states" in data:
        states = data["electrostatic_states"]
        if not isinstance(states, dict) or states.get("estimator") != estimator:
            return None
        rows = states.get("by_label")
        row = rows.get(label) if isinstance(rows, dict) else None
    else:
        row = data.get("central_electrostatic_diagnostics")
        if not isinstance(row, dict) or row.get("central_label") != label:
            return None
    if not isinstance(row, dict):
        return None
    sem = row.get("U_minus_U_point_sem_kcal")
    if (isinstance(sem, bool) or not isinstance(sem, (int, float))
            or not math.isfinite(sem) or sem < 0):
        return None
    return float(sem)


def _coupling_metrics(u_full, point_full, u_rel, point_rel):
    """Keep the original full-profile point value and matched block SEM."""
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


def electrostatic_states(results: list[WindowResult], bulk_min: float,
                         nominal: str | None, nblocks: int) -> tuple[dict, dict]:
    """Compute one matched reference per block and preserve the geometric record."""
    if not results or not any("uelec_1d_zref_eV" in r.series for r in results):
        if nominal is not None:
            raise ConfigurationError("nominal core requires successful electrostatic results")
        return {}, {}
    ties = nearest_zero_labels((r.label, r.xi) for r in results)
    if nominal is not None and nominal not in {r.label for r in results}:
        raise ConfigurationError(f"nominal core label {nominal!r} has no successful result")
    # Older Python callers can supply summary records without any block
    # estimates. Preserve their tables without inferring a paired error.
    if not any("uelec_1d_eV" in r.blocks or "uelec_point_eV" in r.blocks for r in results):
        if nominal is not None:
            raise ConfigurationError("nominal core reporting requires electrostatic blocks")
        return {}, {}
    bulk = np.array([r.xi >= bulk_min for r in results])
    if not np.any(bulk):
        raise ConfigurationError(f"no electrostatic window has xi >= bulk-min {bulk_min:g} nm")

    def relative(key):
        # Calculate the full estimate from the full potential. Block estimates
        # use independently solved block potentials and matching bulk indices.
        series_key = f"uelec_{key}_zref_eV"
        block_key = f"uelec_{key}_eV"
        if any(series_key not in r.series or
               np.shape(r.blocks.get(block_key)) != (nblocks,) for r in results):
            raise ConfigurationError(f"missing {series_key} or inconsistent {block_key} blocks")
        means = np.array([r.series[series_key][0] for r in results])
        blocks = np.array([r.blocks[block_key] for r in results]) * KCAL_PER_VOLT_PER_CHARGE
        return ((means - means[bulk].mean()) * KCAL_PER_VOLT_PER_CHARGE,
                blocks - blocks[bulk].mean(axis=0))

    u, ub = relative("1d")
    point, pb = relative("point")
    rows = {}
    for i, r in enumerate(results):
        row = _coupling_metrics(u[i], point[i], ub[i], pb[i])
        if r.label == ties[0]:
            central = {"central_label": r.label, "central_xi_nm": float(r.xi), **row}
        rows[r.label] = {
            "xi_measured_nm": r.xi, **row,
            "blocks": [{"block": b, "distributed_bulkrel_kcal": a,
                        "point_bulkrel_kcal": p, "difference_kcal": a - p}
                       for b, (a, p) in enumerate(zip(ub[i], pb[i]))],
        }
    return central, {
        "nearest_zero_label": ties[0], "nearest_zero_ties": ties,
        "nominal_core_label": nominal, "estimator": "U_minus_U_point",
        "bulk_labels": [r.label for r, keep in zip(results, bulk) if keep],
        "by_label": rows,
    }
