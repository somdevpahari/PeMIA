#!/usr/bin/env python3
"""Compare frozen rev2/rev6 tables with the unified master table by window."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
import sys


DESOLVATION_COLUMNS = {
    "xi_mean_nm": "xi_measured_nm",
    "nframes": "nframes",
    "n_local_ok": "local_midplane_valid_frames",
    "leaflet_gap_min_nm": "leaflet_gap_min_nm",
    "leaflet_gap_max_nm": "leaflet_gap_max_nm",
    "thick_PP_min_nm": "thickness_min_nm",
    "thick_PP_max_nm": "thickness_max_nm",
    "hb_mean": "hb_water_total_mean",
    "hb_sem": "hb_water_total_sem",
    "shell_mean": "desolv_nwat_shell_mean",
    "shell_sem": "desolv_nwat_shell_sem",
    "fixed_mean": "desolv_core_fixed_mean",
    "fixed_sem": "desolv_core_fixed_sem",
    "adapt_mean": "desolv_core_adaptive_mean",
    "adapt_sem": "desolv_core_adaptive_sem",
    "prox_mean": "desolv_core_proximal_mean",
    "prox_sem": "desolv_core_proximal_sem",
    "dist_mean": "desolv_core_distal_mean",
    "dist_sem": "desolv_core_distal_sem",
    "local_mean": "desolv_core_local_mean",
    "local_sem": "desolv_core_local_sem",
    "dimple_mean": "deform_dimple_mean",
    "dimple_sem": "deform_dimple_sem",
    "thick_mean": "deform_thickPP_mean",
    "thick_sem": "deform_thickPP_sem",
    "gap_mean": "deform_leafletGap_mean",
    "gap_sem": "deform_leafletGap_sem",
}


XI_COLUMNS = {
    "xi_nm": "xi_measured_nm",
    "xi_sem_nm": "xi_sem_nm",
    "nframes": "nframes",
    "q_total_e": "peptide_charge_e",
    "env_net_charge_raw_e": "environment_charge_raw_mean_e",
    "env_net_charge_raw_max_abs_e": "environment_charge_raw_max_abs_e",
    "env_net_charge_achieved_e": "environment_charge_achieved_e",
    "U_elec_1D_zref_kcal": "U_elec_1D_zref_kcal_mean",
    "U_elec_1D_zref_sem_kcal": "U_elec_1D_zref_kcal_sem",
    "U_point_zref_kcal": "U_point_zref_kcal_mean",
    "U_point_zref_sem_kcal": "U_point_zref_kcal_sem",
    "U_elec_1D_bulkrel_sem_kcal": "U_elec_1D_bulkrel_legacy_kcal_sem",
    "U_point_bulkrel_sem_kcal": "U_point_bulkrel_legacy_kcal_sem",
}


def read_table(path: str | Path, label_column: str):
    with Path(path).open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows or label_column not in rows[0]:
        raise ValueError(f"{path}: missing rows or label column {label_column!r}")
    return {row[label_column]: row for row in rows}


def numeric(text: str) -> float:
    try:
        return float(text)
    except (TypeError, ValueError):
        return float("nan")


def close(first: float, second: float, atol: float, rtol: float) -> bool:
    if math.isnan(first) and math.isnan(second):
        return True
    if not (math.isfinite(first) and math.isfinite(second)):
        return first == second
    return abs(first - second) <= atol + rtol * abs(first)


def xi_dynamic_mapping(old_header: list[str]) -> dict[str, str]:
    mapping = dict(XI_COLUMNS)
    for column in old_header:
        if column.startswith("U_elec_1D_bulkrel_kcal_bulkmin"):
            mapping[column] = "U_elec_1D_bulkrel_legacy_kcal_mean"
        elif column.startswith("U_point_bulkrel_kcal_bulkmin"):
            mapping[column] = "U_point_bulkrel_legacy_kcal_mean"
        elif column.startswith("ion_") and column.endswith(("_mean", "_sem")):
            stem, suffix = column.rsplit("_", 1)
            mapping[column] = f"ion_interfacial_{stem[4:]}_density_nm2_{suffix}"
        elif column.startswith("ionratio_") and column.endswith(("_mean", "_sem")):
            stem, suffix = column.rsplit("_", 1)
            mapping[column] = f"ion_interfacial_{stem[9:]}_{suffix}"
        elif column.startswith("ionvalid_") and column.endswith("_mean"):
            mapping[column] = column[:-5]
        elif column.startswith("demixvalid_") and column.endswith("_mean"):
            mapping[column] = column[:-5]
        elif column.endswith(("_mean", "_sem")) and \
                not column.startswith(("ionvalid_", "demixvalid_")):
            mapping.setdefault(column, column)
    return mapping


def compare(old_path, new_path, kind: str, atol: float, rtol: float):
    old_label = "window"
    old = read_table(old_path, old_label)
    new = read_table(new_path, "label")
    missing = sorted(set(old) ^ set(new))
    if missing:
        raise ValueError("window-label mismatch: " + ", ".join(missing))
    with Path(old_path).open(encoding="utf-8") as handle:
        old_header = next(csv.reader(handle, delimiter="\t"))
    mapping = (DESOLVATION_COLUMNS if kind == "desolvation"
               else xi_dynamic_mapping(old_header))
    failures = []
    compared = 0
    for label in sorted(old):
        for old_column, new_column in mapping.items():
            if old_column not in old[label] or new_column not in new[label]:
                continue
            expected, actual = numeric(old[label][old_column]), numeric(new[label][new_column])
            compared += 1
            if not close(expected, actual, atol, rtol):
                failures.append((label, old_column, new_column, expected, actual,
                                 abs(expected - actual)))
    return compared, failures


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--new", required=True, help="unified *_windows.tsv")
    parser.add_argument("--desolvation", help="legacy rev2 *_window_summary.tsv")
    parser.add_argument("--xi", help="legacy rev6 *_windows.tsv")
    parser.add_argument("--atol", type=float, default=1e-4)
    parser.add_argument("--rtol", type=float, default=1e-5)
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    if not args.desolvation and not args.xi:
        build_parser().error("provide --desolvation and/or --xi")
    total, failures = 0, []
    for kind, path in (("desolvation", args.desolvation), ("xi", args.xi)):
        if not path:
            continue
        compared, current = compare(path, args.new, kind, args.atol, args.rtol)
        total += compared
        failures.extend((kind, *row) for row in current)
        print(f"{kind}: compared {compared} values; failures {len(current)}")
    for row in failures[:50]:
        kind, label, old_column, new_column, expected, actual, difference = row
        print(f"FAIL {kind} {label} {old_column}->{new_column}: "
              f"old={expected:.12g} new={actual:.12g} abs={difference:.3g}")
    if len(failures) > 50:
        print(f"... {len(failures) - 50} additional failures")
    print(f"TOTAL compared={total} failures={len(failures)}")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())

