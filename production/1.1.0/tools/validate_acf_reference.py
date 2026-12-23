#!/usr/bin/env python3
"""Validate a pull-coordinate file against the bundled NPAT ACF reference."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from a1_analysis.models import AnalysisConfig  # noqa: E402
from a1_analysis.timeseries import analyze_diffusion_series, read_series  # noqa: E402


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run the historical 60-100 ns NPAT ACF regression")
    parser.add_argument("--pullx", required=True)
    parser.add_argument(
        "--reference", default=str(ROOT / "tests/data/acf_npat_reference.json"))
    parser.add_argument("--estimators", choices=("pacf", "both"), default="both")
    parser.add_argument("--rtol", type=float, default=5e-12)
    parser.add_argument("--memory-limit-mib", type=int, default=2048)
    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    reference = json.loads(Path(args.reference).read_text())
    selected = (("diffusion-pacf",) if args.estimators == "pacf" else
                ("diffusion-pacf", "diffusion-vacf"))
    config = AnalysisConfig(
        peptide="", out="reference", analyses=selected,
        begin_ns=reference["begin_ns"], end_ns=reference["end_ns"],
        nblocks=reference["nblocks"], sample_dt_fs=reference["sample_dt_fs"],
        max_lag_ps=reference["max_lag_ps"], pacf_cutoff=reference["pacf_cutoff"],
        diffusion_mode=reference["mode"], compute_full_series=False,
        memory_limit_mib=args.memory_limit_mib)
    series = read_series(
        args.pullx, series_format="gromacs", column=2,
        begin_ps=config.begin_ns * 1000.0, end_ps=config.end_ns * 1000.0,
        dt_fs=config.sample_dt_fs,
        dt_relative_tolerance=config.dt_relative_tolerance,
        max_coordinate_jump_nm=config.max_coordinate_jump_nm,
        stationarity_segments=config.stationarity_segments,
        memory_limit_mib=config.memory_limit_mib)
    result = analyze_diffusion_series(series, selected, config)
    actual_blocks = result.diagnostics["diffusion"]["blocks"]
    failures = []
    for expected, actual in zip(reference["blocks"], actual_blocks):
        pacf = float(actual["pacf_D_cm2_s"])
        if not np.isclose(pacf, expected["pacf_D_cm2_s"], rtol=args.rtol, atol=0):
            failures.append(
                f"PACF {expected['range_ns']}: {pacf!r} != {expected['pacf_D_cm2_s']!r}")
        endpoint = float(actual["pacf_cutoff_last_lag_ps"])
        if not np.isclose(endpoint, expected["pacf_endpoint_ps"], rtol=0, atol=1e-9):
            failures.append(
                f"PACF endpoint {expected['range_ns']}: {endpoint!r} != "
                f"{expected['pacf_endpoint_ps']!r}")
        if args.estimators == "both":
            status = actual["vacf_status"]
            if status != expected["vacf_status"]:
                failures.append(
                    f"VACF status {expected['range_ns']}: {status!r} != "
                    f"{expected['vacf_status']!r}")
            if expected["vacf_D_cm2_s"] is not None and not np.isclose(
                    actual["vacf_D_cm2_s"], expected["vacf_D_cm2_s"],
                    rtol=args.rtol, atol=0):
                failures.append(
                    f"VACF {expected['range_ns']}: {actual['vacf_D_cm2_s']!r} != "
                    f"{expected['vacf_D_cm2_s']!r}")
        print(
            f"{expected['range_ns'][0]:g}-{expected['range_ns'][1]:g} ns "
            f"PACF={pacf:.17g} VACF={actual.get('vacf_D_cm2_s', float('nan'))} "
            f"status={actual.get('vacf_status', 'not-requested')}")
    if failures:
        print("FAIL", file=sys.stderr)
        for failure in failures:
            print("- " + failure, file=sys.stderr)
        return 1
    print("PASS: supplied NPAT ACF reference")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
