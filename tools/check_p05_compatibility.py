#!/usr/bin/env python3
"""Compare the bundled development wheel to the original v1.4.0 wheel offline."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile


ROOT = Path(__file__).resolve().parents[1]
V140 = "45d3f35c641ec12b2cee83e95e7ba0cc1e0e3f4f751f851cca83483d0bfd3f6b"
TIMING = {"elapsed_s", "frames_per_s", "samples_per_s"}


def window_rows(path: Path) -> dict:
    """Reject duplicate keys and incomplete rows before comparing by label."""
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not TIMING.union({"label"}) <= set(fields):
            raise ValueError(f"invalid header in {path}")
        rows = {}
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"invalid row width in {path}")
            label = row["label"]
            if not label or label in rows:
                raise ValueError(f"empty or duplicate label in {path}")
            rows[label] = {key: val for key, val in row.items() if key not in TIMING}
        if not rows:
            raise ValueError(f"empty window table in {path}")
        return rows


def require(condition, message):
    if not condition:
        raise ValueError(message)


def extract(wheel, expected, folder):
    require(hashlib.sha256(wheel.read_bytes()).hexdigest() == expected,
            f"unexpected digest for {wheel}")
    with zipfile.ZipFile(wheel) as archive:
        archive.extractall(folder)


def run(folder, panel, env, prefix, *, select=False):
    command = [sys.executable, "-B", "-m", "pemia", "run", "-l", "windows.txt",
               "--pullx-list", "pullx.txt", "--peptide", "segid PEP", "-o", prefix,
               "--analyses", "everything", "--nblocks", "2", "--max-lag-ps", "1",
               "--pacf-cutoff", "0.01", "--workers", "1"]
    if select:
        command += ["--nominal-core-label", "surface"]
    subprocess.run(command, cwd=panel, env=dict(env, PYTHONPATH=str(folder)),
                   check=True, timeout=180)
    data = json.loads((panel / f"{prefix}_metadata.json").read_text())
    require(not data["failures"], f"failed windows in {prefix}")
    rows = window_rows(panel / f"{prefix}_windows.tsv")
    tables = {p.name.removeprefix(prefix): p.read_bytes()
              for p in panel.glob(prefix + "_*") if p.suffix in {".tsv", ".xvg", ".dat"}
              and p.name != f"{prefix}_windows.tsv"}
    return data, rows, tables


def compare(baseline: Path, tmp: Path) -> dict:
    record = json.loads((ROOT / "validation/cpu-results.json").read_text())
    wheel = record["wheel"]
    original, current, panel = tmp / "original", tmp / "current", tmp / "panel"
    extract(baseline, V140, original)
    extract(ROOT / wheel["path"], wheel["sha256"], current)
    env = dict(os.environ, MPLBACKEND="Agg", MPLCONFIGDIR=str(tmp / "mpl"),
               PYTHONDONTWRITEBYTECODE="1", PYTHONPATH="", OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    subprocess.run([sys.executable, str(ROOT / "examples/make_demo.py"), str(panel)],
                   env=env, stdout=subprocess.DEVNULL, check=True, timeout=90)
    old, expected, files = run(original, panel, env, "baseline")
    new, rows, actual = run(current, panel, env, "candidate")
    require(old["source_tree_sha256"] == record["development_build"]["base_source_tree_sha256"],
            "did not load the pinned v1.4.0 sources")
    require(new["source_tree_sha256"] == record["releases"]["1.4.0"]["source_tree_sha256"],
            "did not load the candidate sources")
    require(len(files) == 18 and actual == files, "table or profile bytes changed")
    require(rows == expected and set(rows) == {"surface", "bulk"}
            and all(len(row) == 157 for row in rows.values()), "window data changed")
    for key in ("central_electrostatic_diagnostics", "electrostatic_bulk_reference",
                "hbond_crossovers_nm", "resolved_analyses", "coordinate_convention"):
        require(old[key] == new[key], f"default {key} changed")
    states = new["electrostatic_states"]
    require(states["nominal_core_label"] is None and states["nearest_zero_label"] == "surface",
            "the default must leave the nominal label unset")
    require(set(states["by_label"]) == set(rows), "missing paired record")
    for label, row in states["by_label"].items():
        require([b["block"] for b in row["blocks"]] == [0, 1], f"lost blocks for {label}")
    explicit, selected_rows, selected_files = run(current, panel, env, "explicit", select=True)
    require(selected_rows == expected and selected_files == files,
            "a reporting label changed numerical output")
    require(explicit["electrostatic_states"] == dict(states, nominal_core_label="surface"),
            "unexpected effect of an explicit nominal label")
    return {"passed": True, "baseline_wheel": V140, "candidate_wheel": wheel["sha256"],
            "identical_tables_and_profiles": sorted(files), "excluded_timing": sorted(TIMING),
            "matching_fields": {label: len(row) for label, row in rows.items()},
            "default_central_and_bulk_unchanged": True,
            "explicit_label_preserves_data": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("v140_wheel", type=Path, help="original wheel from tag v1.4.0")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as d:
        result = compare(args.v140_wheel, Path(d))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
