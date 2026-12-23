#!/usr/bin/env python3
"""Synthetic/regression checks for pemia_membrane_relaxation_rev2.py.

No recorded PeMIA result is used. The bilayer geometry, dimple amplitude, temporal
relaxation, segment overlap, and expected tail behaviour are constructed by
the test itself.
"""

from __future__ import annotations

import csv
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pemia_membrane_relaxation_rev2 as R

SCRIPT = os.path.join(HERE, "pemia_membrane_relaxation_rev2.py")

NX = NY = 16
LX = LY = 80.0
LZ = 120.0
HALF_DPP = 19.0
SIGMA = 8.0
NFRAMES = 101
DT_PS = 1000.0

passed = 0
failed = 0


def check(name, got, want, tolerance):
    global passed, failed
    ok = np.isfinite(got) and abs(got - want) <= tolerance
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: got {got:+.6g}, "
          f"expected {want:+.6g} (tol {tolerance:g})")
    passed += int(ok)
    failed += int(not ok)


def check_true(name, condition):
    global passed, failed
    ok = bool(condition)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    passed += int(ok)
    failed += int(not ok)


def dimple_value(time_ps, mode):
    if mode == "flat":
        return -6.0
    if mode == "early":
        return -6.0 + (-12.0 + 6.0) * np.exp(-time_ps / 5000.0)
    if mode == "persistent":
        return -6.0 + (-12.0 + 6.0) * np.exp(-time_ps / 60000.0)
    if mode == "transient":
        return -12.0 * np.exp(-time_ps / 5000.0)
    raise ValueError(mode)


def build(prefix, mode):
    gx = (np.arange(NX) + 0.5) * LX / NX
    gy = (np.arange(NY) + 0.5) * LY / NY
    xgrid, ygrid = np.meshgrid(gx, gy, indexing="ij")
    xy = np.column_stack([xgrid.ravel(), ygrid.ravel()])
    n = len(xy)
    centre = np.array([LX / 2, LY / 2])
    delta = xy - centre
    delta[:, 0] -= LX * np.round(delta[:, 0] / LX)
    delta[:, 1] -= LY * np.round(delta[:, 1] / LY)
    shape = np.exp(-np.sum(delta * delta, axis=1) / (2 * SIGMA ** 2))

    natoms = 2 * n + 1
    u = mda.Universe.empty(
        natoms, n_residues=natoms, atom_resindex=np.arange(natoms),
        residue_segindex=np.zeros(natoms, dtype=int), trajectory=True)
    u.add_TopologyAttr("name", ["P"] * (2 * n) + ["CA"])
    u.add_TopologyAttr("resname", ["POPE"] * n + ["POPG"] * n + ["LYS"])
    u.add_TopologyAttr("resid", np.arange(1, natoms + 1))
    u.add_TopologyAttr("mass", np.ones(natoms))

    coordinates = np.zeros((NFRAMES, natoms, 3), dtype=np.float32)
    for frame, time_ps in enumerate(np.arange(NFRAMES) * DT_PS):
        dimple = dimple_value(time_ps, mode)
        z_lower = -HALF_DPP - dimple * shape
        z_upper = np.full(n, HALF_DPP)
        coordinates[frame, :n, :2] = xy
        coordinates[frame, :n, 2] = z_lower + LZ / 2
        coordinates[frame, n:2 * n, :2] = xy
        coordinates[frame, n:2 * n, 2] = z_upper + LZ / 2
        coordinates[frame, 2 * n] = [centre[0], centre[1], LZ / 2]

    u.load_new(coordinates, format=MemoryReader, dt=DT_PS)
    for ts in u.trajectory:
        ts.dimensions = [LX, LY, LZ, 90, 90, 90]
    u.trajectory[0]
    u.atoms.write(prefix + ".gro")
    with mda.Writer(prefix + ".xtc", natoms) as writer:
        for ts in u.trajectory:
            writer.write(u.atoms)
    return u


def make_segments(prefix, u):
    paths = []
    for name, frame_slice in (("part1", slice(0, 61)), ("part2", slice(60, None))):
        path = prefix + f"_{name}.xtc"
        with mda.Writer(path, u.atoms.n_atoms) as writer:
            for ts in u.trajectory[frame_slice]:
                writer.write(u.atoms)
        paths.append(path)
    return paths


def read_summary(path):
    with open(path, "rt") as fh:
        lines = [line for line in fh if line.strip() and not line.startswith("#")]
    return next(csv.DictReader(lines, delimiter="\t"))


def run_case(tmp, label, mode, segmented=False):
    prefix = os.path.join(tmp, label)
    universe = build(prefix, mode)
    if segmented:
        make_segments(prefix, universe)
        trajectory_field = f"{label}_part*.xtc"
    else:
        trajectory_field = f"{label}.xtc"
    manifest = os.path.join(tmp, f"manifest_{label}.txt")
    with open(manifest, "w") as fh:
        fh.write(f"{label} 0.0 {label}.gro {trajectory_field}\n")
    outdir = os.path.join(tmp, "out_" + label)
    command = [
        sys.executable, SCRIPT, "-m", manifest, "-o", outdir,
        "--stride", "1", "--peptide", "resname LYS", "--phosphate", "name P",
        "--r-local", "1.0", "--r-far", "2.5", "--tail", "40",
        "--nblocks", "8", "--drift-tol", "0.02", "--plateau-tol", "0.02",
        "--min-radial-count", "20", "-q",
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        print(result.stdout)
        print(result.stderr)
        raise RuntimeError(f"analysis failed for {label}")
    summary = read_summary(os.path.join(outdir, "summary_relax_rev2.tsv"))
    return result, summary, outdir


print("\n--- unit checks: unequal leaflets, trends, and time guards ---")
rng = np.random.default_rng(17)
z = np.concatenate([rng.normal(-20, 0.5, 150), rng.normal(20, 0.5, 100)])
upper, lower, centres = R.assign_leaflets(z)
check_true("unequal leaflet populations are preserved", lower.sum() == 150 and upper.sum() == 100)
check("lower cluster centre", centres[0], -20.0, 0.15)
check("upper cluster centre", centres[1], 20.0, 0.15)

t = np.linspace(0, 40000, 401)
y = 1.0 + 0.04 * t / 40000
slope, change, bt, by = R.block_trend(t, y, 8)
check("tail fitted total change", change, 0.04, 1e-8)
check("tail fitted slope per ns", slope, 0.001, 1e-10)
check("tail half shift", R.half_shift(t, y), 0.02, 2e-4)
check_true("time reset is detected",
           not R.time_diagnostics([0, 1000, 500, 1500])["monotonic"])


tmp = tempfile.mkdtemp(prefix="pemia-relax-rev2-test-")
try:
    print("\n--- flat membrane deformation ---")
    result, row, outdir = run_case(tmp, "flat", "flat")
    check("far-field thickness", float(row["dPP_far_nm"]), 3.8, 0.003)
    check("tail dimple change", float(row["dimple_tail_change_nm"]), 0.0, 1e-5)
    check_true("flat final interval is not warned", row["flag_dimple"] == "OK")
    check_true("both-leaflet far-field check is OK", row["rfar_status"] == "OK")

    print("\n--- early relaxation followed by a stable final 40 ns ---")
    result, row, outdir = run_case(tmp, "early", "early")
    full_change = abs(float(row["dimple_full_change_nm"]))
    tail_change = abs(float(row["dimple_tail_change_nm"]))
    check_true("full trace records the early relaxation", full_change > 0.02)
    check_true("final interval trend has plateaued", tail_change < 0.02)
    check_true("stable tail is not falsely labelled relaxing", row["flag_dimple"] == "OK")

    print("\n--- persistent relaxation in the final interval ---")
    result, row, outdir = run_case(tmp, "persistent", "persistent")
    check_true("persistent tail exceeds trend or half-shift tolerance",
               row["flag_dimple"] == "WARN")

    print("\n--- overlapping trajectory segments ---")
    result, row, outdir = run_case(tmp, "segmented", "flat", segmented=True)
    check_true("one shared segment-boundary frame is removed",
               int(row["removed_boundary_frames"]) == 1)
    check_true("continuous trajectory contains 101 frames",
               int(row["continuous_frames"]) == 101)
    check_true("all 101 continuous frames are analysed", int(row["nframes"]) == 101)
    check_true("continuous chain has no reported time gap", int(row["time_gaps"]) == 0)

    print("\n--- radial profile is accumulated from the final interval only ---")
    result, row, outdir = run_case(tmp, "transient", "transient")
    radial = np.loadtxt(os.path.join(outdir, "transient_radial_tail.xvg"),
                        comments=("#", "@"))
    local = (radial[:, 0] < 1.0) & np.isfinite(radial[:, 1])
    check_true("tail-only local radial displacement has decayed",
               np.max(np.abs(radial[local, 1])) < 0.01)
    timeseries = np.loadtxt(os.path.join(outdir, "transient_relax.xvg"),
                            comments=("#", "@"))
    check_true("full trace still preserves the initial deformation",
               abs(timeseries[0, 4]) > 0.5)
finally:
    shutil.rmtree(tmp, ignore_errors=True)


print(f"\n{passed} passed, {failed} failed")
raise SystemExit(1 if failed else 0)
