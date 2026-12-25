#!/usr/bin/env python3
"""
pemia_membrane_relaxation_rev2.py

Per-window membrane-deformation relaxation diagnostics for PeMIA umbrella
trajectories. Revision 2.0.0 (2026-08-13).

Purpose
-------
The pull coordinate can look stationary while the membrane dimple and local
thickness are still adapting. This script therefore follows far-field bilayer
thickness, local thickness, local thinning, and the deformation of both
leaflets relative to their own far-field planes.

Revision-2 convergence rule
---------------------------
The full trajectory is retained and written so that the approach to a plateau
can be inspected. Automatic warnings, however, are based ONLY on the final
--tail interval (default 40 ns, matching a 60-100 ns WHAM production segment).
For each metric the script reports:

  * a block-mean linear change across the final interval; and
  * the second-half minus first-half mean within that interval.

A window is warned if either magnitude exceeds its configured tolerance. This
fixes the earlier behaviour in which an early relaxation event could label a
perfectly stable final interval as STILL-RELAXING.

Other rev2 safeguards
---------------------
* Multiple XTC/TRR segments are opened with MDAnalysis continuous=True.
  Duplicate/overlapping boundary frames are removed, time must be strictly
  increasing, and gaps are reported.
* Leaflets are assigned once by two-cluster z separation at the first analysed
  frame; unequal leaflet atom counts are allowed.
* Near- and far-field minimum occupancies are enforced separately in each
  leaflet.
* The r_far check uses both leaflets and requires the entire radial bin to
  fit each accepted tail frame. The original profile and check are retained
  for comparison. See docs/radial-support.md.
* The proximal leaflet is explicit (--proximal-leaflet lower|upper).

Manifest (paths relative to the manifest)
-----------------------------------------
    label   xi_ref   tpr                         trajectory_glob(s)
    w000     0.0     dist_0.0/umbrella_0.0.tpr  dist_0.0/*noPBC.xtc
    w001    -0.1     dist_0.1/umbrella_0.1.tpr  dist_0.1/*noPBC.xtc

The manifest xi_ref is descriptive. Pass --negate-xi when it is in the raw
negative PeMIA/PMF convention and the output should use xi_measured=-xi_PMF.

Example
-------
    python3 pemia_membrane_relaxation_rev2.py \
        -m relaxation_manifest.txt -o relax_rev2 \
        --tail 40 --stride 10 --nblocks 8 \
        --drift-tol 0.02 --plateau-tol 0.02 \
        --proximal-leaflet lower --nproc 4

Requires: NumPy, MDAnalysis
"""

from __future__ import annotations

import argparse
import glob
import os
import re
import sys
from multiprocessing import Pool

import numpy as np

try:
    import MDAnalysis as mda
except ImportError:
    raise SystemExit("MDAnalysis is required: pip install MDAnalysis")

__version__ = "2.0.0"


# ---------------------------------------------------------------------------
# Input and geometry helpers
# ---------------------------------------------------------------------------

def natural_key(value):
    return [int(piece) if piece.isdigit() else piece
            for piece in re.split(r"(\d+)", value)]


def read_manifest(path):
    rows = []
    labels = set()
    with open(path, "rt") as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            fields = line.split()
            if len(fields) < 4:
                raise SystemExit(
                    f"{path}:{lineno}: expected label xi_ref tpr trajectory_glob")
            try:
                xi = float(fields[1])
            except ValueError:
                raise SystemExit(f"{path}:{lineno}: xi_ref is not numeric")
            if not np.isfinite(xi):
                raise SystemExit(f"{path}:{lineno}: xi_ref is not finite")
            label = fields[0]
            if label in labels:
                raise SystemExit(f"{path}:{lineno}: duplicate label {label}")
            if os.sep in label or (os.altsep and os.altsep in label):
                raise SystemExit(f"{path}:{lineno}: label may not contain path separators")
            labels.add(label)
            rows.append(dict(label=label, xi=xi, tpr=fields[2],
                             traj=" ".join(fields[3:])))
    if not rows:
        raise SystemExit(f"{path}: no usable manifest rows")
    return rows


def expand_trajectories(patterns, base):
    found = []
    for pattern in patterns.split():
        full = pattern if os.path.isabs(pattern) else os.path.join(base, pattern)
        found.extend(glob.glob(full))
    found = sorted(set(os.path.abspath(p) for p in found), key=natural_key)
    if not found:
        raise RuntimeError(
            f"no trajectory matched '{patterns}' relative to {base}")
    return found


def resolve_topology(path, base):
    full = path if os.path.isabs(path) else os.path.join(base, path)
    full = os.path.abspath(full)
    if not os.path.isfile(full):
        raise RuntimeError(f"topology not found: {full}")
    return full


def open_continuous_universe(topology, trajectories):
    """Open segments continuously and report raw versus retained frame counts."""
    raw_counts = []
    for trajectory in trajectories:
        one = mda.Universe(topology, trajectory)
        raw_counts.append(len(one.trajectory))
        del one
    if len(trajectories) > 1:
        unsupported = [p for p in trajectories
                       if os.path.splitext(p)[1].lower() not in (".xtc", ".trr")]
        if unsupported:
            raise RuntimeError(
                "continuous multi-segment chaining is supported here only for "
                "XTC/TRR files: " + ", ".join(unsupported))
        universe = mda.Universe(topology, trajectories, continuous=True)
    else:
        universe = mda.Universe(topology, trajectories[0])
    raw_total = int(sum(raw_counts))
    retained = int(len(universe.trajectory))
    return universe, dict(raw_counts=raw_counts, raw_total=raw_total,
                          retained=retained, removed=raw_total - retained)


def minimum_image_xy(displacement, box_xy):
    """Nearest-image displacement for an orthorhombic lateral box."""
    return displacement - box_xy * np.round(displacement / box_xy)


def valid_box(box):
    """Reject missing cells and lengths that cannot define a periodic box."""
    return (box is not None and np.all(np.isfinite(box)) and np.all(box[:3] > 0)
            and np.allclose(box[3:], 90.0, atol=1e-2))


def edges_fit(outer_edges_nm, limit_nm):
    """Include an exact endpoint, allowing roundoff from forming the bin edges."""
    return outer_edges_nm <= limit_nm + 1e-12


def far_field_check(centres_nm, lower, upper, lower_count, upper_count, *,
                    r_far, min_count, tolerance, supported=None):
    """Test each leaflet separately. Omit the support mask for legacy results."""
    outside = centres_nm >= r_far
    if supported is not None:
        outside &= supported
    maxima = []
    for profile, count in ((lower, lower_count), (upper, upper_count)):
        eligible = outside & (count >= min_count) & np.isfinite(profile)
        if not eligible.any():
            return "UNKNOWN", np.nan
        maxima.append(float(np.max(np.abs(profile[eligible]))))
    peak = max(maxima)
    return ("OK" if peak <= tolerance else "CONTAMINATED"), peak


def assign_leaflets(z):
    """Two-cluster 1D assignment without forcing equal leaflet populations."""
    values = np.asarray(z, float)
    if values.size < 4 or not np.all(np.isfinite(values)):
        raise ValueError("invalid phosphate z coordinates for leaflet assignment")
    centres = np.percentile(values, [25.0, 75.0]).astype(float)
    for _ in range(100):
        lower = np.abs(values - centres[0]) <= np.abs(values - centres[1])
        upper = ~lower
        if not lower.any() or not upper.any():
            raise ValueError("could not separate phosphate atoms into two leaflets")
        new = np.array([values[lower].mean(), values[upper].mean()])
        new.sort()
        if np.max(np.abs(new - centres)) < 1e-7:
            centres = new
            break
        centres = new
    lower = np.abs(values - centres[0]) <= np.abs(values - centres[1])
    upper = ~lower
    if centres[1] - centres[0] < 5.0:  # Angstrom
        raise ValueError(
            f"leaflet phosphate planes are separated by only {centres[1]-centres[0]:.2f} A")
    return upper, lower, centres


def block_trend(t_ps, values, nblocks):
    """Equal-time block trend; slope in units/ns and total fitted change."""
    t = np.asarray(t_ps, float)
    y = np.asarray(values, float)
    valid = np.isfinite(t) & np.isfinite(y)
    t, y = t[valid], y[valid]
    if nblocks < 3 or t.size < 2 * nblocks or t[-1] <= t[0]:
        return np.nan, np.nan, np.array([]), np.array([])
    edges = np.linspace(t[0], t[-1], nblocks + 1)
    bt, by = [], []
    for i in range(nblocks):
        mask = ((t >= edges[i]) & (t < edges[i + 1]) if i < nblocks - 1
                else (t >= edges[i]) & (t <= edges[i + 1]))
        if mask.any():
            bt.append(float(t[mask].mean()))
            by.append(float(y[mask].mean()))
    bt, by = np.asarray(bt), np.asarray(by)
    if by.size < 3:
        return np.nan, np.nan, bt, by
    slope_per_ps = float(np.polyfit(bt, by, 1)[0])
    slope_per_ns = slope_per_ps * 1000.0
    change = slope_per_ps * (t[-1] - t[0])
    return slope_per_ns, change, bt, by


def half_shift(t_ps, values):
    """Second-half mean minus first-half mean over the supplied interval."""
    t = np.asarray(t_ps, float)
    y = np.asarray(values, float)
    valid = np.isfinite(t) & np.isfinite(y)
    t, y = t[valid], y[valid]
    if t.size < 4 or t[-1] <= t[0]:
        return np.nan
    midpoint = 0.5 * (t[0] + t[-1])
    first, second = y[t < midpoint], y[t >= midpoint]
    if first.size == 0 or second.size == 0:
        return np.nan
    return float(second.mean() - first.mean())


def time_diagnostics(times_ps):
    t = np.asarray(times_ps, float)
    if t.size < 2:
        return dict(monotonic=False, median_dt=np.nan, gaps=0, max_gap=np.nan)
    dt = np.diff(t)
    positive = dt[dt > 0]
    median = float(np.median(positive)) if positive.size else np.nan
    gaps = int(np.sum(dt > 1.5 * median)) if np.isfinite(median) else 0
    return dict(monotonic=bool(np.all(dt > 0)), median_dt=median, gaps=gaps,
                max_gap=float(dt.max()))


def log(args, message):
    if not args.quiet:
        sys.stdout.write(message + "\n")
        sys.stdout.flush()


# ---------------------------------------------------------------------------
# Per-window analysis
# ---------------------------------------------------------------------------

def analyse_window(job):
    row, args = job
    base = os.path.dirname(os.path.abspath(args.manifest))
    try:
        topology = resolve_topology(row["tpr"], base)
        trajectories = expand_trajectories(row["traj"], base)
        log(args, f"[{row['label']}] opening {len(trajectories)} segment(s)")
        u, chain = open_continuous_universe(topology, trajectories)
    except Exception as exc:
        return dict(label=row["label"], xi=row["xi"], error=str(exc))

    phosphates = u.select_atoms(args.phosphate)
    peptide = u.select_atoms(args.peptide)
    if len(phosphates) == 0:
        return dict(label=row["label"], xi=row["xi"], error="no phosphate atoms selected")
    if len(peptide) == 0:
        return dict(label=row["label"], xi=row["xi"], error="no peptide atoms selected")
    if args.begin_frame >= len(u.trajectory):
        return dict(label=row["label"], xi=row["xi"], error="--begin-frame lies beyond trajectory")

    # Assignment is performed at the first analysed frame, then held fixed.
    u.trajectory[args.begin_frame]
    try:
        upper, lower, leaflet_centres = assign_leaflets(phosphates.positions[:, 2])
    except ValueError as exc:
        return dict(label=row["label"], xi=row["xi"], error=str(exc))
    n_upper, n_lower = int(upper.sum()), int(lower.sum())

    box = u.trajectory.ts.dimensions
    if not valid_box(box):
        return dict(label=row["label"], xi=row["xi"],
                    error=f"missing, invalid or non-orthorhombic box {box} at first frame")
    box_z0 = float(box[2])
    if leaflet_centres[1] - leaflet_centres[0] > 0.5 * box_z0:
        return dict(
            label=row["label"], xi=row["xi"],
            error="phosphate planes are separated by more than half Lz; the bilayer "
                  "probably straddles the periodic z boundary. Re-centre the noPBC "
                  "trajectory on the membrane")

    first_time = float(u.trajectory[args.begin_frame].time)
    final_time = float(u.trajectory[-1].time)
    u.trajectory[args.begin_frame]
    available_ns = (final_time - first_time) / 1000.0
    if available_ns <= 0:
        return dict(label=row["label"], xi=row["xi"], error="trajectory has no positive time span")
    tail_requested_ps = args.tail * 1000.0
    tail_start = max(first_time, final_time - tail_requested_ps)
    tail_truncated = available_ns + 1e-9 < args.tail

    box_xy0 = u.trajectory.ts.dimensions[:2]
    fully_sampled_limit_nm = 0.5 * float(np.min(box_xy0)) / 10.0
    radial_max_nm = (args.r_profile_max if args.r_profile_max is not None
                     else fully_sampled_limit_nm)
    if radial_max_nm > fully_sampled_limit_nm + 1e-9:
        return dict(
            label=row["label"], xi=row["xi"],
            error=f"--r-profile-max {radial_max_nm:g} nm exceeds the fully sampled "
                  f"radial limit {fully_sampled_limit_nm:.3f} nm")
    if args.r_far >= radial_max_nm:
        return dict(
            label=row["label"], xi=row["xi"],
            error=f"--r-far {args.r_far:g} nm must be below the fully sampled radial limit "
                  f"{radial_max_nm:.3f} nm (half the smaller lateral box length)")

    r_local_A = args.r_local * 10.0
    r_far_A = args.r_far * 10.0
    radial_edges_A = np.arange(0.0, radial_max_nm * 10.0 + args.r_bin * 10.0,
                               args.r_bin * 10.0)
    nbins = len(radial_edges_A) - 1
    radial_sum_lower = np.zeros(nbins)
    radial_sum_upper = np.zeros(nbins)
    radial_count_lower = np.zeros(nbins)
    radial_count_upper = np.zeros(nbins)
    # Keep the legacy grid, including the possible final partial bin.
    outer_edges_nm = radial_edges_A[1:] / 10.0
    support_frames = np.zeros(nbins, dtype=int)
    min_half_box_nm = np.inf

    series = {name: [] for name in (
        "time", "dPP_far", "dPP_local", "dimple_lower", "dimple_upper",
        "near_lower", "near_upper", "far_lower", "far_upper")}
    all_seen_times = []
    skipped = dict(near_lower=0, near_upper=0, far_lower=0, far_upper=0,
                   invalid_geometry=0)
    skipped_frames = 0
    total_target = len(range(args.begin_frame, len(u.trajectory), args.stride))
    progress_every = max(1, total_target // 10)

    for n_seen, ts in enumerate(u.trajectory[args.begin_frame::args.stride], 1):
        all_seen_times.append(float(ts.time))
        if n_seen % progress_every == 0 or n_seen == total_target:
            log(args, f"[{row['label']}] {n_seen}/{total_target} frames; t={ts.time/1000.0:.2f} ns")

        if not valid_box(ts.dimensions):
            skipped["invalid_geometry"] += 1
            skipped_frames += 1
            continue
        z = phosphates.positions[:, 2]
        xy = phosphates.positions[:, :2]
        box_xy = ts.dimensions[:2]
        centre_xy = peptide.center_of_mass()[:2]
        distance = np.linalg.norm(minimum_image_xy(xy - centre_xy, box_xy), axis=1)
        near, far = distance < r_local_A, distance > r_far_A
        masks = dict(
            near_lower=near & lower,
            near_upper=near & upper,
            far_lower=far & lower,
            far_upper=far & upper,
        )
        bad = False
        for key in ("near_lower", "near_upper"):
            if int(masks[key].sum()) < args.min_near:
                skipped[key] += 1
                bad = True
        for key in ("far_lower", "far_upper"):
            if int(masks[key].sum()) < args.min_far:
                skipped[key] += 1
                bad = True
        if bad:
            skipped_frames += 1
            continue

        z_far_lower = float(z[masks["far_lower"]].mean())
        z_far_upper = float(z[masks["far_upper"]].mean())
        if z_far_upper <= z_far_lower:
            skipped["invalid_geometry"] += 1
            skipped_frames += 1
            continue
        z_local_lower = float(z[masks["near_lower"]].mean())
        z_local_upper = float(z[masks["near_upper"]].mean())

        series["time"].append(float(ts.time))
        series["dPP_far"].append(z_far_upper - z_far_lower)
        series["dPP_local"].append(z_local_upper - z_local_lower)
        # Negative means motion toward the bilayer centre for either leaflet.
        series["dimple_lower"].append(-(z_local_lower - z_far_lower))
        series["dimple_upper"].append(+(z_local_upper - z_far_upper))
        for key in ("near_lower", "near_upper", "far_lower", "far_upper"):
            series[key].append(int(masks[key].sum()))

        # Radial profile is deliberately accumulated only over the final interval.
        if ts.time >= tail_start:
            # Check every accepted tail frame, even for bins with no atoms
            # in that frame. Atom counts and geometric support are distinct.
            half_box_nm = 0.5 * float(np.min(box_xy)) / 10.0
            min_half_box_nm = min(min_half_box_nm, half_box_nm)
            support_frames += edges_fit(outer_edges_nm, half_box_nm)
            index = np.digitize(distance, radial_edges_A) - 1
            valid_bin = (index >= 0) & (index < nbins)
            np.add.at(radial_sum_lower, index[valid_bin & lower],
                      -(z[valid_bin & lower] - z_far_lower))
            np.add.at(radial_count_lower, index[valid_bin & lower], 1.0)
            np.add.at(radial_sum_upper, index[valid_bin & upper],
                      +(z[valid_bin & upper] - z_far_upper))
            np.add.at(radial_count_upper, index[valid_bin & upper], 1.0)

    if len(series["time"]) < max(6, 2 * args.nblocks):
        return dict(label=row["label"], xi=row["xi"],
                    error=f"only {len(series['time'])} usable frames")

    td = time_diagnostics(all_seen_times)
    if not td["monotonic"]:
        return dict(
            label=row["label"], xi=row["xi"],
            error="time is not strictly increasing after continuous chaining")

    ANGSTROM_TO_NM = 0.1
    t_ps = np.asarray(series["time"], float)
    cols = {
        "dPP_far": np.asarray(series["dPP_far"], float) * ANGSTROM_TO_NM,
        "dPP_local": np.asarray(series["dPP_local"], float) * ANGSTROM_TO_NM,
        "dimple_lower": np.asarray(series["dimple_lower"], float) * ANGSTROM_TO_NM,
        "dimple_upper": np.asarray(series["dimple_upper"], float) * ANGSTROM_TO_NM,
    }
    cols["thinning_nm"] = cols["dPP_far"] - cols["dPP_local"]
    cols["thinning_percent"] = 100.0 * cols["thinning_nm"] / cols["dPP_far"]
    proximal_key = "dimple_lower" if args.proximal_leaflet == "lower" else "dimple_upper"
    cols["dimple_proximal"] = cols[proximal_key]

    usable_tail = t_ps >= max(tail_start, t_ps[0])
    if int(usable_tail.sum()) < max(6, 2 * args.nblocks):
        return dict(
            label=row["label"], xi=row["xi"],
            error=f"only {int(usable_tail.sum())} usable frames in final {args.tail:g} ns")
    actual_tail_ns = (t_ps[usable_tail][-1] - t_ps[usable_tail][0]) / 1000.0
    # A small shortfall of one output interval is expected with striding; a
    # larger loss means the requested final interval was not actually assessed.
    stride_interval_ns = td["median_dt"] / 1000.0 if np.isfinite(td["median_dt"]) else 0.0
    tail_truncated = bool(
        tail_truncated or actual_tail_ns < args.tail - max(0.05, 1.5 * stride_interval_ns))

    os.makedirs(args.outdir, exist_ok=True)
    timeseries_path = os.path.join(args.outdir, f"{row['label']}_relax.xvg")
    with open(timeseries_path, "w") as fh:
        fh.write(f"# pemia_membrane_relaxation_rev2.py {__version__}; window {row['label']}; xi_ref {row['xi']:.6f}\n")
        fh.write(f"# trajectory segments {len(trajectories)}; raw frames {chain['raw_total']}; "
                 f"continuous frames {chain['retained']}; duplicate/overlap frames removed {chain['removed']}\n")
        fh.write(f"# leaflets fixed at analysed frame {args.begin_frame}: "
                 f"lower {n_lower}, upper {n_upper}; cluster centres {leaflet_centres[0]:.3f}/{leaflet_centres[1]:.3f} A\n")
        fh.write(f"# final interval begins {tail_start/1000.0:.6f} ns; proximal leaflet {args.proximal_leaflet}\n")
        fh.write('@ xaxis label "time (ns)"\n@ yaxis label "nm"\n@TYPE xy\n')
        names = ("dPP_far", "dPP_local", "thinning_nm", "dimple_lower", "dimple_upper")
        for i, name in enumerate(names):
            fh.write(f'@ s{i} legend "{name}"\n')
        fh.write("# time_ns dPP_far dPP_local thinning_nm dimple_lower dimple_upper\n")
        for i in range(len(t_ps)):
            fh.write(f"{t_ps[i]/1000.0:12.6f} {cols['dPP_far'][i]:12.6f} "
                     f"{cols['dPP_local'][i]:12.6f} {cols['thinning_nm'][i]:12.6f} "
                     f"{cols['dimple_lower'][i]:12.6f} {cols['dimple_upper'][i]:12.6f}\n")

    # Tail-only radial profile and far-field contamination assessment.
    radial_centres_nm = 0.5 * (radial_edges_A[1:] + radial_edges_A[:-1]) * ANGSTROM_TO_NM
    with np.errstate(invalid="ignore", divide="ignore"):
        profile_lower = np.where(
            radial_count_lower > 0, radial_sum_lower / radial_count_lower, np.nan) * ANGSTROM_TO_NM
        profile_upper = np.where(
            radial_count_upper > 0, radial_sum_upper / radial_count_upper, np.nan) * ANGSTROM_TO_NM
    radial_path = os.path.join(args.outdir, f"{row['label']}_radial_tail.xvg")
    with open(radial_path, "w") as fh:
        fh.write(f"# tail-only radial leaflet displacement; window {row['label']}\n")
        fh.write(f"# final interval {tail_start/1000.0:.6f}-{final_time/1000.0:.6f} ns; "
                 "negative = toward bilayer centre\n")
        fh.write('@ xaxis label "r (nm)"\n@ yaxis label "dz (nm)"\n@TYPE xy\n')
        fh.write("# r_nm dz_lower dz_upper count_lower count_upper\n")
        for values in zip(radial_centres_nm, profile_lower, profile_upper,
                          radial_count_lower, radial_count_upper):
            fh.write("%10.5f %12.6f %12.6f %12.0f %12.0f\n" % values)

    tail_frames = int(usable_tail.sum())
    within_cap = edges_fit(outer_edges_nm, args.r_profile_max
                           if args.r_profile_max is not None else np.inf)
    supported = (support_frames == tail_frames) & within_cap
    profiles = (radial_centres_nm, profile_lower, profile_upper,
                radial_count_lower, radial_count_upper)
    thresholds = dict(r_far=args.r_far, min_count=args.min_radial_count,
                      tolerance=args.rfar_tol)
    legacy_status, legacy_max = far_field_check(*profiles, **thresholds)
    rfar_status, rfar_max_abs = far_field_check(*profiles, supported=supported, **thresholds)

    # Preserve the original five-column XVG. Expose a separate profile
    # with unsupported bins masked, along with the reason for each exclusion.
    support_path = os.path.join(args.outdir, f"{row['label']}_radial_support.tsv")
    with open(support_path, "w") as fh:
        fh.write("r_nm\touter_edge_nm\tsupported_frames\ttail_frames\twithin_profile_cap\t"
                 "supported\tdz_lower_nm\tdz_upper_nm\tcount_lower\tcount_upper\n")
        for i, keep in enumerate(supported):
            fh.write(f"{radial_centres_nm[i]:.12g}\t{outer_edges_nm[i]:.12g}\t"
                     f"{support_frames[i]}\t{tail_frames}\t{int(within_cap[i])}\t{int(keep)}\t")
            if keep:
                fh.write(f"{profile_lower[i]:.12g}\t{profile_upper[i]:.12g}\t"
                         f"{int(radial_count_lower[i])}\t{int(radial_count_upper[i])}\n")
            else:
                fh.write("nan\tnan\t0\t0\n")

    result = dict(
        label=row["label"], xi=row["xi"], nframes=len(t_ps), error=None,
        raw_frames=chain["raw_total"], continuous_frames=chain["retained"],
        removed_frames=chain["removed"], segments=len(trajectories),
        time_gaps=td["gaps"], max_gap_ps=td["max_gap"], median_dt_ps=td["median_dt"],
        n_upper=n_upper, n_lower=n_lower, tail_start_ns=tail_start / 1000.0,
        tail_end_ns=t_ps[usable_tail][-1] / 1000.0, tail_actual_ns=actual_tail_ns,
        tail_truncated=tail_truncated, rfar_status=rfar_status,
        rfar_max_abs_nm=rfar_max_abs, timeseries=timeseries_path, radial=radial_path,
        legacy_rfar_status=legacy_status, legacy_rfar_max_abs_nm=legacy_max,
        radial_support=support_path, radial_tail_frames=tail_frames,
        radial_min_half_box_nm=min_half_box_nm, radial_excluded_bins=int((~supported).sum()),
        skipped_total=skipped_frames,
        skipped_fraction=float(skipped_frames / max(1, total_target)), skipped=skipped,
        mean_near_lower=float(np.mean(series["near_lower"])),
        mean_near_upper=float(np.mean(series["near_upper"])),
        mean_far_lower=float(np.mean(series["far_lower"])),
        mean_far_upper=float(np.mean(series["far_upper"])),
    )

    block_data = {}
    for name, values in cols.items():
        tail_values = values[usable_tail]
        tail_times = t_ps[usable_tail]
        tail_slope, tail_change, bt, by = block_trend(
            tail_times, tail_values, args.nblocks)
        full_slope, full_change, _, _ = block_trend(t_ps, values, args.nblocks)
        result[f"{name}_mean"] = float(np.nanmean(tail_values))
        result[f"{name}_sd"] = float(np.nanstd(tail_values, ddof=1))
        result[f"{name}_tail_slope"] = float(tail_slope)
        result[f"{name}_tail_change"] = float(tail_change)
        result[f"{name}_half_shift"] = float(half_shift(tail_times, tail_values))
        result[f"{name}_full_change"] = float(full_change)
        block_data[name] = (bt, by)

    blocks_path = os.path.join(args.outdir, f"{row['label']}_tail_blocks.xvg")
    with open(blocks_path, "w") as fh:
        fh.write(f"# block means over final interval; window {row['label']}\n")
        fh.write('@ xaxis label "time (ns)"\n@ yaxis label "nm"\n@TYPE xy\n')
        fh.write('@ s0 legend "dPP_local"\n@ s1 legend "dimple_proximal"\n')
        bt1, by1 = block_data["dPP_local"]
        bt2, by2 = block_data["dimple_proximal"]
        for i in range(min(len(bt1), len(bt2))):
            fh.write(f"{bt1[i]/1000.0:12.6f} {by1[i]:12.6f} {by2[i]:12.6f}\n")
    result["blocks"] = blocks_path

    log(args, f"[{row['label']}] done: {len(t_ps)} usable frames; "
              f"tail {actual_tail_ns:.2f} ns; removed boundaries {chain['removed']}; "
              f"r_far {rfar_status}")
    return result


# ---------------------------------------------------------------------------
# Dry run and summary
# ---------------------------------------------------------------------------

def dry_run(rows, args):
    row = rows[0]
    base = os.path.dirname(os.path.abspath(args.manifest))
    topology = resolve_topology(row["tpr"], base)
    trajectories = expand_trajectories(row["traj"], base)
    u, chain = open_continuous_universe(topology, trajectories)
    phosphates = u.select_atoms(args.phosphate)
    peptide = u.select_atoms(args.peptide)
    print(f"DRY RUN -- {row['label']} (xi_ref={row['xi']:+.4f})")
    print(f"  topology              {topology}")
    print(f"  segments              {len(trajectories)}")
    for path, count in zip(trajectories, chain["raw_counts"]):
        print(f"    {os.path.basename(path)}: {count} frames")
    print(f"  continuous frames     {chain['retained']} ({chain['removed']} overlap/duplicate removed)")
    print(f"  phosphate selection   {len(phosphates)} atoms; resnames {sorted(set(phosphates.resnames))}")
    print(f"  peptide selection     {len(peptide)} atoms; resnames {sorted(set(peptide.resnames))}")
    if not len(phosphates) or not len(peptide):
        raise SystemExit("dry run failed: empty selection")

    u.trajectory[args.begin_frame]
    upper, lower, centres = assign_leaflets(phosphates.positions[:, 2])
    print(f"  fixed leaflets         lower {lower.sum()}, upper {upper.sum()}, "
          f"planes {centres[0]/10:.3f}/{centres[1]/10:.3f} nm")
    box = u.trajectory.ts.dimensions
    if not valid_box(box):
        raise SystemExit("dry run failed: missing, invalid or non-orthorhombic box")
    print(f"  box                    {box[0]/10:.3f} x {box[1]/10:.3f} x {box[2]/10:.3f} nm; "
          f"angles {box[3]:.1f}/{box[4]:.1f}/{box[5]:.1f}")
    if centres[1] - centres[0] > 0.5 * box[2]:
        print("  *** ERROR: bilayer likely straddles the periodic z boundary; re-centre it")
    z = phosphates.positions[:, 2]
    print(f"  phosphate z clearance {z.min()/10:.3f} / {(box[2]-z.max())/10:.3f} nm")

    centre_xy = peptide.center_of_mass()[:2]
    distance = np.linalg.norm(
        minimum_image_xy(phosphates.positions[:, :2] - centre_xy, box[:2]), axis=1)
    for leaflet_name, mask in (("lower", lower), ("upper", upper)):
        near = int(((distance < args.r_local * 10) & mask).sum())
        far = int(((distance > args.r_far * 10) & mask).sum())
        print(f"  {leaflet_name:5s} occupancy      near {near}, far {far}")
    radial_limit = 0.5 * min(box[0], box[1]) / 10.0
    print(f"  first frame r limit    {radial_limit:.3f} nm; requested r_far {args.r_far:.3f} nm")
    print("  The full analysis checks outer edges against every accepted tail frame.")
    if args.r_far >= radial_limit:
        print("  *** ERROR: r_far reaches beyond the fully sampled circular annulus")

    times = [float(ts.time) for ts in u.trajectory[args.begin_frame::args.stride]]
    td = time_diagnostics(times)
    print(f"  sampled time axis      {times[0]/1000:.3f}-{times[-1]/1000:.3f} ns; "
          f"median dt {td['median_dt']:.3f} ps; gaps {td['gaps']}; monotonic {td['monotonic']}")
    if not td["monotonic"]:
        print("  *** ERROR: non-monotonic time remains")
    print("\nDry run complete. Resolve every ERROR before the full analysis.")


def build_parser():
    p = argparse.ArgumentParser(
        description="PeMIA membrane-relaxation diagnostics, revision 2.")
    p.add_argument("-m", "--manifest", required=True)
    p.add_argument("-o", "--outdir", default="relax_rev2")
    p.add_argument("-s", "--summary", default=None,
                   help="summary TSV (default <outdir>/summary_relax_rev2.tsv)")
    p.add_argument("--peptide", default="resname LYS ARG TRP DIPH BIF BIP")
    p.add_argument("--phosphate", default="name P P1 P3")
    p.add_argument("--proximal-leaflet", choices=("lower", "upper"), default="lower")
    p.add_argument("--negate-xi", action="store_true",
                   help="negate descriptive manifest xi_ref values in outputs")
    p.add_argument("--r-local", type=float, default=1.2, help="local cylinder radius, nm")
    p.add_argument("--r-far", type=float, default=2.5,
                   help="far-field begins beyond this lateral distance, nm")
    p.add_argument("--r-profile-max", type=float, default=None,
                   help="cap on supported outer edges in nm. Default grid uses half "
                        "the shorter first-frame side. Support is checked throughout the tail.")
    p.add_argument("--r-bin", type=float, default=0.2)
    p.add_argument("--rfar-tol", type=float, default=0.05,
                   help="maximum tail radial displacement outside r_far, nm")
    p.add_argument("--min-radial-count", type=int, default=100,
                   help="minimum tail atom observations per outside radial bin")
    p.add_argument("--stride", type=int, default=10)
    p.add_argument("--begin-frame", type=int, default=0)
    p.add_argument("--tail", type=float, default=40.0,
                   help="final interval used for means and warnings, ns (default 40)")
    p.add_argument("--nblocks", type=int, default=8)
    p.add_argument("--drift-tol", type=float, default=0.02,
                   help="warning threshold for fitted TOTAL change across final interval, nm")
    p.add_argument("--plateau-tol", type=float, default=None,
                   help="warning threshold for second-half minus first-half mean, nm; default drift-tol")
    p.add_argument("--min-near", type=int, default=4,
                   help="minimum local phosphates PER LEAFLET per frame")
    p.add_argument("--min-far", type=int, default=20,
                   help="minimum far phosphates PER LEAFLET per frame")
    p.add_argument("--max-skipped-fraction", type=float, default=0.05,
                   help="warning threshold for frames rejected by occupancy/geometry guards")
    p.add_argument("--nproc", type=int, default=1)
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("-q", "--quiet", action="store_true")
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.stride < 1 or args.begin_frame < 0:
        raise SystemExit("--stride must be >=1 and --begin-frame must be >=0")
    if args.tail <= 0 or args.nblocks < 3:
        raise SystemExit("--tail must be positive and --nblocks at least 3")
    if not (0 < args.r_local < args.r_far):
        raise SystemExit("require 0 < --r-local < --r-far")
    if not all(np.isfinite(x) and x > 0 for x in (args.r_bin, args.rfar_tol, args.r_far)):
        raise SystemExit("radial bin width, far radius and tolerance must be finite and positive")
    if args.r_profile_max is not None and not np.isfinite(args.r_profile_max):
        raise SystemExit("--r-profile-max must be finite")
    if args.min_radial_count < 1:
        raise SystemExit("--min-radial-count must be positive")
    if args.min_near < 1 or args.min_far < 1:
        raise SystemExit("minimum occupancies must be positive")
    if not (0 <= args.max_skipped_fraction < 1):
        raise SystemExit("--max-skipped-fraction must lie in [0,1)")
    plateau_tol = args.drift_tol if args.plateau_tol is None else args.plateau_tol
    if args.drift_tol <= 0 or plateau_tol <= 0:
        raise SystemExit("drift and plateau tolerances must be positive")
    args.plateau_tol = plateau_tol

    rows = read_manifest(args.manifest)
    if args.negate_xi:
        for row in rows:
            row["xi"] = -row["xi"]
    if args.dry_run:
        dry_run(rows, args)
        return 0

    print(f"pemia_membrane_relaxation_rev2.py {__version__}: "
          f"{len(rows)} windows, {args.nproc} process(es)")
    jobs = [(row, args) for row in rows]
    if args.nproc > 1:
        with Pool(args.nproc) as pool:
            results = pool.map(analyse_window, jobs)
    else:
        results = [analyse_window(job) for job in jobs]

    os.makedirs(args.outdir, exist_ok=True)
    summary = args.summary or os.path.join(args.outdir, "summary_relax_rev2.tsv")
    header = [
        "label", "xi_ref", "nframes", "tail_start_ns", "tail_end_ns",
        "dPP_far_nm", "dPP_local_nm", "thinning_nm", "thinning_percent",
        "dimple_prox_nm", "dPP_far_tail_change_nm", "dPP_local_tail_change_nm",
        "thinning_tail_change_nm", "dPP_far_half_shift_nm",
        "dPP_local_half_shift_nm", "thinning_half_shift_nm",
        "dimple_tail_change_nm", "dimple_half_shift_nm", "dPP_full_change_nm",
        "dimple_full_change_nm", "flag_dPP", "flag_dimple", "rfar_status",
        "rfar_max_abs_nm", "segments", "raw_frames", "continuous_frames",
        "removed_boundary_frames", "time_gaps", "skipped_frames", "skipped_fraction",
        "tail_truncated", "status", "legacy_rfar_status", "legacy_rfar_max_abs_nm",
        "legacy_status", "radial_tail_frames", "radial_min_half_box_nm", "radial_excluded_bins",
    ]
    output_lines = ["\t".join(header)]
    successful = []
    warned = []
    errors = []
    print("\n" + " ".join(("label", "xi", "dPP", "dimple", "tail_dPP_change",
                            "tail_dimple_change", "flag_dPP", "flag_dimple", "rfar")))

    for result in results:
        if result.get("error"):
            errors.append(result)
            values = ["nan"] * len(header)
            values[:2] = [result["label"], f"{result.get('xi', np.nan):.8g}"]
            values[header.index("status")] = f"ERROR: {result['error']}"
            output_lines.append("\t".join(values))
            print(f"{result['label']} ERROR: {result['error']}")
            continue

        successful.append(result)
        dpp_far_change = result["dPP_far_tail_change"]
        dpp_change = result["dPP_local_tail_change"]
        thinning_change = result["thinning_nm_tail_change"]
        dpp_far_shift = result["dPP_far_half_shift"]
        dpp_shift = result["dPP_local_half_shift"]
        thinning_shift = result["thinning_nm_half_shift"]
        dim_change = result["dimple_proximal_tail_change"]
        dim_shift = result["dimple_proximal_half_shift"]
        flag_dpp = (
            max(abs(dpp_far_change), abs(dpp_change), abs(thinning_change)) > args.drift_tol or
            max(abs(dpp_far_shift), abs(dpp_shift), abs(thinning_shift)) > args.plateau_tol)
        flag_dim = (abs(dim_change) > args.drift_tol or
                    abs(dim_shift) > args.plateau_tol)
        excessive_skips = result["skipped_fraction"] > args.max_skipped_fraction
        other_warning = (flag_dpp or flag_dim or result["tail_truncated"] or
                         excessive_skips or result["time_gaps"] > 0)
        status = "WARN" if other_warning or result["rfar_status"] != "OK" else "OK"
        legacy_status = "WARN" if other_warning or result["legacy_rfar_status"] != "OK" else "OK"
        if status == "WARN":
            warned.append(result)
        values = [
            result["label"], f"{result['xi']:.8g}", str(result["nframes"]),
            f"{result['tail_start_ns']:.8g}", f"{result['tail_end_ns']:.8g}",
            f"{result['dPP_far_mean']:.8g}", f"{result['dPP_local_mean']:.8g}",
            f"{result['thinning_nm_mean']:.8g}", f"{result['thinning_percent_mean']:.8g}",
            f"{result['dimple_proximal_mean']:.8g}", f"{dpp_far_change:.8g}",
            f"{dpp_change:.8g}", f"{thinning_change:.8g}",
            f"{dpp_far_shift:.8g}", f"{dpp_shift:.8g}", f"{thinning_shift:.8g}",
            f"{dim_change:.8g}", f"{dim_shift:.8g}",
            f"{result['dPP_local_full_change']:.8g}",
            f"{result['dimple_proximal_full_change']:.8g}",
            "WARN" if flag_dpp else "OK", "WARN" if flag_dim else "OK",
            result["rfar_status"], f"{result['rfar_max_abs_nm']:.8g}",
            str(result["segments"]), str(result["raw_frames"]),
            str(result["continuous_frames"]), str(result["removed_frames"]),
            str(result["time_gaps"]), str(result["skipped_total"]),
            f"{result['skipped_fraction']:.8g}",
            "yes" if result["tail_truncated"] else "no", status,
            result["legacy_rfar_status"], f"{result['legacy_rfar_max_abs_nm']:.8g}",
            legacy_status, str(result["radial_tail_frames"]),
            f"{result['radial_min_half_box_nm']:.12g}", str(result["radial_excluded_bins"]),
        ]
        output_lines.append("\t".join(values))
        print(f"{result['label']} {result['xi']:+.3f} "
              f"{result['dPP_local_mean']:.4f} {result['dimple_proximal_mean']:+.4f} "
              f"{dpp_change:+.4f} {dim_change:+.4f} "
              f"{'WARN' if flag_dpp else 'OK'} {'WARN' if flag_dim else 'OK'} "
              f"{result['rfar_status']}")

    with open(summary, "w") as fh:
        fh.write(f"# pemia_membrane_relaxation_rev2.py {__version__}\n")
        fh.write(f"# final interval requested {args.tail:g} ns; {args.nblocks} equal-time blocks\n")
        fh.write(f"# warning if |fitted total change| > {args.drift_tol:g} nm OR "
                 f"|tail half shift| > {args.plateau_tol:g} nm\n")
        fh.write(f"# proximal leaflet {args.proximal_leaflet}; radial profiles use final interval only\n")
        fh.write("# rfar uses full bin support on all accepted tail frames. "
                 "Legacy columns use the original unscreened bins.\n")
        fh.write("\n".join(output_lines) + "\n")

    overview = os.path.join(args.outdir, "summary_relax_vs_xi.xvg")
    with open(overview, "w") as fh:
        fh.write('@ title "PeMIA tail membrane-relaxation summary"\n')
        fh.write('@ xaxis label "xi_ref (manifest convention, nm)"\n')
        fh.write("# xi dPP_local thinning dimple_prox dPP_tail_change dimple_tail_change\n")
        for r in sorted(successful, key=lambda q: q["xi"]):
            fh.write(f"{r['xi']:12.6f} {r['dPP_local_mean']:12.6f} "
                     f"{r['thinning_nm_mean']:12.6f} {r['dimple_proximal_mean']:12.6f} "
                     f"{r['dPP_local_tail_change']:12.6f} "
                     f"{r['dimple_proximal_tail_change']:12.6f}\n")

    print(f"\nsummary -> {summary}")
    print(f"overview -> {overview}")
    print(f"per-window files -> {args.outdir}/<label>_relax.xvg, "
          "<label>_tail_blocks.xvg, <label>_radial_tail.xvg, <label>_radial_support.tsv")
    if errors:
        print(f"\n{len(errors)} window(s) could not be analysed: "
              + ", ".join(r["label"] for r in errors))
    if warned:
        print(f"{len(warned)} of {len(successful)} analysed window(s) carry at least "
              "one tail-trend, far-field, coverage, occupancy, or time-gap warning: "
              + ", ".join(r["label"] for r in warned))
        print("Warnings identify windows requiring visual review and possibly longer "
              "sampling; they are not, by themselves, a universal proof of PMF bias.")
    elif successful:
        print("No analysed window exceeds the configured tail or far-field warnings.")
    return 1 if errors else 0


if __name__ == "__main__":
    raise SystemExit(main())
