#!/usr/bin/env python3
"""Reaction-coordinate-resolved desolvation for PeMIA umbrella windows.

File revision
=============
This is the explicitly named ``rev2`` delivery.  The revision is also exposed
through ``--version`` and recorded in every metadata JSON file, preventing this
validated implementation from being confused with an earlier same-name copy.

Scientific purpose
==================
This program characterizes how peptide hydration, membrane-associated water,
and local bilayer deformation change as the peptide moves along the PeMIA umbrella
sampling reaction coordinate.  Every output point is a time average from one
umbrella window and is plotted at that window's *measured* mean coordinate,
not at its nominal restraint center.

Reaction coordinate and coordinate requirements
------------------------------------------------
The reaction coordinate is

    xi = z(COM_peptide) - z(COM_membrane),

with the displacement placed in the minimum image and reported in nm.  The
implementation uses component-wise minimum-image operations for solvent and
local geometry, so trajectories must use an orthorhombic box.  For xi itself,
the raw peptide--membrane separation is checked *before* minimum imaging.  It
must remain inside half the z box minus ``--xi-box-margin``.  The checked raw
value is then used as xi; a bulk window can therefore never wrap silently into
the opposite sign.  Before analysis, make molecules whole and center the
membrane, for example:

    gmx trjconv -s window.tpr -f window.xtc -o window_fix.xtc \
        -pbc mol -center

The same preprocessing and atom selections must be used for every window in a
system.  A topology containing masses, charges, and bonds (normally a GROMACS
TPR) is required for centers of mass and hydrogen-bond donor assignment.

Peptide selection is deliberately mandatory
--------------------------------------------
MDAnalysis' ``protein`` keyword is unsafe for peptides containing non-standard
residues such as Dip or Bip because an unmatched residue can be silently
omitted.  That changes the peptide COM, xi, hydration shell, and every local
cylinder.  Therefore ``--peptide`` has no default and must be explicit, e.g.::

    --peptide "segid PROA"
    --peptide "resname LYS ARG TRP DIPH BIF"

At startup the selected residue composition is printed.  When a segment ID is
available, the script also checks whether atoms in that segment were missed.

Quantities calculated per window
--------------------------------
Peptide hydration:

``nHB``
    Peptide-water hydrogen bonds.  Peptide-donor/water-acceptor and
    water-donor/peptide-acceptor directions are calculated separately and then
    summed.  A D--A distance <= ``--da-cutoff`` and D-H...A angle >=
    ``--angle-cutoff`` define a bond.  Its mean follows the same finite-value
    reducer as every other descriptor, so a future backend that emits a missing
    value cannot silently contaminate the window mean.
``nWat_5A``
    Number of unique water oxygens within ``--shell-cutoff`` of any peptide
    heavy atom.  Despite the historical output name, the numerical cutoff is
    controlled by the option.

Globally referenced membrane-core water:

``core_fix``
    Waters inside a fixed lateral cylinder of radius ``--radius`` centered on
    the peptide COM and inside ``|z-z_membrane| <= --half-width``.
``core_ada``
    Waters laterally within ``--radius-lat`` of any peptide heavy atom and in
    the same globally referenced core slab.
``core_prox`` / ``core_dist``
    Partition of ``core_fix`` into the peptide-approach and opposite halves.
    ``--proximal-sign`` defines the approach side.  Before output is written,
    its sign is checked against measured xi in windows satisfying
    ``|xi| >= --proximal-check-min-xi``; a reversed flag is a fatal error.

Locally referenced water and deformation:

``core_loc``
    Core water in the fixed cylinder after replacing the global midplane with
    a local midplane.  Local phosphates are separated into two z clusters at
    their largest admissible gap, refined once about the resulting midpoint,
    and required to contain at least ``--min-phosphates`` per leaflet.  This
    remains valid when both locally dimpled leaflets lie on the same side of the
    global midplane.
``dimple``
    Local-midplane displacement relative to the global membrane COM [nm].
``thick_PP``
    Local upper-to-lower phosphate separation [nm].
``leaflet_gap``
    Largest admissible adjacent phosphate-z gap selected to initialize the two
    local leaflet clusters [nm].  Candidate split positions must leave at least
    ``--min-phosphates`` values on each side.  Recording this diagnostic makes
    the residual clustering-separation assumption measurable rather than only
    asserted.

The global and local definitions answer different questions.  A large
``core_fix`` accompanied by a much smaller ``core_loc`` is consistent with
water occupying a bent or dimpled interface; similar values support genuine
penetration relative to the local hydrophobic core.  ``core_prox`` versus
``core_dist`` distinguishes one-sided wetting from water spanning both halves.

Profiles and normalization
--------------------------
``zprof_fixed`` and ``zprof_local`` are number densities in nm^-3.  Counts are
divided by the exact cylindrical bin volume, ``pi R^2 dz``.  The grid spans
exactly ``[-zmax, +zmax]`` and is exactly symmetric.  If the requested
``--zbin`` does not divide that range exactly, the nearest integer number of
bins is used and normalization uses the resulting *actual* width; it never
silently uses the requested width.  ``zprof_adaptive`` is a mean count per bin,
not a volume-normalized density, because its lateral volume changes with the
peptide conformation.  If no frame contains the minimum number of phosphates in
both local leaflets, ``zprof_local`` is written as NaN rather than zero: the
local profile is undefined, not evidence for a dry membrane.

Uncertainty and frame-alignment invariants
------------------------------------------
Scalar uncertainties are block standard errors over contiguous trajectory
blocks.  Frames are partitioned before missing local-reference values are
handled, which preserves time ordering.  A block containing some finite values
uses their mean; an entirely missing block is omitted, and at least two valid
block means are required.  All frames, including a possible remainder, are
used.

Hydrogen-bond and geometric time series must contain exactly the same analyzed
frames.  A mismatch now raises an error with the per-series lengths instead of
silently truncating data, because truncation can associate an H-bond count with
the wrong xi value.

Input and output
----------------
The window-list format is one window per non-comment line::

    topology.tpr trajectory.xtc optional_label

Example::

    python3 pemia_desolvation_rev2.py -l windows.txt -o pemia_LTX315_POPEPOPG \
        --peptide "segid PROA" -b 60 -e 100 --nblocks 5

The program writes ten XVG curves (mean and block SEM), three xi-by-z grids,
and, with ``--per-window``, aligned raw per-frame tables including the selected
leaflet gap.  XVG points remain valid ``xydy`` records; their contributing
sample count is placed on the preceding comment line.

Three consolidated files support reproducibility and manuscript preparation:

``<prefix>_window_summary.tsv``
    Machine-readable numeric table with one row per window, frame counts, local
    valid-frame counts, and separate mean/SEM columns for every descriptor.
``<prefix>_word_table.tsv``
    Presentation-ready tab-delimited table whose descriptor cells are formatted
    as ``mean +/- SEM``.  Open it in Word or use *Convert Text to Table* with
    tabs as separators; no additional Python package is required.
``<prefix>_meta.json``
    Command, parsed options, Python/NumPy/MDAnalysis versions, script SHA-256,
    requested and actual bin widths, output names, per-window provenance, and
    min/mean/SEM/max diagnostics for the selected leaflet gap and P--P thickness.

Requirements and tests
----------------------
Production analysis requires MDAnalysis >= 2.0 and NumPy.  Pure numerical,
validation, parser, and alignment logic can be tested without MDAnalysis:

    python3 -m unittest -v test_pemia_desolvation_rev2.py
"""

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shlex
import sys
from collections import Counter

import numpy as np

try:
    import MDAnalysis as mda
    from MDAnalysis.lib.distances import capped_distance
    from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis
except ImportError as exc:  # Allow dependency-light tests of pure helpers.
    mda = None
    capped_distance = None
    HydrogenBondAnalysis = None
    _MDA_IMPORT_ERROR = exc
else:
    _MDA_IMPORT_ERROR = None


ANALYSIS_REVISION = "rev2"


# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------

def read_window_list(path):
    """Read ``topology trajectory [label]`` rows from *path*.

    Empty lines and lines whose first non-space character is ``#`` are ignored.
    Labels are optional but are strongly recommended because they become part
    of raw per-window filenames.  Paths containing spaces are intentionally not
    supported; GROMACS analysis paths should be shell-safe.
    """
    windows = []
    with open(path) as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                sys.exit(f"{path}:{lineno}: expected '<topology> <trajectory>'")
            label = parts[2] if len(parts) > 2 else f"w{len(windows):03d}"
            windows.append((parts[0], parts[1], label))
    if not windows:
        sys.exit(f"{path}: no windows found")
    return windows


def block_sem(series, nblocks):
    """Return a contiguous-block standard error without compacting NaNs.

    ``series`` is divided into ``nblocks`` contiguous pieces with
    :func:`numpy.array_split`, so every original frame is assigned to exactly
    one time block and a remainder is retained.  Finite values are averaged
    *within* each block.  An all-NaN block is omitted only after block placement,
    preventing missing local-midplane frames from shifting later samples into
    earlier blocks.

    The reported value is ``std(block_means, ddof=1) / sqrt(n_valid_blocks)``.
    NaN is returned when there are fewer frames than requested blocks or fewer
    than two blocks with a finite mean.
    """
    values = np.asarray(series, dtype=float).reshape(-1)
    if values.size < nblocks or nblocks < 2:
        return float("nan")

    means = []
    for block in np.array_split(values, nblocks):
        finite = block[np.isfinite(block)]
        means.append(float(finite.mean()) if finite.size else np.nan)
    means = np.asarray(means, dtype=float)
    means = means[np.isfinite(means)]
    if means.size < 2:
        return float("nan")
    return float(means.std(ddof=1) / np.sqrt(means.size))


def finite_mean(series):
    """Return the mean of finite values, or NaN without an empty-slice warning."""
    values = np.asarray(series, dtype=float).reshape(-1)
    values = values[np.isfinite(values)]
    return float(values.mean()) if values.size else float("nan")


def finite_minmax(series):
    """Return finite ``(minimum, maximum)`` values, or ``(nan, nan)``."""
    values = np.asarray(series, dtype=float).reshape(-1)
    values = values[np.isfinite(values)]
    if not values.size:
        return float("nan"), float("nan")
    return float(values.min()), float(values.max())


def summarize_series(series, nblocks):
    """Return one descriptor's finite mean and contiguous-block SEM.

    All scalar descriptors, including hydrogen bonds, pass through this helper.
    Keeping one reduction path prevents a future producer of missing values from
    making one metric behave differently from the others.
    """
    return finite_mean(series), block_sem(series, nblocks)


def symmetric_bin_edges(zmax, requested_width):
    """Construct a uniform grid that spans exactly ``[-zmax, +zmax]``.

    The closest positive integer number of bins to
    ``2*zmax/requested_width`` is chosen.  :func:`numpy.linspace` then fixes the
    two endpoints exactly and avoids the accumulated floating-point drift of
    ``arange``.  The actual width is returned alongside the edges because it is
    the only width that may be used for density normalization.
    """
    if not np.isfinite(zmax) or zmax <= 0:
        raise ValueError("zmax must be a finite positive number")
    if not np.isfinite(requested_width) or requested_width <= 0:
        raise ValueError("zbin must be a finite positive number")

    nbins = max(1, int(np.floor(2.0 * zmax / requested_width + 0.5)))
    edges = np.linspace(-zmax, zmax, nbins + 1, dtype=float)
    actual_width = float(edges[1] - edges[0])
    return edges, actual_width


def cylindrical_bin_volume(radius_nm, edges):
    """Return ``pi * radius_nm**2 * dz`` for a uniform histogram grid.

    Deriving ``dz`` from the actual edge array prevents a requested-but-not-
    realizable bin width from biasing number densities.  Non-uniform or
    degenerate grids are rejected rather than approximately normalized.
    """
    if not np.isfinite(radius_nm) or radius_nm <= 0:
        raise ValueError("cylinder radius must be a finite positive number")
    edges = np.asarray(edges, dtype=float).reshape(-1)
    if edges.size < 2 or not np.all(np.isfinite(edges)):
        raise ValueError("histogram edges must contain at least two finite values")
    widths = np.diff(edges)
    if np.any(widths <= 0) or not np.allclose(widths, widths[0], rtol=1e-12,
                                              atol=1e-12):
        raise ValueError("histogram edges must be strictly increasing and uniform")
    return float(np.pi * radius_nm ** 2 * widths[0])


def validate_timeseries_alignment(hbond_series, geometric_series, label):
    """Enforce one-to-one alignment of H-bond, geometry, and xi samples.

    Silent truncation is scientifically unsafe: if one producer skipped an
    internal frame, truncating only the tail would pair all subsequent H-bond
    values with the wrong reaction coordinates.  This helper reports every
    length and returns the common non-zero length only when the invariant holds.
    """
    lengths = {"hbond": int(np.asarray(hbond_series).size)}
    lengths.update({name: int(np.asarray(values).size)
                    for name, values in geometric_series.items()})
    unique = set(lengths.values())
    if unique == {0}:
        raise RuntimeError(f"[{label}] analysis produced no frames")
    if len(unique) != 1 or 0 in unique:
        detail = ", ".join(f"{name}={size}" for name, size in lengths.items())
        raise RuntimeError(
            f"[{label}] per-frame series are not aligned ({detail}); refusing "
            "to truncate or pair mismatched frames")
    return next(iter(unique))


def validate_orthorhombic_box(dimensions, label, atol=1e-3):
    """Reject boxes incompatible with component-wise minimum imaging."""
    dimensions = np.asarray(dimensions, dtype=float).reshape(-1)
    if dimensions.size < 6 or np.any(~np.isfinite(dimensions[:6])):
        raise RuntimeError(f"[{label}] invalid or missing unit-cell dimensions")
    if np.any(dimensions[:3] <= 0):
        raise RuntimeError(f"[{label}] unit-cell lengths must be positive")
    if not np.allclose(dimensions[3:6], 90.0, rtol=0.0, atol=atol):
        angles = ", ".join(f"{x:.3f}" for x in dimensions[3:6])
        raise RuntimeError(
            f"[{label}] triclinic box angles ({angles} deg) are unsupported by "
            "the component-wise minimum-image geometry")


def guarded_reaction_coordinate(raw_delta_angstrom, lz_angstrom,
                                margin_nm, label):
    """Return an unambiguous peptide--membrane z separation in nm.

    Applying minimum imaging first would always produce a value inside
    ``[-Lz/2, Lz/2]`` and could not reveal that a positive bulk window had
    wrapped into a plausible negative coordinate.  Because the documented
    preprocessing centers the membrane and keeps the peptide whole, the raw COM
    separation must itself lie inside half the z box.  ``margin_nm`` reserves a
    configurable safety zone before that mathematical boundary.

    This check certifies coordinate identity; it is not a substitute for a
    separate physical assessment of peptide--image interactions.
    """
    values = (raw_delta_angstrom, lz_angstrom, margin_nm)
    if any(not np.isfinite(value) for value in values):
        raise RuntimeError(f"[{label}] non-finite xi/box geometry")
    if lz_angstrom <= 0 or margin_nm < 0:
        raise RuntimeError(f"[{label}] Lz must be positive and xi margin non-negative")
    available = 0.5 * lz_angstrom - 10.0 * margin_nm
    if available <= 0:
        raise RuntimeError(
            f"[{label}] --xi-box-margin {margin_nm:g} nm leaves no usable "
            f"half-box range for Lz={lz_angstrom / 10.0:.4f} nm")
    if abs(raw_delta_angstrom) >= available:
        raise RuntimeError(
            f"[{label}] raw xi={raw_delta_angstrom / 10.0:+.4f} nm is at or "
            f"beyond the guarded half-box limit {available / 10.0:.4f} nm "
            f"(Lz={lz_angstrom / 10.0:.4f} nm, margin={margin_nm:.4f} nm); "
            "the reaction coordinate may wrap or the trajectory may not be "
            "centered consistently")
    return float(raw_delta_angstrom / 10.0)


def partition_core_counts(dz, in_cylinder, half_width, proximal_sign):
    """Return fixed, proximal, and distal core-water counts.

    ``dz`` and ``half_width`` use the same units.  Zero lies in the distal half
    by convention, making the two half-masks mutually exclusive and exhaustive.
    The exact partition identity is asserted internally and regression-tested.
    """
    dz = np.asarray(dz, dtype=float).reshape(-1)
    in_cylinder = np.asarray(in_cylinder, dtype=bool).reshape(-1)
    if dz.size != in_cylinder.size:
        raise ValueError("dz and in_cylinder must have identical lengths")
    if proximal_sign not in (-1, 1):
        raise ValueError("proximal_sign must be -1 or +1")
    if not np.isfinite(half_width) or half_width <= 0:
        raise ValueError("half_width must be finite and positive")

    in_slab = in_cylinder & (np.abs(dz) <= half_width)
    proximal = in_slab & (proximal_sign * dz > 0)
    distal = in_slab & ~proximal
    fixed_n = int(np.count_nonzero(in_slab))
    proximal_n = int(np.count_nonzero(proximal))
    distal_n = int(np.count_nonzero(distal))
    if proximal_n + distal_n != fixed_n:  # Defensive invariant.
        raise AssertionError("proximal and distal masks do not partition core_fix")
    return fixed_n, proximal_n, distal_n


def local_midplane(pdz, in_cylinder, min_phosphates):
    """Return ``(midpoint, thickness, selected_gap, ok)`` for local phosphates.

    The values are independent of the global-midplane sign.  Candidate local
    phosphates are sorted and split at the largest adjacent gap that leaves at
    least ``min_phosphates`` values in both groups.  The lower and upper means
    define a provisional midpoint; assignment is then refined once using that
    midpoint as the boundary.  This deterministic one-dimensional clustering
    handles flat, translated, and strongly dimpled synthetic bilayers.

    ``selected_gap`` is that largest admissible adjacent separation *before*
    midpoint refinement.  It is a diagnostic of the clustering assumption, not
    the P--P thickness.  Midpoint, thickness, and gap retain the input units.
    ``(nan, nan, nan, False)`` is returned when either leaflet cannot meet the
    minimum count.
    """
    pdz = np.asarray(pdz, dtype=float).reshape(-1)
    in_cylinder = np.asarray(in_cylinder, dtype=bool).reshape(-1)
    if pdz.size != in_cylinder.size:
        raise ValueError("pdz and in_cylinder must have identical lengths")
    if min_phosphates < 1:
        raise ValueError("min_phosphates must be >= 1")

    local = pdz[in_cylinder & np.isfinite(pdz)]
    if local.size < 2 * min_phosphates:
        return float("nan"), float("nan"), float("nan"), False

    ordered = np.sort(local)
    splits = np.arange(min_phosphates,
                       ordered.size - min_phosphates + 1, dtype=int)
    if splits.size == 0:
        return float("nan"), float("nan"), float("nan"), False
    gaps = ordered[splits] - ordered[splits - 1]
    selected_index = int(np.argmax(gaps))
    selected_gap = float(gaps[selected_index])
    split = int(splits[selected_index])
    lower = ordered[:split]
    upper = ordered[split:]

    provisional_mid = 0.5 * (float(lower.mean()) + float(upper.mean()))
    lower = local[local < provisional_mid]
    upper = local[local >= provisional_mid]
    if lower.size < min_phosphates or upper.size < min_phosphates:
        return float("nan"), float("nan"), float("nan"), False

    z_lower = float(lower.mean())
    z_upper = float(upper.mean())
    thickness = z_upper - z_lower
    if not np.isfinite(thickness) or thickness <= 0:
        return float("nan"), float("nan"), float("nan"), False
    return 0.5 * (z_upper + z_lower), thickness, selected_gap, True


def normalize_profiles(prof_fixed, prof_adaptive, prof_local, nframes,
                       n_local_ok, radius_nm, edges):
    """Normalize accumulated profile histograms using their exact grid.

    Fixed and local profiles become cylindrical number densities [nm^-3].
    Adaptive values remain mean counts per bin.  All arrays are copied, so the
    caller's raw accumulators remain unchanged.  A wholly undefined local
    profile is represented by NaNs rather than false zeros.
    """
    if nframes < 1:
        raise ValueError("cannot normalize profiles with zero analyzed frames")
    if not 0 <= n_local_ok <= nframes:
        raise ValueError("n_local_ok must be between zero and nframes")
    fixed = np.asarray(prof_fixed, dtype=float).copy()
    adaptive = np.asarray(prof_adaptive, dtype=float).copy()
    local = np.asarray(prof_local, dtype=float).copy()
    if fixed.shape != adaptive.shape or fixed.shape != local.shape:
        raise ValueError("all profile accumulators must have identical shapes")

    bin_volume = cylindrical_bin_volume(radius_nm, edges)
    fixed /= nframes * bin_volume
    adaptive /= nframes
    if n_local_ok:
        local /= n_local_ok * bin_volume
    else:
        local[:] = np.nan
    return fixed, adaptive, local


def validate_proximal_sign(results, proximal_sign, check_min_xi):
    """Verify the declared approach side against measured outer-window xi.

    Central windows are intentionally ignored because side identity is
    ill-conditioned near xi=0.  At least one qualifying outer window is
    required, making the check self-certifying for the PeMIA span.
    """
    if proximal_sign not in (-1, 1):
        raise ValueError("proximal_sign must be -1 or +1")
    if not np.isfinite(check_min_xi) or check_min_xi <= 0:
        raise ValueError("proximal check threshold must be finite and positive")
    outer = [r for r in results if abs(float(r["xi"])) >= check_min_xi]
    if not outer:
        xmax = max((abs(float(r["xi"])) for r in results), default=float("nan"))
        raise RuntimeError(
            f"no window reaches --proximal-check-min-xi {check_min_xi:g} nm "
            f"(largest measured |xi|={xmax:.4f} nm); the approach-side flag "
            "cannot be validated")
    wrong = [r for r in outer if proximal_sign * float(r["xi"]) <= 0]
    if wrong:
        detail = ", ".join(f"{r['label']}:{float(r['xi']):+.4f}" for r in wrong)
        raise RuntimeError(
            f"--proximal-sign {proximal_sign:+d} disagrees with measured outer "
            f"window xi values ({detail}); core_prox/core_dist would be reversed")
    return len(outer)


def validate_args(args):
    """Validate coupled CLI constraints before any trajectory is opened."""
    errors = []
    if not isinstance(args.peptide, str) or not args.peptide.strip():
        errors.append("--peptide must be a non-empty explicit selection")
    if args.stride < 1:
        errors.append("--stride must be >= 1")
    if args.nblocks < 2:
        errors.append("--nblocks must be >= 2")
    if args.min_phosphates < 1:
        errors.append("--min-phosphates must be >= 1")
    if not np.isfinite(args.xi_box_margin) or args.xi_box_margin < 0:
        errors.append("--xi-box-margin must be finite and >= 0")
    if not np.isfinite(args.proximal_check_min_xi) or \
       args.proximal_check_min_xi <= 0:
        errors.append("--proximal-check-min-xi must be finite and > 0")
    if not 0 <= args.table_decimals <= 10:
        errors.append("--table-decimals must be between 0 and 10")
    for option, value in (
            ("--shell-cutoff", args.shell_cutoff),
            ("--radius", args.radius),
            ("--radius-lat", args.radius_lat),
            ("--half-width", args.half_width),
            ("--zmax", args.zmax),
            ("--zbin", args.zbin),
            ("--da-cutoff", args.da_cutoff)):
        if not np.isfinite(value) or value <= 0:
            errors.append(f"{option} must be a finite positive number")
    if np.isfinite(args.zmax) and np.isfinite(args.half_width) and \
       args.zmax <= args.half_width:
        errors.append("--zmax must exceed --half-width")
    if not np.isfinite(args.angle_cutoff) or not 0 < args.angle_cutoff <= 180:
        errors.append("--angle-cutoff must be in (0, 180]")
    if not np.isfinite(args.min_h_charge):
        errors.append("--min-h-charge must be finite")
    for option, value in (("--begin", args.begin), ("--end", args.end)):
        if value is not None and not np.isfinite(value):
            errors.append(f"{option} must be finite when supplied")
    if args.begin is not None and args.end is not None and args.end < args.begin:
        errors.append("--end must be greater than or equal to --begin")
    if errors:
        raise ValueError("; ".join(errors))


def require_analysis_dependencies():
    """Fail with an actionable message when MDAnalysis is unavailable."""
    if _MDA_IMPORT_ERROR is not None:
        raise RuntimeError(
            "MDAnalysis is required for trajectory analysis but could not be "
            f"imported: {_MDA_IMPORT_ERROR}")


def frame_slice(universe, begin_ns, end_ns, stride):
    """Translate a time window in ns into ``(start, stop, step)`` indices.

    Trajectory timestamps are treated as authoritative.  The start boundary is
    inclusive and the end boundary is inclusive at the timestamp level because
    ``searchsorted(..., side='right')`` supplies Python's exclusive stop index.
    """
    times = np.array([ts.time for ts in universe.trajectory]) / 1000.0  # ps -> ns
    universe.trajectory.rewind()
    if times.size == 0:
        sys.exit("trajectory contains no frames")
    if np.any(~np.isfinite(times)) or np.any(np.diff(times) < 0):
        sys.exit("trajectory timestamps must be finite and non-decreasing")
    lo = 0 if begin_ns is None else int(np.searchsorted(times, begin_ns, side="left"))
    hi = times.size if end_ns is None else int(np.searchsorted(times, end_ns, side="right"))
    if hi <= lo:
        sys.exit(f"empty time selection: {begin_ns}-{end_ns} ns "
                 f"(trajectory spans {times[0]:.1f}-{times[-1]:.1f} ns)")
    return lo, hi, stride


def minimum_image(delta, length):
    """Wrap a displacement into the minimum image convention."""
    return delta - length * np.round(delta / length)


def lateral_neighbours(ref_pos, target_pos, cutoff, box):
    """Indices of target atoms within `cutoff` of any reference atom, laterally."""
    if target_pos.shape[0] == 0 or ref_pos.shape[0] == 0:
        return np.empty(0, dtype=int)
    a = ref_pos.copy()
    b = target_pos.copy()
    a[:, 2] = 0.0
    b[:, 2] = 0.0
    pairs = capped_distance(a, b, max_cutoff=cutoff, box=box,
                            return_distances=False)
    if pairs.size == 0:
        return np.empty(0, dtype=int)
    return np.unique(pairs[:, 1])


def index_selection(atomgroup):
    """Compact, unambiguous 'index i j k ...' selection string."""
    return "index " + " ".join(str(i) for i in atomgroup.indices)


# ----------------------------------------------------------------------------
# peptide sanity checking
# ----------------------------------------------------------------------------

def report_peptide(peptide, universe, label, quiet=False):
    """Print residue composition and warn about atoms the selection missed."""
    comp = Counter(peptide.residues.resnames)
    summary = "  ".join(f"{name}x{n}" for name, n in sorted(comp.items()))
    heavy = peptide.select_atoms("prop mass > 1.5").n_atoms
    if not quiet:
        print(f"  peptide: {peptide.n_atoms} atoms ({heavy} heavy), "
              f"{peptide.n_residues} residues")
        print(f"           {summary}")

    try:
        segids = sorted({s for s in peptide.segids if s})
        if segids:
            whole = universe.select_atoms("segid " + " ".join(segids))
            missed = whole - peptide
            if missed.n_atoms:
                lost = Counter(missed.residues.resnames)
                lost_str = ", ".join(f"{k} x{v}" for k, v in sorted(lost.items()))
                print(f"  *** WARNING [{label}]: peptide segment(s) "
                      f"{','.join(segids)} contain {missed.n_atoms} atoms not "
                      f"matched by --peptide: {lost_str}")
                print("      A non-standard residue is probably being dropped. "
                      "This corrupts the COM and therefore xi.")
    except Exception:
        pass


# ----------------------------------------------------------------------------
# hydrogen bonding
# ----------------------------------------------------------------------------

def peptide_hbond_groups(universe, peptide_sel, acceptor_mode, min_h_charge):
    """Identify peptide hydrogens, donors and acceptors explicitly."""
    pep = universe.select_atoms(peptide_sel)
    heavy = pep.select_atoms("prop mass > 1.5")

    hyd = pep.select_atoms("prop mass < 1.5")
    if hyd.n_atoms:
        try:
            hyd = hyd[hyd.charges >= min_h_charge]
        except Exception:
            pass  # topology carries no charges; keep all hydrogens

    polar = heavy.select_atoms("name N* O* S*")

    hyd_set = set(hyd.indices)
    donor_idx, has_h = [], set()
    for atom in polar:
        if {a.index for a in atom.bonded_atoms} & hyd_set:
            donor_idx.append(atom.index)
            has_h.add(atom.index)
    donors = universe.atoms[sorted(donor_idx)]

    if acceptor_mode == "gromacs":
        acceptors = polar
    else:
        keep = [a.index for a in polar
                if a.name[0] in ("O", "S") or a.index not in has_h]
        acceptors = universe.atoms[sorted(keep)]

    return hyd, donors, acceptors


def hbond_timeseries(universe, peptide_sel, water_sel, water_ox, water_hy,
                     start, stop, step, args, verbose):
    """Peptide<->water hydrogen bonds per frame, summed over both directions.

    All three selections go through the constructor. Assigning them as
    attributes after construction does NOT work: MDAnalysis has already guessed
    universe-wide selections by then, and the result is a count of water-water
    hydrogen bonds.
    """
    pep_h, pep_d, pep_a = peptide_hbond_groups(
        universe, peptide_sel, args.acceptor_mode, args.min_h_charge)

    if pep_h.n_atoms == 0 or pep_d.n_atoms == 0 or pep_a.n_atoms == 0:
        sys.exit("peptide donors/hydrogens/acceptors came out empty -- check "
                 "--peptide and that the topology carries charges and bonds")

    wat_o = f"({water_sel}) and name {water_ox}"
    wat_h = f"({water_sel}) and name {water_hy}"

    if verbose:
        print(f"    H-bond groups: hydrogens {pep_h.n_atoms}, "
              f"donors {pep_d.n_atoms}, acceptors {pep_a.n_atoms} "
              f"({args.acceptor_mode} rule)")
        print(f"           donors: {' '.join(sorted(set(pep_d.names)))}")
        print(f"        acceptors: {' '.join(sorted(set(pep_a.names)))}")

    passes = [
        ("peptide donates", index_selection(pep_d), index_selection(pep_h), wat_o),
        ("water donates", wat_o, wat_h, index_selection(pep_a)),
    ]

    total = None
    for name, donors_sel, hydrogens_sel, acceptors_sel in passes:
        hba = HydrogenBondAnalysis(
            universe=universe,
            donors_sel=donors_sel,
            hydrogens_sel=hydrogens_sel,
            acceptors_sel=acceptors_sel,
            d_a_cutoff=args.da_cutoff,
            d_h_a_angle_cutoff=args.angle_cutoff,
            update_selections=False,
        )
        hba.run(start=start, stop=stop, step=step, verbose=False)
        counts = hba.count_by_time().astype(float)
        if verbose:
            print(f"    [{name}] mean = {counts.mean():.1f} per frame")
        total = counts if total is None else total + counts

    ceiling = 5.0 * (pep_d.n_atoms + pep_a.n_atoms)
    if total.mean() > ceiling:
        print(f"  *** WARNING: mean H-bond count {total.mean():.0f} exceeds the "
              f"plausible ceiling {ceiling:.0f} for {pep_d.n_atoms} donors and "
              f"{pep_a.n_atoms} acceptors -- selections are probably wrong.")

    return total


# ----------------------------------------------------------------------------
# geometry
# ----------------------------------------------------------------------------

def geometric_timeseries(universe, peptide, pep_heavy, water_o, lipids,
                         phosphates, start, stop, step, args, edges, label):
    """Per-frame water counts, deformation, xi, and z-resolved profiles."""
    shell_cut = args.shell_cutoff                 # Angstrom
    radius = args.radius * 10.0                   # nm -> Angstrom
    radius_lat = args.radius_lat * 10.0
    half_width = args.half_width * 10.0
    zmax = args.zmax * 10.0
    sign = float(args.proximal_sign)

    series = {k: [] for k in ("shell", "fixed", "adapt", "prox", "dist",
                              "local", "dimple", "thick", "gap", "xi")}
    prof_fixed = np.zeros(edges.size - 1)
    prof_adapt = np.zeros(edges.size - 1)
    prof_local = np.zeros(edges.size - 1)
    nframes = 0
    n_local_ok = 0

    for _ in universe.trajectory[start:stop:step]:
        box = universe.dimensions
        lx, ly, lz = box[0], box[1], box[2]

        pep_com = peptide.center_of_mass(unwrap=True)
        memb_z = lipids.center_of_mass()[2]
        xi_nm = guarded_reaction_coordinate(
            pep_com[2] - memb_z, lz, args.xi_box_margin, label)
        pos = water_o.positions

        dz = minimum_image(pos[:, 2] - memb_z, lz)
        dx = minimum_image(pos[:, 0] - pep_com[0], lx)
        dy = minimum_image(pos[:, 1] - pep_com[1], ly)
        in_cyl = (dx * dx + dy * dy) <= radius * radius

        # ---- first hydration shell ----------------------------------------
        pairs = capped_distance(pep_heavy.positions, pos, max_cutoff=shell_cut,
                                box=box, return_distances=False)
        series["shell"].append(np.unique(pairs[:, 1]).size if pairs.size else 0)

        # ---- globally referenced core, with leaflet split ------------------
        fixed_n, proximal_n, distal_n = partition_core_counts(
            dz, in_cyl, half_width, int(sign))
        series["fixed"].append(fixed_n)
        series["prox"].append(proximal_n)
        series["dist"].append(distal_n)

        # ---- adaptive region ----------------------------------------------
        idx_near = np.flatnonzero(np.abs(dz) <= zmax)
        local_idx = lateral_neighbours(pep_heavy.positions, pos[idx_near],
                                       radius_lat, box)
        idx_adapt = idx_near[local_idx] if local_idx.size else np.empty(0, dtype=int)
        series["adapt"].append(
            int(np.count_nonzero(np.abs(dz[idx_adapt]) <= half_width))
            if idx_adapt.size else 0)

        # ---- local phosphate midplane inside the cylinder ------------------
        ppos = phosphates.positions
        pdz = minimum_image(ppos[:, 2] - memb_z, lz)
        pdx = minimum_image(ppos[:, 0] - pep_com[0], lx)
        pdy = minimum_image(ppos[:, 1] - pep_com[1], ly)
        p_in = (pdx * pdx + pdy * pdy) <= radius * radius
        mid, thick, selected_gap, local_ok = local_midplane(
            pdz, p_in, args.min_phosphates)

        if local_ok:
            dz_loc = dz - mid
            series["local"].append(
                int(np.count_nonzero(in_cyl & (np.abs(dz_loc) <= half_width))))
            series["dimple"].append(mid / 10.0)
            series["thick"].append(thick / 10.0)
            series["gap"].append(selected_gap / 10.0)
            prof_local += np.histogram(dz_loc[in_cyl] / 10.0, bins=edges)[0]
            n_local_ok += 1
        else:
            series["local"].append(np.nan)
            series["dimple"].append(np.nan)
            series["thick"].append(np.nan)
            series["gap"].append(np.nan)

        # ---- profiles and reaction coordinate ------------------------------
        prof_fixed += np.histogram(dz[in_cyl] / 10.0, bins=edges)[0]
        if idx_adapt.size:
            prof_adapt += np.histogram(dz[idx_adapt] / 10.0, bins=edges)[0]
        series["xi"].append(xi_nm)
        nframes += 1

    prof_fixed, prof_adapt, prof_local = normalize_profiles(
        prof_fixed, prof_adapt, prof_local, nframes, n_local_ok,
        args.radius, edges)

    out = {k: np.array(v, dtype=float) for k, v in series.items()}
    return out, prof_fixed, prof_adapt, prof_local, n_local_ok


def write_raw_timeseries(path, series, hbond_series):
    """Write the aligned per-frame audit table, including clustering gap.

    The selected leaflet gap and P--P thickness appear side by side in nm.
    This makes the clustering diagnostic available at full frame resolution
    whenever ``--per-window`` is requested.
    """
    np.savetxt(
        path,
        np.column_stack([
            series["xi"], hbond_series, series["shell"], series["fixed"],
            series["adapt"], series["prox"], series["dist"], series["local"],
            series["dimple"], series["thick"], series["gap"],
        ]),
        header="xi(nm) nHB nWat_5A core_fix core_ada core_prox core_dist "
               "core_loc dimple(nm) thickPP(nm) leafletGap(nm)",
        comments="# ",
    )


def analyse_window(top, trj, label, args, edges, first):
    universe = mda.Universe(top, trj)

    universe.trajectory[0]
    validate_orthorhombic_box(universe.dimensions, label)

    peptide = universe.select_atoms(args.peptide)
    pep_heavy = universe.select_atoms(f"({args.peptide}) and prop mass > 1.5")
    water_o = universe.select_atoms(f"({args.water}) and name {args.water_oxygen}")
    lipids = universe.select_atoms(args.membrane)
    phosphates = universe.select_atoms(f"({args.membrane}) and ({args.phosphate})")

    for name, group in (("peptide", peptide), ("peptide heavy", pep_heavy),
                        ("water oxygen", water_o), ("membrane", lipids),
                        ("phosphate", phosphates)):
        if group.n_atoms == 0:
            sys.exit(f"[{label}] selection '{name}' matched no atoms")

    report_peptide(peptide, universe, label, quiet=not (first or args.verbose))
    if first or args.verbose:
        print(f"  phosphates for the local plane: {phosphates.n_atoms}")

    start, stop, step = frame_slice(universe, args.begin, args.end, args.stride)

    hb = hbond_timeseries(universe, args.peptide, args.water, args.water_oxygen,
                          args.water_hydrogen, start, stop, step, args,
                          first or args.verbose)
    s, pf, pa, pl, n_ok = geometric_timeseries(
        universe, peptide, pep_heavy, water_o, lipids, phosphates,
        start, stop, step, args, edges, label)

    n = validate_timeseries_alignment(hb, s, label)

    if n_ok < n:
        print(f"  note [{label}]: local reference undefined in {n - n_ok}/{n} "
              f"frames (too few phosphates in the cylinder)")

    if args.per_window:
        write_raw_timeseries(f"{args.out}_{label}_raw.dat", s, hb)

    res = {"label": label, "topology": top, "trajectory": trj,
           "xi": float(s["xi"].mean()), "nframes": n,
           "n_local_ok": n_ok,
           "prof_fixed": pf, "prof_adapt": pa, "prof_local": pl}
    res["hb"] = summarize_series(hb, args.nblocks)
    for key in ("shell", "fixed", "adapt", "prox", "dist", "local",
                "dimple", "thick", "gap"):
        res[key] = summarize_series(s[key], args.nblocks)
    res["gap_min"], res["gap_max"] = finite_minmax(s["gap"])
    res["thick_min"], res["thick_max"] = finite_minmax(s["thick"])
    return res


# ----------------------------------------------------------------------------
# output
# ----------------------------------------------------------------------------

DESCRIPTORS = (
    ("hb", "hbond", "Peptide-water hydrogen bonds", "N\\shb\\N", False),
    ("shell", "nwat5A", "First-shell water count", "N\\swater\\N", False),
    ("fixed", "corewat_fixed", "Core water, fixed cylinder", "N\\swater\\N", False),
    ("adapt", "corewat_adaptive", "Core water, adaptive region",
     "N\\swater\\N", False),
    ("prox", "corewat_prox", "Core water, approach side", "N\\swater\\N", False),
    ("dist", "corewat_dist", "Core water, far side", "N\\swater\\N", False),
    ("local", "corewat_local", "Core water, local midplane reference",
     "N\\swater\\N", True),
    ("dimple", "deform_dimple", "Local midplane offset (nm)",
     "\\xD\\f{}z (nm)", True),
    ("thick", "deform_thickPP", "Local P-P distance (nm)",
     "d\\sPP\\N (nm)", True),
    ("gap", "deform_leafletGap", "Selected leaflet-clustering gap (nm)",
     "gap (nm)", True),
)


def write_xvg(path, title, yaxis, rows):
    """Write Grace ``xydy`` data while preserving per-point sample counts.

    ``rows`` contains ``(xi, mean, sem, n)``.  ``n`` is written as a comment
    immediately before its three-column data record so the file remains valid
    ``xydy`` rather than acquiring an unsupported fourth numeric column.
    """
    with open(path, "w") as fh:
        fh.write(f'@    title "{title}"\n')
        fh.write('@    xaxis  label "\\xx\\f{} (nm)"\n')
        fh.write(f'@    yaxis  label "{yaxis}"\n')
        fh.write("@TYPE xydy\n")
        fh.write("# Each data row is preceded by its contributing frame count.\n")
        for xi, mean, sem, nframes in rows:
            fh.write(f"# nframes {int(nframes)}\n")
            fh.write(f"{xi:10.4f} {mean:12.4f} {sem:12.4f}\n")


def write_grid(path, header, centers, results, key):
    """gnuplot splot grid: blocks of 'xi z value', blank line between windows."""
    with open(path, "w") as fh:
        fh.write(f"# {header}\n# xi(nm)   z(nm)   value\n")
        for res in results:
            for zc, val in zip(centers, res[key]):
                fh.write(f"{res['xi']:10.4f} {zc:10.4f} {val:14.5f}\n")
            fh.write("\n")


def _numeric_text(value):
    """Stable compact representation for machine-readable TSV values."""
    value = float(value)
    return f"{value:.10g}" if np.isfinite(value) else "nan"


def _json_float(value):
    """Return a finite float or ``None`` for standards-compliant JSON."""
    value = float(value)
    return value if np.isfinite(value) else None


def _mean_sem_text(mean, sem, decimals):
    """Format one manuscript-table cell without hiding a missing SEM."""
    mean = float(mean)
    sem = float(sem)
    if not np.isfinite(mean):
        return "NA"
    mean_text = f"{mean:.{decimals}f}"
    sem_text = f"{sem:.{decimals}f}" if np.isfinite(sem) else "NA"
    return f"{mean_text} ± {sem_text}"


def write_window_summary(path, results, descriptors=DESCRIPTORS):
    """Write a numeric one-row-per-window TSV for downstream processing."""
    header = ["window", "xi_mean_nm", "nframes", "n_local_ok",
              "local_valid_fraction", "leaflet_gap_min_nm",
              "leaflet_gap_max_nm", "thick_PP_min_nm", "thick_PP_max_nm"]
    for key, _, _, _, _ in descriptors:
        header.extend((f"{key}_mean", f"{key}_sem"))

    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for result in results:
            nframes = int(result["nframes"])
            n_local = int(result["n_local_ok"])
            row = [result["label"], _numeric_text(result["xi"]), nframes,
                   n_local, _numeric_text(n_local / nframes),
                   _numeric_text(result["gap_min"]),
                   _numeric_text(result["gap_max"]),
                   _numeric_text(result["thick_min"]),
                   _numeric_text(result["thick_max"])]
            for key, _, _, _, _ in descriptors:
                row.extend((_numeric_text(result[key][0]),
                            _numeric_text(result[key][1])))
            writer.writerow(row)


def write_word_table(path, results, decimals=3, descriptors=DESCRIPTORS):
    """Write a UTF-8 tab-delimited table ready for Microsoft Word.

    Descriptor columns contain presentation-formatted ``mean ± SEM`` values.
    The file can be opened directly or pasted into Word and converted using
    tabs as separators.  The numeric summary remains the authoritative source
    for recalculation and precision changes.
    """
    header = ["Window", "Mean xi (nm)", "Frames", "Local-valid frames",
              "Local-valid fraction"]
    header.extend(title for _, _, title, _, _ in descriptors)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for result in results:
            nframes = int(result["nframes"])
            n_local = int(result["n_local_ok"])
            row = [result["label"], f"{float(result['xi']):.4f}", nframes,
                   n_local, f"{n_local / nframes:.3f}"]
            row.extend(_mean_sem_text(result[key][0], result[key][1], decimals)
                       for key, _, _, _, _ in descriptors)
            writer.writerow(row)


def build_metadata(args, results, requested_argv, actual_zbin, edges,
                   output_paths, n_outer_checked):
    """Build a JSON-serializable provenance record for all tabulated values."""
    script_path = Path(__file__).resolve()
    script_hash = hashlib.sha256(script_path.read_bytes()).hexdigest()
    command_argv = [str(script_path), *requested_argv]
    windows = []
    for result in results:
        nframes = int(result["nframes"])
        n_local = int(result["n_local_ok"])
        windows.append({
            "label": result["label"],
            "topology": str(Path(result["topology"]).resolve()),
            "trajectory": str(Path(result["trajectory"]).resolve()),
            "xi_mean_nm": float(result["xi"]),
            "nframes": nframes,
            "n_local_ok": n_local,
            "local_valid_fraction": n_local / nframes,
            "local_geometry_nm": {
                "selected_leaflet_gap": {
                    "mean": _json_float(result["gap"][0]),
                    "sem": _json_float(result["gap"][1]),
                    "minimum": _json_float(result["gap_min"]),
                    "maximum": _json_float(result["gap_max"]),
                },
                "phosphate_thickness": {
                    "mean": _json_float(result["thick"][0]),
                    "sem": _json_float(result["thick"][1]),
                    "minimum": _json_float(result["thick_min"]),
                    "maximum": _json_float(result["thick_max"]),
                },
            },
        })
    return {
        "schema": "pemia_desolvation_metadata_v2",
        "analysis_revision": ANALYSIS_REVISION,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "command_argv": command_argv,
        "command_shell": shlex.join(command_argv),
        "arguments": vars(args).copy(),
        "software": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "MDAnalysis": getattr(mda, "__version__", "unavailable"),
        },
        "script": {"path": str(script_path), "sha256": script_hash},
        "histogram": {
            "zmin_nm": float(edges[0]),
            "zmax_nm": float(edges[-1]),
            "nbins": int(edges.size - 1),
            "requested_zbin_nm": float(args.zbin),
            "actual_zbin_nm": float(actual_zbin),
        },
        "uncertainty": {
            "method": "SEM of contiguous block means",
            "requested_nblocks": int(args.nblocks),
            "nominal_degrees_of_freedom": int(args.nblocks - 1),
            "note": "All-NaN local blocks are omitted after temporal partitioning.",
        },
        "proximal_sign_validation": {
            "declared_sign": int(args.proximal_sign),
            "minimum_abs_xi_nm": float(args.proximal_check_min_xi),
            "outer_windows_checked": int(n_outer_checked),
        },
        "outputs": {name: str(Path(path).resolve())
                    for name, path in output_paths.items()},
        "windows": windows,
    }


def write_metadata(path, metadata):
    """Write deterministic, human-readable UTF-8 JSON metadata."""
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(metadata, fh, indent=2, sort_keys=True, ensure_ascii=False,
                  allow_nan=False)
        fh.write("\n")


# ----------------------------------------------------------------------------

def build_parser():
    """Build the command-line parser without opening analysis dependencies."""
    p = argparse.ArgumentParser(
        description="PeMIA desolvation analysis across umbrella sampling windows.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--version", action="version",
                   version=f"%(prog)s {ANALYSIS_REVISION}")

    p.add_argument("-l", "--list", required=True,
                   help="text file of windows: '<topology> <trajectory> [label]' per line")
    p.add_argument("-o", "--out", required=True, help="output prefix")

    p.add_argument("--peptide", required=True,
                   help="explicit peptide selection, e.g. 'segid PROA'; mandatory "
                        "because the 'protein' keyword can omit non-standard residues")
    p.add_argument("--water", default="resname TIP3 SOL",
                   help="water selection")
    p.add_argument("--water-oxygen", default="OH2 OW O", dest="water_oxygen",
                   help="water oxygen atom names")
    p.add_argument("--water-hydrogen", default="H1 H2 HW1 HW2", dest="water_hydrogen",
                   help="water hydrogen atom names")
    p.add_argument("--membrane", default="resname POPC POPE POPG PVCL2 PAICL2 CHL1",
                   help="membrane selection used for the COM reference")
    p.add_argument("--phosphate", default="name P P1 P3", dest="phosphate",
                   help="phosphorus atoms defining leaflet planes; P1/P3 cover "
                        "the two cardiolipin phosphates")
    p.add_argument("--min-phosphates", type=int, default=3, dest="min_phosphates",
                   help="minimum phosphates per leaflet inside the cylinder for the "
                        "local reference to be defined")
    p.add_argument("--proximal-sign", type=int, default=1, choices=[1, -1],
                   dest="proximal_sign",
                   help="sign of z on the side the peptide approaches from")
    p.add_argument("--proximal-check-min-xi", type=float, default=4.7,
                   dest="proximal_check_min_xi",
                   help="minimum absolute measured xi used to validate the "
                        "declared approach side, in nm")
    p.add_argument("--xi-box-margin", type=float, default=0.5,
                   dest="xi_box_margin",
                   help="safety margin inside the z half-box for raw xi, in nm")

    p.add_argument("-b", "--begin", type=float, default=None,
                   help="start time in ns; omitted means trajectory start")
    p.add_argument("-e", "--end", type=float, default=None,
                   help="end time in ns; omitted means trajectory end")
    p.add_argument("--stride", type=int, default=1, help="frame stride")

    p.add_argument("--shell-cutoff", type=float, default=5.0, dest="shell_cutoff",
                   help="first-shell cutoff in Angstrom")
    p.add_argument("--radius", type=float, default=1.5,
                   help="fixed cylinder radius in nm")
    p.add_argument("--radius-lat", type=float, default=1.0, dest="radius_lat",
                   help="adaptive per-atom lateral radius in nm")
    p.add_argument("--half-width", type=float, default=1.0, dest="half_width",
                   help="core half-width in nm")
    p.add_argument("--zmax", type=float, default=3.0,
                   help="half range of the z profiles in nm")
    p.add_argument("--zbin", type=float, default=0.1,
                   help="requested z-profile bin width in nm")

    p.add_argument("--da-cutoff", type=float, default=3.5, dest="da_cutoff",
                   help="H-bond donor-acceptor cutoff in Angstrom")
    p.add_argument("--angle-cutoff", type=float, default=150.0, dest="angle_cutoff",
                   help="H-bond D-H...A angle cutoff in degrees")
    p.add_argument("--acceptor-mode", default="chemical",
                   choices=["chemical", "gromacs"], dest="acceptor_mode",
                   help="'chemical': O/S plus N without bonded H; "
                        "'gromacs': all N/O/S, matching gmx hbond")
    p.add_argument("--min-h-charge", type=float, default=0.3, dest="min_h_charge",
                   help="minimum partial charge for a polar hydrogen")

    p.add_argument("--nblocks", type=int, default=5,
                   help="number of contiguous blocks for SEM estimation")
    p.add_argument("--per-window", action="store_true", dest="per_window",
                   help="also dump the raw per-frame time series for each window")
    p.add_argument("--table-decimals", type=int, default=3,
                   dest="table_decimals",
                   help="decimal places in the Word-ready mean +/- SEM table")
    p.add_argument("-v", "--verbose", action="store_true")

    return p


def main(argv=None):
    """Parse arguments, validate invariants, analyze windows, and write outputs."""
    parser = build_parser()
    requested_argv = list(sys.argv[1:] if argv is None else argv)
    args = parser.parse_args(requested_argv)
    try:
        validate_args(args)
        require_analysis_dependencies()
    except (ValueError, RuntimeError) as exc:
        parser.error(str(exc))

    edges, actual_zbin = symmetric_bin_edges(args.zmax, args.zbin)
    centers = 0.5 * (edges[:-1] + edges[1:])
    if not np.isclose(actual_zbin, args.zbin, rtol=1e-12, atol=1e-12):
        print(f"note: requested --zbin {args.zbin:.12g} nm gives "
              f"{edges.size - 1} symmetric bins; using actual width "
              f"{actual_zbin:.12g} nm for coordinates and density normalization")

    windows = read_window_list(args.list)
    results = []
    for i, (top, trj, label) in enumerate(windows, 1):
        print(f"[{i}/{len(windows)}] {label}: {trj}")
        results.append(analyse_window(top, trj, label, args, edges, first=(i == 1)))

    results.sort(key=lambda r: r["xi"])
    n_outer_checked = validate_proximal_sign(
        results, args.proximal_sign, args.proximal_check_min_xi)

    output_paths = {}
    for key, suffix, title, yaxis, uses_local_n in DESCRIPTORS:
        path = f"{args.out}_{suffix}.xvg"
        rows = [(r["xi"], r[key][0], r[key][1],
                 r["n_local_ok"] if uses_local_n else r["nframes"])
                for r in results]
        write_xvg(path, title, yaxis, rows)
        output_paths[suffix] = path

    fixed_grid = f"{args.out}_zprof_fixed.dat"
    adaptive_grid = f"{args.out}_zprof_adaptive.dat"
    local_grid = f"{args.out}_zprof_local.dat"
    write_grid(fixed_grid,
               f"water density (nm^-3) vs global midplane, cylinder "
               f"R = {args.radius} nm, dz = {actual_zbin:.12g} nm",
               centers, results, "prof_fixed")
    write_grid(adaptive_grid,
               f"mean water count per bin within {args.radius_lat} nm (lateral) "
               f"of any peptide heavy atom, dz = {actual_zbin:.12g} nm",
               centers, results, "prof_adapt")
    write_grid(local_grid,
               f"water density (nm^-3) vs LOCAL phosphate midplane, "
               f"cylinder R = {args.radius} nm, dz = {actual_zbin:.12g} nm",
               centers, results, "prof_local")
    output_paths.update({
        "zprof_fixed": fixed_grid,
        "zprof_adaptive": adaptive_grid,
        "zprof_local": local_grid,
    })

    summary_path = f"{args.out}_window_summary.tsv"
    word_path = f"{args.out}_word_table.tsv"
    meta_path = f"{args.out}_meta.json"
    write_window_summary(summary_path, results)
    write_word_table(word_path, results, args.table_decimals)
    output_paths.update({
        "window_summary": summary_path,
        "word_table": word_path,
        "metadata": meta_path,
    })
    if args.per_window:
        for result in results:
            output_paths[f"raw_{result['label']}"] = (
                f"{args.out}_{result['label']}_raw.dat")

    metadata = build_metadata(
        args, results, requested_argv, actual_zbin, edges,
        output_paths, n_outer_checked)
    write_metadata(meta_path, metadata)

    print(f"\nwrote {len(DESCRIPTORS)} .xvg + 3 profile grids + numeric TSV + "
          f"Word-ready TSV + metadata with prefix '{args.out}' "
          f"({len(results)} windows)")


if __name__ == "__main__":
    main()
