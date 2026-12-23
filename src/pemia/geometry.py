"""Shared periodic geometry and one-dimensional profile helpers."""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from .errors import GeometryError


def minimum_image(delta, length):
    """Place a displacement in ``[-length/2, length/2]`` component-wise."""
    return np.asarray(delta) - length * np.round(np.asarray(delta) / length)


def validate_orthorhombic_box(dimensions, label: str = "window", atol: float = 1e-3) -> None:
    """Reject missing, non-positive, or triclinic unit cells."""
    dims = np.asarray(dimensions, dtype=float).reshape(-1)
    if dims.size < 6 or np.any(~np.isfinite(dims[:6])):
        raise GeometryError(f"[{label}] invalid or missing unit-cell dimensions")
    if np.any(dims[:3] <= 0):
        raise GeometryError(f"[{label}] unit-cell lengths must be positive")
    if not np.allclose(dims[3:6], 90.0, rtol=0.0, atol=atol):
        raise GeometryError(f"[{label}] triclinic boxes are unsupported")


def validate_lateral_radii(
        lx_angstrom: float, ly_angstrom: float,
        radii_nm: Mapping[str, float], label: str = "window",
        frame_index: int | None = None) -> float:
    """Validate periodic circular regions and return their radius limit in nm.

    A Euclidean disk and its ``pi*r^2`` area normalization are unambiguous on
    an orthorhombic periodic plane only while the radius is strictly smaller
    than half of the shortest lateral box length.  The check is frame-local so
    NPT box fluctuations cannot invalidate a radius after the first frame.

    ``radii_nm`` maps a user-facing option name to its configured radius.  An
    empty mapping is valid and still returns the current geometric limit.
    """
    lengths = np.asarray([lx_angstrom, ly_angstrom], dtype=float)
    context = f"[{label}]" + (
        f" frame {int(frame_index)}" if frame_index is not None else "")
    if np.any(~np.isfinite(lengths)) or np.any(lengths <= 0):
        raise GeometryError(
            f"{context}: lateral box lengths must be finite and positive")
    limit_nm = float(0.05 * np.min(lengths))
    malformed = [
        f"{name}={value!r}" for name, value in radii_nm.items()
        if not np.isfinite(value) or value <= 0
    ]
    if malformed:
        raise GeometryError(
            f"{context}: lateral radii must be finite and positive: "
            + ", ".join(malformed))
    invalid = [
        f"{name}={float(value):g} nm" for name, value in radii_nm.items()
        if value >= limit_nm
    ]
    if invalid:
        lx_nm, ly_nm = lengths / 10.0
        raise GeometryError(
            f"{context}: {', '.join(invalid)} must be smaller than the "
            f"periodic lateral radius limit {limit_nm:g} nm "
            f"(Lx={lx_nm:g} nm, Ly={ly_nm:g} nm). The circular region would "
            "overlap its periodic image and pi*r^2 area normalization would "
            "be invalid; reduce the radius or use a larger box")
    return limit_nm


def guarded_reaction_coordinate(raw_delta_angstrom: float, lz_angstrom: float,
                                margin_nm: float, label: str = "window") -> float:
    """Validate the raw peptide--membrane separation before returning nm.

    Checking before wrapping prevents a positive bulk window from silently
    becoming a plausible negative coordinate at the half-box boundary.
    """
    if any(not np.isfinite(x) for x in (raw_delta_angstrom, lz_angstrom, margin_nm)):
        raise GeometryError(f"[{label}] non-finite xi/box geometry")
    if lz_angstrom <= 0 or margin_nm < 0:
        raise GeometryError(f"[{label}] Lz must be positive and xi margin non-negative")
    available = 0.5 * lz_angstrom - 10.0 * margin_nm
    if available <= 0:
        raise GeometryError(f"[{label}] xi margin leaves no usable half-box range")
    if abs(raw_delta_angstrom) >= available:
        raise GeometryError(
            f"[{label}] raw xi={raw_delta_angstrom / 10.0:+.4f} nm reaches the "
            f"guarded half-box limit {available / 10.0:.4f} nm. Keep the "
            "membrane centered/whole in z and the peptide in the intended "
            "periodic image; xi is deliberately not minimum-imaged")
    return float(raw_delta_angstrom / 10.0)


def symmetric_edges(zmax: float, requested_width: float,
                    force_even_bins: bool = False) -> tuple[np.ndarray, float]:
    """Exact symmetric grid and its actual uniform bin width."""
    if not np.isfinite(zmax) or zmax <= 0:
        raise ValueError("zmax must be finite and positive")
    if not np.isfinite(requested_width) or requested_width <= 0:
        raise ValueError("zbin must be finite and positive")
    nbins = max(1, int(np.floor(2.0 * zmax / requested_width + 0.5)))
    if force_even_bins and nbins % 2:
        nbins += 1
    edges = np.linspace(-zmax, zmax, nbins + 1, dtype=float)
    return edges, float(edges[1] - edges[0])


def cylindrical_bin_volume(radius_nm: float, edges) -> float:
    """Return ``pi*r^2*dz`` after validating a uniform grid."""
    if not np.isfinite(radius_nm) or radius_nm <= 0:
        raise ValueError("radius must be finite and positive")
    grid = np.asarray(edges, dtype=float).reshape(-1)
    if grid.size < 2 or np.any(~np.isfinite(grid)):
        raise ValueError("edges must contain at least two finite values")
    widths = np.diff(grid)
    if np.any(widths <= 0) or not np.allclose(widths, widths[0], rtol=1e-12, atol=1e-12):
        raise ValueError("edges must be strictly increasing and uniform")
    return float(np.pi * radius_nm**2 * widths[0])


def partition_core_counts(dz, in_cylinder, half_width: float,
                          proximal_sign: int) -> tuple[int, int, int]:
    """Return fixed, proximal, and distal core-water counts."""
    dz = np.asarray(dz, dtype=float).reshape(-1)
    mask = np.asarray(in_cylinder, dtype=bool).reshape(-1)
    if dz.size != mask.size:
        raise ValueError("dz and in_cylinder must have identical lengths")
    if proximal_sign not in (-1, 1):
        raise ValueError("proximal_sign must be -1 or +1")
    if not np.isfinite(half_width) or half_width <= 0:
        raise ValueError("half_width must be finite and positive")
    core = mask & (np.abs(dz) <= half_width)
    prox = core & (proximal_sign * dz > 0)
    dist = core & ~prox
    counts = tuple(int(np.count_nonzero(x)) for x in (core, prox, dist))
    if counts[1] + counts[2] != counts[0]:
        raise AssertionError("proximal and distal masks must partition the core")
    return counts


def local_midplane(pdz, in_cylinder, min_phosphates: int):
    """Estimate local midplane, P--P thickness, split gap, and validity.

    Phosphate z values are split at the largest admissible adjacent gap that
    leaves at least ``min_phosphates`` atoms on each side, then refined once
    about the provisional midpoint.  Values retain their input length unit.
    """
    values = np.asarray(pdz, dtype=float).reshape(-1)
    mask = np.asarray(in_cylinder, dtype=bool).reshape(-1)
    if values.size != mask.size:
        raise ValueError("pdz and in_cylinder must have identical lengths")
    if min_phosphates < 1:
        raise ValueError("min_phosphates must be >= 1")
    selected = np.sort(values[mask & np.isfinite(values)])
    if selected.size < 2 * min_phosphates:
        return np.nan, np.nan, np.nan, False
    lo = min_phosphates - 1
    hi = selected.size - min_phosphates
    gaps = np.diff(selected)
    candidate = np.arange(lo, hi)
    if candidate.size == 0:
        return np.nan, np.nan, np.nan, False
    split = int(candidate[np.argmax(gaps[candidate])])
    gap = float(gaps[split])
    lower, upper = selected[:split + 1], selected[split + 1:]
    mid = 0.5 * (float(lower.mean()) + float(upper.mean()))
    lower, upper = selected[selected < mid], selected[selected >= mid]
    if lower.size < min_phosphates or upper.size < min_phosphates:
        return np.nan, np.nan, np.nan, False
    lower_mean, upper_mean = float(lower.mean()), float(upper.mean())
    thickness = upper_mean - lower_mean
    if not np.isfinite(thickness) or thickness <= 0:
        return np.nan, np.nan, np.nan, False
    return 0.5 * (lower_mean + upper_mean), thickness, gap, True


def dihedral(p0, p1, p2, p3) -> float:
    """Signed dihedral in degrees for four points already made whole."""
    p0, p1, p2, p3 = map(lambda x: np.asarray(x, dtype=float), (p0, p1, p2, p3))
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    norm = np.linalg.norm(b1)
    if norm <= 0:
        return float("nan")
    axis = b1 / norm
    v = b0 - np.dot(b0, axis) * axis
    w = b2 - np.dot(b2, axis) * axis
    return float(np.degrees(np.arctan2(np.dot(np.cross(axis, v), w), np.dot(v, w))))
