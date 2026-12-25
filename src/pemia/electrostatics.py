"""Pure one-dimensional charge-density and electrostatic coupling methods."""

from __future__ import annotations

import numpy as np


POISSON_V = 1.602176634e-19 * 1e9 / 8.8541878128e-12
KCAL_PER_VOLT_PER_CHARGE = 96485.332 / 4184.0


def poisson_potential(rho, dz: float) -> np.ndarray:
    """Discrete double integration of ``d2 psi/dz2 = -rho/eps0`` in volts."""
    rho = np.asarray(rho, dtype=float).reshape(-1)
    if not np.isfinite(dz) or dz <= 0:
        raise ValueError("dz must be finite and positive")
    if rho.size < 3:
        raise ValueError("rho must contain at least three bins")
    return -POISSON_V * np.cumsum(np.cumsum(rho) * dz) * dz


def symmetrize(values) -> np.ndarray:
    """Even part of an array sampled on a symmetric grid."""
    values = np.asarray(values, dtype=float).reshape(-1)
    return 0.5 * (values + values[::-1])


def reference_to_outer_region(psi, z_centres, zmax: float,
                              margin: float = 0.5) -> np.ndarray:
    """Set the additive potential constant by the outermost grid region."""
    psi = np.asarray(psi, dtype=float).reshape(-1)
    z_centres = np.asarray(z_centres, dtype=float).reshape(-1)
    if psi.size != z_centres.size:
        raise ValueError("psi and z_centres must have identical lengths")
    if not np.isfinite(margin) or margin <= 0:
        raise ValueError("margin must be finite and positive")
    mask = np.abs(z_centres) > zmax - margin
    if not np.any(mask):
        raise ValueError("outer reference region contains no bins")
    return psi - float(np.nanmean(psi[mask]))


def charge_weighted_coupling(charges, z, psi_grid, z_grid) -> float:
    """Return ``sum_i q_i psi(z_i)`` in e*V using linear interpolation."""
    charges = np.asarray(charges, dtype=float).reshape(-1)
    z = np.asarray(z, dtype=float).reshape(-1)
    if charges.size != z.size:
        raise ValueError("charges and z must have identical lengths")
    return float(np.sum(charges * np.interp(z, z_grid, psi_grid)))


def neutralizing_background(rho, dz: float, mode: str, net_charge: float,
                            area_nm2: float, occupied) -> np.ndarray:
    """Neutralize a mean density over the bins occupied in its own interval.

    The grid has uniform slab width. A uniform background on the occupied
    bins therefore subtracts their arithmetic mean density. The atom charge
    and area arguments remain available for compatibility and validation.
    """
    rho = np.asarray(rho, dtype=float).reshape(-1)
    if mode not in ("counterions", "jellium", "none"):
        raise ValueError("mode must be counterions, jellium or none")
    if mode != "jellium":
        return rho.copy()
    occupied = np.asarray(occupied, dtype=bool).reshape(-1)
    if occupied.size != rho.size:
        raise ValueError("occupied mask must match rho")
    if (not occupied.any() or not np.isfinite([area_nm2, dz]).all()
            or area_nm2 <= 0 or dz <= 0):
        raise ValueError("jellium requires occupied bins and finite positive area and dz")
    if not np.isfinite(rho).all() or not np.isfinite(net_charge):
        raise ValueError("jellium requires finite density and charge")
    if np.any(rho[~occupied] != 0):
        raise ValueError("jellium density must be zero outside the occupied bins")
    corrected = rho.copy()
    # Each frame has already been divided by its own area. Using the
    # average atom charge divided by average area would lose that weighting.
    corrected[occupied] -= rho[occupied].mean()
    return corrected


def potential_from_density(rho_mean, area_mean: float, net_mean: float,
                           occupied, z_centres, dz: float, zmax: float,
                           reference_margin: float, mode: str):
    """Return corrected density plus raw and even referenced potentials."""
    corrected = neutralizing_background(
        rho_mean, dz, mode, net_mean, area_mean, occupied)
    unreferenced = poisson_potential(corrected, dz)
    raw = reference_to_outer_region(
        unreferenced, z_centres, zmax, reference_margin)
    even = reference_to_outer_region(
        symmetrize(unreferenced), z_centres, zmax, reference_margin)
    return corrected, raw, even

