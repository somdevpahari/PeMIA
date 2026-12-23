"""Numerically stable resistance integration and coordinate preparation."""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from scipy.special import logsumexp

from ..errors import ConfigurationError


R_KCAL_MOL_K = 0.00198720425864083
NM_TO_CM = 1.0e-7
LOG_MAX_FLOAT = math.log(np.finfo(float).max)
LOG_MIN_SUBNORMAL = math.log(np.nextafter(0.0, 1.0))


@dataclass(frozen=True)
class ProfileCalculation:
    """Stable result of one PMF/diffusion profile integration."""

    log_resistance_density: np.ndarray
    log10_resistance_density: np.ndarray
    resistance_density: np.ndarray
    cumulative_fraction: np.ndarray
    log_resistance: float
    log10_resistance: float
    resistance: float
    log10_permeability: float
    permeability: float


def _safe_exp(log_value: float) -> float:
    if log_value > LOG_MAX_FLOAT:
        return float("inf")
    if log_value < LOG_MIN_SUBNORMAL:
        return 0.0
    return float(math.exp(log_value))


def energy_factor_to_kcal(unit: str) -> float:
    """Return the conversion factor from a supported energy unit to kcal/mol."""
    normalized = unit.strip().lower()
    if normalized == "kcal":
        return 1.0
    if normalized == "kj":
        return 1.0 / 4.184
    raise ConfigurationError(f"unsupported PMF energy unit {unit!r}")


def resolve_pmf_sign(raw_xi: np.ndarray, diffusion_xi: np.ndarray,
                     requested: str) -> tuple[str, np.ndarray, np.ndarray]:
    """Apply an explicit sign or choose the sign with uniquely better coverage."""
    raw_xi = np.asarray(raw_xi, dtype=float)
    diffusion_xi = np.asarray(diffusion_xi, dtype=float)
    choices = {"as-is": raw_xi, "negate": -raw_xi}
    if requested not in {"auto", *choices}:
        raise ConfigurationError(f"invalid PMF x sign mode {requested!r}")
    if requested == "auto":
        low, high = float(diffusion_xi.min()), float(diffusion_xi.max())
        scores = {}
        for name, values in choices.items():
            inside = int(np.count_nonzero((values >= low) & (values <= high)))
            overlap = max(0.0, min(float(values.max()), high)
                          - max(float(values.min()), low))
            scores[name] = (inside, overlap)
        ranked = sorted(scores, key=scores.get, reverse=True)
        best, second = ranked
        if (scores[best][0] == scores[second][0]
                and np.isclose(scores[best][1], scores[second][1], atol=1.0e-12)):
            raise ConfigurationError(
                "PMF sign is ambiguous from coordinate overlap; choose "
                "--pmf-x-sign as-is or negate explicitly")
        requested = best
    transformed = choices[requested]
    order = np.argsort(transformed)
    sorted_xi = transformed[order]
    if np.any(np.diff(sorted_xi) <= 0):
        raise ConfigurationError("transformed PMF coordinates are not strictly increasing")
    return requested, sorted_xi, order


def zero_pmf_profiles(xi_nm: np.ndarray, profiles_kcal_mol: np.ndarray,
                      mode: str, bulk_min_nm: float) -> tuple[np.ndarray, np.ndarray]:
    """Reference every PMF profile independently and return removed offsets."""
    profiles = np.asarray(profiles_kcal_mol, dtype=float)
    one_dimensional = profiles.ndim == 1
    if one_dimensional:
        profiles = profiles[None, :]
    if profiles.ndim != 2 or profiles.shape[1] != np.asarray(xi_nm).size:
        raise ConfigurationError("PMF profile array does not match its coordinate grid")
    if mode == "bulk":
        mask = np.asarray(xi_nm) >= bulk_min_nm
        if not np.any(mask):
            raise ConfigurationError(
                f"PMF grid has no point at xi >= bulk-min {bulk_min_nm:g} nm")
        offsets = np.mean(profiles[:, mask], axis=1)
    elif mode == "right":
        offsets = profiles[:, -1]
    elif mode == "left":
        offsets = profiles[:, 0]
    elif mode == "none":
        offsets = np.zeros(profiles.shape[0], dtype=float)
    else:
        raise ConfigurationError(f"invalid PMF zero-reference mode {mode!r}")
    result = profiles - offsets[:, None]
    return (result[0] if one_dimensional else result), offsets


def select_integration_grid(
        pmf_xi_nm: np.ndarray,
        diffusion_xi_nm: np.ndarray,
        xi_min_nm: float | None,
        xi_max_nm: float | None,
        coverage_policy: str,
        max_pmf_gap_nm: float,
        max_diffusion_gap_nm: float) -> tuple[np.ndarray, np.ndarray, tuple[str, ...]]:
    """Select PMF grid points and reject extrapolation or hidden internal gaps."""
    x = np.asarray(pmf_xi_nm, dtype=float)
    dx = np.asarray(diffusion_xi_nm, dtype=float)
    requested_low = float(x.min()) if xi_min_nm is None else float(xi_min_nm)
    requested_high = float(x.max()) if xi_max_nm is None else float(xi_max_nm)
    if requested_low >= requested_high:
        raise ConfigurationError("xi-min must be smaller than xi-max")
    mask = (x >= requested_low) & (x <= requested_high)
    if np.count_nonzero(mask) < 2:
        raise ConfigurationError("requested interval contains fewer than two PMF grid points")
    messages: list[str] = []
    diffusion_low, diffusion_high = float(dx.min()), float(dx.max())
    selected = x[mask]
    if selected[0] < diffusion_low or selected[-1] > diffusion_high:
        if coverage_policy == "strict":
            raise ConfigurationError(
                "diffusion profile does not cover the requested PMF interval: "
                f"PMF {selected[0]:.6g}..{selected[-1]:.6g} nm versus "
                f"D {diffusion_low:.6g}..{diffusion_high:.6g} nm")
        if coverage_policy != "overlap":
            raise ConfigurationError(f"invalid coverage policy {coverage_policy!r}")
        original = (float(selected[0]), float(selected[-1]))
        mask &= (x >= diffusion_low) & (x <= diffusion_high)
        selected = x[mask]
        if selected.size < 2:
            raise ConfigurationError("PMF and diffusion profiles have insufficient overlap")
        messages.append(
            "integration interval was trimmed to PMF/diffusion overlap "
            f"({original[0]:.6g}..{original[1]:.6g} -> "
            f"{selected[0]:.6g}..{selected[-1]:.6g} nm)")
    if np.max(np.diff(selected)) > max_pmf_gap_nm + 1.0e-12:
        raise ConfigurationError(
            f"PMF grid has an internal gap larger than {max_pmf_gap_nm:g} nm")
    segment_mask = (dx[:-1] < selected[-1]) & (dx[1:] > selected[0])
    relevant_gaps = np.diff(dx)[segment_mask]
    if relevant_gaps.size and np.max(relevant_gaps) > max_diffusion_gap_nm + 1.0e-12:
        raise ConfigurationError(
            "diffusion profile has an internal gap larger than "
            f"{max_diffusion_gap_nm:g} nm inside the integration interval")
    return selected, mask, tuple(messages)


def interpolate_diffusion(source_xi_nm: np.ndarray, values_cm2_s: np.ndarray,
                          target_xi_nm: np.ndarray, method: str) -> np.ndarray:
    """Interpolate positive diffusion without extrapolation."""
    source_x = np.asarray(source_xi_nm, dtype=float)
    target_x = np.asarray(target_xi_nm, dtype=float)
    values = np.asarray(values_cm2_s, dtype=float)
    one_dimensional = values.ndim == 1
    if one_dimensional:
        values = values[None, :]
    if values.ndim != 2 or values.shape[1] != source_x.size:
        raise ConfigurationError("diffusion values do not match their coordinate grid")
    if target_x[0] < source_x[0] or target_x[-1] > source_x[-1]:
        raise ConfigurationError("diffusion interpolation would require extrapolation")
    if np.any(~np.isfinite(values)) or np.any(values <= 0):
        raise ConfigurationError("diffusion interpolation requires finite positive values")
    if method == "log-linear":
        interpolated = np.asarray([
            np.exp(np.interp(target_x, source_x, np.log(row))) for row in values])
    elif method == "linear":
        interpolated = np.asarray([
            np.interp(target_x, source_x, row) for row in values])
    else:
        raise ConfigurationError(f"invalid diffusion interpolation method {method!r}")
    if np.any(interpolated <= 0) or np.any(~np.isfinite(interpolated)):
        raise ConfigurationError("interpolated diffusion is non-positive or non-finite")
    return interpolated[0] if one_dimensional else interpolated


def integrate_resistance(xi_nm: np.ndarray, pmf_kcal_mol: np.ndarray,
                         diffusion_cm2_s: np.ndarray, temperature_K: float,
                         path_factor: float) -> ProfileCalculation:
    """Evaluate ISD resistance in log space using trapezoidal quadrature."""
    xi = np.asarray(xi_nm, dtype=float)
    pmf = np.asarray(pmf_kcal_mol, dtype=float)
    diffusion = np.asarray(diffusion_cm2_s, dtype=float)
    if not (xi.ndim == pmf.ndim == diffusion.ndim == 1
            and xi.size == pmf.size == diffusion.size and xi.size >= 2):
        raise ConfigurationError("xi, PMF, and diffusion must be equal 1-D arrays")
    if temperature_K <= 0 or not np.isfinite(temperature_K):
        raise ConfigurationError("temperature must be finite and >0 K")
    if path_factor <= 0 or not np.isfinite(path_factor):
        raise ConfigurationError("path factor must be finite and >0")
    if np.any(np.diff(xi) <= 0) or np.any(~np.isfinite(pmf)):
        raise ConfigurationError("integration grid/PMF is non-finite or unordered")
    if np.any(~np.isfinite(diffusion)) or np.any(diffusion <= 0):
        raise ConfigurationError("diffusion must be finite and positive")
    beta = 1.0 / (R_KCAL_MOL_K * temperature_K)
    log_density = beta * pmf - np.log(diffusion)
    dz_cm = np.diff(xi) * NM_TO_CM
    log_segments = (np.log(dz_cm / 2.0)
                    + np.logaddexp(log_density[:-1], log_density[1:]))
    log_half_resistance = float(logsumexp(log_segments))
    log_resistance = log_half_resistance + math.log(path_factor)
    increments = np.exp(log_segments - log_half_resistance)
    cumulative = np.concatenate(([0.0], np.cumsum(increments)))
    cumulative[-1] = 1.0
    log10_resistance = log_resistance / math.log(10.0)
    log10_permeability = -log10_resistance
    with np.errstate(over="ignore"):
        resistance_density = np.exp(log_density)
    return ProfileCalculation(
        log_resistance_density=log_density,
        log10_resistance_density=log_density / math.log(10.0),
        resistance_density=resistance_density,
        cumulative_fraction=cumulative,
        log_resistance=log_resistance,
        log10_resistance=log10_resistance,
        resistance=_safe_exp(log_resistance),
        log10_permeability=log10_permeability,
        permeability=_safe_exp(-log_resistance))


def coordinate_at_fraction(xi_nm: np.ndarray, cumulative: np.ndarray,
                           fraction: float) -> float:
    """Linearly locate a cumulative-resistance quantile."""
    index = int(np.searchsorted(cumulative, fraction, side="left"))
    if index <= 0:
        return float(xi_nm[0])
    if index >= len(cumulative):
        return float(xi_nm[-1])
    c0, c1 = float(cumulative[index - 1]), float(cumulative[index])
    x0, x1 = float(xi_nm[index - 1]), float(xi_nm[index])
    if c1 <= c0:
        return x1
    return x0 + (fraction - c0) * (x1 - x0) / (c1 - c0)
