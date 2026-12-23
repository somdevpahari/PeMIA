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
        max_diffusion_gap_nm: float,
        endpoint_tolerance_nm: float = 0.001,
        max_support_extension_nm: float = 0.12,
        ) -> tuple[np.ndarray, np.ndarray, tuple[str, ...]]:
    """Select PMF grid points and reject extrapolation or hidden internal gaps."""
    x = np.asarray(pmf_xi_nm, dtype=float)
    dx = np.asarray(diffusion_xi_nm, dtype=float)
    policies = {"strict", "overlap", "snap", "support-clamp"}
    if coverage_policy not in policies:
        raise ConfigurationError(f"invalid coverage policy {coverage_policy!r}")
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
    lower_extension, upper_extension = endpoint_extension_lengths(selected, dx)
    if lower_extension > 0 or upper_extension > 0:
        if coverage_policy == "strict":
            raise ConfigurationError(
                "diffusion profile does not cover the requested PMF interval: "
                f"PMF {selected[0]:.6g}..{selected[-1]:.6g} nm versus "
                f"D {diffusion_low:.6g}..{diffusion_high:.6g} nm")
        if coverage_policy == "overlap":
            original = (float(selected[0]), float(selected[-1]))
            mask &= (x >= diffusion_low) & (x <= diffusion_high)
            selected = x[mask]
            if selected.size < 2:
                raise ConfigurationError("PMF and diffusion profiles have insufficient overlap")
            messages.append(
                "integration interval was trimmed to PMF/diffusion overlap "
                f"({original[0]:.6g}..{original[1]:.6g} -> "
                f"{selected[0]:.6g}..{selected[-1]:.6g} nm)")
        else:
            limit = (endpoint_tolerance_nm if coverage_policy == "snap"
                     else max_support_extension_nm)
            if max(lower_extension, upper_extension) > limit + 1.0e-12:
                name = ("endpoint tolerance" if coverage_policy == "snap"
                        else "maximum support extension")
                raise ConfigurationError(
                    f"{coverage_policy} requires {lower_extension:.6g} nm lower and "
                    f"{upper_extension:.6g} nm upper endpoint extension, exceeding "
                    f"the {name} of {limit:.6g} nm")
            method = ("nearest-endpoint numerical snap" if coverage_policy == "snap"
                      else "histogram-validated nearest-endpoint constant D")
            messages.append(
                f"{method}: lower extension {lower_extension:.6g} nm, "
                f"upper extension {upper_extension:.6g} nm")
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


def endpoint_extension_lengths(target_xi_nm: np.ndarray,
                               source_xi_nm: np.ndarray) -> tuple[float, float]:
    """Return non-negative lower and upper distances outside a source grid."""
    target = np.asarray(target_xi_nm, dtype=float)
    source = np.asarray(source_xi_nm, dtype=float)
    return (
        max(0.0, float(source[0]) - float(target[0])),
        max(0.0, float(target[-1]) - float(source[-1])),
    )


def interpolate_diffusion(source_xi_nm: np.ndarray, values_cm2_s: np.ndarray,
                          target_xi_nm: np.ndarray, method: str,
                          endpoint_mode: str = "reject") -> np.ndarray:
    """Interpolate positive diffusion with explicit endpoint handling."""
    source_x = np.asarray(source_xi_nm, dtype=float)
    target_x = np.asarray(target_xi_nm, dtype=float)
    values = np.asarray(values_cm2_s, dtype=float)
    one_dimensional = values.ndim == 1
    if one_dimensional:
        values = values[None, :]
    if values.ndim != 2 or values.shape[1] != source_x.size:
        raise ConfigurationError("diffusion values do not match their coordinate grid")
    if endpoint_mode not in {"reject", "constant"}:
        raise ConfigurationError(f"invalid diffusion endpoint mode {endpoint_mode!r}")
    if (endpoint_mode == "reject"
            and (target_x[0] < source_x[0] or target_x[-1] > source_x[-1])):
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


def assess_histogram_support(
        histogram_xi_raw_nm: np.ndarray,
        counts_by_window: np.ndarray,
        pmf_sign_applied: str,
        target_xi_nm: np.ndarray,
        diffusion_xi_nm: np.ndarray,
        min_relative_count: float,
        min_contributors: int) -> dict[str, object]:
    """Verify sampling support for PMF points using endpoint-extended diffusion."""
    raw_x = np.asarray(histogram_xi_raw_nm, dtype=float)
    counts = np.asarray(counts_by_window, dtype=float)
    if (raw_x.ndim != 1 or counts.ndim != 2
            or counts.shape[0] != raw_x.size or counts.shape[1] < 1):
        raise ConfigurationError(
            "WHAM histogram counts must be a bins-by-windows matrix")
    if np.any(~np.isfinite(raw_x)) or np.any(~np.isfinite(counts)):
        raise ConfigurationError("WHAM histogram coordinates/counts must be finite")
    if np.any(counts < 0):
        raise ConfigurationError("WHAM histogram counts must be non-negative")
    if not 0 <= min_relative_count <= 1 or min_contributors < 1:
        raise ConfigurationError("invalid WHAM histogram support thresholds")
    if pmf_sign_applied == "as-is":
        transformed = raw_x
    elif pmf_sign_applied == "negate":
        transformed = -raw_x
    else:
        raise ConfigurationError(
            f"invalid resolved PMF sign for histogram {pmf_sign_applied!r}")
    order = np.argsort(transformed)
    hx = transformed[order]
    counts = counts[order]
    if np.any(np.diff(hx) <= 0):
        raise ConfigurationError(
            "transformed WHAM histogram coordinates are not strictly increasing")
    target = np.asarray(target_xi_nm, dtype=float)
    diffusion = np.asarray(diffusion_xi_nm, dtype=float)
    extended = ((target < diffusion[0] - 1.0e-12)
                | (target > diffusion[-1] + 1.0e-12))
    combined = np.sum(counts, axis=1)
    maximum = float(np.max(combined))
    if maximum <= 0:
        raise ConfigurationError("WHAM histogram contains no positive combined count")
    diagnostics: dict[str, object] = {
        "histogram_bins": int(hx.size),
        "histogram_windows": int(counts.shape[1]),
        "extended_pmf_points": int(np.count_nonzero(extended)),
        "maximum_combined_count": maximum,
        "required_minimum_relative_count": float(min_relative_count),
        "required_minimum_contributors": int(min_contributors),
    }
    if not np.any(extended):
        diagnostics.update({
            "minimum_combined_count_in_extension": None,
            "minimum_relative_count_in_extension": None,
            "minimum_contributors_in_extension": None,
            "maximum_histogram_grid_mismatch_nm": 0.0,
        })
        return diagnostics
    nearest_all = np.asarray(
        [int(np.argmin(np.abs(hx - value))) for value in target], dtype=int)
    all_mismatch = np.abs(hx[nearest_all] - target)
    typical_spacing = float(np.median(np.diff(hx)))
    match_tolerance = max(1.0e-6, 0.51 * typical_spacing)
    if float(np.max(all_mismatch)) > match_tolerance:
        raise ConfigurationError(
            "WHAM histogram grid does not match the selected PMF bins: "
            f"maximum mismatch {float(np.max(all_mismatch)):.6g} nm")
    nearest = nearest_all[extended]
    mismatch = all_mismatch[extended]
    selected_combined = combined[nearest]
    relative = selected_combined / maximum
    contributors = np.count_nonzero(counts[nearest] > 0, axis=1)
    minimum_relative = float(np.min(relative))
    minimum_contributors_found = int(np.min(contributors))
    diagnostics.update({
        "minimum_combined_count_in_extension": float(np.min(selected_combined)),
        "minimum_relative_count_in_extension": minimum_relative,
        "minimum_contributors_in_extension": minimum_contributors_found,
        "maximum_histogram_grid_mismatch_nm": float(np.max(mismatch)),
        "lower_endpoint_combined_count": (
            float(selected_combined[0]) if target[0] < diffusion[0] else None),
        "upper_endpoint_combined_count": (
            float(selected_combined[-1]) if target[-1] > diffusion[-1] else None),
    })
    if minimum_relative + 1.0e-15 < min_relative_count:
        raise ConfigurationError(
            "WHAM histogram support is below the requested threshold in the "
            f"endpoint extension: minimum relative count {minimum_relative:.6g} "
            f"< {min_relative_count:.6g}")
    if minimum_contributors_found < min_contributors:
        raise ConfigurationError(
            "WHAM histogram has too few contributing windows in the endpoint "
            f"extension: minimum {minimum_contributors_found} < {min_contributors}")
    return diagnostics


def endpoint_diffusion_bounds(source_xi_nm: np.ndarray,
                              values_cm2_s: np.ndarray,
                              target_xi_nm: np.ndarray,
                              method: str) -> tuple[np.ndarray, np.ndarray]:
    """Bound endpoint-extended D by the first/last two measured windows."""
    source = np.asarray(source_xi_nm, dtype=float)
    values = np.asarray(values_cm2_s, dtype=float)
    target = np.asarray(target_xi_nm, dtype=float)
    if values.ndim != 1 or source.size != values.size or source.size < 2:
        raise ConfigurationError(
            "endpoint diffusion sensitivity requires >=2 one-dimensional D values")
    primary = interpolate_diffusion(
        source, values, target, method, endpoint_mode="constant")
    low = primary.copy()
    high = primary.copy()
    lower_mask = target < source[0] - 1.0e-12
    upper_mask = target > source[-1] + 1.0e-12
    if np.any(lower_mask):
        low[lower_mask] = float(np.min(values[:2]))
        high[lower_mask] = float(np.max(values[:2]))
    if np.any(upper_mask):
        low[upper_mask] = float(np.min(values[-2:]))
        high[upper_mask] = float(np.max(values[-2:]))
    return low, high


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
