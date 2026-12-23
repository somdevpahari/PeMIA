"""Correlated PMF/bootstrap and diffusion/block uncertainty propagation."""

from __future__ import annotations

import math

import numpy as np

from .core import ProfileCalculation, integrate_resistance


def _linear_from_log10(value: float) -> float:
    if value > math.log10(np.finfo(float).max):
        return float("inf")
    if value < math.log10(np.nextafter(0.0, 1.0)):
        return 0.0
    return float(10.0 ** value)


def propagate_uncertainty(
        xi_nm: np.ndarray,
        pmf_profiles_kcal_mol: np.ndarray,
        diffusion_profiles_cm2_s: np.ndarray,
        temperature_K: float,
        path_factor: float,
        confidence: float,
        pmf_is_uncertain: bool,
        diffusion_is_uncertain: bool,
        diffusion_block_ids: tuple[int, ...]) -> tuple[
            tuple[dict, ...], dict[str, float], dict[str, np.ndarray]]:
    """Evaluate the Cartesian ensemble while preserving within-profile covariance."""
    pmfs = np.atleast_2d(np.asarray(pmf_profiles_kcal_mol, dtype=float))
    diffusions = np.atleast_2d(np.asarray(diffusion_profiles_cm2_s, dtype=float))
    calculations: list[ProfileCalculation] = []
    identities: list[tuple[int, int]] = []
    for pmf_index, pmf in enumerate(pmfs):
        for diffusion_index, diffusion in enumerate(diffusions):
            calculations.append(integrate_resistance(
                xi_nm, pmf, diffusion, temperature_K, path_factor))
            identities.append((pmf_index, diffusion_index))
    if not (pmf_is_uncertain or diffusion_is_uncertain):
        return (), {}, {}
    low_probability = (1.0 - confidence) / 2.0
    probabilities = (low_probability, 0.5, 1.0 - low_probability)
    log10_p = np.asarray([value.log10_permeability for value in calculations])
    log10_r = np.asarray([value.log10_resistance for value in calculations])
    p_quantiles = np.quantile(log10_p, probabilities)
    r_quantiles = np.quantile(log10_r, probabilities)
    scalar = {
        "draw_count": float(len(calculations)),
        "confidence": float(confidence),
        "log10_permeability_low": float(p_quantiles[0]),
        "log10_permeability_median": float(p_quantiles[1]),
        "log10_permeability_high": float(p_quantiles[2]),
        "permeability_low_cm_s": _linear_from_log10(float(p_quantiles[0])),
        "permeability_median_cm_s": _linear_from_log10(float(p_quantiles[1])),
        "permeability_high_cm_s": _linear_from_log10(float(p_quantiles[2])),
        "log10_permeability_mean": float(np.mean(log10_p)),
        "permeability_geometric_mean_cm_s": _linear_from_log10(float(np.mean(log10_p))),
        "log10_resistance_low": float(r_quantiles[0]),
        "log10_resistance_median": float(r_quantiles[1]),
        "log10_resistance_high": float(r_quantiles[2]),
    }
    local = np.asarray([value.log10_resistance_density for value in calculations])
    cumulative = np.asarray([value.cumulative_fraction for value in calculations])
    local_q = np.quantile(local, probabilities, axis=0)
    cumulative_q = np.quantile(cumulative, probabilities, axis=0)
    pmf_q = np.quantile(pmfs, probabilities, axis=0)
    diffusion_q = np.quantile(diffusions, probabilities, axis=0)
    profile = {
        "pmf_low": pmf_q[0], "pmf_median": pmf_q[1], "pmf_high": pmf_q[2],
        "diffusion_low": diffusion_q[0],
        "diffusion_median": diffusion_q[1],
        "diffusion_high": diffusion_q[2],
        "log10_resistance_density_low": local_q[0],
        "log10_resistance_density_median": local_q[1],
        "log10_resistance_density_high": local_q[2],
        "cumulative_low": cumulative_q[0],
        "cumulative_median": cumulative_q[1],
        "cumulative_high": cumulative_q[2],
    }
    draws = []
    for (pmf_index, diffusion_index), value in zip(identities, calculations):
        block_id = (diffusion_block_ids[diffusion_index]
                    if diffusion_is_uncertain else None)
        draws.append({
            "pmf_profile": pmf_index if pmf_is_uncertain else None,
            "diffusion_block": block_id,
            "resistance_s_cm": value.resistance,
            "log10_resistance_s_cm": value.log10_resistance,
            "permeability_cm_s": value.permeability,
            "log10_permeability_cm_s": value.log10_permeability,
        })
    return tuple(draws), scalar, profile
