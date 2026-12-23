"""Publication-oriented diagnostic plots for permeability profiles."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np

from ..errors import DependencyError
from .types import PermeabilityResult, PermeabilityRun


def _band(axis, x, quantiles: dict[str, np.ndarray], stem: str,
          color: str) -> None:
    low, high = quantiles.get(f"{stem}_low"), quantiles.get(f"{stem}_high")
    if low is not None and high is not None:
        axis.fill_between(x, low, high, color=color, alpha=0.22,
                          linewidth=0, label="uncertainty interval")


def plot_result(path: str | Path, run: PermeabilityRun,
                result: PermeabilityResult, image_format: str) -> None:
    """Write a four-panel PMF/D/resistance/cumulative figure atomically."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise DependencyError(
            "permeability plots require matplotlib; install matplotlib or use --no-plots") from exc
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    x = result.xi_nm
    q = result.profile_quantiles
    color = "#0B6E99" if result.estimator == "pacf" else "#B24A35"
    fig, axes = plt.subplots(2, 2, figsize=(10.2, 7.6), sharex=True,
                             constrained_layout=True)
    pmf_axis, diffusion_axis, resistance_axis, cumulative_axis = axes.ravel()
    coverage = run.coverage_diagnostics
    lower_extension = float(coverage.get("lower_extension_nm", 0.0))
    upper_extension = float(coverage.get("upper_extension_nm", 0.0))
    diffusion_low = float(coverage.get("diffusion_xi_min_nm", x[0]))
    diffusion_high = float(coverage.get("diffusion_xi_max_nm", x[-1]))
    for axis in axes.ravel():
        if lower_extension > 0:
            axis.axvspan(x[0], diffusion_low, color="#E69F00", alpha=0.10,
                         linewidth=0)
        if upper_extension > 0:
            axis.axvspan(diffusion_high, x[-1], color="#E69F00", alpha=0.10,
                         linewidth=0)

    _band(pmf_axis, x, q, "pmf", color)
    pmf_axis.plot(x, result.pmf_kcal_mol, color=color, lw=1.8, label="point profile")
    pmf_axis.axhline(0, color="0.35", lw=0.7)
    pmf_axis.set_ylabel(r"$W(\xi)$ (kcal mol$^{-1}$)")
    pmf_axis.legend(frameon=False, fontsize=8)

    _band(diffusion_axis, x, q, "diffusion", color)
    diffusion_axis.plot(x, result.diffusion_cm2_s, color=color, lw=1.8)
    if lower_extension > 0 or upper_extension > 0:
        diffusion_axis.plot([], [], color="#E69F00", lw=6, alpha=0.35,
                            label="endpoint-constant D region")
        diffusion_axis.legend(frameon=False, fontsize=8)
    diffusion_axis.set_yscale("log")
    diffusion_axis.set_ylabel(r"$D(\xi)$ (cm$^2$ s$^{-1}$)")

    _band(resistance_axis, x, q, "log10_resistance_density", color)
    resistance_axis.plot(
        x, result.log10_resistance_density_s_cm2, color=color, lw=1.8)
    resistance_axis.axvline(result.dominant_xi_nm, color="0.3", ls="--", lw=0.9,
                            label=f"peak {result.dominant_xi_nm:.2f} nm")
    resistance_axis.set_ylabel(r"log$_{10}$ $r(\xi)$ (s cm$^{-2}$)")
    resistance_axis.set_xlabel(r"$\xi$ (nm; center $\rightarrow$ bulk)")
    resistance_axis.legend(frameon=False, fontsize=8)

    _band(cumulative_axis, x, q, "cumulative", color)
    cumulative_axis.plot(x, result.cumulative_resistance_fraction,
                         color=color, lw=1.8)
    cumulative_axis.axhline(0.5, color="0.45", ls=":", lw=0.8)
    cumulative_axis.axvline(result.cumulative_50_xi_nm,
                            color="0.3", ls="--", lw=0.9)
    cumulative_axis.set_ylim(-0.02, 1.02)
    cumulative_axis.set_ylabel("cumulative resistance fraction")
    cumulative_axis.set_xlabel(r"$\xi$ (nm; center $\rightarrow$ bulk)")

    uncertainty = result.scalar_uncertainty
    interval = ""
    if uncertainty:
        interval = (
            f"; median {uncertainty['permeability_median_cm_s']:.2e} "
            f"[{uncertainty['permeability_low_cm_s']:.2e}, "
            f"{uncertainty['permeability_high_cm_s']:.2e}]")
    status = " — PROVISIONAL QC" if run.provisional else ""
    fig.suptitle(
        f"{result.estimator.upper()} permeability ({run.config.path_mode}){status}\n"
        f"point P = {result.permeability_cm_s:.2e} cm s$^{{-1}}${interval}",
        fontsize=11)
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    try:
        fig.savefig(temporary, format=image_format, dpi=300)
        temporary.replace(path)
    finally:
        plt.close(fig)
        if temporary.exists():
            temporary.unlink()
