"""Publication-oriented position-ACF and running-diffusion figures."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np

from ..errors import DependencyError
from .types import ACFDiagnosticConfig, ACFDiagnosticRun, RegionDiagnostic


REGION_COLORS = {
    "core": "#9B2F2F",
    "surface": "#D17A00",
    "solvent": "#176B87",
}

# Okabe-Ito plus two related high-contrast colors.  Four or five time blocks
# remain distinguishable in print without implying that they are umbrella
# window identities.
BLOCK_COLORS = (
    "#0072B2", "#E69F00", "#009E73", "#CC79A7",
    "#56B4E9", "#D55E00", "#6A3D9A", "#666666",
)


def _matplotlib():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise DependencyError(
            "ACF plots require matplotlib; install matplotlib or use --no-plots"
        ) from exc
    return plt


def _block_statistics(region: RegionDiagnostic) -> tuple[float, float]:
    values = np.asarray(
        [block.diffusion_cm2_s for block in region.blocks], dtype=float)
    values = values[np.isfinite(values) & (values > 0)]
    if values.size == 0:
        return float("nan"), float("nan")
    sem = (float(np.std(values, ddof=1) / np.sqrt(values.size))
           if values.size > 1 else float("nan"))
    return float(np.mean(values)), sem


def _running_limits(region: RegionDiagnostic, show_full_series: bool
                    ) -> tuple[float, float] | None:
    """Robust log limits using only the part that contributes to each D."""
    maximum_lag = max(float(block.curve.lag_ps[-1])
                      for block in region.blocks)
    if show_full_series:
        maximum_lag = max(maximum_lag, float(region.full_curve.lag_ps[-1]))
    minimum_lag = max(10.0 * region.dt_fs / 1000.0, maximum_lag * 0.002)
    samples = []
    items = [
        (block.curve, block.cutoff_last_lag_ps) for block in region.blocks]
    if show_full_series:
        items.append((region.full_curve, region.full_cutoff_last_lag_ps))
    for curve, cutoff_lag_ps in items:
        mask = ((curve.lag_ps >= minimum_lag)
                & (curve.lag_ps <= cutoff_lag_ps)
                & np.isfinite(curve.running_diffusion_cm2_s)
                & (curve.running_diffusion_cm2_s > 0))
        samples.extend(curve.running_diffusion_cm2_s[mask])
    if not samples:
        return None
    values = np.asarray(samples, dtype=float)
    low, high = np.nanpercentile(values, (0.5, 99.5))
    endpoint_values = [block.diffusion_cm2_s for block in region.blocks]
    if show_full_series:
        endpoint_values.append(region.full_diffusion_cm2_s)
    endpoint_values = np.asarray(endpoint_values, dtype=float)
    endpoint_values = endpoint_values[
        np.isfinite(endpoint_values) & (endpoint_values > 0)]
    if endpoint_values.size:
        low = min(low, float(np.min(endpoint_values)))
        high = max(high, float(np.max(endpoint_values)))
    if not np.isfinite(low) or not np.isfinite(high) or low <= 0:
        return None
    if high <= low:
        low, high = low / 2.0, high * 2.0
    return low / 1.7, high * 1.7


def _time_label(start_time_ps: float, end_time_ps: float) -> str:
    return f"{start_time_ps / 1000.0:g}–{end_time_ps / 1000.0:g} ns"


def _region_title(region: RegionDiagnostic, show_window_label: bool) -> str:
    representative = region.representative
    title = (
        f"{representative.region.capitalize()}: "
        rf"$\xi$={representative.xi_nm:+.3f} nm")
    if show_window_label:
        title += f" ({representative.label})"
    return title


def _focused_lag_limit_ps(region: RegionDiagnostic,
                          maximum_lag_ps: float,
                          show_full_series: bool) -> float:
    """Return a cutoff-focused limit with a small visible post-cutoff margin."""
    cutoffs = [block.cutoff_last_lag_ps for block in region.blocks]
    if show_full_series:
        cutoffs.append(region.full_cutoff_last_lag_ps)
    return min(
        maximum_lag_ps,
        max(0.05 * maximum_lag_ps, 1.08 * max(cutoffs)))


def acf_lag_limit_ps(region: RegionDiagnostic,
                     maximum_lag_ps: float,
                     show_full_series: bool) -> float:
    """Return the displayed ACF lag limit for a regional diagnostic."""
    if region.representative.region.casefold() == "solvent":
        return _focused_lag_limit_ps(
            region, maximum_lag_ps, show_full_series)
    return maximum_lag_ps


def _draw_region(acf_axis, diffusion_axis, region: RegionDiagnostic,
                 config: ACFDiagnosticConfig, *,
                 show_title: bool = True) -> None:
    color = REGION_COLORS.get(region.representative.region, "#355C7D")
    post_cutoff_label_available = True
    for index, block in enumerate(region.blocks):
        block_color = BLOCK_COLORS[index % len(BLOCK_COLORS)]
        x = block.curve.lag_ps / 1000.0
        cutoff_index = int(np.searchsorted(
            block.curve.lag_ps, block.cutoff_last_lag_ps, side="right") - 1)
        cutoff_index = min(max(cutoff_index, 0), x.size - 1)
        label = _time_label(block.start_time_ps, block.end_time_ps)
        if not block.cutoff_reached:
            label += " (cutoff not reached)"
        diffusion_axis.plot(
            x[:cutoff_index + 1],
            block.curve.running_diffusion_cm2_s[:cutoff_index + 1],
            color=block_color, lw=1.15,
            ls="-" if block.cutoff_reached else "--")
        acf_axis.plot(
            x[:cutoff_index + 1],
            block.curve.normalized_pacf[:cutoff_index + 1],
            color=block_color, lw=1.15,
            ls="-" if block.cutoff_reached else "--", label=label)
        marker = "o" if block.cutoff_reached else "s"
        marker_face = block_color if block.cutoff_reached else "none"
        acf_axis.plot(
            x[cutoff_index], block.curve.normalized_pacf[cutoff_index],
            marker=marker, ms=4.2, color=block_color,
            markerfacecolor=marker_face, markeredgewidth=0.9, ls="none")
        diffusion_axis.plot(
            block.cutoff_last_lag_ps / 1000.0, block.diffusion_cm2_s,
            marker=marker, ms=4.2, color=block_color,
            markerfacecolor=marker_face, markeredgewidth=0.9, ls="none")
        if block.cutoff_reached and cutoff_index < x.size - 1:
            acf_axis.plot(
                x[cutoff_index:], block.curve.normalized_pacf[cutoff_index:],
                color=block_color, lw=0.85, alpha=0.25, ls=":",
                label=("post-cutoff (excluded from D)"
                       if post_cutoff_label_available else None))
            post_cutoff_label_available = False

    if config.plot_full_series:
        full = region.full_curve
        full_x = full.lag_ps / 1000.0
        full_index = int(np.searchsorted(
            full.lag_ps, region.full_cutoff_last_lag_ps, side="right") - 1)
        full_index = min(max(full_index, 0), full_x.size - 1)
        acf_axis.plot(
            full_x[:full_index + 1],
            full.normalized_pacf[:full_index + 1],
            color="0.12", lw=1.8, label="full selected series")
        diffusion_axis.plot(
            full_x[:full_index + 1],
            full.running_diffusion_cm2_s[:full_index + 1],
            color="0.12", lw=1.8, label="full selected series")
        if region.full_cutoff_reached and full_index < full_x.size - 1:
            acf_axis.plot(
                full_x[full_index:], full.normalized_pacf[full_index:],
                color="0.12", lw=1.0, alpha=0.22, ls=":")

    mean, sem = _block_statistics(region)
    if np.isfinite(mean) and mean > 0:
        diffusion_axis.axhline(
            mean, color=color, lw=1.15, ls="--", label="block mean")
        if np.isfinite(sem) and mean - sem > 0:
            diffusion_axis.axhspan(
                mean - sem, mean + sem, color=color, alpha=0.12,
                linewidth=0, label="block mean ± SEM")

    acf_axis.axhline(0, color="0.25", lw=0.65)
    acf_axis.axhline(
        y=config.pacf_cutoff, color="0.35", lw=0.9, ls="--",
        label=f"cutoff {config.pacf_cutoff:g}")

    all_acf = [block.curve.normalized_pacf for block in region.blocks]
    maximum_lag_ps = max(float(block.curve.lag_ps[-1])
                         for block in region.blocks)
    if config.plot_full_series:
        all_acf.append(region.full_curve.normalized_pacf)
        maximum_lag_ps = max(
            maximum_lag_ps, float(region.full_curve.lag_ps[-1]))
    minimum = min(float(np.nanmin(values)) for values in all_acf)
    acf_axis.set_ylim(min(-0.15, minimum - 0.04), 1.05)
    diffusion_maximum_lag_ps = _focused_lag_limit_ps(
        region, maximum_lag_ps, config.plot_full_series)
    acf_maximum_lag_ps = acf_lag_limit_ps(
        region, maximum_lag_ps, config.plot_full_series)
    acf_axis.set_xlim(0, acf_maximum_lag_ps / 1000.0)
    diffusion_axis.set_xlim(0, diffusion_maximum_lag_ps / 1000.0)
    diffusion_axis.set_yscale("log")
    limits = _running_limits(region, config.plot_full_series)
    if limits is not None:
        diffusion_axis.set_ylim(*limits)
    acf_axis.set_xlabel("lag time (ns)")
    acf_axis.set_ylabel(r"normalized position ACF, $C_z(t)/C_z(0)$")
    diffusion_axis.set_xlabel("lag time (ns)")
    diffusion_axis.set_ylabel(r"running $D_{PACF}$ (cm$^2$ s$^{-1}$)")
    acf_axis.grid(alpha=0.17, linewidth=0.5)
    diffusion_axis.grid(alpha=0.17, linewidth=0.5, which="both")
    if show_title:
        acf_axis.set_title(
            _region_title(region, config.plot_window_labels),
            loc="left", fontsize=10)


def _atomic_figure(fig, path: Path, image_format: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    try:
        fig.savefig(temporary, format=image_format, dpi=300,
                    bbox_inches="tight")
        temporary.replace(path)
    finally:
        if temporary.exists():
            temporary.unlink()


def plot_combined(path: str | Path, run: ACFDiagnosticRun,
                  image_format: str) -> None:
    """Write a three-region, six-panel diagnostic overview."""
    plt = _matplotlib()
    fig, axes = plt.subplots(
        len(run.regions), 2, figsize=(10.4, 3.2 * len(run.regions)),
        constrained_layout=True, squeeze=False)
    for row, region in enumerate(run.regions):
        _draw_region(
            axes[row, 0], axes[row, 1], region, run.config)
        if row == 0:
            axes[row, 0].legend(frameon=False, fontsize=7, ncol=2)
            axes[row, 1].legend(frameon=False, fontsize=7, ncol=2)
    title = (
        "Blockwise restrained-coordinate autocorrelation diagnostics\n"
        f"{run.config.nblocks} non-overlapping blocks; "
        f"{run.config.block_max_lag_ps / 1000.0:g} ns lag; integration stops "
        rf"at first $C_z(t)/C_z(0)\leq {run.config.pacf_cutoff:g}$")
    if run.config.plot_full_series:
        title += (
            f"; full-series curve shown to "
            f"{run.config.full_max_lag_ps / 1000.0:g} ns")
    fig.suptitle(title, fontsize=11)
    try:
        _atomic_figure(fig, Path(path), image_format)
    finally:
        plt.close(fig)


def plot_region(path: str | Path, run: ACFDiagnosticRun,
                region: RegionDiagnostic, image_format: str) -> None:
    """Write one two-panel SI-ready regional diagnostic figure."""
    plt = _matplotlib()
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 3.8),
                             constrained_layout=True)
    _draw_region(axes[0], axes[1], region, run.config, show_title=False)
    axes[0].legend(frameon=False, fontsize=7, ncol=2)
    axes[1].legend(frameon=False, fontsize=7, ncol=2)
    mean, sem = _block_statistics(region)
    diffusion_text = (
        rf"block $D$=({mean:.3e} ± {sem:.2e}) cm² s⁻¹"
        if np.isfinite(mean) and np.isfinite(sem)
        else "block diffusion unavailable")
    identity = _region_title(region, run.config.plot_window_labels)
    fig.suptitle(
        f"{identity}; {diffusion_text}",
        fontsize=10.5)
    try:
        _atomic_figure(fig, Path(path), image_format)
    finally:
        plt.close(fig)
