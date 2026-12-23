"""Peptide hydration, membrane-core water, and local-deformation plugin."""

from __future__ import annotations

import numpy as np

from ..geometry import (cylindrical_bin_volume, local_midplane, minimum_image,
                        partition_core_counts, symmetric_edges)
from ..mda_support import capped_distance
from ..selections import require_group
from ..statistics import finite_minmax, summarize_series
from .base import FrameContext, PluginResult, WindowResources


def lateral_neighbours(reference_positions, target_positions, cutoff_angstrom,
                       box) -> np.ndarray:
    """Indices of targets laterally within a cutoff of any reference atom."""
    if len(target_positions) == 0 or len(reference_positions) == 0:
        return np.asarray([], dtype=int)
    first = np.array(reference_positions, copy=True)
    second = np.array(target_positions, copy=True)
    first[:, 2] = 0.0
    second[:, 2] = 0.0
    pairs = capped_distance(first, second, max_cutoff=cutoff_angstrom, box=box,
                            return_distances=False)
    return (np.unique(pairs[:, 1]) if pairs.size else np.asarray([], dtype=int))


class DesolvationPlugin:
    """Implement the validated rev2 water and local-midplane definitions."""

    name = "desolvation"

    _SERIES = {
        "shell": "desolv_nwat_shell",
        "fixed": "desolv_core_fixed",
        "adaptive": "desolv_core_adaptive",
        "proximal": "desolv_core_proximal",
        "distal": "desolv_core_distal",
        "local": "desolv_core_local",
        "dimple": "deform_dimple",
        "thickness": "deform_thickPP",
        "gap": "deform_leafletGap",
    }

    def prepare(self, resources: WindowResources) -> None:
        self.resources = resources
        config = resources.config
        universe = resources.universe
        self.peptide_heavy = require_group(
            resources.select("peptide_heavy", f"({config.peptide}) and prop mass > 1.5"),
            "peptide heavy atoms", resources.window.label)
        self.water_oxygen = require_group(
            resources.select("water_oxygen", f"({config.water}) and name {config.water_oxygen}"),
            "water oxygen", resources.window.label)
        self.phosphates = require_group(
            resources.select("phosphorus", f"({config.membrane}) and ({config.phosphate})"),
            "membrane phosphorus", resources.window.label)
        self.edges, self.actual_zbin = symmetric_edges(
            config.desolvation_zmax, config.desolvation_zbin)
        nframes = resources.frame_indices.size
        self.values = {name: np.full(nframes, np.nan, dtype=float)
                       for name in self._SERIES}
        self.fixed_profile = np.zeros(self.edges.size - 1, dtype=float)
        self.adaptive_profile = np.zeros(self.edges.size - 1, dtype=float)
        self.local_profile = np.zeros(self.edges.size - 1, dtype=float)
        self.local_valid = 0

    def sample(self, frame: FrameContext) -> None:
        config, k = self.resources.config, frame.ordinal
        water_positions = self.water_oxygen.positions
        dz = minimum_image(water_positions[:, 2] - frame.membrane_z, frame.lz)
        dx = minimum_image(water_positions[:, 0] - frame.peptide_com[0], frame.lx)
        dy = minimum_image(water_positions[:, 1] - frame.peptide_com[1], frame.ly)
        radius_angstrom = config.cylinder_radius * 10.0
        in_cylinder = dx * dx + dy * dy <= radius_angstrom**2

        pairs = capped_distance(
            self.peptide_heavy.positions, water_positions,
            max_cutoff=config.shell_cutoff * 10.0, box=frame.box,
            return_distances=False)
        self.values["shell"][k] = np.unique(pairs[:, 1]).size if pairs.size else 0

        fixed, proximal, distal = partition_core_counts(
            dz, in_cylinder, config.core_half_width * 10.0, config.proximal_sign)
        self.values["fixed"][k] = fixed
        self.values["proximal"][k] = proximal
        self.values["distal"][k] = distal

        candidate = np.flatnonzero(np.abs(dz) <= config.desolvation_zmax * 10.0)
        nearby = lateral_neighbours(
            self.peptide_heavy.positions, water_positions[candidate],
            config.adaptive_radius * 10.0, frame.box)
        adaptive = candidate[nearby] if nearby.size else np.asarray([], dtype=int)
        self.values["adaptive"][k] = (
            int(np.count_nonzero(np.abs(dz[adaptive]) <= config.core_half_width * 10.0))
            if adaptive.size else 0)

        phosphorus_positions = self.phosphates.positions
        pdz = minimum_image(phosphorus_positions[:, 2] - frame.membrane_z, frame.lz)
        pdx = minimum_image(phosphorus_positions[:, 0] - frame.peptide_com[0], frame.lx)
        pdy = minimum_image(phosphorus_positions[:, 1] - frame.peptide_com[1], frame.ly)
        p_local = pdx * pdx + pdy * pdy <= radius_angstrom**2
        mid, thickness, gap, valid = local_midplane(
            pdz, p_local, config.min_phosphates)
        if valid:
            local_dz = dz - mid
            self.values["local"][k] = int(np.count_nonzero(
                in_cylinder & (np.abs(local_dz) <= config.core_half_width * 10.0)))
            self.values["dimple"][k] = mid / 10.0
            self.values["thickness"][k] = thickness / 10.0
            self.values["gap"][k] = gap / 10.0
            self.local_profile += np.histogram(
                local_dz[in_cylinder] / 10.0, bins=self.edges)[0]
            self.local_valid += 1

        self.fixed_profile += np.histogram(
            dz[in_cylinder] / 10.0, bins=self.edges)[0]
        if adaptive.size:
            self.adaptive_profile += np.histogram(
                dz[adaptive] / 10.0, bins=self.edges)[0]

    def finalize(self) -> PluginResult:
        config = self.resources.config
        nframes = self.resources.frame_indices.size
        volume = cylindrical_bin_volume(config.cylinder_radius, self.edges)
        result = PluginResult()
        for local_name, stable_name in self._SERIES.items():
            result.series[stable_name] = summarize_series(
                self.values[local_name], config.nblocks)
        result.profiles.update({
            "desolvation_z_nm": 0.5 * (self.edges[:-1] + self.edges[1:]),
            "desolvation_fixed_density_nm3": self.fixed_profile / (nframes * volume),
            "desolvation_adaptive_count_per_bin": self.adaptive_profile / nframes,
            "desolvation_local_density_nm3": (
                self.local_profile / (self.local_valid * volume)
                if self.local_valid else np.full(self.local_profile.shape, np.nan)),
        })
        gap_min, gap_max = finite_minmax(self.values["gap"])
        thick_min, thick_max = finite_minmax(self.values["thickness"])
        result.diagnostics.update({
            "desolvation_actual_zbin_nm": self.actual_zbin,
            "local_midplane_valid_frames": int(self.local_valid),
            "local_midplane_invalid_frames": int(nframes - self.local_valid),
            "leaflet_gap_min_nm": gap_min,
            "leaflet_gap_max_nm": gap_max,
            "thickness_min_nm": thick_min,
            "thickness_max_nm": thick_max,
        })
        if config.per_window:
            result.raw.update({f"desolvation_{key}": value
                               for key, value in self.values.items()})
        return result

    def inspection(self) -> dict[str, object]:
        return {
            "issues": [],
            "peptide_heavy_atoms": int(self.peptide_heavy.n_atoms),
            "water_oxygens": int(self.water_oxygen.n_atoms),
            "phosphorus_atoms": int(self.phosphates.n_atoms),
            "profile_bins": int(self.edges.size - 1),
            "actual_zbin_nm": float(self.actual_zbin),
        }
