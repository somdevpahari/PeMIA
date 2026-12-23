"""Interfacial Na/Cl density and ratio-of-means plugin."""

from __future__ import annotations

import numpy as np

from ..geometry import minimum_image
from ..statistics import ratio_of_means, summarize_series
from .base import FrameContext, PluginResult, WindowResources


class IonPlugin:
    """Measure ions in a membrane-centered slab around the peptide projection.

    This is intentionally named *interfacial recruitment*: the slab excludes
    peptide-associated chloride when the peptide is near bulk and therefore is
    not a peptide-centered three-dimensional counterion-release observable.
    """

    name = "ions"

    def prepare(self, resources: WindowResources) -> None:
        self.resources = resources
        config = resources.config
        self.groups = {
            "Na": resources.select("cations", config.cation),
            "Cl": resources.select("anions", config.anion),
        }
        nframes = resources.frame_indices.size
        self.values = {f"{tag}_{region}": np.zeros(nframes, dtype=float)
                       for tag in self.groups for region in ("near", "far")}

    def sample(self, frame: FrameContext) -> None:
        config, k = self.resources.config, frame.ordinal
        near_area = np.pi * config.near_radius**2
        # The shared frame guard proves this complement is a valid periodic
        # area.  Never clamp invalid geometry into a huge, plausible-looking
        # density.
        far_area = frame.area_nm2 - np.pi * config.far_radius**2
        for tag, group in self.groups.items():
            if group.n_atoms == 0:
                continue
            dx = minimum_image(group.positions[:, 0] - frame.peptide_com[0], frame.lx)
            dy = minimum_image(group.positions[:, 1] - frame.peptide_com[1], frame.ly)
            radial = np.sqrt(dx * dx + dy * dy) / 10.0
            dz = np.abs(minimum_image(
                group.positions[:, 2] - frame.membrane_z, frame.lz)) / 10.0
            interfacial = dz <= config.ion_slab
            self.values[f"{tag}_near"][k] = np.count_nonzero(
                interfacial & (radial <= config.near_radius)) / near_area
            self.values[f"{tag}_far"][k] = np.count_nonzero(
                interfacial & (radial > config.far_radius)) / far_area

    def finalize(self) -> PluginResult:
        config = self.resources.config
        result = PluginResult()
        for key, values in self.values.items():
            result.series[f"ion_interfacial_{key}_density_nm2"] = summarize_series(
                values, config.nblocks)
        for tag in ("Na", "Cl"):
            value, sem, valid = ratio_of_means(
                self.values[f"{tag}_near"], self.values[f"{tag}_far"],
                config.nblocks, require_all=True)
            result.series[f"ion_interfacial_{tag}_near_over_far"] = (value, sem)
            result.diagnostics[f"ionvalid_{tag}_blocks"] = valid
        if config.per_window:
            result.raw.update({f"ion_{key}": value
                               for key, value in self.values.items()})
        return result

    def inspection(self) -> dict[str, object]:
        issues = [f"{tag} selection is empty" for tag, group in self.groups.items()
                  if group.n_atoms == 0]
        return {
            "issues": issues,
            "atom_counts": {
                tag: int(group.n_atoms) for tag, group in self.groups.items()
            },
        }
