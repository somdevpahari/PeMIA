"""Lipid mole-fraction enrichment plugin with strict block validity."""

from __future__ import annotations

import numpy as np

from ..geometry import minimum_image
from ..selections import one_atom_per_residue
from ..statistics import demixing_ratio_of_mean_mole_fractions
from .base import FrameContext, PluginResult, WindowResources


class DemixingPlugin:
    """Count one reference atom per lipid and compare near/far composition."""

    name = "demixing"

    def prepare(self, resources: WindowResources) -> None:
        self.resources = resources
        config, universe = resources.config, resources.universe
        self.lipid_reference = {}
        self.membrane_species = sorted(
            {residue.resname for residue in resources.membrane.residues})
        for resname in self.membrane_species:
            reference = config.chol_ref if resname == config.chol_resname else config.phosphate
            group = universe.select_atoms(f"resname {resname} and ({reference})")
            if group.n_atoms:
                self.lipid_reference[resname] = universe.atoms[one_atom_per_residue(group)]
        nframes = resources.frame_indices.size
        self.counts = {
            region: {name: np.zeros(nframes, dtype=float)
                     for name in self.lipid_reference}
            for region in ("near", "far", "near_prox", "far_prox")
        }

    def sample(self, frame: FrameContext) -> None:
        config, k = self.resources.config, frame.ordinal
        for resname, group in self.lipid_reference.items():
            dx = minimum_image(group.positions[:, 0] - frame.peptide_com[0], frame.lx)
            dy = minimum_image(group.positions[:, 1] - frame.peptide_com[1], frame.ly)
            radial = np.sqrt(dx * dx + dy * dy) / 10.0
            leaflet = np.sign(minimum_image(
                group.positions[:, 2] - frame.membrane_z, frame.lz))
            proximal = leaflet * config.proximal_sign > 0
            self.counts["near"][resname][k] = np.count_nonzero(
                radial <= config.near_radius)
            self.counts["far"][resname][k] = np.count_nonzero(
                radial > config.far_radius)
            self.counts["near_prox"][resname][k] = np.count_nonzero(
                proximal & (radial <= config.near_radius))
            self.counts["far_prox"][resname][k] = np.count_nonzero(
                proximal & (radial > config.far_radius))

    def finalize(self) -> PluginResult:
        config = self.resources.config
        result = PluginResult()
        mappings = (
            ("all", self.counts["near"], self.counts["far"]),
            ("prox", self.counts["near_prox"], self.counts["far_prox"]),
        )
        for tag, near, far in mappings:
            estimates = demixing_ratio_of_mean_mole_fractions(
                near, far, config.nblocks, require_all=True)
            for resname, (value, sem, valid) in estimates.items():
                result.series[f"demix_{tag}_{resname}"] = (value, sem)
                result.diagnostics[f"demixvalid_{tag}_{resname}_blocks"] = valid
        result.diagnostics["lipid_species"] = sorted(self.lipid_reference)
        if config.per_window:
            for region, species in self.counts.items():
                for resname, values in species.items():
                    result.raw[f"demix_count_{region}_{resname}"] = values
        return result

    def inspection(self) -> dict[str, object]:
        missing = sorted(set(self.membrane_species) - set(self.lipid_reference))
        return {
            "issues": (["no lipid reference species were constructed"]
                       if not self.lipid_reference else [])
                      + (["missing reference atoms for: " + ", ".join(missing)]
                         if missing else []),
            "lipid_reference_atoms": {
                name: int(group.n_atoms)
                for name, group in sorted(self.lipid_reference.items())
            }
        }
