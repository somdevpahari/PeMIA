"""Backbone phi/psi alpha-basin occupancy plugin."""

from __future__ import annotations

import numpy as np

from ..geometry import dihedral
from ..statistics import summarize_series
from .base import FrameContext, PluginResult, WindowResources


class ConformationPlugin:
    """Track the rev6 alpha-basin definition without claiming DSSP structure."""

    name = "conformation"

    def prepare(self, resources: WindowResources) -> None:
        self.resources = resources
        local_index = {int(index): position
                       for position, index in enumerate(resources.peptide.indices)}
        self.backbone = []
        for residue in resources.peptide.residues:
            try:
                n_atom = int(residue.atoms.select_atoms("name N")[0].index)
                ca_atom = int(residue.atoms.select_atoms("name CA")[0].index)
                c_atom = int(residue.atoms.select_atoms("name C")[0].index)
            except IndexError:
                self.backbone = []
                break
            self.backbone.append(
                (local_index[n_atom], local_index[ca_atom], local_index[c_atom]))
        self.values = np.full(resources.frame_indices.size, np.nan, dtype=float)

    def sample(self, frame: FrameContext) -> None:
        if len(self.backbone) < 3:
            return
        count = 0
        for residue_index in range(1, len(self.backbone) - 1):
            n_atom, ca_atom, c_atom = self.backbone[residue_index]
            previous_c = self.backbone[residue_index - 1][2]
            next_n = self.backbone[residue_index + 1][0]
            phi = dihedral(
                frame.peptide_positions[previous_c], frame.peptide_positions[n_atom],
                frame.peptide_positions[ca_atom], frame.peptide_positions[c_atom])
            psi = dihedral(
                frame.peptide_positions[n_atom], frame.peptide_positions[ca_atom],
                frame.peptide_positions[c_atom], frame.peptide_positions[next_n])
            if -160.0 <= phi <= -20.0 and -120.0 <= psi <= 50.0:
                count += 1
        self.values[frame.ordinal] = count / max(len(self.backbone) - 2, 1)

    def finalize(self) -> PluginResult:
        result = PluginResult()
        result.series["alpha_basin"] = summarize_series(
            self.values, self.resources.config.nblocks)
        result.diagnostics["backbone_complete"] = len(self.backbone) >= 3
        if self.resources.config.per_window:
            result.raw["alpha_basin"] = self.values
        return result

    def inspection(self) -> dict[str, object]:
        complete = len(self.backbone) >= 3
        return {
            "issues": ([] if complete else
                       ["backbone N/CA/C selection is incomplete or too short"]),
            "backbone_complete": complete,
            "backbone_residues": len(self.backbone),
            "internal_phi_psi_residues": max(len(self.backbone) - 2, 0),
        }
