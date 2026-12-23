"""Per-residue ARG/LYS phosphate coordination plugin."""

from __future__ import annotations

import numpy as np

from ..coordination import classify_coordination
from ..mda_support import capped_distance
from ..selections import phosphate_groups
from ..statistics import summarize_series
from .base import FrameContext, PluginResult, WindowResources


class CoordinationPlugin:
    """Classify cationic side-chain contacts for every analyzed frame."""

    name = "coordination"

    def prepare(self, resources: WindowResources) -> None:
        self.resources = resources
        universe, config = resources.universe, resources.config
        _, oxygen_indices, self.oxygen_owner = resources.shared(
            "phosphate_groups",
            lambda: phosphate_groups(
                universe, config.membrane, config.phosphate))
        self.phosphate_oxygens = (universe.atoms[oxygen_indices]
                                  if oxygen_indices.size else universe.atoms[[]])
        self.side_chains = []
        for resname, names in (("ARG", "NE NH1 NH2"), ("LYS", "NZ")):
            residues = universe.select_atoms(
                f"({config.peptide}) and resname {resname}").residues
            for residue in residues:
                group = residue.atoms.select_atoms(f"name {names}")
                if group.n_atoms:
                    self.side_chains.append(
                        (f"{resname}{residue.resid}", resname, group))
        self.states = {name: [] for name, _, _ in self.side_chains}

    def sample(self, frame: FrameContext) -> None:
        cutoff = self.resources.config.salt_cutoff * 10.0
        if self.phosphate_oxygens.n_atoms:
            positions = self.phosphate_oxygens.positions
            oxygen_indices = self.phosphate_oxygens.indices
            for name, resname, group in self.side_chains:
                pairs = capped_distance(group.positions, positions,
                                        max_cutoff=cutoff, box=frame.box,
                                        return_distances=False)
                if pairs.size:
                    state = classify_coordination(
                        group.indices[pairs[:, 0]], oxygen_indices[pairs[:, 1]],
                        self.oxygen_owner)
                    if resname == "LYS" and state == "bidentate":
                        state = "mono"
                else:
                    state = "none"
                self.states[name].append(state)
        else:
            for name, _, _ in self.side_chains:
                self.states[name].append("none")

    def finalize(self) -> PluginResult:
        nblocks = self.resources.config.nblocks
        nframes = self.resources.frame_indices.size
        result = PluginResult()
        for name, resname, _ in self.side_chains:
            states = np.asarray(self.states[name])
            for state in ("bidentate", "mono", "none"):
                if resname == "LYS" and state == "bidentate":
                    continue
                result.series[f"coord_{name}_{state}"] = summarize_series(
                    (states == state).astype(float), nblocks)
        for resname, state in (("ARG", "bidentate"), ("ARG", "mono"),
                               ("LYS", "mono")):
            members = [name for name, rn, _ in self.side_chains if rn == resname]
            if not members:
                continue
            total = np.zeros(nframes, dtype=float)
            for name in members:
                total += (np.asarray(self.states[name]) == state).astype(float)
            result.series[f"coord_total_{resname}_{state}"] = summarize_series(
                total, nblocks)
        result.diagnostics["cationic_side_chains"] = [
            {"name": name, "resname": resname} for name, resname, _ in self.side_chains]
        return result

    def inspection(self) -> dict[str, object]:
        issues = []
        if self.phosphate_oxygens.n_atoms == 0:
            issues.append("no phosphate oxygens were assigned")
        if not self.side_chains:
            issues.append("no ARG/LYS cationic side chains were selected")
        return {
            "issues": issues,
            "phosphate_oxygens": int(self.phosphate_oxygens.n_atoms),
            "cationic_side_chains": [
                {"name": name, "resname": resname, "nitrogens": int(group.n_atoms)}
                for name, resname, group in self.side_chains
            ],
        }
