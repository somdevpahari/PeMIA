"""Shared hydrogen-bond plugin used by desolvation and xi-resolved outputs."""

from __future__ import annotations

import numpy as np

from ..errors import SelectionError
from ..hydrogen_bonds import count_hbonds
from ..selections import phosphate_groups, polar_acceptors, polar_donor_pairs
from ..statistics import summarize_series
from .base import FrameContext, PluginResult, WindowResources


class HydrogenBondPlugin:
    """Count both peptide-donor and peptide-acceptor directions once per frame."""

    name = "hbonds"

    def prepare(self, resources: WindowResources) -> None:
        self.resources = resources
        universe, config = resources.universe, resources.config
        self.full_families = "hbonds" in resources.selected_analyses

        donor_indices, hydrogen_indices = polar_donor_pairs(
            resources.peptide, config.min_h_charge)
        acceptor_indices = polar_acceptors(
            resources.peptide, config.acceptor_mode, donor_indices)
        self.peptide_donors = universe.atoms[donor_indices]
        self.peptide_hydrogens = universe.atoms[hydrogen_indices]
        self.peptide_acceptors = universe.atoms[acceptor_indices]
        if self.peptide_donors.n_atoms == 0 or self.peptide_acceptors.n_atoms == 0:
            raise SelectionError(
                f"[{resources.window.label}] peptide donor or acceptor set is empty; "
                "the topology must contain bonds and masses")

        water = resources.select("water", config.water)
        water_oxygen = resources.select(
            "water_oxygen", f"({config.water}) and name {config.water_oxygen}")
        water_d, water_h = polar_donor_pairs(water)
        allowed_water_hydrogens = set(config.water_hydrogen.split())
        keep_all_water_hydrogens = bool(
            allowed_water_hydrogens & {"*", "all", "ALL"})
        if water_h.size and allowed_water_hydrogens and not keep_all_water_hydrogens:
            keep = np.isin(universe.atoms[water_h].names,
                           sorted(allowed_water_hydrogens))
            water_d, water_h = water_d[keep], water_h[keep]
        self.families = [(
            "water", water_oxygen, universe.atoms[water_d], universe.atoms[water_h])]

        if self.full_families:
            _, phosphate_oxygen_indices, _ = resources.shared(
                "phosphate_groups",
                lambda: phosphate_groups(
                    universe, config.membrane, config.phosphate))
            membrane_d, membrane_h = polar_donor_pairs(resources.membrane)
            lipid_donors = universe.atoms[membrane_d]
            lipid_hydrogens = universe.atoms[membrane_h]
            lipid_oxygen = resources.select(
                "lipid_oxygen", f"({config.membrane}) and name O*")
            carbonyl = resources.select(
                "carbonyl_oxygen", f"({config.membrane}) and ({config.carbonyl_o})")
            phosphate = (universe.atoms[phosphate_oxygen_indices]
                         if phosphate_oxygen_indices.size else universe.atoms[[]])
            self.families.extend([
                ("lipid", lipid_oxygen, lipid_donors, lipid_hydrogens),
                ("phosphate", phosphate, lipid_donors, lipid_hydrogens),
                ("carbonyl", carbonyl, lipid_donors, lipid_hydrogens),
            ])

        nframes = resources.frame_indices.size
        self.values = {f"{name}_{direction}": np.zeros(nframes, dtype=float)
                       for name, *_ in self.families
                       for direction in ("pepdon", "pepacc")}

    def sample(self, frame: FrameContext) -> None:
        config = self.resources.config
        donor_positions = self.peptide_donors.positions
        hydrogen_positions = self.peptide_hydrogens.positions
        acceptor_positions = self.peptide_acceptors.positions
        cutoff = config.hbond_da_cutoff * 10.0
        for family, family_acceptors, family_donors, family_hydrogens in self.families:
            self.values[f"{family}_pepdon"][frame.ordinal] = count_hbonds(
                donor_positions, hydrogen_positions, family_acceptors.positions,
                frame.box, cutoff, config.hbond_angle_cutoff)
            if family_donors.n_atoms and family_acceptors.n_atoms:
                if family in ("phosphate", "carbonyl"):
                    mask = np.isin(family_donors.indices, family_acceptors.indices)
                    donors, hydrogens = family_donors[mask], family_hydrogens[mask]
                else:
                    donors, hydrogens = family_donors, family_hydrogens
                self.values[f"{family}_pepacc"][frame.ordinal] = count_hbonds(
                    donors.positions, hydrogens.positions, acceptor_positions,
                    frame.box, cutoff, config.hbond_angle_cutoff)

    def finalize(self) -> PluginResult:
        nblocks = self.resources.config.nblocks
        result = PluginResult()
        for family, *_ in self.families:
            donated = self.values[f"{family}_pepdon"]
            accepted = self.values[f"{family}_pepacc"]
            result.series[f"hb_{family}_pepdon"] = summarize_series(donated, nblocks)
            result.series[f"hb_{family}_pepacc"] = summarize_series(accepted, nblocks)
            result.series[f"hb_{family}_total"] = summarize_series(
                donated + accepted, nblocks)
        if self.full_families:
            water = self.values["water_pepdon"] + self.values["water_pepacc"]
            phosphate = (self.values["phosphate_pepdon"]
                         + self.values["phosphate_pepacc"])
            result.series["hb_water_minus_phosphate"] = summarize_series(
                water - phosphate, nblocks)
        if self.resources.config.per_window:
            for key, values in self.values.items():
                result.raw[f"hb_{key}"] = values
        return result

    def inspection(self) -> dict[str, object]:
        issues = []
        for family, acceptors, _, _ in self.families:
            if acceptors.n_atoms == 0:
                issues.append(f"{family} acceptor selection is empty")
        return {
            "issues": issues,
            "full_families": self.full_families,
            "peptide_donor_pairs": int(self.peptide_donors.n_atoms),
            "peptide_unique_donors": int(np.unique(
                self.peptide_donors.indices).size),
            "peptide_acceptors": int(self.peptide_acceptors.n_atoms),
            "families": {
                family: {
                    "acceptors": int(acceptors.n_atoms),
                    "donor_hydrogen_pairs": int(donors.n_atoms),
                }
                for family, acceptors, donors, _ in self.families
            },
        }
