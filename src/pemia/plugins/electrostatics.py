"""Environment charge-density, potential, and peptide coupling plugin."""

from __future__ import annotations

import numpy as np

from ..electrostatics import (charge_weighted_coupling, potential_from_density)
from ..errors import GeometryError, SelectionError
from ..geometry import minimum_image, symmetric_edges
from ..mda_support import distance_array
from ..statistics import contiguous_blocks, sem_from_block_values
from .base import FrameContext, PluginResult, WindowResources


class ElectrostaticsPlugin:
    """Recompute rho, psi, and both electrostatic couplings per full run/block."""

    name = "electrostatics"

    def prepare(self, resources: WindowResources) -> None:
        self.resources = resources
        config, universe = resources.config, resources.universe
        self.edges, self.actual_zbin = symmetric_edges(
            config.electrostatics_zmax, config.electrostatics_zbin,
            force_even_bins=True)
        self.z_centres = 0.5 * (self.edges[:-1] + self.edges[1:])
        self.q_peptide = resources.peptide.charges.copy()
        self.q_total = float(self.q_peptide.sum())
        charged = resources.peptide[
            np.abs(resources.peptide.charges) >= config.charged_atom_cutoff]
        self.charged_peptide = charged if charged.n_atoms else resources.peptide
        counter_selection = config.anion if self.q_total > 0 else config.cation
        self.counterions = universe.select_atoms(counter_selection)
        self.n_counterions = int(round(abs(self.q_total)))
        if config.neutralize == "counterions" and \
                self.counterions.n_atoms < self.n_counterions:
            raise SelectionError(
                f"[{resources.window.label}] only {self.counterions.n_atoms} "
                f"counterions are available; {self.n_counterions} are required")
        nframes, nbins = resources.frame_indices.size, self.z_centres.size
        self.frame_blocks = contiguous_blocks(nframes, config.nblocks)
        self.block_of_frame = np.empty(nframes, dtype=int)
        for block_number, indices in enumerate(self.frame_blocks):
            self.block_of_frame[indices] = block_number
        self.rho_sum = np.zeros(nbins, dtype=float)
        self.rho_block_sums = np.zeros((config.nblocks, nbins), dtype=float)
        self.block_occupied = np.zeros((config.nblocks, nbins), dtype=bool)
        self.environment_charge = np.zeros(nframes, dtype=float)
        self.area = np.zeros(nframes, dtype=float)
        self.peptide_z = np.zeros((nframes, resources.peptide.n_atoms), dtype=float)
        self.xi = np.zeros(nframes, dtype=float)

    def sample(self, frame: FrameContext) -> None:
        config, universe, k = self.resources.config, self.resources.universe, frame.ordinal
        self.area[k] = frame.area_nm2
        self.peptide_z[k] = (frame.peptide_positions[:, 2] - frame.membrane_z) / 10.0
        self.xi[k] = frame.xi_nm
        if config.neutralize == "counterions" and self.n_counterions:
            charged_positions = self.charged_peptide.unwrap(
                compound="fragments", inplace=False)
            distances = distance_array(
                self.counterions.positions, charged_positions, box=frame.box)
            nearest = distances.min(axis=1)
            removed = self.counterions[np.argsort(nearest)[:self.n_counterions]]
            environment = universe.atoms - self.resources.peptide - removed
        else:
            environment = universe.atoms - self.resources.peptide
        dz = minimum_image(environment.positions[:, 2] - frame.membrane_z,
                           frame.lz) / 10.0
        if frame.lz / 20.0 > config.electrostatics_zmax:
            raise GeometryError(
                f"[{self.resources.window.label}] frame {frame.frame_index}: "
                f"electrostatics zmax {config.electrostatics_zmax:g} nm does "
                f"not cover half-box {frame.lz / 20.0:.3f} nm")
        charge_counts = np.histogram(dz, bins=self.edges,
                                     weights=environment.charges)[0]
        occupancy = np.histogram(dz, bins=self.edges)[0]
        if int(occupancy.sum()) != environment.n_atoms:
            raise GeometryError(
                f"[{self.resources.window.label}] charge grid dropped "
                f"{environment.n_atoms - int(occupancy.sum())} atoms")
        block = self.block_of_frame[k]
        self.block_occupied[block] |= occupancy > 0
        rho_frame = charge_counts / (frame.area_nm2 * self.actual_zbin)
        self.rho_sum += rho_frame
        self.rho_block_sums[block] += rho_frame
        self.environment_charge[k] = float(environment.charges.sum())

    def _potential(self, rho_sum, indices, occupied):
        """Use a consistent mean density, area and occupancy for one interval."""
        config = self.resources.config
        rho_mean = rho_sum / indices.size
        area_mean = float(self.area[indices].mean())
        rho, raw, even = potential_from_density(
            rho_mean, area_mean, float(self.environment_charge[indices].mean()),
            occupied, self.z_centres, self.actual_zbin,
            config.electrostatics_zmax, config.psi_ref_margin,
            config.neutralize)
        audit = None
        if config.neutralize == "jellium":
            audit = {
                "frames": int(indices.size),
                "occupied_bins": int(np.count_nonzero(occupied)),
                "mean_area_nm2": area_mean,
                "integrated_before_e": float(rho_mean.sum() * area_mean * self.actual_zbin),
                "residual_e": float(rho.sum() * area_mean * self.actual_zbin),
            }
        return rho, raw, even, audit

    def finalize(self) -> PluginResult:
        config = self.resources.config
        all_indices = np.arange(self.resources.frame_indices.size)
        rho, raw, even, full_audit = self._potential(
            self.rho_sum, all_indices, self.block_occupied.any(axis=0))
        used = even if config.use_symmetrized_psi else raw
        u_frames = np.asarray([
            charge_weighted_coupling(self.q_peptide, self.peptide_z[i], used,
                                     self.z_centres)
            for i in all_indices], dtype=float)
        point_frames = self.q_total * np.interp(self.xi, self.z_centres, used)
        u_blocks, point_blocks = [], []
        block_audits = []
        for block_number, indices in enumerate(self.frame_blocks):
            _, block_raw, block_even, audit = self._potential(
                self.rho_block_sums[block_number], indices, self.block_occupied[block_number])
            if audit is not None:
                block_audits.append({"block": block_number, **audit})
            block_used = block_even if config.use_symmetrized_psi else block_raw
            u_blocks.append(float(np.mean([
                charge_weighted_coupling(
                    self.q_peptide, self.peptide_z[i], block_used, self.z_centres)
                for i in indices])))
            point_blocks.append(float(np.mean(
                self.q_total * np.interp(self.xi[indices], self.z_centres, block_used))))
        u_blocks = np.asarray(u_blocks)
        point_blocks = np.asarray(point_blocks)
        result = PluginResult()
        result.series["uelec_1d_zref_eV"] = (
            float(u_frames.mean()), sem_from_block_values(u_blocks))
        result.series["uelec_point_zref_eV"] = (
            float(point_frames.mean()), sem_from_block_values(point_blocks))
        result.profiles.update({
            "electrostatics_z_nm": self.z_centres,
            "rho_env_e_nm3": rho,
            "psi_env_raw_V": raw,
            "psi_env_sym_V": even,
        })
        result.blocks["uelec_1d_eV"] = u_blocks
        result.blocks["uelec_point_eV"] = point_blocks
        mean_area = float(self.area.mean())
        achieved = float(rho.sum() * mean_area * self.actual_zbin)
        result.diagnostics.update({
            "peptide_charge_e": self.q_total,
            "environment_charge_raw_mean_e": float(self.environment_charge.mean()),
            "environment_charge_raw_max_abs_e": float(np.abs(self.environment_charge).max()),
            "environment_charge_achieved_e": achieved,
            "electrostatics_actual_zbin_nm": self.actual_zbin,
            "potential_used": "symmetrized" if config.use_symmetrized_psi else "raw",
            "neutralization": config.neutralize,
        })
        if full_audit is not None:
            result.diagnostics["jellium"] = {
                "convention": "mean_density_on_occupied_bins",
                "full": full_audit,
                "blocks": block_audits,
            }
        if config.per_window:
            result.raw.update({
                "electrostatics_environment_charge_e": self.environment_charge,
                "electrostatics_area_nm2": self.area,
            })
        return result

    def inspection(self) -> dict[str, object]:
        issues = []
        if abs(self.q_total - round(self.q_total)) > 0.01:
            issues.append(
                "peptide net charge is non-integer; selection may cut a residue")
        return {
            "issues": issues,
            "peptide_charge_e": self.q_total,
            "charged_anchor_atoms": int(self.charged_peptide.n_atoms),
            "counterions_available": int(self.counterions.n_atoms),
            "counterions_required": self.n_counterions,
            "profile_bins": int(self.z_centres.size),
            "actual_zbin_nm": float(self.actual_zbin),
            "streamed_density_blocks": len(self.frame_blocks),
        }
