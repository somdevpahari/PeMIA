"""Topology-driven donor, acceptor, phosphate, lipid, and peptide helpers."""

from __future__ import annotations

from collections import Counter, defaultdict
import logging

import numpy as np

from .errors import SelectionError
from .mda_support import capped_distance, require_mdanalysis


def require_group(group, name: str, label: str):
    """Return a non-empty AtomGroup or raise with its semantic role."""
    if group.n_atoms == 0:
        raise SelectionError(f"[{label}] selection for {name!r} matched no atoms")
    return group


def polar_donor_pairs(atomgroup, min_h_charge: float | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Return paired heavy/hydrogen atom indices for every N/O/S--H bond."""
    heavy, hydrogens = [], []
    for atom in atomgroup:
        if atom.mass > 1.5:
            continue
        if min_h_charge is not None:
            try:
                if atom.charge < min_h_charge:
                    continue
            except Exception:  # MDAnalysis raises NoDataError when charges are absent.
                pass
        for bonded in atom.bonded_atoms:
            if bonded.name[:1] in ("N", "O", "S"):
                hydrogens.append(atom.index)
                heavy.append(bonded.index)
                break
    return np.asarray(heavy, dtype=int), np.asarray(hydrogens, dtype=int)


def polar_acceptors(atomgroup, mode: str = "chemical",
                    protonated_indices=None) -> np.ndarray:
    """Return chemically defined acceptors, or the GROMACS-like set.

    When ``protonated_indices`` is supplied, it identifies heavy atoms with a
    hydrogen admitted by the donor rule.  This reproduces desolvation rev2's
    interaction between ``--min-h-charge`` and nitrogen acceptor assignment.
    Omitting it uses all topology-bonded hydrogens, the xi-rev6 convention.
    """
    if mode not in ("chemical", "gromacs"):
        raise ValueError("acceptor mode must be chemical or gromacs")
    protonated = (None if protonated_indices is None else
                  {int(index) for index in np.asarray(
                      protonated_indices, dtype=int).reshape(-1)})
    keep = []
    for atom in atomgroup:
        if atom.mass <= 1.5 or atom.name[:1] not in ("N", "O", "S"):
            continue
        if mode == "gromacs" or atom.name[:1] in ("O", "S"):
            keep.append(atom.index)
        else:
            has_hydrogen = (atom.index in protonated if protonated is not None
                            else any(bonded.mass <= 1.5
                                     for bonded in atom.bonded_atoms))
            if not has_hydrogen:
                keep.append(atom.index)
    return np.asarray(sorted(keep), dtype=int)


def phosphate_groups(universe, membrane_selection: str, phosphate_selection: str):
    """Map each phosphorus to nearby phosphate oxygens without lipid name tables."""
    require_mdanalysis()
    universe.trajectory[0]
    phosphorus = universe.select_atoms(
        f"({membrane_selection}) and ({phosphate_selection})")
    oxygens = universe.select_atoms(f"({membrane_selection}) and name O*")
    if phosphorus.n_atoms == 0 or oxygens.n_atoms == 0:
        return {}, np.asarray([], dtype=int), {}
    pairs = capped_distance(phosphorus.positions, oxygens.positions,
                            max_cutoff=1.7, box=universe.dimensions,
                            return_distances=False)
    groups = defaultdict(list)
    for pi, oi in pairs:
        groups[int(phosphorus.indices[pi])].append(int(oxygens.indices[oi]))
    groups = {p: np.asarray(sorted(set(o)), dtype=int)
              for p, o in groups.items() if len(set(o)) >= 2}
    all_oxygens = (np.concatenate(list(groups.values())) if groups
                   else np.asarray([], dtype=int))
    owner = {int(oxygen): phosphorus_index
             for phosphorus_index, values in groups.items() for oxygen in values}
    return groups, np.sort(all_oxygens), owner


def one_atom_per_residue(atomgroup) -> np.ndarray:
    """Reduce a reference selection to one atom per lipid residue."""
    seen, keep = set(), []
    for atom in atomgroup:
        key = (atom.segid, atom.resid, atom.resname)
        if key not in seen:
            seen.add(key)
            keep.append(atom.index)
    return np.asarray(sorted(keep), dtype=int)


def report_peptide(peptide, universe, label: str, logger: logging.Logger,
                   verbose: bool = False,
                   log_warnings: bool = True) -> dict[str, object]:
    """Log residue composition and diagnose a partially selected segment."""
    composition = Counter(peptide.residues.resnames)
    heavy = peptide.select_atoms("prop mass > 1.5").n_atoms
    summary = {
        "atoms": int(peptide.n_atoms),
        "heavy_atoms": int(heavy),
        "residues": int(peptide.n_residues),
        "composition": dict(sorted(composition.items())),
    }
    if verbose:
        logger.info("[%s] peptide atoms=%d heavy=%d residues=%d composition=%s",
                    label, peptide.n_atoms, heavy, peptide.n_residues,
                    " ".join(f"{k}x{v}" for k, v in sorted(composition.items())))
    try:
        segids = sorted({segment for segment in peptide.segids if segment})
        if segids:
            whole = universe.select_atoms("segid " + " ".join(segids))
            missed = whole - peptide
            if missed.n_atoms:
                lost = Counter(missed.residues.resnames)
                if log_warnings:
                    logger.warning(
                        "[%s] peptide selection omitted %d atoms from segment(s) %s: %s; "
                        "the COM and charge would be corrupted",
                        label, missed.n_atoms, ",".join(segids),
                        ", ".join(f"{k}x{v}" for k, v in sorted(lost.items())))
                summary["missed_segment_atoms"] = int(missed.n_atoms)
    except Exception as exc:  # Segment diagnostics are advisory, never fatal.
        logger.debug("[%s] segment completeness check unavailable: %s", label, exc)
    return summary
