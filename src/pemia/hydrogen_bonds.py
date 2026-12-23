"""Shared topology-driven hydrogen-bond geometry for both PeMIA workflows."""

from __future__ import annotations

import numpy as np

from .mda_support import calc_angles, capped_distance, require_mdanalysis


def count_hbonds(donor_positions, hydrogen_positions, acceptor_positions,
                 box, da_cutoff_angstrom: float,
                 angle_cutoff_degrees: float) -> int:
    """Count D--H...A pairs satisfying distance and angular criteria.

    Donor and hydrogen arrays are paired by row.  This shared implementation
    replaces the extra MDAnalysis ``HydrogenBondAnalysis`` passes previously
    used by the desolvation script, so water H-bonds are computed once when the
    combined command selects both workflows.
    """
    require_mdanalysis()
    donor_positions = np.asarray(donor_positions)
    hydrogen_positions = np.asarray(hydrogen_positions)
    acceptor_positions = np.asarray(acceptor_positions)
    if donor_positions.shape != hydrogen_positions.shape:
        raise ValueError("donor and hydrogen positions must be row-paired")
    if donor_positions.shape[0] == 0 or acceptor_positions.shape[0] == 0:
        return 0
    pairs = capped_distance(donor_positions, acceptor_positions,
                            max_cutoff=da_cutoff_angstrom, box=box,
                            return_distances=False)
    if pairs.size == 0:
        return 0
    angles = np.degrees(calc_angles(
        donor_positions[pairs[:, 0]], hydrogen_positions[pairs[:, 0]],
        acceptor_positions[pairs[:, 1]], box=box))
    return int(np.count_nonzero(angles >= angle_cutoff_degrees))

