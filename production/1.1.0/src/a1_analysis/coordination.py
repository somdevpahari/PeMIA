"""Pure cationic-side-chain coordination classification."""

from __future__ import annotations

import numpy as np


def classify_coordination(nitrogen_ids, oxygen_ids, oxygen_owner) -> str:
    """Classify contacts as ``none``, ``mono``, or guanidinium ``bidentate``.

    Bidentate requires at least two distinct nitrogens contacting at least two
    distinct oxygens owned by the same phosphorus.  Two nitrogens sharing one
    oxygen are therefore not mislabelled as a chelate.
    """
    nitrogen_ids = np.asarray(nitrogen_ids, dtype=int).reshape(-1)
    oxygen_ids = np.asarray(oxygen_ids, dtype=int).reshape(-1)
    if nitrogen_ids.size != oxygen_ids.size:
        raise ValueError("nitrogen and oxygen contact arrays must be paired")
    contacts = [(int(n), int(o), oxygen_owner.get(int(o)))
                for n, o in zip(nitrogen_ids, oxygen_ids)
                if int(o) in oxygen_owner]
    if not contacts:
        return "none"
    by_phosphorus: dict[int, list[tuple[int, int]]] = {}
    for nitrogen, oxygen, phosphorus in contacts:
        by_phosphorus.setdefault(int(phosphorus), []).append((nitrogen, oxygen))
    for pairs in by_phosphorus.values():
        if len({nitrogen for nitrogen, _ in pairs}) >= 2 and \
           len({oxygen for _, oxygen in pairs}) >= 2:
            return "bidentate"
    return "mono"

