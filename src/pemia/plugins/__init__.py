"""Built-in feature plugin construction."""

from __future__ import annotations

from .conformation import ConformationPlugin
from .coordination import CoordinationPlugin
from .demixing import DemixingPlugin
from .desolvation import DesolvationPlugin
from .electrostatics import ElectrostaticsPlugin
from .hbonds import HydrogenBondPlugin
from .ions import IonPlugin


def build_plugins(selected: tuple[str, ...]):
    """Instantiate selected plugins in a deterministic frame-pass order."""
    selected_set = set(selected)
    plugins = []
    if "hbonds-water" in selected_set or "hbonds" in selected_set:
        plugins.append(HydrogenBondPlugin())
    if "desolvation" in selected_set:
        plugins.append(DesolvationPlugin())
    if "electrostatics" in selected_set:
        plugins.append(ElectrostaticsPlugin())
    if "coordination" in selected_set:
        plugins.append(CoordinationPlugin())
    if "ions" in selected_set:
        plugins.append(IonPlugin())
    if "demixing" in selected_set:
        plugins.append(DemixingPlugin())
    if "conformation" in selected_set:
        plugins.append(ConformationPlugin())
    return plugins


__all__ = ["build_plugins"]

