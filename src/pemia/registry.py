"""Analysis registry, aliases, and dependency expansion."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

from .errors import ConfigurationError


@dataclass(frozen=True, slots=True)
class AnalysisDefinition:
    name: str
    description: str
    dependencies: tuple[str, ...] = ()


DEFINITIONS = {
    "desolvation": AnalysisDefinition(
        "desolvation", "Peptide hydration, core water, local midplane, thickness and profiles",
        ("hbonds-water",)),
    "hbonds-water": AnalysisDefinition(
        "hbonds-water", "Shared peptide-water hydrogen bonds in both donation directions"),
    "hbonds": AnalysisDefinition(
        "hbonds", "Water/lipid/phosphate/carbonyl hydrogen-bond families"),
    "electrostatics": AnalysisDefinition(
        "electrostatics", "Environment rho(z), psi(z), U_elec_1D and point-charge comparison"),
    "coordination": AnalysisDefinition(
        "coordination", "ARG/LYS phosphate coordination states"),
    "ions": AnalysisDefinition(
        "ions", "Interfacial Na/Cl near/far surface densities and ratios"),
    "demixing": AnalysisDefinition(
        "demixing", "All-leaflet and proximal lipid mole-fraction enrichment"),
    "conformation": AnalysisDefinition(
        "conformation", "Backbone alpha-basin occupancy"),
    "diffusion-pacf": AnalysisDefinition(
        "diffusion-pacf", "Position-ACF integral restrained-diffusion estimator"),
    "diffusion-vacf": AnalysisDefinition(
        "diffusion-vacf", "VACF Laplace-domain D(s) extrapolation estimator"),
}

ALIASES = {
    "xi": ("hbonds", "electrostatics", "coordination", "ions", "demixing", "conformation"),
    "all": ("desolvation", "hbonds", "electrostatics", "coordination", "ions", "demixing", "conformation"),
    "diffusion": ("diffusion-pacf", "diffusion-vacf"),
    "everything": ("desolvation", "hbonds", "electrostatics", "coordination",
                   "ions", "demixing", "conformation", "diffusion-pacf",
                   "diffusion-vacf"),
}


DIFFUSION_ANALYSES = frozenset(("diffusion-pacf", "diffusion-vacf"))


def split_analysis_stages(selected: Iterable[str]) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """Split resolved names into frame-trajectory and dense-series stages."""
    selected = tuple(selected)
    return (tuple(name for name in selected if name not in DIFFUSION_ANALYSES),
            tuple(name for name in selected if name in DIFFUSION_ANALYSES))


def parse_analysis_tokens(values: str | Iterable[str]) -> tuple[str, ...]:
    """Parse comma-separated and repeated analysis selections."""
    if isinstance(values, str):
        values = (values,)
    tokens = []
    for value in values:
        tokens.extend(part.strip().lower() for part in value.split(",") if part.strip())
    if not tokens:
        raise ConfigurationError("at least one analysis must be selected")
    return tuple(tokens)


def resolve_analyses(values: str | Iterable[str]) -> tuple[str, ...]:
    """Expand aliases and transitive dependencies in stable registry order."""
    requested = parse_analysis_tokens(values)
    unknown = sorted(set(requested) - set(DEFINITIONS) - set(ALIASES))
    if unknown:
        raise ConfigurationError(
            "unknown analyses: " + ", ".join(unknown) + "; choose from "
            + ", ".join((*DEFINITIONS, *ALIASES)))
    selected: set[str] = set()

    def add(name: str) -> None:
        if name in ALIASES:
            for member in ALIASES[name]:
                add(member)
            return
        if name in selected:
            return
        selected.add(name)
        for dependency in DEFINITIONS[name].dependencies:
            add(dependency)

    for token in requested:
        add(token)
    return tuple(name for name in DEFINITIONS if name in selected)
