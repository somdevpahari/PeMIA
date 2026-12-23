"""Plugin protocol and shared per-window/per-frame runtime objects."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Protocol

import numpy as np

from ..models import AnalysisConfig, WindowSpec


@dataclass(slots=True)
class WindowResources:
    """Selections and immutable context shared by all selected plugins."""

    universe: Any
    config: AnalysisConfig
    window: WindowSpec
    peptide: Any
    membrane: Any
    frame_indices: np.ndarray
    selected_analyses: frozenset[str]
    cache: dict[str, Any] = field(default_factory=dict)
    shared_data: dict[str, Any] = field(default_factory=dict)

    def select(self, key: str, expression: str):
        """Create a selection once and share it across feature modules."""
        if key not in self.cache:
            self.cache[key] = self.universe.select_atoms(expression)
        return self.cache[key]

    def shared(self, key: str, factory):
        """Build non-selection topology data once for all selected plugins."""
        if key not in self.shared_data:
            self.shared_data[key] = factory()
        return self.shared_data[key]


@dataclass(slots=True)
class FrameContext:
    """Geometry computed once per frame and reused by every plugin."""

    ordinal: int
    frame_index: int
    time_ns: float
    box: np.ndarray
    lx: float
    ly: float
    lz: float
    area_nm2: float
    lateral_half_box_nm: float
    peptide_positions: np.ndarray
    peptide_com: np.ndarray
    membrane_z: float
    xi_nm: float


@dataclass(slots=True)
class PluginResult:
    """Feature-local result merged into the window result by the engine."""

    series: dict[str, tuple[float, float]] = field(default_factory=dict)
    profiles: dict[str, np.ndarray] = field(default_factory=dict)
    blocks: dict[str, np.ndarray] = field(default_factory=dict)
    diagnostics: dict[str, Any] = field(default_factory=dict)
    raw: dict[str, np.ndarray] = field(default_factory=dict)


class AnalysisPlugin(Protocol):
    """Minimal lifecycle for a single-pass scientific feature."""

    name: str

    def prepare(self, resources: WindowResources) -> None: ...

    def sample(self, frame: FrameContext) -> None: ...

    def finalize(self) -> PluginResult: ...

    def inspection(self) -> dict[str, Any]: ...
