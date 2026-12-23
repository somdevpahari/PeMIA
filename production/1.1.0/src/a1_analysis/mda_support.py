"""Optional MDAnalysis imports kept behind one actionable dependency gate."""

from __future__ import annotations

from .errors import DependencyError

try:
    import MDAnalysis as mda
    from MDAnalysis.lib.distances import calc_angles, capped_distance, distance_array
except ImportError as exc:  # Pure helpers and most tests remain importable.
    mda = None
    calc_angles = None
    capped_distance = None
    distance_array = None
    _IMPORT_ERROR = exc
else:
    _IMPORT_ERROR = None


def require_mdanalysis():
    """Return MDAnalysis or raise a concise installation/environment error."""
    if _IMPORT_ERROR is not None:
        raise DependencyError(
            "MDAnalysis is required for trajectory analysis but is unavailable "
            f"in this Python environment: {_IMPORT_ERROR}")
    return mda


def versions() -> dict[str, str | None]:
    """Dependency versions for provenance metadata."""
    return {"MDAnalysis": None if mda is None else mda.__version__}

