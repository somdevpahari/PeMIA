"""Project-specific exceptions with clean CLI-facing messages."""


class PeMIAError(RuntimeError):
    """Base class for expected analysis failures."""


class ConfigurationError(PeMIAError, ValueError):
    """Raised before trajectory I/O when configuration is inconsistent."""


class SelectionError(PeMIAError):
    """Raised when a required MDAnalysis selection is empty or incomplete."""


class GeometryError(PeMIAError):
    """Raised when periodic geometry cannot be interpreted safely."""


class DependencyError(PeMIAError, ImportError):
    """Raised when optional trajectory-analysis dependencies are unavailable."""


class SeriesFormatError(PeMIAError, ValueError):
    """Raised when a dense time series is malformed or physically inconsistent."""


class EstimatorError(PeMIAError):
    """Raised when a diffusion estimator cannot produce a defensible result."""
