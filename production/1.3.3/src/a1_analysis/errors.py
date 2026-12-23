"""Project-specific exceptions with clean CLI-facing messages."""


class A1Error(RuntimeError):
    """Base class for expected analysis failures."""


class ConfigurationError(A1Error, ValueError):
    """Raised before trajectory I/O when configuration is inconsistent."""


class SelectionError(A1Error):
    """Raised when a required MDAnalysis selection is empty or incomplete."""


class GeometryError(A1Error):
    """Raised when periodic geometry cannot be interpreted safely."""


class DependencyError(A1Error, ImportError):
    """Raised when optional trajectory-analysis dependencies are unavailable."""


class SeriesFormatError(A1Error, ValueError):
    """Raised when a dense time series is malformed or physically inconsistent."""


class EstimatorError(A1Error):
    """Raised when a diffusion estimator cannot produce a defensible result."""
