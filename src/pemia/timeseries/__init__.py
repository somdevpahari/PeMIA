"""Dense sampled-series analysis, independent of MDAnalysis frame plugins."""

from .estimator import analyze_diffusion_series
from .readers import inspect_series, read_series
from .xvg import inspect_xvg, read_xvg

__all__ = ["analyze_diffusion_series", "inspect_series", "read_series",
           "inspect_xvg", "read_xvg"]
