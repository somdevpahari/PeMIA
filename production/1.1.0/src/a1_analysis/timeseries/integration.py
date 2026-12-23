"""Position-autocorrelation integration and unit conversion."""

from __future__ import annotations

import math

import numpy as np

from ..errors import EstimatorError
from .types import IntegrationResult


def integrate_until_cutoff(acf: np.ndarray, dt_fs: float,
                           cutoff: float) -> IntegrationResult:
    """Trapezoid-integrate until ACF falls below ``cutoff * ACF(0)``."""
    acf = np.asarray(acf, dtype=np.float64)
    if acf.ndim != 1 or acf.size < 2 or np.any(~np.isfinite(acf)):
        raise EstimatorError("position ACF must contain at least two finite values")
    if not math.isfinite(dt_fs) or dt_fs <= 0:
        raise EstimatorError("ACF timestep must be finite and positive")
    if not math.isfinite(cutoff) or not 0 <= cutoff < 1:
        raise EstimatorError("PACF cutoff must lie in [0, 1)")
    integral = 0.0
    last = acf.size - 2
    for index in range(acf.size - 1):
        if cutoff and acf[index] < cutoff * acf[0]:
            last = index
            break
        integral += 0.5 * (acf[index] + acf[index + 1]) * dt_fs
        last = index + 1
    if not math.isfinite(integral) or integral <= 0:
        raise EstimatorError(
            f"PACF integral is non-positive or non-finite ({integral!r}); "
            "inspect the correlation tail and cutoff sensitivity")
    return IntegrationResult(float(integral), int(last), last * dt_fs / 1000.0,
                             float(cutoff))


def pacf_diffusion_cm2_s(variance_A2: float,
                         integration: IntegrationResult) -> float:
    """Return historical restrained-diffusion estimate in cm²/s."""
    value = variance_A2 * variance_A2 / integration.integral_A2_fs * 0.1
    if not math.isfinite(value) or value <= 0:
        raise EstimatorError(f"PACF diffusion estimate is invalid ({value!r})")
    return float(value)
