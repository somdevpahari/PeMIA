"""Position-autocorrelation integration and unit conversion."""

from __future__ import annotations

import math

import numpy as np

from ..errors import EstimatorError
from .types import IntegrationResult


def integrate_until_cutoff(acf: np.ndarray, dt_fs: float,
                           cutoff: float) -> IntegrationResult:
    """Integrate through the first cutoff crossing and exclude later lags.

    The final included point is the first sampled lag for which
    ``ACF(t) <= cutoff * ACF(0)``.  The trapezoid ending at that point is
    included; no subsequent rebound or noisy tail contributes.  If a positive
    cutoff is not reached, integration continues to the configured lag cap and
    ``cutoff_reached`` is false.  A zero cutoff intentionally integrates the
    complete supplied curve.
    """
    acf = np.asarray(acf, dtype=np.float64)
    if acf.ndim != 1 or acf.size < 2 or np.any(~np.isfinite(acf)):
        raise EstimatorError("position ACF must contain at least two finite values")
    if not math.isfinite(dt_fs) or dt_fs <= 0:
        raise EstimatorError("ACF timestep must be finite and positive")
    if not math.isfinite(cutoff) or not 0 <= cutoff < 1:
        raise EstimatorError("PACF cutoff must lie in [0, 1)")
    last = acf.size - 1
    reached = False
    if cutoff:
        crossings = np.flatnonzero(acf[1:] <= cutoff * acf[0])
        if crossings.size:
            last = int(crossings[0]) + 1
            reached = True
    integral = float(np.sum(
        0.5 * (acf[:last] + acf[1:last + 1]) * dt_fs,
        dtype=np.float64))
    if not math.isfinite(integral) or integral <= 0:
        raise EstimatorError(
            f"PACF integral is non-positive or non-finite ({integral!r}); "
            "inspect the correlation tail and cutoff sensitivity")
    return IntegrationResult(
        float(integral), int(last), last * dt_fs / 1000.0,
        float(cutoff), reached)


def pacf_diffusion_cm2_s(variance_A2: float,
                         integration: IntegrationResult) -> float:
    """Return historical restrained-diffusion estimate in cm²/s."""
    value = variance_A2 * variance_A2 / integration.integral_A2_fs * 0.1
    if not math.isfinite(value) or value <= 0:
        raise EstimatorError(f"PACF diffusion estimate is invalid ({value!r})")
    return float(value)
