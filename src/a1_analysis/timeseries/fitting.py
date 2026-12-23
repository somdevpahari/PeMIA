"""Laplace-domain VACF D(s) extrapolation with corrected and legacy modes."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Callable

import numpy as np
from scipy.optimize import minimize_scalar, root_scalar

from ..errors import EstimatorError
from .types import DsFitResult


SEGMENT_MIN_FRACTION = 0.2


class LaplaceEvaluator:
    """Cached discrete Laplace transforms and derived denominator/D(s)."""

    def __init__(self, series: np.ndarray, dt_fs: float, variance_A2: float,
                 velocity_variance_A2_fs2: float,
                 callback: Callable[[int], None] | None = None,
                 legacy_order: bool = False):
        self.series = np.asarray(series, dtype=np.float64)
        self.dt_fs = float(dt_fs)
        self.variance = float(variance_A2)
        self.velocity_variance = float(velocity_variance_A2_fs2)
        self.indices = np.arange(self.series.size, dtype=np.float64)
        self.time_fs = self.indices * self.dt_fs
        self.legacy_order = bool(legacy_order)
        self.callback = callback
        self.evaluations = 0
        self._laplace_cache: dict[float, float] = {}

    def laplace(self, s: float) -> float:
        key = float(s)
        cached = self._laplace_cache.get(key)
        if cached is not None:
            return cached
        exponent = (-key * self.indices * self.dt_fs if self.legacy_order
                    else -key * self.time_fs)
        value = float(np.sum(np.exp(exponent) * self.series) * self.dt_fs)
        self._laplace_cache[key] = value
        self.evaluations += 1
        if self.callback is not None and self.evaluations % 32 == 0:
            self.callback(self.evaluations)
        return value

    def denominator(self, s: float) -> float:
        laplace = self.laplace(s)
        return float(laplace * (s * self.variance + self.velocity_variance / s)
                     - self.variance * self.velocity_variance)

    def ds(self, s: float) -> float:
        laplace = self.laplace(s)
        denominator = (laplace * (s * self.variance + self.velocity_variance / s)
                       - self.variance * self.velocity_variance)
        with np.errstate(divide="ignore", invalid="ignore"):
            return float(-(laplace * self.variance * self.velocity_variance)
                         / denominator)


def _legacy_bracket(function, lower: float, upper: float,
                    points: int) -> tuple[float, float] | None:
    """Historical bracket scan, including its finite-value compaction."""
    xs = np.linspace(lower, upper, points + 1, dtype=np.float64)
    values = np.asarray([function(float(value)) for value in xs])
    finite = np.isfinite(values)
    xs, values = xs[finite], values[finite]
    if xs.size < 2:
        return None
    changes = np.flatnonzero(np.sign(values[:-1]) * np.sign(values[1:]) < 0)
    if not changes.size:
        return None
    index = int(changes[0])
    return float(xs[index]), float(xs[index + 1])


def _corrected_bracket(function, lower: float, upper: float,
                       points: int) -> tuple[float, float] | None:
    """Find an adjacent finite sign change on combined linear/log grids.

    D(s)'s first singularity can lie only a few parts per million above the
    lower bound, while the second may be much farther away.  A union grid keeps
    both regions resolved without the historical 5,000-point brute-force scan.
    """
    linear = np.linspace(lower, upper, points + 1, dtype=np.float64)
    logarithmic = (np.geomspace(lower, upper, points + 1, dtype=np.float64)
                   if lower > 0 and upper > lower else linear)
    xs = np.unique(np.concatenate((linear, logarithmic)))
    previous_x = previous_value = None
    for x in xs:
        value = float(function(float(x)))
        if not math.isfinite(value):
            previous_x = previous_value = None
            continue
        if value == 0.0:
            return float(x), float(x)
        if previous_value is not None and previous_value * value < 0:
            return float(previous_x), float(x)
        previous_x, previous_value = float(x), value
    return None


def _smooth5_legacy(values: np.ndarray) -> np.ndarray:
    if values.size < 5:
        return values.copy()
    output = [(values[0] + values[1] + values[2]) / 3.0,
              (values[0] + values[1] + values[2] + values[3]) / 4.0]
    output.extend((values[index - 2] + values[index - 1] + values[index]
                   + values[index + 1] + values[index + 2]) / 5.0
                  for index in range(2, values.size - 2))
    # Retained only in compatibility mode: the old port reverses these points.
    output.extend((values[-1], values[-2]))
    return np.asarray(output, dtype=np.float64)


def _smooth5_corrected(values: np.ndarray) -> np.ndarray:
    if values.size < 5:
        return values.copy()
    output = np.empty_like(values)
    for index in range(values.size):
        lo, hi = max(0, index - 2), min(values.size, index + 3)
        output[index] = values[lo:hi].mean()
    return output


def _differentiate(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    if x.size < 3 or x.size != y.size:
        raise EstimatorError("D(s) differentiation needs at least three paired points")
    derivative = np.empty_like(y)
    first = (y[1] - y[0]) / (x[1] - x[0])
    second = (y[2] - y[1]) / (x[2] - x[1])
    derivative[0] = first - (second - first)
    derivative[1:] = np.diff(y) / np.diff(x)
    return derivative


def _negative_bound(x: np.ndarray, y: np.ndarray) -> int:
    for index in range(x.size - 2, 0, -1):
        slope = (y[index + 1] - y[index]) / (x[index + 1] - x[index])
        intercept = y[index] - slope * x[index]
        if intercept > 0:
            return int(index)
    return int(x.size)


def _linear_fit(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float, float]:
    n = float(x.size)
    sum_x, sum_y = float(x.sum()), float(y.sum())
    sum_xx, sum_xy = float(np.dot(x, x)), float(np.dot(x, y))
    denominator = n * sum_xx - sum_x * sum_x
    if x.size < 2 or denominator == 0:
        raise EstimatorError("D(s) fit window has no independent x variation")
    slope = (n * sum_xy - sum_x * sum_y) / denominator
    intercept = (sum_y - slope * sum_x) / n
    residual = y - (slope * x + intercept)
    sse = float(np.dot(residual, residual))
    legacy_denominator = float(np.dot(y, y))
    centered_denominator = float(np.dot(y - y.mean(), y - y.mean()))
    legacy_r2 = 1.0 - sse / legacy_denominator if legacy_denominator else 0.0
    standard_r2 = 1.0 - sse / centered_denominator if centered_denominator else 0.0
    return float(slope), float(intercept), float(standard_r2), float(legacy_r2)


def _positive_ds_range(evaluator: LaplaceEvaluator, start: float, stop: float,
                       increment: float) -> tuple[np.ndarray, np.ndarray]:
    xs, ys = [], []
    value = float(start)
    while value <= stop + 1.0e-15:
        ds = evaluator.ds(value)
        if ds > 0:
            xs.append(value)
            ys.append(ds)
        value += increment
    return np.asarray(xs, dtype=np.float64), np.asarray(ys, dtype=np.float64)


def _solve_root(function, bracket: tuple[float, float]) -> float:
    if bracket[0] == bracket[1] or function(bracket[0]) == 0.0:
        return float(bracket[0])
    if function(bracket[1]) == 0.0:
        return float(bracket[1])
    result = root_scalar(function, bracket=bracket, method="toms748",
                         xtol=2.0e-12, rtol=1.0e-12, maxiter=500)
    if not result.converged:
        raise EstimatorError("VACF singularity root solver did not converge")
    return float(result.root)


@dataclass(slots=True)
class DsFitConfig:
    mode: str = "corrected"
    s_start: float = 1.0e-6
    s_end: float | None = None
    s_increment: float = 1.0e-4
    root_scan_points: int = 256
    fit_points: int = 256
    save_curve: bool = False

    @property
    def effective_s_end(self) -> float:
        if self.s_end is not None:
            return float(self.s_end)
        return 1.0 if self.mode == "cpp-legacy" else 10.0


def fit_ds_intercept(vacf: np.ndarray, dt_fs: float, variance_A2: float,
                     velocity_variance_A2_fs2: float, config: DsFitConfig,
                     progress: Callable[[int], None] | None = None) -> DsFitResult:
    """Fit the zero-frequency D(s) intercept and expose all fit diagnostics."""
    if config.mode not in ("corrected", "python-legacy", "cpp-legacy"):
        raise EstimatorError(f"unknown diffusion compatibility mode: {config.mode}")
    s_end = config.effective_s_end
    if not (0 < config.s_start < s_end) or config.s_increment <= 0:
        raise EstimatorError("D(s) range requires 0 < s-start < s-end and increment > 0")
    legacy = config.mode != "corrected"
    evaluator = LaplaceEvaluator(
        vacf, dt_fs, variance_A2, velocity_variance_A2_fs2, progress,
        legacy_order=legacy)
    minimum = minimize_scalar(evaluator.denominator,
                              bounds=(config.s_start, s_end), method="bounded")
    if not minimum.success or not math.isfinite(minimum.fun):
        raise EstimatorError("failed to find a finite minimum of VACF denominator")
    s_min, denominator_min = float(minimum.x), float(minimum.fun)
    bracket_function = _legacy_bracket if legacy else _corrected_bracket
    scan_points = 5000 if legacy else config.root_scan_points
    bracket1 = bracket_function(
        evaluator.denominator, config.s_start, s_min, scan_points)
    bracket2 = bracket_function(evaluator.denominator, s_min, s_end, scan_points)
    if bracket1 is None or bracket2 is None:
        raise EstimatorError(
            "could not bracket both VACF denominator singularities; increase max lag, "
            "inspect stationarity/tails, or adjust the D(s) range")
    root1, root2 = _solve_root(evaluator.denominator, bracket1), _solve_root(
        evaluator.denominator, bracket2)

    inner1, inner2 = root1, root2
    tolerance = denominator_min / 100.0
    maximum_steps = int(math.ceil((root2 - root1) / config.s_increment)) + 2
    steps = 0
    while evaluator.denominator(inner1) > tolerance:
        inner1 += config.s_increment
        steps += 1
        if steps > maximum_steps or inner1 >= inner2:
            raise EstimatorError("failed to move inside the first D(s) singularity")
    steps = 0
    while evaluator.denominator(inner2) > tolerance:
        inner2 -= config.s_increment
        steps += 1
        if steps > maximum_steps or inner2 <= inner1:
            raise EstimatorError("failed to move inside the second D(s) singularity")
    ds_minimum = minimize_scalar(evaluator.ds, bounds=(inner1, inner2),
                                 method="bounded")
    if not ds_minimum.success:
        raise EstimatorError("failed to find the D(s) minimum between singularities")
    range_width = inner2 - float(ds_minimum.x)
    if range_width <= 0:
        raise EstimatorError("D(s) minimum does not define a positive fit range")

    fit_points = 1000 if legacy else config.fit_points
    initial_step = range_width / fit_points
    s_values, ds_values = _positive_ds_range(
        evaluator, config.s_increment, inner2, initial_step)
    if s_values.size < 5:
        raise EstimatorError("too few positive D(s) values for curvature analysis")
    negative_bound = _negative_bound(s_values, ds_values)
    derivative = _differentiate(s_values, ds_values)
    if legacy:
        # Compatibility retains both historical defects: df_smooth is unused,
        # and find_negative_bound does not constrain the fit candidates.
        _smooth5_legacy(derivative)
        curvature = _smooth5_legacy(_differentiate(s_values, derivative))
        candidate = curvature > 0
    else:
        derivative = _smooth5_corrected(derivative)
        curvature = _smooth5_corrected(_differentiate(s_values, derivative))
        candidate = (curvature > 0) & (np.arange(curvature.size) < negative_bound)
    candidate_indices = np.flatnonzero(candidate)
    if candidate_indices.size < 5:
        raise EstimatorError("not enough finite positive-curvature D(s) points")
    candidate_s = s_values[candidate_indices]
    candidate_curvature = curvature[candidate_indices]
    minimum_index = int(np.argmin(np.abs(candidate_curvature)))
    lower = max(minimum_index - 1, 0)
    curvature_min = float(candidate_curvature[minimum_index])
    while lower > 0 and candidate_curvature[lower] < curvature_min * 2.0:
        if not legacy and candidate_indices[lower] + 1 != candidate_indices[lower + 1]:
            break
        lower -= 1
    upper = min(minimum_index + 1, candidate_s.size - 1)
    while upper < candidate_s.size - 1 and candidate_curvature[upper] < curvature_min * 3.0:
        if not legacy and candidate_indices[upper] + 1 != candidate_indices[upper + 1]:
            break
        upper += 1
    while upper - lower < SEGMENT_MIN_FRACTION * fit_points:
        if legacy:
            if candidate_curvature[upper] < candidate_curvature[lower] and lower > 0:
                lower -= 1
            elif upper < candidate_s.size - 1:
                upper += 1
            else:
                break
        else:
            can_lower = (lower > 0 and
                         candidate_indices[lower - 1] + 1 == candidate_indices[lower])
            can_upper = (upper < candidate_s.size - 1 and
                         candidate_indices[upper] + 1 == candidate_indices[upper + 1])
            if can_lower and (not can_upper or
                              candidate_curvature[upper] < candidate_curvature[lower]):
                lower -= 1
            elif can_upper:
                upper += 1
            else:
                break
    fit_start, fit_stop = float(candidate_s[lower]), float(candidate_s[upper])
    final_step = ((fit_stop - fit_start) / fit_points
                  if fit_stop > fit_start else initial_step)
    fit_s, fit_ds = _positive_ds_range(
        evaluator, fit_start, fit_stop, final_step)
    if fit_s.size < 3:
        raise EstimatorError("selected D(s) linear-fit window is too small")
    slope, intercept, standard_r2, legacy_r2 = _linear_fit(fit_s, fit_ds)
    reported_r2 = legacy_r2 if legacy else standard_r2
    if not all(math.isfinite(value) for value in
               (slope, intercept, reported_r2, curvature_min)):
        raise EstimatorError("D(s) extrapolation produced non-finite fit values")
    if intercept <= 0:
        raise EstimatorError(f"D(s) intercept is non-positive ({intercept:g})")
    return DsFitResult(
        intercept_A2_fs=intercept, slope=slope, r2=reported_r2,
        legacy_r2=legacy_r2, curvature_min=curvature_min,
        roots_fs_inv=(root1, root2), fit_range_fs_inv=(fit_start, fit_stop),
        s_values_fs_inv=fit_s if config.save_curve else np.empty(0),
        ds_values_A2_fs=fit_ds if config.save_curve else np.empty(0),
        evaluations=evaluator.evaluations)
