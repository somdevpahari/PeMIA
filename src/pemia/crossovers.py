"""Uncertainty-aware zero-crossing detection for H-bond handoff curves."""

from __future__ import annotations

import numpy as np


def crossover_points(xs, delta, delta_sem, lo: float, hi: float,
                     nsigma: float = 1.0) -> list[tuple[float, float]]:
    """Linearly locate resolved sign changes and propagate bracket SEMs."""
    xs = np.asarray(xs, dtype=float).reshape(-1)
    delta = np.asarray(delta, dtype=float).reshape(-1)
    delta_sem = np.asarray(delta_sem, dtype=float).reshape(-1)
    if not (xs.size == delta.size == delta_sem.size):
        raise ValueError("xs, delta and delta_sem must have identical lengths")
    if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
        raise ValueError("crossover window requires finite lo < hi")
    if not np.isfinite(nsigma) or nsigma < 0:
        raise ValueError("nsigma must be finite and non-negative")
    found = []
    for index in range(xs.size - 1):
        first, second = delta[index], delta[index + 1]
        if not (np.isfinite(first) and np.isfinite(second)):
            continue
        if first == second or first == 0 or second == 0 or \
                np.sign(first) == np.sign(second):
            continue
        sem_first, sem_second = delta_sem[index], delta_sem[index + 1]
        if nsigma > 0 and not (np.isfinite(sem_first) and np.isfinite(sem_second)):
            continue
        sem_first = sem_first if np.isfinite(sem_first) else 0.0
        sem_second = sem_second if np.isfinite(sem_second) else 0.0
        if abs(first) < nsigma * sem_first or abs(second) < nsigma * sem_second:
            continue
        length = xs[index + 1] - xs[index]
        crossing = xs[index] + length * first / (first - second)
        if not lo <= crossing <= hi:
            continue
        denominator = (first - second) ** 2
        derivative_first = length * (-second) / denominator
        derivative_second = length * first / denominator
        sigma = np.sqrt((derivative_first * sem_first) ** 2
                        + (derivative_second * sem_second) ** 2)
        found.append((float(crossing), float(sigma)))
    return found

