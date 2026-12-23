"""Direct, multithreaded CPU FFT, bounded-memory FFT, and GPU correlation."""

from __future__ import annotations

import math

import numpy as np
from scipy import fft as scipy_fft

from ..errors import DependencyError, EstimatorError
from .types import CorrelationOutput


def subtract_mean(values: np.ndarray) -> tuple[np.ndarray, float]:
    """Return a float64 mean-centered copy and the removed mean."""
    centered = np.asarray(values, dtype=np.float64).copy()
    if centered.ndim != 1 or not centered.size or np.any(~np.isfinite(centered)):
        raise EstimatorError("correlation input must be a non-empty finite 1-D series")
    mean = float(centered.mean())
    centered -= mean
    return centered, mean


def central_velocity(centered_position: np.ndarray, dt_fs: float) -> np.ndarray:
    """Central-difference velocity with its residual sample mean removed."""
    position = np.asarray(centered_position, dtype=np.float64)
    if position.size < 3:
        raise EstimatorError("at least three positions are required for central velocity")
    if not math.isfinite(dt_fs) or dt_fs <= 0:
        raise EstimatorError("velocity timestep must be finite and positive")
    velocity = (position[2:] - position[:-2]) / (2.0 * dt_fs)
    velocity -= velocity.mean()
    return velocity


def autocorrelation_direct(values: np.ndarray, n_corr: int,
                           max_operations: int = 50_000_000) -> np.ndarray:
    """Reference O(N·L) unbiased autocorrelation with an explicit cost guard."""
    values = np.asarray(values, dtype=np.float64)
    n_corr = min(int(n_corr), int(values.size))
    if n_corr < 1:
        raise EstimatorError("correlation length must be positive")
    operations = n_corr * values.size - n_corr * (n_corr - 1) // 2
    if operations > max_operations:
        raise EstimatorError(
            f"direct correlation would require about {operations:,} products, above "
            f"--direct-max-operations={max_operations:,}; use --correlation-method fft")
    result = np.empty(n_corr, dtype=np.float64)
    for lag in range(n_corr):
        result[lag] = np.dot(values[:values.size - lag], values[lag:]) / (values.size - lag)
    return result


def _full_peak_mib(n: int, nfft: int) -> float:
    # Input, complex spectrum/power, inverse output, and conservative workspace.
    return (8 * n + 24 * nfft + 16 * (nfft // 2 + 1)) / 2**20


def autocorrelation_fft_cpu(values: np.ndarray, n_corr: int,
                            workers: int = 1) -> tuple[np.ndarray, int, float]:
    """Multithreaded SciPy FFT autocorrelation using a fast non-circular length."""
    values = np.asarray(values, dtype=np.float64)
    n = int(values.size)
    n_corr = min(int(n_corr), n)
    nfft = int(scipy_fft.next_fast_len(2 * n - 1, real=True))
    spectrum = scipy_fft.rfft(values, n=nfft, workers=workers)
    spectrum *= np.conjugate(spectrum)
    result = scipy_fft.irfft(spectrum, n=nfft, workers=workers)[:n_corr]
    result /= np.arange(n, n - n_corr, -1, dtype=np.float64)
    return np.asarray(result, dtype=np.float64), nfft, _full_peak_mib(n, nfft)


def autocorrelation_fft_legacy(values: np.ndarray, n_corr: int) -> tuple[np.ndarray, int, float]:
    """Historical NumPy/power-of-two path for bitwise archive compatibility."""
    values = np.asarray(values, dtype=np.float64)
    n = int(values.size)
    n_corr = min(int(n_corr), n)
    nfft = 1
    while nfft < 2 * n:
        nfft *= 2
    spectrum = np.fft.rfft(values, n=nfft)
    result = np.fft.irfft(spectrum * np.conjugate(spectrum), n=nfft)[:n_corr]
    result /= np.arange(n, n - n_corr, -1, dtype=np.float64)
    return np.asarray(result, dtype=np.float64), nfft, _full_peak_mib(n, nfft)


def autocorrelation_fft_chunked(values: np.ndarray, n_corr: int,
                                chunk_samples: int,
                                workers: int = 1) -> tuple[np.ndarray, int, float]:
    """Exact lag-limited FFT correlation with bounded temporary memory.

    Each left-hand sample belongs to one core chunk.  The right-hand chunk is
    extended by ``n_corr - 1`` samples, so every pair is accumulated exactly
    once without circular wraparound.
    """
    values = np.asarray(values, dtype=np.float64)
    n = int(values.size)
    n_corr = min(int(n_corr), n)
    chunk_samples = min(max(int(chunk_samples), 1), n)
    numerator = np.zeros(n_corr, dtype=np.float64)
    maximum_nfft = 0
    peak_mib = 0.0
    for start in range(0, n, chunk_samples):
        stop = min(start + chunk_samples, n)
        left = values[start:stop]
        right = values[start:min(n, stop + n_corr - 1)]
        nfft = int(scipy_fft.next_fast_len(left.size + right.size - 1, real=True))
        left_fft = scipy_fft.rfft(left[::-1], n=nfft, workers=workers)
        right_fft = scipy_fft.rfft(right, n=nfft, workers=workers)
        convolution = scipy_fft.irfft(left_fft * right_fft, n=nfft,
                                      workers=workers)
        available = min(n_corr, n - start)
        numerator[:available] += convolution[
            left.size - 1:left.size - 1 + available]
        maximum_nfft = max(maximum_nfft, nfft)
        peak_mib = max(peak_mib, _full_peak_mib(left.size + right.size, nfft)
                       + numerator.nbytes / 2**20)
    numerator /= np.arange(n, n - n_corr, -1, dtype=np.float64)
    return numerator, maximum_nfft, peak_mib


def _gpu_autocorrelation(values: np.ndarray, n_corr: int, device: int,
                         memory_limit_mib: int) -> tuple[np.ndarray, int, float]:
    try:
        import cupy as cp  # type: ignore
    except Exception as exc:
        raise DependencyError(
            "GPU backend requested but CuPy is unavailable; install the CuPy wheel "
            "matching the local CUDA runtime or use --backend cpu") from exc
    try:
        cp.cuda.Device(device).use()
        n = int(values.size)
        n_corr = min(int(n_corr), n)
        nfft = int(scipy_fft.next_fast_len(2 * n - 1, real=True))
        estimate = _full_peak_mib(n, nfft)
        free_bytes, _ = cp.cuda.runtime.memGetInfo()
        usable_mib = min(memory_limit_mib, free_bytes / 2**20 * 0.8)
        if estimate > usable_mib:
            raise EstimatorError(
                f"GPU FFT needs about {estimate:.1f} MiB but only {usable_mib:.1f} MiB "
                "is allowed/available; shorten the range or use --backend cpu")
        array = cp.asarray(values)
        spectrum = cp.fft.rfft(array, n=nfft)
        spectrum *= cp.conjugate(spectrum)
        result = cp.fft.irfft(spectrum, n=nfft)[:n_corr]
        result /= cp.arange(n, n - n_corr, -1, dtype=cp.float64)
        return cp.asnumpy(result), nfft, estimate
    except (EstimatorError, DependencyError):
        raise
    except Exception as exc:
        raise DependencyError(f"GPU FFT failed on CUDA device {device}: {exc}") from exc


def _predicted_chunk_peak_mib(n: int, n_corr: int, chunk: int) -> float:
    chunk = min(max(int(chunk), 1), n)
    right = min(n, chunk + n_corr - 1)
    nfft = int(scipy_fft.next_fast_len(chunk + right - 1, real=True))
    return _full_peak_mib(chunk + right, nfft) + n_corr * 8 / 2**20


def _automatic_chunk_size(n: int, n_corr: int, memory_limit_mib: int) -> int:
    budget = memory_limit_mib * 2**20
    available = budget - 40 * n_corr
    if available <= 0:
        raise EstimatorError(
            f"even lag-limited FFT needs more than --memory-limit-mib={memory_limit_mib}; "
            "reduce --max-lag-ps")
    candidate = min(n, max(1, available // 64))

    while candidate > 1 and _predicted_chunk_peak_mib(
            n, n_corr, candidate) > memory_limit_mib:
        candidate //= 2
    if _predicted_chunk_peak_mib(n, n_corr, candidate) > memory_limit_mib:
        raise EstimatorError(
            f"even a one-sample FFT chunk exceeds --memory-limit-mib={memory_limit_mib}; "
            "reduce --max-lag-ps")
    return int(candidate)


def autocorrelation(values: np.ndarray, n_corr: int, *, method: str = "fft",
                    backend: str = "auto", mode: str = "corrected",
                    workers: int = 1, memory_limit_mib: int = 2048,
                    chunk_samples: int | None = None, gpu_device: int = 0,
                    allow_cpu_fallback: bool = False,
                    direct_max_operations: int = 50_000_000) -> CorrelationOutput:
    """Dispatch one autocorrelation with explicit fallback and memory policy."""
    values = np.asarray(values, dtype=np.float64)
    if values.ndim != 1 or not values.size:
        raise EstimatorError("autocorrelation input must be a non-empty 1-D array")
    n_corr = min(int(n_corr), int(values.size))
    if method == "direct":
        if backend == "gpu":
            raise EstimatorError("direct correlation is CPU-only; GPU supports FFT")
        result = autocorrelation_direct(values, n_corr, direct_max_operations)
        return CorrelationOutput(result, "cpu", "direct", None,
                                 (values.nbytes + result.nbytes) / 2**20)
    if method != "fft":
        raise EstimatorError(f"unsupported correlation method: {method}")
    if backend not in ("auto", "cpu", "gpu"):
        raise EstimatorError(f"unsupported correlation backend: {backend}")

    # Auto intentionally selects CPU: it is reproducible, avoids multiple
    # window processes contending for one GPU, and never silently changes
    # hardware.  GPU use is an explicit CLI request.
    actual_backend = "cpu" if backend == "auto" else backend
    fallback_reason = None
    if actual_backend == "gpu":
        try:
            result, nfft, peak = _gpu_autocorrelation(
                values, n_corr, gpu_device, memory_limit_mib)
            return CorrelationOutput(result, "gpu", "fft-full", nfft, peak)
        except (DependencyError, EstimatorError) as exc:
            if not allow_cpu_fallback:
                raise
            fallback_reason = str(exc)
            actual_backend = "cpu"

    legacy = mode in ("python-legacy", "cpp-legacy")
    if legacy:
        nfft = 1
        while nfft < 2 * values.size:
            nfft *= 2
        estimated = _full_peak_mib(values.size, nfft)
        if estimated > memory_limit_mib:
            raise EstimatorError(
                f"legacy bitwise FFT needs about {estimated:.1f} MiB, exceeding "
                f"--memory-limit-mib={memory_limit_mib}; raise the limit or use corrected mode")
        result, nfft, peak = autocorrelation_fft_legacy(values, n_corr)
        return CorrelationOutput(result, actual_backend, "fft-legacy-power2",
                                 nfft, peak, fallback_reason)

    nfft = int(scipy_fft.next_fast_len(2 * values.size - 1, real=True))
    estimated = _full_peak_mib(values.size, nfft)
    if chunk_samples is None and estimated <= memory_limit_mib:
        result, nfft, peak = autocorrelation_fft_cpu(values, n_corr, workers)
        return CorrelationOutput(result, actual_backend, "fft-full", nfft,
                                 peak, fallback_reason)
    chunk = (int(chunk_samples) if chunk_samples is not None else
             _automatic_chunk_size(values.size, n_corr, memory_limit_mib))
    predicted = _predicted_chunk_peak_mib(values.size, n_corr, chunk)
    if predicted > memory_limit_mib:
        raise EstimatorError(
            f"--fft-chunk-samples={chunk} needs about {predicted:.1f} MiB, "
            f"exceeding --memory-limit-mib={memory_limit_mib}; reduce the chunk")
    result, nfft, peak = autocorrelation_fft_chunked(
        values, n_corr, chunk, workers)
    if peak > memory_limit_mib * 1.2:
        raise EstimatorError(
            f"requested chunk size has an estimated {peak:.1f} MiB peak, exceeding "
            f"--memory-limit-mib={memory_limit_mib}; reduce --fft-chunk-samples")
    return CorrelationOutput(result, actual_backend, "fft-chunked", nfft,
                             peak, fallback_reason)
