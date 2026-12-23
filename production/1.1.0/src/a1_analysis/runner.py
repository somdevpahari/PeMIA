"""Serial/spawned-process window scheduler with progress and checkpoints."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
from queue import Empty
from typing import Iterable

from .checkpoints import analysis_fingerprint, load_checkpoint, save_checkpoint
from .engine import analyze_window
from .models import AnalysisConfig, WindowResult, WindowSpec
from .progress import ProgressEvent, ProgressReporter


_WORKER_PROGRESS_QUEUE = None
_WORKER_FUNCTION = analyze_window


def _initialize_worker(progress_queue, worker_function) -> None:
    """Install inherited process resources once, before any Universe is opened."""
    global _WORKER_PROGRESS_QUEUE, _WORKER_FUNCTION
    _WORKER_PROGRESS_QUEUE = progress_queue
    _WORKER_FUNCTION = worker_function


def _run_initialized_worker(window, config, selected_analyses):
    """Execute through process globals so Queue is not pickled per task."""
    return _WORKER_FUNCTION(
        window, config, selected_analyses, _WORKER_PROGRESS_QUEUE, False)


class _LocalProgressSink:
    def __init__(self, reporter: ProgressReporter):
        self.reporter = reporter

    def put(self, event: ProgressEvent) -> None:
        self.reporter.update(event)


def _log_result_diagnostics(logger, window: WindowSpec,
                            result: WindowResult) -> None:
    """Emit selection provenance consistently for fresh and resumed results."""
    peptide = result.diagnostics.get("peptide", {})
    if peptide:
        composition = " ".join(
            f"{name}x{count}"
            for name, count in sorted(peptide.get("composition", {}).items()))
        logger.info(
            "[%s] peptide atoms=%s heavy=%s residues=%s composition=%s",
            window.label, peptide.get("atoms", "?"),
            peptide.get("heavy_atoms", "?"), peptide.get("residues", "?"),
            composition or "unknown")
    if peptide.get("missed_segment_atoms"):
        logger.warning(
            "[%s] peptide selection omitted %d atoms from its segment; "
            "inspect metadata before using this result",
            window.label, peptide["missed_segment_atoms"])
    box_min = result.diagnostics.get("minimum_box_lengths_nm")
    radius_limit = result.diagnostics.get("minimum_lateral_half_box_nm")
    if box_min and radius_limit is not None:
        radii = result.diagnostics.get("configured_lateral_radii_nm", {})
        radius_text = ", ".join(
            f"{name}={float(value):g}" for name, value in sorted(radii.items()))
        logger.info(
            "[%s] periodic geometry minimum box=(%.3f, %.3f, %.3f) nm "
            "lateral-radius-limit=%.3f nm active-radii=%s",
            window.label, *box_min, radius_limit, radius_text or "none")
    logger.debug("[%s] selection atom counts: %s", window.label,
                 result.diagnostics.get("selection_atom_counts", {}))
    if result.nsamples:
        logger.info(
            "[%s] dense series samples=%d dt=%.6g fs max-lag=%.6g ps "
            "status=%s valid PACF/VACF blocks=%s/%s tail|max|=%s",
            window.label, result.nsamples,
            result.diagnostics.get("diffusion_dt_fs", float("nan")),
            result.diagnostics.get("diffusion_max_lag_ps", float("nan")),
            result.diagnostics.get("diffusion_status", "unknown"),
            result.diagnostics.get("diffusion_valid_pacf_blocks", 0),
            result.diagnostics.get("diffusion_valid_vacf_blocks", 0),
            result.diagnostics.get("diffusion_max_abs_tail_ratio", float("nan")))
        if result.diagnostics.get("diffusion_tail_warning"):
            logger.warning(
                "[%s] |correlation tail| exceeds threshold: %.6g > %.6g; "
                "increase --max-lag-ps and inspect cutoff sensitivity",
                window.label,
                result.diagnostics.get("diffusion_max_abs_tail_ratio", float("nan")),
                result.diagnostics.get("diffusion_tail_threshold", float("nan")))
        if result.diagnostics.get("diffusion_stationarity_warning"):
            logger.warning(
                "[%s] block/segment mean range is %.3f coordinate standard deviations; "
                "inspect equilibration and stationarity diagnostics",
                window.label,
                result.diagnostics.get(
                    "diffusion_stationarity_mean_range_sigma", float("nan")))
        fallbacks = sorted({
            block.get("correlation_fallback_reason")
            for block in result.diagnostics.get("diffusion", {}).get("blocks", [])
            if block.get("correlation_fallback_reason")})
        for reason in fallbacks:
            logger.warning("[%s] GPU-to-CPU fallback: %s", window.label, reason)


def run_windows(windows: Iterable[WindowSpec], config: AnalysisConfig,
                selected_analyses: tuple[str, ...], logger,
                checkpoint_dir: str | None = None,
                resume: bool = False,
                worker=analyze_window) -> tuple[list[WindowResult], list[dict[str, str]]]:
    """Run independent windows, returning successful results and failures."""
    windows = list(windows)
    fingerprint = analysis_fingerprint(config, selected_analyses)
    results: list[WindowResult] = []
    failures: list[dict[str, str]] = []
    pending_windows = []
    reporter = ProgressReporter(
        total_windows=len(windows), logger=logger,
        interval=config.progress_interval)
    for window in windows:
        cached = (load_checkpoint(checkpoint_dir, window, fingerprint)
                  if resume and checkpoint_dir else None)
        if cached is not None:
            results.append(cached)
            if cached.nsamples and not cached.nframes:
                reporter.update(ProgressEvent(
                    window.label, cached.nsamples, cached.nsamples, done=True,
                    unit="samples", phase="diffusion"), force=True)
            else:
                reporter.update(ProgressEvent(
                    window.label, cached.nframes, cached.nframes, done=True), force=True)
            logger.info("[%s] resumed checkpoint (%d frames, %d samples)",
                        window.label, cached.nframes, cached.nsamples)
            _log_result_diagnostics(logger, window, cached)
        else:
            pending_windows.append(window)

    def accept(window: WindowSpec, result: WindowResult) -> None:
        results.append(result)
        if checkpoint_dir:
            save_checkpoint(checkpoint_dir, window, fingerprint, result)
        logger.info(
            "[%s] complete frames=%d samples=%d elapsed=%.1fs "
            "frame-rate=%.2f/s sample-rate=%.2f/s xi=%+.4f nm",
            window.label, result.nframes, result.nsamples,
            result.elapsed_seconds, result.frames_per_second,
            result.samples_per_second, result.xi)
        _log_result_diagnostics(logger, window, result)

    if not pending_windows:
        return results, failures

    if config.workers == 1:
        sink = _LocalProgressSink(reporter)
        for window in pending_windows:
            try:
                accept(window, worker(
                    window, config, selected_analyses, sink, verbose=False))
            except Exception as exc:
                failures.append({"label": window.label, "error": str(exc)})
                logger.exception("[%s] failed: %s", window.label, exc)
                if config.fail_fast:
                    raise
        return results, failures

    context = mp.get_context(config.start_method)
    progress_queue = context.Queue()
    try:
        with ProcessPoolExecutor(max_workers=config.workers,
                                 mp_context=context,
                                 initializer=_initialize_worker,
                                 initargs=(progress_queue, worker)) as executor:
            future_to_window = {
                executor.submit(_run_initialized_worker, window, config,
                                selected_analyses): window
                for window in pending_windows}
            remaining = set(future_to_window)
            while remaining:
                try:
                    reporter.update(progress_queue.get(timeout=0.25))
                except Empty:
                    pass
                for future in list(remaining):
                    if not future.done():
                        continue
                    remaining.remove(future)
                    window = future_to_window[future]
                    try:
                        accept(window, future.result())
                    except Exception as exc:
                        failures.append({"label": window.label, "error": str(exc)})
                        logger.error("[%s] failed: %s", window.label, exc,
                                     exc_info=True)
                        if config.fail_fast:
                            for other in remaining:
                                other.cancel()
                            raise
            while True:
                try:
                    reporter.update(progress_queue.get_nowait())
                except Empty:
                    break
    finally:
        progress_queue.close()
        progress_queue.join_thread()
    return results, failures
