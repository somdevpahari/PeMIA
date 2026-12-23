"""Low-overhead aggregate frame/window progress with rate and ETA."""

from __future__ import annotations

from dataclasses import dataclass
import logging
import math
import sys
import time


def format_duration(seconds: float) -> str:
    """Compact stable duration suitable for both logs and a TTY status line."""
    if not math.isfinite(seconds) or seconds < 0:
        return "--:--"
    seconds = int(round(seconds))
    hours, remainder = divmod(seconds, 3600)
    minutes, secs = divmod(remainder, 60)
    return f"{hours:d}:{minutes:02d}:{secs:02d}" if hours else f"{minutes:02d}:{secs:02d}"


@dataclass(slots=True)
class ProgressEvent:
    """Pickle-safe worker-to-parent progress message."""

    label: str
    completed_frames: int
    total_frames: int
    done: bool = False
    unit: str = "frames"
    phase: str = "trajectory"


class ProgressReporter:
    """Aggregate progress across serial or multiprocessing workers.

    Interactive terminals receive a single updating line.  Non-interactive
    jobs receive periodic normal log records, so scheduler logs remain useful.
    """

    def __init__(self, total_windows: int, logger: logging.Logger,
                 interval: float = 5.0, stream=None, interactive: bool | None = None):
        self.total_windows = int(total_windows)
        self.logger = logger
        self.interval = max(float(interval), 0.2)
        self.stream = stream or sys.stderr
        self.interactive = self.stream.isatty() if interactive is None else interactive
        self.started = time.monotonic()
        self.last_emit = 0.0
        self.frames: dict[tuple[str, str, str], int] = {}
        self.totals: dict[tuple[str, str, str], int] = {}
        self.phase_started: dict[tuple[str, str], float] = {}
        self.done: set[str] = set()

    def update(self, event: ProgressEvent, force: bool = False) -> str | None:
        now = time.monotonic()
        key = (event.label, event.phase, event.unit)
        phase_key = (event.phase, event.unit)
        self.frames[key] = int(event.completed_frames)
        self.totals[key] = int(event.total_frames)
        # A phase may be so fast that its first throttled event is already
        # non-zero or complete.  Using the run start avoids meaningless
        # trillion-unit/s rates from a near-zero first-event interval.
        self.phase_started.setdefault(phase_key, self.started)
        if event.done:
            self.done.add(event.label)
        if not force and now - self.last_emit < self.interval and not event.done:
            return None
        phase_elapsed = max(now - self.phase_started[phase_key], 1e-12)
        phase_items = [item for item in self.frames if item[1:] == phase_key]
        completed = sum(self.frames[item] for item in phase_items)
        known_total = sum(self.totals[item] for item in phase_items)
        discovered = len(phase_items)
        estimated_total = (known_total if discovered == self.total_windows else
                           int(round(known_total / discovered * self.total_windows))
                           if discovered else 0)
        rate = completed / phase_elapsed
        remaining = max(estimated_total - completed, 0)
        eta = remaining / rate if rate > 0 and estimated_total else float("nan")
        percentage = 100.0 * completed / estimated_total if estimated_total else 0.0
        total_marker = "" if discovered == self.total_windows else "~"
        message = (
            f"progress windows={len(self.done)}/{self.total_windows} "
            f"phase={event.phase} {event.unit}={completed}/{total_marker}{estimated_total} "
            f"({percentage:5.1f}%) rate={rate:7.2f} {event.unit}/s "
            f"elapsed={format_duration(now - self.started)} "
            f"eta={format_duration(eta)}")
        if self.interactive:
            self.stream.write("\r" + message)
            self.stream.flush()
            # The console handler filters this tagged copy so the updating TTY
            # line stays intact; the persistent file handler still records it.
            self.logger.info(message, extra={"inline_progress": True})
            if len(self.done) == self.total_windows:
                self.stream.write("\n")
        else:
            self.logger.info(message)
        self.last_emit = now
        return message
