"""Central logging configuration for console and persistent run logs."""

from __future__ import annotations

import logging
from pathlib import Path
import time


class _HideInlineProgress(logging.Filter):
    """Keep TTY progress records in the file without printing a second line."""

    def filter(self, record: logging.LogRecord) -> bool:
        return not bool(getattr(record, "inline_progress", False))


def configure_logging(level: str = "INFO", log_file: str | None = None) -> logging.Logger:
    """Configure the ``pemia`` logger without mutating the application's root logger."""
    logger = logging.getLogger("pemia")
    for handler in logger.handlers:
        handler.close()
    logger.handlers.clear()
    logger.setLevel(getattr(logging, level.upper()))
    logger.propagate = False
    console = logging.StreamHandler()
    console.setFormatter(logging.Formatter("%(levelname)s %(message)s"))
    console.addFilter(_HideInlineProgress())
    logger.addHandler(console)
    if log_file:
        path = Path(log_file)
        path.parent.mkdir(parents=True, exist_ok=True)
        file_handler = logging.FileHandler(path, mode="a", encoding="utf-8")
        formatter = logging.Formatter(
            "%(asctime)sZ %(levelname)s pid=%(process)d %(name)s %(message)s",
            datefmt="%Y-%m-%dT%H:%M:%S")
        formatter.converter = time.gmtime
        file_handler.setFormatter(formatter)
        logger.addHandler(file_handler)
    return logger
