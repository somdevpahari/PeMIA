"""Atomic text/JSON output and provenance hashing utilities."""

from __future__ import annotations

from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
from typing import Any, Iterator, TextIO

import numpy as np


def safe_label(label: str) -> str:
    """Map a window label to one portable filename component."""
    return "".join(
        character if character.isalnum() or character in "-_." else "_"
        for character in str(label))


@contextmanager
def atomic_text(path: str | Path) -> Iterator[TextIO]:
    """Write a UTF-8 text file and atomically replace the destination on success."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    try:
        with temporary.open("w", encoding="utf-8", newline="") as handle:
            yield handle
            handle.flush()
            os.fsync(handle.fileno())
        temporary.replace(path)
    finally:
        if temporary.exists():
            temporary.unlink()


def json_safe(value: Any):
    """Convert NumPy/path/non-finite values into strict JSON-compatible data."""
    if isinstance(value, dict):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [json_safe(item) for item in value]
    if isinstance(value, np.ndarray):
        return json_safe(value.tolist())
    if isinstance(value, np.generic):
        return json_safe(value.item())
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def write_json(path: str | Path, payload: Any) -> None:
    """Atomically write strict, deterministic JSON."""
    with atomic_text(path) as handle:
        json.dump(json_safe(payload), handle, indent=2, sort_keys=True,
                  ensure_ascii=False, allow_nan=False)
        handle.write("\n")


def sha256_file(path: str | Path, chunk_size: int = 1024 * 1024) -> str:
    """Stream a file into SHA-256 without loading trajectories into memory."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def source_tree_hash(root: str | Path) -> str:
    """Hash relative names and bytes of every package Python source file."""
    root = Path(root)
    digest = hashlib.sha256()
    for path in sorted(root.rglob("*.py")):
        digest.update(str(path.relative_to(root)).encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()
