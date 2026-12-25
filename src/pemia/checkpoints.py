"""Atomic per-window checkpoints for safe resume after long analyses."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import pickle
from typing import Any

from . import __version__
from .io_utils import safe_label, source_tree_hash
from .models import AnalysisConfig, WindowResult, WindowSpec


def analysis_fingerprint(config: AnalysisConfig,
                         selected_analyses: tuple[str, ...]) -> str:
    """Hash scientific options while excluding runtime/output-only choices."""
    payload = config.to_dict()
    for key in ("out", "analyses", "workers", "start_method",
                "progress_interval", "log_level", "log_file", "dry_run",
                "fail_fast", "table_decimals", "nominal_core_label"):
        payload.pop(key, None)
    payload["resolved_analyses"] = list(selected_analyses)
    payload["suite_version"] = __version__
    payload["source_tree_sha256"] = source_tree_hash(Path(__file__).resolve().parent)
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":"),
                         allow_nan=False).encode()
    return hashlib.sha256(encoded).hexdigest()


def _source_signature(window: WindowSpec) -> dict[str, Any]:
    signature = {}
    for role, value in (("topology", window.topology),
                        ("trajectory", window.trajectory),
                        ("pullx", window.pullx)):
        if not value:
            continue
        path = Path(value)
        try:
            stat = path.stat()
            signature[role] = {
                "path": str(path.resolve()), "size": stat.st_size,
                "mtime_ns": stat.st_mtime_ns}
        except OSError:
            signature[role] = {"path": str(path), "size": None, "mtime_ns": None}
    return signature


def checkpoint_path(directory: str | Path, label: str) -> Path:
    """Return a filesystem-safe deterministic checkpoint path."""
    return Path(directory) / f"{safe_label(label)}.pemia.pkl"


def save_checkpoint(directory: str | Path, window: WindowSpec,
                    fingerprint: str, result: WindowResult) -> Path:
    """Atomically publish a trusted local checkpoint after a window completes."""
    path = checkpoint_path(directory, window.label)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    payload = {
        "format": 1, "fingerprint": fingerprint,
        "source_signature": _source_signature(window), "result": result}
    with temporary.open("wb") as handle:
        pickle.dump(payload, handle, protocol=pickle.HIGHEST_PROTOCOL)
        handle.flush()
    temporary.replace(path)
    return path


def load_checkpoint(directory: str | Path, window: WindowSpec,
                    fingerprint: str) -> WindowResult | None:
    """Load only a matching local checkpoint; stale inputs/options are ignored."""
    path = checkpoint_path(directory, window.label)
    if not path.exists():
        return None
    try:
        with path.open("rb") as handle:
            payload = pickle.load(handle)
    except (OSError, pickle.PickleError, EOFError, AttributeError,
            ImportError, TypeError, ValueError):
        return None
    if payload.get("format") != 1 or payload.get("fingerprint") != fingerprint:
        return None
    if payload.get("source_signature") != _source_signature(window):
        return None
    result = payload.get("result")
    return result if isinstance(result, WindowResult) else None
