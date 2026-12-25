"""Resolve a requested PACF cutoff against the saved grid and block maps."""

from __future__ import annotations

from collections.abc import Mapping
from decimal import Decimal, InvalidOperation
from numbers import Real

from ..errors import ConfigurationError


def validate_cutoff(cutoff: float) -> None:
    """Zero selects the full curve. A positive threshold must be below one."""
    if (isinstance(cutoff, bool) or not isinstance(cutoff, Real)
            or not 0 <= cutoff < 1):
        raise ConfigurationError(
            f"PACF sensitivity cutoff must be finite and in [0, 1), got {cutoff!r}")


def validate_request(cutoff: float | None, estimators: tuple[str, ...], *,
                     has_blocks: bool, has_metadata: bool) -> None:
    """Enforce the same contract at the workflow and reader boundaries."""
    if cutoff is None:
        return
    validate_cutoff(cutoff)
    if "pacf" not in estimators:
        raise ConfigurationError("--pacf-sensitivity-cutoff requires the PACF estimator")
    missing = [flag for flag, present in (("--diffusion-blocks", has_blocks),
                                          ("--metadata", has_metadata)) if not present]
    if missing:
        raise ConfigurationError(
            f"--pacf-sensitivity-cutoff {cutoff} requires {' and '.join(missing)}")


def _key(raw: object, context: str) -> Decimal:
    # Preserve distinct decimal keys, including positive values so small that
    # float(key) would otherwise select the special full-lag value zero.
    try:
        value = Decimal(str(raw))
    except InvalidOperation as exc:
        raise ConfigurationError(f"{context}: invalid PACF cutoff {raw!r}") from exc
    if not value.is_finite():
        raise ConfigurationError(f"{context}: non-finite PACF cutoff {raw!r}")
    return value


def resolve_cutoff(metadata: dict, cutoff: float) -> float:
    """Require the exact grid value and a unique legacy storage key, if known."""
    validate_cutoff(cutoff)
    config = metadata.get("config", {})
    if not isinstance(config, dict):
        raise ConfigurationError("metadata config must be an object")
    if "sensitivity_cutoffs" not in config:
        return cutoff
    grid = config["sensitivity_cutoffs"]
    if not isinstance(grid, (list, tuple)):
        raise ConfigurationError("metadata sensitivity_cutoffs must be a list")
    values = [_key(raw, "metadata sensitivity_cutoffs") for raw in grid]
    if any(not 0 <= value < 1 for value in values):
        raise ConfigurationError("metadata sensitivity_cutoffs must lie in [0, 1)")
    if Decimal(str(cutoff)) not in values:
        raise ConfigurationError(f"metadata grid lacks PACF sensitivity cutoff {cutoff}")
    # The estimator wrote f"{value:g}" keys, losing precision after six
    # significant digits. Reject requests whose stored entry may be overwritten.
    legacy_keys = [Decimal(f"{float(v):g}") for v in values]
    if legacy_keys.count(Decimal(f"{cutoff:g}")) != 1:
        raise ConfigurationError(f"ambiguous PACF sensitivity cutoff {cutoff} in metadata grid")
    return cutoff


def saved_diffusion(mapping: Mapping, cutoff: float, *, context: str,
                    has_grid: bool = False) -> float | None:
    """Read one eligible block. A present null represents an unavailable D."""
    validate_cutoff(cutoff)
    if not isinstance(mapping, Mapping):
        raise ConfigurationError(f"{context}: missing or invalid PACF sensitivity map")
    target = Decimal(str(cutoff))
    # Accept a rounded key only after resolve_cutoff verified the original grid.
    legacy = Decimal(f"{cutoff:g}") if has_grid else target
    matches = [value for key, value in mapping.items()
               if _key(key, context) in (target, legacy)]
    if not matches:
        raise ConfigurationError(f"{context} lacks PACF sensitivity cutoff {cutoff}")
    if len(matches) != 1:
        raise ConfigurationError(f"{context}: ambiguous PACF sensitivity cutoff {cutoff}")
    value = matches[0]
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, (str, Real)):
        raise ConfigurationError(f"{context}: invalid diffusion at PACF cutoff {cutoff}")
    try:
        return float(value)
    except (ValueError, OverflowError) as exc:
        raise ConfigurationError(
            f"{context}: invalid diffusion at PACF cutoff {cutoff}") from exc
