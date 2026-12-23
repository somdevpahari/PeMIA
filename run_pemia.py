#!/usr/bin/env python3
"""Source-tree launcher; installation instead provides the ``pemia`` command."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from pemia.cli import main  # noqa: E402


if __name__ == "__main__":
    raise SystemExit(main())

