#!/usr/bin/env python3
"""Run the modular suite and both reference regression suites."""

from pathlib import Path
import os
import subprocess
import sys


ROOT = Path(__file__).resolve().parent


def run(command, cwd, env=None):
    print("+", " ".join(command), f"(cwd={cwd})", flush=True)
    return subprocess.run(command, cwd=cwd, env=env, check=False).returncode


def main() -> int:
    environment = os.environ.copy()
    environment["PYTHONPATH"] = str(ROOT / "src")
    modular = run(
        [sys.executable, "-m", "unittest", "discover", "-s", "tests/unit", "-v"],
        ROOT, environment)
    integration = run(
        [sys.executable, "-m", "unittest", "discover", "-s",
         "tests/integration", "-v"],
        ROOT, environment)
    legacy = run(
        [sys.executable, "-m", "unittest", "-v",
         "test_pemia_desolvation_rev2.py", "test_pemia_xi_resolved_rev6.py"],
        ROOT / "tests" / "reference")
    if modular or integration or legacy:
        print(f"FAILED: modular={modular} integration={integration} legacy={legacy}")
        return 1
    print("PASS: modular, integration/skip, and reference suites")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
