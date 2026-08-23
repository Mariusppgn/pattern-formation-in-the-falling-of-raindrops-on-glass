"""Run the automated numerical and physical validation suite."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path


def main() -> None:
    repository_root = Path(__file__).resolve().parents[1]
    command = [sys.executable, "-m", "pytest", "-q"]
    raise SystemExit(subprocess.call(command, cwd=repository_root))


if __name__ == "__main__":
    main()

