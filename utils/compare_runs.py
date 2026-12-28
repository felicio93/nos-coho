#!/usr/bin/env python3
"""Moved to the coho.compare package: `coho compare <mode> ...` or
`python -m coho.compare <mode> ...`. This script is kept so that existing
commands keep working (same modes and options)."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from coho.compare.cli import *  # noqa: F401,F403,E402
from coho.compare.cli import main  # noqa: E402

if __name__ == "__main__":
    main()
