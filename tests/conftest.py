"""
Makes `import fermentation...` work when running pytest from anywhere,
without requiring the package to be pip-installed. Mirrors the
`sys.path.insert(0, '../src')` pattern already used at the top of every
notebook, but resolved relative to this file's own location instead of
the current working directory, so `pytest` works the same whether it's
invoked from the repo root, from tests/, or from an IDE.
"""

import sys
from pathlib import Path

SRC = Path(__file__).resolve().parent.parent / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))
