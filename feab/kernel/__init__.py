"""Numerical kernel: reference elements, assembly, recovery, load integration, solver engines.

Numba kernels are compiled on first use and cached (`cache=True`) outside the project folder when `NUMBA_CACHE_DIR`
is not set explicitly.
"""
from __future__ import annotations

import os
import tempfile
from pathlib import Path

if "NUMBA_CACHE_DIR" not in os.environ:
    _cache_dir = Path(os.environ.get("LOCALAPPDATA") or tempfile.gettempdir()) / "FEAB" / "numba_cache"
    _cache_dir.mkdir(parents=True, exist_ok=True)
    os.environ["NUMBA_CACHE_DIR"] = str(_cache_dir)
