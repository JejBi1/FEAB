"""Numerical kernel: reference elements, assembly, recovery, load integration, solver engines.

Numba kernels are compiled on first use and cached (`cache=True`) outside the project folder when `NUMBA_CACHE_DIR`
is not set explicitly: in the cache folder of the user (`feab.modules.cache_root`), else (a read-only home, a full quota)
in a private folder in the temporary folder (`feab.modules.private_temp`). Never in a folder of a fixed name in the
shared temporary folder: Numba unpickles the index files of its cache, so a planted one would run code.
"""
from __future__ import annotations

import os
from pathlib import Path

from feab.modules import cache_root, private_temp


def usable_cpus() -> int:
    """The processors this process may run on: the affinity mask on Linux (a cluster job gets the cores it asked for,
    not those of the whole node), else `os.cpu_count()`."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        return os.cpu_count() or 1


def _numba_cache_dir() -> Path | None:
    """The folder of the Numba cache (made), or None when no private folder can be made (Numba's own places then)."""
    for root in (cache_root, private_temp):               # a read-only home: the private temporary folder
        base = root()
        if base is None:
            continue
        d = base / "FEAB" / "numba_cache"
        try:
            d.mkdir(parents=True, exist_ok=True)
            return d
        except OSError:
            continue
    return None


if "NUMBA_CACHE_DIR" not in os.environ:
    _cache_dir = _numba_cache_dir()
    if _cache_dir is not None:
        os.environ["NUMBA_CACHE_DIR"] = str(_cache_dir)
if "NUMBA_NUM_THREADS" not in os.environ and usable_cpus() < (os.cpu_count() or 1):
    os.environ["NUMBA_NUM_THREADS"] = str(usable_cpus())     # Numba would start a thread per core of the node
