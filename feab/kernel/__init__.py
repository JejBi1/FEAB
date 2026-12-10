"""Numerical kernel: reference elements, assembly, recovery, load integration, solver engines.

Numba kernels are compiled on first use and cached (`cache=True`) outside the project folder when `NUMBA_CACHE_DIR`
is not set explicitly.
"""
from __future__ import annotations

import os
import tempfile
from pathlib import Path



def usable_cpus() -> int:
    """The processors this process may run on: the affinity mask on Linux (a cluster job gets the cores it asked for,
    not those of the whole node), else `os.cpu_count()`."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        return os.cpu_count() or 1


def _cache_root() -> Path:
    """LOCALAPPDATA on Windows, else XDG_CACHE_HOME or ~/.cache (kept between the jobs of a cluster user), else the
    temporary folder."""
    if os.environ.get("LOCALAPPDATA"):
        return Path(os.environ["LOCALAPPDATA"])
    if os.name != "nt":
        xdg = os.environ.get("XDG_CACHE_HOME", "")
        if not xdg:
            try:                                          # no HOME and no passwd entry (a container, a batch job)
                home = Path.home()
                xdg = str(home / ".cache") if home.is_dir() else ""
            except (RuntimeError, KeyError, OSError):
                xdg = ""
        if xdg:
            return Path(xdg)
    return Path(tempfile.gettempdir())


if "NUMBA_CACHE_DIR" not in os.environ:
    _cache_dir = _cache_root() / "FEAB" / "numba_cache"
    try:
        _cache_dir.mkdir(parents=True, exist_ok=True)
    except OSError:                                       # a read-only home: the temporary folder
        _cache_dir = Path(tempfile.gettempdir()) / "FEAB" / "numba_cache"
        _cache_dir.mkdir(parents=True, exist_ok=True)
    os.environ["NUMBA_CACHE_DIR"] = str(_cache_dir)
if "NUMBA_NUM_THREADS" not in os.environ and usable_cpus() < (os.cpu_count() or 1):
    os.environ["NUMBA_NUM_THREADS"] = str(usable_cpus())     # Numba would start a thread per core of the node
