"""Compile the kernel before it is needed. Numba compiles a function at its first call, so the first analysis after an installation
or an update of FEAB took 40 s more than the next one. `start` does it beside the open window: in a few processes of low
priority, the functions of a static analysis first. What they are done with lies in the cache of Numba, where every later
process finds it; an analysis that comes sooner compiles the rest itself, as it always did.

`KERNEL` names each function with the types that the analyses call it with (i, j = int64, int32; f = float64; b = bool; a digit = the
dimensions of an array); an optional module names its own (`Module.kernels`). A wrong or missing row costs only time: `tests/test_precompile.py` compares the list with the calls."""
from __future__ import annotations

import contextlib
import hashlib
import importlib
import os
import platform
import subprocess
import sys
from pathlib import Path

from feab import modules
from feab.kernel import usable_cpus
from feab.mesh import child_env

KERNEL = """
assembly._node_graph i i2 i1 i1 i
recovery._recover_scatter i2 i i j2 f4 f4 f3 i1 f2 j1 i
recovery._recover_batch f2 i2 i i i1 f3 f2 f1 f2 b f2 f3 f f2 f4 f4
assembly._batch_K f2 i2 i i i1 f3 f3 f f3 f1
assembly._scatter_K i2 i i i1 f1 i1 j1 f1 f1 f3 j1 i
assembly.assemble_K f2 i2 i1 f3 i1 f1 i1 j1 f1 f1 f3 f
assembly.dof_pattern i i1 i1 i1 i
spmv._sym_matvec j1 j1 f1 j1 j1 f1 f1 f2 f2
heat._batch_KM f2 i2 i i i1 f3 f1 b f3 f f2 f3 f1 f2 f3 f3 f1
assembly._thermal_batch f2 i2 i i i1 f3 f1 f2 f2 f3 f f4 b3
mass.batch_m f2 i2 i i f1 f2 f3 f1 f2 f f3
heat._recover_batch f2 i2 i i i1 f3 f2 f3 f f2 f4 f4
assembly._thermal_scatter i2 i i f4 b3 f2 j1 i
heat._scatter_KM i2 i i b i1 f1 i1 j1 f1 f1 f1 f3 f3 j1 i
mass._scatter_M i2 i i f1 i i1 i1 j1 f1 f3 j1 i
heat._recover_scatter i2 i i j2 f4 f4 f3 i1 f2 j1 i
constraints._scatter_mapped i2 i i i1 i1 f1 f1 i1 j1 f1 f1 f3 j1 i
assembly.group_pairs_csr i1 i1
assembly.add_blocks i2 f3 i1 f1 i1 j1 f1 f1
geometric._batch_KG f2 i2 i i i1 f3 f1 f1 f1 b f2 f3 f f3 f2
constraints._scatter_mapped_M i2 i i f1 i1 i1 f1 i1 j1 f1 f3 j1 i
mass._lumped_batch f2 i2 i i f1 f2 f3 f1 f2 f f1 f2
mass._lumped_scatter i2 i i f2 f1
nonlinear._batch_tl f2 i2 i i i1 f3 f1 f3 f f3 f2 f2 f1
nonlinear._scatter_tl i2 i i i1 i1 j1 f1 f1 f3 f2 f1 j1 i
assembly._element_energies f2 i2 i1 f3 f2 f3 f f2
cavity._visibility f2 f f3 f3 i b1 i1 f3 f2 f2 i1 i1 i1 i1 i1 i1 i1 b1 b1 f2
cavity._group_shape f3 f2 i1 i1 f b1 b1
cavity._view_factors f3 f2 f1 f1 f2 i1 f2 f1 f1 i f2
"""
PARTS = 4                                    # shares of the list; one process takes one or more of them
_running: list[subprocess.Popen] = []        # kept, so that nobody waits for them


def rows() -> list[tuple[str, tuple]]:
    """("module.function", Numba types of its arguments) of every row of `KERNEL` and of the active modules."""
    from numba import types
    scalar = {"i": types.int64, "j": types.int32, "f": types.float64, "b": types.boolean}
    out = []
    for package, table in [("feab.kernel", KERNEL), *((m.package, m.kernels) for m in modules.active())]:
        for name, *args in map(str.split, table.strip().splitlines()):
            out.append((f"{package}.{name}", tuple(types.Array(scalar[a[0]], int(a[1:]), "C") if a[1:] else scalar[a] for a in args)))
    return out


def function(name: str):
    """The compiled function of a row."""
    module, _, fn = name.rpartition(".")
    return getattr(importlib.import_module(module), fn)


def _stamp() -> str:
    """What a compiled function depends on, as Numba sees it: the source files (their time and size), Numba and the processor."""
    from importlib.metadata import version
    folders = [Path(__file__).parent, *(Path(importlib.import_module(m.package).__file__).parent for m in modules.active() if m.kernels)]
    files = [(str(p), st.st_mtime_ns, st.st_size) for d in folders for p in sorted(d.glob("*.py")) for st in [p.stat()]]
    return hashlib.sha256(repr((files, version("numba"), sys.version, platform.processor())).encode()).hexdigest()


def _mark(part: int) -> Path:
    """The file that tells that a share is compiled for this copy of FEAB: it holds the stamp."""
    here = hashlib.sha256(str(Path(__file__).parent).encode()).hexdigest()[:12]
    return Path(os.environ["NUMBA_CACHE_DIR"]) / f"compiled_{here}_{part}"


def missing() -> list[int]:
    """The shares that are not compiled yet; none when Numba has no cache folder."""
    if not os.environ.get("NUMBA_CACHE_DIR"):
        return []
    stamp, out = _stamp(), []
    for part in range(PARTS):
        try:
            done = _mark(part).read_text(encoding="utf-8") == stamp
        except (OSError, UnicodeDecodeError):
            done = False
        if not done:
            out.append(part)
    return out


def start() -> list[subprocess.Popen]:
    """Compile what is missing in child processes of low priority and return them at once. They end by themselves, also when the
    program ends sooner."""
    parts = missing()
    n = min(len(parts), max(1, usable_cpus() // 2))
    low = 0x08000000 | 0x4000 if os.name == "nt" else 0       # CREATE_NO_WINDOW, BELOW_NORMAL_PRIORITY_CLASS
    out = [subprocess.Popen([sys.executable, "-P", "-m", "feab.kernel.precompile", *map(str, parts[i::n])], stdin=subprocess.DEVNULL,
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=child_env(**modules.environment()),
                            creationflags=low, cwd=os.environ["NUMBA_CACHE_DIR"]) for i in range(n)]
    _running.extend(out)
    return out


def main(parts: list[str]) -> int:
    if os.name != "nt":
        os.nice(10)
    stamp = _stamp()                                          # before: a file changed meanwhile is compiled again
    for part in map(int, parts):
        for name, types in rows()[part::PARTS]:
            with contextlib.suppress(Exception):              # the analysis that needs it reports the error
                function(name).compile(types)
        with contextlib.suppress(OSError):
            _mark(part).write_text(stamp, encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
