"""Finding and running MYSTRAN (MIT licence, https://github.com/MYSTRANsolver/MYSTRAN) as a separate process: a free
Nastran-compatible solver that runs the exported bulk data file without NX, so the export and the OP2 reader can be
checked end to end. FEAB does not ship MYSTRAN.

Search order (`find_mystran`): the environment variable FEAB_MYSTRAN; `tools/mystran/mystran[.exe]` under the FEAB
folder; `mystran` in PATH (never the working folder, `feab.backends.find_tool`).
"""
from __future__ import annotations

import subprocess
import time
from pathlib import Path

from feab.backends import EXE, NO_WINDOW, find_tool


class MystranError(RuntimeError):
    pass


def find_mystran() -> Path | None:
    return find_tool("FEAB_MYSTRAN", "mystran", [f"mystran{EXE}"], ("mystran",))


def run_mystran(bdf: str | Path, exe: str | Path | None = None, timeout: float | None = 3600) -> dict:
    """Run MYSTRAN on `bdf` (in its folder); returns {"op2", "f06", "seconds", "exe"}; MystranError on a failure
    (exit code, FATAL in the F06, no OP2)."""
    bdf = Path(bdf).resolve()
    exe = Path(exe) if exe else find_mystran()
    if exe is None:
        raise MystranError(f"MYSTRAN not found: set FEAB_MYSTRAN or save it as tools/mystran/mystran{EXE} in the FEAB folder")
    t0 = time.perf_counter()
    log = bdf.with_suffix(".mystran.log")
    with open(log, "w", encoding="utf-8", errors="replace") as fl:
        try:
            p = subprocess.run([str(exe), bdf.name], cwd=bdf.parent, stdout=fl, stderr=subprocess.STDOUT,
                               stdin=subprocess.DEVNULL, timeout=timeout, creationflags=NO_WINDOW)
        except subprocess.TimeoutExpired:
            raise MystranError(f"MYSTRAN did not finish in {timeout} s") from None
    def _find(suffix: str) -> Path | None:
        for s in (suffix.upper(), suffix.lower()):
            q = bdf.with_suffix(s)
            if q.is_file():
                return q
        return None
    f06 = _find(".F06")
    text = f06.read_text(encoding="latin-1", errors="replace") if f06 else ""
    fatal = [ln.strip() for ln in text.splitlines() if "FATAL" in ln.upper()][:5]
    op2 = _find(".OP2")
    if p.returncode != 0 or fatal or op2 is None:
        raise MystranError("MYSTRAN ended with an error: " + (" | ".join(fatal) or f"code {p.returncode}, OP2 "
                           + ("written" if op2 else "missing")) + f" (log {log})")
    return {"op2": str(op2), "f06": str(f06) if f06 else None, "seconds": time.perf_counter() - t0, "exe": str(exe)}
