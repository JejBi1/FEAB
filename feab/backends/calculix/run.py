"""Finding and running the CalculiX executable (ccx) as a separate process.

Search order (`find_ccx`):
1. the environment variable FEAB_CCX (a path to any ccx executable);
2. the FEA Studio build: `tools/calculix/**/ccx_spooles[.exe]` (also `ccx_pastix`, `ccx_2.23`, two levels deep) under
   the FEAB folder and in the installed FEA Studio (`%LOCALAPPDATA%/Programs/FEA Studio`);
3. `ccx_2.23` or `ccx` in PATH (`feab.backends.which`: absolute PATH entries only, never the working folder).

The path found is absolute, so starting it does not depend on the working folder either.

Threads: OMP_NUM_THREADS, CCX_NPROC_STIFFNESS and CCX_NPROC_RESULTS = `threads`. The SPOOLES equation solver gets more
than one thread only when `ccx -v` prints both markers of the checked, ordered multi-threaded factorization of the FEA
Studio build (FEA_SPOOLES_FACTOR_CHECK=2, FEA_SPOOLES_ORDERED_ASSEMBLY=1): the multi-threaded SPOOLES of other builds gave
wrong results without a message. FEAB reads only the text that the program prints; it links no CalculiX code.
"""
from __future__ import annotations

import functools
import os
import subprocess
import sys
import time
from pathlib import Path

from feab.backends import EXE, NO_WINDOW, find_tool
from feab.kernel import usable_cpus

NAMES = ("ccx_spooles", "ccx_pastix", "ccx_2.23")
SAFE_THREAD_MARKERS = ("FEA_SPOOLES_FACTOR_CHECK=2", "FEA_SPOOLES_ORDERED_ASSEMBLY=1")


class CcxError(RuntimeError):
    """ccx failed (exit code, *ERROR in the output, no 'Job finished', time limit or cancel)."""


class CcxNotFound(CcxError):
    pass


def find_ccx() -> Path | None:
    """The ccx executable (see the module text) or None."""
    return find_tool("FEAB_CCX", "calculix", [f"{d}{n}{EXE}" for n in NAMES for d in ("", "*/", "*/*/")], ("ccx_2.23", "ccx"))


@functools.lru_cache(maxsize=8)
def _version(exe: str, mtime_ns: int) -> str:     # noqa: V107 - the modification time is part of the cache key: a new build is asked again
    try:
        r = subprocess.run([exe, "-v"], capture_output=True, text=True, encoding="latin-1", timeout=60,
                           creationflags=NO_WINDOW, cwd=Path(exe).parent)   # not the current folder (DLL search order)
    except (OSError, subprocess.TimeoutExpired):
        return ""
    return (r.stdout or "") + (r.stderr or "")


def version_info(exe: str | Path | None = None) -> dict:
    """{'exe', 'version', 'threaded_spooles'} from the text of `ccx -v`."""
    exe = Path(exe) if exe else find_ccx()
    if exe is None or not exe.is_file():
        raise CcxNotFound("CalculiX (ccx) was not found: set FEAB_CCX to the ccx executable")
    txt = _version(str(exe), exe.stat().st_mtime_ns)
    ver = next((ln.split("Version", 1)[1].strip() for ln in txt.splitlines() if "Version" in ln), "")
    return {"exe": str(exe), "version": ver, "threaded_spooles": all(m in txt for m in SAFE_THREAD_MARKERS)}


def default_threads() -> int:
    return max(1, usable_cpus() // 2)


def ccx_env(threads: int, threaded_spooles: bool) -> dict:
    env = dict(os.environ)
    t = str(max(1, int(threads)))
    env.update(OMP_NUM_THREADS=t, CCX_NPROC_STIFFNESS=t, CCX_NPROC_RESULTS=t, OMP_DYNAMIC="FALSE",
               CCX_NPROC_EQUATION_SOLVER=t if threaded_spooles else "1")
    return env


def _tail(path: Path, n: int = 12) -> str:
    try:
        lines = path.read_text(encoding="latin-1", errors="replace").strip().splitlines()
    except OSError:
        return ""
    return "\n".join(lines[-n:])


PROGRESS_EVERY = 2.0                       # s between the progress lines of a running ccx job


def sta_progress(path: Path) -> str:
    """The last converged increment of a running ccx job from its .sta (rows STEP INC ATT ITRS TOT.TIME STEP.TIME INC.TIME):
    'step 2 increment 14, total time 1.37' ("" when there is none yet)."""
    try:
        with open(path, "rb") as f:
            f.seek(0, 2)
            f.seek(max(f.tell() - 2000, 0))
            rows = f.read().decode("latin-1", errors="replace").splitlines()
    except OSError:
        return ""
    for ln in reversed(rows):
        p = ln.split()
        if len(p) >= 5 and all(x.isdigit() for x in p[:4]):
            try:
                return f"step {p[0]} increment {p[1]}, total time {float(p[4]):.6g}"
            except ValueError:
                return f"step {p[0]} increment {p[1]}"
    return ""


def run_ccx(workdir: str | Path, job: str, *, exe: str | Path | None = None, threads: int = 0, timeout: float | None = None,
            cancel=None, accept_incomplete: bool = False) -> dict:
    """Run `ccx -i job` in `workdir` (no window on Windows); the output goes to `job.log`.

    `cancel` = an object with `is_set()` (threading.Event) or a callable returning True to stop. Raises CcxError with the
    tail of the log on any failure; with `accept_incomplete` an *ERROR after at least one converged increment (the
    .sta file; a load the structure cannot carry: no convergence) returns with 'incomplete' = the error line.
    Returns {'exe', 'version', 'threads', 'equation_solver_threads', 'seconds', 'log', 'incomplete'}."""
    vi = version_info(exe)
    wd = Path(workdir)
    if not (wd / f"{job}.inp").is_file():
        raise CcxError(f"no input {job}.inp in {wd}")
    threads = int(threads) if threads and threads > 0 else default_threads()
    env = ccx_env(threads, vi["threaded_spooles"])
    log = wd / f"{job}.log"
    for ext in ("frd", "dat", "sta", "cvg"):             # of an older run: they must not pass for the result of this one
        (wd / f"{job}.{ext}").unlink(missing_ok=True)
    stopped = ""
    t0 = time.perf_counter()
    with open(log, "w", encoding="latin-1", errors="replace") as lf:
        proc = subprocess.Popen([vi["exe"], "-i", job], cwd=wd, stdout=lf, stderr=subprocess.STDOUT, env=env,
                                creationflags=NO_WINDOW)
        shown, next_line = "", t0 + PROGRESS_EVERY
        while proc.poll() is None:
            now = time.perf_counter()
            if now >= next_line:                 # a "stage:" line for the progress of the window and of feab_status
                next_line = now + PROGRESS_EVERY
                pr = sta_progress(wd / f"{job}.sta")
                if pr and pr != shown:
                    shown = pr
                    print(f"stage: CalculiX {pr} ({now - t0:.0f} s)", file=sys.stderr, flush=True)
            if cancel is not None and (cancel.is_set() if hasattr(cancel, "is_set") else cancel()):
                stopped = "cancelled"
            elif timeout is not None and time.perf_counter() - t0 > timeout:
                stopped = f"time limit {timeout:g} s exceeded"
            if stopped:
                proc.kill()
                proc.wait()
                break
            time.sleep(0.05)
    rc = proc.returncode
    seconds = time.perf_counter() - t0
    out = log.read_text(encoding="latin-1", errors="replace")
    if stopped:
        raise CcxError(f"CalculiX stopped: {stopped}\n{_tail(log)}")
    errors = [ln.strip() for ln in out.splitlines() if "*ERROR" in ln]
    incomplete = ""
    if errors or rc != 0 or "Job finished" not in out:
        why = errors[0] if errors else (f"exit code {rc}" if rc != 0 else "no 'Job finished' in the output")
        sta = wd / f"{job}.sta"
        converged = sta.is_file() and any(ln.split()[:1] and ln.split()[0].isdigit()
                                          for ln in sta.read_text(encoding="latin-1", errors="replace").splitlines())
        if not (accept_incomplete and converged):
            raise CcxError(f"CalculiX failed ({why}); log {log}:\n{_tail(log)}")
        incomplete = why
    return {"exe": vi["exe"], "version": vi["version"], "threads": threads,
            "equation_solver_threads": int(env["CCX_NPROC_EQUATION_SOLVER"]), "seconds": round(seconds, 3), "log": str(log),
            "incomplete": incomplete}
