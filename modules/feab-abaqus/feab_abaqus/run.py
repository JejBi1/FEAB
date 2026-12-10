"""Finding and running Abaqus/Standard as a separate process, and reading its odb through `abaqus python`
(`odb_extract.py`). FEAB does not ship Abaqus; a licensed installation is needed.

Search order (`find_abaqus`): the environment variable FEAB_ABAQUS (the abaqus command, e.g.
C:\\SIMULIA\\Commands\\abaqus.bat); `abaqus` in PATH.
"""
from __future__ import annotations

import subprocess
import time
from pathlib import Path

import numpy as np

from feab.backends import NO_WINDOW, find_tool

HERE = Path(__file__).resolve().parent
LICENSE_HINTS = ("Error checking out Abaqus license", "FLEXnet Licensing error", "License server")


class AbaqusError(RuntimeError):
    pass


class LicenseError(AbaqusError):
    pass


def find_abaqus() -> Path | None:
    """FEAB_ABAQUS, else tools/abaqus of the FEAB tree, else `abaqus` in PATH (`feab.backends.find_tool`)."""
    return find_tool("FEAB_ABAQUS", "abaqus", ["abaqus.bat", "abaqus.exe"], ("abaqus",))


def _tail(path: Path, n: int = 15) -> str:
    try:
        return "\n".join(path.read_text(encoding="utf-8", errors="replace").splitlines()[-n:])
    except OSError:
        return ""


def _exe(exe) -> str:
    e = Path(exe) if exe else find_abaqus()
    if e is None:
        raise AbaqusError("Abaqus not found: set FEAB_ABAQUS or put the abaqus command in PATH")
    return str(e)


def run_job(workdir: str | Path, job: str, *, exe: str | Path | None = None, cpus: int = 1,
            timeout: float | None = 7200, extra: tuple[str, ...] = ()) -> dict:
    """`abaqus job=<job> interactive` in `workdir` (the input <job>.inp there); returns {"seconds", "exe", "log"}.
    LicenseError when no licence could be checked out, AbaqusError on any other failure (the tail of the .msg / .dat)."""
    wd = Path(workdir).resolve()
    exe = _exe(exe)
    log = wd / f"{job}.abaqus.log"
    t0 = time.perf_counter()
    cmd = [exe, f"job={job}", "interactive", "ask_delete=OFF", f"cpus={int(cpus)}", *extra]
    with open(log, "w", encoding="utf-8", errors="replace") as fl:
        try:
            p = subprocess.run(cmd, cwd=wd, stdout=fl, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, timeout=timeout,
                               creationflags=NO_WINDOW)
        except subprocess.TimeoutExpired:
            raise AbaqusError(f"Abaqus did not finish in {timeout} s ({wd})") from None
    text = log.read_text(encoding="utf-8", errors="replace")
    if any(h in text for h in LICENSE_HINTS):
        raise LicenseError("no Abaqus licence could be checked out (is the licence server running?):\n" + _tail(log))
    odb = wd / f"{job}.odb"
    if p.returncode != 0 or "exited with errors" in text or not odb.is_file():
        detail = _tail(wd / f"{job}.dat") or _tail(wd / f"{job}.msg") or _tail(log)
        raise AbaqusError(f"Abaqus job {job} failed (exit code {p.returncode}) in {wd}:\n{detail}")
    return {"seconds": time.perf_counter() - t0, "exe": exe, "log": str(log), "odb": str(odb)}


def run_python(script: str | Path, args: list[str], workdir: str | Path, *, exe: str | Path | None = None,
               timeout: float | None = 3600, cae: bool = False) -> str:
    """`abaqus python <script> <args>` (or `abaqus cae noGUI=<script> -- <args>` with `cae`) in `workdir`; returns the
    output. AbaqusError on a failure."""
    exe = _exe(exe)
    cmd = [exe, "cae", f"noGUI={script}", "--", *args] if cae else [exe, "python", str(script), *args]
    p = subprocess.run(cmd, cwd=Path(workdir), capture_output=True, text=True, errors="replace", timeout=timeout,
                       stdin=subprocess.DEVNULL, creationflags=NO_WINDOW)
    out = (p.stdout or "") + (p.stderr or "")
    if any(h in out for h in LICENSE_HINTS):
        raise LicenseError("no Abaqus licence could be checked out:\n" + out[-2000:])
    if p.returncode != 0:
        raise AbaqusError(f"abaqus {'cae' if cae else 'python'} {Path(script).name} failed (exit code {p.returncode}):\n"
                          + out[-3000:])
    return out


def read_odb(workdir: str | Path, job: str, **kw) -> dict:
    """The arrays of `odb_extract.py` of <job>.odb in `workdir` (numpy, keys as described there)."""
    wd = Path(workdir).resolve()
    out = wd / f"{job}_results.npz"
    run_python(HERE / "odb_extract.py", [f"{job}.odb", out.name], wd, **kw)
    with np.load(out) as z:
        return {k: z[k] for k in z.files}
