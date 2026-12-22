"""Run control: stop a running mesh or solve. Commands of the session registered from this module
(`@command` free functions: the first parameter is the session, named `self` like a method)."""
from __future__ import annotations

import os
import subprocess
from pathlib import Path

from feab.app.session import Session, command
from feab.mesh import cancel_meshing


def taskkill() -> str:
    """The full path of taskkill.exe: a bare name would be looked up in the working folder first."""
    root = os.environ.get("SystemRoot", "")
    return os.path.join(root if root and Path(root).is_absolute() else r"C:\Windows", "System32", "taskkill.exe")


def kill_tree(proc: subprocess.Popen) -> None:
    """End a child process and everything it started (CalculiX beside the compute worker)."""
    if proc.poll() is not None:
        return
    try:
        if os.name == "nt":
            subprocess.run([taskkill(), "/F", "/T", "/PID", str(proc.pid)], capture_output=True, timeout=10,
                           creationflags=0x08000000)
        else:
            try:
                import psutil
                for ch in psutil.Process(proc.pid).children(recursive=True):
                    ch.kill()
            except Exception:                                   # noqa: BLE001 - no psutil / the child is gone already
                pass
    except (OSError, subprocess.SubprocessError):
        pass
    try:
        proc.kill()
    except OSError:
        pass


@command(readonly=True)
def cancel(self: Session) -> dict:
    """Stop the running mesh or solve: the mesher and the compute worker (with its child processes) are killed; the
    command that was running ends with an error and the session starts a new worker at the next solve (the matrix cache of the
    old one is lost). What runs inside this process (building the model, a frame or 2D-section analysis) cannot be killed: the
    command ends when that step is done. Safe to call from another thread while a command runs; returns what was stopped."""
    if self._stoppable:
        self._stop.set()                       # ends the command between its steps too (`Session.check_stop`)
    meshes = cancel_meshing(self.workdir)
    w = self._worker
    worker = w is not None and w.poll() is None
    if worker:
        kill_tree(w)
    return {"mesh": meshes, "worker": bool(worker)}
