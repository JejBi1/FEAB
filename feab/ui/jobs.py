"""Background jobs of the window: a session command (mesh, solve, geometry preview) runs in a QThread while the window
shows its progress (the log of the mesher and of the compute worker) and a Cancel button. A cancel kills the child
processes (`feab.app.runctl.cancel`); the thread is never destroyed while it runs (that crashes the process)."""
from __future__ import annotations

import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable

from PySide6.QtCore import QObject, Qt, QThread, QTimer, Signal
from PySide6.QtWidgets import QHBoxLayout, QLabel, QProgressBar, QPushButton, QWidget

from feab.app.session import Session
from feab.model import DEFAULT_MESH
from feab.ui.i18n import tr

# what Gmsh prints (mesh.log) -> how far the meshing is (the weights are a guess: the 3D step takes most of the time)
_MESH_STAGES = (("Meshing 1D", 0.05), ("Meshing 2D", 0.15), ("Meshing 3D", 0.35), ("Done meshing 3D", 0.65),
                ("Optimizing mesh", 0.7), ("Meshing order 2", 0.85), ("Done meshing order 2", 0.95), ("mesh:", 1.0))


@dataclass
class JobResult:
    kind: str
    ok: bool
    value: Any = None
    error: str = ""
    cancelled: bool = False
    seconds: float = 0.0


def parse_mesh_log(text: str) -> tuple[float, str]:
    """(fraction 0..1, message) of a Gmsh log: the furthest stage seen, and the last line of the log."""
    frac, last = 0.0, ""
    for line in text.splitlines():
        line = line.strip()
        if not line or "unknown option '-skip_petscrc'" in line:   # the first line of every log (feab.mesh.GMSH_ARGV)
            continue
        last = line.removeprefix("Info").lstrip(" :").strip() or last
        for key, f in _MESH_STAGES:
            if key in line:
                frac = max(frac, f)
    return frac, last[:90]


def parse_worker_log(text: str) -> str:
    """The last "stage: ..." line of the compute worker log ("" when there is none)."""
    stages = [ln[len("stage:"):].strip() for ln in text.splitlines() if ln.startswith("stage:")]
    return stages[-1] if stages else ""


def _tail(path: Path, n: int = 4000) -> str:
    try:
        with open(path, "rb") as f:
            f.seek(0, 2)
            f.seek(max(f.tell() - n, 0))
            return f.read().decode("utf-8", errors="replace")
    except OSError:
        return ""


def _fresh(path: Path, since: float) -> bool:
    try:
        return path.stat().st_mtime >= since - 1.0
    except OSError:
        return False


class _Runner(QThread):
    """Runs one callable; the outcome is kept on the object (read after `finished`)."""

    def __init__(self, fn: Callable[[], Any], parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._fn = fn
        self.value: Any = None
        self.error = ""

    def run(self) -> None:
        try:
            self.value = self._fn()
        except Exception as e:                                       # noqa: BLE001 - every error goes to the window
            self.error = str(e) or type(e).__name__


class Job(QObject):
    """One session command running in the background. Signals: `progress(text, fraction)` (fraction -1 = unknown) about
    every 300 ms, `done(JobResult)` once at the end (in the GUI thread)."""

    progress = Signal(str, float)
    done = Signal(object)

    def __init__(self, session: Session, kind: str, label: str, fn: Callable[[], Any], *, names: tuple[str, ...] = (),
                 parent: QObject | None = None) -> None:
        super().__init__(parent)
        self.session, self.kind, self.label, self.names = session, kind, label, tuple(names)
        self._fn = fn
        self._thread: _Runner | None = None
        self._t0 = 0.0
        self._wall0 = 0.0
        self.cancelled = False
        self.result: JobResult | None = None
        self._before: dict[str, Any] = {}
        self._poll = QTimer(self)
        self._poll.setInterval(300)
        self._poll.timeout.connect(self._tick)
        self._kill = QTimer(self)                  # a cancel before the child process exists is repeated until the job ends
        self._kill.setInterval(250)
        self._kill.timeout.connect(self._kill_again)

    # ------------------------------------------------------------------------------------ the jobs of the window
    @classmethod
    def mesh(cls, session: Session, names: list[str], parent: QObject | None = None) -> "Job":
        names = list(names)

        def run():
            out = {}
            for n in names:
                out[n] = session.run("mesh", name=n)
            return out
        label = tr("Meshing all {n} meshes", n=len(names)) if len(names) > 1 else tr("Meshing {name!r}", name=names[0])
        return cls(session, "mesh", label, run, names=tuple(names), parent=parent)

    @classmethod
    def solve(cls, session: Session, analysis: str, parent: QObject | None = None) -> "Job":
        try:
            order = session.solve_order(analysis)
        except Exception:                                            # noqa: BLE001 - the plan is only for the progress text
            order = [analysis]
        plan = [n for n in order if session.state(n) != "up_to_date"] or [analysis]
        return cls(session, "solve", tr("Solving {name!r}", name=analysis), lambda: session.run("solve", analysis=analysis),
                   names=tuple(plan), parent=parent)

    @classmethod
    def call(cls, session: Session, kind: str, label: str, command: str, parent: QObject | None = None, **args) -> "Job":
        return cls(session, kind, label, lambda: session.run(command, **args), parent=parent)

    # ------------------------------------------------------------------------------------ run
    @property
    def running(self) -> bool:
        # after `_finished` the thread object belongs to Qt and may be deleted already (`deleteLater`)
        return self.result is None and self._thread is not None and self._thread.isRunning()

    def start(self) -> None:
        if self._thread is not None:
            raise RuntimeError("the job was started already")
        s = self.session
        what = "mesh" if self.kind == "mesh" else "result"
        self._before = {n: s.stored(what, n) for n in self.names}
        self._t0, self._wall0 = time.monotonic(), time.time()
        self._thread = _Runner(self._fn, self)
        self._thread.finished.connect(self._finished)
        self._thread.start()
        self._poll.start()
        self.progress.emit(self.label + "...", -1.0)

    def cancel(self) -> None:
        """Stop the job: kills the mesher and the compute worker. The job ends with `JobResult.cancelled`."""
        if not self.running or self.cancelled:
            return
        self.cancelled = True
        self._kill_again()
        self._kill.start()
        self.progress.emit(tr("Cancelling: {job}...", job=self.label), -1.0)

    def _kill_again(self) -> None:
        if self.running:
            try:
                self.session.run("cancel")
            except Exception:                                        # noqa: BLE001 - nothing to stop yet
                pass

    def wait(self, timeout_ms: int = 60_000, *, pump: bool = True) -> bool:
        """Block (processing GUI events) until the job ends; True when it has ended."""
        from PySide6.QtWidgets import QApplication
        end = time.monotonic() + timeout_ms / 1000
        while self._thread is not None and self.result is None and time.monotonic() < end:
            if pump:
                QApplication.processEvents()
            self._thread.wait(20)
        if pump:
            QApplication.processEvents()
        return self.result is not None

    # ------------------------------------------------------------------------------------ progress
    def _tick(self) -> None:
        if self.cancelled:
            self.progress.emit(tr("Cancelling: {job}...", job=self.label) + f" ({time.monotonic() - self._t0:.0f} s)", -1.0)
            return
        text, frac = self.describe()
        self.progress.emit(f"{text} ({time.monotonic() - self._t0:.0f} s)", frac)

    def describe(self) -> tuple[str, float]:
        """(text, fraction) of the job now, from the logs of the child processes."""
        s, n = self.session, max(len(self.names), 1)
        if self.kind == "mesh":
            done = sum(1 for k in self.names if s.stored("mesh", k) is not self._before.get(k))
            logs = [p for p in s.workdir.glob("mesh*/mesh.log") if _fresh(p, self._wall0)]
            frac, msg = (0.0, "")
            if logs:
                frac, msg = parse_mesh_log(_tail(max(logs, key=lambda p: p.stat().st_mtime)))
            cur = self.names[min(done, n - 1)] if self.names else DEFAULT_MESH
            head = tr("Meshing {name!r}", name=cur) + (f" ({done + 1}/{n})" if n > 1 else "")
            return (f"{head}: {msg}" if msg else f"{head}..."), min((done + frac) / n, 0.99)
        if self.kind == "solve":
            done = sum(1 for k in self.names if s.stored("result", k) is not self._before.get(k))
            cur = self.names[min(done, n - 1)] if self.names else ""
            head = tr("Solving {name!r}", name=cur) + (f" ({done + 1}/{n})" if n > 1 else "")
            phase = ""
            logs = [p for p in s.workdir.glob("mesh*/mesh.log") if _fresh(p, self._wall0)]
            wlog = s.workdir / "worker.log"
            if logs:                                                # the mesh of the analysis, while it is made
                frac, msg = parse_mesh_log(_tail(max(logs, key=lambda p: p.stat().st_mtime)))
                if frac < 1.0 and (not _fresh(wlog, self._wall0) or "stage:" not in _tail(wlog)):
                    phase = tr("meshing") + (f": {msg}" if msg else "")
            if not phase and _fresh(wlog, self._wall0):
                st = parse_worker_log(_tail(wlog))
                phase = st or tr("building the model")
            elif not phase:
                phase = tr("building the model")
            return f"{head}: {phase}", (done / n if n > 1 else -1.0)
        return self.label + "...", -1.0

    # ------------------------------------------------------------------------------------ end
    def _finished(self) -> None:
        th = self._thread
        self._poll.stop()
        self._kill.stop()
        err = th.error if th is not None else ""
        if self.cancelled:                                           # the error of a killed child is no failure of the analysis
            for n in self.names:
                self.session.clear_failure(n)
            err = ""
        self.result = JobResult(self.kind, ok=not err and not self.cancelled, value=th.value if th is not None else None,
                                error=err, cancelled=self.cancelled, seconds=time.monotonic() - self._t0)
        self.done.emit(self.result)
        if th is not None:
            th.deleteLater()


class JobBar(QWidget):
    """Status-bar widget: text, progress bar and the Cancel button of the running job (hidden when there is none)."""

    cancelRequested = Signal()

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(4, 0, 4, 0)
        self.label = QLabel("")
        self.label.setTextFormat(Qt.TextFormat.PlainText)            # "Solving '<name>'": names come from the project file
        self.bar = QProgressBar()
        self.bar.setRange(0, 0)
        self.bar.setFixedWidth(160)
        self.bar.setTextVisible(False)
        self.btn_cancel = QPushButton("Cancel")
        self.btn_cancel.clicked.connect(self.cancelRequested)
        for w in (self.label, self.bar, self.btn_cancel):
            lay.addWidget(w)
        self.setVisible(False)

    def attach(self, job: Job) -> None:
        self._job = job
        self.btn_cancel.setEnabled(True)
        self.on_progress(job.label + "...", -1.0)
        self.setVisible(True)
        job.progress.connect(self.on_progress)
        job.done.connect(lambda _r: self.setVisible(False))

    def on_progress(self, text: str, frac: float) -> None:
        self.label.setText(text)
        if frac < 0:
            self.bar.setRange(0, 0)
        else:
            self.bar.setRange(0, 1000)
            self.bar.setValue(int(frac * 1000))
        if getattr(self, "_job", None) is not None and self._job.cancelled:
            self.btn_cancel.setEnabled(False)
