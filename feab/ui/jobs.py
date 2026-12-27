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
from feab.ui.i18n import sentence, tr
from feab.ui.tips import kind_title

# what Gmsh prints (mesh.log) -> how far the meshing is (the weights are a guess: the 3D step takes most of the time) and what
# the window says about it
_MESH_STAGES = (("Meshing 1D", 0.05, "edges"), ("Meshing 2D", 0.15, "surfaces"), ("Meshing 3D", 0.35, "volume"),
                ("Done meshing 3D", 0.65, "volume"), ("Optimizing mesh", 0.7, "improving the elements"),
                ("Meshing order 2", 0.85, "mid-side nodes"), ("Done meshing order 2", 0.95, "check of the elements"),
                ("mesh:", 1.0, "saving the mesh"))


@dataclass
class JobResult:
    kind: str
    ok: bool
    value: Any = None
    error: str = ""
    cancelled: bool = False
    seconds: float = 0.0


def parse_mesh_log(text: str) -> float:
    """How far the mesher is (0..1): the furthest stage of a Gmsh log."""
    return max((f for key, f, _text in _MESH_STAGES if key in text), default=0.0)


def mesh_stage(frac: float) -> str:
    """What the mesher does at this fraction (`parse_mesh_log`), for the user."""
    return tr(([text for _key, f, text in _MESH_STAGES if f <= frac] or ["reading the geometry"])[-1])


def worker_stage(text: str) -> str:
    """A stage of the compute worker ("solve static (10 nodes, 30 DOF)") in the language of the window."""
    return sentence(text, lambda v: kind_title(v) if v.isidentifier() else v)


def parse_worker_log(text: str) -> str:
    """The last "stage: ..." line of the compute worker log ("" when there is none)."""
    stages = [ln[len("stage:"):].strip() for ln in text.splitlines() if ln.startswith("stage:")]
    return stages[-1] if stages else ""


def _tail(path: Path | None, n: int = 4000) -> str:
    if path is None:
        return ""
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
        except Exception as e:                                       # every error goes to the window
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
        label = tr("Meshing all {n} meshes", n=len(names)) if len(names) > 1 else tr("Meshing {name!r}", name=names[0])
        return cls(session, "mesh", label, lambda: {n: session.run("mesh", name=n) for n in names}, names=tuple(names),
                   parent=parent)

    @classmethod
    def solve(cls, session: Session, analysis: str, parent: QObject | None = None) -> "Job":
        try:
            order = session.solve_order(analysis)
        except Exception:                                            # the plan is only for the progress text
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
            except Exception:                                        # nothing to stop yet
                pass

    def wait(self, timeout_ms: int = 60_000) -> bool:
        """Block (processing GUI events) until the job ends; True when it has ended."""
        from PySide6.QtWidgets import QApplication
        end = time.monotonic() + timeout_ms / 1000
        while self._thread is not None and self.result is None and time.monotonic() < end:
            QApplication.processEvents()
            self._thread.wait(20)
        QApplication.processEvents()
        return self.result is not None

    # ------------------------------------------------------------------------------------ progress
    def _tick(self) -> None:
        text, frac = (tr("Cancelling: {job}...", job=self.label), -1.0) if self.cancelled else self.describe()
        self.progress.emit(f"{text} ({time.monotonic() - self._t0:.0f} s)", frac)

    def _newest(self, pattern: str) -> Path | None:
        """The log of the child process that runs now."""
        logs = [p for p in self.session.workdir.glob(pattern) if _fresh(p, self._wall0)]
        return max(logs, key=lambda p: p.stat().st_mtime, default=None)

    def describe(self) -> tuple[str, float]:
        """(text, fraction) of the job now, from the logs of the child processes."""
        if self.kind == "preview":
            stage = parse_worker_log(_tail(self._newest("preview_*/preview.log")))
            return f"{self.label}: {worker_stage(stage)}" if stage else self.label + "...", -1.0
        if self.kind not in ("mesh", "solve"):
            return self.label + "...", -1.0
        s, n, mesh = self.session, max(len(self.names), 1), self.kind == "mesh"
        done = sum(1 for k in self.names if s.stored("mesh" if mesh else "result", k) is not self._before.get(k))
        cur = self.names[min(done, n - 1)] if self.names else (DEFAULT_MESH if mesh else "")
        head = (tr("Meshing {name!r}", name=cur) if mesh else tr("Solving {name!r}", name=cur)) + (f" ({done + 1}/{n})" if n > 1 else "")
        log = self._newest("mesh*/mesh.log")
        frac = parse_mesh_log(_tail(log)) if log else None
        msg = "" if frac is None else mesh_stage(frac)
        if mesh:
            return (f"{head}: {msg}" if msg else f"{head}..."), min((done + (frac or 0.0)) / n, 0.99)
        wlog = s.workdir / "worker.log"
        worker = _fresh(wlog, self._wall0)
        if frac is not None and frac < 1.0 and (not worker or "stage:" not in _tail(wlog)):  # the mesh of the analysis, while it is made
            phase = tr("meshing") + (f": {msg}" if msg else "")
        else:
            phase = (worker_stage(parse_worker_log(_tail(wlog))) if worker else "") or tr("building the model")
        return f"{head}: {phase}", (done / n if n > 1 else -1.0)

    # ------------------------------------------------------------------------------------ end
    def _finished(self) -> None:
        th = self._thread
        self._poll.stop()
        self._kill.stop()
        err = th.error
        if self.cancelled:                                           # the error of a killed child is no failure of the analysis
            for n in self.names:
                self.session.clear_failure(n)
            err = ""
        self.result = JobResult(self.kind, ok=not err and not self.cancelled, value=th.value,
                                error=err, cancelled=self.cancelled, seconds=time.monotonic() - self._t0)
        self.done.emit(self.result)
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
