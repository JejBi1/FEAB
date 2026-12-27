"""Work done once while the start splash is on the screen, so that no click of the open window waits for it.

Measured on a laptop with an AMD driver (`.scratch` profiles of 2026-12-13): the OpenGL context and the first frame of the 3D
view took 3.5 s on the first switch to a 3D phase, the list of analysis types (the import of SciPy and Numba) 1.7 s and the
fallback font of the state marks (✓, ↻) 0.6 s on the first opening of the analysis schematic. Each of these froze the window.
`early` begins with the first, `prepare` does what must be ready when the window shows (the splash says what is being done), and
`in_background` the rest."""
from __future__ import annotations

import contextlib
import threading
from typing import TYPE_CHECKING, Callable

from PySide6.QtCore import QEvent, QObject, Qt, QTimer
from PySide6.QtGui import QColor, QFont, QGuiApplication, QImage, QPainter, QPixmap
from PySide6.QtWidgets import QApplication, QDialog, QSplashScreen

from feab.ui import i18n, theme, winshell

if TYPE_CHECKING:                          # the splash comes first: nothing heavy is imported at the top of this module
    from feab.app.session import Session

GLYPHS = "✓↻—…×°±²³µ"                      # the marks and signs the windows draw; the first one with a fallback font is slow


def splash() -> QSplashScreen | None:
    """A small splash with the name and a line of progress (None without a screen)."""
    if QGuiApplication.platformName() == "offscreen":
        return None
    pm = QPixmap(420, 150)
    pm.fill(QColor("#1f2937"))
    p = QPainter(pm)
    icon = theme.app_icon().pixmap(64, 64)
    p.drawPixmap(24, 32, icon)
    f = QFont(QApplication.font())
    f.setPointSize(22)
    f.setBold(True)
    p.setFont(f)
    p.setPen(QColor("#e5e7eb"))
    p.drawText(104, 74, "FEAB")
    f.setPointSize(9)
    f.setBold(False)
    p.setFont(f)
    p.setPen(QColor("#9ca3af"))
    p.drawText(106, 96, i18n.tr("Finite elements: one model, linked analyses"))
    p.end()
    s = QSplashScreen(pm, Qt.WindowType.WindowStaysOnTopHint)
    s.show()
    QApplication.processEvents()
    return s


class _Behind(QObject):
    def __init__(self, s: QSplashScreen) -> None:
        super().__init__()
        self.splash = s

    def eventFilter(self, obj, event) -> bool:
        if event.type() == QEvent.Type.Show and isinstance(obj, QDialog):
            self.splash.hide()
        return False


@contextlib.contextmanager
def behind_dialogs(app: QApplication, s: QSplashScreen | None):
    """The splash stays on top of all windows: it goes when a dialog opens (a project that cannot be read), else nobody sees it."""
    f = None if s is None else _Behind(s)
    if f is not None:
        app.installEventFilter(f)
    try:
        yield
    finally:
        if f is not None:
            app.removeEventFilter(f)


def message(s: QSplashScreen | None, text: str) -> None:
    if s is not None:
        s.showMessage(text, Qt.AlignmentFlag.AlignBottom | Qt.AlignmentFlag.AlignLeft, QColor("#9ca3af"))
    QApplication.processEvents()


def warm_fonts() -> None:
    """Draw the marks once: Windows looks for a font that has them (the font fallback), which takes a moment the first time."""
    img = QImage(64, 16, QImage.Format.Format_ARGB32)
    img.fill(0)
    p = QPainter(img)
    p.setFont(QApplication.font())
    p.drawText(0, 12, GLYPHS)
    f = QFont(QApplication.font())
    f.setBold(True)
    p.setFont(f)
    p.drawText(0, 12, GLYPHS)
    p.end()


def early() -> threading.Event:
    """Load the graphics driver in a thread beside the imports (0.7 s sooner on the laptop above). Set the event when the 3D view
    has started: then it holds the driver itself."""
    started = threading.Event()
    if QGuiApplication.platformName() != "offscreen":
        threading.Thread(target=winshell.hold_opengl, args=(started,), name="feab-opengl", daemon=True).start()
    return started


def in_background(session: Session) -> list[threading.Thread]:
    """What is not needed at once, after the window is shown. In threads: the import of the analysis modules (SciPy, Numba: about
    2 s) for adding, checking or solving an analysis, and the picture of the boxes of a new project (a child process of 1 s)
    for the first look at the model. The window stays responsive; an action that needs one of them before its thread ends
    waits only for the rest. In the first free moment of the window: the fonts of the marks (0.3 s, no thread can do it)."""
    QTimer.singleShot(0, warm_fonts)
    new_boxes = session.project_data().geometry.kind == "boxes"

    def analyses() -> None:
        import feab.analyses  # noqa: F401

    def boxes() -> None:
        if new_boxes:                                         # a CAD file is read by a job of the window, which can be cancelled
            session.run("geometry_preview")

    def run(work: Callable[[], None]) -> None:
        with contextlib.suppress(Exception):                  # the action that needs it reports the error
            work()
    threads = [threading.Thread(target=run, args=(work,), name=f"feab-{work.__name__}", daemon=True) for work in (analyses, boxes)]
    for th in threads:
        th.start()
    return threads


def compile_kernel() -> threading.Thread:
    """After an installation or an update: compile the kernel in processes beside the window, so that the first analysis does not wait
    40 s for it (`feab.kernel.precompile`). Does nothing when it is compiled."""
    def work() -> None:
        with contextlib.suppress(Exception):                  # the first analysis compiles it then
            from feab.kernel import precompile
            precompile.start()
    th = threading.Thread(target=work, name="feab-compile", daemon=True)
    th.start()
    return th


def prepare(win, s: QSplashScreen | None = None) -> None:
    """Everything that would make the first clicks of `win` (a MainWindow) wait and has to be done before it shows."""
    message(s, i18n.tr("Starting the 3D view..."))
    win.viewer.prestart()
    message(s, i18n.tr("Loading the analysis types..."))
    win.inspector.analysis_types()
