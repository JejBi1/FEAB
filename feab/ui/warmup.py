"""Work done once while the start splash is on the screen, so that no click of the open window waits for it.

Measured on a laptop with an AMD driver (`.scratch` profiles of 2026-12-13): the OpenGL context and the first frame of the 3D
view took 3.5 s on the first switch to a 3D phase, the list of analysis types (the import of SciPy and Numba) 1.7 s and the
fallback font of the state marks (✓, ↻) 0.6 s on the first opening of the analysis schematic. Each of these froze the window.
`prepare` does them before the window is shown; the splash shows what is being done."""
from __future__ import annotations

import threading
import time
from typing import Callable

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QFont, QGuiApplication, QImage, QPainter, QPixmap
from PySide6.QtWidgets import QApplication, QSplashScreen

from feab.ui import i18n, theme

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


def import_in_background() -> threading.Thread:
    """Import the analysis modules (SciPy, Numba: about 2 s) in a thread after the window is shown: adding, checking or
    solving an analysis then does not wait for it. The window stays responsive; an action that needs the modules before
    the thread ends waits only for the rest of the import."""
    def run() -> None:
        try:
            import feab.analyses  # noqa: F401
        except Exception:                                     # the action that needs it reports the error
            pass
    th = threading.Thread(target=run, name="feab-import-analyses", daemon=True)
    th.start()
    return th


def prepare(win, s: QSplashScreen | None = None, say: Callable[[QSplashScreen | None, str], None] = message) -> dict:
    """Everything that would make the first clicks of `win` (a MainWindow) wait. Returns the time of each step [s]."""
    times = {}
    t = time.perf_counter()
    say(s, i18n.tr("Starting the 3D view..."))
    if hasattr(win, "viewer"):
        win.viewer.prestart()
    times["view"] = time.perf_counter() - t
    t = time.perf_counter()
    say(s, i18n.tr("Loading the analysis types..."))
    win.inspector.analysis_types()
    times["analysis_types"] = time.perf_counter() - t
    t = time.perf_counter()
    warm_fonts()
    times["fonts"] = time.perf_counter() - t
    return times
