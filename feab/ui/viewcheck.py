"""Is the 3D view of the window really on the screen? `feab ui --check-view [project]`.

VTK draws the view offscreen and Qt paints each frame (`vtkwidget.OffscreenVTKWidget`); an offscreen test still cannot
tell whether the OpenGL driver draws at all and whether the window system shows the window. This check opens the real window on the
desktop, shows the project (meshed, and solved when it has an analysis), and compares two pictures of the view:

- the screen: the pixels of the desktop in the rectangle of the view (`QScreen.grabWindow(0, ...)`), what a person sees;
- the render: what VTK drew into the view (its render window read back, `Scene.save_png`).

Both are scaled to 96 x 64 grey values. The view is visible when they agree (correlation >= `MATCH`) and the render is not
blank. A black or empty screen area with a drawn render = the view is not composed (graphics driver, remote desktop);
a screen area that shows something else = the window is covered or the desktop is locked (no verdict). The pictures and
the numbers go to `out_dir` (default a new temporary folder, kept)."""
from __future__ import annotations

import tempfile
import time
from pathlib import Path

import numpy as np

MATCH = 0.9                # correlation of the two pictures for "visible"
BLANK_STD = 2.0            # a picture with less spread of its grey values (0 .. 255) is blank


def _grey(img, size=(96, 64)) -> np.ndarray:
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QImage
    small = img.convertToFormat(QImage.Format.Format_Grayscale8).scaled(size[0], size[1], Qt.AspectRatioMode.IgnoreAspectRatio,
                                                                        Qt.TransformationMode.SmoothTransformation)
    ptr = small.constBits()
    a = np.frombuffer(ptr, np.uint8, small.bytesPerLine() * small.height()).reshape(small.height(), small.bytesPerLine())
    return a[:, :small.width()].astype(float)


def compare(screen, render) -> dict:
    """The verdict of two QImages (screen area, render of the view)."""
    a, b = _grey(screen), _grey(render)
    sa, sb = float(a.std()), float(b.std())
    corr = float(np.corrcoef(a.ravel(), b.ravel())[0, 1]) if sa > 0 and sb > 0 else 0.0
    if sb < BLANK_STD:
        verdict = "nothing drawn"                       # VTK drew an empty picture: no verdict about the screen
    elif corr >= MATCH:
        verdict = "visible"
    elif sa < BLANK_STD:
        verdict = "not visible"                         # a drawn view, a uniform (black) area on the screen
    else:
        verdict = "covered"                             # the screen shows something else there (another window, lock screen)
    return {"verdict": verdict, "correlation": round(corr, 4), "screen_std": round(sa, 2), "render_std": round(sb, 2)}


def check_view(project: str | None = None, out_dir: str | Path | None = None, timeout_s: float = 600.0) -> dict:
    """Open the window, show `project` (meshed and solved), compare the screen with the render of the view."""
    from PySide6.QtCore import QPoint
    from PySide6.QtGui import QImage
    from PySide6.QtWidgets import QApplication

    from feab.app import Session
    from feab.ui.window import MainWindow

    app = QApplication.instance() or QApplication(["feab"])
    if app.platformName() in ("offscreen", "minimal"):
        return {"verdict": "no screen", "platform": app.platformName()}
    sess = Session()
    win = MainWindow(sess)
    out = Path(out_dir) if out_dir else Path(tempfile.mkdtemp(prefix="feab_view_check_"))   # kept after the check
    out.mkdir(parents=True, exist_ok=True)

    def pump(sec: float) -> None:
        end = time.monotonic() + sec
        while time.monotonic() < end:
            app.processEvents()
            time.sleep(0.02)

    try:
        win.resize(1280, 860)
        win.show()
        win.raise_()
        win.activateWindow()
        pump(1.0)
        if project:
            win.open_project(project)
            pump(1.0)
            for run in (win.run_mesh, win.run_solve):
                if run is win.run_solve and not sess.project_data().analyses:
                    break
                run()
                if win._job is not None:
                    win._job.wait(int(timeout_s * 1000))
                pump(1.0)
        win._set_view("iso")
        pump(1.5)
        v = win.viewer
        corner = v.iren.mapToGlobal(QPoint(0, 0))
        scr = app.screenAt(corner) or app.primaryScreen()
        g = scr.geometry()
        shot = scr.grabWindow(0, corner.x() - g.x(), corner.y() - g.y(), v.iren.width(), v.iren.height()).toImage()
        shot.save(str(out / "screen.png"))
        render_path = out / "render.png"
        v.scene.renderer.ResetCameraClippingRange()
        v.scene.save_png(str(render_path), v.iren.GetRenderWindow())
        res = compare(shot, QImage(str(render_path)))
        res.update({"screen_png": str(out / "screen.png"), "render_png": str(render_path), "screen": scr.name(),
                    "view_px": [v.iren.width(), v.iren.height()], "project": project or ""})
        return res
    finally:
        win.maybe_save = lambda: True                   # leave the project file as it is
        win.close()
        sess.close()
