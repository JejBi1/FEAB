"""Start the FEAB window: `python -m feab ui [project.feab.json]` or `python -m feab.ui [project.feab.json]`."""
from __future__ import annotations

import argparse
import importlib.util
import sys


def _missing() -> str | None:
    for pkg, mod in (("PySide6", "PySide6.QtWidgets"), ("vtk", "vtkmodules.vtkRenderingCore")):
        if importlib.util.find_spec(mod) is None:
            return pkg
    return None


def main(argv: list[str] | None = None) -> int:
    missing = _missing()
    if missing is not None:
        print(f"feab.ui: optional package {missing!r} is not installed; install feab[ui] (pip install \"feab[ui]\")",
              file=sys.stderr)
        return 3
    ap = argparse.ArgumentParser(prog="feab ui", description="Open the FEAB desktop window.")
    ap.add_argument("project", nargs="?", help="Project file (.feab.json) to open")
    ap.add_argument("--lang", choices=("en", "cs"), help="language of the window (default: the setting, FEAB_LANG, English)")
    ap.add_argument("--check-view", action="store_true",
                    help="open the window, show the project and check that the 3D view is on the screen (feab.ui.viewcheck)")
    a = ap.parse_args(sys.argv[1:] if argv is None else list(argv))

    from PySide6.QtWidgets import QApplication

    from feab.ui import theme
    if sys.platform == "win32":
        try:
            import ctypes
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(theme.APP_ID)
        except (AttributeError, OSError):                     # without the ID the taskbar shows the icon of Python
            pass
    app = QApplication.instance() or QApplication(["feab"])
    app.setApplicationName("FEAB")
    app.setWindowIcon(theme.app_icon())
    from feab.ui import winshell
    icon_file = next((p for p in theme.APP_ICON_FILES if p.suffix == ".ico" and p.is_file()), None)
    if icon_file is not None:              # the Python of the Microsoft Store ignores the process ID: the window has its own
        winshell.follow_windows(app, theme.APP_ID, icon_file)
    from feab.ui import i18n
    from feab.ui.projectfile import LANGUAGE_KEY, default_settings
    i18n.install(app, a.lang or i18n.choose(default_settings().value(LANGUAGE_KEY, "cs")))
    if a.check_view:
        import json
        from feab.ui.viewcheck import check_view
        res = check_view(a.project)
        print(json.dumps(res, indent=1))
        return 0 if res["verdict"] == "visible" else 1
    from feab.ui import warmup
    splash = warmup.splash()                       # on the screen within a second; the rest takes a few seconds
    warmup.message(splash, i18n.tr("Loading..."))
    from feab.app import Session
    from feab.ui.window import MainWindow
    sess = Session()
    warmup.message(splash, i18n.tr("Opening the window..."))
    win = MainWindow(sess)
    if icon_file is not None:              # before it shows: the splash may keep the focus, so `follow_windows` comes late
        winshell.set_window_identity(int(win.winId()), theme.APP_ID, icon_file)
    warmup.prepare(win, splash)                    # OpenGL, the analysis types, fonts: no click of the window waits for them
    if a.project:
        warmup.message(splash, i18n.tr("Opening the project..."))
        win.open_project(a.project)
    win.show()
    if splash is not None:
        splash.finish(win)
    warmup.import_in_background()
    try:
        return int(app.exec())
    finally:
        sess.close()


if __name__ == "__main__":
    sys.exit(main())
