"""Every click of the window answers fast: the phase tabs, every ribbon button of every phase, every menu item and the
buttons of the start page, with an empty window and with a project open.

The window runs on the offscreen Qt platform, where the 3D view does not start OpenGL: the cost of OpenGL itself (context,
resize) is not measured here. Dialogs are answered at once: modal dialogs are rejected, file dialogs cancelled, questions
answered No, links not opened, and new top-level windows (calculators, the material library, tool help) closed again. A
click must return within its budget; the measured times are a few to a few tens of milliseconds, and FEAB_UI_TIME_SCALE
widens the budgets on a slow machine (CI).
The freezes this guards against took 1.7 to 3.7 s: the first opening of the analysis schematic imported SciPy and Numba
(`analysis_types`, `project_graph`), and the 3D view started OpenGL on its first show.

Also here: the cached analysis catalog gives the same result as the analysis modules, and the schematic data come without
importing them (checked in a fresh interpreter)."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pytest

pytestmark = pytest.mark.slow
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6.QtWidgets")
_rc = pytest.importorskip("vtkmodules.vtkRenderingCore")
if not hasattr(_rc, "vtkLookupTable"):                      # VTK 9.7: the class moved to vtkCommonCore
    from vtkmodules.vtkCommonCore import vtkLookupTable
    _rc.vtkLookupTable = vtkLookupTable

from PySide6.QtCore import QCoreApplication, QEvent, QSettings  # noqa: E402
from PySide6.QtGui import QDesktopServices  # noqa: E402
from PySide6.QtWidgets import QApplication, QDialog, QFileDialog, QInputDialog, QMenu, QMessageBox  # noqa: E402

from feab.app import Session  # noqa: E402
from feab.ui import warmup  # noqa: E402
from feab.ui.window import MainWindow  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SLOWER = float(os.environ.get("FEAB_UI_TIME_SCALE", "1"))  # a shared CI machine without a GPU: the budgets times this
PHASE_BUDGET = 0.3 * SLOWER          # s, a click on a phase tab
ACTION_BUDGET = 0.75 * SLOWER        # s, a ribbon button or a menu item (opens a dialog or a window)
JOB_KEYS = {"mesh", "mesh_all", "check", "solve"}           # start background jobs: not a click to time here
SKIP_MENU = {"E&xit", "&Language"}                         # closes the window / switches the language of the process


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance() or QApplication(["feab"])
    if not isinstance(app, QApplication):
        pytest.skip("the Qt application of this process cannot show widgets")
    return app


@pytest.fixture
def quiet(monkeypatch):
    """Every dialog answers at once; the names of what was asked are collected."""
    asked: list[str] = []
    no = QMessageBox.StandardButton.No

    def box(kind):
        return staticmethod(lambda *a, **k: asked.append(kind) or (no if kind == "question" else QMessageBox.StandardButton.Ok))
    for kind in ("question", "warning", "critical", "information"):
        monkeypatch.setattr(QMessageBox, kind, box(kind))
    monkeypatch.setattr(QDialog, "exec", lambda self, *a: asked.append(type(self).__name__) or 0)
    for name in ("getOpenFileName", "getSaveFileName"):
        monkeypatch.setattr(QFileDialog, name, staticmethod(lambda *a, **k: asked.append("file") or ("", "")))
    monkeypatch.setattr(QFileDialog, "getOpenFileNames", staticmethod(lambda *a, **k: ([], "")))
    monkeypatch.setattr(QFileDialog, "getExistingDirectory", staticmethod(lambda *a, **k: ""))
    for name in ("getText", "getItem", "getDouble", "getInt"):
        monkeypatch.setattr(QInputDialog, name, staticmethod(lambda *a, **k: (None, False)))
    monkeypatch.setattr(QDesktopServices, "openUrl", staticmethod(lambda *a, **k: asked.append("url") or True))
    return asked


def _window(tmp_path: Path, project: Path | None = None) -> MainWindow:
    for w in QApplication.topLevelWidgets():                  # windows of earlier tests: the app has one window, and a theme
        w.close()                                             # switch restyles every widget of the application
        w.deleteLater()
    _settle()
    settings = QSettings(str(tmp_path / "settings.ini"), QSettings.Format.IniFormat)    # theme, icon size: not the user's
    win = MainWindow(Session(), settings=settings)
    warmup.prepare(win)
    if project is not None:
        win.open_project(str(project))
    win.show()
    _settle()
    return win


def _settle(n: int = 5) -> None:
    for _ in range(n):
        QApplication.processEvents()
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete.value)   # what the running event loop does


def _timed(fn) -> float:
    before = set(QApplication.topLevelWidgets())
    t = time.perf_counter()
    fn()
    QApplication.processEvents()
    dt = time.perf_counter() - t
    for w in set(QApplication.topLevelWidgets()) - before:  # windows a click opened (calculators, library, help)
        if w.isWindow() and w.isVisible() and not isinstance(w, QMenu):
            w.close()
    _settle(2)
    return dt


def _menu_actions(menu: QMenu, path: str = ""):
    for act in menu.actions():
        if act.isSeparator() or act.text() in SKIP_MENU:
            continue
        name = f"{path}/{act.text().replace('&', '')}"
        if act.menu() is not None:
            if menu.title() == "&File" and act.text() == "Open &Recent":
                continue
            yield from _menu_actions(act.menu(), name)
        else:
            yield name, act


def _report(times: dict[str, float], budget: float) -> list[str]:
    return [f"{k}: {v:.3f} s" for k, v in sorted(times.items(), key=lambda kv: -kv[1]) if v > budget]


def _click_everything(win: MainWindow) -> tuple[dict[str, float], dict[str, float]]:
    phases, actions = {}, {}
    order = ["schematic", "model", "assembly", "setup", "results", "schematic", "results", "model"]
    for i, ph in enumerate(order):
        phases[f"{i}:{ph}"] = _timed(win._phase_btns[ph].click)
    for ph in ("schematic", "model", "assembly", "setup", "results"):
        win._phase_btns[ph].click()
        _settle()
        for key in list(win.ribbon.buttons):
            if key in JOB_KEYS:
                continue
            btn = win.ribbon.buttons.get(key)
            if btn is not None and btn.isEnabled():
                actions[f"ribbon {ph}/{key}"] = _timed(btn.click)
    for top in win.menuBar().actions():
        if top.menu() is None or top.text() in SKIP_MENU:
            continue
        for name, act in _menu_actions(top.menu(), top.text().replace("&", "")):
            if act.isEnabled():
                actions[f"menu {name}"] = _timed(act.trigger)
    return phases, actions


def test_every_click_of_an_empty_window_is_fast(qapp, quiet, tmp_path):
    win = _window(tmp_path)
    try:
        sp = win.start_page if hasattr(win, "start_page") else None
        times = {}
        if sp is not None:
            for sig in ("newRequested", "openRequested", "importRequested"):
                times[f"start page {sig}"] = _timed(getattr(sp, sig).emit)
        phases, actions = _click_everything(win)
        actions.update(times)
        assert len(actions) > 40, f"too few clicks reached ({len(actions)}): {sorted(actions)}"
        slow = _report(phases, PHASE_BUDGET) + _report(actions, ACTION_BUDGET)
        assert not slow, "slow clicks:\n" + "\n".join(slow)
    finally:
        win.close()
        win.deleteLater()


def test_every_click_with_a_project_is_fast(qapp, quiet, tmp_path):
    project = tmp_path / "cantilever.feab.json"
    shutil.copy(ROOT / "examples" / "cantilever.feab.json", project)
    win = _window(tmp_path, project)
    try:
        phases, actions = _click_everything(win)
        slow = _report(phases, PHASE_BUDGET) + _report(actions, ACTION_BUDGET)
        assert not slow, "slow clicks:\n" + "\n".join(slow)
    finally:
        win.close()
        win.deleteLater()


def test_cached_catalog_equals_the_modules():
    from feab.app import catalog
    fresh = json.loads(json.dumps(catalog._analysis_types_now()))
    catalog._TYPES_MEMO.clear()
    assert catalog.cached_analysis_types() == fresh            # written to the cache (or read from it)
    catalog._TYPES_MEMO.clear()
    assert catalog.cached_analysis_types() == fresh            # read from the cache file
    assert Session().run("analysis_types") == fresh


def test_schematic_data_do_not_import_the_analysis_modules(tmp_path):
    """With the catalog cached, the analysis types and the project graph (what the analysis schematic shows) come without
    importing feab.analyses (SciPy, Numba: seconds)."""
    project = tmp_path / "cantilever.feab.json"
    shutil.copy(ROOT / "examples" / "cantilever.feab.json", project)
    code = ("import sys, json\n"
            "from feab.app import Session\n"
            "from feab.app.catalog import cached_analysis_types\n"
            "cached_analysis_types()\n"
            "s = Session(in_process=True)\n"
            f"s.run('open', path={str(project)!r})\n"
            "s.run('analysis_types'); g = s.run('project_graph')\n"
            "print(json.dumps({'imported': 'feab.analyses' in sys.modules, 'cards': len(g['analyses'])}))\n")
    subprocess.run([sys.executable, "-c", "from feab.app.catalog import cached_analysis_types; cached_analysis_types()"],
                   cwd=ROOT, check=True, timeout=120)                    # fills the cache when it is not there yet
    out = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True, timeout=120)
    assert out.returncode == 0, out.stderr
    res = json.loads(out.stdout.strip().splitlines()[-1])
    assert res["cards"] >= 1
    assert res["imported"] is False
