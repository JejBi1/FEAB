"""The window between two states: a project saved elsewhere, an analysis without a result, a new project while a result plays,
a job that was cancelled, the second view."""
from __future__ import annotations

import json
import os
import shutil
import time
from pathlib import Path

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6.QtWidgets")

from PySide6.QtWidgets import QApplication, QFileDialog
from vtkmodules.util.numpy_support import vtk_to_numpy

from tests.test_ui_window import messages, quick  # noqa: F401

APP = QApplication.instance() or QApplication([])
STEP = Path(__file__).resolve().parents[1] / "examples" / "benchmarks" / "nafems_le10.step"


def idle(w, seconds=60.0):
    end = time.monotonic() + seconds
    while w._job is not None and time.monotonic() < end:
        APP.processEvents()
        time.sleep(0.01)
    assert w._job is None
    APP.processEvents()


def moved(w) -> float:
    """How far [mm] the drawn nodes are from the model."""
    sc = w.viewer.scene
    p = vtk_to_numpy(sc._pts.GetData())
    return float(np.abs(p - sc.nodes).max()) if len(p) else 0.0


def solved(w):
    w.session.run("solve", analysis="Static")
    w.set_phase("results")
    w._load_results_if_ready()
    w.refresh_all(show_result=True)
    w._on_color_mode("Result")
    APP.processEvents()
    assert w._shown is not None


def test_undo_finds_the_geometry_after_save_as(quick, tmp_path, monkeypatch):  # noqa: F811
    """The path of a STEP file is relative to the project: after Save As into another folder the steps of Undo follow it."""
    w, s = quick, quick.session
    a, b = tmp_path / "A", tmp_path / "B"
    a.mkdir()
    b.mkdir()
    shutil.copy(STEP, a / "part.step")
    s.run("new_project")
    s.run("set_geometry", kind="step", path=str(a / "part.step"))
    s.run("save", path=str(a / "p.feab.json"))
    data = json.loads((a / "p.feab.json").read_text(encoding="utf-8"))
    data["geometry"]["path"] = "part.step"
    (a / "p.feab.json").write_text(json.dumps(data), encoding="utf-8")
    monkeypatch.setattr(w, "maybe_save", lambda: True)
    w.open_project(a / "p.feab.json")
    idle(w)
    s.run("add_material", name="M1", E=1000.0, nu=0.3)
    w.refresh_all()
    monkeypatch.setattr(QFileDialog, "getSaveFileName", staticmethod(lambda *x, **k: (str(b / "p.feab.json"), "")))
    assert w.save_as_dialog()
    assert w.undo()
    idle(w)
    assert not s.project_data().materials and w._geometry_ready() and w._surf is not None


def test_nothing_is_left_to_play_without_a_result(quick):  # noqa: F811
    w, s = quick, quick.session
    solved(w)
    assert w.anim_bar.btn.isEnabled()
    s.run("add_analysis", name="Second", type="modal")
    w.refresh_all()
    w._on_tree_activated("analysis", "Second")
    assert w._shown is None and w.anim.view is None and not w.anim.play() and not w.anim_bar.btn.isEnabled()
    w._on_tree_activated("analysis", "Static")
    w._on_color_mode("Result")
    assert w._shown is not None and w.anim.play()
    w.anim.tick(0.3)
    w._saved_sig = None
    w.maybe_save = lambda: True
    w.new_project()
    w.set_phase("model")
    assert not w.anim.playing and w.anim.view is None and moved(w) == 0.0


def test_a_cancelled_reading_is_not_started_again(quick, tmp_path, monkeypatch):  # noqa: F811
    """While it runs the buttons of the ribbon wait in every phase; after Cancel the window asks for nothing by itself."""
    w = quick
    (tmp_path / "part.step").write_bytes(STEP.read_bytes() + b"\n")          # a file nobody has read in this process
    monkeypatch.setattr(QFileDialog, "getOpenFileName", staticmethod(lambda *x, **k: (str(tmp_path / "part.step"), "")))
    started, start = [], w._start_job
    monkeypatch.setattr(w, "_start_job", lambda job, after: started.append(job.kind) or start(job, after))
    w.set_phase("model")
    w.import_step_dialog()
    assert started == ["preview"] and w._job is not None
    assert not any(b.isEnabled() for k, b in w.ribbon.buttons.items() if k != "fit" and b.isVisibleTo(w.ribbon))
    w.cancel_job()
    idle(w)
    assert started == ["preview"]
    assert any(b.isEnabled() for b in w.ribbon.buttons.values())


def test_the_second_view_follows_the_first(quick):  # noqa: F811
    """One legend for both also when the main view is drawn alone; a new project empties it."""
    w = quick
    solved(w)
    w.btn_compare.setChecked(True)
    APP.processEvents()
    main, second = w.viewer.scene, w.compare.viewer.scene
    assert len(second._surf["triangles"])
    for case in range(w.compare.cmb_case.count()):
        w.compare.cmb_case.setCurrentIndex(case)
        w.update_scene()
        assert main.shown_range == pytest.approx(second.shown_range)
    w._saved_sig = None
    w.maybe_save = lambda: True
    w.new_project()
    assert not second._surf or not len(second._surf["triangles"])


def test_a_results_file_keeps_only_what_it_holds(quick, tmp_path):  # noqa: F811
    """A file of one analysis was taken for a file of all of them: the long results of the others were lost without a question."""
    w, s = quick, quick.session
    s.run("duplicate_analysis", name="Static", new_name="B")
    for name in ("Static", "B"):
        s.run("solve", analysis=name)
        w._solve_times[name] = (s.stored("result", name), 3600.0)
    assert w.unsaved_results() == ["Static", "B"]
    w._results_kept(["Static"])
    assert w.unsaved_results() == ["B"]
    w._solve_times.clear()
