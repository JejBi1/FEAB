"""The desktop window driven offscreen (no screen): background jobs with progress and cancel, locked panels, closing a
busy window. The VTK view is not rendered (platform offscreen); the logic of MainWindow is what is tested."""
from __future__ import annotations

import os
import shutil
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

from PySide6.QtCore import QSettings, Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QDialog, QDockWidget, QMessageBox, QToolBar  # noqa: E402

from feab.app import Session  # noqa: E402
from feab.ui import jobs  # noqa: E402
from feab.ui.window import MainWindow  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance() or QApplication(["feab"])
    if not isinstance(app, QApplication):               # another test made a bare QGuiApplication: widgets would crash
        pytest.skip("the Qt application of this process cannot show widgets")
    return app


@pytest.fixture
def messages(monkeypatch):
    """Dialogs are recorded and answered: warnings and criticals are collected, questions answer Yes."""
    class Log(list):
        answers: dict

    got = Log()
    monkeypatch.setattr(QMessageBox, "warning", staticmethod(lambda *a, **k: got.append(str(a[2])) or QMessageBox.StandardButton.Ok))
    monkeypatch.setattr(QMessageBox, "critical", staticmethod(lambda *a, **k: got.append(str(a[2])) or QMessageBox.StandardButton.Ok))
    answers = {"save": QMessageBox.StandardButton.Discard}               # the question "Save the changes of ...?" -> Discard

    def question(*a, **k):
        got.append("?" + str(a[2]))
        return answers["save"] if "Save the changes" in str(a[2]) else QMessageBox.StandardButton.Yes
    monkeypatch.setattr(QMessageBox, "question", staticmethod(question))
    got.answers = answers
    return got


def _project(tmp_path: Path, size: float | None = None) -> Path:
    dst = tmp_path / "cantilever.feab.json"
    shutil.copy(ROOT / "examples" / "cantilever.feab.json", dst)
    if size is not None:
        import json
        d = json.loads(dst.read_text(encoding="utf-8"))
        d["mesh"] = {"size": size}
        dst.write_text(json.dumps(d), encoding="utf-8")
    return dst


def _settings(tmp_path) -> QSettings:
    """The recent files of a test go to an ini file of its own, not to the registry of the user."""
    return QSettings(str(tmp_path / "settings.ini"), QSettings.Format.IniFormat)


@pytest.fixture
def win(qapp, tmp_path, messages):
    sess = Session(workdir=tmp_path / "work")
    w = MainWindow(sess, settings=_settings(tmp_path))
    w.show()
    yield w
    w.close()
    sess.close()


def _wait(cond, timeout=60.0):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        QApplication.processEvents()
        if cond():
            return True
        time.sleep(0.02)
    return False


def test_log_parsers():
    frac, msg = jobs.parse_mesh_log("Info    : Meshing 1D...\nInfo    : Meshing 2D...\nInfo    : [ 60%] Meshing surface 4\n")
    assert 0.1 < frac < 0.3 and "surface 4" in msg
    frac2, _ = jobs.parse_mesh_log("Info : Meshing 3D...\nInfo : Done meshing 3D (Wall 1s)\n")
    assert frac2 > frac
    assert jobs.parse_mesh_log("") == (0.0, "")
    assert jobs.parse_worker_log("numba warning\nstage: load the model\nstage: solve static (10 nodes)\n") == "solve static (10 nodes)"
    assert jobs.parse_worker_log("nothing") == ""


def test_mesh_job_locks_the_panels_and_unlocks(win, tmp_path):
    win.open_project(_project(tmp_path))
    assert win.tree.isEnabled() and win.inspector.isEnabled()
    win.run_mesh()
    assert win._job is not None and win.jobbar.isVisibleTo(win)
    assert not win.tree.isEnabled() and not win.inspector.isEnabled() and not win.btn_mesh.isEnabled() and not win.btn_add.isEnabled()
    assert not win.btn_export.isEnabled() and not win.btn_pick_sel.isEnabled() and not win.btn_probe.isEnabled()
    assert not any(a.isEnabled() for a in win._busy_actions)             # File > New / Open / Save / Import are locked too
    win.run_mesh()                                           # a second job is refused while one runs
    win.wait_idle()
    assert win._job is None and win.tree.isEnabled() and win.inspector.isEnabled() and win.btn_add.isEnabled()
    assert win.session.cached_mesh() is not None
    assert not win.jobbar.isVisibleTo(win)


def test_mesh_all_and_active_mesh_buttons(win, tmp_path):
    win.open_project(_project(tmp_path, size=10.0))
    win.session.run("add_mesh", name="fine", size=8.0)
    win.refresh_all()
    assert "default" in win.btn_mesh.text() and "(2)" in win.btn_mesh_all.text()
    win.run_mesh("fine")                                     # explicit: only the named mesh
    win.wait_idle()
    assert win.session.cached_mesh("fine") is not None and win.session.cached_mesh("default") is None
    win.run_mesh_all()
    win.wait_idle()
    assert win.session.cached_mesh("default") is not None


def test_cancel_a_running_mesh(win, tmp_path):
    win.open_project(_project(tmp_path, size=0.6))           # fine enough to take a few seconds
    win.run_mesh()
    assert _wait(lambda: any(win.session.workdir.glob("mesh*/mesh.log")), 20)
    time.sleep(0.3)
    win.cancel_job()
    win.wait_idle(30_000)
    assert win._job is None and win.session.cached_mesh() is None
    assert "cancelled" in win.statusBar().currentMessage() and win.tree.isEnabled()


def test_cancel_a_solve_keeps_the_session_usable(win, tmp_path, messages):
    win.open_project(_project(tmp_path, size=2.0))
    win.run_mesh()
    win.wait_idle()
    sess = win.session
    win.run_solve()
    assert _wait(lambda: sess._worker is not None and "stage: solve" in (sess.workdir / "worker.log").read_text(errors="replace"), 90)
    win.cancel_job()
    win.wait_idle(60_000)
    assert win._job is None and sess.state("Static") == "needs_update"       # not "failed": a cancel is no error
    assert "cancelled" in win.statusBar().currentMessage()
    assert not [m for m in messages if not m.startswith("?")]                # no error dialog
    assert sess.run("cancel") == {"mesh": 0, "worker": False}                # idle: nothing to stop


def test_closing_a_busy_window_cancels_and_waits(qapp, tmp_path, messages):
    sess = Session(workdir=tmp_path / "work")
    w = MainWindow(sess, settings=_settings(tmp_path))
    w.show()
    w.open_project(_project(tmp_path, size=0.6))
    w.run_mesh()
    assert _wait(lambda: any(sess.workdir.glob("mesh*/mesh.log")), 20)
    assert w.close()                                          # asks (answered Yes), cancels, waits - no crash
    assert any(m.startswith("?") for m in messages) and w._job is None
    sess.close()


def _step_file(path: Path) -> Path:
    import gmsh
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("t")
        occ = gmsh.model.occ
        base = occ.addBox(0, 0, 0, 40, 20, 10)
        hole = occ.addCylinder(10, 10, -1, 0, 0, 12, 4)
        occ.cut([(3, base)], [(3, hole)])
        occ.synchronize()
        gmsh.write(str(path))
    finally:
        gmsh.finalize()
    return path


def test_step_faces_can_be_picked_before_meshing(win, tmp_path):
    step = _step_file(tmp_path / "plate.step")
    win.session.run("set_geometry", kind="step", path=str(step))
    win.refresh_all(reset_view=True)
    assert win._job is not None and not win.tree.isEnabled()          # reading the geometry runs in the background
    win.wait_idle()
    assert win._surf_src is not None and win._surf_src[0] == "preview" and len(win._surf["triangles"]) > 50
    cyl = next(f for f in win._preview.faces if f["type"] == "Cylinder")
    win._on_face_picked(cyl["id"], "p", False)
    assert "Cylinder" in win.lbl_pick.text() and win.btn_pick_sel.isEnabled()
    curves, points = set(win._surf["curve_id"].tolist()), set(win._surf["vertex_id"].tolist())
    assert curves and points                                      # edges and points can be picked before meshing too
    assert win.session.cached_mesh() is None
    win.run_mesh()
    win.wait_idle()
    assert win._surf_src[0] == "mesh" and sorted(set(win._surf["face_id"].tolist())) == sorted(f["id"] for f in win._preview.faces)
    mesh = win.session.cached_mesh()                              # the preview numbers the curves and points as the mesh
    assert set(mesh.edge_id.tolist()) == curves == set(win._surf["curve_id"].tolist())
    assert set(mesh.vertex_id.tolist()) == points == set(win._surf["vertex_id"].tolist())
    # a selection of picked edges and points (and the face): the form gets them all, the view marks them
    c, v = sorted(curves)[:2], sorted(points)[0]
    win.set_pick_mode("edge")
    assert win.viewer.pick_mode == "edge" and win.cmb_pick.currentData() == "edge"
    win._on_item_picked("edge", c[0], False)
    win._on_item_picked("edge", c[1], True)
    win._on_item_picked("point", v, False)
    assert win.viewer.scene._chl_pd.GetNumberOfLines() > 0 and win.viewer.scene._vhl_pd.GetNumberOfVerts() == 1
    assert str(c[1]) in win.lbl_pick.text() and win.btn_pick_sel.isEnabled()
    win.add_selection_from_picked()
    win.inspector.form.set_values({"name": "Picked"})
    vals = win.inspector.form.values()
    assert vals["edges"] == c and vals["points"] == [v] and vals["faces"] == [cyl["id"]]
    assert win.inspector.apply()
    sel = win.session.project.selection("Picked")
    assert sel.edges == c and sel.points == [v]


@pytest.fixture
def quick(qapp, tmp_path, messages):
    """A window on an in-process session (no compute worker): solves of the small cantilever take a second."""
    sess = Session(workdir=tmp_path / "work", in_process=True)
    w = MainWindow(sess, settings=_settings(tmp_path))
    w.show()
    w.open_project(_project(tmp_path, size=10.0))
    yield w
    w.close()
    sess.close()


@pytest.fixture
def check_dialog(monkeypatch):
    """CheckDialog.exec does not block: it records the items and answers like the user would (`answer`)."""
    from PySide6.QtWidgets import QDialog
    from feab.ui import checks_dialog
    seen: list[dict] = []

    def fake_exec(self):
        seen.append({"level": self.level, "items": self.items})
        return QDialog.DialogCode.Accepted if fake_exec.accept else QDialog.DialogCode.Rejected
    fake_exec.accept = False
    monkeypatch.setattr(checks_dialog.CheckDialog, "exec", fake_exec)
    seen_holder = type("H", (), {"seen": seen, "answer": staticmethod(lambda ok: setattr(fake_exec, "accept", ok))})
    return seen_holder


def test_solve_meshes_first_and_an_error_blocks_it(quick, check_dialog):
    quick.session.project.analysis("Static").supports.clear()               # a mechanism
    quick.run_solve()
    assert quick._job is not None and quick._job.kind == "mesh"             # the checks of the faces need the mesh
    quick.wait_idle()
    assert quick._job is None and quick.session.cached_mesh() is not None
    assert [s["level"] for s in check_dialog.seen] == ["error"] and quick.session.state("Static") != "up_to_date"
    assert any(i["code"] == "no_support" for i in check_dialog.seen[0]["items"])


def test_warnings_ask_and_the_answer_decides(quick, check_dialog):
    quick.run_mesh()
    quick.wait_idle()
    quick.session.project.analysis("Static").cases[1].loads.clear()         # an empty load case: a warning only
    check_dialog.answer(False)
    quick.run_solve()
    assert quick._job is None and [s["level"] for s in check_dialog.seen] == ["warning"]
    check_dialog.answer(True)
    quick.run_solve()
    assert quick._job is not None and quick._job.kind == "solve"
    quick.wait_idle(120_000)
    assert quick.session.state("Static") == "up_to_date" and quick.cmb_color.currentText() == "Result"


def test_a_clean_setup_solves_without_a_dialog(quick, check_dialog):
    quick.run_mesh()
    quick.wait_idle()
    quick.run_solve()
    quick.wait_idle(120_000)
    assert check_dialog.seen == [] and quick.session.state("Static") == "up_to_date"


def test_title_shows_the_file_and_a_star_when_modified(quick):
    w = quick
    assert w.windowTitle() == "cantilever.feab.json[*] - FEAB" and not w.isWindowModified()
    w.session.run("add_material", name="Alu", E=70000.0)
    w._update_title()                                          # (the window does it within a second by itself)
    assert w.isWindowModified()
    assert w.save_project() and not w.isWindowModified()
    w.session.run("add_material", name="Alu", E=71000.0)
    assert w.is_modified()


def test_new_asks_to_save_and_forgets_file_and_results(quick, messages):
    w = quick
    w.session.run("add_material", name="Alu", E=70000.0)
    messages.answers["save"] = QMessageBox.StandardButton.Cancel
    w.new_project()
    assert w.session.path is not None and w.is_modified() and any("Save the changes of cantilever" in m for m in messages)
    messages.answers["save"] = QMessageBox.StandardButton.Discard
    w.new_project()
    assert w.session.path is None and not w.is_modified() and w.windowTitle() == "Untitled[*] - FEAB"
    assert len(w.session.project.analyses) == 0 and w.session.cached_mesh() is None
    w.new_project()                                            # nothing changed: no question
    assert sum("Save the changes" in m for m in messages) == 2


def test_open_asks_to_save_and_recent_files_come_back(quick, messages, tmp_path):
    w = quick
    first = Path(w.session.path)
    other = tmp_path / "other.feab.json"
    shutil.copy(first, other)
    assert w.recent.paths() == [str(first.resolve())]
    w.open_recent(str(other))
    assert w.recent.paths() == [str(other.resolve()), str(first.resolve())] and w.session.path == other.resolve()
    assert [a.text() for a in w.menu_recent.actions()][:2] == ["&1  other.feab.json", "&2  cantilever.feab.json"]
    w.session.run("add_material", name="Alu", E=70000.0)
    messages.answers["save"] = QMessageBox.StandardButton.Save                 # Save: the file is written, then the other opens
    w.open_recent(str(first))
    assert w.session.path == first.resolve() and not w.is_modified()
    assert "Alu" in other.read_text(encoding="utf-8")
    first.unlink()                                                            # a file that is gone leaves the list
    w.open_recent(str(first))
    assert str(first.resolve()) not in w.recent.paths()


def test_closing_with_unsaved_changes_can_be_cancelled(quick, messages):
    w = quick
    w.session.run("add_material", name="Alu", E=70000.0)
    messages.answers["save"] = QMessageBox.StandardButton.Cancel
    assert not w.close() and w.isVisible()
    messages.answers["save"] = QMessageBox.StandardButton.Discard
    assert w.close()


def test_report_dialog_and_report_from_the_window(quick, messages, monkeypatch, tmp_path):
    from PySide6.QtWidgets import QDialog
    from feab.ui import report_dialog
    quick.run_mesh()
    quick.wait_idle()
    quick.run_solve()
    quick.wait_idle(120_000)
    assert quick.session.state("Static") == "up_to_date"
    dlg = report_dialog.ReportDialog(quick.session, quick, "Static")
    fields = [dlg.lst_fields.item(i).text() for i in range(dlg.lst_fields.count())]
    assert dlg.analyses() == ["Static"] and "von Mises [MPa]" in fields
    dlg.lst_fields.item(fields.index("von Mises [MPa]")).setCheckState(Qt.CheckState.Checked)
    dlg.cmb_lang.setCurrentIndex(1)
    dlg.edt_path.setText(str(tmp_path / "from_window.html"))
    dlg.edt_title.setText("My report")
    opts = dlg.options()
    assert opts["analysis"] == "Static" and opts["lang"] == "en" and opts["fields"] == ["von Mises [MPa]"] and opts["title"] == "My report"
    r = quick.write_report({**opts, "max_cases": 1})
    assert r is not None and Path(r["html"]) == tmp_path / "from_window.html" and r["analyses"] == ["Static"]
    assert "My report" in Path(r["html"]).read_text(encoding="utf-8")
    assert quick.write_report({"analysis": "Nope"}) is None and any("unknown analysis" in m for m in messages)
    # Report button: the dialog answers OK without being shown, the file is the default one next to the project and is opened
    monkeypatch.setattr(report_dialog.ReportDialog, "exec", lambda self: QDialog.DialogCode.Accepted)
    opened: list[str] = []
    monkeypatch.setattr("feab.ui.window.QDesktopServices.openUrl", staticmethod(lambda url: opened.append(url.toLocalFile()) or True))
    quick.run_report()
    default = Path(f"{Path(quick.session.path).with_suffix('').with_suffix('')}_report.html")
    assert default.is_file() and [Path(o) for o in opened] == [default]


# ---------------------------------------------------------------------------------------------- the parts of the window
def _solved(w) -> None:
    w.run_mesh()
    w.wait_idle()
    w.run_solve()
    w.wait_idle(120_000)
    assert w.session.state("Static") == "up_to_date"


def test_docks_and_toolbars_fit_1280_px(qapp, tmp_path, messages):
    sess = Session(workdir=tmp_path / "work", in_process=True)
    w = MainWindow(sess, settings=_settings(tmp_path))
    w.resize(1280, 800)
    w.show()
    assert {d.windowTitle() for d in w.findChildren(QDockWidget)} == {"Model", "Inspector", "Results", "Result display"}
    assert w.dock_tree.widget() is w.tree and w.dock_inspector.widget() is w.inspector
    bars = w.findChildren(QToolBar)
    assert {b.windowTitle() for b in bars} == {"Project", "View"}                          # the result options: a dock
    for b in bars:
        assert b.sizeHint().width() <= 1280, f"toolbar {b.windowTitle()} overflows: {b.sizeHint().width()} px"
    w.close()
    sess.close()


def test_setup_markers_then_the_result_panel_after_a_solve(quick, check_dialog):
    w = quick
    w.run_mesh()
    w.wait_idle()
    sc = w.viewer.scene
    assert w.chk_setup.isChecked() and {m["role"] for m in sc.setup} == {"support", "load"}     # supports and loads on the model
    w.run_check()
    assert len(check_dialog.seen) == 1                                       # the Check button shows the checks of the setup
    w.chk_setup.setChecked(False)
    assert sc.setup == []
    w.chk_setup.setChecked(True)
    assert len(sc.setup) >= 2
    w.run_solve()
    w.wait_idle(120_000)
    assert w.session.state("Static") == "up_to_date" and w.cmb_color.currentText() == "Result"
    assert sc.setup == [] and not w.chk_setup.isChecked()                    # a result is shown: the markers give way to it
    w.chk_setup.setChecked(True)                                             # ... and come back on request
    assert len(sc.setup) >= 2
    rp = w.results_panel
    assert rp.tbl_extremes.rowCount() > 0 and rp.tbl_reactions.rowCount() > 0 and "Static" in rp.lbl_status.text()
    assert w.cmb_field.currentText() == "von Mises [MPa]" and w.cmb_case.count() == 2
    assert w.txt_summary.toPlainText().lstrip().startswith("{") and w.tabs_bottom.tabText(2) == "Raw JSON"
    # a table row selects the case / the field in the view
    rp.caseSelected.emit(1)
    assert w.cmb_case.currentIndex() == 1
    rp.fieldSelected.emit(w.cmb_field.itemText(2))
    assert w.cmb_field.currentIndex() == 2


def test_legend_controls_reach_the_view(quick):
    w = quick
    _solved(w)
    sc = w.viewer.scene
    lo, hi = w.spn_lo.value(), w.spn_hi.value()
    assert w.chk_auto.isChecked() and hi > lo and sc.legend_opts["range"] is None
    w.chk_auto.setChecked(False)
    assert w.spn_hi.isEnabled()
    w.spn_hi.setValue(hi / 2)
    assert sc.legend_opts["range"] == (w.spn_lo.value(), w.spn_hi.value()) and w.spn_hi.value() == pytest.approx(hi / 2, rel=1e-4)
    w.spn_bands.setValue(6)
    w.chk_minmax.setChecked(True)
    w.chk_undef.setChecked(True)
    assert sc.legend_opts["bands"] == 6 and sc.legend_opts["minmax"] is True and sc.undef_actor.GetVisibility()
    w.set_phase("results")                                                   # the ribbon offers what a static result takes
    rb = w.ribbon.buttons
    assert rb["assess_welds"].isEnabled() and rb["hotspots"].isEnabled() and rb["animation"].isEnabled()
    assert not rb["steel_check"].isEnabled() and "frame" in rb["steel_check"].toolTip()
    assert not rb["sine_assessment"].isEnabled()
    w.cmb_cmap.setCurrentIndex(w.cmb_cmap.findData("viridis"))
    w.chk_sym.setChecked(True)
    assert sc.legend_opts["colormap"] == "viridis" and sc.legend_opts["symmetric"] is True
    w.chk_surface.setChecked(True)
    w.cmb_place.setCurrentIndex(w.cmb_place.findData("left"))
    w.spn_flo.setValue(1.0)
    w.spn_fhi.setValue(5.0)
    w.chk_filter.setChecked(True)
    assert sc.legend_opts["surface"] and sc.legend_opts["place"] == "left" and sc.legend_opts["filter"] == (1.0, 5.0)
    w.display.reset()
    assert sc.legend_opts["filter"] is None and sc.legend_opts["colormap"] == "rainbow" and sc.legend_opts["place"] == "right"
    d = w.display                                                            # peaks cut off, then a slider over the data range
    d.cmb_clip.setCurrentIndex(d.cmb_clip.findData(99.0))
    assert sc.legend_opts["clip"] == 99.0 and sc.shown_range[1] < sc.data_range[1]
    assert w.spn_hi.value() == pytest.approx(sc.shown_range[1], rel=1e-5)
    d.sld_hi.setValue(500)
    lo, hi = sc.data_range
    assert not w.chk_auto.isChecked() and sc.legend_opts["range"][1] == pytest.approx(lo + 0.5 * (hi - lo), rel=1e-4)
    assert sc.lut.GetUseAboveRangeColor() and sc.scalar_bar.GetDrawAboveRangeSwatch()           # the peak grey
    d.chk_reverse.setChecked(True)
    assert sc.legend_opts["reverse"] is True
    d.reset()
    assert w.chk_auto.isChecked() and sc.legend_opts["clip"] == 0.0 and not sc.legend_opts["reverse"]
    assert "S1 [MPa]" in [w.cmb_field.itemText(i) for i in range(w.cmb_field.count())]
    w.session.run("add_coordinate_system", name="cyl", kind="cylindrical")              # the axes of the components
    w.refresh_all()
    w.cmb_csys.setCurrentIndex(w.cmb_csys.findData("cyl"))
    names = [w.cmb_field.itemText(i) for i in range(w.cmb_field.count())]
    assert "Ur [mm] (cyl)" in names and "Stt [MPa] (cyl)" in names
    w.cmb_field.setCurrentText("Ur [mm] (cyl)")
    assert sc._surf_title == "Ur [mm] (cyl)"
    w.cmb_csys.setCurrentIndex(0)
    assert "Ur [mm] (cyl)" not in [w.cmb_field.itemText(i) for i in range(w.cmb_field.count())]
    # compare: the second view shows the other case with the same camera and one colour range
    w.cmb_field.setCurrentText("von Mises [MPa]")
    w.btn_compare.setChecked(True)
    cv = w.compare
    assert cv.cmb_analysis.currentText() == "Static" and cv.viewer.scene.renderer.GetActiveCamera() is         sc.renderer.GetActiveCamera()
    cv.cmb_case.setCurrentIndex(1)
    lo2, hi2 = cv.data_range("von Mises [MPa]", sc.legend_opts)
    rng = sc.legend_opts["range"]
    assert rng is not None and rng[1] >= hi2 and cv.viewer.scene.legend_opts["range"] == rng
    assert cv.viewer.scene._surf_title == "von Mises [MPa]"
    w.btn_compare.setChecked(False)
    assert sc.legend_opts["range"] is None and cv.isHidden()
    w.cmb_field.setCurrentIndex(2)                                           # another field: another unit, the range is automatic again
    assert w.chk_auto.isChecked() and sc.legend_opts["range"] is None
    w.spn_scale.setValue(0.0)
    assert sc.deform_scale == 0.0


def test_probe_animation_and_export(quick, tmp_path):
    w = quick
    _solved(w)
    assert w.btn_probe.isEnabled() and w.act_csv.isEnabled()
    w.btn_probe.setChecked(True)
    assert w.viewer.probe_mode
    w.viewer.pointProbed.emit([10.0, 10.0, 100.0])                           # what a click in the probe mode sends
    case = w.cmb_case.currentText()
    assert w.last_probe is not None and w.last_probe["values"][case]["von Mises [MPa]"] > 0
    assert "von Mises" in w.statusBar().currentMessage()
    w.btn_probe.setChecked(False)
    assert not w.viewer.probe_mode
    # a static result animates as a ramp of the deformation
    assert w.anim.mode == "static" and w.anim_bar.btn.isEnabled()
    w.anim.show_phase(0.5)
    assert w.viewer.scene.deform_scale > 0 and abs(w.viewer.scene.deform_scale - w.anim._scale) < 1e-9
    # export
    out = w.export_results("csv", str(tmp_path / "r.csv"))
    assert out["nodes"] > 0 and (tmp_path / "r.csv").read_text().startswith("node,x,y,z")
    assert w.export_results("vtu", str(tmp_path / "r.vtu"))["format"] == "vtu" and (tmp_path / "r.vtu").stat().st_size > 1000
    png = w.export_screenshot(str(tmp_path / "s.png"))
    assert png and Path(png).stat().st_size > 500
    gif = w.export_animation(str(tmp_path / "a.gif"))                        # one ramp cycle of the deformation
    from PIL import Image
    with Image.open(gif) as im:
        assert im.n_frames == 36
    assert w.anim.mode == "static" and w.viewer.scene.legend_opts["range"] is None


def test_an_edit_in_the_inspector_keeps_the_result_marked_out_of_date(quick):
    w = quick
    _solved(w)
    sc = w.viewer.scene
    assert not sc.stale and not w._result_stale
    w._on_tree_activated("load", ("Static", "Tip force", 0))                 # the form of the load opens in the inspector
    assert w.inspector.form is not None and "F" in w.inspector.form.rows
    w.inspector.form.set_values({"F": [0, -200, 0]})
    assert w.inspector.apply()
    assert w.session.state("Static") == "needs_update" and w._shown is not None   # the picture stays ...
    assert sc.stale and w._result_stale and w.cmb_color.currentText() == "Result"  # ... with the badge
    assert w.tree.item_texts("analysis", "Static")[2] == "stale"
    assert w.results_panel.lbl_status.text().startswith("OUT OF DATE") and w.results_panel.tbl_extremes.rowCount() > 0
    assert not w.btn_probe.isEnabled() and not w.act_csv.isEnabled()          # no probe / export of a result that is not current
    assert w.is_modified()
    w.run_solve()
    w.wait_idle(120_000)
    assert not sc.stale and not w._result_stale and w.btn_probe.isEnabled()
    assert not w.results_panel.lbl_status.text().startswith("OUT OF DATE")


def test_a_changed_mesh_keeps_the_old_picture_marked(quick):
    w = quick
    w.run_mesh()
    w.wait_idle()
    w.session.run("set_mesh", size=8.0)                                       # the mesh is out of date; the picture stays
    w.refresh_all()
    assert w.viewer.scene.stale and w._surf is not None and w._surf_src[0] == "mesh"
    w.run_mesh()
    w.wait_idle()
    assert not w.viewer.scene.stale


def test_edits_through_the_tree(quick, messages):
    w = quick
    asked: list[str] = []
    errors: list[str] = []
    w.tree.ask_yes = lambda title, text: asked.append(text) or False
    w.tree.report = errors.append
    assert not w.tree.delete_item("selection", "Root")                       # used by the support: the user refuses to force it
    assert any("Root" in a for a in asked) and any(s.name == "Root" for s in w.session.project.selections)
    assert not w.tree.rename_item("selection", "Root", new_name="Tip")       # taken: the command refuses, the message is shown
    assert errors and "Tip" in errors[-1] and "Tip" in w.statusBar().currentMessage()
    w.tree.ask_yes = lambda title, text: True
    assert w.tree.delete_item("selection", "Root")                           # with the support that uses it
    assert not any(s.name == "Root" for s in w.session.project.selections)
    assert w.session.project.analysis("Static").supports == [] and w.tree.item_texts("selection", "Root") is None
    w.inspector.show_item("selection", "Tip")
    assert w.tree.rename_item("selection", "Tip", new_name="Top")
    assert w.inspector.current is None and w.inspector.form is None          # the open form of the old name is gone
    assert w.tree.item_texts("selection", "Top") is not None and w.is_modified()
    assert w.tree.rename_item("analysis", "Static", new_name="Beam")        # the active analysis follows its new name
    assert w._current_analysis_name() == "Beam" and w.tree.item_texts("analysis", "Beam") is not None


def test_a_material_from_the_library_and_new_items_in_the_inspector(quick, monkeypatch):
    from feab.model.library import library_materials
    from feab.ui import materials
    w = quick
    key = library_materials()[0]["id"]

    def fake_exec(self):
        self.editor.apply_library(key)
        return QDialog.DialogCode.Accepted
    monkeypatch.setattr(materials.MaterialDialog, "exec", fake_exec)
    assert w.add_material_dialog()
    mat = w.session.project.material(key)
    assert mat.E > 1000 and w.tree.item_texts("material", key) is not None and w.tree.current() == ("material", key)
    # a selection from the picked faces: the form opens with them, a pick while it is open adds to them
    w._on_face_picked(3, "p", False)
    w._on_face_picked(4, "p", True)
    w.add_selection_from_picked()
    w.inspector.form.set_values({"name": "Picked"})
    assert w.inspector.form is not None and w.inspector.form.values()["faces"] == [3, 4]
    w._on_face_picked(5, "p", True)
    assert w.inspector.form.values()["faces"] == [3, 4, 5]
    assert w.inspector.apply() and w.session.project.selection("Picked").faces == [3, 4, 5]
    assert w.tree.item_texts("selection", "Picked") is not None
    # a new load case: a load in a case that does not exist yet
    w.add_item("load", new_case=True)
    assert w.inspector.form.rows["case"].editor.get() == "LC3"
    w.add_item("analysis")
    assert w.inspector.lbl_title.text() == "New analysis"


def test_a_modal_result_has_modes_and_animates(quick):
    w = quick
    s = w.session
    s.run("add_analysis", name="Modes", type="modal", modes=3)
    s.run("add_support", analysis="Modes", kind="fixed", selection="Root")
    w.refresh_all()
    w.tree.select("analysis", "Modes")
    w._on_tree_activated("analysis", "Modes")
    assert w._current_analysis_name() == "Modes"
    w.run_mesh()
    w.wait_idle()
    w.run_solve()
    w.wait_idle(120_000)
    assert s.state("Modes") == "up_to_date" and w.cmb_color.currentText() == "Result"
    assert w.cmb_case.count() == 3 and w.cmb_case.itemText(0).startswith("Mode 1")
    rp = w.results_panel
    assert rp.tbl_modes.rowCount() == 3 and rp.tabs.currentIndex() == rp._tabs["modes"]
    rp.modeSelected.emit(2)
    assert w.cmb_case.currentIndex() == 2 and w.anim.mode == "mode" and w.anim.case == 2
    w.anim.show_phase(0.25)                                                   # the quarter of the cycle: the shape at full amplitude
    assert abs(w.viewer.scene.deform_scale - w.anim._scale) < 1e-9 and w.anim._scale > 0
    w.anim.play()
    assert w.anim.playing
    w.cmb_case.setCurrentIndex(0)                                            # another mode stops the playing
    assert not w.anim.playing
    w._on_tree_activated("analysis", "Static")                               # another analysis: its (missing) result is not shown
    assert w._shown is None and w.cmb_field.count() == 0 and w.cmb_color.currentText() == "Part"


def test_phases_schematic_theme_and_floating_docks(qapp, tmp_path, messages):
    sess = Session(workdir=tmp_path / "work", in_process=True)
    w = MainWindow(sess, settings=_settings(tmp_path))
    w.resize(1280, 800)
    w.show()
    assert list(w._phase_btns) == ["schematic", "model", "assembly", "setup", "results"]
    w.set_phase("schematic")
    assert w.central_stack.currentWidget() is w.schematic
    w.schematic.grab()                      # paints now: repaint() paints nothing when the offscreen screen hides the window
    w.set_phase("model")
    assert w.central_stack.currentIndex() == 1
    w.set_theme("dark")
    w.set_theme("light")
    w.dock_tree.setFloating(True)
    assert w.dock_tree.isFloating()
    w.dock_tree.setFloating(False)
    sess.run("add_analysis", name="M", type="modal")
    sess.run("add_analysis", name="H", type="harmonic")
    w.set_phase("schematic")
    w.schematic.grab()
    w.schematic.linkRequested.emit("M", "H", "basis")
    assert sess.project_data().analysis("H").links == {"basis": "M"}
    # the model card: the meshes are rows of it, an analysis gets another mesh by a drag (signal), a new one on a mesh
    sess.run("add_mesh", name="fine", size=2.0)
    w.refresh_all()
    w.schematic.grab()
    assert set(w.schematic._mesh_rows) == {"default", "fine"} and w.schematic._model_rect.width() > 0
    w.schematic.meshAssignRequested.emit("M", "fine")
    assert sess.project_data().analysis("M").mesh == "fine"
    w.schematic.modelRequested.emit("analysis", "fine")
    assert w.inspector.form is not None and w.inspector.form.values()["mesh"] == "fine"
    w.schematic.modelRequested.emit("mesh", "fine")
    assert w._active_mesh == "fine"
    w.open_calculator_form()
    assert w._open_windows and w._open_windows[0].kind and w._open_windows[0].diagram.renderer().isValid()
    w._open_windows[0].close()
    w.close()
    sess.close()


def test_schematic_rows_open_the_model_without_the_result(quick, monkeypatch):
    """Clicks in the schematic of a solved project of boxes: geometry and materials open on the plain model (no import
    dialog), the results come back with their row or phase, another analysis does not show the result of the first."""
    from PySide6.QtTest import QTest
    w = quick
    monkeypatch.setattr(w, "import_step_dialog", lambda: pytest.fail("the project has a geometry"))
    _solved(w)
    w.session.run("add_analysis", name="Modes", type="modal", modes=3)
    w.refresh_all()
    assert w.cmb_color.currentData() == "Result"

    def click(pick) -> None:
        w.set_phase("schematic")
        w.schematic.grab()                                                   # paints now: the rows get their places
        QTest.mouseClick(w.schematic, Qt.MouseButton.LeftButton, pos=pick(w.schematic).center().toPoint())

    def model_row(what):
        return lambda s: next(r for r, k, _ in s._model_rows if k == what)

    def card_row(name, row):
        return lambda s: next(r for r, n, k in s._hitboxes if (n, k) == (name, row))

    click(model_row("geometry"))
    assert w._phase == "model" and w.inspector.current == ("geometry", "") and w.cmb_color.currentData() == "Part"
    w.set_phase("results")
    assert w.cmb_color.currentData() == "Result"
    click(model_row("materials"))
    first = w.session.project_data().materials[0].name
    assert w._phase == "model" and w.inspector.current == ("material", first) and w.cmb_color.currentData() == "Part"
    click(card_row("Static", "results"))
    assert w._phase == "results" and w.cmb_color.currentData() == "Result"
    click(card_row("Static", "geometry"))
    assert w._phase == "model" and w.inspector.current == ("geometry", "") and w.cmb_color.currentData() == "Part"
    click(card_row("Static", "setup"))
    assert w._phase == "setup" and w.inspector.current == ("analysis", "Static")
    click(card_row("Modes", "results"))
    assert w._current_analysis_name() == "Modes" and w._shown is None and w.cmb_color.currentData() == "Part"
    w.schematic._set_hover(w.schematic._model_rows[0][0])
    assert w.schematic.cursor().shape() == Qt.CursorShape.PointingHandCursor


def test_material_library_window(qapp, tmp_path, messages):
    from feab.ui.material_library import MaterialLibrary
    sess = Session(workdir=tmp_path / "work", in_process=True)
    dlg = MaterialLibrary(sess, compare=True)
    assert dlg.table.rowCount() == len(sess.run("list_materials")["materials"]) and dlg.tabs.currentIndex() == 1
    dlg.edit.setText("SS400")                                                # a JIS designation finds the EN grade
    assert dlg.apply_filter() >= 1
    shown = [dlg.table.item(r, 0).data(Qt.ItemDataRole.UserRole) for r in range(dlg.table.rowCount()) if not dlg.table.isRowHidden(r)]
    assert "S235JR" in shown and "1.4301" not in shown
    dlg.edit.clear()
    dlg.select(["S235JR", "1.4301"])
    assert sorted(dlg.selected()) == ["1.4301", "S235JR"] and dlg.compare.columnCount() == 3
    labels = [dlg.compare.item(r, 0).text() for r in range(dlg.compare.rowCount())]
    assert "JIS" in labels and "R_e [MPa]" in labels
    dlg.tabs.setCurrentIndex(0)
    assert "SUS304" in dlg.details.toPlainText() or "SS400" in dlg.details.toPlainText()
    assert sorted(dlg.add_selected()) == ["1.4301", "S235JR"]
    assert {"S235JR", "1.4301"} <= {m.name for m in sess.project_data().materials}
    dlg.close()
    sess.close()


def test_results_solved_elsewhere_open_with_the_project(win, tmp_path, messages, monkeypatch):
    """File > Pack for Another Computer, a solve in another session (the server), the results file beside the project:
    opening the project loads it and shows the results; File > Load Results asks before a file of another version."""
    import json
    import zipfile
    from PySide6.QtWidgets import QFileDialog
    proj = _project(tmp_path, size=10.0)
    assert win.open_project(proj) and win._phase == "model"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: (a[2], "")))
    infos = []
    monkeypatch.setattr(QMessageBox, "information", staticmethod(lambda *a, **k: infos.append(a[2])))
    packed = win.pack_project_dialog()
    assert packed["path"] == str(tmp_path / "cantilever.feabpack.zip") and "--save-results" in infos[0]
    with Session(workdir=tmp_path / "server", in_process=True) as srv:               # the other computer
        srv.run("open", path=str(proj))
        name = srv.project.analyses[0].name
        srv.run("solve", analysis=name)
        srv.run("save_results")
    assert win.open_project(proj)
    assert win._phase == "results" and win.session.run("state", analysis=name) == "up_to_date"
    assert "Loaded results" in win.statusBar().currentMessage()
    f = tmp_path / "cantilever.feabres"
    with zipfile.ZipFile(f) as z:
        files = {n: z.read(n) for n in z.namelist()}
    man = json.loads(files["manifest.json"])
    man["code_digest"] = "0" * 20
    files["manifest.json"] = json.dumps(man).encode()
    with zipfile.ZipFile(f, "w") as z:
        for n, b in files.items():
            z.writestr(n, b)
    assert win.open_project(proj) and win._phase == "model"                          # another version: not loaded on open
    assert "not loaded" in win.statusBar().currentMessage()
    out = win.load_results_dialog(str(f))                                            # the question is answered Yes
    assert out["analyses"] == [name] and any("Load it anyway" in m for m in messages) and win._phase == "results"
