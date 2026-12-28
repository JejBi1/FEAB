"""What the window must not lose or mix up: edits without Apply, results without a file, the project while a job runs, the
time and the legend of a picture, the names a tool offers. MainWindow offscreen with an in-process session."""
from __future__ import annotations

import os

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6.QtWidgets")

from PySide6.QtCore import QSettings
from PySide6.QtWidgets import QMessageBox

from feab.app import Session
from feab.ui.window import MainWindow, project_signature

B = QMessageBox.StandardButton


@pytest.fixture
def asked(monkeypatch):
    """Every dialog is recorded; a question gets `answer`."""
    class Log(list):
        answer = B.Discard
    got = Log()
    for kind in ("warning", "critical"):
        monkeypatch.setattr(QMessageBox, kind, staticmethod(lambda *a, **k: got.append(str(a[2])) or B.Ok))
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: got.append(str(a[2])) or got.answer))
    return got


@pytest.fixture
def win(qapp, tmp_path, asked):
    s = Session(workdir=tmp_path / "work", in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 100, 10, 10]])
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=7.85e-9, alpha=1.2e-5)
    s.run("add_material", name="Alu", E=70000.0, nu=0.33, rho=2.7e-9)
    s.run("set_mesh", size=10.0)
    s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": [1, 0, 0]})
    s.run("add_selection", name="Tip", plane={"point": [100, 0, 0], "normal": [1, 0, 0]})
    for name, case in (("Static", "Bend"), ("Second", "Pull")):
        s.run("add_analysis", name=name, type="static")
        s.run("add_support", analysis=name, kind="fixed", selection="Root")
        s.run("add_load", analysis=name, case=case, kind="force", selection="Tip", F=[0.0, 0.0, -10.0])
    w = MainWindow(s, settings=QSettings(str(tmp_path / "settings.ini"), QSettings.Format.IniFormat))
    w.refresh_all()
    yield w
    w._solve_times.clear()
    w._saved_sig = project_signature(s.project_data())      # nothing to save: the end of the test run closes it once more
    asked.answer = B.Discard
    w.close()
    s.close()


# ------------------------------------------------------------------------------------------------ edits without Apply

def test_edits_without_apply_wait_for_their_item(win):
    i = win.inspector
    i.show_item("part", "Part1")
    i.form.set_values({"shell_thickness": 2.5})
    i.show_item("part", "Part2")
    assert i.form.values()["shell_thickness"] == 0.0 and not i.is_dirty()
    assert i.unapplied() == ["Part Part1"]
    i.show_item("part", "Part1")
    assert i.form.values()["shell_thickness"] == 2.5 and "not applied" in i.lbl_message.text()
    i.apply()
    assert win.session.project.shell_thickness["Part1"] == 2.5 and i.unapplied() == []
    i.show_item("part", "Part1")
    i.form.set_values({"shell_thickness": 9.0})
    i.revert()
    assert i.form.values()["shell_thickness"] == 2.5 and i.unapplied() == []
    i.form.set_values({"shell_thickness": 9.0})
    i.forget()                                                    # another project: nothing of the old one comes back
    i.show_item("part", "Part1")
    assert i.form.values()["shell_thickness"] == 2.5


def test_a_solve_warns_about_edits_without_apply(win, monkeypatch):
    win.session.run("mesh")
    win.refresh_all()
    seen = []
    monkeypatch.setattr(win, "_confirm_checks", lambda name, items: seen.append([x["code"] for x in items]) or False)
    win.inspector.show_item("part", "Part1")
    win.run_solve()
    win.inspector.form.set_values({"shell_thickness": 9.0})
    win.run_solve()
    assert "not_applied" not in seen[0] and "not_applied" in seen[1]


# ------------------------------------------------------------------------------------------------ materials, links

def test_a_material_can_be_taken_away_and_a_default_set(win):
    s, i = win.session, win.inspector
    s.run("assign_material", part="Part1", material="Alu")
    i.show_item("part", "Part1")
    i.form.set_values({"material": ""})
    i.apply()
    assert "Part1" not in s.project.assignment
    i.show_item("parts", "")
    i.form.set_values({"material": "Alu"})
    i.apply()
    assert s.project.default_material == "Alu"
    i.show_item("part", "Part1")                                  # the page of a part names the default it uses
    combo = i.form.rows["material"].editor.combo
    assert "Alu" in combo.currentText() and combo.currentIndex() == 0 and not i.form.values().get("material")
    i.form.set_values({"material": "Steel"})
    assert i.form.values()["material"] == "Steel"
    i.form.set_values({"material": ""})
    assert not i.form.values().get("material") and not i.is_dirty()
    s.run("assign_material", part="*", material="")
    assert s.project.default_material == ""


def test_a_link_can_be_removed(win, asked):
    s = win.session
    s.run("add_analysis", name="Modes", type="modal")
    s.run("add_analysis", name="Sine", type="harmonic")
    s.run("link_analysis", analysis="Sine", role="basis", source="Modes")
    win.refresh_all()
    asked.answer = B.Yes
    assert win.tree.delete_item("link", ("Sine", "basis"))
    assert s.project.analysis("Sine").links == {} and "basis" in asked[-1]
    from feab.app.session import CommandError
    with pytest.raises(CommandError, match="no link"):
        s.run("link_analysis", analysis="Sine", role="basis", source="")


# ------------------------------------------------------------------------------------------------ a job runs

def test_the_project_is_locked_while_a_tool_runs_and_its_window_shows_the_result(win, monkeypatch):
    win.open_tool_dialog("parametric_study")
    dlg = win._open_windows[-1]
    dlg.form.set_values({"parameters_json": '{"mesh.size": [10]}', "watch_json": '["Static:cases.Bend.max_displacement_mm"]'})
    assert dlg.run_command() is None and win._job is not None           # in the background
    assert not win.schematic.isEnabled() and not win.menu_add.isEnabled() and not dlg.isEnabled()
    win.wait_idle(60_000)
    assert win.schematic.isEnabled() and win.menu_add.isEnabled() and dlg.isEnabled()
    assert dlg.table.rowCount() == 1 and '"failed": 0' in dlg.txt.toPlainText()
    win._close_project_windows()                                        # what a new project does
    assert not dlg.isVisible()


def test_deleting_in_the_schematic_asks(win, asked):
    asked.answer = B.No
    win._on_schematic_delete("Second")
    assert asked and any(a.name == "Second" for a in win.session.project.analyses)
    asked.answer = B.Yes
    win._on_schematic_delete("Second")
    assert not any(a.name == "Second" for a in win.session.project.analyses)


def test_a_tool_follows_the_chosen_analysis(win):
    win.open_tool_dialog("hotspots")
    win.open_tool_dialog("convergence")
    dlg = win._open_windows[-1]
    assert dlg.form.values()["case"] == "Bend"
    dlg.form.set_values({"levels": 4})
    dlg.form.set_values({"analysis": "Second"})
    v = dlg.form.values()
    assert v["analysis"] == "Second" and v["case"] == "Pull" and v["levels"] == 4


# ------------------------------------------------------------------------------------------------ results without a file

def test_long_results_are_not_lost_without_a_question(win, asked, tmp_path):
    s = win.session
    s.run("solve", analysis="Static")
    win._saved_sig = None
    s.run("save", path=str(tmp_path / "p.feab.json"))
    win._saved_sig = project_signature(s.project_data())
    win._solve_times["Static"] = (s.stored("result", "Static"), 5.0)
    assert win.unsaved_results() == [] and win.maybe_save() and not asked        # quick to compute again
    win._solve_times["Static"] = (s.stored("result", "Static"), 500.0)
    asked.answer = B.Cancel
    assert win.unsaved_results() == ["Static"] and not win.maybe_save() and "Static" in asked[-1]
    asked.answer = B.Discard
    assert win.maybe_save()
    win._results_kept(["Static"])                                                          # saved to a results file
    assert win.unsaved_results() == []


# ------------------------------------------------------------------------------------------------ the picture

def test_the_probe_reads_the_shown_time(win, monkeypatch):
    s = win.session
    s.run("add_support", analysis="Static", kind="displacement", selection="Root", ux=0.0)
    s.run("solve", analysis="Static")
    win._load_results_if_ready()
    win.refresh_all(show_result=True)
    view = win._shown["view"]
    assert win._shown_step() == -1                                    # a result without times
    monkeypatch.setattr(view, "times", np.array([0.0, 1.0, 2.0]))
    win.anim.step = 1                                                 # the user stopped at the second time
    assert win.anim.view is view and win._shown_step() == 1
    got = {}
    run = s.run
    monkeypatch.setattr(s, "run", lambda name, **k: got.update(k) or run("probe_point", **{**k, "step": -1})
                        if name == "probe_point" else run(name, **k))
    win._on_point_probed((50.0, 5.0, 5.0))
    assert got["step"] == 1


def test_mesh_quality_ignores_the_limits_of_the_result(win):
    s = win.session
    s.run("solve", analysis="Static")
    win._load_results_if_ready()
    win.refresh_all(show_result=True)
    win.chk_filter.setChecked(True)
    win.spn_flo.setValue(1e6)
    win.spn_fhi.setValue(2e6)
    assert win._value_limits()["filter"] == (1e6, 2e6)
    win.cmb_color.setCurrentIndex(win.cmb_color.findData("Mesh quality"))
    assert win.viewer.scene.legend_opts["filter"] is None and win.viewer.scene.legend_opts["range"] is None
    win.cmb_color.setCurrentIndex(win.cmb_color.findData("Result"))
    assert win.viewer.scene.legend_opts["filter"] == (1e6, 2e6)


def test_a_click_on_a_result_shows_it_in_czech_too(win):
    s = win.session
    s.run("solve", analysis="Static")
    win._load_results_if_ready()
    win.refresh_all(show_result=True)
    k = win.cmb_color.findData("Result")
    win.cmb_color.setItemText(k, "Výsledek")
    win.cmb_color.setCurrentIndex((k + 1) % win.cmb_color.count())
    win._on_tree_activated("result", ("Static", "Bend"))
    assert win.cmb_color.currentData() == "Result"


def test_the_second_view_takes_the_nearest_time(qapp):
    from feab.ui.compare import CompareView
    c = CompareView.__new__(CompareView)
    c._view = type("V", (), {"times": np.array([0.0, 1.0, 4.0])})()
    assert [CompareView._step_at(c, t) for t in (None, 0.4, 0.9, 3.0, 99.0)] == [-1, 0, 1, 2, 2]
    c._view = None
    assert CompareView._step_at(c, 1.0) == -1


def test_a_cut_takes_every_part_of_the_picture(win):
    from vtkmodules.vtkRenderingCore import vtkMapper
    v = win.viewer.scene
    maps = {id(m) for m in vars(v).values() if isinstance(m, vtkMapper)}
    clipped = {id(m) for m in v._clipped_maps}
    left = [n for n, m in vars(v).items() if isinstance(m, vtkMapper) and id(m) in maps - clipped]
    # the axes of the open coordinate system and the single elements stay whole, also in the part cut away
    assert left == ["_axes_map", "_el_map", "_eledge_map", "_elnode_map"], left


def test_a_missing_command_is_not_offered(win):
    """The ribbon has no button that would open a command which is not there (a module that failed to load)."""
    win._commands_meta = {k: v for k, v in win._commands_meta.items() if k not in ("hotspots", "steel_check")}
    win._populate_rail("results")
    assert "hotspots" not in win.ribbon.buttons and "steel_check" not in win.ribbon.buttons
    assert "assess_bolts" in win.ribbon.buttons
