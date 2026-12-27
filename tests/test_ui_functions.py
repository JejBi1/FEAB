"""Functions of the window found broken by the test of the whole GUI: a tool that never ran, clicks in the tree that did nothing, the
undo after an import, a form that could only be refused, and the errors of the engine and the progress of a job in Czech."""
from __future__ import annotations

import os
import re
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6.QtWidgets")
pytest.importorskip("vtkmodules.vtkRenderingCore")

from PySide6.QtCore import QSettings, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QFileDialog

from feab.app import Session
from feab.app.session import CommandError
from feab.ui import i18n, jobs
from feab.ui.dialogs import QMessageBox
from feab.ui.tools_dialog import CommandRunnerDialog
from feab.ui.view_header import SLACK
from feab.ui.window import MainWindow
from tests.code_texts import raised

app = QApplication.instance() or QApplication([])
ROOT = Path(__file__).resolve().parents[1]


def model(s: Session) -> None:
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 20, 200]])
    s.run("add_material", name="Steel", E=210000.0, nu=0.3)
    s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": [0, 0, 1]})
    s.run("add_selection", name="Tip", plane={"point": [0, 0, 200], "normal": [0, 0, 1]})
    s.run("add_analysis", name="Static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Root")
    s.run("add_load", analysis="Static", case="Down", kind="force", selection="Tip", F=[0, -100, 0])


@pytest.fixture
def win(tmp_path, monkeypatch):
    boxes: list[str] = []
    for name in ("warning", "critical", "information"):
        monkeypatch.setattr(QMessageBox, name, staticmethod(lambda *a, **k: boxes.append(str(a[2])) or QMessageBox.StandardButton.Ok))
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.StandardButton.Discard))
    s = Session(workdir=tmp_path / "w", in_process=True)
    w = MainWindow(s, settings=QSettings(str(tmp_path / "set.ini"), QSettings.Format.IniFormat))
    w.show()
    model(s)
    w.refresh_all()
    w.boxes = boxes
    yield w
    w.close()
    s.close()


@pytest.fixture
def czech(monkeypatch):
    monkeypatch.setattr(i18n, "_lang", "cs")


def _click(w: MainWindow, kind: str) -> None:
    view = w.tree.view
    it = next(x for x in w.tree._items() if w.tree._tag(x) and w.tree._tag(x)[0] == kind)
    view.scrollToItem(it)
    app.processEvents()
    QTest.mouseClick(view.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, view.visualItemRect(it).center())
    app.processEvents()


def test_the_tool_add_combination_adds_it(win):
    d = CommandRunnerDialog(win.session, "add_combination", win)
    d.form.set_values({"analysis": "Static", "name": "ULS", "factors_json": '{"Down": 1.35}'})
    assert d.run_command() is not None, d.txt.toPlainText()
    assert [(c.name, c.factors) for c in win.session.project_data().analysis("Static").combinations] == [("ULS", {"Down": 1.35})]
    d.close()


def test_a_click_on_the_highlighted_row_of_the_tree_brings_its_form_back(win):
    win.tree.view.expandAll()
    _click(win, "analysis")
    win.add_item("load")
    assert win.inspector.adding
    _click(win, "analysis")
    assert not win.inspector.adding and win.inspector.current == ("analysis", "Static")
    _click(win, "material")
    win.inspector.form.set_values({"E": 200000.0})
    assert win.inspector.apply() and win.undo()
    _click(win, "material")
    assert win.inspector.form is not None and win.inspector.form.quiet_values()["E"] == 210000.0


def test_an_imported_geometry_can_be_taken_back(win, monkeypatch, tmp_path):
    f = tmp_path / "part.step"
    f.write_text("ISO-10303-21;")
    monkeypatch.setattr(QFileDialog, "getOpenFileName", staticmethod(lambda *a, **k: (str(f), "")))
    win.import_step_dialog()
    while win._job is not None:
        win.wait_idle(20_000)
    assert win.session.project_data().geometry.kind == "step"
    assert win.undo() and win.session.project_data().geometry.kind == "boxes"
    assert win.session.project_data().geometry.boxes == [(0, 0, 0, 20, 20, 200)]
    win.new_project()                                        # another project: its steps are not those of the old one
    assert not win.undo()


def test_a_probe_is_offered_only_where_the_analysis_records_it(win):
    s = win.session
    win.inspector.show_new("probe", "Static")
    assert win.inspector.form is None and "Static" not in s.project_data().analysis("Static").probes
    s.run("add_analysis", name="Shake", type="transient")
    win.inspector.show_new("probe", "Shake")
    assert win.inspector.form is not None and "quantities" in win.inspector.form.rows
    from feab.analyses import TYPES
    from feab.app.catalog import analysis_types
    assert {k: v["probes"] for k, v in analysis_types(s)["types"].items()} == {k: bool(getattr(m, "PROBES", False)) for k, m in TYPES.items()}


def test_an_unused_selection_or_material_leaves_the_results_up_to_date():
    s = Session(in_process=True)
    try:
        model(s)
        a = s.project.analysis("Static")
        key, whole = s._result_key(a), s._result_key(a, whole=True)
        assert key == whole                                  # everything is used: the key of the older files
        s.run("add_selection", name="Later", faces=[3])
        s.run("add_material", name="Copper", E=120000.0, nu=0.34)
        assert s._result_key(a) == key and s._result_key(a, whole=True) != whole
        s.run("add_selection", name="Tip", faces=[6])
        moved = s._result_key(a)
        s.run("assign_material", part="Part1", material="Copper")
        assert len({key, moved, s._result_key(a)}) == 3
    finally:
        s.close()


# ---------------------------------------------------------------------------------------------------------------- texts
@pytest.mark.parametrize("text, czech_text", [
    ("add_load: displacement on 'Top': give at least one component", "Předepsaný posuv, výběr 'Top': zadejte aspoň jednu složku"),
    ("analysis 'A' is not solved", "analýza 'A' není spočítaná"),
    ("material 'S': no S-N curve (fatigue_SD) and no Rm for an estimate", "materiál 'S': chybí křivka S-N i Rm pro její odhad"),
    ("open: a.feab.json is not a FEAB project file", "a.feab.json není projekt programu FEAB"),
    ("nobody translated this: at all", "nobody translated this: at all")])
def test_an_error_of_the_engine_is_shown_in_czech(czech, text, czech_text):
    assert i18n.problem(text) == czech_text


def test_an_error_of_the_engine_stays_as_it_is_in_english():
    assert i18n.problem(CommandError("add_load: no selection")) == "add_load: no selection"


def test_a_refused_form_names_the_field_as_its_label_does(win, czech):
    d = CommandRunnerDialog(win.session, "sine_assessment", win)
    with pytest.raises(ValueError, match="^Sonda: povinné pole$"):
        d.form.values()
    d.close()
    assert i18n.field_title("analysis") == "Analýza"


def test_every_translated_error_is_an_error_of_the_code():
    """A changed message of the engine needs its new text in feab/ui/data/cs_errors.json too."""
    found = set(raised())
    ends = "\n".join(found) + "\n"
    nouns = [re.escape(t.replace("{}", "@")).replace("@", ".+") for t in found if t.startswith("name: the {} {}")]
    lost = [k for k in i18n.error_catalog("cs") if re.sub(r"\{[a-z]+\}", "{}", k) + "\n" not in ends
            and not any(re.fullmatch(t, "name: " + k) for t in nouns)]                   # one text for several nouns
    assert not lost, lost
    for k, v in i18n.error_catalog("cs").items():
        assert set(re.findall(r"\{[a-z]+\}", v)) <= set(re.findall(r"\{[a-z]+\}", k)), k


def test_the_progress_of_a_job_is_in_czech(czech):
    assert jobs.worker_stage("solve static (10 nodes, 30 DOF)") == "výpočet (Statika): 10 uzlů, 30 stupňů volnosti"
    assert jobs.worker_stage("save the results") == "uložení výsledků"
    assert [jobs.mesh_stage(f) for f in (0.0, 0.15, 0.65, 1.0)] == ["načítání geometrie", "plochy", "objem", "uložení sítě"]


def test_the_bar_over_the_view_gives_way_to_the_side_panels(win, czech):
    """The bar once held the window at 1500 px and took the width of the side panels: a laptop at 150 % has 1280. Without room its
    buttons are icons, their names in the tool tips, and the hint ends with "..."."""
    header = win.lbl_pick.parentWidget()
    header.setParent(None)                                   # alone: the size is that of the test, not of the layout around it
    header.show()
    app.processEvents()
    buttons = header._buttons
    assert len(buttons) == 6 and all(b.toolTip() for b in buttons)
    full, least = header._width(False), header.minimumSizeHint().width()
    assert least < full - 6 * 30                              # six texts less
    looks, changes, fit = [], [], header._fit
    header._fit = lambda: (was := header._short, fit(), changes.append(header._short) if header._short != was else None)
    for width in (*range(full + 400, least, -7), *range(least, full + 400, 7)):
        header.resize(width, header.height())
        app.processEvents()
        looks.append({b.toolButtonStyle() for b in buttons})
        assert abs(header._width(False) - full) < SLACK / 2 and abs(header.minimumSizeHint().width() - least) < SLACK / 2
    icons, texts = {Qt.ToolButtonStyle.ToolButtonIconOnly}, {Qt.ToolButtonStyle.ToolButtonTextBesideIcon}
    assert looks[0] == looks[-1] == texts and icons in looks and changes[-2:] == [True, False] and len(changes) <= 3      # no flicker
    header.hide()
    win.lbl_pick.resize(40, 20)
    win.lbl_pick.grab()
    assert win.lbl_pick.toolTip() == win.lbl_pick.text() and win.lbl_pick.minimumSizeHint().width() == 0


def test_the_names_of_the_tree_keep_their_width_in_a_narrow_panel(win):
    win.session.run("add_analysis", name="A long name of an analysis", type="arc_length")
    win.refresh_all()
    view = win.tree.view
    for width in (230, 300, 420):
        win.tree.resize(width, 400)
        view.resize(width, 380)
        win.tree._fit_columns()
        assert view.columnWidth(0) >= view.columnWidth(1), width


def test_the_steps_of_a_nonlinear_analysis_are_named_in_czech(czech):
    from feab.ui.result_names import case_text
    assert case_text("Step 2: Tip force x0.5") == i18n.tr("Step {n}: {name} x{factor}", n="2", name="Tip force", factor="0.5") != "Step 2: Tip force x0.5"


def _choose(combo, start: str) -> None:
    i = next(i for i in range(combo.count()) if combo.itemText(i).startswith(start))
    combo.setCurrentIndex(i)
    combo.activated.emit(i)


def test_a_quality_fills_the_mesh_form_and_own_values_are_told_apart(win, czech):
    from feab.ui.mesh_quality import MeshQuality
    win.inspector.show_item("mesh", "default")
    bar, form = win.inspector.form.findChild(MeshQuality), win.inspector.form
    assert bar.combo.currentText() == "vlastní hodnoty" and bar.combo.itemText(3).startswith("Jemná: ")
    _choose(bar.combo, "Jemná")
    fine = win.session.run("mesh_presets")["fine"]
    assert {k: form.quiet_values()[k] for k in ("size", "min_size", "curvature_elements")} == {k: v for k, v in fine.items() if k != "elements"}
    assert bar.combo.currentText() == f"Jemná: {fine['size']:g} mm" and "prvků" in bar.info.text() and not bar.info.isHidden()
    win.inspector.btn_apply.click()
    assert win.session.project_data().mesh.size == fine["size"]
    bar, form = win.inspector.form.findChild(MeshQuality), win.inspector.form
    assert bar.combo.currentData() == "fine"                                                         # the page opened again knows it
    form.set_values({"size": 7.77})
    assert bar.combo.currentText() == "vlastní hodnoty" and bar.info.isHidden()
    form.set_values({"element": "hex20", "min_size": 0.0, "curvature_elements": 0})
    _choose(bar.combo, "Hrubá")
    v = form.quiet_values()
    assert v["size"] == win.session.run("mesh_presets")["coarse"]["size"] and not v["min_size"] and not v["curvature_elements"]
    assert bar.combo.currentData() == "coarse" and bar.info.isHidden()                               # the number is that of tetrahedra


def _idle(win):
    while win._job is not None:
        win.wait_idle(60_000)


def test_boxes_are_drawn_before_the_first_mesh(win):
    win.session.run("new_project")
    win.session.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 30, 20, 10], [30, 0, 0, 10, 20, 10]])
    win.show_start()
    win.refresh_all(reset_view=True, forget=True, fresh=True)
    assert win._surf_src is None                                                # nobody sees them behind the start page
    win.set_phase("model")
    assert win._job is None and win._surf_src[0] == "preview" and len(set(win._surf["face_id"])) == 10       # the common face is inside


def test_an_import_sets_an_element_size_that_fits_unless_one_was_set(win, monkeypatch):
    f = ROOT / "examples" / "benchmarks" / "nafems_le11.step"                  # about 1 m: 5 mm would be millions of elements
    monkeypatch.setattr(QFileDialog, "getOpenFileName", staticmethod(lambda *a, **k: (str(f), "")))
    size = lambda: win.session.project_data().mesh.size
    win.session.run("new_project")
    win.refresh_all(forget=True, fresh=True)
    win.import_step_dialog()
    _idle(win)
    assert size() == win.session.run("mesh_presets")["medium"]["size"] > 20
    win.undo()                                                                 # one step takes the import back with it
    assert size() == 5.0 and not win.session.project_data().geometry.path
    win.session.run("set_mesh", size=33.0)
    win.refresh_all()
    win.import_step_dialog()
    _idle(win)
    assert size() == 33.0


def test_the_quality_of_the_import_is_on_the_geometry_page_and_is_remembered(win, monkeypatch):
    f = ROOT / "examples" / "benchmarks" / "nafems_le11.step"
    monkeypatch.setattr(QFileDialog, "getOpenFileName", staticmethod(lambda *a, **k: (str(f), "")))
    win.import_step_dialog()
    _idle(win)
    form = win.inspector.form
    assert form.layout_key == "geometry" and form.quiet_values()["display_quality"] == "medium"
    medium, old = len(win._surf["triangles"]), win._surf
    form.set_values({"display_quality": "very_fine"})
    win.inspector.btn_apply.click()
    assert win._surf is old                                    # the old picture stays until the new one is there
    _idle(win)
    assert len(win._surf["triangles"]) > 2 * medium
    win.import_step_dialog()                                   # the next import comes in the same quality
    _idle(win)
    assert win.session.project_data().geometry.display_quality == "very_fine"
