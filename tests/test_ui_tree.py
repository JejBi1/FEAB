"""The model tree widget (Qt offscreen): structure, states, signals, and the delete / rename / duplicate actions through the session."""
import os

import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QHeaderView

from feab.app import Session
from feab.ui.tree import ModelTree, STATE_TEXT

app = QApplication.instance() or QApplication([])


def model() -> Session:
    s = Session(in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 20, 20, 100]])
    s.run("add_material", name="Steel", E=210000.0)
    s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": [0, 0, 1]})
    s.run("add_selection", name="Tip", plane={"point": [0, 0, 100], "normal": [0, 0, 1]})
    s.run("add_analysis", name="Static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Root")
    s.run("add_load", analysis="Static", case="Down", kind="force", selection="Tip", F=[0, -100, 0])
    s.run("add_load", analysis="Static", case="Side", kind="force", selection="Tip", F=[100, 0, 0])
    s.run("add_load", analysis="Static", case="Side", kind="pressure", selection="Tip", value=0.5)
    s.run("add_connection", analysis="Static", kind="contact", slave="Root", master="Tip", name="Seat")
    return s


def make(s: Session | None = None, **kw) -> ModelTree:
    t = ModelTree(s or model(), **kw)
    t.ask_yes = lambda title, text: True
    t.report = lambda msg: None
    t.refresh()
    return t


class Fake:
    case_names = ["Down", "Side"]

    def summary(self):
        return {}


def test_the_tree_shows_every_kind_with_kind_and_state_columns():
    s = model()
    s.run("add_analysis", name="Harm", type="harmonic")
    s.run("add_probe", analysis="Harm", name="P1", point=[1, 1, 1])
    s.run("add_mesh", name="fine", size=3.0)
    t = make(s)
    assert t.view.headerItem().text(0) == "Name" and [t.view.headerItem().text(i) for i in range(3)] == ["Name", "Kind", "State"]
    assert t.item_texts("geometry", "")[:2] == ["Geometry", "Boxes"]
    assert t.item_texts("material", "Steel")[:2] == ["Steel", "E 210000"]
    assert t.item_texts("selection", "Tip")[1] == "rule"
    assert t.item_texts("mesh", "default")[2] == "not meshed" and t.item_texts("mesh", "fine")[0] == "fine"
    assert t.item_texts("analysis", "Static") == ["Static", "Statics", "stale"]
    assert t.item_texts("support", ("Static", 0)) == ["Fixed support → Root", "support", "ok"]
    assert t.item_texts("case", ("Static", "Side"))[:2] == ["Side", "2 load(s)"]
    assert t.item_texts("load", ("Static", "Side", 1)) == ["Pressure → Tip", "load", "ok"]
    assert t.item_texts("connection", ("Static", 0))[0] == "Contact pair (nonlinear analyses) → Root"
    assert t.item_texts("probe", ("Harm", 0))[0] == "Probe → P1"
    assert t.item_texts("materials", "")[1] == "1" and t.item_texts("analyses", "")[1] == "2"
    assert t.item_texts("supports", "Static")[1] == "1" and t.item_texts("loads", "Static")[1] == "2"
    assert t.item_texts("material", "Nope") is None


def test_states_stale_solved_error_and_the_results_node():
    s = model()
    t = make(s)
    a = s.project.analysis("Static")
    assert t.item_texts("analysis", "Static")[2] == "stale"
    s._results["Static"] = (s._result_key(a), Fake())
    t.refresh()
    assert t.item_texts("analysis", "Static")[2] == "solved"
    assert [t.item_texts("result", ("Static", c))[0] for c in ("Down", "Side")] == ["Down", "Side"]
    assert t.item_texts("results", "Static")[1] == "2"
    s.run("update_feature", analysis="Static", domain="load", in_case="Down", index=0, F=[0, -1, 0])
    t.refresh()
    assert t.item_texts("analysis", "Static")[2] == "stale" and t.item_texts("result", ("Static", "Down")) is None
    s._failed["Static"] = (s._result_key(a), "singular matrix")
    t.refresh()
    st = t.item_texts("analysis", "Static")
    assert st[2] == "error" and "singular matrix" in t.view.topLevelItem(0).treeWidget().findItems("Static", Qt.MatchFlag.MatchRecursive)[0].toolTip(0)
    assert set(STATE_TEXT.values()) == {"solved", "stale", "error", "incomplete"}


def test_a_feature_with_an_unknown_selection_is_marked_as_error():
    s = model()
    s.project.selections = [x for x in s.project.selections if x.name != "Tip"]          # a project file can hold this
    t = make(s)
    assert t.item_texts("load", ("Static", "Down", 0))[2] == "error"
    it = t.view.findItems("Force → Tip", Qt.MatchFlag.MatchRecursive)[0]
    assert "unknown selection 'Tip'" in it.toolTip(0) and "Name in commands: force" in it.toolTip(0)
    assert t.item_texts("support", ("Static", 0))[2] == "ok"


def test_columns_elide_instead_of_cutting_and_the_state_stays_visible():
    s = model()
    s.run("add_selection", name="A_very_long_selection_name_that_does_not_fit_in_the_panel_at_all", faces=[1])
    t = make(s)
    t.resize(310, 500)
    t.show()
    app.processEvents()
    hdr = t.view.header()
    assert t.view.textElideMode() == Qt.TextElideMode.ElideMiddle and not t.view.wordWrap()
    assert hdr.sectionResizeMode(0) == QHeaderView.ResizeMode.Stretch and hdr.sectionResizeMode(2) == QHeaderView.ResizeMode.ResizeToContents
    assert sum(hdr.sectionSize(i) for i in range(3)) <= t.view.viewport().width() + 2
    assert hdr.sectionSize(2) >= 40
    it = t.view.findItems("A_very_long_selection_name_that_does_not_fit_in_the_panel_at_all", Qt.MatchFlag.MatchRecursive)[0]
    assert "A_very_long" in it.toolTip(0) and it.text(0).startswith("A_very_long")                  # the full text is kept
    t.hide()


def test_signals_activate_edit_add():
    t = make()
    got = {"act": [], "edit": [], "add": []}
    t.activated.connect(lambda k, key: got["act"].append((k, key)))
    t.editRequested.connect(lambda k, key: got["edit"].append((k, key)))
    t.addRequested.connect(lambda k, key: got["add"].append((k, key)))
    it = t.view.findItems("Tip", Qt.MatchFlag.MatchRecursive)[0]
    t.view.setCurrentItem(it)
    assert got["act"][-1] == ("selection", "Tip")
    t.view.itemDoubleClicked.emit(it, 0)
    assert got["edit"] == [("selection", "Tip")]
    grp = t.view.findItems("Analyses", Qt.MatchFlag.MatchRecursive)[0]
    t.view.itemDoubleClicked.emit(grp, 0)
    assert len(got["edit"]) == 1                                                  # a group has no form
    t.view.setCurrentItem(t.view.findItems("Fixed support → Root", Qt.MatchFlag.MatchRecursive)[0])
    t.view.keyPressed.emit(Qt.Key.Key_Return)
    assert got["edit"][-1] == ("support", ("Static", 0))
    # the menu of a group offers "Add ..."; the menu of an item Edit / Rename / Duplicate / Delete
    def menu(kind, key):
        return [x.text() for x in t.build_menu(kind, key).actions()]
    assert menu("materials", "") == ["Add material..."]
    assert menu("material", "Steel") == ["Edit...", "Rename...", "Duplicate", "Delete"]
    assert menu("mesh", "default") == ["Edit...", "Duplicate"]                    # the default mesh can be neither renamed nor deleted
    assert menu("loads", "Static") == ["Add load..."] and menu("geometry", "") == [] and menu("result", ("Static", "Down")) == []
    assert menu("link", ("Static", "basis")) == ["Delete"] and menu("part", "P") == ["Edit...", "Hide", "Ignore (do not mesh or solve)"]
    act = t.build_menu("selection", "Tip").actions()[0]
    act.trigger()
    assert got["edit"][-1] == ("selection", "Tip")


def test_delete_asks_and_forces_when_the_item_is_used():
    s = model()
    t = make(s)
    asked = []
    t.ask_yes = lambda title, text: asked.append(text) or True
    done = []
    t.modified.connect(lambda a, k, key: done.append((a, k, key)))
    assert t.delete_item("load", ("Static", "Side", 1)) and [f.KIND for f in s.project.analysis("Static").cases[1].loads] == ["force"]
    assert t.delete_item("connection", ("Static", 0), confirm=False) and not s.project.analysis("Static").connections
    assert len(asked) == 1 and 'Delete the "Pressure" of the case \'Side\'?' in asked[0]
    asked.clear()
    assert t.delete_item("selection", "Tip")                                     # used: the tree asks twice, then forces
    assert len(asked) == 2 and "Delete the selection 'Tip'?" in asked[0] and "load force" in asked[1] and "anyway" in asked[1]
    assert [x.name for x in s.project.selections] == ["Root"] and t.item_texts("selection", "Tip") is None
    assert not any(c.loads for c in s.project.analysis("Static").cases)         # the loads on Tip went with it
    assert done[-1] == ("delete", "selection", "Tip")
    asked.clear()
    t.ask_yes = lambda title, text: asked.append(text) or ("anyway" not in text)       # the user refuses the force
    assert not t.delete_item("selection", "Root") and [x.name for x in s.project.selections] == ["Root"]
    t.ask_yes = lambda title, text: True
    assert t.delete_item("support", ("Static", 0)) and not s.project.analysis("Static").supports
    assert t.delete_item("case", ("Static", "Side")) and [c.name for c in s.project.analysis("Static").cases] == ["Down"]
    assert t.delete_item("analysis", "Static") and not s.project.analyses
    errors = []
    t.error.connect(errors.append)
    assert not t.delete_item("mesh", "default") and not errors                    # not offered at all
    s.run("add_mesh", name="fine", size=3.0)
    s.run("add_analysis", name="B")
    s.run("set_analysis_mesh", analysis="B", mesh="fine")
    t.refresh()
    assert not t.delete_item("mesh", "fine") and "used by the analyses B" in errors[-1]


def test_rename_and_duplicate_through_the_commands():
    s = model()
    t = make(s)
    t.ask_text = lambda title, label, text: "Top" if "Tip" in label else "Gravity"
    assert t.rename_item("selection", "Tip")
    assert {ld.selection for c in s.project.analysis("Static").cases for ld in c.loads} == {"Top"}
    assert t.item_texts("selection", "Top") and t.item_texts("selection", "Tip") is None
    assert t.item_texts("load", ("Static", "Down", 0))[0] == "Force → Top"
    assert t.rename_item("case", ("Static", "Down"))
    assert [c.name for c in s.project.analysis("Static").cases] == ["Gravity", "Side"]
    assert t.rename_item("connection", ("Static", 0), new_name="Bearing seat") and s.project.analysis("Static").connections[0].name == "Bearing seat"
    errors = []
    t.error.connect(errors.append)
    assert not t.rename_item("selection", "Root", new_name="Top") and "is used" in errors[-1]
    assert not t.rename_item("selection", "Root", new_name="Root")
    assert not t.rename_item("mesh", "default", new_name="x") and not t.rename_item("part", "P")
    assert t.duplicate_item("analysis", "Static") == "Static copy" and [a.name for a in s.project.analyses] == ["Static", "Static copy"]
    assert t.current() == ("analysis", "Static copy")
    assert t.duplicate_item("material", "Steel") == "Steel copy" and s.project.material("Steel copy").E == 210000.0
    assert t.duplicate_item("selection", "Root") == "Root copy" and s.project.selection("Root copy").plane is not None
    assert t.duplicate_item("mesh", "default") == "default copy" and "default copy" in s.project.meshes
    assert t.duplicate_item("material", "Steel") == "Steel copy 2"
    assert t.duplicate_item("support", ("Static", 0)) is None


def test_without_act_directly_the_tree_only_asks_the_owner():
    s = model()
    t = make(s, act_directly=False)
    req = []
    for sig in ("deleteRequested", "renameRequested", "duplicateRequested"):
        getattr(t, sig).connect(lambda k, key, sig=sig: req.append((sig, k, key)))
    assert not t.delete_item("selection", "Tip") and not t.rename_item("material", "Steel") and t.duplicate_item("analysis", "Static") is None
    assert req == [("deleteRequested", "selection", "Tip"), ("renameRequested", "material", "Steel"),
                   ("duplicateRequested", "analysis", "Static")]
    assert [x.name for x in s.project.selections] == ["Root", "Tip"]


def test_refresh_keeps_the_current_item_and_what_the_user_closed():
    s = model()
    t = make(s)
    assert t.select("load", ("Static", "Side", 0)) and t.current() == ("load", ("Static", "Side", 0))
    case = t.view.findItems("Side", Qt.MatchFlag.MatchRecursive)[0]
    case.setExpanded(False)
    s.run("add_selection", name="Extra", faces=[1])
    t.refresh()
    assert t.current() == ("load", ("Static", "Side", 0))
    assert not t.view.findItems("Side", Qt.MatchFlag.MatchRecursive)[0].isExpanded()
    assert t.view.findItems("Extra", Qt.MatchFlag.MatchRecursive)
    assert t.view.findItems("Materials", Qt.MatchFlag.MatchRecursive)[0].isExpanded()


# ------------------------------------------------------------------------------------------------ the inspector

def inspector(s: Session | None = None):
    from feab.ui.inspector import Inspector
    insp = Inspector(s or model())
    return insp


def test_inspector_edits_a_load_through_update_feature():
    s = model()
    insp = inspector(s)
    got = []
    insp.modified.connect(lambda a, k, key: got.append((a, k, key)))
    insp.show_item("load", ("Static", "Down", 0))
    assert insp.lbl_title.text() == "Force (load)" and "Name in commands: force" in insp.lbl_title.toolTip() and insp.btn_apply.isEnabled()
    assert insp.form.values()["selection"] == "Tip" and insp.form.values()["F"] == [0.0, -100.0, 0.0]
    insp.form.field_editor("F").spins[1].setValue(-250.0)
    insp.form.field_editor("selection").combo.setCurrentText("Root")
    assert insp.apply()
    f = s.project.analysis("Static").cases[0].loads[0]
    assert f.F == (0.0, -250.0, 0.0) and f.selection == "Root"
    assert got == [("update", "load", ("Static", "Down", 0))] and "Applied" in insp.lbl_message.text()
    # a value the model refuses leaves the project alone, the message stays under the form
    insp.form.field_editor("F").spins[0].setValue(1e300)
    insp.form.validator = lambda v: (_ for _ in ()).throw(ValueError("refused by the test"))
    assert not insp.apply() and "Fix the marked fields" in insp.lbl_message.text()
    assert s.project.analysis("Static").cases[0].loads[0].F == (0.0, -250.0, 0.0)
    insp.revert()
    assert insp.form.values()["F"] == [0.0, -250.0, 0.0]


def test_inspector_clears_an_optional_field_and_reports_the_command_error():
    s = model()
    s.run("add_analysis", name="Harm", type="harmonic")
    s.run("add_probe", analysis="Harm", name="P1", point=[1, 1, 1])
    insp = inspector(s)
    insp.show_item("probe", ("Harm", 0))
    insp.form.field_editor("point").switch.setChecked(False)               # clear the point: the probe has no place now
    insp.form.field_editor("selection").combo.setCurrentText("Tip")
    assert insp.apply()
    pr = s.project.analysis("Harm").probes[0]
    assert pr.point is None and pr.selection == "Tip"
    insp.form.field_editor("selection").combo.setCurrentText("")
    assert not insp.apply()                                                # point and selection both empty: refused by the schema
    assert s.project.analysis("Harm").probes[0].selection == "Tip"


def test_inspector_adds_items_and_then_shows_them_for_editing():
    s = model()
    insp = inspector(s)
    got = []
    insp.modified.connect(lambda a, k, key: got.append((a, k, key)))
    insp.show_new("selection", initial={"faces": [3, 4, 5]})
    assert insp.form.field_editor("faces").edit.text() == "3-5"
    assert not insp.btn_apply.isEnabled()                                  # the name is required
    insp.form.field_editor("name").edit.setText("Hole")
    assert insp.apply() and s.project.selection("Hole").faces == [3, 4, 5] and got[-1] == ("add", "selection", "Hole")
    assert insp.current == ("selection", "Hole") and not insp.adding and not insp.form.field_editor("name").isEnabled()
    # what is picked right after that is for the next selection; opened from the tree the selection takes the picks
    assert not insp.set_picked(faces=[9, 7]) and insp.form.values()["faces"] == [3, 4, 5] and not insp.unapplied()
    insp.show_item("selection", "Hole")
    insp.picked = lambda: {"faces": [9, 7], "edges": [], "points": []}
    assert insp.set_picked(faces=[9, 7]) and insp.form.values()["faces"] == [7, 9]
    # "selection from the picked faces": the picks belong to the new one, the open one has nothing to apply
    insp.show_new("selection", initial={"faces": [7, 9]})
    assert not insp._drafts and s.project.selection("Hole").faces == [3, 4, 5]
    insp.show_item("selection", "Hole")
    assert insp.form.values()["faces"] == [3, 4, 5] and insp.set_picked(faces=[9, 7])
    insp.form.field_editor("faces").edit.setText("1-2")                    # typed by hand: a change of this selection
    insp.show_new("selection", initial={"faces": [7, 9]})
    assert len(insp._drafts) == 1
    insp._drafts.clear()
    # a new support: the kind picker, the selection combo starts empty
    insp.show_new("support", "Static")
    assert insp.cmb_kind.currentData() == "fixed" and not insp.row_kind.isHidden()
    ed = insp.form.field_editor("selection")
    assert ed.combo.currentText() == "" and not insp.btn_apply.isEnabled()
    ed.combo.setCurrentText("Hole")
    assert insp.btn_apply.isEnabled() and insp.apply()
    assert [f.selection for f in s.project.analysis("Static").supports] == ["Root", "Hole"] and got[-1] == ("add", "support", ("Static", 1))
    assert insp.current == ("support", ("Static", 1)) and insp.row_kind.isHidden()
    # a new load: the load case is a combo of the existing cases that also takes a new one
    insp.show_new("load", "Static")
    insp.cmb_kind.setCurrentIndex(insp.cmb_kind.findData("pressure"))
    insp.form.field_editor("case").combo.setCurrentText("Wind")
    insp.form.field_editor("selection").combo.setCurrentText("Tip")
    insp.form.field_editor("value").spin.setValue(0.2)
    assert insp.apply() and got[-1] == ("add", "load", ("Static", "Wind", 0))
    assert s.project.analysis("Static").cases[-1].loads[0].value == 0.2
    insp.show_new("analysis")
    insp.form.field_editor("name").edit.setText("Modes")
    insp.form.field_editor("type").combo.setCurrentIndex(insp.form.field_editor("type").combo.findData("modal"))
    assert insp.apply() and s.project.analysis("Modes").type == "modal" and insp.current == ("analysis", "Modes")


def test_inspector_pages_of_the_model_items():
    s = model()
    insp = inspector(s)
    insp.show_item("material", "Steel")
    assert insp.editor is not None and not insp.form.field_editor("name").isEnabled()
    insp.editor.apply_library("6082-T6")
    assert insp.apply() and s.project.material("Steel").E == 70000.0 and s.project.material("Steel").Re == 250.0
    insp.show_item("mesh", "default")
    insp.form.field_editor("size").spin.setValue(7.5)
    assert insp.apply() and s.project.mesh.size == 7.5
    insp.show_new("mesh")
    insp.form.field_editor("name").edit.setText("fine")
    insp.form.field_editor("size").spin.setValue(2.0)
    assert insp.apply() and s.project.meshes["fine"].size == 2.0
    insp.show_item("analysis", "Static")
    assert "mesh" in insp.form.rows and insp.form.field_editor("mesh").combo.currentData() == "default"
    insp.form.field_editor("mesh").combo.setCurrentIndex(insp.form.field_editor("mesh").combo.findData("fine"))
    assert insp.apply() and s.project.analysis("Static").mesh == "fine"
    insp.show_item("analysis", "Nope")
    assert "unknown analysis" in insp.lbl_title.text() + insp.lbl_info.text()
    insp.show_item("analyses", "")
    assert "Add analysis..." in insp.lbl_info.text() and not insp.btn_apply.isVisible()
    insp.show_item("case", ("Static", "Side"))
    assert "2 load(s): Force, Pressure" in insp.lbl_info.text()
    insp.show_item("geometry", "")
    assert insp.form.field_editor("boxes").table.rowCount() == 1


def test_inspector_wired_to_the_tree():
    s = model()
    t = make(s)
    insp = inspector(s)
    t.editRequested.connect(insp.show_item)
    t.addRequested.connect(insp.show_new)
    insp.modified.connect(lambda *_: t.refresh())
    t.editRequested.emit("selection", "Tip")
    assert insp.lbl_title.text() == "Selection Tip"
    t.addRequested.emit("material", "")
    insp.editor.apply_library("PA6")
    assert insp.apply() and t.item_texts("material", "PA6")[1] == "E 3000"


def test_coordinate_systems_are_listed_renamed_and_deleted_with_their_users():
    s = model()
    s.run("add_coordinate_system", name="Axis", kind="cylindrical", origin=[10, 10, 0])
    s.run("add_material", name="Wood", E=12000.0, model="orthotropic", E2=800.0, E3=500.0, G12=700.0, G13=600.0, G23=80.0,
          nu13=0.3, nu23=0.4)
    s.run("add_coordinate_system", name="Grain", x=[0, 1, 0])
    s.run("add_material", name="Wood", E=12000.0, model="orthotropic", E2=800.0, E3=500.0, G12=700.0, G13=600.0, G23=80.0,
          nu13=0.3, nu23=0.4, orientation="Grain")
    t = make(s)
    assert t.item_texts("csys", "Axis")[:2] == ["Axis", "Cylindrical"] and t.item_texts("coordinate_systems", "")[1] == "2"
    assert t.rename_item("csys", "Grain", "Fibre") and s.project_data().material("Wood").orientation == "Fibre"
    assert t.delete_item("csys", "Fibre")                    # asked twice (answered yes): removed, the material back to global axes
    assert s.project_data().material("Wood").orientation == "" and t.item_texts("csys", "Fibre") is None


def test_the_tree_and_the_inspector_speak_czech(monkeypatch):
    from feab.ui import i18n
    monkeypatch.setattr(i18n, "_lang", "cs")
    s = model()
    t = make(s)
    assert t.item_texts("support", ("Static", 0)) == ["Vetknutí → Root", "podpora", "ok"]
    assert t.item_texts("analysis", "Static") == ["Static", "Statika", "neaktuální"]
    assert t.item_texts("mesh", "default")[1].startswith("velikost ")
    assert [x.text() for x in t.build_menu("supports", "Static").actions()] == ["Přidat podporu..."]
    insp = inspector(s)
    insp.show_item("load", ("Static", "Down", 0))
    assert insp.lbl_title.text() == "Síla (zatížení)" and "Celková síla" in insp.lbl_title.toolTip()
    insp.show_new("support", "Static")
    assert insp.lbl_title.text() == "Nová podpora (Static)" and insp.cmb_kind.currentText() == "Vetknutí"
    assert "posuvy vybraných ploch" in insp.cmb_kind.itemData(0, Qt.ItemDataRole.ToolTipRole)
    raw = [it.text(c) for it in t._items() for c in range(3) if "_" in it.text(c) or " -> " in it.text(c)]
    assert not raw
