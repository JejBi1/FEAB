"""What the forms of the window must not change behind the back of the user: the order of a list, a name that is gone, the
settings of the copied mesh; and that a cleared field is really cleared."""
from __future__ import annotations

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6.QtWidgets")

from PySide6.QtWidgets import QApplication, QComboBox, QTableWidget

from feab.app import Session
from feab.model import DEFAULT_MESH, dump
from feab.ui import i18n
from feab.ui.field_editors import IntListEditor
from feab.ui.inspector import Inspector

APP = QApplication.instance() or QApplication([])


@pytest.fixture
def sess(tmp_path):
    s = Session(workdir=tmp_path / "work", in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 40, 20, 10]])
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=7.85e-9, k=50.0, cp=4.6e8)
    s.run("add_selection", name="inner", plane={"point": [0, 0, 0], "normal": [0, 0, 1]})
    s.run("add_selection", name="outer", plane={"point": [0, 0, 10], "normal": [0, 0, 1]})
    yield s
    s.close()


def test_a_change_of_another_field_keeps_the_order_of_a_list(sess):
    """The emissivities of a cavity belong to its selections by order: the saved order is not that of the project."""
    sess.run("add_analysis", name="H", type="heat")
    sess.run("add_support", analysis="H", kind="cavity_radiation", selections=["outer", "inner"], emissivity=[0.9, 0.1])
    ins = Inspector(sess)
    ins.show_item("support", ("H", 0))
    assert not ins.is_dirty()
    ins.form.set_values({"patch_size": 3.0})
    assert ins.apply()
    now = dump(sess.project_data().analysis("H").supports[0])
    assert now["selections"] == ["outer", "inner"] and now["emissivity"] == [0.9, 0.1] and now["patch_size"] == 3.0


def test_an_edited_selection_stays_at_its_place(sess):
    sess.run("add_selection", name="inner", plane={"point": [0, 0, 0], "normal": [0, 0, 1], "tol": 0.01})
    assert [x.name for x in sess.project_data().selections] == ["inner", "outer"]


def test_a_cleared_setting_is_taken_away(sess):
    sess.run("add_analysis", name="X", type="explicit_dynamics")
    sess.run("set_settings", analysis="X", end_time=1.0, dt=1e-7)
    ins = Inspector(sess)
    ins.show_item("analysis", "X")
    ins.form.set_values({"dt": None})
    assert ins.apply() and not ins.is_dirty()
    left = sess.project_data().analysis("X").settings
    assert "dt" not in left and left["end_time"] == 1.0


def test_a_new_mesh_is_a_copy_of_the_chosen_one(sess):
    sess.run("set_mesh", size=2.5, curvature_elements=12)
    sess.run("add_mesh", name="fine", size=1.25)
    ins = Inspector(sess)
    ins.show_new("mesh")
    assert ins.form.values()["size"] == 2.5 and ins.form.values()["curvature_elements"] == 12
    ins.form.set_values({"copy_from": "fine"})
    assert ins.form.values()["size"] == 1.25
    assert ins.apply() and sess.project_data().mesh_settings(ins.current[1]).size == 1.25


def test_a_cell_with_a_name_that_is_gone_keeps_it(sess):
    """Only opening the list of a cell must not choose the first name there is."""
    sess.run("set_mesh", size=5.0, face_sizes=[{"selection": "Gone", "size": 2.0}])
    ins = Inspector(sess)
    ins.resize(500, 800)
    ins.show()
    ins.show_item("mesh", DEFAULT_MESH)
    ed = ins.form.rows["face_sizes"].editor
    t = ed.findChild(QTableWidget)
    t.setCurrentCell(0, 0)
    t.editItem(t.item(0, 0))
    APP.processEvents()
    assert t.findChild(QComboBox).currentText() == "Gone"
    t.setCurrentCell(0, 1)
    APP.processEvents()
    assert ed.get()[0]["selection"] == "Gone"
    ins.close()


def test_a_range_written_from_its_end():
    e = IntListEditor({"type": "array", "items": {"type": "integer"}})
    e.edit.setText("3, 12-8")
    assert e.get() == [3, 8, 9, 10, 11, 12]


def test_an_error_with_a_number_or_a_code_is_in_czech(monkeypatch):
    """A place {number} or {code} of a template takes only a number or a code: a sentence is not cut in its middle."""
    monkeypatch.setattr(i18n, "_lang", "cs")
    assert i18n.problem("calculate: shape i: give h, b, tw, tf").endswith("zadejte h, b, tw, tf")
    assert i18n.problem("the factorization failed (singular matrix): is the body held against every rigid motion?") \
        .startswith("rozklad matice selhal")
    assert i18n.problem("a quite unknown sentence (7) of another program") == "a quite unknown sentence (7) of another program"


def test_the_missing_dimensions_of_a_section_are_named(sess):
    with pytest.raises(Exception, match="shape i: give b, tw, tf$"):
        sess.run("calculate", kind="section", shape="i", dims={"h": 100.0})
