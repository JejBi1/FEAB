"""Findings of the review of 2026-12-21 in the window (revize/REVIZE_FEAB_2026-12-21_2.md): nothing of the user is lost
without a question."""
from __future__ import annotations

import os
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
from PySide6.QtCore import QEventLoop, QTimer  # noqa: E402
from PySide6.QtWidgets import QApplication, QFileDialog, QMessageBox  # noqa: E402

from feab.app import Session  # noqa: E402
from feab.model import dump  # noqa: E402
from feab.ui.editors import FrameEditorDialog  # noqa: E402
from feab.ui.jobs import Job  # noqa: E402
from feab.ui.movie import write_animation  # noqa: E402
from tests.test_ui_window import messages, qapp, quick  # noqa: E402, F401

APP = QApplication.instance() or QApplication([])
B = QMessageBox.StandardButton


def test_save_as_without_the_suffix_asks_before_it_writes_over(quick, tmp_path, monkeypatch):  # noqa: F811
    """D4: the dialog asked about the typed name `other`, the file written is other.feab.json."""
    f = tmp_path / "other.feab.json"
    f.write_text("ANOTHER PROJECT")
    asked = []
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: asked.append(a[2]) or B.No))
    monkeypatch.setattr(QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: (str(tmp_path / "other"), "")))
    assert not quick.save_as_dialog()
    assert len(asked) == 1 and "other.feab.json" in asked[0] and f.read_text() == "ANOTHER PROJECT"


def test_a_job_that_ends_during_the_question_does_not_skip_the_next_one(quick, monkeypatch):  # noqa: F811
    """D2: the window closed without the question about unsaved changes."""
    w = quick
    w.session.run("set_mesh", size=9.0)
    w.refresh_all()
    assert w.is_modified()
    asked = []

    def question(_parent, _title, text, *a, **k):
        asked.append(text)
        if len(asked) == 1:                                                # "a job is running": answered after it has ended
            loop = QEventLoop()
            QTimer.singleShot(1500, loop.quit)
            loop.exec()
            return B.Yes
        return B.Cancel
    monkeypatch.setattr(QMessageBox, "question", staticmethod(question))
    w._start_job(Job(w.session, "tool", "short job", lambda: time.sleep(0.5), parent=w), lambda r: None)
    assert not w.close()
    assert len(asked) == 2 and "Save the changes" in asked[1]
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: B.Discard))


def test_a_project_that_does_not_open_leaves_the_open_one_as_it_was(quick, tmp_path):  # noqa: F811
    """D7: the undo history and the changes that were not applied stay."""
    w = quick
    w.session.run("set_mesh", size=9.0)
    w.refresh_all()
    undo = len(w._undo_stack)
    w.inspector.show_item("material", w.session.project.materials[0].name)
    w.inspector.form.set_values({"nu": 0.123})
    bad = tmp_path / "bad.feab.json"
    bad.write_text("{x")
    assert undo and not w.open_project(bad)
    assert len(w._undo_stack) == undo and w.inspector.is_dirty() and w.session.project.mesh.size == 9.0


def test_changes_of_other_items_survive_a_delete_and_a_rename(quick):  # noqa: F811
    """D6: the draft of a support follows its item when another support goes and when the analysis gets a new name."""
    w, s = quick, quick.session
    s.run("add_selection", name="Tmp", plane={"point": [0, 0, 0], "normal": [0, 0, 1]})
    s.project.analysis("Static").supports.clear()
    for sel, k in (("Tmp", "uz"), ("Root", "ux"), ("Tip", "uy")):
        s.run("add_support", analysis="Static", kind="displacement", selection=sel, **{k: 0.0})
    w.refresh_all()
    w.tree.ask_yes = lambda title, text: True
    i = w.inspector
    i.show_item("support", ("Static", 1))                                  # of Root
    i.form.set_values({"ux": 0.5})
    i.show_item("selection", "Tmp")
    assert len(i.unapplied()) == 1
    assert w.tree.delete_item("selection", "Tmp")                          # takes the support 0 with it: Root is now 0
    assert i.current is None and len(i.unapplied()) == 1
    assert w.tree.rename_item("analysis", "Static", new_name="Beam")
    i.show_item("support", ("Beam", 0))
    assert i.form.quiet_values()["ux"] == 0.5 and i.apply()
    a = s.project.analysis("Beam").supports
    assert [(x.selection, x.ux, x.uy) for x in a] == [("Root", 0.5, None), ("Tip", None, 0.0)]


def test_deleting_the_open_item_drops_its_own_changes(quick):  # noqa: F811
    w, s = quick, quick.session
    s.run("add_selection", name="Tmp", plane={"point": [0, 0, 0], "normal": [0, 0, 1]})
    w.refresh_all()
    w.tree.ask_yes = lambda title, text: True
    w.inspector.show_item("selection", "Tmp")
    w.inspector.form.set_values({"name": "Other"})
    assert w.inspector.is_dirty() and w.tree.delete_item("selection", "Tmp")
    assert w.inspector.current is None and w.inspector.unapplied() == []


def test_a_renamed_member_keeps_its_other_settings():
    """D5: roll, releases, segments and the given properties of a section follow the renamed row, not the name."""
    s = Session()
    s.run("add_material", name="Steel", E=210000.0, nu=0.3)
    s.run("set_frame", nodes=[{"name": "A", "xyz": [0, 0, 0]}, {"name": "B", "xyz": [1000.0, 0, 0]}],
          sections=[{"name": "S", "material": "Steel", "profile": "IPE 120", "override": {"A": 1400.25}}],
          members=[{"name": "M", "start": "A", "end": "B", "section": "S", "roll": 15.0, "release_end": ["My"], "segments": 7}])
    want = dump(s.project_data().frame)
    fd = FrameEditorDialog(s)
    fd.tbl_mem.item(0, 0).setText("Girder")
    fd.tbl_mem.item(0, 3).setText("Profile")
    fd.tbl_sec.item(0, 0).setText("Profile")
    fd._add_mem("M", "A", "B", "Profile", "beam")                          # a new member with the old name starts empty
    assert fd.apply()
    got = dump(s.project_data().frame)
    want["sections"][0]["name"] = "Profile"
    want["members"][0].update(name="Girder", section="Profile")
    assert got["sections"] == want["sections"] and got["members"][0] == want["members"][0]
    assert s.project_data().frame.members[1].roll == 0 and s.project_data().frame.members[1].segments == 0
    fd.close()
    s.close()


def test_a_shorter_animation_leaves_no_old_frames(tmp_path):
    im = np.zeros((10, 10, 3), np.uint8)
    out = write_animation([im] * 5, tmp_path / "an.png")
    (out / "an_note.png").write_bytes(b"x")
    (out / "other_0004.png").write_bytes(b"x")
    write_animation([im] * 2, tmp_path / "an.png")
    assert sorted(p.name for p in out.iterdir()) == ["an_0001.png", "an_0002.png", "an_note.png", "other_0004.png"]


def test_a_displacement_of_another_mesh_does_not_deform_the_view(quick):  # noqa: F811
    v = quick.viewer
    scene = getattr(v, "scene", v)
    nodes = np.random.default_rng(0).random((30, 3))
    scene.update_geometry(nodes, np.ones((10, 3)), 2.0)
    assert scene.deform_scale == 0.0
    scene.update_geometry(nodes, np.ones((30, 3)), 2.0)
    assert scene.deform_scale == 2.0
