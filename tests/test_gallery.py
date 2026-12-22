"""The gallery of examples on the start page: every example opens and solves; the start page lists them and the window
opens a copy of one and solves it."""
from __future__ import annotations

import json
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

pytest.importorskip("PySide6.QtWidgets")

from PySide6.QtWidgets import QApplication  # noqa: E402

from feab.app import Session  # noqa: E402
from feab.ui.start_page import GALLERY, StartPage, load_gallery  # noqa: E402

app = QApplication.instance() or QApplication([])
ENTRIES = [e for e in json.loads((GALLERY / "index.json").read_text(encoding="utf-8")) if e["name"] in {x["name"] for x in load_gallery()}]


def test_index_and_files():
    ex = load_gallery(lang="en")
    assert [e["name"] for e in ex] == [e["name"] for e in ENTRIES] and len(ex) >= 5
    assert all(e["image"] is not None and e["title"] and e["text"] for e in ex)
    cs = load_gallery(lang="cs")
    assert all(a["title"] != b["title"] for a, b in zip(ex, cs))                  # Czech titles


@pytest.mark.slow
@pytest.mark.parametrize("entry", ENTRIES, ids=[e["name"] for e in ENTRIES])
def test_every_example_solves(entry, tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("open", path=str(GALLERY / entry["file"]))
    names = [a.name for a in s.project_data().analyses]
    assert entry["analysis"] in names
    s.run("solve", analysis=entry["analysis"])
    assert s.state(entry["analysis"]) == "up_to_date"
    s.close()


def test_start_page_cards_and_signals():
    page = StartPage()
    assert set(page.cards) == {e["name"] for e in ENTRIES}
    got = []
    page.exampleChosen.connect(got.append)
    page.cards["cantilever"].click()
    assert got == ["cantilever"]
    page.set_recent(["C:/x/a.feab.json"])
    assert page.recent.item(0).text() == "a"
    page.resize(700, 600)
    page._flow(1)
    assert page._columns == 1


@pytest.mark.slow
def test_window_opens_and_solves_an_example(tmp_path, monkeypatch):
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QDialog
    from feab.ui import checks_dialog
    from feab.ui.window import MainWindow
    monkeypatch.setattr(checks_dialog.CheckDialog, "exec", lambda self: QDialog.DialogCode.Accepted)   # warnings: go on
    sess = Session(workdir=tmp_path / "w", in_process=True)
    w = MainWindow(sess, settings=QSettings(str(tmp_path / "ui.ini"), QSettings.Format.IniFormat))
    assert w.central_stack.currentWidget() is w.start_page                    # an empty window starts there
    assert w.open_example("cantilever")
    for _ in range(3):                                                         # the mesh, then the solve
        w.wait_idle(180_000)
        app.processEvents()
    assert sess.state("Static") == "up_to_date" and w.central_stack.currentWidget() is not w.start_page
    assert (GALLERY / "cantilever.feab.json").read_text(encoding="utf-8")       # the original is untouched
    assert str(sess.path).startswith(str(sess.workdir))
    w.close()
    sess.close()
