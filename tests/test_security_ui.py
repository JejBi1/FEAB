"""Names and errors from project files are shown as text, never as Qt rich text (security review S2 / GUI-1), and the
window's install advice names no PyPI package (N15).

A name '<img src="file://host/share/x.png">' in a QLabel, QMessageBox or tool tip with Qt's AutoText made Qt read that
path (on Windows a UNC path is an SMB logon with the user's NTLM hash); an '<a href>' in a message box was a link that
starts any program. Here the picture is a real PNG in tmp_path, 400 px high: a widget that loaded it is that high, a widget
that shows the name as text is a few lines high. Qt offscreen."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PySide6.QtWidgets")

from PySide6.QtCore import QSettings, Qt, QTimer, QUrl  # noqa: E402
from PySide6.QtGui import QColor, QImage  # noqa: E402
from PySide6.QtWidgets import QApplication, QLabel, QMessageBox  # noqa: E402

from feab.app import Session  # noqa: E402
from feab.ui import dialogs  # noqa: E402
from feab.ui.inspector import Inspector  # noqa: E402
from feab.ui.jobs import JobBar  # noqa: E402
from feab.ui.results_panel import ResultsPanel  # noqa: E402
from feab.ui.richtext import literal  # noqa: E402
from feab.ui.tree import ModelTree  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PICTURE = 400                                  # px: the height of the marker picture
SMALL = 200                                    # px: a label of a few lines of text stays below this
LINKS = Qt.TextInteractionFlag.LinksAccessibleByMouse | Qt.TextInteractionFlag.LinksAccessibleByKeyboard


@pytest.fixture(scope="module")
def app():
    a = QApplication.instance() or QApplication(["feab"])
    if not isinstance(a, QApplication):
        pytest.skip("the Qt application of this process cannot show widgets")
    return a


@pytest.fixture
def evil(app, tmp_path) -> str:
    """A name that loads a real picture when Qt takes it as rich text (checked on a plain QLabel)."""
    png = tmp_path / "marker.png"
    img = QImage(16, PICTURE, QImage.Format.Format_RGB32)
    img.fill(QColor("red"))
    assert img.save(str(png))
    name = f'<img src="{QUrl.fromLocalFile(str(png)).toString()}">'
    assert QLabel(name).sizeHint().height() >= PICTURE          # the reference: rich text reads the picture
    return name


def _height(label: QLabel) -> int:
    label.adjustSize()
    return label.sizeHint().height()


def _answer_box(seen: dict, button: QMessageBox.StandardButton = QMessageBox.StandardButton.Ok) -> None:
    """When a message box is open: record its text format, link flags and label height, then click `button`."""
    def look():
        box = next((w for w in QApplication.topLevelWidgets() if isinstance(w, QMessageBox) and w.isVisible()), None)
        if box is None:
            QTimer.singleShot(20, look)
            return
        label = box.findChild(QLabel, "qt_msgbox_label")
        seen.update(format=box.textFormat(), flags=box.textInteractionFlags(), height=_height(label), text=label.text())
        (box.button(button) or box.buttons()[0]).click()
    QTimer.singleShot(20, look)


# ------------------------------------------------------------------------------------------------ labels

def test_job_bar_shows_the_name_of_the_analysis_as_text(evil):
    bar = JobBar()
    bar.on_progress(f"Solving {evil!r}...", -1.0)                 # Job.solve(session, analysis).label
    assert bar.label.textFormat() == Qt.TextFormat.PlainText
    assert evil in bar.label.text() and _height(bar.label) < SMALL


def test_inspector_title_info_and_message_are_text(evil):
    s = Session(in_process=True)
    try:
        ins = Inspector(s)
        ins._set_page(None, f"Analysis {evil}", f"Selection {evil}", None)
        ins._message(evil, ok=False)
        for lbl in (ins.lbl_title, ins.lbl_info, ins.lbl_message):
            assert lbl.textFormat() == Qt.TextFormat.PlainText and evil in lbl.text()
            assert _height(lbl) < SMALL
    finally:
        s.close()


def test_results_status_is_text(app):
    assert ResultsPanel().lbl_status.textFormat() == Qt.TextFormat.PlainText      # "<analysis>: static, 1 case(s)"


# ------------------------------------------------------------------------------------------------ message boxes

def test_message_helper_is_plain_text_without_links(evil):
    seen: dict = {}
    _answer_box(seen, QMessageBox.StandardButton.No)
    B = QMessageBox.StandardButton
    ans = dialogs.message(QMessageBox.Icon.Question, None, "FEAB", f"Delete the selection {evil}?", B.Yes | B.No)
    assert ans == B.No
    assert seen["format"] == Qt.TextFormat.PlainText and not seen["flags"] & LINKS
    assert evil in seen["text"] and seen["height"] < SMALL


@pytest.mark.parametrize("kind", ["warning", "question", "information", "critical"])
def test_static_message_boxes_of_the_window_are_plain_text(evil, kind):
    """The window calls QMessageBox.warning & co.: importing feab.ui.dialogs made them plain text, with the same answers."""
    seen: dict = {}
    B = QMessageBox.StandardButton
    _answer_box(seen, B.Yes if kind == "question" else B.Ok)
    link = '<a href="file:///C:/Windows/System32/calc.exe">Click to repair the project</a>'
    ans = getattr(QMessageBox, kind)(None, "FEAB", evil + link)
    assert ans == (B.Yes if kind == "question" else B.Ok)
    assert seen["format"] == Qt.TextFormat.PlainText and not seen["flags"] & LINKS and seen["height"] < SMALL


def test_opening_a_project_that_fails_shows_the_error_as_text(evil, tmp_path, monkeypatch):
    """The zero-click case: File > Open of a project whose material E is '<img ...>' fails, and the error quotes the value."""
    from feab.ui.window import MainWindow, project_signature
    shown: list = []
    monkeypatch.setattr(dialogs, "message", lambda icon, parent, title, text, *a, **k: shown.append((icon, text))
                        or QMessageBox.StandardButton.Ok)
    data = json.loads((ROOT / "examples" / "cantilever.feab.json").read_text(encoding="utf-8"))
    data["materials"][0]["E"] = evil
    path = tmp_path / "evil.feab.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    s = Session(workdir=tmp_path / "work", in_process=True)
    w = MainWindow(s, settings=QSettings(str(tmp_path / "settings.ini"), QSettings.Format.IniFormat))
    try:
        assert w.open_project(path) is False
        assert len(shown) == 1 and shown[0][0] == QMessageBox.Icon.Warning and evil in shown[0][1]
    finally:
        w._saved_sig = project_signature(s.project_data())      # nothing to save: closing asks nothing
        w.close()
        s.close()


# ------------------------------------------------------------------------------------------------ tool tips, input dialog

def test_literal_escapes_only_what_qt_would_take_as_html(evil):
    assert literal("Root\nunknown selection 'Tip'") == "Root\nunknown selection 'Tip'"     # a plain text stays as it is
    tip = literal(evil + "\nsecond line")
    assert "<img" not in tip and "&lt;img" in tip
    label = QLabel(tip)                                           # QToolTip shows the text in an AutoText label
    assert label.textFormat() == Qt.TextFormat.AutoText and _height(label) < SMALL
    assert label.sizeHint().height() > QLabel("one line").sizeHint().height()            # the line break is kept


def test_tree_tooltip_and_rename_label_are_escaped(evil, monkeypatch):
    s = Session(in_process=True)
    try:
        t = ModelTree(s)
        it = t._add(t.view.invisibleRootItem(), "selection", evil, evil, "selection", "error",
                    detail=f"unknown selection '{evil}'")
        for c in range(3):
            assert "<img" not in it.toolTip(c) and "&lt;img" in it.toolTip(c)
            assert _height(QLabel(it.toolTip(c))) < SMALL
        asked: list[str] = []
        monkeypatch.setattr("feab.ui.tree.QInputDialog.getText",
                            staticmethod(lambda parent, title, label, text="": asked.append(label) or (text, True)))
        assert t._ask_text("Rename", f"New name of the selection {evil}:", "x") == "x"
        assert "<img" not in asked[0] and _height(QLabel(asked[0])) < SMALL
    finally:
        s.close()


def test_ribbon_and_recent_tooltips_are_escaped(evil, tmp_path):
    from feab.ui.ribbon import Item, Ribbon
    from feab.ui.start_page import StartPage
    r = Ribbon()
    r.set_groups([("Group", [Item("a", "A", "path", tip="tip a")])], "#000000")
    r.set_available("a", f"Needs a result (this one: {evil})")
    assert "<img" not in r.buttons["a"].toolTip()
    page = StartPage(folder=tmp_path)
    page.set_recent([f"{tmp_path}/{evil}.feab.json"])
    assert "<img" not in page.recent.item(0).toolTip()


# ------------------------------------------------------------------------------------------------ install advice (N15)

def test_missing_window_packages_give_a_path_based_pip_command(monkeypatch, capsys):
    from feab.ui import __main__ as ui_main
    monkeypatch.setattr(ui_main, "_missing", lambda: "PySide6")
    assert ui_main.main([]) == 3
    err = capsys.readouterr().err
    assert 'pip install "feab[ui]"' not in err and "pip install feab" not in err
    assert f'"{ROOT}[ui]"' in err and "-m pip install -e" in err and str(Path(sys.executable).parent) in err


def test_without_the_source_folder_the_advice_is_the_installer(monkeypatch, tmp_path):
    from feab.ui import __main__ as ui_main
    monkeypatch.setattr(ui_main, "ROOT", tmp_path)
    hint = ui_main.install_hint()
    assert "installer" in hint and "pip" not in hint


def test_the_progress_of_meshing_skips_the_line_of_the_petsc_option():
    from feab.ui.jobs import parse_mesh_log
    line = "\x1b[35mWarning : Skipping unknown option '-skip_petscrc'\x1b[0m"   # first line of every mesh.log
    assert parse_mesh_log(line + "\nInfo    : Meshing 1D...\n")[1] == "Meshing 1D..."
    assert parse_mesh_log(line) == (0.0, "")
