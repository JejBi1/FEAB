"""Comprehensive GUI tests: theme contrast, checkbox/scrollbar QSS, CalculatorDialog hub, phases, and dock freedom."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QSettings
from PySide6.QtGui import QPalette
from PySide6.QtWidgets import QApplication, QMainWindow

from feab.app import Session
from feab.ui import i18n, theme
from feab.ui.window import CalculatorDialog, MainWindow

app = QApplication.instance() or QApplication([])


def _luma(c) -> float:
    def _lin(v: float) -> float:
        return v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4
    return 0.2126 * _lin(c.redF()) + 0.7152 * _lin(c.greenF()) + 0.0722 * _lin(c.blueF())


def _contrast(c1, c2) -> float:
    l1, l2 = sorted((_luma(c1), _luma(c2)))
    return (l2 + 0.05) / (l1 + 0.05)


def test_themes_have_high_contrast_and_indicator_scrollbar_rules():
    for name in theme.THEMES:
        pal = theme.qt_palette(name)
        assert _contrast(pal.color(QPalette.ColorRole.WindowText), pal.color(QPalette.ColorRole.Window)) >= 7.0
        assert _contrast(pal.color(QPalette.ColorRole.Text), pal.color(QPalette.ColorRole.Base)) >= 7.0
        qss = theme.stylesheet(name)
        assert "QCheckBox::indicator" in qss
        assert "QScrollBar::add-page:vertical" in qss
        assert "QComboBox QAbstractItemView" in qss


def test_calculator_window_ribbon_example_and_result():
    s = Session(in_process=True)
    calcs = s.run("calculator_kinds")
    dlg = CalculatorDialog(s, calcs, theme_name="dark")
    assert set(dlg.ribbon.buttons) == set(calcs) and dlg.kind == "section"            # every calculator has a button
    dlg.ribbon.buttons["beam"].click()
    assert dlg.kind == "beam" and dlg.ribbon.buttons["beam"].isChecked() and not dlg.ribbon.buttons["section"].isChecked()
    assert dlg.fill_example() and dlg.form.values()["length"] == 4000
    out = dlg.calculate()
    assert out["ok"] and dlg.result.tbl_results.rowCount() > 3 and dlg.result.plots           # V, M, w curves
    dlg.select("bolt_joint")
    dlg.fill_example()
    out = dlg.calculate()
    assert out and dlg.result.tbl_checks.rowCount() == len(out["checks"]) and "%" in dlg.result.lbl_status.text()
    dlg.form.set_values({"d": -1})
    assert dlg.calculate() is None and not dlg.result.tabs.isTabVisible(dlg.result._tabs["results"])
    dlg.close()
    s.close()


def test_mainwindow_phases_docks_and_theme_persistence(tmp_path):
    settings = QSettings(str(tmp_path / "ui.ini"), QSettings.Format.IniFormat)
    sess = Session(workdir=tmp_path / "work", in_process=True)
    w = MainWindow(sess, settings=settings)
    w.resize(1280, 800)
    w.show()

    # Docks can be moved, nested, and tabbed freely
    opts = w.dockOptions()
    assert opts & QMainWindow.DockOption.AllowNestedDocks
    assert opts & QMainWindow.DockOption.AllowTabbedDocks
    assert w.dock_tree.width() >= 280
    w.set_phase("model")                                     # freed to be made narrow, but only the user makes it so
    for _ in range(3):
        app.processEvents()
    assert w.tree.minimumWidth() < 280 <= w.dock_tree.width()

    # Every phase fills the ribbon with icon buttons; without a result the result tools are greyed with the reason
    for phase in ("schematic", "model", "assembly", "setup", "results"):
        w.set_phase(phase)
        btns = list(w.ribbon.buttons.values())
        assert len(btns) >= 3 and all(not b.icon().isNull() for b in btns)
    assert not w.ribbon.buttons["assess_welds"].isEnabled() and "Solve" in w.ribbon.buttons["assess_welds"].toolTip()
    assert w.ribbon.buttons["report"].isEnabled()

    # Section clipping plane toggle & slider
    w.btn_clip.setChecked(True)
    assert w.clip_bar.isVisible()
    w.cmb_clip_axis.setCurrentText("Y")
    w.sld_clip.setValue(35)
    w.chk_clip_flip.setChecked(True)
    w.btn_clip.setChecked(False)
    assert not w.clip_bar.isVisible()

    # Measure mode toggle is mutually exclusive with probe mode
    w.btn_measure.setChecked(True)
    assert w.viewer._measure_mode and not w.btn_probe.isChecked()
    w.btn_measure.setChecked(False)
    assert not w.viewer._measure_mode

    # Undo / Redo via MainWindow
    from feab.ui.projectfile import project_signature
    sess.run("add_analysis", name="TempStatic", type="static")
    w.refresh_all()
    assert any(a.name == "TempStatic" for a in sess.project_data().analyses)
    assert w.undo()
    assert not any(a.name == "TempStatic" for a in sess.project_data().analyses)
    assert w.redo()
    assert any(a.name == "TempStatic" for a in sess.project_data().analyses)
    assert w.undo()
    assert not any(a.name == "TempStatic" for a in sess.project_data().analyses)
    w._saved_sig = project_signature(sess.project_data())

    # Theme persists in settings
    w.set_theme("light")
    assert settings.value("theme") == "light"
    w.set_theme("dark")
    assert settings.value("theme") == "dark"

    w.close()
    sess.close()


def test_tools_runner_dialog_opens_and_runs():
    from feab.ui.plots import CurvePlot
    from feab.ui.tools_dialog import CommandRunnerDialog
    s = Session(in_process=True)
    # Empty project: run_command catches ValueError cleanly instead of raising
    dlg = CommandRunnerDialog(s, "en1990_combinations")
    assert dlg.form is not None
    assert dlg.run_command() is None
    dlg.close()
    # CurvePlot with log axes and no positive points must not warn or produce NaN
    cp = CurvePlot()
    cp.resize(300, 200)
    cp.set_series([0.0, -1.0], {"a": [0.0, -2.0]}, logx=True, logy=True)
    cp.grab()
    s.close()


def test_frame_and_layup_table_editors():
    from feab.ui.editors import FrameEditorDialog, LayupEditorDialog
    s = Session(in_process=True)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=7.85e-9)
    fd = FrameEditorDialog(s)
    assert fd.apply() and s.project_data().frame is not None and len(s.project_data().frame.members) == 1
    fd.close()
    ld = LayupEditorDialog(s)
    ld.cmb_part.setCurrentText("Panel")
    assert ld.apply() and "Panel" in (s.project_data().shell_layups or {})
    ld.close()
    again = LayupEditorDialog(s)                     # the project now holds a ShellLayup: the editor shows its plies
    again.cmb_part.setCurrentText("Panel")
    again._load_part()
    assert again.tbl.rowCount() == len(s.project_data().shell_layups["Panel"].plies)
    again.close()
    s.close()


def test_the_empty_properties_panel_says_what_it_is_for_and_has_no_scroll_bar(tmp_path):
    """After a long form is closed its scroll bar does not stay over the empty page."""
    from feab.ui.inspector import NOTHING_SELECTED, Inspector
    app = QApplication.instance() or QApplication([])
    ins = Inspector(Session(workdir=tmp_path, in_process=True))
    ins.resize(400, 220)
    ins.show()
    ins.show_new("material")
    app.processEvents()
    assert ins.scroll.verticalScrollBar().isVisible() and ins.form is not None
    ins.forget()
    app.processEvents()
    assert not ins.scroll.verticalScrollBar().isVisible() and ins.form is None and ins.editor is None
    assert ins.lbl_info.text() == i18n.tr(NOTHING_SELECTED) and not ins.btn_apply.isVisible()
    ins.close()


def test_the_lines_of_the_schematic_go_behind_the_cards(monkeypatch):
    """The line from the model to the second column passes the card of the first one: it must not cross its texts."""
    from feab.ui.schematic import SchematicWidget
    s = SchematicWidget()
    s.resize(1100, 400)
    s.set_graph({"analyses": [{"name": "Modes", "type": "modal"}, {"name": "Sine", "type": "harmonic"}],
                 "links": [{"from": "Modes", "to": "Sine", "role": "basis"}]})
    order = []
    for name in ("_draw_bezier", "_draw_card"):
        real = getattr(SchematicWidget, name)
        static = name == "_draw_bezier"
        monkeypatch.setattr(SchematicWidget, name, staticmethod(lambda *a, r=real: (order.append("line"), r(*a))) if static else
                            lambda self, *a, r=real: (order.append("card"), r(self, *a)))
    s.grab()
    assert order == ["line"] * 3 + ["card"] * 2
    assert s._card_rects["Modes"].right() < s._card_rects["Sine"].left()
