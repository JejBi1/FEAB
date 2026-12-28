"""The ribbon: which result tools a result can take (declared by the commands, `@command(results=...)`), the greyed
buttons with their reason, the texts in Czech."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

pytest.importorskip("PySide6.QtWidgets")

from PySide6.QtWidgets import QApplication

from feab.app import Session
from feab.ui import i18n, theme
from feab.ui.ribbon import Item, Ribbon, availability

app = QApplication.instance() or QApplication([])


def test_availability_follows_the_declared_result_kinds():
    meta = Session.commands()
    assert meta["plasticity_assessment"]["results"] == ["static"] and meta["steel_check"]["results"] == ["frame"]
    assert meta["solve"]["results"] == [] and availability(meta["solve"], "", False) == ""
    assert availability(meta["plasticity_assessment"], "static", True) == ""
    assert availability(meta["plasticity_assessment"], "static", False) == "Solve the analysis first"
    assert not availability(meta["en1990_combinations"], "", False)         # makes combinations of the cases, needs no result
    why = availability(meta["steel_check"], "static", True)
    assert "Frame" in why and "Statics" in why                             # the names of the window, not the codes
    assert availability(meta["hotspots"], "modal", True) == "" and availability(meta["hotspots"], "frame", True)


def test_ribbon_groups_and_greyed_buttons():
    r = Ribbon()
    hits = []
    r.set_groups([("Tools", [Item("a", "Path", "path", lambda: hits.append("a"), "tip a")]),
                  ("Output", [Item("b", "Report", "report")])], "#000000")
    assert set(r.buttons) == {"a", "b"} and r.buttons["a"].property("icon_name") == "path"
    r.buttons["a"].click()
    assert hits == ["a"]
    r.set_available("a", "because")
    assert not r.buttons["a"].isEnabled() and r.buttons["a"].toolTip() == "because"
    r.set_available("a", "")
    assert r.buttons["a"].isEnabled() and r.buttons["a"].toolTip() == "tip a"
    r.set_available("missing", "x")                                      # an unknown key is ignored
    r.set_groups([("Tools", [Item("c", "Probe", "probe")])], "#000000")
    assert set(r.buttons) == {"c"}


def test_every_ribbon_text_has_a_czech_text(tmp_path):
    from PySide6.QtCore import QSettings
    from feab.ui.window import MainWindow
    sess = Session(workdir=tmp_path / "w", in_process=True)
    w = MainWindow(sess, settings=QSettings(str(tmp_path / "ui.ini"), QSettings.Format.IniFormat))
    texts = set()
    for phase in ("schematic", "model", "assembly", "setup", "results"):
        w.set_phase(phase)
        texts |= {b.text() for b in w.ribbon.buttons.values()}
        assert all(b.property("icon_name") in theme.ICON_NAMES for b in w.ribbon.buttons.values())
    missing = sorted(t for t in texts if t not in {**i18n.help_catalog("cs"), **i18n.CS})
    assert not missing, missing
    # full labels side by side at a narrow window (the ribbon scrolls): no button narrower than its label, no overlap
    w.resize(1000, 700)
    w.show()
    w.set_phase("results")
    app.processEvents()
    boxes = []
    for b in w.ribbon.buttons.values():
        assert b.width() >= b.fontMetrics().horizontalAdvance(b.text()), b.text()
        boxes.append((b.mapTo(w.ribbon, b.rect().topLeft()).x(), b.width()))
    boxes.sort()
    bad = [(a, b) for a, b in zip(boxes, boxes[1:]) if a[0] + a[1] > b[0]]
    assert not bad, bad
    w.close()
    sess.close()


def test_icon_size_setting(tmp_path):
    from PySide6.QtCore import QSettings
    from feab.ui.window import MainWindow
    settings = QSettings(str(tmp_path / "ui.ini"), QSettings.Format.IniFormat)
    sess = Session(workdir=tmp_path / "w", in_process=True)
    w = MainWindow(sess, settings=settings)
    w.set_phase("results")
    assert w.ribbon.buttons["plasticity_assessment"].iconSize().width() == theme.SIZES["medium"].icon
    w._icon_size_actions["large"].trigger()
    px = theme.SIZES["large"].icon
    assert settings.value("icon_size") == "large" and w.ribbon.buttons["plasticity_assessment"].iconSize().width() == px
    assert w.ribbon_area.height() == px + theme.RIBBON_TEXT and w.anim_bar.btn_next.iconSize().width() == theme.bar_icon_px(px)
    assert w.ribbon.buttons["plasticity_assessment"].icon().availableSizes()[0].width() == px              # drawn again at that size
    w.close()
    w2 = MainWindow(sess, settings=settings)                                                # kept for the next start
    assert w2._icon_size == "large" and w2._icon_size_actions["large"].isChecked()
    w2.set_icon_size("bogus")
    assert w2._icon_size == "medium"
    w2.close()
    sess.close()


def test_custom_sizes_of_icons_and_buttons(tmp_path):
    """View > Icon size > Custom sizes: shown at once, put back by Cancel, kept for the next start by OK."""
    from PySide6.QtCore import QSettings
    from feab.ui.sizes_dialog import SizesDialog
    from feab.ui.window import MainWindow
    settings = QSettings(str(tmp_path / "ui.ini"), QSettings.Format.IniFormat)
    sess = Session(workdir=tmp_path / "w", in_process=True)
    w = MainWindow(sess, settings=settings)
    w.resize(1400, 800)
    w.show()
    w.set_phase("model")
    app.processEvents()
    field, ribbon = w.cmb_pick.height(), w.ribbon_area.height()
    small = theme.Sizes(icon=14, bar_icon=12, height=20, side=4, ribbon_width=24, beside=True)
    dlg = SizesDialog(w._sizes, w.set_sizes, w)
    dlg.set_sizes(small)
    dlg._show()                                                       # what the timer does after the last change
    app.processEvents()
    b = w.ribbon.buttons["mesh"]
    assert w.cmb_pick.height() == 20 < field and w.ribbon_area.height() < ribbon / 2 and b.iconSize().width() == 14
    assert b.width() >= b.fontMetrics().horizontalAdvance(b.text()) + 14 and w.btn_probe.iconSize().width() == 12
    dlg.reject()
    app.processEvents()
    assert w._icon_size == "medium" and (w.cmb_pick.height(), w.ribbon_area.height()) == (field, ribbon)
    dlg = SizesDialog(w._sizes, w.set_sizes, w)
    dlg.set_sizes(small)
    dlg.accept()
    assert w._icon_size_actions["custom"].isChecked() and not w._icon_size_actions["medium"].isChecked()
    w.close()
    w2 = MainWindow(sess, settings=settings)
    assert w2._sizes == small and w2._icon_size == "custom"
    w2.close()
    settings.setValue("sizes", "damaged {")
    w3 = MainWindow(sess, settings=settings)
    assert w3._sizes == theme.Sizes()
    w3.close()
    sess.close()
    assert theme.read_sizes({"icon": 9999, "height": "x", "side": float("nan"), "beside": 1}) == theme.Sizes(icon=48)
