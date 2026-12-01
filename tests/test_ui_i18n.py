"""Czech window texts (feab/ui/i18n.py): the menus, toolbars, docks and the model tree are translated when shown; the codes
of the combo boxes stay; English is the default."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication  # noqa: E402

from feab.app import Session  # noqa: E402
from feab.ui import i18n  # noqa: E402

app = QApplication.instance() or QApplication([])


def test_czech_window(monkeypatch):
    from feab.ui.window import MainWindow
    i18n.install(app, "cs")
    try:
        s = Session(in_process=True)
        w = MainWindow(s)
        w.show()
        app.processEvents()
        menus = [a.text() for a in w.menuBar().actions()]
        assert "&Soubor" in menus and "&Zobrazení" in menus and "&Nástroje" in menus
        assert w.dock_tree.windowTitle() == "Model" and w.dock_results.windowTitle() == "Výsledky"
        w.tree.refresh()
        from PySide6.QtWidgets import QTreeWidgetItemIterator
        top, it = [], QTreeWidgetItemIterator(w.tree.view)
        while it.value():
            top.append(it.value().text(0))
            it += 1
        assert "Díly" in top and "Materiály" in top and "Analýzy" in top
        assert w.cmb_color.findText("Result") >= 0                       # combo codes stay
        w.close()
        s.close()
    finally:
        i18n.install(app, "en")
    assert i18n.tr("Parts") == "Parts"


def test_catalog_and_choice(monkeypatch):
    assert all(k and v for k, v in i18n.CS.items())
    monkeypatch.setenv("FEAB_LANG", "cs")
    assert i18n.choose("en") == "cs"
    monkeypatch.setenv("FEAB_LANG", "xx")
    assert i18n.choose(None) == "en"
