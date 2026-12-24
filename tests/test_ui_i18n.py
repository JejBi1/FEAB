"""Czech window texts (feab/ui/i18n.py): the menus, toolbars, docks and the model tree are translated when shown; the codes
of the combo boxes stay; English is the default."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication

from feab.app import Session
from feab.ui import i18n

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
        k = w.cmb_color.findData("Result")                                # the code is the data, the text is translated
        assert k >= 0 and w.cmb_color.itemText(k) == "Výsledek"
        assert w.btn_mesh_all.text().startswith("Síťovat vše (")          # a text the code makes later (a template)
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


def form_texts() -> list[str]:
    """Every description, title and help of the schemas the window shows: features, analysis types, the model forms,
    the calculators."""
    from feab.model import CoordinateSystem, Geometry, Material, MeshSettings, Selection, describe
    s = Session(in_process=True)
    out: dict[str, None] = {}

    def walk(v):
        if isinstance(v, dict):
            for k in ("description", "title", "help"):
                if isinstance(v.get(k), str) and v[k].strip():
                    out.setdefault(v[k])
            for x in v.values():
                walk(x)
        elif isinstance(v, list):
            for x in v:
                walk(x)
    for cmd in ("feature_kinds", "analysis_types", "calculator_kinds"):
        walk(s.run(cmd))
    for c in (Geometry, Selection, CoordinateSystem, MeshSettings, Material):
        walk(describe(c))
    s.close()
    return list(out)


def test_every_form_text_has_a_translation():
    """A new help text of a feature, setting or calculator (and the note of the material library) needs its Czech text in
    feab/ui/data/cs.json."""
    from feab.model.library import library_note
    cat = i18n.help_catalog("cs")
    missing = [t for t in [*form_texts(), library_note()] if t not in cat and t not in i18n.CS]
    assert not missing, f"{len(missing)} text(s) without a Czech translation in feab/ui/data/cs.json, e.g. {missing[:3]}"
    assert all(v.strip() for v in cat.values())


def _fields(text: str) -> set[str]:
    import string
    return {f for _, f, _, _ in string.Formatter().parse(text) if f is not None}


def test_templates_of_the_code():
    """Every text the window passes to tr() is in the catalog, and a translation keeps the {placeholders} of its template."""
    import ast
    from pathlib import Path
    called = set()
    for f in Path(i18n.__file__).parent.glob("*.py"):
        for node in ast.walk(ast.parse(f.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Call) and (getattr(node.func, "id", "") == "tr" or getattr(node.func, "attr", "") == "tr") \
                    and node.args and isinstance(node.args[0], ast.Constant) and isinstance(node.args[0].value, str):
                called.add(node.args[0].value)
    cat = {**i18n.help_catalog("cs"), **i18n.CS}
    assert not sorted(called - set(cat)), sorted(called - set(cat))
    bad = [k for k, v in i18n.CS.items() if _fields(k) != _fields(v)]
    assert not bad, bad


def test_schema_and_form_in_czech():
    from feab.model import Selection, describe
    from feab.ui.forms import SchemaForm
    sch = describe(Selection)
    i18n.install(app, "cs")
    try:
        cz = i18n.schema(sch)
        p = next(k for k, v in sch["properties"].items() if v.get("description"))
        assert cz["properties"][p]["description"] == i18n.help_catalog("cs")[sch["properties"][p]["description"]]
        assert cz["properties"][p]["x-description-en"] == sch["properties"][p]["description"]
        form = SchemaForm(sch)
        assert form.rows[p].label.toolTip().startswith(cz["properties"][p]["description"])
        assert i18n.tr("Mesh all ({n})", n=3) == "Síťovat vše (3)"
    finally:
        i18n.install(app, "en")
    assert i18n.schema(sch) is sch and i18n.tr("Mesh all ({n})", n=3) == "Mesh all (3)"
