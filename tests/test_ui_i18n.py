"""Czech window texts (feab/ui/i18n.py): the menus, toolbars, docks and the model tree are translated when shown; the codes
of the combo boxes stay; English is the default."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtWidgets import QApplication

from feab.app import Session
from feab.ui import i18n
from tests.code_texts import texts, warned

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
        assert cz["properties"][p]["description"] in form.rows[p].label.toolTip()
        assert i18n.tr("Mesh all ({n})", n=3) == "Síťovat vše (3)"
    finally:
        i18n.install(app, "en")
    assert i18n.schema(sch) is sch and i18n.tr("Mesh all ({n})", n=3) == "Mesh all (3)"


def test_every_reason_of_a_failed_mesh_is_in_czech(monkeypatch, tmp_path):
    """The sentences of the mesher (`feab.mesh.worker.NotMeshed`, `feab.mesh.child_failed`) fit the templates of the catalog."""
    from feab.mesh import child_failed
    from feab.mesh.worker import NotMeshed
    monkeypatch.setattr(i18n, "_lang", "cs")
    log = tmp_path / "mesh.log"
    for e in (NotMeshed("P1", "PLC Error", [3, 4], "0, 1, -2.5", "gap"), NotMeshed("P1", "no loop", [7, 9], "0, 1, 2", "broken"),
              NotMeshed("P1", "PLC Error", [121], "0, 1, 2"),
              NotMeshed("P1", "Gmsh gives no reason")):
        log.write_text("reason: " + e.reason(2.5), encoding="utf-8")
        text = i18n.sentence(str(child_failed(log, 2, "meshing")))
        assert text.startswith("Síť se nepodařilo vytvořit: ") and "P1" in text and "part" not in text
    assert "síťovací program Gmsh spadl (kód 0xc0000005)" in i18n.sentence(str(child_failed(log.with_name("none"), 0xC0000005, "meshing")))


def _check_messages() -> list[str]:
    """The messages of the setup check (`feab/app/checks.py`) with the number 7 for every value that is put into them."""
    import ast
    from pathlib import Path

    from feab.app import checks
    tree = ast.parse(Path(checks.__file__).read_text(encoding="utf-8"))
    named = {n.targets[0].id: n.value for n in ast.walk(tree) if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)
             and n.targets[0].id in ("text", "_FIX")}
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
             and n.func.attr in ("error", "warn", "info") and len(n.args) == 3]
    return [t for n in calls for t in texts(n.args[2], named, "7") if sum(c.isalpha() for c in t) >= 10]


def test_every_warning_of_a_result_is_in_czech(monkeypatch):
    """A new warning of the engine needs its Czech text (a template with {placeholders}) in feab/ui/data/cs.json or in the
    window_cs.json of its module."""
    monkeypatch.setattr(i18n, "_lang", "cs")
    found = list(warned())
    assert len(found) > 80                                                             # those of FEAB alone
    missing = [f"{place}: {t}" for place, t in found if i18n.problem(t) == t]
    assert not missing, f"{len(missing)} warning(s) without a Czech text, e.g. {missing[:3]}"


def test_every_message_of_the_setup_check_is_in_czech(monkeypatch):
    """A new message of `check_setup` needs its Czech text (a template with {placeholders}) in feab/ui/data/cs.json."""
    from feab.ui.checks_dialog import item_text, message_text
    monkeypatch.setattr(i18n, "_lang", "cs")
    messages = _check_messages()
    assert len(messages) > 55
    missing = [t for t in messages if message_text(t) == t]
    assert not missing, f"{len(missing)} message(s) without a Czech text, e.g. {missing[:3]}"
    assert message_text("static needs surface parts but the geometry is made of solids").startswith("analýza Statika potřebuje")
    assert message_text("the selection 'A' has no face on the mesh (used by load pressure 'P' (case 'LC1'))") \
        == "výběr 'A' nemá žádnou plochu (síť; používá ho zatížení Tlak 'P' (zatěžovací stav 'LC1'))"
    assert item_text("mesh 'default'") == "síť 'default'" and item_text("materials") == "materiály"
    monkeypatch.setattr(i18n, "_lang", "en")
    assert all(message_text(t) == t for t in messages) and item_text("mesh 'default'") == "mesh 'default'"
