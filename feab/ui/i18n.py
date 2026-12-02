"""Language of the window: English (the texts of the code) or Czech.

One catalog, one place: `install(app, lang)` puts an event filter on the application that translates every widget when
it is shown (menus and context menus when they open): action texts and tool tips, menu titles, labels, buttons, check
boxes, group boxes, dock and tab titles. A text is translated only when it is a key of the catalog, so a text that the
code sets later (a value, a name) stays as it is. Combo box items are NOT translated: the code reads their values.
The model tree translates its group titles itself (`tr`). The language: the environment variable FEAB_LANG (en | cs), else
the setting 'language' of the window (menu View > Language, from the next start), else English.

Texts that the code makes (status messages, dialog titles, texts with numbers) go through `tr(template, **values)`: the
template is the key, the values are put in after the translation. The help texts of the forms (the descriptions and titles
of the schemas: features, analysis types, settings, materials, calculators) are in `feab/ui/data/cs.json` (`help_catalog`);
`schema(s)` gives a schema with them translated. Messages of the engine (errors of a command) stay in English.
"""
from __future__ import annotations

import copy
import functools
import json
import os
from pathlib import Path

LANGUAGES = {"en": "English", "cs": "Čeština"}

CS = {
    # menus and actions of the main window
    "&File": "&Soubor", "&New": "&Nový", "&Open...": "&Otevřít...", "Open &Recent": "Otevřít &nedávný",
    "&Save": "&Uložit", "Save &As...": "Uložit &jako...", "&Import STEP...": "&Importovat STEP...", "E&xit": "&Konec",
    "&View": "&Zobrazení", "&Tools": "&Nástroje", "&Calculators...": "&Kalkulačky...", "&Language": "&Jazyk",
    "(none)": "(žádný)", "Clear list": "Vymazat seznam", "Screenshot (PNG)...": "Snímek obrazovky (PNG)...",
    "Results (CSV)...": "Výsledky (CSV)...", "Results (VTU, ParaView)...": "Výsledky (VTU, ParaView)...",
    # toolbars
    "Project": "Projekt", "New": "Nový", "Open": "Otevřít", "Save": "Uložit", "Import STEP": "Importovat STEP",
    "Add": "Přidat", "Mesh": "Síť", "Mesh all": "Síťovat vše", "Check": "Kontrola", "Solve": "Řešit", "Report": "Zpráva",
    "View": "Pohled", "Fit": "Celý model", "Iso": "Izometrie", "Probe": "Sonda", "Export": "Export", "Edges": "Hrany",
    "Undeformed": "Nedeformovaný", "Auto range": "Automatický rozsah", "Min/Max": "Min/Max", " Color ": " Barva ",
    "Add a material, selection, mesh, analysis, support, load, ...":
        "Přidat materiál, výběr, síť, analýzu, podporu, zatížení, ...",
    "Check the setup of the analysis (no solve)": "Zkontrolovat nastavení analýzy (bez řešení)",
    "Click a point of the model to read the result there": "Klikněte na bod modelu a přečtěte výsledek v něm",
    "Probe: click a point of the model to read the result there": "Sonda: klikněte na bod modelu a přečtěte výsledek v něm",
    "The field the surface is coloured with": "Pole, kterým se obarví povrch",
    "The load case, mode or combination that is shown": "Zobrazený zatěžovací stav, tvar nebo kombinace",
    "Number of colour bands (smooth = continuous)": "Počet barevných pásem (plynule = spojitě)",
    "Click a face to pick (Shift adds)": "Klikněte na plochu pro výběr (Shift přidá)",
    "Selection from the picked": "Výběr z vybraných", "Selection (from the picked faces)": "Výběr (z vybraných ploch)",
    "Faces": "Plochy", "Points": "Body", "Click an edge to pick (Shift adds)": "Klikněte na hranu pro výběr (Shift přidá)",
    "Click a point to pick (Shift adds)": "Klikněte na bod pro výběr (Shift přidá)",
    "What a click in the view picks: faces, geometry edges (curves) or geometry points":
        "Co vybere klik v pohledu: plochy, hrany geometrie (křivky) nebo body geometrie",
    "faces {items}": "plochy {items}", "edges {items}": "hrany {items}", "points {items}": "body {items}",
    "Picked: {what}": "Vybráno: {what}",
    "Mesh every named mesh of the project, one after the other": "Síťovat všechny pojmenované sítě projektu postupně",
    # docks and tabs
    "Model": "Model", "Inspector": "Vlastnosti", "Results": "Výsledky", "Plots": "Grafy", "Raw JSON": "JSON",
    "Setup": "Nastavení",
    # model tree
    "Geometry": "Geometrie", "Parts": "Díly", "Materials": "Materiály", "Selections": "Výběry",
    "Coordinate systems": "Souřadné systémy", "Meshes": "Sítě", "Analyses": "Analýzy", "Links": "Vazby",
    "Supports": "Podpory", "Connections": "Spoje", "Probes": "Sondy", "Load cases": "Zatěžovací stavy",
    "Edit...": "Upravit...", "Rename...": "Přejmenovat...", "Duplicate": "Duplikovat", "Delete": "Smazat",
    "Show": "Zobrazit", "Hide": "Skrýt", "Ignore (do not mesh or solve)": "Vynechat (nesíťovat ani neřešit)",
    # inspector, forms and dialogs
    "Apply": "Použít", "Revert": "Vrátit", "Cancel": "Zrušit", "Calculate": "Spočítat", "Browse...": "Procházet...",
    "Add a row": "Přidat řádek", "Remove the selected rows (or the last one)": "Odebrat vybrané řádky (nebo poslední)",
    "Edit material": "Upravit materiál", "Library:": "Knihovna:", "Use values": "Použít hodnoty", "Material...": "Materiál...",
    "Kind:": "Druh:", "File:": "Soubor:", "Calculation report": "Výpočtová zpráva", "Write report": "Zapsat zprávu",
    "Also write a PDF": "Zapsat také PDF", "Open the report when it is written": "Otevřít zprávu po zapsání",
    "Pictures of the setup and of the results": "Obrázky nastavení a výsledků", "(default)": "(výchozí)",
    "(not set)": "(nenastaveno)", "Analysis": "Analýza", "Coordinate system": "Souřadný systém",
    "Load case (a new one)": "Zatěžovací stav (nový)", "No result.": "Žádný výsledek.", "Play": "Přehrát", "Stop": "Zastavit",
    "Plot": "Graf", "Load factor": "Součinitel zatížení",
    "Reactions of the supports (N, N mm; heat flows W)": "Reakce podpor (N, N mm; tepelné toky W)",
    "Click a point on the model in probe mode.": "V režimu sondy klikněte na bod modelu.",
    # window: menus, toolbars and texts the code makes (templates with {values})
    "&Add": "&Přidat", "&Export": "&Export", "Part": "Díl", "Face": "Plocha", "Result": "Výsledek",
    "Show the supports, loads and connections of the analysis on the model": "Zobrazit na modelu podpory, zatížení a spoje analýzy",
    "deform x ": "deformace x ", "smooth": "plynule", "bands ": "pásma ", "min ": "min ", "max ": "max ",
    "Deformation scale: multiple of the automatic one (10 % of the model size); 0 = undeformed":
        "Měřítko deformace: násobek automatického (10 % velikosti modelu); 0 = nedeformovaný", "Load": "Zatížení", "Connection": "Spoj",
    "Calculator: {kind}": "Kalkulačka: {kind}", "Analytic Calculator": "Analytická kalkulačka",
    "Open FEAB Project": "Otevřít projekt FEAB", "Save FEAB Project": "Uložit projekt FEAB",
    "the new project": "nového projektu", "Save the changes of {name}?": "Uložit změny projektu {name}?", "Untitled": "Bez názvu",
    "Opened {path}": "Otevřeno: {path}", "New project": "Nový projekt", "Saved": "Uloženo", "Saved {path}": "Uloženo: {path}",
    "Geometry: {name}": "Geometrie: {name}", "Added material {name!r}": "Přidán materiál {name!r}",
    "Add or select an analysis first": "Nejdřív přidejte nebo vyberte analýzu", "Add an analysis first": "Nejdřív přidejte analýzu",
    "{n} note(s) on the setup of {name!r} (button Check)": "Poznámky k nastavení {name!r}: {n} (tlačítko Kontrola)",
    "There is no analysis to report": "Není žádná analýza pro zprávu",
    "Tick at least one analysis for the report": "Zaškrtněte do zprávy aspoň jednu analýzu",
    "Writing the report...": "Zapisuji zprávu...", "Report failed: {e}": "Zprávu se nepodařilo zapsat: {e}",
    "Report written: {path}": "Zpráva zapsána: {path}", " ({n} problem(s): {first})": " (problémy: {n}; první: {first})",
    "{job}: cancelled": "{job}: zrušeno", "Error: {e}": "Chyba: {e}", "{job}: done in {s:.1f} s": "{job}: hotovo za {s:.1f} s",
    "Pick faces in the view first (click, Shift adds)": "Nejdřív vyberte plochy v pohledu (klik, Shift přidá)",
    "Mesh '{name}'": "Síť '{name}'", "Mesh all ({n})": "Síťovat vše ({n})",
    "Mesh the active mesh {name!r} (select another mesh or analysis in the tree to change it)":
        "Vytvořit aktivní síť {name!r} (jinou zvolíte výběrem sítě nebo analýzy ve stromu)",
    "Setup markers: {e}": "Značky nastavení: {e}",
    "OUT OF DATE (the model changed after this result): ": "NEAKTUÁLNÍ (model se po tomto výsledku změnil): ",
    "Picked ({part}): {faces}": "Vybráno ({part}): {faces}", "Click a face to pick": "Klikněte na plochu",
    "Plane": "Rovina", "Cylinder": "Válec", "Cone": "Kužel", "Sphere": "Koule", "Torus": "Anuloid", "BSpline": "B-spline plocha",
    "The probe needs a solved analysis that is up to date": "Sonda potřebuje vyřešenou aktuální analýzu",
    "Probe: {e}": "Sonda: {e}", "Screenshot": "Snímek obrazovky", "Screenshot: {path}": "Snímek: {path}",
    "Solve the analysis first": "Nejdřív analýzu vyřešte", "Export results ({fmt})": "Export výsledků ({fmt})",
    "Exported {path}": "Exportováno: {path}",
    "{job} is still running.\nCancel it and close the window?": "{job} stále běží.\nZrušit a zavřít okno?",
    "Waiting for the current step to end, then the window closes...": "Čekám na konec aktuálního kroku, pak se okno zavře...",
    # background jobs
    "Meshing all {n} meshes": "Síťování všech sítí ({n})", "Meshing {name!r}": "Síťování {name!r}",
    "Solving {name!r}": "Řešení {name!r}", "Cancelling: {job}...": "Ruším: {job}...", "meshing": "síťování",
    "building the model": "sestavení modelu",
    # inspector "Fix the marked fields first.": "Nejdřív opravte označená pole.", "Added.": "Přidáno.", "Applied.": "Použito.",
    "Right-click for the menu: add a {what}.": "Pravým tlačítkem otevřete nabídku: přidat {what}.",
    "material": "materiál", "selection": "výběr", "csys": "souřadný systém", "coordinate system": "souřadný systém", "mesh": "síť",
    "analysis": "analýzu", "support": "podporu", "load": "zatížení", "connection": "spoj", "probe": "sondu",
    "load case": "zatěžovací stav", "part": "díl", "Loads": "Zatížení",
    "A STEP file must exist (a relative path is read from the folder of the project).":
        "Soubor STEP musí existovat (relativní cesta se čte ze složky projektu).",
    "Part {name}": "Díl {name}", "Material and, for a surface part, the shell thickness.": "Materiál a u plošného dílu tloušťka skořepiny.",
    "Surface parts of the shell analyses; 0 = not a shell": "Plošné díly skořepinových analýz; 0 = není skořepina",
    "Mesh surface in the wall, in units of the thickness: 0 mid, 0.5 top, -0.5 bottom":
        "Plocha sítě ve stěně v jednotkách tloušťky: 0 střed, 0.5 horní, -0.5 dolní",
    "Results of {name}": "Výsledky {name}", "Summary of the solved analysis.": "Souhrn vyřešené analýzy.",
    "Load case {name}": "Zatěžovací stav {name}",
    "Analysis {a}: {n} load(s): {kinds}. Rename it from the context menu of the tree.":
        "Analýza {a}: zatížení {n}: {kinds}. Přejmenujete ho v kontextové nabídce stromu.",
    "Link {name}": "Vazba {name}", "Analysis {a} takes the results of {source} as {name}.": "Analýza {a} přebírá výsledky {source} jako {name}.",
    "Material {name}": "Materiál {name}", "Rename it from the context menu of the tree.": "Přejmenujete ho v kontextové nabídce stromu.",
    "New material": "Nový materiál", "New selection": "Nový výběr", "Selection {name}": "Výběr {name}",
    "Faces, parts, a plane or a box; every given rule must hold.": "Plochy, díly, rovina nebo kvádr; platit musí každé zadané pravidlo.",
    "New coordinate system": "Nový souřadný systém", "Coordinate system {name}": "Souřadný systém {name}",
    "Origin, z axis and x axis (made normal to z). Cylindrical: r, theta, z about the z axis.":
        "Počátek, osa z a osa x (kolmá k z). Válcový: r, theta, z kolem osy z.",
    "New mesh": "Nová síť", "Mesh {name}": "Síť {name}", "Only the analyses on this mesh become out of date.": "Neaktuální budou jen analýzy na této síti.",
    "Named mesh of the analysis": "Pojmenovaná síť analýzy", "required before the solve": "povinné před řešením",
    "Analysis {name} ({type})": "Analýza {name} ({type})", "\nLinks: {links}": "\nVazby: {links}",
    "New analysis": "Nová analýza", "The settings come after it is added.": "Nastavení následuje po přidání.",
    "Analysis {name}": "Analýza {name}", ", load case {case}": ", zatěžovací stav {case}", "New {what}": "Nový prvek: {what}",
    "The analysis type {type} has no {what} features.": "Typ analýzy {type} nemá prvky typu {what}.",
    "New {what} ({analysis})": "Nový prvek: {what} ({analysis})",
    "Load case: an existing one or a new name": "Zatěžovací stav: existující nebo nový název",
    "Parameters": "Parametry", "Options": "Volby", "Other": "Ostatní", "Identification": "Identifikace", "Elastic": "Pružnost",
    "(required)": "(povinné)",
    # model tree
    "Name": "Název", "Kind": "Druh", "State": "Stav", "solved": "vyřešeno", "stale": "neaktuální", "error": "chyba",
    "incomplete": "neúplné", "meshed": "zasíťováno", "not meshed": "nezasíťováno", "ok": "ok", "shown": "zobrazen",
    "hidden": "skrytý", "ignored": "vynechán",
    "{n} box(es)": "kvádry: {n}", "Add {what}...": "Přidat {what}...", "load case {case!r} of {analysis!r}": "zatěžovací stav {case!r} analýzy {analysis!r}",
    "{what} {kind} of {analysis!r}": "{what} {kind} analýzy {analysis!r}", "load {kind} of case {case!r}": "zatížení {kind} stavu {case!r}",
    "Delete the {what}?": "Smazat {what}?", "Delete it with those anyway?": "Přesto smazat i s nimi?", "Rename": "Přejmenovat",
    "New name of the {what}:": "Nový název ({what}):",
    # results panel
    "Extremes": "Extrémy", "Reactions": "Reakce", "Safety": "Bezpečnost", "Modes": "Tvary", "Warnings": "Varování",
    "Warnings ({n})": "Varování ({n})", "Case": "Stav", "Field": "Pole", "Min": "Min", "Max": "Max", "Max at node": "Max v uzlu",
    "Max at time [s]": "Max v čase [s]", "Support": "Podpora", "Sum Fx / Q": "Součet Fx / Q", "Sum Fy": "Součet Fy",
    "Sum Fz": "Součet Fz", "Imbalance": "Nerovnováha", "Material": "Materiál", "Max von Mises [MPa]": "Max von Mises [MPa]",
    "Mode": "Tvar", "f [Hz] / factor": "f [Hz] / součinitel", "Rigid": "Tuhý", "Eff. mass x [%]": "Efekt. hmotnost x [%]",
    "Cum. x [%]": "Kumul. x [%]", "yes": "ano",
    "Equilibrium check: sum of the reactions and the imbalance of the free DOFs":
        "Kontrola rovnováhy: součet reakcí a nerovnováha volných stupňů volnosti",
    "Peak stresses at supports, sharp inner corners and point loads are singularities: they grow with the mesh refinement. "
    "Judge the safety on the stress away from them (hot spots / refined mesh).":
        "Špičková napětí u podpor, ostrých vnitřních rohů a osamělých sil jsou singularity: rostou se zjemněním sítě. "
        "Bezpečnost posuzujte podle napětí mimo ně (horká místa / zjemněná síť).",
    "{analysis}: {kind}, {n} case(s)": "{analysis}: {kind}, stavů: {n}", "EQUILIBRIUM CHECK FAILED in {cases}": "KONTROLA ROVNOVÁHY SELHALA: {cases}",
    "equilibrium ok": "rovnováha v pořádku", "stress above Re in {n} row(s)": "napětí nad Re v řádcích: {n}",
    "{n} warning(s)": "varování: {n}",
    # check, report, material, animation and plot dialogs
    "Check of the setup: {analysis}": "Kontrola nastavení: {analysis}",
    "Nothing to report: the setup looks complete.": "Nic k hlášení: nastavení vypadá úplné.",
    "{n} error": "{n} chyba", "{n} errors": "chyby: {n}", "{n} warning": "{n} varování", "{n} warnings": "varování: {n}",
    "{n} note": "{n} poznámka", "{n} notes": "poznámky: {n}", " - fix the errors before solving.": " - před řešením opravte chyby.",
    " - solve anyway?": " - přesto řešit?", "Level": "Úroveň", "Item": "Položka", "Message": "Zpráva", "Solve anyway": "Přesto řešit",
    "Add material": "Přidat materiál",
    "Fill the properties from the library material (the name is kept when editing)":
        "Vyplnit vlastnosti z materiálu knihovny (při úpravě zůstane název)",
    "Report file": "Soubor zprávy",
    "Analyses in the report (an analysis that is not solved is reported by its setup only):":
        "Analýzy ve zprávě (nevyřešená analýza je jen s nastavením):",
    "Fields for the pictures (none ticked: von Mises, |U| and the main field):":
        "Pole pro obrázky (nic nezaškrtnuto: von Mises, |U| a hlavní pole):",
    "Pictures for the first N cases:": "Obrázky prvních N stavů:", "Language:": "Jazyk:", "Title:": "Název:",
    "speed": "rychlost", "phase": "fáze", "log f": "log f",
}
CATALOGS = {"cs": CS}
_lang = "en"


def language() -> str:
    return _lang


def choose(setting: str | None = None) -> str:
    """The language to use: FEAB_LANG, else the saved setting, else English."""
    v = (os.environ.get("FEAB_LANG") or setting or "en").strip().lower()
    return v if v in LANGUAGES else "en"


@functools.lru_cache(maxsize=None)
def help_catalog(lang: str) -> dict[str, str]:
    """The translated help texts of the forms ({} for English or without the file)."""
    path = Path(__file__).parent / "data" / f"{lang}.json"
    if lang == "en" or not path.is_file():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def tr(text: str, **values) -> str:
    """The text in the language of the window (the text itself when it has no translation); `values` are put into the
    {placeholders} of the (translated) template."""
    if _lang != "en":
        text = CATALOGS.get(_lang, {}).get(text) or help_catalog(_lang).get(text, text)
    return text.format(**values) if values else text


def schema(s):
    """A copy of a schema with its descriptions and titles in the language of the window (the schema itself in English)."""
    if _lang == "en":
        return s

    def walk(v):
        if isinstance(v, dict):
            out = {k: (tr(x) if k in ("description", "title", "help") and isinstance(x, str) else walk(x)) for k, x in v.items()}
            if isinstance(v.get("description"), str):
                out["x-description-en"] = v["description"]          # the code may read the English text
            return out
        if isinstance(v, list):
            return [walk(x) for x in v]
        return v
    return walk(copy.deepcopy(s))


def translate(widget) -> None:
    """Translate a widget and everything under it (only texts that are keys of the catalog)."""
    from PySide6.QtWidgets import QAbstractButton, QDockWidget, QGroupBox, QLabel, QMenu, QTabWidget, QWidget
    if _lang == "en":
        return
    cat = CATALOGS[_lang]

    def one(w):
        if isinstance(w, (QAbstractButton, QLabel)) and w.text() in cat:
            w.setText(cat[w.text()])
        if isinstance(w, QGroupBox) and w.title() in cat:
            w.setTitle(cat[w.title()])
        if isinstance(w, (QDockWidget, QMenu)):
            if w.windowTitle() in cat:
                w.setWindowTitle(cat[w.windowTitle()])
            if isinstance(w, QMenu) and w.title() in cat:
                w.setTitle(cat[w.title()])
        if isinstance(w, QTabWidget):
            for i in range(w.count()):
                if w.tabText(i) in cat:
                    w.setTabText(i, cat[w.tabText(i)])
        if w.toolTip() in cat:
            w.setToolTip(cat[w.toolTip()])
        for a in w.actions():
            if a.text() in cat:
                a.setText(cat[a.text()])
            if a.toolTip() in cat:
                a.setToolTip(cat[a.toolTip()])
            m = a.menu()
            if m is not None and m.title() in cat:
                m.setTitle(cat[m.title()])
    one(widget)
    for w in widget.findChildren(QWidget):
        one(w)


def install(app, lang: str) -> None:
    """Set the language and translate every widget that is shown from now on."""
    global _lang
    _lang = lang if lang in LANGUAGES else "en"
    if _lang == "en":
        return
    from PySide6.QtCore import QEvent, QObject
    from PySide6.QtWidgets import QWidget

    class _Filter(QObject):
        def eventFilter(self, obj, ev):                       # noqa: N802 (Qt name)
            if ev.type() == QEvent.Type.Show and isinstance(obj, QWidget):
                translate(obj)
            return False
    app._feab_i18n = _Filter(app)                             # keep a reference
    app.installEventFilter(app._feab_i18n)
