"""Language of the window: English (the texts of the code) or Czech.

One catalog, one place: `install(app, lang)` puts an event filter on the application that translates every widget when
it is shown (menus and context menus when they open): action texts and tool tips, menu titles, labels, buttons, check
boxes, group boxes, dock and tab titles. A text is translated only when it is a key of the catalog, so a text that the
code sets later (a value, a name) stays as it is. Combo box items are NOT translated: the code reads their values.
The model tree translates its group titles itself (`tr`). The language: the environment variable FEAB_LANG (en | cs), else
the setting 'language' of the window (menu View > Language, from the next start), else English.
"""
from __future__ import annotations

import os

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
    "Selection from picked faces": "Výběr z vybraných ploch", "Selection (from the picked faces)": "Výběr (z vybraných ploch)",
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
}
CATALOGS = {"cs": CS}
_lang = "en"


def language() -> str:
    return _lang


def choose(setting: str | None = None) -> str:
    """The language to use: FEAB_LANG, else the saved setting, else English."""
    v = (os.environ.get("FEAB_LANG") or setting or "en").strip().lower()
    return v if v in LANGUAGES else "en"


def tr(text: str) -> str:
    """The text in the language of the window (the text itself when it has no translation)."""
    return CATALOGS.get(_lang, {}).get(text, text)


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
