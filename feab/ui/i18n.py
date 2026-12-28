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
`schema(s)` gives a schema with them translated. The names of the fields without a title and of the values of the combo boxes are
in `feab.ui.field_labels`, in both languages (`field_title`, `enum_title`, `columns`). Messages of the engine
(errors of a command) go through `problem(text)`: they are in `feab/ui/data/cs_errors.json`; one that is not there stays whole
in English.
"""
from __future__ import annotations

import contextlib
import copy
import functools
import json
import os
import re
from collections.abc import Callable, Iterator
from pathlib import Path

from feab import modules
from feab.ui import field_labels

LANGUAGES = {"en": "English", "cs": "Čeština"}

CS = {
    # menus and actions of the main window
    "&File": "&Soubor", "&New": "&Nový", "&Open...": "&Otevřít...", "Open &Recent": "Otevřít &nedávný",
    "&Save": "&Uložit", "Save &As...": "Uložit &jako...", "&Import STEP...": "&Importovat STEP...", "E&xit": "&Konec",
    "&View": "&Zobrazení", "&Tools": "&Nástroje", "&Calculators...": "&Kalkulačky...", "&Language": "&Jazyk",
    "&Theme": "&Motiv", "SolidWorks Light": "Světlý (SolidWorks)", "Graphite Dark": "Tmavý (Graphite)",
    "Analysis Schematic": "Schéma analýzy", "Assembly": "Sestava", "Calculators": "Kalkulačky",
    "Detach or dock this panel": "Odepnout nebo ukotvit tento panel",
    "No compatible link between {src} and {dst}": "Mezi {src} a {dst} není žádná kompatibilní vazba",
    "Link from": "Propojit z",
    "Linked {src} -> {dst} ({role})": "Propojeno {src} -> {dst} ({role})",
    "Duplicated {name}": "Duplikováno {name}",
    "Removed {name}": "Odstraněno {name}",
    "numbers separated by commas or semicolons": "čísla oddělená čárkou nebo středníkem",
    "names separated by commas": "názvy oddělené čárkou",
    "numbers, ranges: 3, 5, 8-12": "čísla, rozsahy: 3, 5, 8-12",
    "STEP": "STEP", "Selection": "Výběr", "CSYS": "Souř. sys.",
    "(none)": "(žádný)", "(not solved)": "(nevyřešeno)", "Clear list": "Vymazat seznam", "Screenshot (PNG)...": "Snímek obrazovky (PNG)...",
    "Results (CSV)...": "Výsledky (CSV)...", "Results (VTU, ParaView)...": "Výsledky (VTU, ParaView)...",
    # toolbars
    "Project": "Projekt", "New": "Nový", "Open": "Otevřít", "Save": "Uložit", "Import STEP": "Importovat STEP",
    "Add": "Přidat", "Mesh": "Síť", "Mesh all": "Síťovat vše", "Check": "Kontrola", "Solve": "Řešit", "Report": "Zpráva",
    "View": "Pohled", "Fit": "Celý model", "Iso": "Izometrie", "Probe": "Sonda", "Export": "Export", "Edges": "Hrany",
    "Undeformed": "Nedeformovaný", "Auto range": "Automatický rozsah", "Min/Max": "Min/Max",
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
    "What a click in the view picks: faces, geometry edges (curves) or geometry points. Elements: shows one element of the mesh.":
        "Co vybere kliknutí v pohledu: plochy, hrany (křivky) nebo body geometrie. Prvky: ukáže jeden prvek sítě.",
    # single elements of the mesh
    "Element": "Prvek", "Elements": "Prvky", "Node {n}": "Uzel {n}", "Element {n}": "Prvek {n}",
    "Click an element (Shift: the nearest node)": "Klikněte na prvek (Shift: nejbližší uzel)",
    "Show single elements of the mesh: click one in the model, or write the number of a node or an element":
        "Ukáže jednotlivé prvky sítě: klikněte na prvek v modelu, nebo napište číslo uzlu nebo prvku",
    "Find a &node or element...": "Najít &uzel nebo prvek...",
    "The number from a table of results or from the check of the setup": "Číslo z tabulky výsledků nebo z kontroly nastavení",
    "All elements that hold the node, or one of them": "Všechny prvky, které mají tento uzel, nebo jeden z nich",
    "all elements ({n})": "všechny prvky ({n})", "See-through model": "Průhledný model", "Zoom in": "Přiblížit",
    "Zoom to the shown elements; when they are on the far side, the model turns":
        "Přiblíží ukázané prvky; když jsou na odvrácené straně, model se natočí",
    "Its nodes: {items}": "Jeho uzly: {items}",
    "There is no mesh yet: mesh the model first.": "Síť ještě není: nejdřív vysíťujte model.",
    "The mesh has no node {n}.": "Síť nemá uzel {n}.", "The mesh has no element {n}.": "Síť nemá prvek {n}.",
    "Click an element in the model (Shift + click: the nearest node), or write a number here.":
        "Klikněte na prvek v modelu (Shift + klik: nejbližší uzel), nebo sem napište číslo.",
    "Node {n} at {xyz} mm": "Uzel {n} v bodě {xyz} mm", "part {name}": "díl {name}", "mean edge {size} mm": "průměrná hrana {size} mm",
    "shape {shape}, Jacobian ratio {jacobian} (1 = perfect, below 0.1 poor)":
        "tvar {shape}, poměr Jacobiánů {jacobian} (1 = ideální, pod 0,1 špatný)",
    "Worst element": "Nejhorší prvek",
    "The element with the worst shape in the mesh; the next click shows the next worst one":
        "Prvek s nejhorším tvarem v síti; další kliknutí ukáže další nejhorší",
    "elements {items}": "prvky {items}", "no element holds this node": "tento uzel nemá žádný prvek",
    "{title} at its nodes: {lo} to {hi}": "{title} v jeho uzlech: {lo} až {hi}",
    "Places in the model": "Místa v modelu", "Show it in the model": "Ukázat v modelu",
    "Click a row to show its node or element in the model; a double-click zooms to it.":
        "Kliknutí na řádek ukáže jeho uzel nebo prvek v modelu, dvojklik ho přiblíží.",
    "The tab {tab} lists the nodes or elements; a click on a row shows it in the model.":
        "Uzly nebo prvky jsou v záložce {tab}; kliknutí na řádek je ukáže v modelu.",
    "The model shows another mesh than the one of this table: run the tool again.":
        "V modelu je jiná síť než ta, ke které patří tato tabulka: spusťte nástroj znovu.",
    "Show the worst element in the model": "Ukázat nejhorší prvek v modelu",
    "Close this window and zoom to the element: the one of the chosen row, else the first one":
        "Zavře toto okno a přiblíží prvek: ten z vybraného řádku, jinak první",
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
    "Mesh quality": "Kvalita sítě", "Jacobian ratio": "Poměr Jacobiánů",
    "Show the supports, loads and connections of the analysis on the model": "Zobrazit na modelu podpory, zatížení a spoje analýzy",
    "deform x ": "deformace x ", "smooth": "plynule", "bands ": "pásma ", "min ": "min ", "max ": "max ",
    "Deformation scale: multiple of the automatic one (10 % of the model size); 0 = undeformed":
        "Měřítko deformace: násobek automatického (10 % velikosti modelu); 0 = nedeformovaný", "Load": "Zatížení", "Connection": "Spoj",
    "Analytic Calculator": "Analytická kalkulačka",
    "Open FEAB Project": "Otevřít projekt FEAB", "Save FEAB Project": "Uložit projekt FEAB",
    "the new project": "nového projektu", "Save the changes of {name}?": "Uložit změny projektu {name}?", "Untitled": "Bez názvu",
    "Opened {path}": "Otevřeno: {path}", "New project": "Nový projekt", "Saved": "Uloženo", "Saved {path}": "Uloženo: {path}",
    "Element size {size:g} mm by the shape of the model; it can be changed on the page Mesh":
        "Velikost prvků {size:g} mm podle tvaru modelu; změníte ji na stránce Síť",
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
    "Picked ({part}): {faces}": "Vybráno ({part}): {faces}",
    "Plane": "Rovina", "Cylinder": "Válec", "Cone": "Kužel", "Sphere": "Koule", "Torus": "Anuloid", "BSpline": "B-spline plocha",
    "The probe needs a solved analysis that is up to date": "Sonda potřebuje vyřešenou aktuální analýzu",
    "Probe: {e}": "Sonda: {e}", "Screenshot": "Snímek obrazovky", "Screenshot: {path}": "Snímek: {path}",
    "Solve the analysis first": "Nejdřív analýzu vyřešte", "Export results ({fmt})": "Export výsledků ({fmt})",
    "Exported {path}": "Exportováno: {path}",
    "Replace &Geometry (STEP)...": "Nahradit &geometrii (STEP)...",
    "&Pack for Another Computer...": "&Zabalit pro jiný počítač...", "Save Res&ults...": "Uložit &výsledky...",
    "&Load Results...": "&Načíst výsledky...", "Pack for Another Computer": "Zabalit pro jiný počítač",
    "Save Results": "Uložit výsledky", "Load Results": "Načíst výsledky", "Load it anyway?": "Přesto načíst?",
    "Replace {path}?": "Nahradit {path}?",
    "solve again (their mesh was replaced by the loaded one): {names}":
        "spočítat znovu (jejich síť nahradila načtená): {names}",
    "Saved results {path}": "Výsledky uloženy: {path}",
    "Results file not loaded: {error}": "Soubor výsledků nenačten: {error}",
    "Loaded results: {names}": "Načtené výsledky: {names}",
    "not taken (the project changed since the solve): {names}": "nepřevzato (projekt se od výpočtu změnil): {names}",
    "Packed {path}.\n\nOn the other computer:\n  python -m feab run {name} --save-results\n\nPut the file {results} "
    "it writes beside this project: it is loaded when the project opens (or File > Load Results).":
        "Zabaleno: {path}.\n\nNa druhém počítači:\n  python -m feab run {name} --save-results\n\nSoubor {results}, který "
        "výpočet zapíše, dejte vedle tohoto projektu: načte se při otevření projektu (nebo Soubor > Načíst výsledky).",
    "Replace Geometry (STEP)": "Nahradit geometrii (STEP)",
    "Geometry replaced: {name}": "Geometrie nahrazena: {name}",
    "Section": "Řez",
    "Measure": "Měřit",
    "Click two points on the model to measure distance": "Klikněte na dva body modelu pro změření vzdálenosti",
    "Measure: click two points on the model": "Měření: klikněte na dva body modelu",
    "Distance: {d:.3f} mm (dx={dx:.3f}, dy={dy:.3f}, dz={dz:.3f})": "Vzdálenost: {d:.3f} mm (dx={dx:.3f}, dy={dy:.3f}, dz={dz:.3f})",
    "Cut the 3D view with a section plane": "Rozříznout 3D pohled rovinou řezu",
    "Section plane:": "Rovina řezu:",
    "Flip": "Otočit",
    "&Post-processing": "&Zpracování výsledků",
    "&Assessments": "&Posudky",
    "&Verification && Study": "&Ověření a studie",
    "Path & Stress Linearization": "Dráha a linearizace napětí",
    "Section Force": "Řezová síla",
    "Error Estimate (Zienkiewicz-Zhu)": "Odhad chyby (Zienkiewicz-Zhu)",
    "Plasticity (Neuber / Glinka)": "Plasticita (Neuber / Glinka)",
    "Load Combinations (EN 1990)": "Kombinace zatížení (EN 1990)",
    "Envelope": "Obálka",
    
    "Bolt Assessment (VDI 2230)": "Posouzení šroubů (VDI 2230)",
    
    "Weld Assessment (EN 1993)": "Posouzení svarů (EN 1993)",
    "Steel Check (EN 1993-1-1)": "Posouzení prutů (EN 1993-1-1)",
    "Sine Assessment": "Sinusové vyhodnocení",
    "Cross-check (CalculiX)": "Křížová kontrola (CalculiX)",
    "Verification Gate (NAFEMS)": "Ověřovací brána (NAFEMS)",
    "Mesh Convergence": "Konvergence sítě",
    "Refine Hot Spots": "Zjemnit horká místa",
    "Parametric Study": "Parametrická studie",
    "{item}: the changes are not applied, they wait in the form":
        "{item}: změny nejsou použity, čekají ve formuláři",
    "Added. Faces picked now are for the next selection; click this one in the tree to change it.":
        "Přidáno. Plochy označené teď patří dalšímu výběru; tento změníte, když na něj kliknete ve stromu.",
    "These changes are not applied yet.":
        "Tyto změny ještě nejsou použity.",
    "the changes in the panel Properties are not applied: the solve does not use them":
        "změny v panelu Vlastnosti nejsou použity: výpočet s nimi nepočítá",
    "The results of {names} are not saved. Save them to a results file?":
        "Výsledky {names} nejsou uložené. Uložit je do souboru výsledků?",
    "stresses of {part} alone, the picture shows the mean at the interface":
        "napětí samotného dílu {part}, obrázek ukazuje na styku průměr",
    "link {role!r} of {analysis!r}":
        "vazba {role!r} analýzy {analysis!r}",
    "cancelled":
        "zrušeno",
    "Running. The progress and the button Cancel are at the bottom of the main window.":
        "Počítá se. Průběh a tlačítko Zrušit jsou dole v hlavním okně.",
    "Another job is running, wait for its end.":
        "Běží jiná úloha, počkejte na její konec.",
    "Default material":
        "Výchozí materiál",
    "The material of every part without a material of its own":
        "Materiál každého dílu, který nemá vlastní",
    "The default material. A part has its own material on its page.":
        "Výchozí materiál. Vlastní materiál dílu je na jeho stránce.",
    "Export CalculiX input...":
        "Exportovat vstup CalculiX...",
    "Import CalculiX result...":
        "Načíst výsledek CalculiX...",
    "The CalculiX input file to write (relative = the folder of the project).":
        "Vstupní soubor CalculiX, který se zapíše (relativně = složka projektu).",
    "The CalculiX result file (.frd, the .dat beside it). It replaces the result of the analysis.":
        "Soubor výsledků CalculiX (.frd, vedle něj .dat). Nahradí výsledek analýzy.",
    "Check the nodes":
        "Zkontrolovat uzly",
    "Compare the coordinates of the file with the mesh of the analysis.":
        "Porovnat souřadnice v souboru se sítí analýzy.",
    "No parameters required — click Run.": "Bez parametrů — klikněte na Spustit.",
    "All standards": "Všechny normy", "EN and others": "EN a ostatní", "ČSN (Czech steels with states)": "ČSN (oceli se stavy)",
    "ČSN: each steel with its states of heat treatment (.1 normalized, .3 soft annealed, .6 quenched and tempered ...)":
        "ČSN: každá ocel se svými stavy tepelného zpracování (.1 normalizačně žíháno, .3 žíháno naměkko, .6 zušlechtěno ...)",
    "Use": "Použití", "Weldability": "Svařitelnost", "States of the steel (supplementary number of ČSN)":
        "Stavy oceli (doplňkové číslo ČSN)", "Nearest EN grade in the library": "Nejbližší jakost EN v knihovně",
    "Tool steel": "Nástrojové oceli",
    "Help": "Nápověda", "Overview": "Přehled", "Close": "Zavřít", "Rank": "Pořadí", "Node": "Uzel",
    "x, y, z [mm]": "x, y, z [mm]", "Share of the extreme": "Podíl z extrému", "Governing case": "Rozhodující stav",
    "Passed": "Vyhověl", "Point": "Bod", "Help: tools": "Nápověda: nástroje",
    "Show or hide the help of this tool: what it does, the fields, how to read the result":
        "Ukázat nebo skrýt nápovědu k nástroji: co dělá, význam polí, jak číst výsledek",
    "The project has no analysis yet. Add and solve an analysis first.":
        "Projekt zatím nemá žádnou analýzu. Nejdřív analýzu přidejte a vyřešte.",
    "&Help": "&Nápověda", "&Tools...": "&Nástroje...", "&User guide": "&Uživatelská příručka",
    "&Material library (ČSN, EN ...)": "&Knihovna materiálů (ČSN, EN ...)", "&Methods and theory": "&Metody a teorie",
    "The documentation is not installed: {path}": "Dokumentace není nainstalovaná: {path}",
    "Run": "Spustit",
    "Table": "Tabulka",
    "Shells": "Skořepiny",
    "2D sections": "2D řezy",
    "&Model Setup": "&Nastavení modelu",
    "Add Combination...": "Přidat kombinaci...",
    "Remove Combination...": "Odebrat kombinaci...",
    "Set Case Category...": "Kategorie zatěžovacího stavu...",
    "Shell Layup (PCOMP)...": "Skladba skořepiny (PCOMP)...",
    "Frame Editor (Nodes & Members)...": "Editor prutů (uzly a pruty)...",
    "Hot Spots": "Horká místa",
    "Reproducibility Info": "Reprodukovatelnost a verze",
    "Solver Memory Budget...": "Paměťový limit řešiče...",
    
    
    
    "&Edit": "&Úpravy",
    "&Undo": "&Zpět",
    "&Redo": "&Znovu",
    "Undo": "Zpět",
    "Redo": "Znovu",
    "Part:": "Díl:",
    "Reference X:": "Referenční X:",
    "Thickness [mm]": "Tloušťka [mm]",
    "rpm": "ot/min", "Angle [°]": "Úhel [°]", "DIN (old)": "DIN (starší)",
    "Add ply": "Přidat vrstvu",
    "Remove ply": "Odebrat vrstvu",
    "Nodes": "Uzly",
    "Add node": "Přidat uzel",
    "Remove": "Odebrat",
    "Sections": "Průřezy",
    "EN Profile": "EN profil",
    "Shape": "Tvar",
    "Dimensions (JSON)": "Rozměry (JSON)",
    "Truss = axial force only (hinged ends, no torsion)": "Táhlo a vzpěra přenáší jen osovou sílu (klouby na koncích, bez krutu)",
    "Add section": "Přidat průřez",
    "Members": "Pruty",
    "Start": "Začátek",
    "End": "Konec",
    "Add member": "Přidat prut",
    "{job} is still running.\nCancel it and close the window?": "{job} stále běží.\nZrušit a zavřít okno?",
    "Waiting for the current step to end, then the window closes...": "Čekám na konec aktuálního kroku, pak se okno zavře...",
    # background jobs
    "Meshing all {n} meshes": "Síťování všech sítí ({n})", "Meshing {name!r}": "Síťování {name!r}",
    "Solving {name!r}": "Řešení {name!r}", "Cancelling: {job}...": "Ruším: {job}...", "meshing": "síťování",
    "building the model": "sestavení modelu", "reading the geometry": "načítání geometrie", "edges": "hrany",
    "reading the file": "čtení souboru", "joining the parts that touch": "spojování dílů, které se dotýkají",
    "drawing the faces": "kreslení ploch", "table of the faces": "tabulka ploch",
    "surfaces": "plochy", "volume": "objem", "improving the elements": "zlepšování prvků", "mid-side nodes": "středové uzly prvků",
    "check of the elements": "kontrola prvků", "saving the mesh": "uložení sítě", "No analysis yet.": "Zatím žádná analýza.",
    # inspector
    "Fix the marked fields first.": "Nejdřív opravte označená pole.", "Added.": "Přidáno.", "Applied.": "Použito.",
    "Right-click it in the tree: {action}": "Klikněte na skupinu ve stromu pravým tlačítkem: {action}",
    "material": "materiál", "selection": "výběr", "csys": "souřadný systém", "coordinate system": "souřadný systém", "mesh": "síť",
    "analysis": "analýza", "support": "podpora", "load": "zatížení", "connection": "spoj", "probe": "sonda",
    "load case": "zatěžovací stav", "part": "díl", "Loads": "Zatížení",
    "warning": "varování", "note": "poznámka", "setting": "nastavení", "link": "propojení", "materials": "materiály", "geometry": "geometrie", "frame": "rám",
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
    "Link: {name}": "Vazba: {name}",
    "Analysis {a} takes the results of {source} ({name}).": "Analýza {a} přebírá výsledky analýzy {source} ({name}).",
    "Material {name}": "Materiál {name}", "Rename it from the context menu of the tree.": "Přejmenujete ho v kontextové nabídce stromu.",
    "New material": "Nový materiál", "New selection": "Nový výběr", "Selection {name}": "Výběr {name}",
    "Faces, parts, a plane or a box; every given rule must hold.": "Plochy, díly, rovina nebo kvádr; platit musí každé zadané pravidlo.",
    "New coordinate system": "Nový souřadný systém", "Coordinate system {name}": "Souřadný systém {name}",
    "Origin, z axis and x axis (made normal to z). Cylindrical: r, θ, z about the z axis.":
        "Počátek, osa z a osa x (kolmá k z). Válcový: r, θ, z kolem osy z.",
    "Attach to the picked ({n})": "Přichytit k označenému ({n})",
    "Reading the geometry": "Načítání geometrie",
    "Quality (fineness)": "Kvalita (jemnost)", "own values": "vlastní hodnoty", "Roughly {n} elements.": "Zhruba {n} prvků.",
    "Fills the element size and the values that go with it by the walls and the round shapes of the model. You can change them below.":
        "Vyplní velikost prvku a hodnoty, které k ní patří, podle stěn a oblých tvarů modelu. Níže je můžete změnit.",
    "The view shows the mesh now: its smoothness follows the mesh settings": "Pohled teď ukazuje síť: její hladkost určuje nastavení sítě",
    "Takes the origin and the axes from the faces, edges and points picked in the model":
        "Převezme počátek a osy z ploch, hran a bodů označených v modelu",
    "Click a flat face, a hole, an edge or a point in the model (Shift adds more), then the button. The first face or edge gives the z axis, the next one the x axis, a point the origin.":
        "Klikněte v modelu na rovnou plochu, díru, hranu nebo bod (Shift přidá další) a pak na tlačítko. První plocha nebo hrana určí osu z, další osu x, bod určí počátek.",
    "Origin: {origin}. Axis z: {z}. Axis x: {x}.": "Počátek: {origin}. Osa z: {z}. Osa x: {x}.",
    "the picked point": "označený bod",
    "where the axis meets the flat face": "průsečík osy s rovnou plochou",
    "the corner of the three faces": "roh tří ploch",
    "centre of the circle": "střed kružnice",
    "middle of the axis": "střed délky osy",
    "centre of the sphere": "střed koule",
    "centre of the face": "těžiště plochy",
    "middle of the edge": "střed hrany",
    "normal to the face": "kolmo k ploše",
    "axis of the round face": "osa válcové plochy",
    "axis of the circle": "osa kružnice",
    "along the edge": "podél hrany",
    "normal to the plane of the three points": "kolmo k rovině tří bodů",
    "unchanged": "beze změny",
    "normal to the other face": "kolmo k druhé ploše",
    "axis of the other round face": "osa druhé válcové plochy",
    "axis of the other circle": "osa druhé kružnice",
    "towards the other point": "směrem k druhému bodu",
    "towards the other centre": "směrem k druhému středu",
    "along an edge of the face": "podél hrany plochy",
    "nearest to the global x axis": "nejblíž globální ose x",
    "nearest to the global y axis": "nejblíž globální ose y",
    "nearest to the global z axis": "nejblíž globální ose z",
    "nothing is picked in the model": "v modelu není nic označeno",
    "New mesh": "Nová síť", "Mesh {name}": "Síť {name}", "Only the analyses on this mesh become out of date.": "Neaktuální budou jen analýzy na této síti.",
    "Named mesh of the analysis": "Pojmenovaná síť analýzy", "required before the solve": "povinné před řešením",
    "Analysis {name} ({type})": "Analýza {name} ({type})", "\nLinks: {links}": "\nVazby: {links}",
    "New analysis": "Nová analýza", "The settings come after it is added.": "Nastavení následuje po přidání.",
    "Analysis {name}": "Analýza {name}", ", load case {case}": ", zatěžovací stav {case}",
    "New support": "Nová podpora", "New load": "Nové zatížení", "New connection": "Nový spoj", "New probe": "Nová sonda",
    "The analysis type {type} takes none of: {what}.": "Typ analýzy {type} nepřijímá: {what}.",
    "Probes record a quantity over time or frequency; the analysis type {type} has no such results. A value at a point of its results "
    "shows the button Probe over the model.":
        "Sondy zaznamenávají veličinu v čase nebo podle frekvence; analýza typu {type} takové výsledky nemá. Hodnotu v bodě jejích "
        "výsledků ukáže tlačítko Sonda nad modelem.",
    "The name under which the other pages and the results show it.": "Název, pod kterým ji ukazují ostatní stránky a výsledky.",
    "(default: {name})": "(výchozí: {name})",
    "The material of this part; empty = the default material (page Parts)":
        "Materiál tohoto dílu; prázdné = výchozí materiál (stránka Díly)",
    "The mesh whose settings the form takes over.": "Síť, jejíž nastavení formulář převezme.",
    "What is calculated. The type of an analysis cannot be changed later.": "Co se počítá. Typ analýzy už později nejde změnit.",
    "Load case: an existing one or a new name": "Zatěžovací stav: existující nebo nový název",
    "Parameters": "Parametry", "Other": "Ostatní", "Elastic": "Pružnost",
    "Peaks": "Špičky", "No cut": "Neořezávat", "Cut 0.1 % peaks": "Oříznout 0,1 % špiček", "Cut 0.5 % peaks": "Oříznout 0,5 % špiček",
    "Cut 1 % peaks": "Oříznout 1 % špiček", "Cut 2 % peaks": "Oříznout 2 % špiček", "Cut 5 % peaks": "Oříznout 5 % špiček",
    "Reverse": "Obrátit", "Grey outside": "Mimo rozsah šedě",
    "Colour map upside down (high values blue)": "Barevná škála obráceně (vysoké hodnoty modře)",
    "Values above or below the colour range grey (else the end colours)":
        "Hodnoty nad a pod rozsahem škály šedě (jinak krajní barvy)",
    "Lower end of the colour scale within the data range": "Dolní mez barevné škály v rozsahu dat",
    "Upper end of the colour scale within the data range (pull down to see past a peak)":
        "Horní mez barevné škály v rozsahu dat (stažením dolů uvidíte rozložení pod špičkou)",
    "Automatic range without the highest (and lowest) values: singular peaks at corners, point loads and supports turn grey and the rest gets the whole colour scale":
        "Automatický rozsah bez nejvyšších (a nejnižších) hodnot: singulární špičky v rozích, u bodových sil a podpor zešednou a zbytek dostane celou barevnou škálu",
    "&Materials": "&Materiály", "Material &library...": "&Knihovna materiálů...", "&Compare standards...": "&Srovnání norem...",
    "&New material...": "&Nový materiál...", "Material library": "Knihovna materiálů",
    "Search: name, W.Nr., ASTM, ČSN, JIS ...": "Hledat: název, W.Nr., ASTM, ČSN, JIS ...", "All groups": "Všechny skupiny",
    "Group": "Skupina", "Details": "Podrobnosti", "Add to project": "Přidat do projektu",
    "Ctrl or Shift + click chooses more materials to compare.": "Ctrl nebo Shift + klik vybere víc materiálů ke srovnání.",
    "Designation by standard": "Označení podle norem", "Properties": "Vlastnosti",
    "Re / Rm by the standard of the grade": "Re / Rm podle normy dané jakosti", "Standard": "Norma", "Source": "Zdroj",
    "Typical values for a first design; the equivalent grades are approximate: check the standard.":
        "Typické hodnoty pro první návrh; ekvivalentní jakosti jsou přibližné: ověřte je v normě.",
    "Density": "Hustota", "Thermal": "Tepelné vlastnosti", "Fatigue S-N curve": "Únava – Wöhlerova křivka",
    "Fatigue strain-life": "Únava – deformační přístup", "Hyperelasticity": "Hyperelasticita", "Creep": "Tečení",
    "Orthotropic": "Ortotropie", "Ply strength": "Pevnost vrstvy", "(choose a material)": "(vyberte materiál)",
    "Temperature dependence": "Teplotní závislost", "Temperature table": "Teplotní tabulka",
    "(required)": "(povinné)",
    # model tree
    "Name": "Název", "Kind": "Druh", "State": "Stav", "solved": "vyřešeno", "stale": "neaktuální", "error": "chyba",
    "incomplete": "neúplné", "meshed": "zasíťováno", "not meshed": "nezasíťováno", "ok": "ok", "shown": "zobrazen",
    "hidden": "skrytý", "ignored": "vynechán",
    "{n} box(es)": "kvádry: {n}",
    "Add material...": "Přidat materiál...", "Add selection...": "Přidat výběr...", "Add mesh...": "Přidat síť...",
    "Add coordinate system...": "Přidat souřadný systém...", "Add analysis...": "Přidat analýzu...", "Add support...": "Přidat podporu...",
    "Add load...": "Přidat zatížení...", "Add connection...": "Přidat spoj...", "Add probe...": "Přidat sondu...",
    "load case {case!r} of {analysis!r}": "zatěžovací stav {case!r} analýzy {analysis!r}",
    '"{kind}" of {analysis!r}': "„{kind}“ analýzy {analysis!r}", '"{kind}" of the case {case!r}': "„{kind}“ stavu {case!r}",
    "Delete the {what}?": "Smazat: {what}?", "Delete it with those anyway?": "Přesto smazat i s nimi?", "Rename": "Přejmenovat",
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
    "equilibrium ok": "rovnováha v pořádku", "equilibrium not checked": "rovnováha nekontrolována", "stress above Re in {n} row(s)": "napětí nad Re v řádcích: {n}",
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
    # legend colour maps, the animation bar and its export, the load path table
    "Rainbow": "Duha", "Jet": "Jet", "Turbo": "Turbo", "Viridis": "Viridis", "Blue-white-red": "Modrá-bílá-červená",
    "Grey": "Šedá", "Colour map of the legend": "Barevná škála legendy", "Legend": "Legenda",
    "Colour scale symmetric about 0 (signed fields: stress components, mode shapes)":
        "Barevná škála souměrná kolem 0 (pole se znaménkem: složky napětí, vlastní tvary)",
    "state": "stav", "step": "krok", "First step": "První krok", "Step back": "Krok zpět", "Step forward": "Krok vpřed",
    "Last step": "Poslední krok", "Repeat (off: stop at the last step)": "Opakovat (vypnuto: zastavit na posledním kroku)",
    "Export the animation (GIF or PNG frames)": "Exportovat animaci (GIF nebo snímky PNG)",
    "The shown result cannot be animated": "Zobrazený výsledek nelze animovat", "Export animation": "Export animace",
    "Animated GIF (*.gif);;PNG frames (*.png)": "Animovaný GIF (*.gif);;Snímky PNG (*.png)",
    "Animation: {path} ({n} frames)": "Animace: {path} ({n} snímků)", "Animation (GIF)...": "Animace (GIF)...",
    "Load path": "Zatěžovací dráha", "Max |u| [mm]": "Max |u| [mm]", "Negative pivots": "Záporné pivoty",
    "Limit point": "Mezní bod", "Step": "Krok", "Load case": "Zatěžovací stav", "Increments": "Přírůstky",
    "Iterations": "Iterace", "Cutbacks": "Zkrácení kroku", "maximum": "maximum", "minimum": "minimum",
    # the ribbon (labels, group captions, why a tool is greyed)
    "Tools": "Nástroje", "Hot spots": "Horká místa", "Path": "Dráha", "Section force": "Řezová síla", "Refine": "Zjemnit",
    "Error": "Chyba", "Convergence": "Konvergence", "Assess": "Posudky", "Plasticity": "Plasticita",
    "EN 1990": "EN 1990", "Bolts": "Šrouby", "Welds": "Svary", "Steel": "Ocel", "Cross-section": "Průřez", "Sine": "Sinus", "Output": "Výstup",
    "Animation": "Animace", "CSV": "CSV", "VTU": "VTU", "PNG": "PNG",
    "Needs a {kinds} result (this one: {kind})": "Potřebuje výsledek {kinds} (tento: {kind})",
    "Wait for the running job": "Počkejte na dokončení běžící úlohy",
    # the result display panel
    "Result display": "Zobrazení výsledku", "Axes": "Osy", "Global": "Globální", "Deformation": "Deformace",
    "Colour scale": "Barevná škála", "Value filter": "Filtr hodnot", "Surface only": "Jen povrch",
    "Components of displacements and stresses also in the axes of a coordinate system":
        "Složky posuvů a napětí také v osách souřadného systému",
    "Range and min / max of the surface nodes only (what can be seen)": "Rozsah a min / max jen z uzlů povrchu (co je vidět)",
    "Right": "Vpravo", "Left": "Vlevo", "Hidden": "Skrytá", "Where the legend stands in the view": "Kde je legenda v pohledu",
    "Show only from": "Zobrazit jen od", "Draw only the surface that reaches into the value range":
        "Kreslit jen povrch, který zasahuje do rozsahu hodnot", "to ": "do ", "Reset": "Obnovit výchozí", "&Camera": "&Kamera", "View along X": "Pohled ve směru X",
    "View along Y": "Pohled ve směru Y", "View along Z": "Pohled ve směru Z", "Isometric view": "Izometrický pohled",
    "Look straight at the plane {plane}; click again to see the other side": "Pohled kolmo na rovinu {plane}; dalším kliknutím z druhé strany",
    "Look along the axis {axis}; click again to see the other side": "Pohled ve směru osy {axis}; dalším kliknutím z druhé strany",
    "Compare": "Porovnat", "Compare with": "Porovnat s",
    "A second view beside this one: another analysis or case, the same camera and colours":
        "Druhý pohled vedle tohoto: jiná analýza nebo stav, stejná kamera a barvy",
    "The solved analysis shown beside the main view": "Vyřešená analýza zobrazená vedle hlavního pohledu",
    "&Icon size": "&Velikost ikon", "Small": "Malé", "Medium": "Střední", "Large": "Velké",
    "curve: a table needs at least one (time, factor) point": "Časová křivka: tabulka potřebuje aspoň jeden bod (čas, součinitel)",
    "curve: the times of the table must increase": "Časová křivka: časy v tabulce musí růst",
    "curve: the times of a repeated table lie between 0 and the period":
        "Časová křivka: časy opakované tabulky musí ležet mezi 0 a periodou",
    "curve: a ramp needs a positive duration": "Časová křivka: náběh potřebuje kladné trvání",
    "curve: a half_sine needs a positive duration": "Časová křivka: půlsinus potřebuje kladné trvání",
    "curve: a sine needs a positive frequency": "Časová křivka: sinus potřebuje kladnou frekvenci",
    "0 = no limit": "0 = bez omezení", "0 = off": "0 = vypnuto",
    "Advanced settings": "Rozšířené nastavení", "Advanced settings (changed: {n})": "Rozšířené nastavení (změněno: {n})",
    "Load steps": "Kroky zatížení", "Limit load and imperfection": "Mezní zatížení a imperfekce",
    "Accuracy and speed": "Přesnost a rychlost", "Preload case": "Stav předpětí",
    "Smaller increments help a calculation that does not converge.": "Menší přírůstky pomohou výpočtu, který nekonverguje.",
    "Shape and mass of the bolt": "Tvar a hmotnost šroubu", "Checks of the joint": "Kontroly spoje",
    "Limits that the bolt assessment checks after the calculation.": "Meze, které po výpočtu kontroluje posouzení šroubů.",
    "Root and contact of the weld": "Kořen a kontakt svaru", "Strength and factors": "Pevnost a součinitele",
    "Empty strengths come from the materials of the two parts.": "Prázdné pevnosti se berou z materiálů obou dílů.",
    "Buckling mode and partial factor": "Tvar vybočení a dílčí součinitel", "Shear deformation": "Smyková deformace",
    "Tetmajer": "Tetmajer", "Dimensions of the joint": "Rozměry spoje", "Materials and thread": "Materiály a závit",
    "Friction and tightening": "Tření a utahování", "More loads": "Další zatížení",
    "Safety factors and Eurocode": "Bezpečnosti a Eurokód", "Position of the load": "Poloha zatížení",
    "Material and list of points": "Materiál a seznam bodů",
    "Finer mesh in places": "Jemnější síť jen někde",
    "Shape of the elements": "Tvar prvků", "Part of the model and cracks": "Část modelu a trhliny",
    "Mesher (for experts)": "Síťovací program (pro odborníky)",
    "Smaller elements give a more accurate result and a longer calculation. For a first run take 1/3 to 1/2 of the thinnest wall.":
        "Menší prvky dají přesnější výsledek, ale delší výpočet. Pro první výpočet stačí 1/3 až 1/2 nejtenčí stěny.",
    "Smaller elements only where the stress concentrates: holes, fillets, notches. The rest keeps the element size above.":
        "Menší prvky jen tam, kde se soustřeďuje napětí: díry, zaoblení, vruby. Jinde platí velikost prvku nastavená nahoře.",
    "The default (tet10) fits every solid.": "Výchozí typ (tet10) se hodí pro každé těleso.",
    "Only for special tasks: a mesh of a detail, a load on a part of a face, fracture mechanics.":
        "Jen pro zvláštní úlohy: síť detailu, zatížení na části plochy, lomová mechanika.",
    "Leave these settings as they are. Change them only when the meshing fails or takes too long.":
        "Tato nastavení nechte, jak jsou. Měňte je, jen když síťování selže nebo trvá moc dlouho.",
    "Use the picked ({n})": "Použít označené ({n})", "Click to add a row": "Klikněte pro přidání řádku",
    "Makes a selection of the faces, edges and points picked in the model and uses it here":
        "Vytvoří výběr z ploch, hran a bodů označených v modelu a použije ho tady",
    "No selection yet. Click a face in the model (Shift adds more), then the button.":
        "Zatím žádný výběr. Klikněte na plochu v modelu (Shift přidá další) a pak na tlačítko.",
    "Added selection {name!r}": "Přidán výběr {name!r}", "Set": "Zadat",
    "Face {ids}": "Plocha {ids}", "Faces {ids}": "Plochy {ids}", "Edge {ids}": "Hrana {ids}", "Edges {ids}": "Hrany {ids}",
    "Point {ids}": "Bod {ids}", "Points {ids}": "Body {ids}",
    "Set (only for calculations over time)": "Zadat (jen pro výpočty v čase)",
    "Custom sizes...": "Vlastní rozměry...", "Sizes of icons and buttons": "Rozměry ikon a tlačítek",
    "Icons of the ribbon": "Ikony pásu nástrojů", "Icons of the other buttons": "Ikony ostatních tlačítek",
    "Height of buttons and fields": "Výška tlačítek a polí", "Space beside the text of a button": "Okraj tlačítka po stranách",
    "Least width of a ribbon button": "Nejmenší šířka tlačítka v pásu",
    "Low ribbon: labels beside the icons": "Nízký pás: popisky vedle ikon",
    # the calculator window: ribbon groups and labels, the result for people
    "Sections and beams": "Průřezy a nosníky", "Stability": "Stabilita", "Joints": "Spoje", "Plates": "Desky",
    "Dynamics": "Dynamika", "Beam": "Nosník", "Continuous beam": "Spojitý nosník",
    "Curved bar": "Zakřivený prut", "Ring": "Prstenec", "Torsion": "Krut", "Column": "Vzpěr", "Bolted joint": "Šroubový spoj",
    "Bolt group": "Skupina šroubů", 
    "Plate": "Deska", "Frequencies": "Frekvence", "Damping": "Tlumení", 
    "Example": "Příklad", "Fill the form with a worked example": "Vyplnit formulář řešeným příkladem",
    "Quantity": "Veličina", "Value": "Hodnota", "Unit": "Jednotka", "Utilization": "Využití", "Demand": "Účinek",
    "Limit": "Mez", "Note": "Poznámka", "Checks": "Posudky", "Curves": "Průběhy", "Notes": "Poznámky",
    "Not calculated": "Nespočítáno", "Self-check failed": "Samokontrola selhala", "Calculated": "Spočítáno",
    "Calculated, but the self-check failed": "Spočítáno, ale samokontrola selhala",
    "highest utilization {u} %": "nejvyšší využití {u} %", "no": "ne", "Position": "Poloha", "Adaptive": "Adaptivně", 
    # the optional modules (feab/ui/modules_dialog.py)
    "&Optional modules...": "&Volitelné moduly...", "Optional modules": "Volitelné moduly",
    "Modules add tools, loads, analyses and calculators. A change applies from the next start of FEAB.":
        "Moduly přidávají nástroje, zatížení, analýzy a kalkulačky. Změna platí od příštího spuštění FEAB.",
    "No optional module is installed.": "Žádný volitelný modul není nainstalovaný.",
    "The choice is given by the environment variable {name}.": "Volbu určuje proměnná prostředí {name}.",
    "The choice cannot be saved: {error}": "Volbu nelze uložit: {error}",
    # the start page
    "Finite elements: one model, linked analyses": "Metoda konečných prvků: jeden model, propojené analýzy", "Open project...": "Otevřít projekt...", "Import STEP...": "Importovat STEP...", "Recent": "Naposledy otevřené", "Examples: open one, it is solved at once": "Ukázky: otevřete jednu, hned se vyřeší", "Start page": "Úvodní stránka",
    # section picker (feab/ui/section_picker.py) and the column titles of the small tables of the forms
    "name": "název", "I section": "Profil I", "U channel": "Profil U", "L angle": "Úhelník L",
    "T section": "Profil T", "Rectangle": "Obdélník", "Circle": "Kruh", "Tube": "Trubka",
    "Hollow rectangle (SHS, RHS)": "Uzavřený profil (SHS, RHS)", "Bent C (sheet)": "Ohýbaný C (plech)",
    "Own dimensions": "Vlastní rozměry", "Size": "Velikost", "Choose the type of the section": "Zvolte druh průřezu",
    "choose the type of the section": "zvolte druh průřezu", "choose the size of the profile": "zvolte velikost profilu",
    "dimension {k} is missing": "chybí rozměr {k}", "Height h": "Výška h", "Width b": "Šířka b",
    "Web thickness t_w": "Tloušťka stojiny t_w", "Flange thickness t_f": "Tloušťka pásnice t_f", "Thickness t": "Tloušťka t",
    "Diameter d": "Průměr d", "Outer diameter D": "Vnější průměr D", "Root radius r": "Poloměr zaoblení r",
    "Bottom flange width b_2": "Šířka dolní pásnice b_2", "Bottom flange thickness t_f2": "Tloušťka dolní pásnice t_f2",
    "Outer corner radius r_o": "Vnější poloměr rohu r_o", "Inner radius r_i": "Vnitřní poloměr r_i",
    "Root radius r_1": "Poloměr zaoblení r_1", "Toe radius r_2": "Poloměr hrany r_2",
    "L equal": "L rovnoramenný", "L unequal": "L nerovnoramenný", "CHS (circular hollow sections)": "CHS (kruhové trubky)",
    "SHS (EN 10219, cold-formed)": "SHS (EN 10219, za studena)", "SHS (EN 10210, hot-finished)": "SHS (EN 10210, za tepla)",
    "RHS (EN 10219, cold-formed)": "RHS (EN 10219, za studena)", "RHS (EN 10210, hot-finished)": "RHS (EN 10210, za tepla)",
    "Choose...": "Vybrat...", "Choose the section of the selected row": "Vybrat průřez vybraného řádku",
    # curved members of the frame editor (feab/ui/editors.py)
    "Curved member (arc)": "Zakřivený prut (oblouk)", "Rise of the middle f": "Vzepětí středu f", "Radius R": "Poloměr R",
    "Semicircle": "Půlkruh", "shorter arc": "kratší oblouk", "longer arc": "delší oblouk", "Given by": "Zadáno",
    "Bulges towards": "Vyklenutí ke směru", "the radius is smaller than half of the chord ({c})": "poloměr je menší než polovina tětivy ({c})",
    "radius R = {R}, angle {a}, middle point {p}": "poloměr R = {R}, úhel {a}, střední bod {p}",
    "start and end are the same node": "začátek a konec jsou tentýž uzel", "Arc through x, y, z [mm]": "Oblouk přes x, y, z [mm]",
    "A point of a curved member between its ends (empty = straight)": "Bod zakřiveného prutu mezi jeho konci (prázdné = přímý)",
    "Add arc...": "Přidat oblouk...", "A curved member between two nodes: rise, radius or a semicircle":
        "Zakřivený prut mezi dvěma uzly: vzepětí, poloměr nebo půlkruh",
    "Add the two end nodes of the arc first": "Nejdřív přidejte oba koncové uzly oblouku",
    # the model card of the analysis schematic (feab/ui/schematic.py)
    "Add analysis on the mesh {mesh}...": "Přidat analýzu na síť {mesh}...",
    "Use the mesh": "Použít síť", "{name} uses the mesh {mesh}": "{name} používá síť {mesh}",
    "No analyses yet — right-click the model or the empty area to add an analysis":
        "Zatím žádné analýzy — klikněte pravým tlačítkem na model nebo na prázdné místo a přidejte analýzu",
    # the forms (feab/ui/forms.py): tool tips and messages about a value
    "At least {lo}": "Nejméně {lo}", "At most {hi}": "Nejvýše {hi}", "From {lo} to {hi}": "Od {lo} do {hi}",
    "Name in commands: {name}": "Název v příkazech: {name}", "Value in commands: {value}": "Hodnota v příkazech: {value}",
    "{need} item(s) required, got {n}": "počet položek má být {need}, zadáno {n}",
    "{need} row(s) required, got {n}": "počet řádků má být {need}, zadáno {n}",
    "{v} is below the minimum {lo}": "{v} je menší než minimum {lo}",
    "{v} is above the maximum {hi}": "{v} je větší než maximum {hi}", "{text!r} is not a whole number": "{text!r} není celé číslo",
    "{text!r} is not a number": "{text!r} není číslo", "a finite number is required": "je potřeba konečné číslo",
    "required": "povinné pole",
    "empty": "prázdné", "choose {what}": "vyberte: {what}", "choose {what} (none exists yet)": "vyberte: {what} (zatím žádný není)",
    "{n} names are required": "je potřeba tolik názvů: {n}", "invalid JSON ({why}, position {pos})": "neplatný JSON ({why}, pozice {pos})",
    "not a number": "není číslo", "not a whole number": "není celé číslo", "not a finite number": "není konečné číslo",
    "row {r}, {column}: {text!r} ({why})": "řádek {r}, {column}: {text!r} ({why})", "row {r}: a name is required": "řádek {r}: chybí název",
    "row {r}: {name!r} is listed twice": "řádek {r}: {name!r} je tam dvakrát",
    # numbers typed by the user (feab/ui/numbers.py)
    "{text!r} has two meanings: separate the numbers by semicolons (1,5; 2) or write a decimal point (1.5, 2)":
        "{text!r} má dva významy: oddělte čísla středníkem (1,5; 2), nebo pište desetinnou tečku (1.5, 2)",
    # the tool tips (feab/ui/tips.py)
    "off": "vypnuto", "on": "zapnuto",
    # 
    "{text!r} is not one of {names}": "{text!r} není z nabídky {names}",
    # model tree: details
    "material {name}": "materiál {name}", "thickness {t} mm": "tloušťka {t} mm", "{n} face(s)": "ploch: {n}", "rule": "pravidlo",
    "origin {o}, z {z}, x {x}": "počátek {o}, z {z}, x {x}", "size {h}": "velikost {h}", "{n} nodes": "uzlů: {n}",
    "used by {names}": "používá: {names}", "not used by any analysis": "nepoužívá ji žádná analýza",
    "{type} on the mesh {mesh}": "{type} na síti {mesh}", "inactive": "neaktivní", "unknown selection {name!r}": "neznámý výběr {name!r}",
    "{n} load(s)": "zatížení: {n}", "result": "výsledek", "nothing found": "nic nenalezeno", "Start of the path": "Začátek dráhy", "End of the path": "Konec dráhy", "Summary": "Souhrn",
    "Stress": "Napětí", "Stress components": "Složky napětí", "Displacement": "Posuv", "Growth of the crack": "Růst trhliny",
    "Depth a": "Hloubka a", "Half length c": "Poloviční délka c",
    "Load cycles": "Zatěžovací cykly", "Nodes of the mesh": "Uzlů sítě", "Computed": "Spočítáno", "Extrapolated": "Extrapolováno",
    "this item has no name: give it one in its form": "tato položka nemá název: zadejte ho v jejím formuláři",
    # tags of the gallery
    "#static": "#statika", "#heat": "#teplo", "#modal": "#kmitání", "#frame": "#rám", "#steel": "#ocel", "#nonlinear": "#nelineární",
    "#fatigue": "#únava",
    # the Properties panel
    "Nothing is selected. Click an item in the model tree (a part, a material, the mesh, a support, a load...): its values open "
    "here, change them and press Apply. A new item is added by a right click in the tree or from the ribbon.":
        "Nic není vybráno. Klikněte na položku ve stromu modelu (díl, materiál, síť, podpora, zatížení...): tady se otevřou její "
        "hodnoty, změňte je a stiskněte Použít. Novou položku přidáte pravým tlačítkem ve stromu nebo z pásu karet nahoře.",
    # the texts in the 3D view
    "Displacement {name}": "Posuv {name}", "Velocity {name}": "Rychlost {name}", "Stress {name}": "Napětí {name}",
    "Mode {n}": "Vlastní tvar {n}", "Mode {n} ({value})": "Vlastní tvar {n} ({value})", "load factor {value}": "součinitel zatížení {value}",
    "Deformation scale: x {scale}": "Měřítko deformace: x {scale}", "{key} {value} (node {node})": "{key} {value} (uzel {node})",
    "OUT OF DATE": "NEAKTUÁLNÍ", "Acceleration": "Zrychlení", "Base excitation": "Buzení základny", "Bolt": "Šroub",
    "Cavity radiation": "Sálání v dutině", "Compression-only support": "Podpora jen v tlaku", "Contact": "Kontakt",
    "Elastic support": "Pružná podpora", "Node load": "Zatížení uzlu", "Radiation": "Sálání", "Rotation": "Rotace",
    "Surface mass": "Plošná hmota",
    # the plots
    "peak": "špička", "frequency": "frekvence", "time": "čas", "phase [°]": "fáze [°]",
    "Probe {name}: {quantity}": "Sonda {name}: {quantity}",
    "Bolt {name}": "Šroub {name}", "{quantity} at {point}": "{quantity} v bodě {point}", "Point history": "Průběh v bodě",
    "(click a point)": "(klikněte na bod)", "(no load)": "(bez zatížení)",
    # the plots
    "(all cases)": "(všechny stavy)",
    # the result tables
    "step {n} (load factor {value})": "krok {n} (součinitel zatížení {value})", "CHECK": "ZKONTROLOVAT",
}

# the roles of the links between analyses (English, Czech)
ROLES = {"base_state": ("base state", "výchozí stav"), "basis": ("modal basis", "modální báze"), "source": ("source", "zdroj"),
         "temperature": ("temperature", "teplota"), "prestress": ("prestress", "předpětí"),
         "imperfection": ("shape of the imperfection", "tvar imperfekce")}
CATALOGS = {"cs": CS}
_PLACE_RE = re.compile(r"\{([a-z]+)\}")
_VALUES = {"number": r"-?\d[\d.,eE+-]*", "code": r"[A-Z0-9][\w.]*", "fields": r"\w+(?:, \w+)*"}     # a {place} of these names takes only such a value: for templates
_BREAK_RE = re.compile(r"(\s*[()]\s*|[,;:]\s+)")
# what the engine puts in front of an error: a command ("add_load: "), a feature ("force on 'Top': "), a named thing
# ("analysis 'A' (static): ") or only a name ("'Bolt1': ")
_NAME = r"(?:'[^'\n]*'|\"[^\"\n]*\")"
_LEAD_RE = re.compile(rf"(?:(?P<head>[a-z][a-z0-9_ -]*?)(?: on| from)?)?(?P<name> ?{_NAME}(?: - {_NAME})?)?(?P<kind> \(\w+\))?: "
                      r"(?P<rest>.+)", re.DOTALL)
_CALCULATOR_RE = re.compile(r"calculate (\w+): (?:\1: )?")
_THINGS = {"cs": {"analysis": "analýza", "case": "zatěžovací stav", "material": "materiál", "part": "díl", "member": "prut",
                  "section": "průřez", "rectangular plate": "obdélníková deska", "circular plate": "kruhová deska",
                  "selection": "výběr", "coordinate system": "souřadný systém", "probe": "sonda", "node": "uzel",
                  "combination": "kombinace", "contact": "kontakt", "compression-only support": "jednostranná podpora",
                  "contact conductance": "tepelný kontakt", "radiation": "záření", "cavity radiation": "záření v dutině",
                  "temperature": "teplota", "curve": "časová křivka", "rotation": "rotace", "history": "historie"}}
_lang = "en"


def language() -> str:
    return _lang


@contextlib.contextmanager
def speaking(lang: str) -> Iterator[None]:
    """The names and sentences of this module in `lang` inside the block (a report in another language than that of the window)."""
    global _lang
    before, _lang = _lang, lang if lang in LANGUAGES else "en"
    try:
        yield
    finally:
        _lang = before


def choose(setting: str | None = None) -> str:
    """The language to use: FEAB_LANG, else the saved setting, else English."""
    v = (os.environ.get("FEAB_LANG") or setting or "en").strip().lower()
    return v if v in LANGUAGES else "en"


@functools.lru_cache(maxsize=None)
def help_catalog(lang: str) -> dict[str, str]:
    """The translated help texts of the forms and the texts of the optional modules ({} for English or without the file)."""
    path = Path(__file__).parent / "data" / f"{lang}.json"
    if lang == "en" or not path.is_file():
        return {}
    return {**modules.catalog(lang), **json.loads(path.read_text(encoding="utf-8"))}


@functools.lru_cache(maxsize=None)
def error_catalog(lang: str) -> dict[str, str]:
    """The translated errors of the engine which a user meets in the window (templates of `problem`; {} for English)."""
    path = Path(__file__).parent / "data" / f"{lang}_errors.json"
    return json.loads(path.read_text(encoding="utf-8")) if lang != "en" and path.is_file() else {}


def _named(own: dict[str, tuple[str, str]], added: Callable[[str], dict[str, str]], name: str, parent: str,
           lang: str = "") -> str | None:
    """The name in `lang` (else the language of the window): "parent.name" goes before "name", a name of FEAB before one of a
    module (`added`)."""
    lang = lang or _lang
    for key in (f"{parent}.{name}", name) if parent else (name,):
        text = own[key][1 if lang == "cs" else 0] if key in own else added(lang).get(key) or added("en").get(key)
        if text:
            return text
    return None


def field_title(name: str, parent: str = "") -> str:
    """The label of a form field without a title in its schema. `parent` = what the field belongs to: the kind of the feature, the
    name of the object or list, "settings" for an analysis (`feab.ui.field_labels`)."""
    return _named(field_labels.FIELDS, modules.fields, name, parent) or field_labels.words(name)


def enum_title(value, field: str = "", lang: str = "") -> str:
    """The name of a value of the combo box of `field` ("Statics" for static); the value itself when it has none (M8, S235)."""
    if value == "" and f"{field}." not in {**field_labels.VALUES, **modules.enums("en")}:
        return ""
    return _named(field_labels.VALUES, modules.enums, str(value), field, lang) or str(value)


def columns(name: str, parent: str = "") -> tuple[str, ...]:
    """The titles of the columns of a table whose rows are plain numbers or names (() = none are given)."""
    cols = field_labels.COLUMNS.get(f"{parent}.{name}") or field_labels.COLUMNS.get(name)
    return cols[1 if _lang == "cs" else 0] if cols else ()


def role_title(role: str) -> str:
    """The name of the role of a link between two analyses."""
    return ROLES[role][1 if _lang == "cs" else 0] if role in ROLES else field_labels.words(role).lower()


def lookup(text: str, lang: str) -> str:
    """The text in `lang` (the text itself in English or when it has no translation)."""
    return text if lang == "en" else CATALOGS.get(lang, {}).get(text) or help_catalog(lang).get(text, text)


def tr(text: str, /, **values) -> str:
    """The text in the language of the window (the text itself when it has no translation); `values` are put into the
    {placeholders} of the (translated) template."""
    text = lookup(text, _lang)
    return text.format(**values) if values else text


@functools.lru_cache(maxsize=None)
def _templates(lang: str) -> list[tuple[str, str, str]]:
    """The texts of the help catalog with {placeholders} as patterns, the one with the most fixed letters first."""
    return _patterns(help_catalog(lang))


@functools.lru_cache(maxsize=None)
def _error_templates(lang: str) -> list[tuple[str, str, str]]:
    """The same of the errors (`error_catalog`)."""
    return _patterns(error_catalog(lang))


HEAD = 3                # letters at the start of a text that choose the templates worth trying


def _patterns(catalog: dict[str, str]) -> list[tuple[str, str, str]]:
    """(fixed start, pattern, translation) of the keys with {placeholders}; a value at the end can be empty (a hint that is not
    always there)."""
    found = []
    for text, translated in catalog.items():
        parts = _PLACE_RE.split(text)                       # text, name, text, name, ...
        fixed = "".join(parts[::2])
        if len(parts) > 1 and (sum(c.isalpha() for c in fixed) >= 4 or fixed.startswith("T at ")):
            pattern = "".join(re.escape(p) if i % 2 == 0 else f"(?P<{p}>{_VALUES.get(p, '.+?')})" for i, p in enumerate(parts))
            if not parts[-1] and pattern.endswith(".+?)"):
                pattern = pattern.removesuffix(".+?)") + ".*)"
            found.append((len(fixed), parts[0][:HEAD], pattern, translated))
    return [row for _n, *row in sorted(found, key=lambda f: -f[0])]


@functools.lru_cache(maxsize=4096)
def _starting(source: Callable[[str], list], lang: str, head: str) -> list[tuple[re.Pattern, str]]:
    """The templates of a source that can fit a text with these first letters (a long list would be searched for every text)."""
    return [(re.compile(pattern, re.DOTALL), translated) for start, pattern, translated in source(lang) if head.startswith(start)]


def _by_template(text: str, source: Callable[[str], list], value: Callable[[str], str]) -> str | None:
    """The translation of a text by the first template it fits, None without one."""
    for pattern, translated in _starting(source, _lang, text[:HEAD]):
        if m := pattern.fullmatch(text):
            return _filled(translated, m, value)
    return None


def _filled(translated: str, found: re.Match, value: Callable[[str], str]) -> str:
    """The translation with the found values in it (other braces of the text, "layers=[{t, E}, ...]", stay)."""
    values = found.groupdict()
    return _PLACE_RE.sub(lambda m: value(values[m[1]]) if m[1] in values else m[0], translated)


def sentence(text: str, value: Callable[[str], str] | None = None) -> str:
    """A finished text of the engine (a warning, a note) in the language of the window. The catalog has it as it is, or as a
    template: "L0 = {a} mm is too short" is the text of every number (a word put into it is translated too, by `value` or by
    `phrase`)."""
    out = lookup(text, _lang)
    if _lang == "en" or out != text:
        return out
    return text if (out := _by_template(text, _templates, value or phrase)) is None else out


def phrase(text: str) -> str:
    """A short text of the engine (the title of a check, a unit with a remark, a value) in the language of the window: the whole
    `sentence`, else its parts between brackets, commas, colons and semicolons one by one ("S_H <= S_f (operating)")."""
    out = sentence(text)
    if _lang == "en" or out != text:
        return out
    return "".join(p if i % 2 else sentence(p) for i, p in enumerate(_BREAK_RE.split(text)))


def problem(text) -> str:
    """An error of the engine (an exception or its text) in the language of the window. The command in front of it goes away
    ("add_load: ...", "calculate beam: beam: ..."), a feature gets its readable name. An error without a translation stays as it
    is, whole."""
    text = str(text)
    if _lang == "en":
        return text
    if (m := _CALCULATOR_RE.match(text)) and (out := _problem(text[m.end():])) is not None:
        return out
    if (out := _problem(text)) is not None:
        return out
    lines = text.split("\n")                                          # a first line with details under it
    return "\n".join(_problem(ln) or ln for ln in lines) if len(lines) > 1 else text


def _problem(text: str) -> str | None:
    """`problem` of one message, None without a translation."""
    if (out := lookup(text, _lang)) != text or (out := error_catalog(_lang).get(text, text)) != text:
        return out
    for source in (_error_templates, _templates):
        if (out := _by_template(text, source, phrase)) is not None:
            return out
    m = _LEAD_RE.fullmatch(text)
    if m is None:                                                     # a name of the user or a file in front ("M10: ...")
        name, _colon, rest = text.partition(": ")
        return f"{name}: {out}" if rest and (out := _problem(rest)) is not None else None
    if (rest := _problem(m["rest"])) is None:
        return None
    from feab.app.session import command_functions
    from feab.ui.tips import kind_title
    head, name = m["head"] or "", (m["name"] or "").strip()
    if head in command_functions() or head in ("open", "save"):
        head = ""
    elif head:
        things = _THINGS.get(_lang, {})
        title = kind_title(head) if kind_title(head) != head else field_title(head)
        head = things.get(head) or f"{title}{', ' + things['selection'] if name else ''}"
    lead = " ".join(filter(None, (head, name))) + (m["kind"] or "")
    return f"{lead}: {rest}" if lead else rest


def schema(s):
    """A copy of a schema with its descriptions and titles in the language of the window (the schema itself in English)."""
    if _lang == "en":
        return s

    def walk(v):
        if isinstance(v, dict):
            out = {k: (tr(x) if k in ("description", "title", "help") and isinstance(x, str) else walk(x)) for k, x in v.items()}
            if isinstance(v.get("description"), str):
                out.setdefault("x-description-en", v["description"])   # the code may read the English text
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

    show = QEvent.Type.Show                                   # looked up once: the filter sees every event of the window

    class _Filter(QObject):
        def eventFilter(self, obj, ev):
            if ev.type() is show and isinstance(obj, QWidget):
                translate(obj)
            return False
    app._feab_i18n = _Filter(app)                             # keep a reference
    app.installEventFilter(app._feab_i18n)
