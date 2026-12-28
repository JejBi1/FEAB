"""The table of a tool: readable names of the columns of a command output and the text of its cells.

A command returns rows with short keys (`sigma_MPa`, `share_of_extreme`). The window shows a name with the unit of the key
("Stress σ [MPa]") in its language; the keys stay in the JSON of the tool. The names of the columns of an optional module are
in the FIELDS of the module, under `column.<key>`."""
from __future__ import annotations

import re
from typing import Any

from feab import modules
from feab.ui.calc_labels import result_title
from feab.ui.calc_result import symbol
from feab.ui.field_labels import words
from feab.ui.i18n import enum_title, language, phrase, problem, tr
from feab.ui.numbers import unit_text
from feab.ui.result_names import case_text, quantity_text

NAMES: dict[str, tuple[str, str]] = {
    "analysis": ("Analysis", "Analýza"), "item": ("Item", "Položka"), "result": ("Result", "Výsledek"), "name": ("Name", "Název"), "quantity": ("Quantity", "Veličina"),
    "value": ("Value", "Hodnota"), "unit": ("Unit", "Jednotka"), "note": ("Note", "Poznámka"), "title": ("Check", "Kontrola"),
    "kind": ("Kind", "Druh"), "class": ("Class", "Třída"), "ok": ("Passed", "Vyhověl"), "pass": ("Passed", "Vyhověl"),
    "passed": ("Passed", "Vyhověl"), "status": ("Status", "Stav"), "error": ("Error", "Chyba"), "location": ("Location", "Místo"),
    # ---- where
    "rank": ("Rank", "Pořadí"), "node": ("Node", "Uzel"), "nodes": ("Nodes", "Uzly"), "elements": ("Elements", "Prvky"),
    "element": ("Element", "Prvek"), "centroid": ("Centre x, y, z [mm]", "Střed x, y, z [mm]"),
    "eta_e": ("Share of the error η_e", "Podíl na chybě η_e"), "extreme": ("Extreme", "Extrém"),
    "part": ("Part", "Díl"), "material": ("Material", "Materiál"), "section": ("Section", "Průřez"), "point": ("Point", "Bod"),
    "xyz": ("x, y, z [mm]", "x, y, z [mm]"), "center": ("Centre x, y, z [mm]", "Střed x, y, z [mm]"),
    "radius": ("Radius [mm]", "Poloměr [mm]"),
    "size": ("Element size [mm]", "Velikost prvku [mm]"), "length": ("Length", "Délka"), "thickness": ("Thickness", "Tloušťka"),
    "s": ("Position s", "Poloha s"), "start": ("Start", "Začátek"), "end": ("End", "Konec"), "mode": ("Mode", "Tvar"),
    # ---- load cases, checks
    "case": ("Load case", "Zatěžovací stav"), "factors": ("Factors", "Součinitele"), "factor": ("Factor", "Součinitel"), "category": ("Category", "Kategorie"),
    "membrane": ("Membrane stress", "Membránové napětí"), "membrane_bending": ("Membrane + bending", "Membrána + ohyb"),
    "peak": ("Peak stress", "Špičkové napětí"), "total": ("Total stress", "Celkové napětí"),
    "psi_class": ("ψ class", "Třída ψ"), "exclusive": ("Never at the same time as", "Nikdy současně s"),
    "governing": ("Governing check", "Rozhodující posudek"), "governing_case": ("Governing case", "Rozhodující stav"),
    "utilization": ("Utilization", "Využití"), "max_utilization": ("Largest utilization", "Největší využití"),
    "demand": ("Demand", "Účinek"), "limit": ("Limit", "Mez"), "counts": ("Counts in the result", "Rozhoduje o výsledku"),
    "share_of_extreme": ("Share of the extreme", "Podíl z extrému"), "worst": ("Worst", "Nejhorší"),
    # ---- stresses, forces
    "sigma": ("Stress σ", "Napětí σ"), "stress": ("Stress σ", "Napětí σ"), "strain": ("Strain ε", "Deformace ε"),
    "plastic_strain": ("Plastic strain ε_pl", "Plastická deformace ε_pl"), "elastic": ("Elastic stress", "Pružné napětí"),
    "yield": ("Yield strength", "Mez kluzu"), "neuber": ("Neuber", "Neuber"), "glinka": ("Glinka", "Glinka"),
    "Re": ("Yield strength Re", "Mez kluzu Re"), "Rm": ("Tensile strength Rm", "Mez pevnosti Rm"),
    "fy": ("Yield strength f_y [MPa]", "Mez kluzu f_y [MPa]"), "T": ("Temperature T", "Teplota T"),
    "von_mises": ("von Mises stress", "Napětí von Mises"), "max_von_mises": ("Largest von Mises stress", "Největší napětí von Mises"),
    "max_displacement": ("Largest displacement", "Největší posuv"), "force": ("Force x, y, z", "Síla x, y, z"),
    "moment": ("Moment x, y, z", "Moment x, y, z"), "normal_force": ("Normal force N", "Normálová síla N"),
    "shear_force": ("Shear force V", "Posouvající síla V"), "bending_moment": ("Bending moment M", "Ohybový moment M"),
    "torsion": ("Torque T", "Krouticí moment T"), "F_V": ("Preload F_V", "Předpětí F_V"), "Phi_K": ("Load factor Φ_K", "Poměr sil Φ_K"),
    "A_s": ("Stress area A_s", "Výpočtový průřez A_s"), "d": ("Diameter d", "Průměr d"),
    "E": ("Young's modulus E", "Modul pružnosti E"), "nu": ("Poisson's ratio ν", "Poissonovo číslo ν"),
    "rho": ("Density ρ", "Hustota ρ"), "alpha": ("Thermal expansion α", "Teplotní roztažnost α"), "preload": ("Preload", "Předpětí"),
    "fatigue_pairs": ("Fatigue pairs", "Dvojice stavů pro únavu"), "geometry": ("Geometry", "Geometrie"), "input": ("Input", "Zadání"),
    "origin": ("Origin of the values", "Původ hodnot"), "warnings": ("Warnings", "Varování"), "cases": ("Load cases", "Zatěžovací stavy"),
    # ---- error estimate, convergence, adaptive refinement
    "eta": ("Error η", "Chyba η"), "error_norm_sq": ("Error norm squared", "Kvadrát normy chyby"),
    "solution_norm_sq": ("Solution norm squared", "Kvadrát normy řešení"),
    "elements_above_2": ("Elements over 2 × the average error", "Prvky nad 2 × průměrnou chybu"),
    "cycle": ("Cycle", "Cyklus"), "level": ("Level", "Úroveň"), "h": ("Mean element size h [mm]", "Střední velikost prvku h [mm]"),
    "extrapolated": ("Value extrapolated to zero element size", "Hodnota extrapolovaná na nulovou velikost prvku"),
    "gci_fine": ("Uncertainty of the finest mesh (GCI, share)", "Nejistota nejjemnější sítě (GCI, podíl)"),
    "p": ("Order of convergence", "Řád konvergence"),
    "end_time": ("End time", "Konec v čase"), "strip_width": ("Strip width", "Šířka pásu"), "seconds": ("Time [s]", "Čas [s]"), "moved": ("Shift of the location", "Posun místa"), "at_support": ("At the support", "U podpory"),
    # ---- response to a sine
    "probe": ("Probe", "Sonda"), "key": ("Quantity", "Veličina"), "component": ("Component", "Složka"),
    "per_unit_input": ("Per unit input", "Na jednotkový vstup"), "peak_response": ("Peak response", "Špičková odezva"),
    "peak_at": ("Peak at", "Špička při"), "f": ("Frequency f", "Frekvence f"), "f1": ("Lower frequency f_1", "Dolní frekvence f_1"),
    "f2": ("Upper frequency f_2", "Horní frekvence f_2"), "Q": ("Quality factor Q", "Činitel jakosti Q"),
    "amplification": ("Amplification", "Zesílení"), "at_range_end": ("At the end of the range", "Na konci rozsahu"),
    "min_margin": ("Smallest margin", "Nejmenší rezerva"), "min_margin_at": ("Smallest margin at", "Nejmenší rezerva při"),
    "notched": ("Notched", "Se snížením vstupu"),
    # ---- a comparison with a reference or another program
    "reference": ("Reference", "Reference"), "deviation": ("Deviation", "Odchylka"), "tolerance": ("Tolerance", "Tolerance"),
    "source": ("Source", "Zdroj"), "frames": ("Output times", "Počet výstupů"), "max_u": ("Largest displacement", "Největší posuv"),
    "max_node_deviation": ("Largest difference of the node positions", "Největší rozdíl poloh uzlů"),
    # ---- the program and the project
    "memory_budget": ("Memory budget", "Paměťový limit"), "feab": ("FEAB", "FEAB"), "feab_commit": ("FEAB commit", "Commit FEAB"),
    "python": ("Python", "Python"), "platform": ("System", "Systém"), "calculix": ("CalculiX", "CalculiX"),
    "project_sha256": ("Project SHA-256", "SHA-256 projektu"), "path": ("File", "Soubor"),
}
UNITS = {"N_mm": "N/mm", "MPa": "MPa", "mm2": "mm^2", "mm": "mm", "Nmm": "N mm", "Hz": "Hz", "degC": "degC", "dB": "dB", "gb": "GB",
         "g": "g", "N": "N", "percent": "%", "W_m2": "W/m^2", "deg": "deg", "s": "s"}
_UNIT_RE = re.compile(rf"(.+?)_({'|'.join(UNITS)})")
SETUP = ("analysis", "mesh", "case", "unit", "step", "time_s", "path", "cases", "elements", "nodes")     # not a result of the tool
CASES = ("case", "governing_case")
ENUMS = ("kind", "status", "category", "component", "unit")
TEXTS = ("title", "note", "notes", "source", "root", "quantity", "origin", "reading", "method", "reason")
JOINED = 6                          # a dict or a list with at most this many plain values is one text


def column_title(key: str) -> str:
    """'sigma_MPa' -> 'Stress σ [MPa]'; a path of a parametric study ('mesh.size') is named by `summary_names`."""
    if re.search(r"[.:\[]", key):
        from feab.ui.summary_names import path_title                    # it takes the names of this table
        return path_title(key)
    if " / " in key:                                                    # a column of a nested row
        return " · ".join(map(column_title, key.split(" / ")))
    m = _UNIT_RE.fullmatch(key)
    for name, unit in ((key, ""), (m[1], UNITS[m[2]]) if m else (key, "")):
        if text := _name(name):
            return f"{text} [{unit_text(unit)}]" if unit and not text.endswith("]") else text
    name, unit = (m[1], f" [{unit_text(UNITS[m[2]])}]") if m else (key, "")
    title = result_title("", name)
    return (tr(title) if title else symbol(name) if len(name) <= 4 or any(c.isupper() for c in name) else words(name)) + unit


def place_of(row: dict) -> dict | None:
    """Where a row of a result is in the model: {'node': n} or {'element': n} (numbers of the mesh, see `feab.mesh.elements`),
    with its load case and field when it has them; None for a row without a number (the nodes of a frame have names)."""
    for key in ("node", "element"):
        n = row.get(key)
        if isinstance(n, int) and not isinstance(n, bool) and n >= 0:
            return {key: n, **{k: row[k] for k in ("case", "field") if isinstance(row.get(k), str)}}
    return None


def place_rows(out: Any, path: tuple[str, ...] = ()) -> list[dict]:
    """The rows with a node or an element number anywhere in a command output: the worst elements of each case of
    `error_estimate`, the node of `envelope`. The column `item` says which load case or list a row belongs to."""
    if isinstance(out, dict):
        if place_of(out) is not None:
            item = {"item": " / ".join(path)} if path else {}
            return [{**item, **{k: v for k, v in out.items() if _plain(v) or k in ("xyz", "centroid", "point")}}]
        return [r for k, v in out.items() for r in place_rows(v, path if k in ("cases", "worst", "located") else (*path, str(k)))]
    if isinstance(out, list) and out and all(isinstance(x, dict) for x in out):
        return [r for x in out for r in place_rows(x, path)]
    return []


def path_rows(out: dict) -> list[dict]:
    """The linearized stresses of `path_results` at both ends of the path (von Mises): membrane, with bending, peak, total."""
    lin = out.get("linearization")
    if not isinstance(lin, dict):
        return []
    return [{"location": tr(title), "xyz": out[end], "membrane_MPa": lin["membrane_von_mises"],
             "membrane_bending_MPa": lin[end]["membrane_plus_bending_von_mises"], "peak_MPa": lin[end]["peak_von_mises"],
             "total_MPa": lin[end]["total_von_mises"]} for end, title in (("start", "Start of the path"), ("end", "End of the path"))]


def summary_rows(out: Any, asked: dict) -> list[dict]:
    """The single values of an output that has a table too (the extreme of an envelope, the life of a crack), one row per value
    with a known name; what the form asked (`asked`) is left out."""
    if not isinstance(out, dict) or not any(isinstance(v, (list, dict)) and v for v in out.values()):
        return []
    rows = []
    for k, v in out.items():
        if k in SETUP or k in asked or isinstance(v, bool) and k not in ("ok", "pass", "notched") or not (_plain(v) and v not in (None, "")):
            continue
        if k == "governing" and isinstance(v, str) and not _name(v):          # an envelope: the governing load case
            k = "governing_case"
        if _known(k):
            rows.append({"item": k, "value": v})
    return rows


def item_title(key: str) -> str:
    """The name of one value of a flat result; a name that is not a key of FEAB (a package, a part) stays as it is."""
    return column_title(key) if _known(key) else key


def _name(key: str) -> str:
    if key in NAMES:
        return NAMES[key][1 if language() == "cs" else 0]
    return modules.fields(language()).get(f"column.{key}") or modules.fields("en").get(f"column.{key}") or ""


def _plain(v: Any) -> bool:
    return v is None or isinstance(v, (bool, int, float, str))


def cell_text(key: str, v: Any) -> str:
    """The text of one value of the column `key`."""
    if v is None:
        return "-"
    if isinstance(v, bool):
        return tr("yes") if v else tr("no")
    if isinstance(v, float):
        return f"{v:.5g}".replace("inf", "∞")                           # a life without a damage
    if isinstance(v, (list, tuple)):
        return ", ".join(cell_text(key, x) for x in v)
    if isinstance(v, dict):
        named = str if key == "factors" else item_title                  # the factors are listed by the names of the load cases
        return ", ".join(f"{named(k)}: {cell_text('origin' if key == 'origin' else '', x)}" for k, x in v.items())
    if isinstance(v, str):
        if key in CASES:
            return case_text(v)
        if key == "field":
            return quantity_text(v)
        if key == "governing":
            return _name(v) or v
        if key == "warnings":
            return problem(v)
        if key in TEXTS or key == "name" and v.startswith("Step "):         # a step of a deck
            return phrase(v).replace("<=", "≤").replace(">=", "≥")
        if key in ENUMS:
            return unit_text(enum_title(v, key))
    return str(v)


def table(rows: list[dict]) -> tuple[list[str], list[list[Any]]]:
    """(keys of the columns, values of the rows): a nested row with known names gets columns of its own ('neuber / strain'); a
    column with nothing but long nested data is left out (it is in the JSON)."""
    flat = []
    for r in rows:
        out: dict[str, Any] = {}
        for k, v in r.items():
            if k == "key" and "title" in r:                             # the code of a check that has a title
                continue
            if isinstance(v, dict) and v and all(_plain(x) for x in v.values()) and all(_known(x) for x in v):
                out.update({f"{k} / {kk}": x for kk, x in v.items()})
            else:
                out[k] = v
        flat.append(out)
    keys = [k for k in dict.fromkeys(k for r in flat for k in r) if any(_short(r[k]) for r in flat if k in r)]
    return keys, [[r.get(k, "") if _short(r.get(k)) else "..." for k in keys] for r in flat]


def _known(key: str) -> bool:
    m = _UNIT_RE.fullmatch(key)
    return bool(_name(key) or m and _name(m[1]))


def _short(v: Any) -> bool:
    if isinstance(v, (list, tuple, dict)):
        values = v.values() if isinstance(v, dict) else v
        return 0 < len(v) <= JOINED and all(_plain(x) for x in values)
    return True
