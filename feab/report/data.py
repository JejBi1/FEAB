"""The content of a report as a list of blocks (headings, paragraphs, tables, pictures, notes), built from a session.

Blocks are plain dicts (`{"t": "h" | "p" | "table" | "kv" | "img" | "note", ...}`); the renderers (`html.py`, `pdf.py`) only
draw them, so the HTML and the PDF show the same content. Nothing here solves or meshes: a report describes what the session
holds (an analysis that is not solved is reported by its setup only).
"""
from __future__ import annotations

import dataclasses as dc
import datetime as dt
import math
from typing import Any, Callable

import numpy as np

from feab.model import DEFAULT_MESH, Analysis, dump, selection_names
from feab.model.refs import field_role
from feab.report import images
from feab.report.labels import tr, type_name
from feab.ui import i18n
from feab.ui.tips import kind_title

APART = ("equilibrium", "reactions", "reactions_N", "members", "worst_nodes", "kind")     # values with a table of their own, or without a meaning here
MAX_MEMBERS = 15                                 # members of a frame per load case, the most stressed ones
UNIT_SUFFIX = {"mm": "mm", "MPa": "MPa", "N": "N", "Hz": "Hz", "C": "degC", "s": "s", "W": "W", "K": "K", "kg": "kg", "t": "t",
               "g": "g", "Nmm": "N mm", "W_m2": "W/m2", "mm2": "mm2", "mm3": "mm3"}


# ------------------------------------------------------------------------------------------------ formatting
def fmt(x: Any, digits: int = 4) -> str:
    """Compact text of a value: 4 significant digits, an exponent for very large and very small numbers."""
    if x is None:
        return "-"
    if isinstance(x, bool):
        return i18n.tr("yes") if x else i18n.tr("no")
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    if isinstance(x, (float, np.floating)):
        x = float(x)
        if not math.isfinite(x):
            return "-" if math.isnan(x) else "∞" if x > 0 else "-∞"
        if x == 0:
            return "0"
        if abs(x) < 1e9 and abs(x - round(x)) <= 1e-9 * abs(x) + 1e-12:            # 210000, 79999.99999999997 -> 80000
            return str(int(round(x)))
        if abs(x) >= 1e5 or abs(x) < 1e-3:
            return f"{x:.{digits - 1}e}"
        s = f"{x:.{digits}g}"
        return f"{x:.1f}" if "e" in s else s
    if isinstance(x, (list, tuple, np.ndarray)):
        return "(" + "; ".join(fmt(v, digits) for v in x) + ")"
    if isinstance(x, dict):
        return ", ".join(f"{k}: {fmt(v, digits)}" for k, v in x.items())
    return str(x)


def pretty_key(key: str) -> str:
    """`max_von_mises_MPa` -> `max von Mises [MPa]`: the unit is the last token of the key when it is a known one."""
    parts = key.split("_")
    unit = ""
    for n in (2, 1):
        if len(parts) > n and "_".join(parts[-n:]) in UNIT_SUFFIX:
            unit = UNIT_SUFFIX["_".join(parts[-n:])]
            parts = parts[:-n]
            break
    words = " ".join(parts).replace("von mises", "von Mises")
    return f"{words} [{unit}]" if unit else words


def column(key: str) -> str:
    """The name of a value of a summary as the window shows it ("Largest displacement [mm]"), else its `pretty_key`."""
    try:
        from feab.ui.summary_names import value_title
    except ImportError:                                           # no Qt in this installation
        return pretty_key(key)
    title = value_title(key)
    return pretty_key(key) if title == key else title


def result_text(name: str, of: str) -> str:
    """The name of a case ('Mode 2 (113 Hz)') or of a field ('von Mises [MPa]') of a result as the window shows it."""
    try:
        from feab.ui.result_names import case_text, quantity_text
    except ImportError:                                           # no Qt in this installation
        return name
    return case_text(name) if of == "case" else quantity_text(name)


def setting(key: str, value: Any) -> tuple[str, Any]:
    """The name and the value of a setting of a mesh or an analysis as the form shows them."""
    return i18n.field_title(key, "settings"), value if isinstance(value, bool) or not isinstance(value, (str, int)) else i18n.enum_title(value, key)


# ------------------------------------------------------------------------------------------------ blocks
class Doc:
    """The blocks of a report and the problems met while building it."""

    def __init__(self, lang: str) -> None:
        self.lang = lang
        self.blocks: list[dict] = []
        self.problems: list[str] = []
        self.images = 0
        self._n = 0
        self._num = [0, 0, 0]                    # the number of the current heading of each level

    def t(self, key: str) -> str:
        return tr(self.lang, key)

    def h(self, level: int, text: str) -> None:
        self._n += 1
        self._num[level - 1] += 1
        self._num[level:] = [0] * (3 - level)
        self.blocks.append({"t": "h", "level": level, "text": text, "id": f"s{self._n}", "num": ".".join(map(str, self._num[:level]))})

    def p(self, text: str) -> None:
        self.blocks.append({"t": "p", "text": text})

    def note(self, level: str, text: str) -> None:
        self.blocks.append({"t": "note", "level": level, "text": text})

    def table(self, head: list[str], rows: list[list], caption: str = "", cls: list[str] | None = None) -> None:
        if rows:
            self.blocks.append({"t": "table", "head": head, "rows": [[fmt(c) if not isinstance(c, str) else c for c in r] for r in rows],
                                "caption": caption, "cls": cls or []})

    def kv(self, rows: list[tuple[str, Any]], caption: str = "") -> None:
        if rows:
            self.blocks.append({"t": "kv", "rows": [(k, fmt(v) if not isinstance(v, str) else v) for k, v in rows], "caption": caption})

    def img(self, png: bytes, caption: str) -> None:
        self.images += 1
        self.blocks.append({"t": "img", "png": png, "caption": caption, "name": f"img{self.images}"})


@dc.dataclass
class Options:
    lang: str = "cs"
    fields: list[str] | None = None          # result fields to draw (substring of the name, any case); None = the default ones
    cases: list[str] | None = None           # cases to draw; None = the first `max_cases`
    images: bool = True
    max_cases: int = 4                       # pictures per field are made for at most this many cases
    max_images: int = 24                     # pictures of the whole report
    title: str = ""
    checks: bool = True                      # the check of the setup of every analysis at the end
    verification: bool = False               # the table of the verification benchmarks (`feab.app.verification`)
    progress: Callable[[str], None] | None = None


# ------------------------------------------------------------------------------------------------ the pieces of the model
def _rule(doc: Doc, sel) -> str:
    out = []
    if sel.faces:
        out.append(doc.t("rule_faces") + " " + ", ".join(map(str, sel.faces)))
    if sel.parts:
        out.append(doc.t("rule_parts") + " " + ", ".join(sel.parts))
    if sel.plane is not None:
        out.append(f"{doc.t('rule_plane')} n={fmt(sel.plane.normal)} p={fmt(sel.plane.point)} tol={fmt(sel.plane.tol)}")
    if sel.box is not None:
        out.append(f"{doc.t('rule_box')} {fmt(sel.box.lo)} .. {fmt(sel.box.hi)}")
    if sel.sphere is not None:
        out.append(f"{doc.t('rule_sphere')} {fmt(sel.sphere.center)} r {sel.sphere.radius:g}")
    return "; ".join(out) or doc.t("rule_all")


def _selection_faces_area(mesh, sel) -> tuple[list[int], float | None]:
    """Geometry faces of a selection and their area (mm2) on the mesh; ([], None) without a mesh."""
    if mesh is None or not len(mesh.surface[0]):
        return [], None
    from feab.discrete import resolve_selection
    from feab.kernel import integrate
    try:
        idx = resolve_selection(sel, mesh)
    except Exception:                                             # a selection of another model
        return [], None
    tris, tri_face, _ = mesh.surface
    return sorted({int(f) for f in tri_face[idx]}), float(integrate.face_area(mesh.nodes, tris[idx]))


def _feature_params(f, schema: dict) -> str:
    props = (schema.get(f.KIND) or {}).get("properties", {})
    out = []
    for k, v in dump(f).items():
        if k in ("kind", "name") or field_role(k) in ("selection", "selections") or v is None or v == [] or v == {} or v == "":
            continue
        unit = (props.get(k) or {}).get("unit", "")
        name = i18n.tr(props[k]["title"]) if (props.get(k) or {}).get("title") else i18n.field_title(k, f.KIND)
        text = i18n.enum_title(v, k) if isinstance(v, str) and v in ((props.get(k) or {}).get("enum") or ()) else fmt(v)
        out.append(f"{name} = {text}" + (f" {unit}" if unit and not isinstance(v, (str, dict)) else ""))
    return "; ".join(out)


def _mesh_stats(mesh) -> dict:
    out = {"nodes": mesh.n_nodes, "elements": int(len(mesh.elements)), "faces": int(len(np.unique(mesh.surface[1])))}
    if mesh.is_hex:                                       # the corner edges 0-1, 1-2, 0-4 of every hex20 / wedge15 (both: 0-1, 1-2, 0-3 / 0-4)
        el, pairs = mesh.cells, ((0, 1), (1, 2), (0, 4))
    elif len(mesh.tets):
        el, pairs = mesh.tets, ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    else:                                                 # surface parts: the tri6 faces are the elements
        el, pairs = mesh.tris, ((0, 1), (0, 2), (1, 2))
        out["elements"] = int(len(el))
    if len(el):
        c = mesh.nodes[el[:, :5]]
        e = np.stack([np.linalg.norm(c[:, i] - c[:, j], axis=1) for i, j in pairs], axis=1)
        out["edge"] = (float(e.min()), float(e.mean()), float(e.max()))
    return out


def _dof_rows(doc: Doc, mesh, types: set) -> list[tuple[str, int]]:
    """The displacement unknowns of a mesh, before the supports: 3 per node of a solid, 6 per node of a shell, 2 per node of
    a 2D section."""
    n = mesh.n_nodes
    if any(t.startswith("twod_") for t in types):
        return [(doc.t("dof"), 2 * n)]
    from feab.discrete import shell_part_ids             # here: the start of the program loads no solver
    shells = shell_part_ids(mesh)
    if not len(shells):
        return [(doc.t("dof"), 3 * n)]
    on = len(np.unique(mesh.tris[np.isin(mesh.tri_parts[:, 0], shells)]))
    return [(doc.t("dof"), 3 * n + 3 * on)]


def _part_table(doc: Doc, session, mesh) -> None:
    from feab.kernel import integrate
    p = session.project_data()
    rows = []
    shell = not len(mesh.elements)
    for i, pn in enumerate(mesh.part_names):
        mat = p.assignment.get(pn) or p.default_material or (p.materials[0].name if len(p.materials) == 1 else "-")
        if not shell:
            vol = float((integrate.cell_volumes(mesh.nodes, mesh.cells[mesh.cell_part == i]) if mesh.is_hex else
                         integrate.tet_volumes(mesh.nodes, mesh.tets[mesh.tet_part == i])).sum())
            rho = next((m.rho for m in p.materials if m.name == mat), 0.0)
            rows.append([pn, mat, vol, vol * rho * 1000.0])
        else:
            rows.append([pn, mat, "-", "-", p.shell_thickness.get(pn, "-")])
    head = [doc.t("part"), doc.t("material"), doc.t("volume"), doc.t("mass")] + ([doc.t("thickness")] if shell else [])
    doc.table(head, rows, doc.t("parts"))


def _model_section(doc: Doc, session, analyses: list[Analysis], meshes: dict) -> None:
    p = session.project_data()
    doc.h(1, doc.t("model"))
    g = dump(p.geometry)
    rows: list[tuple[str, Any]] = []
    if g["kind"] == "step":
        rows.append((doc.t("geometry_step"), g["path"]))
    else:
        rows.append((doc.t("geometry_boxes"), "; ".join(fmt(b) for b in g["boxes"])))
    first = next((m for m in meshes.values() if m is not None), None)
    if first is not None:
        lo, hi = first.nodes.min(axis=0), first.nodes.max(axis=0)
        rows.append((doc.t("bbox"), f"{fmt(lo)} .. {fmt(hi)}"))
        rows.append((doc.t("dimensions"), fmt(hi - lo)))
    doc.kv(rows, doc.t("geometry"))
    if first is not None:
        _part_table(doc, session, first)
    mats = [[m.name, m.E, m.nu, m.rho * 1e12, *(v or "-" for v in (m.alpha, m.k, m.cp, m.Re, m.Rm))] for m in p.materials]
    doc.table([doc.t("material"), "E [MPa]", "nu [-]", "rho [kg/m3]", "alpha [1/K]", "k [W/mK]", "cp [J/kgK]", "Re [MPa]", "Rm [MPa]"],
              mats, doc.t("materials"))
    used = {s for a in analyses for _, _, _, f in a.feature_slots() for s in selection_names(f)}
    srows = []
    for s in p.selections:
        if s.name not in used:
            continue
        faces, area = _selection_faces_area(first, s)
        srows.append([s.name, _rule(doc, s), ", ".join(map(str, faces)) or "-", area if area is not None else "-"])
    doc.table([doc.t("selection"), doc.t("rule"), doc.t("faces"), doc.t("area")], srows, doc.t("selections"))
    for name, mesh in meshes.items():
        doc.h(2, f"{doc.t('mesh')}: {name}")
        ms = dump(p.mesh_settings(name))
        doc.kv([setting(k, v) for k, v in ms.items() if v not in (None, [], {}, 0.0)], doc.t("mesh_settings"))
        if mesh is None:
            doc.p(doc.t("not_meshed"))
            continue
        st = _mesh_stats(mesh)
        rows = [(doc.t("nodes"), st["nodes"]), (doc.t("elements"), st["elements"]),
                (doc.t("element_type"), "hex20 / wedge15 (C3D20R / C3D20, C3D15)" if mesh.is_hex else
                 "tet10 (C3D10)" if len(mesh.tets) else "tri6 (shell)"),
                *_dof_rows(doc, mesh, {a.type for a in analyses if a.mesh == name}), (doc.t("faces"), st["faces"])]
        if "edge" in st:
            rows.append((doc.t("edge_length"), " / ".join(fmt(x) for x in st["edge"])))
        doc.kv(rows, doc.t("mesh_stats"))


# ------------------------------------------------------------------------------------------------ the setup of an analysis
def _setup_section(doc: Doc, session, a: Analysis, mesh, schema: dict, mod, surf: dict | None, o: Options) -> None:
    p = session.project_data()
    doc.h(2, f"{doc.t('setup')}: {a.name}")
    doc.kv([(doc.t("type"), f"{type_name(doc.lang, a.type)} ({a.type})"), (doc.t("mesh"), a.mesh)], doc.t("analysis"))
    eff = {**dict(getattr(mod, "SETTINGS", {})), **a.settings}
    rows = [[*setting(k, "-" if v is None else v), doc.t("entered") if k in a.settings else doc.t("default")] for k, v in eff.items()]
    doc.table([doc.t("setting"), doc.t("value"), ""], rows, doc.t("settings"))
    if a.links:
        doc.table([doc.t("setting"), doc.t("analysis")], [[i18n.role_title(k), v] for k, v in a.links.items()], doc.t("links"))

    def _faces(f) -> tuple[str, str]:
        names = selection_names(f)
        fl, ar = [], 0.0
        for n in names:
            s = next((x for x in p.selections if x.name == n), None)
            if s is None:
                continue
            faces, area = _selection_faces_area(mesh, s)
            fl += faces
            ar += area or 0.0
        return ", ".join(map(str, sorted(set(fl)))) or "-", (fmt(ar) if ar else "-")
    head = [doc.t("kind"), doc.t("selection"), doc.t("faces"), doc.t("area"), doc.t("parameters")]
    for title, feats in ((doc.t("supports"), a.supports), (doc.t("connections"), a.connections)):
        rows = []
        for f in feats:
            fc, ar = _faces(f)
            rows.append([kind_title(f.KIND) + (f" '{getattr(f, 'name', '')}'" if getattr(f, "name", "") else ""), ", ".join(selection_names(f)) or getattr(f, "node", "-"),
                         fc, ar, _feature_params(f, schema)])
        doc.table(head, rows, title)
    rows = []
    for c in a.cases:
        for f in c.loads:
            fc, ar = _faces(f)
            rows.append([c.name, kind_title(f.KIND), ", ".join(selection_names(f)) or getattr(f, "node", "") or "-", fc, ar, _feature_params(f, schema)])
        if not c.loads:
            rows.append([c.name, "-", "-", "-", "-", "-"])
    doc.table([doc.t("load_case"), doc.t("kind"), doc.t("selection"), doc.t("faces"), doc.t("area"), doc.t("parameters")], rows,
              doc.t("loads"))
    if a.probes:
        doc.table([doc.t("kind"), doc.t("parameters")], [[kind_title(f.KIND), _feature_params(f, schema)] for f in a.probes], doc.t("probes"))
    # pictures of the setup
    if o.images and surf is not None and mesh is not None and doc.images < o.max_images:
        from feab.app.checks import Faces
        fc = Faces(session, a.mesh)
        sel = {s.name: s for s in p.selections}

        def ids(feats) -> set[int]:
            out: set[int] = set()
            for f in feats:
                for n in selection_names(f):
                    if n in sel and (r := fc.faces(sel[n])):
                        out |= r
            return out
        sup = ids([*a.supports, *a.connections])
        lod = ids([ld for c in a.cases for ld in c.loads])
        try:
            for i, png in enumerate(images.render_setup(surf, sup, lod, (doc.t("supports"), doc.t("loads")))):
                doc.img(png, f"{doc.t('setup_picture')} - {a.name} ({i + 1}/2)")
        except Exception as e:                                    # a picture must never stop a report
            doc.problems.append(f"setup picture of {a.name}: {e}")


# ------------------------------------------------------------------------------------------------ results
def _result_tables(doc: Doc, summary: dict, ov: dict) -> None:
    """The tables of the results. The per-case values of the result class (`summary`) are laid out by their form; what the result panel
    also shows - reactions with the equilibrium check, modes - comes from `result_overview` (`ov`), the one place that computes it."""
    cases = summary.get("cases") if isinstance(summary.get("cases"), dict) else {}
    if cases:
        _values(doc, cases)
        _envelopes(doc, cases)
        _groups(doc, cases)
        _reactions(doc, ov)
        _members(doc, cases)
    _modes(doc, ov.get("modes") or [])
    top = {k: v for k, v in summary.items() if k not in ("cases", "modes", "info") and k not in APART and isinstance(v, (int, float, str, bool))}
    for k in ("arc_length", "topology"):
        top.update({kk: v for kk, v in (summary.get(k) or {}).items() if isinstance(v, (int, float))})
    doc.kv([(column(k), v) for k, v in top.items()], doc.t("other_results"))


def _case_values(cases: dict, kind: type | tuple[type, ...]) -> list[str]:
    """The keys of the values of a type in any case; the number of a node says nothing in a report."""
    return list(dict.fromkeys(k for c in cases.values() for k, v in c.items()
                              if isinstance(v, kind) and k not in APART and not k.startswith("at_node")))


def _values(doc: Doc, cases: dict) -> None:
    """The largest values of every case, one row per case."""
    keys = [k for k in _case_values(cases, (int, float, str, bool)) if k != "time_s" or any(c.get(k) for c in cases.values())]
    if keys:
        doc.table([doc.t("case")] + [column(k) for k in keys],
                  [[result_text(name, "case")] + [c.get(k, "-") for k in keys] for name, c in cases.items()], doc.t("max_values"))


def _is_envelope(v: Any) -> bool:
    return isinstance(v, dict) and ("max" in v or "peak" in v) and set(v) <= {"max", "at_node", "max_3sigma", "peak", "at_Hz"}


def _envelopes(doc: Doc, cases: dict) -> None:
    """A response over the frequencies: the largest value of every quantity, its 3 sigma and the frequency of the peak."""
    rows = [[result_text(name, "case"), column(k), v.get("max", v.get("peak")), v.get("max_3sigma", "-"), v.get("at_Hz", "-")]
            for name, c in cases.items() for k, v in c.items() if _is_envelope(v)]
    used = [j for j in range(5) if j < 3 or any(r[j] != "-" for r in rows)]
    head = [doc.t("case"), doc.t("quantity"), column("max"), column("max_3sigma"), column("at_Hz")]
    doc.table([head[j] for j in used], [[r[j] for j in used] for r in rows], doc.t("max_values"))


def _groups(doc: Doc, cases: dict) -> None:
    """The other values by a name of the user: the heat flow of every boundary."""
    for k in _case_values(cases, dict):
        cols = list(dict.fromkeys(kk for c in cases.values() if not _is_envelope(c.get(k)) for kk in (c.get(k) or {})))
        if cols:
            doc.table([doc.t("case")] + cols, [[result_text(name, "case")] + [(c.get(k) or {}).get(kk, "-") for kk in cols] for name, c in cases.items()],
                      column(k))


def _members(doc: Doc, cases: dict) -> None:
    """The largest internal forces of the members of a frame, the most stressed members of every case first."""
    from feab.post import FRAME_FORCES
    rows, total = [], 0
    for name, c in cases.items():
        members = c.get("members") or {}
        total = max(total, len(members))
        for m in sorted(members, key=lambda m: -abs(members[m]["sigma"]["value"]))[:MAX_MEMBERS]:
            d = members[m]
            rows.append([result_text(name, "case"), m, *(d[q]["value"] for q in FRAME_FORCES), abs(d["sigma"]["value"]), d["max_displacement_mm"]])
    doc.table([doc.t("case"), doc.t("member"), *(f"{q} [{'N mm' if q[0] in 'TM' else 'N'}]" for q in FRAME_FORCES), "σ [MPa]", "|U| [mm]"], rows,
              doc.t("members"))
    if total > MAX_MEMBERS:
        doc.p(doc.t("members_note").format(shown=MAX_MEMBERS, total=total))


def _modes(doc: Doc, modes: list[dict]) -> None:
    """The natural frequencies with their effective masses, or the load factors of the buckling modes."""
    if not modes:
        return
    if "frequency_Hz" not in modes[0]:
        return doc.table([doc.t("mode"), doc.t("load_factor")], [[m.get("mode", ""), m.get("load_factor", "-")] for m in modes], doc.t("buckling_modes"))
    rows = []
    for m in modes:
        em = m.get("effective_mass_ratio") or {}
        rows.append([m.get("mode", ""), m["frequency_Hz"], doc.t("yes") if m.get("rigid") else "",
                     " / ".join(fmt(em.get(c)) for c in "xyz") if em else "-"])
    doc.table([doc.t("mode"), doc.t("frequency"), doc.t("rigid"), doc.t("eff_mass")], rows, doc.t("modes"))


def _reactions(doc: Doc, ov: dict) -> None:
    """Reactions of the supports per case with their sum and the equilibrium verdict of `result_overview`: Fx, Fy, Fz, of a shell also
    Mx, My, Mz about the origin, of a frame Mx, My, Mz about the supported node (they have no sum). The heat flows have a table of their own."""
    balance = {b["case"]: b for b in ov.get("balance", [])}
    rows, cls = [], []
    comps = ["Fx", "Fy", "Fz"]
    frame = str(ov.get("kind", "")).startswith("frame")
    if any(len(r["values"]) == 6 for r in ov.get("reactions", [])):
        comps += ["Mx", "My", "Mz"]
    for name in dict.fromkeys(r["case"] for r in ov.get("reactions", [])):
        mine = [r for r in ov["reactions"] if r["case"] == name and r["components"] == comps]
        for r in mine:
            v = r["values"]
            rows.append([result_text(name, "case"), r["support"], *v[:3], float(np.linalg.norm(v[:3])), *v[3:], ""])
            cls.append("")
        if mine:
            b = balance[name]
            tot, ok = b["sum"], b["ok"]
            verdict = doc.t("equilibrium_unknown" if ok is None else "equilibrium_ok" if ok else "equilibrium_bad")
            rows.append([result_text(name, "case"), doc.t("sum"), *tot[:3], float(np.linalg.norm(tot[:3])), *(["-"] * 3 if frame else tot[3:]),
                         f"{doc.t('equilibrium')}: {fmt(b['imbalance'])} - {verdict}"])
            cls.append("bad" if ok is False else "sum")
    doc.table([doc.t("case"), doc.t("support"), "Fx [N]", "Fy [N]", "Fz [N]", "|F| [N]",
               *(f"{c} [N mm]" for c in comps[3:]), ""], rows, doc.t("reactions"), cls)


def _safety(doc: Doc, ov: dict) -> None:
    """Safety against Re and Rm per part and case (the rows of `result_overview`)."""
    rows = [[result_text(r["case"], "case"), r["part"], r["material"] or "-", r["max_von_mises_MPa"], r["Re"] or "-", r["Rm"] or "-",
             "-" if r["safety_Re"] is None else r["safety_Re"], "-" if r["safety_Rm"] is None else r["safety_Rm"]]
            for r in ov.get("safety", [])]
    if rows:
        doc.table([doc.t("case"), doc.t("part"), doc.t("material"), doc.t("max_vm"), "Re [MPa]", "Rm [MPa]", doc.t("sf_yield"),
                   doc.t("sf_ultimate")], rows, doc.t("safety"))
        doc.p(doc.t("safety_note"))


def _wanted(name: str, o: Options, default: set[str]) -> bool:
    if o.fields:
        return any(f.lower() in name.lower() for f in o.fields)
    return name in default


def _result_pictures(doc: Doc, a: Analysis, mesh, surf: dict, view, o: Options) -> None:
    from feab.ui.scene import auto_scale
    names = list(view.fields)
    default = {view.default_field}
    default |= {n for n in names if n.startswith("|U|")}                  # displacement magnitude beside the stress
    if o.cases:
        ks = [k for k, c in enumerate(view.cases) if c in o.cases]
    else:
        ks = list(range(min(len(view.cases), o.max_cases)))
    for fname in names:
        if not _wanted(fname, o, default):
            continue
        for k in ks:
            if doc.images >= o.max_images:
                return
            if o.progress:
                o.progress(f"{a.name}: {fname} / {view.cases[k]}")
            try:
                disp = view.displacement(k, -1)
                scale = auto_scale(mesh.nodes, disp) if disp is not None else 0.0
                png = images.render_result(surf, mesh.nodes, view.field(fname, k, -1), fname, disp, scale, lang=doc.lang)
                cap = f"{a.name} - {result_text(fname, 'field')}, {doc.t('case_label')} {result_text(view.cases[k], 'case')}"
                doc.img(png, cap + (f"; {doc.t('deformed_note')[:-1]} x{scale:.3g}" if disp is not None and scale else ""))
            except Exception as e:                                # a picture must never stop a report
                doc.problems.append(f"picture {a.name} {fname}: {e}")
                return


def _results_section(doc: Doc, session, a: Analysis, mesh, surf: dict | None, o: Options) -> None:
    from feab.app.results_api import describe
    st = session.state(a.name)
    doc.h(2, f"{doc.t('results')}: {a.name}")
    if st != "up_to_date":
        doc.note("warning", f"{doc.t('not_solved')} ({st})")
        return
    res = session.results(a.name)
    summary = session.run("summary", analysis=a.name)
    ov = session.run("result_overview", analysis=a.name)
    _result_tables(doc, summary, ov)
    view = describe(res, mesh.n_nodes if mesh is not None else 0)
    _safety(doc, ov)
    info = summary.get("info") or {}
    solver = [(k, v) for k, v in ((doc.t("engine"), (info.get("plan") or {}).get("engine")), (doc.t("precision"), (info.get("plan") or {}).get("precision")),
                                  (doc.t("dof"), info.get("dof")), (doc.t("free_dof"), info.get("free_dof")),
                                  (doc.t("solve_time"), sum((info.get("times_s") or {}).values()) or None)) if v is not None]
    doc.kv(solver, doc.t("solver"))
    for w in ov.get("warnings", []):
        doc.note("warning", i18n.problem(w))
    if o.images and surf is not None and mesh is not None and view.fields and view.cases:
        _result_pictures(doc, a, mesh, surf, view, o)


# ------------------------------------------------------------------------------------------------ the whole report
def build_document(session, names: list[str], o: Options) -> Doc:
    """Everything a report says about the analyses `names` of the session, in the language `o.lang`."""
    with i18n.speaking(o.lang):
        return _build(session, names, o)


def _build(session, names: list[str], o: Options) -> Doc:
    from feab.analyses import TYPES
    from feab.app.checks import Faces
    from feab.ui.scene import surface_triangles
    doc = Doc(o.lang)
    p = session.project_data()
    analyses = [p.analysis(n) for n in names]
    schema = session.run("feature_kinds")
    use_images = o.images and images.available()
    if o.images and not use_images:
        doc.problems.append(doc.t("pictures_unavailable") + f" ({images.unavailable_reason()})")
    meshes: dict[str, Any] = {}
    for a in analyses:
        if not getattr(TYPES.get(a.type), "SOLVES_PROJECT", False) and a.mesh not in meshes:
            meshes[a.mesh] = session.cached_mesh(a.mesh)
    surfs = {n: (surface_triangles(m) if m is not None else None) for n, m in meshes.items()}
    if use_images and not any(s is not None for s in surfs.values()):          # no mesh: the preview of the geometry, if any
        pv = Faces(session, DEFAULT_MESH).preview
        if pv is not None:
            surfs = {n: pv.surface() for n in meshes} or {DEFAULT_MESH: pv.surface()}

    title = o.title or doc.t("title")
    import feab
    doc.blocks.append({"t": "title", "text": title, "rows": [
        (doc.t("project"), session.path.name if session.path else doc.t("untitled")),
        (doc.t("analyses"), ", ".join(f"{a.name} ({type_name(doc.lang, a.type)})" for a in analyses)),
        (doc.t("generated"), dt.datetime.now().strftime("%Y-%m-%d %H:%M")),
        (doc.t("program"), f"FEAB {feab.__version__}")]})
    doc.p(doc.t("unit_note"))
    _model_section(doc, session, analyses, meshes)
    first_surf = next((s for s in surfs.values() if s is not None), None)
    if use_images and first_surf is not None:
        try:
            doc.img(images.render_parts(first_surf), doc.t("setup_parts"))
        except Exception as e:                                        # a picture must never stop a report
            doc.problems.append(f"picture of the parts: {e}")
    for a in analyses:
        if o.progress:
            o.progress(a.name)
        mesh = meshes.get(a.mesh)
        surf = surfs.get(a.mesh) if use_images else None
        doc.h(1, f"{doc.t('analysis')}: {a.name}")
        _setup_section(doc, session, a, mesh, schema, TYPES.get(a.type), surf, o)
        _results_section(doc, session, a, mesh, surf, o)
    if o.checks:
        doc.h(1, doc.t("warnings"))
        items = [(a.name, it) for a in analyses for it in session.run("check_setup", analysis=a.name)]
        for name, it in items:
            doc.note(it["level"], f"{name} - {i18n.phrase(it['item'])}: {i18n.problem(it['message'])}")
        if not items:
            doc.p(doc.t("no_warnings"))
    if o.verification:
        _verification(doc, session)
    _reproducibility(doc, session)
    for msg in doc.problems:
        doc.note("warning", msg)
    return doc


def _verification(doc: Doc, session) -> None:
    """The verification gate: per benchmark quantity the reference, the FEAB value, the deviation and the tolerance."""
    r = session.run("verification")
    doc.h(1, doc.t("verification"))
    doc.p(doc.t("verification_note").format(passed=r["passed"], total=r["total"]))
    doc.table([doc.t("benchmark"), doc.t("quantity"), doc.t("reference"), "FEAB", doc.t("deviation"), doc.t("tolerance"),
               doc.t("source")],
              [[i18n.phrase(x["title"]), f"{i18n.phrase(x.get('quantity', ''))} [{x.get('unit', '')}]", fmt(x.get("reference")), fmt(x.get("feab")),
                f"{100 * x['deviation']:.3g} %" if x.get("deviation") is not None else x.get("error", ""),
                f"{100 * x['tolerance']:.3g} %" if x.get("tolerance") is not None else "", x.get("source", "")]
               for x in r["rows"]])


def _reproducibility(doc: Doc, session) -> None:
    """The versions, the project hash and the mesh settings (`feab.app.environment`): what the results depend on."""
    r = session.run("reproducibility")
    doc.h(1, doc.t("reproducibility"))
    rows = [("FEAB", r["feab"] + (f" (git {r['feab_commit']})" if r["feab_commit"] else "")), ("Python", r["python"]),
            (doc.t("system"), r["platform"])]
    rows += [(k, v) for k, v in r["packages"].items() if v]
    rows.append(("CalculiX", r["calculix"]["version"] if r["calculix"] else doc.t("not_found")))
    rows.append((doc.t("project_hash"), r["project_sha256"]))
    doc.kv(rows)
    doc.table([doc.t("mesh"), doc.t("mesh_settings_col")], [[name, ", ".join(f"{k} {fmt(v)}" for k, v in (setting(*x) for x in st.items() if x[1] not in (None, [], {}, "")))]
                                                    for name, st in r["meshes"].items()])
