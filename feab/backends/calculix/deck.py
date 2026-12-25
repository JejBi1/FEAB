"""CalculiX input deck (.inp) from a structural DiscreteModel.

What is written (all from the one DiscreteModel, so both solvers see the same model):
- *NODE (set NALL) and *ELEMENT TYPE=C3D10 - the FEAB tet10 node order IS the C3D10 order, nodes and elements are
  numbered from 1 in the FEAB order (node i -> i + 1, element e -> e + 1); a hex mesh (`dm.arrays["cells"]`) gives
  C3D20R (or C3D20, `dm.info["element"]`) and C3D15 in the same numbering (`Mesh` keeps the CalculiX node orders);
- one ELSET and one *MATERIAL per (material, density) group: isotropic *ELASTIC (E, nu recovered from the 6 x 6 of
  `Ctab`, or *ELASTIC TYPE=ANISO with the 21 constants of an anisotropic one), *DENSITY, *EXPANSION when the model has a temperature change;
- the constrained DOFs as *BOUNDARY with their prescribed values (zero for *FREQUENCY);
- the external loads as *CLOAD from the FEAB consistent nodal forces `F` (not as *DLOAD: CalculiX would integrate the
  pressure itself and the load vectors would differ);
- the temperature change dT = T - T_ref of every case as *TEMPERATURE with *INITIAL CONDITIONS 0 and *EXPANSION ZERO=0;
  with temperature-dependent materials (`temperature_tables` in the info, `T_ref` in the arrays) the absolute temperature
  T_ref + dT, *INITIAL CONDITIONS T_ref and per material *ELASTIC (E, nu, T) and *EXPANSION, ZERO=T_ref (alpha, T) at the
  points of its table (CalculiX interpolates linearly and keeps the end values, the convention of `feab.kernel.temperature`);
- procedures: `static` = one *STATIC step per load case (OP=NEW, so the steps are independent), `modal` = one
  *FREQUENCY step. Equation solver SPOOLES (the one of the FEA Studio build `ccx_spooles`).

User text (titles, case and material names) appears only in comment lines and on the title line of *HEADING, and goes
through `text()`: ASCII, one line, no leading '*', so a name cannot start a new card. Sets and materials get numbered
names (EG<n>, M<n>), never user names.
"""
from __future__ import annotations

import re
from itertools import chain
from pathlib import Path

import numpy as np

from feab.backends import elastic_constants as _elastic_constants, groups, is_isotropic, upper_21
from feab.discrete import DiscreteModel

_CTRL = re.compile(r"[\x00-\x1f\x7f-\x9f  ]")
_LEAD = re.compile(r"^[\s*]+")             # blanks and stars at the start of a user text


class DeckError(ValueError):
    """The model has something the CalculiX deck cannot express (yet)."""


def text(s, limit: int = 120) -> str:
    """User text in the deck: ASCII only, on ONE line of at most `limit` characters, beginning with no '*' even after
    blanks (' *INCLUDE' or '* *INCLUDE' on a line of its own would be a card; a newline in a name would start a new line,
    and ccx reads a line longer than 1319 characters in pieces, each piece a line of its own)."""
    return _LEAD.sub("", _CTRL.sub(" ", str(s)).encode("ascii", "replace").decode("ascii")).strip()[:limit].rstrip()


def _f(x: float) -> str:
    return "%.12e" % float(x)            # 13 significant digits in at most 20 characters (ccx reads 20), always with a point


fmt = _f            # public names for the input writers outside this package (optional modules)


def elastic_constants(C: np.ndarray) -> tuple[float, float]:
    """E, nu of an isotropic 6 x 6 elasticity (Voigt xx yy zz xy xz yz, engineering shear); DeckError otherwise."""
    return _elastic_constants(C, DeckError, "the CalculiX deck")


def _lines(fmt: str, rows) -> str:
    """`fmt % row` and a newline for every row (an array, or tuples), formatted in one operation."""
    rows = rows.tolist() if isinstance(rows, np.ndarray) else list(rows)
    return ((fmt + "\n") * len(rows)) % tuple(chain.from_iterable(rows)) if rows else ""


def per_line(items, k: int) -> str:
    """The strings `items`, `k` to a line, separated by ', '."""
    items = list(items)
    return "".join(", ".join(items[i:i + k]) + "\n" for i in range(0, len(items), k))


REAL = "%.12e"      # the format of `_f`, for whole columns in `_lines` (the floats of an array's tolist())

# ------------------------------------------------------------------------------------------------ cards of every element family
lines = _lines


def node_card(nodes: np.ndarray, dim: int = 3) -> str:
    """*NODE of the set NALL, numbered from 1; dim 2 (2D elements): x, y and z = 0."""
    xyz = np.asarray(nodes, np.float64)[:, :dim].T.tolist()
    return "*NODE, NSET=NALL\n" + _lines(f"%d, {REAL}, {REAL}, " + ("0" if dim == 2 else REAL), zip(range(1, len(nodes) + 1), *xyz))


ENGINEERING = ("E1", "E2", "E3", "nu12", "nu13", "nu23", "G12", "G13", "G23")


def material_card(label: str, name, E: float, nu: float, rho: float = 0.0, alpha: float | None = None, cards: str = "",
                  C: np.ndarray | None = None, eng: dict | None = None, table: dict | None = None) -> str:
    """Comment, *MATERIAL `label`, *ELASTIC (isotropic E, nu; TYPE=ANISO with the 21 constants of the global 6 x 6 `C`; or
    TYPE=ENGINEERING CONSTANTS of `eng` {E1 ... G23} in the axes of an *ORIENTATION; none when `cards` starts with
    *HYPERELASTIC), `cards` (e.g. *PLASTIC), *DENSITY
    (rho > 0) and *EXPANSION (alpha is not None). `table` (`temperature_cards`): the temperature-dependent *ELASTIC and
    *EXPANSION data lines in place of the constant ones."""
    if eng is not None:
        v = [_f(eng[k]) for k in ENGINEERING]
        el = "*ELASTIC, TYPE=ENGINEERING CONSTANTS\n" + ", ".join(v[:8]) + "\n" + v[8] + "\n"
    elif C is not None:
        d = [_f(v) for v in upper_21(C)]                # D1111 D1122 D2222 D1133 D2233 D3333 D1112 ... D2323 (= the Voigt order)
        el = "*ELASTIC, TYPE=ANISO\n" + ", ".join(d[:8]) + "\n" + ", ".join(d[8:16]) + "\n" + ", ".join(d[16:]) + "\n"
    else:
        tab_el = (table or {}).get("elastic")
        el = "" if cards.startswith("*HYPERELASTIC") else f"*ELASTIC\n{tab_el}" if tab_el else f"*ELASTIC\n{_f(E)}, {_f(nu)}\n"
    tab_ex = (table or {}).get("expansion")
    expansion = "" if alpha is None else \
        f"*EXPANSION, ZERO={_f((table or {}).get('zero', 0.0))}\n" + (tab_ex or f"{_f(alpha)}\n")
    return (f"** material: {text(name)}\n*MATERIAL, NAME={label}\n{el}{cards}"
            + (f"*DENSITY\n{_f(rho)}\n" if rho > 0 else "") + expansion)


def temperature_cards(dm: DiscreteModel, mi: int, E: float, nu: float, alpha: float | None) -> dict | None:
    """The data lines of material `mi` at the points of its temperature table: {'elastic': 'E, nu, T' lines (when the table
    gives E or nu), 'expansion': 'alpha, T' lines (alpha), 'zero': T_ref}; None without a table or a temperature load."""
    from feab.kernel import temperature as kt
    tabs = dm.info.get("temperature_tables")
    if not tabs or "T_ref" not in dm.arrays or mi >= len(tabs) or not tabs[mi]:
        return None
    tab, out = tabs[mi], {"zero": float(dm.arrays["T_ref"][0])}
    if kt.given(tab, "E") or kt.given(tab, "nu"):
        T = np.unique(np.concatenate([kt.points(tab, "E")[0], kt.points(tab, "nu")[0]]))
        out["elastic"] = _lines("%s, %s, %s", zip(map(_f, kt.property_at(tab, "E", E, T)), map(_f, kt.property_at(tab, "nu", nu, T)),
                                                  map(_f, T)))
    if alpha is not None and kt.given(tab, "alpha"):
        T = kt.points(tab, "alpha")[0]
        out["expansion"] = _lines("%s, %s", zip(map(_f, kt.property_at(tab, "alpha", alpha, T)), map(_f, T)))
    return out


def reference_temperature(dm: DiscreteModel) -> float:
    """The temperature of the deck at dT = 0: T_ref with temperature-dependent materials (absolute temperatures), else 0."""
    return float(dm.arrays["T_ref"][0]) if "T_ref" in dm.arrays and dm.info.get("temperature_tables") else 0.0


def boundary_card(fixed: np.ndarray, values: np.ndarray, op: str = "", ncomp: int = 3) -> str:
    """*BOUNDARY of the constrained DOFs (numbered node * ncomp + component) with their values ('' without constrained DOFs)."""
    if not len(fixed):
        return ""
    d = np.asarray(fixed, np.int64)
    c = (d % ncomp + 1).tolist()
    return f"*BOUNDARY{op}\n" + _lines(f"%d, %d, %d, {REAL}", zip((d // ncomp + 1).tolist(), c, c, np.asarray(values, np.float64).tolist()))


def cload_card(f: np.ndarray, op: str = "", ncomp: int = 3) -> str:
    """*CLOAD of the non-zero entries of the nodal load vector f (an empty *CLOAD is not accepted: one zero entry then)."""
    nz = np.nonzero(f)[0]
    return f"*CLOAD{op}\n" + (_lines(f"%d, %d, {REAL}", zip((nz // ncomp + 1).tolist(), (nz % ncomp + 1).tolist(),
                                                         np.asarray(f[nz], np.float64).tolist())) if len(nz)
                              else f"1, 1, {_f(0.0)}\n")


def check_model(dm: DiscreteModel, constraints: bool = False) -> None:
    """Refuse what the deck cannot hold; `constraints` = the writer handles the constraint equations (nonlinear_static,
    `feab.backends.calculix.constraints`)."""
    if dm.ncomp != 3:
        raise DeckError("the CalculiX backend writes structural models only (3 DOFs per node)")
    if not constraints and any(k.startswith("con_") for k in dm.arrays):
        raise DeckError("constraint equations between nodes (FE bolts, rigid faces, supports in local axes) are written to the "
                        "CalculiX deck of the nonlinear analyses only")
    if any(k.startswith("blk_") for k in dm.arrays):
        raise DeckError("surface springs (elastic support) and point or surface masses are not written to the CalculiX deck")
    if dm.tets.ndim != 2 or dm.tets.shape[1] != 10:
        raise DeckError("only tet10 (C3D10) meshes are written to the CalculiX deck")


def n_elements(dm: DiscreteModel) -> int:
    """Number of solid elements of the deck: tet10, or the hex20 / wedge15 cells of a hex mesh."""
    return len(dm.arrays["cells"]) if "cells" in dm.arrays else len(dm.tets)


def element_cards(dm: DiscreteModel, els: np.ndarray, elset: str) -> str:
    """*ELEMENT cards of the elements `els` in the set `elset`: C3D10, or C3D20R / C3D20 and C3D15 of a hex mesh."""
    cells = dm.arrays.get("cells")
    if cells is None:
        return f"*ELEMENT, TYPE=C3D10, ELSET={elset}\n" + _lines("%d" + ", %d" * 10, np.column_stack([els + 1, dm.tets[els] + 1]))
    out = ""
    wedge = cells[els, 15] < 0
    for typ, e, w in ((dm.info.get("element", "C3D20R"), els[~wedge], 20), ("C3D15", els[wedge], 15)):
        if len(e):           # ccx reads at most 16 entries per line: the element number and 15 nodes, the rest continues
            rows = np.column_stack([e + 1, cells[e, :w] + 1])
            out += f"*ELEMENT, TYPE={typ}, ELSET={elset}\n" + _lines(", ".join(["%d"] * 16) + ",\n" + ", ".join(["%d"] * (w - 15)), rows)
    return out


def model_cards(dm: DiscreteModel, title: str, default_title: str, dT, extra) -> tuple[list[str], list[dict], list]:
    """Heading, nodes, elements and one material + section per group (`groups`), *INITIAL CONDITIONS with a temperature
    change dT. `extra(material index, density, alpha)` -> (cards after *ELASTIC, entries of the material info).
    Returns (cards, material info, groups)."""
    alpha = dm.arrays.get("alpha")
    if dT is not None and alpha is None:
        raise DeckError("a temperature change needs the thermal expansion coefficients (alpha)")
    grp = groups(dm)
    names = dm.info.get("materials", [])
    out = ["*HEADING\n", (text(title) or default_title) + "\n",
           "** written by FEAB (GPL-3.0-or-later); CalculiX runs as a separate program\n", node_card(dm.nodes)]
    for gi, (_, _, els) in enumerate(grp):
        out.append(element_cards(dm, els, f"EG{gi + 1}"))
    mats = []
    for gi, (mi, rho, els) in enumerate(grp):
        iso = is_isotropic(dm.Ctab[mi])
        E, nu = elastic_constants(dm.Ctab[mi]) if iso else (float("nan"), float("nan"))
        mname = names[mi] if mi < len(names) else f"material {mi + 1}"
        a = float(alpha[mi]) if dT is not None else None
        cards, info = extra(mi, rho, a)
        tab = temperature_cards(dm, mi, E, nu, a)
        out.append(material_card(f"M{gi + 1}", mname, E, nu, rho, a, cards, None if iso else dm.Ctab[mi], table=tab))
        if tab:
            info = {**info, "temperature_table": True}
        out.append(f"*SOLID SECTION, ELSET=EG{gi + 1}, MATERIAL=M{gi + 1}\n")
        mats.append({"elset": f"EG{gi + 1}", "material": mname, **({"E": E, "nu": nu} if iso else {"anisotropic": True}), **info,
                     "elements": int(len(els))})
    if dT is not None:
        out.append(f"*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL, {_f(reference_temperature(dm))}\n")
    return out, mats, grp


def load_cards(dm: DiscreteModel, k: int, op: str, dT, fac: float = 1.0) -> str:
    """*BOUNDARY, *CLOAD and *TEMPERATURE of a step: fac x the prescribed values, forces and dT of load case k (the
    temperature T_ref + fac dT with temperature-dependent materials, `reference_temperature`)."""
    fixed = np.nonzero(dm.fixed)[0]
    g = dm.arrays["case_g"][:, k] if "case_g" in dm.arrays else dm.g        # values per load case (`discrete.builder._add_case_values`)
    out = boundary_card(fixed, fac * g[fixed], op) + cload_card(fac * dm.F[:, k], op)
    if dT is not None:
        out += temperature_card(dm, fac * dT[:, k])
    return out


def temperature_card(dm: DiscreteModel, dT: np.ndarray) -> str:
    """*TEMPERATURE, OP=NEW of the nodal temperature changes dT (n,): T_ref + dT with temperature-dependent materials
    (`reference_temperature`), else dT."""
    T0 = reference_temperature(dm)
    T = np.asarray(T0 + dT if T0 else dT, np.float64)
    return "*TEMPERATURE, OP=NEW\n" + _lines(f"%d, {REAL}", zip(range(1, len(T) + 1), T.tolist()))


def write_deck(dm: DiscreteModel, path: str | Path, procedure: str = "static", modes: int = 10, title: str = "") -> dict:
    """Write the deck of `procedure` ('static' | 'modal'); returns what was written (counts, material constants)."""
    check_model(dm)
    if procedure not in ("static", "modal"):
        raise DeckError(f"unknown CalculiX procedure {procedure!r} (static, modal)")
    dT = dm.arrays.get("dT") if procedure == "static" else None
    if procedure == "modal" and any(rho <= 0 for _, rho, _ in groups(dm)):
        raise DeckError("every material needs a density for natural frequencies")
    out, mats_info, _ = model_cards(dm, title, "FEAB model", dT, lambda mi, rho, a: ("", {"rho": rho, "alpha": a}))
    fixed = np.nonzero(dm.fixed)[0]
    if procedure == "static":
        for k, case in enumerate(dm.case_names):
            op = "" if k == 0 else ", OP=NEW"
            out.append(f"** load case {k + 1}: {text(case)}\n*STEP\n*STATIC, SOLVER=SPOOLES\n{load_cards(dm, k, op, dT)}"
                       "*NODE PRINT, NSET=NALL\nU, RF\n*EL FILE\nS\n*END STEP\n")
    else:
        if modes < 1:
            raise DeckError("modes must be at least 1")
        out.append(f"*STEP\n*FREQUENCY, SOLVER=SPOOLES\n{int(modes)}\n{boundary_card(fixed, np.zeros(len(fixed)))}"
                   "*NODE FILE\nU\n*END STEP\n")
    Path(path).write_text("".join(out), encoding="ascii", newline="\n")
    return {"procedure": procedure, "nodes": len(dm.nodes), "elements": n_elements(dm), "materials": mats_info,
            "boundary_dofs": int(len(fixed)), "cases": list(dm.case_names) if procedure == "static" else [],
            "modes": int(modes) if procedure == "modal" else 0, "thermal": dT is not None}
