"""CalculiX input deck (.inp) from a structural DiscreteModel.

What is written (all from the one DiscreteModel, so both solvers see the same model):
- *NODE (set NALL) and *ELEMENT TYPE=C3D10 - the FEAB tet10 node order IS the C3D10 order, nodes and elements are
  numbered from 1 in the FEAB order (node i -> i + 1, element e -> e + 1);
- one ELSET and one *MATERIAL per (material, density) group: isotropic *ELASTIC (E, nu recovered from the 6 x 6 of
  `Ctab`, or *ELASTIC TYPE=ANISO with the 21 constants of an anisotropic one), *DENSITY, *EXPANSION when the model has a temperature change;
- the constrained DOFs as *BOUNDARY with their prescribed values (zero for *FREQUENCY);
- the external loads as *CLOAD from the FEAB consistent nodal forces `F` (not as *DLOAD: CalculiX would integrate the
  pressure itself and the load vectors would differ);
- the temperature change dT = T - T_ref of every case as *TEMPERATURE with *INITIAL CONDITIONS 0 and *EXPANSION ZERO=0;
- procedures: `static` = one *STATIC step per load case (OP=NEW, so the steps are independent), `modal` = one
  *FREQUENCY step. Equation solver SPOOLES (the one of the FEA Studio build `ccx_spooles`).

User text (titles, case and material names) only appears in comment lines and goes through `text()`: ASCII, one line,
no leading '*', so a name cannot start a new card.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from feab.backends import elastic_constants as _elastic_constants, groups, is_isotropic, upper_21
from feab.discrete import DiscreteModel

_CTRL = re.compile(r"[\x00-\x1f\x7f-\x9f  ]")


class DeckError(ValueError):
    """The model has something the CalculiX deck cannot express (yet)."""


def text(s) -> str:
    """User text in the deck: ASCII only, on ONE line, no leading '*' (a newline in a name would start a new card)."""
    return _CTRL.sub(" ", str(s)).encode("ascii", "replace").decode("ascii").lstrip("*").strip()


def _f(x: float) -> str:
    return "%.12e" % float(x)            # 13 significant digits in at most 20 characters (ccx reads 20), always with a point


def elastic_constants(C: np.ndarray) -> tuple[float, float]:
    """E, nu of an isotropic 6 x 6 elasticity (Voigt xx yy zz xy xz yz, engineering shear); DeckError otherwise."""
    return _elastic_constants(C, DeckError, "the CalculiX deck")


def _lines(fmt: str, rows) -> str:
    return "".join(fmt % tuple(r) + "\n" for r in rows)


# ------------------------------------------------------------------------------------------------ cards of every element family
def node_card(nodes: np.ndarray, dim: int = 3) -> str:
    """*NODE of the set NALL, numbered from 1; dim 2 (2D elements): x, y and z = 0."""
    if dim == 2:
        return "*NODE, NSET=NALL\n" + _lines("%d, %s, %s, 0", ((i + 1, _f(x), _f(y)) for i, (x, y, _) in enumerate(nodes)))
    return "*NODE, NSET=NALL\n" + _lines("%d, %s, %s, %s", ((i + 1, _f(x), _f(y), _f(z)) for i, (x, y, z) in enumerate(nodes)))


ENGINEERING = ("E1", "E2", "E3", "nu12", "nu13", "nu23", "G12", "G13", "G23")


def material_card(label: str, name, E: float, nu: float, rho: float = 0.0, alpha: float | None = None, cards: str = "",
                  C: np.ndarray | None = None, eng: dict | None = None) -> str:
    """Comment, *MATERIAL `label`, *ELASTIC (isotropic E, nu; TYPE=ANISO with the 21 constants of the global 6 x 6 `C`; or
    TYPE=ENGINEERING CONSTANTS of `eng` {E1 ... G23} in the axes of an *ORIENTATION), `cards` (e.g. *PLASTIC), *DENSITY
    (rho > 0) and *EXPANSION (alpha is not None)."""
    if eng is not None:
        v = [_f(eng[k]) for k in ENGINEERING]
        el = "*ELASTIC, TYPE=ENGINEERING CONSTANTS\n" + ", ".join(v[:8]) + "\n" + v[8] + "\n"
    elif C is not None:
        d = [_f(v) for v in upper_21(C)]                # D1111 D1122 D2222 D1133 D2233 D3333 D1112 ... D2323 (= the Voigt order)
        el = "*ELASTIC, TYPE=ANISO\n" + ", ".join(d[:8]) + "\n" + ", ".join(d[8:16]) + "\n" + ", ".join(d[16:]) + "\n"
    else:
        el = f"*ELASTIC\n{_f(E)}, {_f(nu)}\n"
    return (f"** material: {text(name)}\n*MATERIAL, NAME={label}\n{el}{cards}"
            + (f"*DENSITY\n{_f(rho)}\n" if rho > 0 else "")
            + (f"*EXPANSION, ZERO={_f(0.0)}\n{_f(alpha)}\n" if alpha is not None else ""))


def boundary_card(fixed: np.ndarray, values: np.ndarray, op: str = "", ncomp: int = 3) -> str:
    """*BOUNDARY of the constrained DOFs (numbered node * ncomp + component) with their values ('' without constrained DOFs)."""
    if not len(fixed):
        return ""
    return f"*BOUNDARY{op}\n" + _lines("%d, %d, %d, %s", ((d // ncomp + 1, d % ncomp + 1, d % ncomp + 1, _f(v))
                                                         for d, v in zip(fixed, values)))


def cload_card(f: np.ndarray, op: str = "", ncomp: int = 3) -> str:
    """*CLOAD of the non-zero entries of the nodal load vector f (an empty *CLOAD is not accepted: one zero entry then)."""
    nz = np.nonzero(f)[0]
    return f"*CLOAD{op}\n" + (_lines("%d, %d, %s", ((d // ncomp + 1, d % ncomp + 1, _f(f[d])) for d in nz)) if len(nz)
                              else f"1, 1, {_f(0.0)}\n")


def check_model(dm: DiscreteModel, constraints: bool = False) -> None:
    """Refuse what the deck cannot hold; `constraints` = the writer handles the constraint equations (nonlinear_static,
    `feab.backends.calculix.constraints`)."""
    if dm.ncomp != 3:
        raise DeckError("the CalculiX backend writes structural models only (3 DOFs per node)")
    if not constraints and any(k.startswith("con_") for k in dm.arrays):
        raise DeckError("constraint equations between nodes (FE bolts, rigid faces, supports in local axes) are not written to the CalculiX deck yet")
    if any(k.startswith("blk_") for k in dm.arrays):
        raise DeckError("surface springs (elastic support) and point or surface masses are not written yet")
    if dm.tets.ndim != 2 or dm.tets.shape[1] != 10:
        raise DeckError("only tet10 (C3D10) meshes are written to the CalculiX deck")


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
        out.append(f"*ELEMENT, TYPE=C3D10, ELSET=EG{gi + 1}\n")
        out.append(_lines("%d" + ", %d" * 10, np.column_stack([els + 1, dm.tets[els] + 1])))
    mats = []
    for gi, (mi, rho, els) in enumerate(grp):
        iso = is_isotropic(dm.Ctab[mi])
        E, nu = elastic_constants(dm.Ctab[mi]) if iso else (float("nan"), float("nan"))
        mname = names[mi] if mi < len(names) else f"material {mi + 1}"
        a = float(alpha[mi]) if dT is not None else None
        cards, info = extra(mi, rho, a)
        out.append(material_card(f"M{gi + 1}", mname, E, nu, rho, a, cards, None if iso else dm.Ctab[mi]))
        out.append(f"*SOLID SECTION, ELSET=EG{gi + 1}, MATERIAL=M{gi + 1}\n")
        mats.append({"elset": f"EG{gi + 1}", "material": mname, **({"E": E, "nu": nu} if iso else {"anisotropic": True}), **info,
                     "elements": int(len(els))})
    if dT is not None:
        out.append(f"*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL, {_f(0.0)}\n")
    return out, mats, grp


def load_cards(dm: DiscreteModel, k: int, op: str, dT, fac: float = 1.0) -> str:
    """*BOUNDARY, *CLOAD and *TEMPERATURE of a step: fac x the prescribed values, forces and dT of load case k."""
    fixed = np.nonzero(dm.fixed)[0]
    out = boundary_card(fixed, fac * dm.g[fixed], op) + cload_card(fac * dm.F[:, k], op)
    if dT is not None:
        out += "*TEMPERATURE, OP=NEW\n" + _lines("%d, %s", ((i + 1, _f(fac * t)) for i, t in enumerate(dT[:, k])))
    return out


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
    return {"procedure": procedure, "nodes": len(dm.nodes), "elements": int(len(dm.tets)), "materials": mats_info,
            "boundary_dofs": int(len(fixed)), "cases": list(dm.case_names) if procedure == "static" else [],
            "modes": int(modes) if procedure == "modal" else 0, "thermal": dT is not None}
