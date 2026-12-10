"""Abaqus/Standard input (.inp) of a FEAB DiscreteModel: the SAME nodes, C3D10 / DC3D10 elements, materials, supports
and consistent nodal loads as the own solution, so a difference is a difference of the solvers, not of the model.

Structural (`write_static`, `write_modal`): the model cards of the CalculiX deck (`feab.backends.calculix.deck`, the
Abaqus keyword syntax: *NODE, *ELEMENT, *MATERIAL, *ELASTIC, *SOLID SECTION, *BOUNDARY, *CLOAD, *TEMPERATURE), the
constraint equations of rigid / distributing faces (`feab.backends.calculix.constraints`: *EQUATION, its extra nodes get
a negligible SPRING1 each so that Abaqus activates their DOFs), and per load case one linear perturbation step
(`*STEP, PERTURBATION` + `*STATIC`: every case from the unloaded state, as the own solver). Modes: *FREQUENCY with the
Lanczos solver, mass-normalized shapes.

Thermal (`write_heat`): DC3D10 elements, *CONDUCTIVITY (anisotropic when the 3 x 3 is not isotropic), *DENSITY and
*SPECIFIC HEAT (transient) as the product rho cp = the FEAB capacity, *FILM on the element faces of the FEAB film
triangles (the face of the tet whose corners they are), the applied heat as *CFLUX of the FEAB nodal heat vector without
its film part, prescribed temperatures as *BOUNDARY on DOF 11. Units: those of the FEAB discrete model (mm, N, t, s;
heat in mW, so k in mW/(mm K), h in mW/(mm^2 K)); temperatures in degC.

Output: *OUTPUT, FIELD of U, RF, S (structural) or NT, RFL (thermal) to the .odb, read by `odb_extract.py` under
`abaqus python`. User text (titles, case names) goes through `deck.text` (one ASCII line, no leading '*').
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from feab.backends.calculix import constraints as cons
from feab.backends.calculix import deck
from feab.backends.calculix.deck import REAL, DeckError, text
from feab.backends.calculix.deck import fmt as _f
from feab.backends.calculix.deck import lines as _lines
from feab.discrete import DiscreteModel

SPRING_K = 1e-9          # N/mm: the spring that activates the DOFs of an extra node (rigid body); 1e-9 of nothing at all
TET_FACES = ((0, 1, 2), (0, 3, 1), (1, 3, 2), (2, 3, 0))    # Abaqus C3D10 faces S1..S4 by their corner nodes


class InpError(DeckError):
    """The model has something the Abaqus input cannot express (yet)."""


def _head(title: str, default: str) -> list[str]:
    return ["*HEADING\n", (text(title) or default) + "\n",
            "** written by FEAB (GPL-3.0-or-later); Abaqus/Standard runs as a separate program\n"]


def _structural_model(dm: DiscreteModel, title: str, dT) -> tuple[list[str], list[dict], cons.Plan | None]:
    if dm.ncomp != 3:
        raise InpError("the structural Abaqus input takes solid models only (3 DOFs per node)")
    if any(k.startswith("blk_") for k in dm.arrays):
        raise InpError("surface springs (elastic support) and point or surface masses are not written to the Abaqus input yet")
    if dm.tets.ndim != 2 or dm.tets.shape[1] != 10 or "cells" in dm.arrays:
        raise InpError("only tet10 (C3D10) meshes are written to the Abaqus input")
    if dm.info.get("temperature_tables"):
        raise InpError("temperature-dependent elasticity is not written: a perturbation step takes E, nu at the base state")
    out, mats, _ = deck.model_cards(dm, title, "FEAB model", dT, lambda mi, rho, a: ("", {"rho": rho, "alpha": a}))
    out[:3] = _head(title, "FEAB model")
    plan = None
    if any(k.startswith("con_") for k in dm.arrays):
        try:
            plan = cons.plan(dm, deck.n_elements(dm) + 1)
        except DeckError as e:
            raise InpError(str(e)) from None
    if plan is not None:
        out.append(cons.model_cards(plan))
        first = plan.first_element + sum(len(r) + 1 for r in plan.modes)
        extra = np.arange(dm.nodes.shape[0] + 1, dm.nodes.shape[0] + plan.n_nodes + 1)
        out.append("** activate the DOFs of the extra nodes (Abaqus keeps no DOF of a node without an element)\n"
                   "*ELEMENT, TYPE=SPRING1, ELSET=EXTRA_K\n"
                   + _lines("%d, %d", ((first + 3 * i + j, nid) for i, nid in enumerate(extra) for j in range(3))))
        for j in range(3):
            ids = [first + 3 * i + j for i in range(len(extra))]
            out.append(f"*ELSET, ELSET=EXTRA_K{j + 1}\n" + _lines("%d", ((x,) for x in ids))
                       + f"*SPRING, ELSET=EXTRA_K{j + 1}\n{j + 1}\n{_f(SPRING_K)}\n")
    return out, mats, plan


def _out_static() -> str:
    return ("*OUTPUT, FIELD\n*NODE OUTPUT\nU, RF\n*ELEMENT OUTPUT, DIRECTIONS=NO\nS\n"
            "*NODE PRINT, TOTALS=YES, SUMMARY=NO\nRF\n")


def write_static(dm: DiscreteModel, path: str | Path, title: str = "") -> dict:
    """Linear statics: one perturbation step per load case."""
    dT = dm.arrays.get("dT")
    out, mats, plan = _structural_model(dm, title, dT)
    if plan is not None and plan.axial:
        raise InpError("FE bolts are not written to the Abaqus input yet")
    fixed = np.nonzero(dm.fixed)[0]
    for k, case in enumerate(dm.case_names):         # (*INITIAL CONDITIONS of a temperature change: deck.model_cards)
        cards = deck.boundary_card(fixed, dm.g[fixed]) + deck.cload_card(dm.F[:, k])
        if dT is not None:
            cards += deck.temperature_card(dm, dT[:, k]).replace(", OP=NEW", "")
        if plan is not None:
            cards += cons.step_cards(plan, 1.0, False, True)
        out.append(f"** load case {k + 1}: {text(case)}\n*STEP, NAME=CASE{k + 1}, PERTURBATION\n*STATIC\n{cards}{_out_static()}"
                   "*END STEP\n")
    Path(path).write_text("".join(out), encoding="ascii", newline="\n")
    return {"procedure": "static", "nodes": len(dm.nodes), "elements": len(dm.tets), "materials": mats,
            "cases": list(dm.case_names), "constraints": plan is not None}


def write_modal(dm: DiscreteModel, path: str | Path, modes: int, title: str = "") -> dict:
    """Natural frequencies: *FREQUENCY (Lanczos), the lowest `modes`, mass-normalized shapes."""
    if any(rho <= 0 for rho in dm.density):
        raise InpError("every material needs a density for natural frequencies")
    out, mats, plan = _structural_model(dm, title, None)
    if plan is not None and plan.axial:
        raise InpError("FE bolts are not written to the Abaqus input yet")
    fixed = np.nonzero(dm.fixed)[0]
    cards = deck.boundary_card(fixed, np.zeros(len(fixed)))
    if plan is not None:
        cards += cons.step_cards(plan, 0.0, False, True)
    out.append(f"*STEP, NAME=MODES, PERTURBATION\n*FREQUENCY, EIGENSOLVER=LANCZOS, NORMALIZATION=MASS\n{int(modes)},\n{cards}"
               "*OUTPUT, FIELD\n*NODE OUTPUT\nU\n*END STEP\n")
    Path(path).write_text("".join(out), encoding="ascii", newline="\n")
    return {"procedure": "modal", "nodes": len(dm.nodes), "elements": len(dm.tets), "materials": mats, "modes": int(modes)}


# ------------------------------------------------------------------------------------------------ heat
def tet_faces(tets: np.ndarray, tris: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(element index, face number 1..4) of every boundary triangle `tris` (corner nodes in the first 3 columns): the tet
    whose face has these corners."""
    n = int(max(tets.max(), tris.max())) + 1
    m = len(tets)

    def code(c):                                               # exact in int64 up to ~2e6 nodes
        return (c[:, 0] * n + c[:, 1]) * n + c[:, 2]

    keys = code(np.concatenate([np.sort(tets[:, list(t)], axis=1) for t in TET_FACES]).astype(np.int64))
    order = np.argsort(keys, kind="stable")                    # a shared face: the first element, the first face
    sk = keys[order]
    want = code(np.sort(tris[:, :3], axis=1).astype(np.int64))
    pos = np.minimum(np.searchsorted(sk, want), len(sk) - 1)
    hit = sk[pos] == want
    if not hit.all():
        raise InpError(f"film triangle {int(np.nonzero(~hit)[0][0])} is not the face of an element")
    idx = order[pos]
    el, fc = idx % m, idx // m + 1
    return el, fc


def _iso_k(C: np.ndarray) -> float | None:
    k = float(C[0, 0])
    return k if np.allclose(C, k * np.eye(3), rtol=1e-12, atol=0.0) else None


def write_heat(dm: DiscreteModel, path: str | Path, title: str = "", transient: dict | None = None) -> dict:
    """Steady (`transient` None: one *HEAT TRANSFER, STEADY STATE step per load case) or transient heat conduction
    (`transient` = {"dt": s, "end": s, "T0": degC}: fixed increments dt up to `end`, every increment written)."""
    if dm.ncomp != 1:
        raise InpError("write_heat takes a thermal model (1 DOF per node)")
    if any(k in dm.arrays for k in ("rad_tris", "tc_conn")) or "film_curves" in dm.info or dm.info.get("temperature_tables"):
        raise InpError("radiation, contact conductance, time curves of films and temperature-dependent properties are not "
                       "written to the Abaqus input yet")
    n = len(dm.nodes)
    out = _head(title, "FEAB heat model") + [deck.node_card(dm.nodes)]
    cap = dm.arrays.get("capacity", np.zeros(len(dm.tets)))
    keys = sorted({(int(m), float(c)) for m, c in zip(dm.mat_of, cap)})
    mats = []
    for gi, (mi, c) in enumerate(keys):
        els = np.nonzero((dm.mat_of == mi) & (cap == c))[0]
        out.append(f"*ELEMENT, TYPE=DC3D10, ELSET=EG{gi + 1}\n" + _lines("%d" + ", %d" * 10, np.column_stack([els + 1, dm.tets[els] + 1])))
        C = dm.Ctab[mi]
        k = _iso_k(C)
        cond = (f"*CONDUCTIVITY\n{_f(k)}\n" if k is not None else
                "*CONDUCTIVITY, TYPE=ANISO\n" + ", ".join(_f(x) for x in (C[0, 0], C[0, 1], C[1, 1], C[0, 2], C[1, 2], C[2, 2])) + "\n")
        # rho cp is what FEAB uses: written as density 1 and the specific heat rho cp
        mat = f"*MATERIAL, NAME=M{gi + 1}\n{cond}" + (f"*DENSITY\n1.\n*SPECIFIC HEAT\n{_f(c)}\n" if c > 0 else "")
        out.append(mat + f"*SOLID SECTION, ELSET=EG{gi + 1}, MATERIAL=M{gi + 1}\n")
        mats.append({"elset": f"EG{gi + 1}", "k": k, "capacity": c, "elements": int(len(els))})
    film = None
    Fext = dm.F.copy()
    if "film_tris" in dm.arrays:
        from feab.kernel import integrate
        tris, h, Ta = dm.arrays["film_tris"], dm.arrays["film_h"], dm.arrays["film_T"]
        Fext = Fext - integrate.face_scalar(dm.nodes, tris, h * Ta)[:, None]      # the film part h T_a of F
        el, fc = tet_faces(dm.tets, tris)
        film = "*FILM\n" + _lines(f"%d, F%d, {REAL}, {REAL}", zip((el + 1).tolist(), fc.tolist(), np.asarray(Ta, np.float64).tolist(),
                                                                   np.asarray(h, np.float64).tolist()))
    fixed = np.nonzero(dm.fixed)[0]
    bc = ("*BOUNDARY\n" + _lines(f"%d, 11, 11, {REAL}", zip((fixed + 1).tolist(), dm.g[fixed].astype(np.float64).tolist()))) \
        if len(fixed) else ""
    if transient is not None:
        out.append(f"*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL, {_f(transient['T0'])}\n")
    for k, case in enumerate(dm.case_names):
        f = Fext[:, k]
        nz = np.nonzero(np.abs(f) > 1e-14 * max(np.abs(f).max(), 1e-300))[0]
        cflux = "*CFLUX, OP=NEW\n" + (_lines(f"%d, 11, {REAL}", zip((nz + 1).tolist(), f[nz].astype(np.float64).tolist())) if len(nz)
                                       else "1, 11, 0.\n")
        if transient is None:
            proc = "*HEAT TRANSFER, STEADY STATE\n1., 1., 1e-05, 1.\n"
        else:
            dt, end = float(transient["dt"]), float(transient["end"])
            proc = f"*HEAT TRANSFER\n{_f(dt)}, {_f(end)}, {_f(dt)}, {_f(dt)}\n"
        out.append(f"** load case {k + 1}: {text(case)}\n*STEP, NAME=CASE{k + 1}, INC=100000\n{proc}{bc}{cflux}{film or ''}"
                   "*OUTPUT, FIELD\n*NODE OUTPUT\nNT, RFL\n*END STEP\n")
        if transient is not None and k + 1 < len(dm.case_names):
            raise InpError("a transient heat input takes one load case")
    Path(path).write_text("".join(out), encoding="ascii", newline="\n")
    return {"procedure": "heat" if transient is None else "transient_heat", "nodes": n, "elements": len(dm.tets),
            "materials": mats, "films": 0 if film is None else int(len(dm.arrays["film_tris"])),
            "cases": list(dm.case_names)}
