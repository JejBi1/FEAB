"""Mechanical APDL input of a FEAB DiscreteModel: the SAME nodes, elements, materials, supports and consistent nodal loads as
the own solution, so a difference is a difference of the elements and solvers, not of the model.

Elements (node = FEAB node + 1):
- tet10 -> SOLID187 (structural), SOLID87 (thermal): the node order is the FEAB one (mid-sides 01 12 20 03 13 23);
- tri6 shells -> SHELL281 (structural), SHELL132 with one temperature through the thickness (KEYOPT(3) = 2:
  the DOF TEMP, shared with the solids): the degenerate triangle I J K K M N K P, so the normal is the FEAB one;
- films and radiation to the ambient -> SURF152 on the same faces (KEYOPT(8) = 2: convection; KEYOPT(9) = 1 with an extra
  node at the ambient temperature: radiation).

Loads: F of the FEAB nodal loads (shells: with the moments of the offset), without those on held DOFs (Ansys ignores a
force on a held DOF; `comparison` adds them back into the reactions). A node held in local axes is rotated (NMODIF), its
F and D are written in those axes. Temperatures of a structural model: nodal BF of the CHANGE dT with TREF = 0 (shells:
BFE at the corners of every layer interface). Units: mm, t, s, N, MPa; heat in mW, k in mW/(mm K), T in degC.

Output: /POST1 writes per case or mode plain text files (`FILES`), one row per node, with 14 digits; `feab_run.txt` holds
the number of the model (`model_id`), so `comparison` refuses results of another model.
User text goes through `deck.text` (one ASCII line).
"""
from __future__ import annotations

import zlib
from pathlib import Path

import numpy as np

from feab.backends import elastic_constants
from feab.backends.calculix.deck import text as _deck_text
from feab.backends.calculix.shell import groups
from feab.discrete import SIGMA_SB, DiscreteModel

STRESS = ("X", "Y", "Z", "XY", "XZ", "YZ")  # the FEAB order of the components
FILES = {"run": "feab_run.txt", "u": "feab_u_{k}.txt", "rf": "feab_rf_{k}.txt", "s": "feab_s_{k}.txt", "sb": "feab_sb_{k}.txt",
         "t": "feab_t_{k}.txt", "freq": "feab_freq.txt"}
SOLID, SHELL, FILM, RAD = 1, 2, 3, 4        # element types of the input


def text(s) -> str:
    """User text in the input (title, comments): the deck text of CalculiX (`feab.backends.calculix.deck.text`: ASCII, one
    line, no leading '*', at most 120 characters) without '$', which separates two commands on one line of APDL."""
    return _deck_text(s).replace("$", " ")


class ApdlError(ValueError):
    """The model has something this module does not write."""


def model_id(dm: DiscreteModel, kind: str) -> int:
    """A number of the model (nodes, elements, supports, loads, materials), below 2^31: exact in an APDL parameter."""
    c = zlib.crc32(kind.encode())
    for a in (dm.nodes, dm.tets, dm.fixed, dm.g, dm.F, dm.Ctab, dm.mat_of, dm.density,
              *(dm.arrays[k] for k in sorted(dm.arrays) if isinstance(dm.arrays[k], np.ndarray) and dm.arrays[k].dtype != object)):
        c = zlib.crc32(np.ascontiguousarray(a).tobytes(), c)
    return int(c & 0x7FFFFFFF)


def _refuse(dm: DiscreteModel, thermal: bool) -> None:
    a, info = dm.arrays, dm.info
    checks = [("cells" in a or dm.tets.ndim != 2 or dm.tets.shape[1] != 10, "a hex mesh"),
              (any(k.startswith("con_") for k in a), "constraint equations (bolts, remote loads and supports, supports of solids in local axes)"),
              (any(k.startswith("blk_") for k in a), "elastic supports, point masses and surface masses"),
              (bool(info.get("contacts")), "contacts"),
              ("beams" in info, "frame members (setting beams)"),
              (info.get("settings", {}).get("joint") == "rigid", "the rigid joint of shells and solids"),
              (bool(info.get("temperature_tables")), "temperature-dependent materials")]
    if thermal:
        checks += [(bool(info.get("cavities")), "cavity radiation"), ("tc_conn" in a, "contact conductance"),
                   (bool(info.get("layups")), "layups in a heat analysis")]
    for bad, what in checks:
        if bad:
            raise ApdlError(f"not written to the Ansys input yet: {what}")


def tri_nodes(tris: np.ndarray) -> np.ndarray:
    """(k, 8) the degenerate 8-node quadrilateral of tri6 faces: I J K K M N K P (0-based node numbers)."""
    return np.asarray(tris)[:, [0, 1, 2, 2, 3, 4, 2, 5]]


def angles(R: np.ndarray) -> tuple[float, float, float]:
    """THXY, THYZ, THZX [deg] of the axes R (columns = local x, y, z): R = Rz(THXY) Rx(THYZ) Ry(THZX), the order of LOCAL
    and NMODIF."""
    b = np.arcsin(np.clip(R[2, 1], -1.0, 1.0))
    if abs(R[2, 1]) < 1 - 1e-12:
        a, c = np.arctan2(-R[0, 1], R[1, 1]), np.arctan2(-R[2, 0], R[2, 2])
    else:                                                   # y along +-Z: one rotation about it is enough
        a, c = np.arctan2(R[1, 0], R[0, 0]), 0.0
    return tuple(float(np.degrees(v)) for v in (a, b, c))


def _n(x) -> str:
    return "%.14g" % float(x)


class _Deck:
    def __init__(self, dm, title: str, kind: str):
        self.dm, self.id = dm, model_id(dm, kind)
        self.lines = [f"/TITLE,{(text(title) or 'FEAB model')[:70].replace(',', ' ').replace('%', ' ')}",
                      "! written by FEAB (GPL-3.0-or-later); Ansys Mechanical APDL runs as a separate licensed program",
                      f"! units: {'mm, mW, s, K (degC)' if kind == 'heat' else 'mm, t, s, N, MPa'}", "/NOPR", "/PREP7"]
        self.eid = 0

    def add(self, *lines: str) -> None:
        self.lines += lines

    def nodes(self) -> None:
        self.lines += [f"N,{i},{_n(x)},{_n(y)},{_n(z)}" for i, (x, y, z) in enumerate(self.dm.nodes, 1)]

    def elements(self, etype: int, mat: int, conn: np.ndarray, sec: int | None = None, real: int | None = None) -> None:
        """Elements of 1-based node numbers (8 per EN, the rest in EMORE)."""
        self.add(f"TYPE,{etype}", f"MAT,{mat}", *([f"SECNUM,{sec}"] if sec else []), *([f"REAL,{real}"] if real else []))
        for row in np.asarray(conn, np.int64).tolist():
            self.eid += 1
            self.lines.append(f"EN,{self.eid}," + ",".join(map(str, row[:8])))
            if len(row) > 8:
                self.lines.append("EMORE," + ",".join(map(str, row[8:])))

    def write(self, path) -> None:
        Path(path).write_text("\n".join(self.lines) + "\n", encoding="ascii", errors="replace", newline="\n")


def _solids(d: _Deck, density: np.ndarray | None, card) -> list[dict]:
    """The tet10 of the model, one material per (material, density); `card(material index, density, number)` writes it."""
    dm, out = d.dm, []
    dens = dm.density if density is None else density
    for mi, rho in sorted({(int(m), float(r)) for m, r in zip(dm.mat_of, dens)}):
        els = np.nonzero((dm.mat_of == mi) & (dens == rho))[0]
        d.mat += 1
        card(mi, rho, d.mat)
        d.elements(SOLID, d.mat, dm.tets[els] + 1)
        out.append({"material": d.mat, "elements": int(len(els))})
    return out


def _location(off: float) -> str:
    for at, name in ((0.0, "MID"), (0.5, "TOP"), (-0.5, "BOT")):
        if abs(off - at) < 1e-12:
            return name
    raise ApdlError(f"a shell offset of {off:g} is not written to the Ansys input (0, 0.5 and -0.5 are)")


def _elastic(d: _Deck, mi: int, rho: float, number: int) -> None:
    E, nu = elastic_constants(d.dm.Ctab[mi], ApdlError, "the Ansys input")
    d.add(f"MP,EX,{number},{_n(E)}", f"MP,PRXY,{number},{_n(nu)}", f"MP,DENS,{number},{_n(rho)}")
    if "dT" in d.dm.arrays:
        d.add(f"MP,ALPX,{number},{_n(d.dm.arrays['alpha'][mi])}")


def _shells(d: _Deck) -> tuple[np.ndarray, list[dict]]:
    """SHELL281 with its sections; returns (Ansys element of every FEAB shell element, the sections)."""
    dm, out = d.dm, []
    tris = dm.arrays["shell_tris"]
    number, plies, csys = np.zeros(len(tris), np.int64), {}, {}
    for sec, (mi, t, rho, off, li, els) in enumerate(groups(dm), 1):
        loc = _location(off)
        if li >= 0:
            lay = dm.info["layups"][li]
            if li not in csys:
                csys[li] = 11 + len(csys)
                a = angles(np.column_stack([lay["e1"], lay["e2"], lay["normal"]]))
                d.add(f"LOCAL,{csys[li]},0,0,0,0,{','.join(map(_n, a))}", "CSYS,0")
            data = []
            for p in lay["plies"]:
                if p["material"] not in plies:
                    d.mat += 1
                    m = plies[p["material"]] = d.mat
                    d.add(f"MP,EX,{m},{_n(p['E1'])}", f"MP,EY,{m},{_n(p['E2'])}", f"MP,EZ,{m},{_n(p['E3'])}",
                          f"MP,PRXY,{m},{_n(p['nu12'])}", f"MP,PRYZ,{m},{_n(p['nu23'])}", f"MP,PRXZ,{m},{_n(p['nu13'])}",
                          f"MP,GXY,{m},{_n(p['G12'])}", f"MP,GYZ,{m},{_n(p['G23'])}", f"MP,GXZ,{m},{_n(p['G13'])}",
                          f"MP,DENS,{m},{_n(p['rho'])}", f"MP,ALPX,{m},{_n(p['alpha'])}", f"MP,ALPY,{m},{_n(p['alpha'])}",
                          f"MP,ALPZ,{m},{_n(p['alpha'])}")
                data.append(f"SECDATA,{_n(p['thickness'])},{plies[p['material']]},{_n(p['angle'])}")
        else:
            d.mat += 1
            _elastic(d, mi, rho, d.mat)
            data = [f"SECDATA,{_n(t)},{d.mat},0"]
        d.add(f"SECTYPE,{sec},SHELL", *data, f"SECOFFSET,{loc}", f"ESYS,{csys.get(li, 0)}")
        number[els] = d.eid + 1 + np.arange(len(els))
        d.elements(SHELL, d.mat, tri_nodes(tris[els]) + 1, sec=sec)
        out.append({"section": sec, "thickness": t, "layers": len(data), "offset": loc, "elements": int(len(els))})
    d.add("ESYS,0")
    return number, out


def local_frames(dm: DiscreteModel) -> np.ndarray | None:
    """(n, 3, 3) the node axes (columns) of a shell model, None when all nodes are in global axes."""
    T = dm.arrays.get("shell_frames")
    return None if T is None or np.allclose(T, np.eye(3), atol=1e-12) else np.asarray(T, float)


def nodal_loads(dm: DiscreteModel) -> np.ndarray:
    """(n, ncomp, nc) the nodal loads in the node axes; shells with the moments of the offset (`shell_static.offset_moments`)."""
    n = len(dm.nodes)
    F = dm.F
    if dm.ncomp == 6:
        from feab.analyses.shell_static import offset_moments
        F = F + offset_moments(dm, F)
    F = F.reshape(n, dm.ncomp, -1).copy()
    T = local_frames(dm)
    if T is not None:
        F[:, :3], F[:, 3:] = np.einsum("nji,njk->nik", T, F[:, :3]), np.einsum("nji,njk->nik", T, F[:, 3:])
    return F


def _supports(d: _Deck, values: bool, labels) -> None:
    dm = d.dm
    T = local_frames(dm)
    if T is not None:
        for i in np.nonzero(~np.isclose(T, np.eye(3), atol=1e-12).all(axis=(1, 2)))[0]:
            d.add(f"NMODIF,{i + 1},,,,{','.join(map(_n, angles(T[i])))}")
    for x in np.nonzero(dm.fixed)[0]:
        d.add(f"D,{x // dm.ncomp + 1},{labels[x % dm.ncomp]},{_n(dm.g[x]) if values else 0}")


def _forces(d: _Deck, F: np.ndarray, labels) -> int:
    """F cards of one case (n, ncomp) without the held DOFs."""
    free = ~d.dm.fixed.reshape(F.shape)
    rows = np.argwhere(free & (np.abs(F) > 1e-14 * max(np.abs(F).max(initial=0.0), 1e-300)))
    d.add(*(f"F,{i + 1},{labels[c]},{_n(F[i, c])}" for i, c in rows))
    return len(rows)


def _temperatures(d: _Deck, dT: np.ndarray, shells: np.ndarray, layers: np.ndarray) -> None:
    dm = d.dm
    d.add(*(f"BF,{i + 1},TEMP,{_n(dT[i])}" for i in np.unique(dm.tets)))
    if len(shells):
        t3 = dT[dm.arrays["shell_tris"][:, :3]]
        for e, (a, b, c), nl in zip(shells, t3, layers):
            d.add(*(f"BFE,{e},TEMP,{1 + 4 * j},{_n(a)},{_n(b)},{_n(c)},{_n(c)}" for j in range(nl + 1)))


def _vector(d: _Deck, name: str, item: str, comps) -> None:
    d.add(*(f"*VGET,{name}(1,{j}),NODE,1,{item},{c}" for j, c in enumerate(comps, 1)))


def _file(d: _Deck, name: str, width: int, k) -> None:
    stem, ext = FILES[name].format(k=k).split(".")
    d.add(f"*CFOPEN,{stem},{ext}", "*VWRITE," + ",".join(f"FB(1,{j})" for j in range(1, width + 1)), f"({width}E23.13)", "*CFCLOS")


def _post(d: _Deck, count: int) -> None:
    """The head of /POST1 and the file with the number of the model."""
    n = len(d.dm.nodes)
    d.add("FINISH", "/POST1", "/GRAPHICS,FULL", "ALLSEL,ALL", "RSYS,0", f"*DIM,FB,ARRAY,{n},6",
          f"FBID={d.id}", f"FBN={n}", f"FBC={count}", "*CFOPEN,feab_run,txt", "*VWRITE,FBID,FBN,FBC", "(3F14.0)", "*CFCLOS")


def _reactions(d: _Deck, k: int, labels) -> None:
    """The reactions of the held nodes in their node axes: 0 at every other node."""
    d.add("*VFILL,FB(1,1),RAMP,0,0", *(f"*VFILL,FB(1,{j}),RAMP,0,0" for j in range(2, 7)))
    held = np.nonzero(d.dm.fixed.reshape(-1, d.dm.ncomp).any(axis=1))[0]
    for i in held:
        d.add(*(f"*GET,FB({i + 1},{j}),NODE,{i + 1},RF,{c}" for j, c in enumerate(labels, 1)))
    _file(d, "rf", len(labels), k)


U3, R3 = ("UX", "UY", "UZ"), ("ROTX", "ROTY", "ROTZ")
F3, M3 = ("FX", "FY", "FZ"), ("MX", "MY", "MZ")


def _structure(dm, title, kind):
    _refuse(dm, False)
    if dm.ncomp not in (3, 6):
        raise ApdlError("not a structural model")
    if "dT" in dm.arrays and kind == "modal":
        raise ApdlError("a modal model with temperatures is not written")
    d = _Deck(dm, title, kind)
    d.mat = 0
    if len(dm.tets):
        d.add(f"ET,{SOLID},SOLID187")
    if dm.ncomp == 6:
        d.add(f"ET,{SHELL},SHELL281")
    d.nodes()
    shells, sections = _shells(d) if dm.ncomp == 6 else (np.zeros(0, np.int64), [])
    solids = _solids(d, None, lambda mi, rho, m: _elastic(d, mi, rho, m)) if len(dm.tets) else []
    layers = np.zeros(len(shells), np.int64)
    first = int(shells.min()) if len(shells) else 0
    at = first
    for s in sections:                                      # the elements of a section are consecutive
        layers[(shells >= at) & (shells < at + s["elements"])] = s["layers"]
        at += s["elements"]
    return d, shells, layers, {"nodes": len(dm.nodes), "elements": d.eid, "sections": sections, "solids": solids, "model_id": d.id}


def write_static(dm: DiscreteModel, path: str | Path, title: str = "") -> dict:
    """Linear statics (solid, shell or mixed model): one load step per load case, all loads replaced at each."""
    d, shells, layers, out = _structure(dm, title, "static")
    labels = U3 + (R3 if dm.ncomp == 6 else ())
    _supports(d, True, labels)
    F = nodal_loads(dm)
    d.add("TREF,0", "FINISH", "/SOLU", "ANTYPE,STATIC", "NLGEOM,OFF", "OUTRES,ALL,ALL")
    n_f = 0
    for k, case in enumerate(dm.case_names):
        d.add(f"! load case {k + 1}: {text(case)}", "FDELE,ALL,ALL", "BFDELE,ALL,ALL", "BFEDELE,ALL,ALL")
        n_f += _forces(d, F[:, :, k], F3 + (M3 if dm.ncomp == 6 else ()))
        if "dT" in dm.arrays:
            _temperatures(d, dm.arrays["dT"][:, k], shells, layers)
        d.add(f"TIME,{k + 1}", "SOLVE")
    _post(d, len(dm.case_names))
    for k in range(1, len(dm.case_names) + 1):
        d.add(f"SET,{k},LAST")
        _vector(d, "FB", "U", "XYZ")
        _file(d, "u", 3, k)
        d.add(*(["SHELL,TOP"] if len(shells) else []))
        _vector(d, "FB", "S", STRESS)
        _file(d, "s", 6, k)
        if len(shells):
            d.add("SHELL,BOT")
            _vector(d, "FB", "S", STRESS)
            _file(d, "sb", 6, k)
        _reactions(d, k, F3)
    d.add("FINISH")
    d.write(path)
    return {"analysis": "static", **out, "cases": list(dm.case_names), "load_cards": n_f, "held_dofs": int(dm.fixed.sum())}


def write_modal(dm: DiscreteModel, path: str | Path, modes: int, title: str = "") -> dict:
    """The lowest `modes` natural frequencies: block Lanczos, consistent mass, mass-normalized shapes."""
    if (len(dm.tets) and (dm.density <= 0).any()) or (dm.ncomp == 6 and (dm.arrays["shell_rho"] <= 0).any()):
        raise ApdlError("every material needs a density for natural frequencies")
    d, _, _, out = _structure(dm, title, "modal")
    _supports(d, False, U3 + (R3 if dm.ncomp == 6 else ()))
    d.add("FINISH", "/SOLU", "ANTYPE,MODAL", f"MODOPT,LANB,{int(modes)}", f"MXPAND,{int(modes)}", "LUMPM,OFF", "SOLVE")
    _post(d, int(modes))
    d.add(f"*DIM,FBF,ARRAY,{int(modes)}")
    for k in range(1, int(modes) + 1):
        d.add(f"SET,1,{k}", f"*GET,FBF({k}),MODE,{k},FREQ")
        _vector(d, "FB", "U", "XYZ")
        _file(d, "u", 3, k)
    d.add("*CFOPEN,feab_freq,txt", "*VWRITE,FBF(1)", "(E23.13)", "*CFCLOS", "FINISH")
    d.write(path)
    return {"analysis": "modal", **out, "modes": int(modes), "held_dofs": int(dm.fixed.sum())}


def write_heat(dm: DiscreteModel, path: str | Path, title: str = "") -> dict:
    """Steady heat conduction with films and radiation to the ambient; every other heat load as nodal HEAT."""
    if dm.ncomp != 1:
        raise ApdlError("not a thermal model")
    _refuse(dm, True)
    a = dm.arrays
    if "film_curves" in dm.info or "rad_curves" in dm.info:
        raise ApdlError("not written to the Ansys input yet: time curves of films and ambients")
    d = _Deck(dm, title, "heat")
    d.mat = 0
    shell = "hshell_tris" in a
    has_film, has_rad = "film_tris" in a, "rad_tris" in a
    if len(dm.tets):
        d.add(f"ET,{SOLID},SOLID87")
    if shell:
        d.add(f"ET,{SHELL},SHELL132", f"KEYOPT,{SHELL},3,2")
    if has_film:
        d.add(f"ET,{FILM},SURF152", f"KEYOPT,{FILM},4,0", f"KEYOPT,{FILM},5,0", f"KEYOPT,{FILM},8,2")
    if has_rad:
        d.add(f"ET,{RAD},SURF152", f"KEYOPT,{RAD},4,0", f"KEYOPT,{RAD},5,1", f"KEYOPT,{RAD},8,0", f"KEYOPT,{RAD},9,1")
    d.nodes()

    def conduct(C, number):
        C = np.atleast_2d(C)
        if not np.allclose(C, C[0, 0] * np.eye(len(C)), rtol=1e-12, atol=0.0):
            raise ApdlError("not written to the Ansys input yet: anisotropic conductivity")
        d.add(f"MP,KXX,{number},{_n(C[0, 0])}")
    out = {}
    if len(dm.tets):
        out["solids"] = _solids(d, np.zeros(len(dm.tets)), lambda mi, _, m: conduct(dm.Ctab[mi], m))
    F = dm.F.copy()
    if shell:
        tris, kt, t = a["hshell_tris"], np.asarray(a["hshell_kt"]), a["hshell_t"]
        key = np.column_stack([kt.reshape(len(tris), -1), t])
        uniq, inv = np.unique(key, axis=0, return_inverse=True)
        out["sections"] = []
        for g, row in enumerate(uniq, 1):
            els = np.nonzero(inv.ravel() == g - 1)[0]
            d.mat += 1
            conduct(kt[els[0]] / t[els[0]], d.mat)
            d.add(f"SECTYPE,{g},SHELL", f"SECDATA,{_n(row[-1])},{d.mat},0", "SECOFFSET,MID")
            d.elements(SHELL, d.mat, tri_nodes(tris[els]) + 1, sec=g)
            out["sections"].append({"section": g, "thickness": float(row[-1]), "elements": int(len(els))})
    films, extra = [], []
    if has_film:
        from feab.kernel import integrate
        F = F - integrate.face_scalar(dm.nodes, a["film_tris"], a["film_h"] * a["film_T"])[:, None]
        d.mat += 1
        first = d.eid + 1
        d.elements(FILM, d.mat, tri_nodes(a["film_tris"]) + 1)
        films = [f"SFE,{e},1,CONV,{w},{_n(v)}" for e, h, Ta in zip(range(first, d.eid + 1), a["film_h"], a["film_T"])
                 for w, v in ((1, h), (2, Ta))]
    if has_rad:
        d.add(f"R,1,1,{_n(SIGMA_SB)}", "TOFFST,273.15")
        node = len(dm.nodes)
        for eps, Ta in sorted({(float(e), float(x)) for e, x in zip(a["rad_eps"], a["rad_T"])}):
            els = np.nonzero((a["rad_eps"] == eps) & (a["rad_T"] == Ta))[0]
            node += 1
            d.mat += 1
            d.add(f"N,{node},0,0,0", f"MP,EMIS,{d.mat},{_n(eps)}")
            extra.append((node, Ta))
            d.elements(RAD, d.mat, np.column_stack([tri_nodes(a["rad_tris"][els]) + 1, np.full(len(els), node)]), real=1)
    _supports(d, True, ("TEMP",))
    d.add(*(f"D,{i},TEMP,{_n(Ta)}" for i, Ta in extra), *films)
    known = [*dm.g[dm.fixed], *a.get("film_T", []), *(x for _, x in extra)]
    d.add("FINISH", "/SOLU", "ANTYPE,STATIC", f"TUNIF,{_n(max(known, default=20.0))}", "OUTRES,ALL,ALL", "KBC,1")
    if has_rad:                                              # radiation: a tight convergence of the heat flow
        d.add("AUTOTS,OFF", "NSUBST,1", "NEQIT,100", "CNVTOL,HEAT,,1E-8,1,1E-3")
    for k, case in enumerate(dm.case_names):
        d.add(f"! load case {k + 1}: {text(case)}", "FDELE,ALL,ALL")
        _forces(d, F[:, k].reshape(-1, 1), ("HEAT",))
        d.add(f"TIME,{k + 1}", "SOLVE")
    _post(d, len(dm.case_names))
    for k in range(1, len(dm.case_names) + 1):
        d.add(f"SET,{k},LAST", "*VGET,FB(1,1),NODE,1,TEMP")
        _file(d, "t", 1, k)
    d.add("FINISH")
    d.write(path)
    return {"analysis": "heat", "nodes": len(dm.nodes), "elements": d.eid, **out, "films": len(films) // 2,
            "radiating_faces": int(len(a["rad_tris"])) if has_rad else 0, "cases": list(dm.case_names), "model_id": d.id}
