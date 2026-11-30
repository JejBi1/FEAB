"""Nastran bulk data file (.bdf) from a structural DiscreteModel, for NX / Simcenter Nastran, MSC Nastran or MYSTRAN.

Units: the FEAB kernel units mm, t, s, N, MPa (density t/mm^3, so the mass of the deck is in t and WTMASS stays 1).

What is written (all from the one DiscreteModel, so FEAB and Nastran see the same model):
- GRID i + 1 for FEAB node i, CTETRA e + 1 for FEAB element e. The FEAB tet10 order (= CalculiX C3D10: corners 1-4,
  mid-sides 1-2, 2-3, 3-1, 1-4, 2-4, 3-4) IS the Nastran CTETRA order G1 ... G10, so the connectivity is copied
  (`CTETRA_ORDER` is the identity; the test checks it with the shape functions);
- one PSOLID + MAT1 per (material, density) group: E and NU recovered from the 6 x 6 of `Ctab` (an anisotropic matrix is
  refused), RHO, A = alpha and TREF = 0 when the model has a temperature change (FEAB dT = T - T_ref, so the deck
  temperatures are dT and the stress-free temperature is 0);
- the constrained DOFs: SPC1 for the zero values, SPC with the value D for a prescribed displacement (FEAB has one
  vector g for all load cases, so one SPC set holds it; in SOL 103 every value is zero);
- the external loads: FORCE from the FEAB consistent nodal forces `F` (F = 1, N = the force vector), so the load vectors
  are identical (no PLOAD4 / GRAV that Nastran would integrate itself);
- the temperature change of every case as TEMP + TEMPD 0 with TEMPERATURE(LOAD) in its subcase;
- SOL 101: one SUBCASE per load case; SOL 103: one EIGRL (ND modes, mass normalization), PARAM COUPMASS 1 = the
  consistent mass that FEAB uses; PARAM POST -1 = an OP2 file with the geometry tables.

Format: fixed small field (8 characters) for the cards with integers only (CTETRA, PSOLID, SPC1) and fixed large field
(16 characters) for the cards with reals (GRID*, MAT1*, FORCE*, SPC*, TEMP*), so a real keeps 10 significant digits.
Every continuation has an explicit marker in columns 73-80 and 1-8. User text (title, case and material names) only
appears in TITLE / LABEL lines and in '$' comments and goes through `text()`: printable ASCII, one line, at most 64
characters, so a name cannot start a new card or a new case control command.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from feab.backends import elastic_constants, groups
from feab.discrete import DiscreteModel

CTETRA_ORDER = list(range(10))      # FEAB (C3D10) local node j -> Nastran CTETRA G(j + 1)
SPC_SID, METHOD_SID = 1, 1
LOAD_SID0 = 100                     # LOAD set of case k = 100 + k; TEMP set = 100 + n_cases + k (all set ids unique)
_CTRL = re.compile(r"[^\x20-\x7e]")


class BdfError(ValueError):
    """The model has something the bulk data file cannot express (yet)."""


def text(s, limit: int = 64) -> str:
    """User text in the deck: printable ASCII on ONE line, no '$' (comment) and at most `limit` characters."""
    out = _CTRL.sub(" ", str(s)).replace("$", " ").strip()
    return out[:limit].rstrip()


def real16(x: float) -> str:
    """A real in at most 16 characters, always with a decimal point (Nastran reads an integer as another type)."""
    v = float(x)
    if not np.isfinite(v):
        raise BdfError(f"a value is not finite: {v}")
    if v == 0.0:
        return "0."
    for digits in range(9, 0, -1):
        s = "%.*E" % (digits, v)
        if len(s) <= 16:
            return s
    raise BdfError(f"the value {v} does not fit into 16 characters")


class _Cards:
    """Writer of fixed small-field and large-field cards with explicit continuation markers."""

    def __init__(self):
        self.lines: list[str] = []
        self._n = 0

    def _marker(self, char: str) -> str:
        self._n += 1
        return char + np.base_repr(self._n, 36).rjust(6, "0")

    def small(self, name: str, fields: list) -> None:
        f = ["" if v is None else str(v) for v in fields]
        if any(len(x) > 8 for x in f):
            raise BdfError(f"{name}: a field does not fit into 8 characters ({f})")
        chunks = [f[i:i + 8] for i in range(0, max(len(f), 1), 8)]
        head = name.ljust(8)
        for i, ch in enumerate(chunks):
            body = "".join(x.rjust(8) for x in ch)
            if i + 1 < len(chunks):
                m = self._marker("+")
                self.lines.append(head + body.ljust(64) + m)
                head = m.ljust(8)
            else:
                self.lines.append(head + body)

    def large(self, name: str, fields: list) -> None:
        f = ["" if v is None else (real16(v) if isinstance(v, float) else str(v)) for v in fields]
        if any(len(x) > 16 for x in f):
            raise BdfError(f"{name}: a field does not fit into 16 characters ({f})")
        chunks = [f[i:i + 4] for i in range(0, max(len(f), 1), 4)]
        if len(chunks) % 2:
            chunks.append([])                              # a large-field entry has an even number of lines
        head = (name + "*").ljust(8)
        for i, ch in enumerate(chunks):
            body = "".join(x.rjust(16) for x in ch)
            if i + 1 < len(chunks):
                m = self._marker("*")
                self.lines.append(head + body.ljust(64) + m)
                head = m.ljust(8)
            else:
                self.lines.append((head + body).rstrip())

    def comment(self, s: str) -> None:
        self.lines.append(("$ " + text(s, 70)).rstrip())


def check_model(dm: DiscreteModel) -> None:
    if dm.ncomp != 3:
        raise BdfError("the Nastran export writes structural models only (3 DOFs per node)")
    if any(k.startswith("con_") for k in dm.arrays):
        raise BdfError("constraint equations between nodes (FE bolts) are not written to the bulk data file yet "
                       "(they would need RBE2 / CBEAM and the preload)")
    if dm.tets.ndim != 2 or dm.tets.shape[1] != 10:
        raise BdfError("only tet10 (CTETRA with 10 nodes) meshes are written")
    if len(dm.nodes) >= 10 ** 8 or len(dm.tets) >= 10 ** 8:
        raise BdfError("more than 99 999 999 nodes or elements do not fit into the 8-character id fields")


def write_bdf(dm: DiscreteModel, path: str | Path, sol: str = "static", modes: int = 10, title: str = "") -> dict:
    """Write the bulk data file of `sol` ('static' = SOL 101 | 'modal' = SOL 103 with `modes` modes); returns what was
    written (counts, set ids, the material constants, the id maps)."""
    check_model(dm)
    if sol not in ("static", "modal"):
        raise BdfError(f"unknown solution {sol!r} (static = SOL 101, modal = SOL 103)")
    if sol == "modal" and int(modes) < 1:
        raise BdfError("modes must be at least 1")
    nc = len(dm.case_names)
    dT = dm.arrays.get("dT") if sol == "static" else None
    alpha = dm.arrays.get("alpha")
    if dT is not None and alpha is None:
        raise BdfError("a temperature change needs the thermal expansion coefficients (alpha)")
    grp = groups(dm)
    if sol == "modal" and any(rho <= 0 for _, rho, _ in grp):
        raise BdfError("every material needs a density for natural frequencies")
    names = dm.info.get("materials", [])
    # ------------------------------------------------------------------ executive and case control
    head = [f"SOL {101 if sol == 'static' else 103}", "CEND", f"TITLE = {text(title) or 'FEAB model'}", "ECHO = NONE",
            "DISPLACEMENT(PLOT) = ALL"]
    if sol == "static":
        head += ["SPCFORCES(PLOT) = ALL", "STRESS(PLOT) = ALL"]
    fixed = np.nonzero(dm.fixed)[0]
    if len(fixed):
        head.append(f"SPC = {SPC_SID}")
    load_sid, temp_sid = {}, {}
    if sol == "static":
        for k, case in enumerate(dm.case_names):
            head += [f"SUBCASE {k + 1}", f"  LABEL = {text(case) or f'case {k + 1}'}"]
            load_sid[k] = LOAD_SID0 + k
            head.append(f"  LOAD = {load_sid[k]}")
            if dT is not None:
                temp_sid[k] = LOAD_SID0 + nc + k
                head.append(f"  TEMPERATURE(LOAD) = {temp_sid[k]}")
    else:
        head += [f"METHOD = {METHOD_SID}"]
    c = _Cards()
    c.lines += head + ["BEGIN BULK"]
    c.comment("written by FEAB (GPL-3.0-or-later); units mm, t, s, N, MPa")
    c.small("PARAM", ["POST", -1])
    if sol == "modal":
        c.small("PARAM", ["COUPMASS", 1])
        c.small("EIGRL", [METHOD_SID, None, None, int(modes), None, None, None, "MASS"])
    # ------------------------------------------------------------------ geometry and elements
    for i, (x, y, z) in enumerate(dm.nodes):
        c.large("GRID", [i + 1, None, float(x), float(y), float(z)])
    mats_info = []
    for gi, (mi, rho, els) in enumerate(grp):
        E, nu = elastic_constants(dm.Ctab[mi], BdfError, "the bulk data file (MAT1)")
        mname = names[mi] if mi < len(names) else f"material {mi + 1}"
        a = float(alpha[mi]) if (dT is not None and alpha is not None) else None
        c.comment(f"material {gi + 1}: {mname}")
        c.large("MAT1", [gi + 1, float(E), None, float(nu), float(rho), *([float(a), 0.0] if a is not None else [])])
        c.small("PSOLID", [gi + 1, gi + 1])
        for e in els:
            c.small("CTETRA", [int(e) + 1, gi + 1, *(int(v) + 1 for v in dm.tets[e][CTETRA_ORDER])])
        mats_info.append({"pid": gi + 1, "mid": gi + 1, "material": mname, "E": E, "nu": nu, "rho": rho, "alpha": a,
                          "elements": int(len(els))})
    # ------------------------------------------------------------------ constraints
    gvals = dm.g[fixed] if sol == "static" else np.zeros(len(fixed))
    zero = {}
    for d, v in zip(fixed, gvals):
        if v == 0.0:
            zero.setdefault(int(d) // 3, []).append(int(d) % 3 + 1)
    by_comp: dict[str, list[int]] = {}
    for node, comps in zero.items():
        by_comp.setdefault("".join(str(x) for x in sorted(comps)), []).append(node + 1)
    for comp, grids in sorted(by_comp.items()):
        for i in range(0, len(grids), 1000):               # one SPC1 per 1000 grids (bounded card length)
            c.small("SPC1", [SPC_SID, comp, *grids[i:i + 1000]])
    nonzero = [(int(d), float(v)) for d, v in zip(fixed, gvals) if v != 0.0]
    for d, v in nonzero:
        c.large("SPC", [SPC_SID, d // 3 + 1, str(d % 3 + 1), v])
    # ------------------------------------------------------------------ loads and temperatures
    n_force = 0
    if sol == "static":
        F3 = dm.F.reshape(len(dm.nodes), 3, -1)
        for k in range(nc):
            nz = np.nonzero(np.abs(F3[:, :, k]).sum(axis=1) > 0)[0]
            for i in nz:
                fx, fy, fz = F3[i, :, k]
                c.large("FORCE", [load_sid[k], int(i) + 1, None, 1.0, float(fx), float(fy), float(fz)])
            if not len(nz):                                  # an empty case: one zero force, so LOAD names a set
                c.large("FORCE", [load_sid[k], 1, None, 0.0, 1.0, 0.0, 0.0])
            n_force += int(len(nz))
            if dT is not None:
                c.small("TEMPD", [temp_sid[k], "0."])
                for i in np.nonzero(dT[:, k])[0]:
                    c.large("TEMP", [temp_sid[k], int(i) + 1, float(dT[i, k])])
    c.lines.append("ENDDATA")
    Path(path).write_text("\n".join(c.lines) + "\n", encoding="ascii", newline="\n")
    return {"sol": 101 if sol == "static" else 103, "path": str(path), "nodes": int(len(dm.nodes)),
            "elements": int(len(dm.tets)), "materials": mats_info, "spc_dofs": int(len(fixed)),
            "prescribed_nonzero": int(len(nonzero)), "force_cards": n_force,
            "cases": [{"subcase": k + 1, "name": n, "load_sid": load_sid.get(k), "temp_sid": temp_sid.get(k)}
                      for k, n in enumerate(dm.case_names)] if sol == "static" else [],
            "modes": int(modes) if sol == "modal" else 0, "thermal": dT is not None,
            "ids": "GRID = FEAB node + 1, CTETRA = FEAB element + 1",
            "units": "mm, t, s, N, MPa"}
