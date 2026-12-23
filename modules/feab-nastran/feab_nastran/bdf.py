"""Nastran bulk data file (.bdf) from a structural DiscreteModel, for NX / Simcenter Nastran, MSC Nastran or MYSTRAN.

Units: the FEAB kernel units mm, t, s, N, MPa (density t/mm^3, so the mass of the deck is in t and WTMASS stays 1).

What is written (all from the one DiscreteModel, so FEAB and Nastran see the same model):
- GRID i + 1 for FEAB node i, CTETRA e + 1 for FEAB element e. The FEAB tet10 order (= CalculiX C3D10: corners 1-4,
  mid-sides 1-2, 2-3, 3-1, 1-4, 2-4, 3-4) IS the Nastran CTETRA order G1 ... G10, so the connectivity is copied
  (`CTETRA_ORDER` is the identity; the test checks it with the shape functions);
- one PSOLID + MAT1 per (material, density) group: E and NU recovered from the 6 x 6 of `Ctab` (an anisotropic one:
  MAT9 with the 21 G_ij, A1 = A2 = A3 = alpha), RHO, A = alpha and TREF = 0 when the model has a temperature change (FEAB dT = T - T_ref, so the deck
  temperatures are dT and the stress-free temperature is 0);
- the constrained DOFs: SPC1 for the zero values, SPC with the value D for a prescribed displacement (FEAB has one
  vector g for all load cases, so one SPC set holds it; in SOL 103 every value is zero);
- the external loads: FORCE from the FEAB consistent nodal forces `F` (F = 1, N = the force vector), so the load vectors
  are identical (no PLOAD4 / GRAV that Nastran would integrate itself);
- the temperature change of every case as TEMP + TEMPD 0 with TEMPERATURE(LOAD) in its subcase;
- SOL 101: one SUBCASE per load case; SOL 103: one EIGRL (ND modes, mass normalization), PARAM COUPMASS 1 = the
  consistent mass that FEAB uses; PARAM POST -1 = an OP2 file with the geometry tables; PARAM GRDPNT 0 = the mass
  properties about the origin (the 6 x 6 MO); GPFORCE(PLOT) = ALL on request (the element forces at the grids);
- the parts outside the mesh (constraint equations as MPC, FE bolt beams, surface springs and point / surface masses as
  exact mode springs and masses, extra GRIDs with 6 DOFs): `feab_nastran/extras.py`.

Format: fixed small field (8 characters) for the cards with integers only (CTETRA, PSOLID, SPC1) and fixed large field
(16 characters) for the cards with reals (GRID*, MAT1*, FORCE*, SPC*, TEMP*), so a real keeps 10 significant digits.
Every continuation has an explicit marker in columns 73-80 and 1-8. User text (title, case and material names) only
appears in TITLE / LABEL lines and in '$' comments and goes through `text()`: printable ASCII, one line, at most 64
characters (a subcase LABEL 62, a comment 70: each line stays within the 72 columns Nastran reads), so a name cannot
start a new card or a new case control command.
"""
from __future__ import annotations

import re
from itertools import chain
from pathlib import Path

import numpy as np

from feab.backends import elastic_constants, groups, is_isotropic
from feab_nastran import extras
from feab.discrete import DiscreteModel

CTETRA_ORDER = list(range(10))      # FEAB (C3D10) local node j -> Nastran CTETRA G(j + 1)
MAT9_ORDER = [0, 1, 2, 3, 5, 4]      # FEAB Voigt xx yy zz xy xz yz -> the MAT9 order x y z xy yz zx
SPC_SID, METHOD_SID = 1, 1
LOAD_SID0 = 100                     # LOAD set of case k = 100 + k; TEMP set = 100 + n_cases + k (all set ids unique)
_CTRL = re.compile(r"[^\x20-\x7e]")


class BdfError(ValueError):
    """The model has something the bulk data file cannot express (yet)."""


LABEL_CHARS = 62     # "  LABEL = " + 62 characters = 72 columns, the columns of a case control line Nastran reads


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


def reals16(values) -> list[str]:
    """`real16` of every value of an array (formatted at once; zeros and the few longer ones as `real16`)."""
    v = np.asarray(values, np.float64).ravel()
    if not np.isfinite(v).all():
        return [real16(x) for x in v]                     # raises at the first value that is not finite
    s = ("%.9E\n" * len(v) % tuple(v.tolist())).split("\n")[:-1] if len(v) else []
    for i in np.nonzero(v == 0.0)[0].tolist():
        s[i] = "0."
    if s and max(map(len, s)) > 16:
        for i in [i for i, x in enumerate(s) if len(x) > 16]:
            s[i] = real16(v[i])
    return s


_B36 = np.frombuffer(b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ", np.uint8)


def _base36(n: np.ndarray) -> list[str]:
    """np.base_repr(k, 36).rjust(6, '0') of every k of n (0 <= k < 36^6)."""
    d = n[:, None] // 36 ** np.arange(5, -1, -1, dtype=np.int64) % 36
    return _B36[d].view("S6").ravel().astype(str).tolist()


class _Cards:
    """Writer of fixed small-field and large-field cards with explicit continuation markers."""

    def __init__(self):
        self.lines: list[str] = []                        # lines (a block of lines from `many`), joined by newlines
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

    def many(self, name: str, cols: list, large: bool = False) -> None:
        """The cards `small` (or `large`) of every row at once, the same as one call per row; a column = None (blank),
        one value for all the rows, or an array of the rows (integers; reals in a large card as `real16`)."""
        m = max((len(x) for x in cols if isinstance(x, np.ndarray)), default=1)
        if not m:
            return
        w, per = (16, 4) if large else (8, 8)
        spec, vals, f = [], [], []                         # per column: the format, the values (None: in the format), strings
        for x in cols:
            if isinstance(x, np.ndarray) and x.dtype.kind in "iu":
                v = x.tolist()
                s = None if max(len(str(min(v))), len(str(max(v)))) <= w else [str(y) for y in v]
                spec.append(f"%{w}d")
            elif isinstance(x, np.ndarray):
                v = s = reals16(x) if large else [str(y) for y in x.tolist()]
                spec.append(f"%{w}s")
            else:
                s = "" if x is None else real16(x) if large and isinstance(x, float) else str(x)
                spec.append(s.rjust(w).replace("%", "%%"))
                v, s = None, [s]
            vals.append(v)
            f.append(s)
        chunks = [list(range(i, min(i + per, len(cols)))) for i in range(0, max(len(cols), 1), per)]
        if large and len(chunks) % 2:
            chunks.append([])
        k = len(chunks) - 1                                # continuation markers per card
        last = f[chunks[-1][-1]] if chunks[-1] else None
        if any(s is not None and max(map(len, s)) > w for s in f) or k and self._n + m * k >= 36 ** 6 \
                or large and last is not None and "" in last:     # (a blank last field: `large` strips the line)
            for j in range(m):                                      # card by card (raises for a field that does not fit)
                (self.large if large else self.small)(name, [x[j] if isinstance(x, np.ndarray) else x for x in cols])
            return
        mk = _base36(np.arange(self._n + 1, self._n + 1 + m * k, dtype=np.int64)) if k else []
        self._n += m * k
        char = "*" if large else "+"
        fmt, args = [], []                                 # one format of the whole card, all the cards in one operation
        for i, ch in enumerate(chunks):
            head = ((name + "*") if large else name).ljust(8) if i == 0 else char + "%s" + (" " if ch or not large else "")
            if i:
                args.append(mk[i - 1::k])
            line = head + "".join(spec[c] for c in ch)
            args += [vals[c] for c in ch if vals[c] is not None]
            if i < k:
                line += " " * (64 - w * len(ch)) + char + "%s"
                args.append(mk[i::k])
            fmt.append(line)
        self.lines.append("\n".join(["\n".join(fmt)] * m) % tuple(chain.from_iterable(zip(*args))))   # m cards, one entry

    def comment(self, s: str) -> None:
        self.lines.append(("$ " + text(s, 70)).rstrip())


def start(dm: DiscreteModel, sol: str, modes: int, title: str, spc: bool, mpc: bool, thermal: bool, grid_forces: bool = False):
    """The card writer with the executive and case control (one SUBCASE per load case of SOL 101, the EIGRL of SOL 103)
    and the first bulk cards (PARAM GRDPNT 0: the mass properties about the origin); `grid_forces` = GPFORCE output in
    SOL 101 (the section forces of the comparison); returns (writer, LOAD set id per case, TEMPERATURE set id per case)."""
    nc = len(dm.case_names)
    head = [f"SOL {101 if sol == 'static' else 103}", "CEND", f"TITLE = {text(title) or 'FEAB model'}", "ECHO = NONE",
            "DISPLACEMENT(PLOT) = ALL"]
    if sol == "static":
        head += ["SPCFORCES(PLOT) = ALL", "STRESS(PLOT) = ALL"] + (["GPFORCE(PLOT) = ALL"] if grid_forces else [])
    if spc:
        head.append(f"SPC = {SPC_SID}")
    if mpc:
        head.append(f"MPC = {extras.MPC_SID}")
    load_sid, temp_sid = {}, {}
    if sol == "static":
        for k, case in enumerate(dm.case_names):
            head += [f"SUBCASE {k + 1}", f"  LABEL = {text(case, LABEL_CHARS) or f'case {k + 1}'}"]
            load_sid[k] = LOAD_SID0 + k
            head.append(f"  LOAD = {load_sid[k]}")
            if thermal:
                temp_sid[k] = LOAD_SID0 + nc + k
                head.append(f"  TEMPERATURE(LOAD) = {temp_sid[k]}")
    else:
        head += [f"METHOD = {METHOD_SID}"]
    c = _Cards()
    c.lines += head + ["BEGIN BULK"]
    c.comment("written by FEAB (GPL-3.0-or-later); units mm, t, s, N, MPa")
    c.small("PARAM", ["POST", -1])
    c.small("PARAM", ["GRDPNT", 0])
    if sol == "modal":
        c.small("PARAM", ["COUPMASS", 1])
        c.small("EIGRL", [METHOD_SID, None, None, int(modes), None, None, None, "MASS"])
    return c, load_sid, temp_sid


def check_solution(sol: str, modes: int) -> None:
    if sol not in ("static", "modal"):
        raise BdfError(f"unknown solution {sol!r} (static = SOL 101, modal = SOL 103)")
    if sol == "modal" and int(modes) < 1:
        raise BdfError("modes must be at least 1")


def spc_cards(c: _Cards, dm: DiscreteModel, values: bool) -> list[tuple[int, float]]:
    """SPC1 (held at zero, one card per component set and 1000 grids) and SPC (a prescribed value, `values` = the FEAB g,
    else zero) of the constrained DOFs (3 or 6 per node); returns the non-zero (DOF, value)."""
    nc = dm.ncomp
    fixed = np.nonzero(dm.fixed)[0]
    gvals = dm.g[fixed] if values else np.zeros(len(fixed))
    zero: dict[int, list[int]] = {}
    for d, v in zip(fixed, gvals):
        if v == 0.0:
            zero.setdefault(int(d) // nc, []).append(int(d) % nc + 1)
    by_comp: dict[str, list[int]] = {}
    for node, comps in zero.items():
        by_comp.setdefault("".join(str(x) for x in sorted(comps)), []).append(node + 1)
    for comp, grids in sorted(by_comp.items()):
        for i in range(0, len(grids), 1000):
            c.small("SPC1", [SPC_SID, comp, *grids[i:i + 1000]])
    nonzero = [(int(d), float(v)) for d, v in zip(fixed, gvals) if v != 0.0]
    for d, v in nonzero:
        c.large("SPC", [SPC_SID, d // nc + 1, str(d % nc + 1), v])
    return nonzero


def solid_cards(c: _Cards, dm: DiscreteModel, alpha, first_id: int = 1, first_eid: int = 1) -> list[dict]:
    """MAT1 / MAT9 + PSOLID (ids from `first_id`) per (material, density) group with the expansion coefficient `alpha` (per
    material, None = no temperature change) and the CTETRA of the group (element e -> e + first_eid)."""
    names = dm.info.get("materials", [])
    mats_info = []
    for gi, (mi, rho, els) in enumerate(groups(dm)):
        pid = first_id + gi
        mname = names[mi] if mi < len(names) else f"material {mi + 1}"
        a = float(alpha[mi]) if alpha is not None else None
        c.comment(f"material {pid}: {mname}")
        if is_isotropic(dm.Ctab[mi]):
            E, nu = elastic_constants(dm.Ctab[mi], BdfError, "the bulk data file (MAT1)")
            c.large("MAT1", [pid, float(E), None, float(nu), float(rho), *([float(a), 0.0] if a is not None else [])])
        else:                                              # MAT9: G11 G12 ... G66 row by row, strains x y z xy yz zx
            E = nu = float("nan")
            G = dm.Ctab[mi][np.ix_(MAT9_ORDER, MAT9_ORDER)]
            c.large("MAT9", [pid, *(float(G[i, j]) for i in range(6) for j in range(i, 6)), float(rho),
                             *([a, a, a, 0.0, 0.0, 0.0, 0.0] if a is not None else [])])
        c.small("PSOLID", [pid, pid])
        c.many("CTETRA", [els + first_eid, pid, *(dm.tets[els][:, CTETRA_ORDER].astype(np.int64) + 1).T])
        mats_info.append({"pid": pid, "mid": pid, "material": mname, "E": E, "nu": nu, "rho": rho, "alpha": a,
                          "elements": int(len(els))})
    return mats_info


def model_cards(c: _Cards, dm: DiscreteModel, sol: str, lo, alpha, load_sid: dict):
    """The solid model: GRID, MAT1 / MAT9 + PSOLID per (material, density) group with the expansion coefficient `alpha`
    (per material, None = no temperature change), CTETRA, the supports (prescribed values in statics only) and the parts
    outside the mesh (`extras`; `sol` 'static' writes the inertia of the masses on the extra nodes into the LOAD sets of
    `load_sid`, otherwise the masses as mode masses). Returns (materials, the non-zero prescribed DOFs, extras counts)."""
    if sol != "static" and any(rho <= 0 for _, rho, _ in groups(dm)):
        raise BdfError("every material needs a density for natural frequencies")
    c.many("GRID", [np.arange(1, len(dm.nodes) + 1), None, *np.asarray(dm.nodes, np.float64).T], large=True)
    mats_info = solid_cards(c, dm, alpha)
    nonzero = spc_cards(c, dm, sol == "static")
    xinfo = None
    if lo is not None:
        try:
            xinfo = extras.write(c, dm, lo, sol, len(dm.tets), list(dm.case_names), load_sid)
        except extras.ExtrasError as e:
            raise BdfError(str(e)) from None
    return mats_info, nonzero, xinfo


def check_model(dm: DiscreteModel) -> None:
    if dm.ncomp != 3:
        raise BdfError("the Nastran export writes structural models only (3 DOFs per node)")
    if dm.tets.ndim != 2 or dm.tets.shape[1] != 10:
        raise BdfError("only tet10 (CTETRA with 10 nodes) meshes are written")
    if len(dm.nodes) >= 10 ** 8 or len(dm.tets) >= 10 ** 8:
        raise BdfError("more than 99 999 999 nodes or elements do not fit into the 8-character id fields")


def write_bdf(dm: DiscreteModel, path: str | Path, sol: str = "static", modes: int = 10, title: str = "",
              grid_forces: bool = False) -> dict:
    """Write the bulk data file of `sol` ('static' = SOL 101 | 'modal' = SOL 103 with `modes` modes; `grid_forces` = the
    GPFORCE output of SOL 101); returns what was written (counts, set ids, the material constants, the id maps)."""
    if dm.ncomp == 6 and "shell_tris" in dm.arrays:
        from feab_nastran.shell import write_shell_bdf
        return write_shell_bdf(dm, path, sol, modes, title, grid_forces)
    check_model(dm)
    check_solution(sol, modes)
    nc = len(dm.case_names)
    dT = dm.arrays.get("dT") if sol == "static" else None
    alpha = dm.arrays.get("alpha")
    if dT is not None and alpha is None:
        raise BdfError("a temperature change needs the thermal expansion coefficients (alpha)")
    try:
        lo = extras.layout(dm)
    except extras.ExtrasError as e:
        raise BdfError(str(e)) from None
    fixed = np.nonzero(dm.fixed)[0]
    held_extra = lo is not None and lo.con is not None and bool(lo.con.extra_fixed.any())
    c, load_sid, temp_sid = start(dm, sol, modes, title, bool(len(fixed)) or held_extra,
                                  lo is not None and extras.has_mpc(lo, sol), dT is not None, grid_forces)
    mats_info, nonzero, xinfo = model_cards(c, dm, sol, lo, alpha if dT is not None else None, load_sid)
    if xinfo is not None and dT is not None and lo.con is not None:
        raise BdfError("a temperature change with constraint equations (bolts, rigid faces) is not written")
    # ------------------------------------------------------------------ loads and temperatures
    n_force = 0
    if sol == "static":
        F3 = dm.F.reshape(len(dm.nodes), 3, -1)
        for k in range(nc):
            nz = np.nonzero(np.abs(F3[:, :, k]).sum(axis=1) > 0)[0]
            c.many("FORCE", [load_sid[k], nz + 1, None, 1.0, *F3[nz, :, k].T], large=True)
            if not len(nz):                                  # an empty case: one zero force, so LOAD names a set
                c.large("FORCE", [load_sid[k], 1, None, 0.0, 1.0, 0.0, 0.0])
            n_force += int(len(nz))
            if dT is not None:
                c.small("TEMPD", [temp_sid[k], "0."])
                nt = np.nonzero(dT[:, k])[0]
                c.many("TEMP", [temp_sid[k], nt + 1, dT[nt, k]], large=True)
    c.lines.append("ENDDATA")
    Path(path).write_text("\n".join(c.lines) + "\n", encoding="ascii", newline="\n")
    return {"sol": 101 if sol == "static" else 103, "path": str(path), "nodes": int(len(dm.nodes)),
            "elements": int(len(dm.tets)), "materials": mats_info, "spc_dofs": int(len(fixed)),
            "prescribed_nonzero": int(len(nonzero)), "force_cards": n_force,
            "cases": [{"subcase": k + 1, "name": n, "load_sid": load_sid.get(k), "temp_sid": temp_sid.get(k)}
                      for k, n in enumerate(dm.case_names)] if sol == "static" else [],
            "modes": int(modes) if sol == "modal" else 0, "thermal": dT is not None,
            "ids": "GRID = FEAB node + 1, CTETRA = FEAB element + 1" + (
                f"; extra GRID = mesh nodes + pair + 1 (6 DOFs), auxiliary GRIDs from {lo.n + lo.pairs + 1}" if lo else ""),
            "outside_mesh": xinfo, "units": "mm, t, s, N, MPa"}
