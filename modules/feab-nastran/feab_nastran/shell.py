"""Nastran bulk data file of a SHELL DiscreteModel (6 DOFs per node: shell_static, shell_modal) for NX / Simcenter Nastran
or MSC Nastran. MYSTRAN has no CTRIA6 (it reads no element of such a deck), so the shell deck is not solved here.

What is written (the same model as the CalculiX S6 deck, `feab.backends.calculix.shell`):
- GRID i + 1 for FEAB node i; a node with local axes (an inclined support: `shell_frames`, columns = local x y z) gets
  CD = a CORD2R of those axes, so its SPC components and its output are in them (= *TRANSFORM, TYPE=R of CalculiX);
- CTRIA6 e + 1 for FEAB element e: the FEAB tri6 order (corners, mid-sides 1-2, 2-3, 3-1) IS the CTRIA6 order G1 ... G6,
  so the element normal (G2 - G1) x (G3 - G1) is the FEAB one; the offset of a part (FEAB: the mid-surface at
  x - offset t n) is ZOFFS = -offset t (the reference plane from the grids along the element normal);
- a plain part: MAT1 (E, NU, RHO) + PSHELL with the same material for membrane, bending (12I/T^3 = 1) and transverse shear
  (TS/T = 5/6);
- a layup: MAT8 per ply material (ids after the sections) (E1 E2 NU12 G12 G1Z = G13 G2Z = G23 RHO) and PCOMP (plies from the bottom = the
  first line, Z0 = -t/2); the material axis = a CORD2R per layup (x = the layup axis e1, z = the part normal) named in
  the MCID field of its elements, the ply angle THETA from it about the element normal (= the *ORIENTATION per ply of
  CalculiX);
- SPC1 / SPC on the held components 1-6 (drilling rotation: held only with all three rotations, as in FEAB), PARAM
  AUTOSPC YES (CTRIA6 has no drilling stiffness: Nastran holds the singular rotation about the normal);
- loads: FORCE and MOMENT (CID 0) from the FEAB consistent nodal forces and moments, so the load vectors are identical;
- a mixed model: the solid elements as CTETRA after the shells (element len(shells) + e + 1, `bdf.solid_cards`), sharing
  the grids of the joint (a grid of the solids alone keeps its components 4-6 unused: AUTOSPC);
- SOL 101 (one SUBCASE per load case) or SOL 103 (EIGRL, consistent mass), from `bdf.start`.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from feab.backends import elastic_constants
from feab.backends.calculix.shell import groups
from feab_nastran.bdf import BdfError, _Cards, check_solution, solid_cards, spc_cards, start

CORD_ID0 = 1                      # CORD2R ids: the local node axes first, then one per layup


def _cord(c: _Cards, cid: int, ex, ez) -> None:
    """CORD2R `cid`: origin 0, z along ez, x along ex (A = origin, B = on z, C = in the xz plane)."""
    c.large("CORD2R", [cid, 0, 0.0, 0.0, 0.0, *(float(v) for v in ez), *(float(v) for v in ex)])


def write_shell_bdf(dm, path: str | Path, sol: str = "static", modes: int = 10, title: str = "",
                    grid_forces: bool = False) -> dict:
    check_solution(sol, modes)
    if len(dm.nodes) >= 10 ** 8:
        raise BdfError("more than 99 999 999 nodes do not fit into the 8-character id fields")
    tris, n = dm.arrays["shell_tris"], len(dm.nodes)
    names = dm.info.get("materials", [])
    grp = groups(dm)
    if sol == "modal" and any(g[2] <= 0 for g in grp):
        raise BdfError("every material needs a density for natural frequencies")
    fixed = np.nonzero(dm.fixed)[0]
    c, load_sid, _ = start(dm, sol, modes, title, bool(len(fixed)), False, False, grid_forces)
    c.small("PARAM", ["AUTOSPC", "YES"])
    # ------------------------------------------------------------------ coordinate systems and grids
    T = dm.arrays.get("shell_frames")
    local = np.zeros(n, bool) if T is None else ~np.isclose(T, np.eye(3), atol=1e-12).all(axis=(1, 2))
    cd = np.zeros(n, np.int64)
    cid = CORD_ID0
    if local.any():
        uniq, inv = np.unique(np.round(T[local].reshape(-1, 9), 12), axis=0, return_inverse=True)
        for k, row in enumerate(uniq):
            r = row.reshape(3, 3)
            _cord(c, cid + k, r[:, 0], r[:, 2])
        cd[local] = cid + inv.ravel()
        cid += len(uniq)
    for i, (x, y, z) in enumerate(dm.nodes):
        c.large("GRID", [i + 1, None, float(x), float(y), float(z), *([int(cd[i])] if cd[i] else [])])
    # ------------------------------------------------------------------ materials, properties, elements
    layups = dm.info.get("layups", [])
    lay_cid, ply_mid = {}, {}
    sections = []
    for gi, (mi, t, rho, off, li, els) in enumerate(grp):
        pid = gi + 1
        mcid = None
        if li >= 0:
            lay = layups[li]
            if li not in lay_cid:
                lay_cid[li] = cid
                _cord(c, cid, lay["e1"], lay["normal"])
                cid += 1
            mcid = lay_cid[li]
            plies = []
            for p in lay["plies"]:
                if p["material"] not in ply_mid:
                    ply_mid[p["material"]] = len(grp) + len(ply_mid) + 1
                    c.comment(f"ply material {p['material']}")
                    c.large("MAT8", [ply_mid[p["material"]], p["E1"], p["E2"], p["nu12"], p["G12"], p["G13"], p["G23"],
                                     float(p["rho"])])
                plies += [ply_mid[p["material"]], float(p["thickness"]), float(p["angle"]), None]
            c.comment(f"section {pid}: layup of part {lay['part']}")
            c.large("PCOMP", [pid, None, None, None, None, None, None, None, *plies])
        else:
            E, nu = elastic_constants(dm.Ctab[mi], BdfError, "the bulk data file (MAT1)")
            c.comment(f"section {pid}: {names[mi] if mi < len(names) else f'material {mi + 1}'}, t = {t:g} mm")
            c.large("MAT1", [pid, float(E), None, float(nu), float(rho)])
            c.large("PSHELL", [pid, pid, float(t), pid, 1.0, pid, 5.0 / 6.0])
        zoffs = -off * t if off else 0.0
        for e in els:
            nodes = (int(v) + 1 for v in tris[e])
            if zoffs or mcid is not None:
                c.large("CTRIA6", [int(e) + 1, pid, *nodes, mcid, float(zoffs) if zoffs else None])
            else:
                c.small("CTRIA6", [int(e) + 1, pid, *nodes])
        sections.append({"pid": pid, "layup": layups[li]["part"] if li >= 0 else None, "thickness": t, "zoffs": zoffs,
                         "material": names[mi] if 0 <= mi < len(names) else None, "elements": int(len(els))})
    solids = solid_cards(c, dm, None, len(grp) + len(ply_mid) + 1, len(tris) + 1) if len(dm.tets) else []
    # ------------------------------------------------------------------ constraints (in the CD axes of the grid)
    nonzero = spc_cards(c, dm, sol == "static")
    # ------------------------------------------------------------------ loads (global axes)
    n_cards = 0
    if sol == "static":
        F6 = dm.F.reshape(n, 6, -1)
        for k in range(len(dm.case_names)):
            written = 0
            for card, sl in (("FORCE", slice(0, 3)), ("MOMENT", slice(3, 6))):
                for i in np.nonzero(np.abs(F6[:, sl, k]).sum(axis=1) > 0)[0]:
                    c.large(card, [load_sid[k], int(i) + 1, 0, 1.0, *(float(v) for v in F6[i, sl, k])])
                    written += 1
            if not written:
                c.large("FORCE", [load_sid[k], 1, 0, 0.0, 1.0, 0.0, 0.0])
            n_cards += written
    c.lines.append("ENDDATA")
    Path(path).write_text("\n".join(c.lines) + "\n", encoding="ascii", newline="\n")
    return {"sol": 101 if sol == "static" else 103, "path": str(path), "nodes": n, "elements": int(len(tris)),
            "element": "CTRIA6", "sections": sections, **({"solids": solids} if solids else {}), "spc_dofs": int(len(fixed)), "prescribed_nonzero": len(nonzero),
            "load_cards": n_cards, "local_axes_grids": int(local.sum()),
            "cases": [{"subcase": k + 1, "name": nm, "load_sid": load_sid.get(k)} for k, nm in enumerate(dm.case_names)]
            if sol == "static" else [],
            "modes": int(modes) if sol == "modal" else 0,
            "ids": "GRID = FEAB node + 1, CTRIA6 = FEAB element + 1; CORD2R 1... = local node axes, then one per layup",
            "solver_note": "MYSTRAN has no CTRIA6: run the deck in NX / Simcenter or MSC Nastran",
            "units": "mm, t, s, N, MPa"}
