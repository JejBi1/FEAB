"""CalculiX 2D elements: deck of a 2D DiscreteModel (CAX6 axisymmetric, CPS6 plane stress, CPE6 plane strain).

CalculiX conventions (CalculiX 2.23 User's Manual, 2D elements; checked by trials, see docs/methods/en/twod.md):
- the nodes lie in the global x-y plane (z = 0); for CAX6 x = radius, y = axis of symmetry. The corners of an element
  go counterclockwise seen from +z (otherwise "nonpositive jacobian");
- CalculiX expands a 2D element into a 3D wedge. A *CLOAD of CAX6 is the force over the whole circumference, a *CLOAD
  of CPS6 / CPE6 the force over the whole thickness. The .frd holds the 2D nodes only;
- *NODE PRINT of the 2D nodes gives U (7 significant digits) and RF. RF of CPS6 / CPE6 is over the whole thickness;
  RF of CAX6 is the force of the expanded segment of 2 degrees, so the whole circumference is SEGMENT x RF;
- stresses (.frd, xx yy zz xy yz zx): CAX6 sxx = sigma_r, syy = sigma_z (axial), szz = sigma_theta (hoop),
  sxy = tau_rz; CPS6 szz = 0; CPE6 szz = nu (sxx + syy) - E alpha dT.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from feab.backends.calculix.deck import (DeckError, _f, _lines, boundary_card, cload_card, elastic_constants, material_card,
                                          node_card, text)

JOB = "feab_2d"
ELEMENT = {"axisymmetric": "CAX6", "plane_stress": "CPS6", "plane_strain": "CPE6"}
SEGMENT = 180.0                 # CAX6: whole circumference / the 2-degree segment of the .dat forces


def heated(dm) -> np.ndarray:
    """Elements with the thermal strain (bool per element; all when the model has no `twod_heated`)."""
    n = len(dm.arrays["twod_tris"])
    return np.broadcast_to(np.asarray(dm.arrays.get("twod_heated", True), bool), (n,))


def write_deck(dm, path: str | Path, procedure: str, modes: int = 10) -> dict:
    """Deck of `procedure` 'static' (one *STATIC step per load case) or 'modal' (*FREQUENCY, `modes` modes)."""
    kind, tris, mat = dm.info["kind"], dm.arrays["twod_tris"], dm.arrays["twod_mat"]
    rho, alpha, dT = dm.arrays["twod_mat_rho"], dm.arrays["twod_mat_alpha"], dm.arrays["twod_dT"]
    thermal = procedure == "static" and bool(np.any(dT))
    if procedure == "modal" and (rho[np.unique(mat)] <= 0).any():
        raise DeckError("every material needs a density for natural frequencies")
    names = dm.info.get("materials", [])
    out = ["*HEADING\nFEAB 2D model\n** written by FEAB (GPL-3.0-or-later); CalculiX runs as a separate program\n",
           node_card(dm.nodes, 2)]
    hot = heated(dm)
    for mi in np.unique(mat):
        for h in (True, False):                     # the elements not heated: a copy of the material without expansion
            els = np.nonzero((mat == mi) & (hot == h))[0]
            if not len(els):
                continue
            lab = f"{mi + 1}" if h else f"{mi + 1}C"
            E, nu = elastic_constants(dm.Ctab[mi])
            out.append(f"*ELEMENT, TYPE={ELEMENT[kind]}, ELSET=EG{lab}\n"
                       + _lines("%d" + ", %d" * 6, np.column_stack([els + 1, tris[els] + 1]))
                       + material_card(f"M{lab}", names[mi] if mi < len(names) else mi, E, nu, rho[mi],
                                       (alpha[mi] if h else 0.0) if thermal else None)
                       + f"*SOLID SECTION, ELSET=EG{lab}, MATERIAL=M{lab}\n"
                       + ("" if kind == "axisymmetric" else f"{_f(dm.info['thickness'])}\n"))
    fixed = np.nonzero(dm.fixed)[0]
    out.append(boundary_card(fixed, dm.g[fixed]))
    if thermal:
        out.append(f"*INITIAL CONDITIONS, TYPE=TEMPERATURE\nNALL, {_f(0.0)}\n")
    if procedure == "static":
        for k, case in enumerate(dm.case_names):
            out.append(f"** load case {k + 1}: {text(case)}\n*STEP\n*STATIC, SOLVER=SPOOLES\n" + cload_card(dm.F[:, k], ", OP=NEW")
                       + (f"*TEMPERATURE, OP=NEW\nNALL, {_f(dT[k])}\n" if thermal else "")
                       + "*NODE PRINT, NSET=NALL\nU, RF\n*EL FILE\nS\n*END STEP\n")
    elif procedure == "modal":
        if modes < 1:
            raise DeckError("modes must be at least 1")
        out.append(f"*STEP\n*FREQUENCY, SOLVER=SPOOLES\n{int(modes)}\n*NODE PRINT, NSET=NALL\nU\n*END STEP\n")
    else:
        raise DeckError(f"unknown 2D procedure {procedure!r} (static, modal)")
    Path(path).write_text("".join(out), encoding="ascii", newline="\n")
    return {"procedure": procedure, "element": ELEMENT[kind], "nodes": len(dm.nodes), "elements": int(len(tris)),
            "boundary_dofs": int(len(fixed)), "thermal": thermal}
