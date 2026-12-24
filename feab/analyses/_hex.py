"""Static and modal analyses of a hex20 / wedge15 mesh (`Mesh.cells`): solved in CalculiX, the own kernel solves tet10 only.

The same DiscreteModel as on a tet10 mesh (supports, consistent nodal loads, temperature changes) goes to the linear deck
of `feab.backends.calculix.deck` with C3D20R (C3D20 with the mesh setting hex_full_integration) and C3D15 elements;
U and RF come from the .dat, the nodal stresses from the .frd (ccx extrapolation and averaging). The equilibrium is the
own check on the ccx reactions. Modal: frequencies and mass-normalized shapes of ccx; the participation factors and
effective masses from the shapes and the lumped nodal masses of the elements (rho dV shared by the shape functions),
an estimate (the consistent mass of ccx is not read back)."""
from __future__ import annotations

import os
import shutil
import tempfile
from pathlib import Path

import numpy as np

from feab.discrete import DiscreteModel
from feab.kernel.constraints import rigid_motions
from feab.post import EquilibriumError, equilibrium_tol, ModalResults, StaticResults


def is_hex(dm: DiscreteModel) -> bool:
    return "cells" in dm.arrays


def _workdir(prefix: str, base: str | Path | None = None) -> Path:
    """A new work folder of a CalculiX run under `base`, else FEAB_CCX_WORKDIR, else the temporary folder."""
    base = Path(base or os.environ.get("FEAB_CCX_WORKDIR") or tempfile.gettempdir())
    base.mkdir(parents=True, exist_ok=True)
    return Path(tempfile.mkdtemp(prefix=prefix, dir=base))


def _refuse(dm: DiscreteModel, kind: str) -> None:
    from feab.backends.calculix.deck import DeckError
    if dm.info.get("prestress") or "base_state" in dm.info:
        raise DeckError(f"{kind} on a hex20 mesh: a prestressed state is not written to the CalculiX deck; use a tet10 mesh")


def solve_static(dm: DiscreteModel, threads: int = 0) -> StaticResults:
    from feab.backends.calculix import solve_static as ccx_static
    _refuse(dm, "static")
    wd = _workdir("feab_ccx_hex_")
    try:
        res = ccx_static(dm, wd, title=dm.info.get("type", "static"), threads=threads)
    finally:
        shutil.rmtree(wd, ignore_errors=True)
    worst = max(res.equilibrium.values()) if res.equilibrium else 0.0
    if worst > equilibrium_tol(dm):
        raise EquilibriumError(f"equilibrium check failed: imbalance {worst:.2e} (limit {equilibrium_tol(dm):.0e})")
    run = res.info["run"]
    res.info = {"dof": int(dm.ndof), "backend": "calculix", "element": dm.info.get("element"), "thermal_strain": res.dT is not None,
                "ccx": {k: run[k] for k in ("exe", "version", "seconds", "threads")}, "note": res.info["note"], **dm.info}
    if res.dT is not None:
        res.info["alpha"] = [float(x) for x in dm.arrays["alpha"]]
    if dm.info.get("combinations"):
        from feab.model import Combination
        from feab.post.combinations import append_static
        res = append_static(res, [Combination(**c) for c in dm.info["combinations"]])
    return res


def nodal_mass(dm: DiscreteModel) -> np.ndarray:
    """(n,) lumped nodal masses of the hex20 / wedge15 or tet10 elements: rho dV of every element shared by its shape functions
    (the row sums of the consistent mass), exact for the momentum and the kinetic energy of a rigid translation."""
    from feab.kernel.integrate import body_force
    el = dm.arrays["cells"] if "cells" in dm.arrays else dm.tets
    return body_force(dm.nodes, el, dm.density, np.array([1.0, 0.0, 0.0])).reshape(-1, 3)[:, 0]


def solve_modal(dm: DiscreteModel, modes: int, threads: int = 0) -> ModalResults:
    from feab.backends.calculix import solve_modal as ccx_modal
    _refuse(dm, "modal")
    if modes < 1:
        from feab.backends.calculix.deck import DeckError
        raise DeckError("modes must be at least 1")
    free_body = not dm.supported
    wd = _workdir("feab_ccx_hex_")
    try:                                   # a free body: ccx gives the 6 rigid modes (near 0 Hz) among the lowest
        r = ccx_modal(dm, wd, modes + (6 if free_body else 0), title="modal", threads=threads)
    finally:
        shutil.rmtree(wd, ignore_errors=True)
    lam, shapes = r.eigenvalues, r.shapes
    n = len(dm.nodes)
    freq = np.sqrt(np.maximum(lam, 0.0)) / (2 * np.pi)
    rigid = np.zeros(len(freq), bool)
    if free_body and len(freq):
        rigid[:6] = True
        freq[:6] = 0.0
    m = nodal_mass(dm)
    held = dm.fixed.reshape(n, 3)
    R = rigid_motions(dm.nodes).reshape(n, 3, 6)            # rigid motions about the origin (x y z rx ry rz)
    R[held] = 0.0                                           # the free DOFs only
    MR = (m[:, None, None] * R).reshape(3 * n, 6)
    gamma = shapes.reshape(3 * n, -1).T @ MR
    total = np.einsum("ij,ij->j", R.reshape(3 * n, 6), MR)
    info = {"requested_modes": int(modes), "free_body": free_body, "backend": "calculix", "element": dm.info.get("element"),
            "rigid_modes": int(rigid.sum()), "dof": int(dm.ndof),
            "ccx": {k: r.info["run"][k] for k in ("exe", "version", "seconds", "threads")},
            "note": "participation factors and effective masses with the lumped nodal masses (an estimate)", **dm.info}
    return ModalResults(freq, lam, shapes, gamma, gamma ** 2, total, rigid, info, dm.arrays.get("state_T"))
