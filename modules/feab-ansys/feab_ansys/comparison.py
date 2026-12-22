"""The text files that the APDL input makes Ansys write (`apdl.FILES`) and their comparison with the own results.

Static: the displacements, the von Mises stress of the averaged nodal components at the corner nodes (Ansys has none at
mid-side nodes; shells: the larger one of the top and bottom surface) and the reaction force of every support; modal: frequencies and MAC of the paired elastic modes; heat:
nodal temperatures. A difference is relative to the largest own value (temperatures: to the largest temperature
difference in the model). `feab_run.txt` must hold the number of the present model.

The default limits (`TOLERANCES`) are an engineering choice: solids use the same element formulation, shells do not
(FEAB: thin plate facets, SHELL281: a curved element with transverse shear)."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from feab.backends.calculix.check import CcxModal
from feab.backends.calculix.check import compare_modal as _compare_modal
from feab.discrete import DiscreteModel
from feab.kernel.recovery import von_mises
from feab_ansys import apdl

TOLERANCES = {"solid": {"U": 1e-3, "von_mises": 0.05, "reactions": 1e-3, "frequency": 1e-3, "mac": 0.99, "T": 1e-3},
              "shell": {"U": 0.03, "von_mises": 0.10, "reactions": 0.02, "frequency": 0.03, "mac": 0.95, "T": 0.01}}
_REAL = re.compile(r"[-+]?\d+[.]?\d*(?:[EeDd][-+]?\d+|[-+]\d{3})?|[-+]?[.]\d+(?:[EeDd][-+]?\d+)?")
_BARE_EXPONENT = re.compile(r"(?<=[\d.])([-+]\d{3})$")        # Fortran drops the E of a 3-digit exponent


class ResultError(ValueError):
    """The result files are missing, damaged or of another model."""


def _value(s: str) -> float:
    return float(_BARE_EXPONENT.sub(r"E\1", s.replace("D", "E").replace("d", "e")))


def read_table(folder: Path, name: str, columns: int, rows: int | None = None) -> np.ndarray:
    """(rows, columns) of a file written by *VWRITE."""
    p = folder / name
    if not p.is_file():
        raise ResultError(f"the file {name} is not in {folder}: run the input in Ansys and give the folder it ran in")
    out = []
    for i, line in enumerate(p.read_text(encoding="ascii", errors="replace").splitlines(), 1):
        if not line.strip():
            continue
        v = _REAL.findall(line)
        if len(v) != columns:
            raise ResultError(f"{name}, line {i}: {columns} numbers expected, got {line.strip()[:60]!r}")
        out.append([_value(x) for x in v])
    if rows is not None and len(out) != rows:
        raise ResultError(f"{name} has {len(out)} rows, {rows} expected (did the run end early?)")
    return np.array(out, float).reshape(-1, columns)


def check_run(dm: DiscreteModel, kind: str, folder: Path) -> int:
    """The number of cases or modes of the run; refuses results of another model."""
    run = read_table(folder, apdl.FILES["run"], 3, 1)[0]
    if int(run[0]) != apdl.model_id(dm, kind) or int(run[1]) != len(dm.nodes):
        raise ResultError("the Ansys results belong to another model or an older state of it: export the input again and run it")
    return int(run[2])


def _table(folder: Path, key: str, k: int, columns: int, n: int) -> np.ndarray:
    return read_table(folder, apdl.FILES[key].format(k=k), columns, n)


def _rel(a: np.ndarray, b: np.ndarray) -> float:
    scale = float(np.abs(b).max(initial=0.0))
    d = float(np.abs(a - b).max(initial=0.0))
    return d / scale if scale > 0 else d


def _limits(dm: DiscreteModel, tol: dict | None, keys: tuple[str, ...]) -> dict:
    bad = set(tol or {}) - set(TOLERANCES["solid"])
    if bad:
        raise ResultError(f"unknown tolerance {', '.join(sorted(bad))} (known: {', '.join(TOLERANCES['solid'])})")
    kind = "shell" if "shell_tris" in dm.arrays or "hshell_tris" in dm.arrays else "solid"
    out = {**TOLERANCES[kind], **(tol or {})}
    return {k: float(out[k]) for k in keys}


def reactions(dm: DiscreteModel, RF: np.ndarray, k: int) -> dict[str, np.ndarray]:
    """Force of every support [N] in global axes from the reactions RF (n, 3) in the node axes. The input leaves out the
    loads on held DOFs, FEAB counts them into the reaction: they are taken off here. A node of two supports counts for
    the first (as in FEAB)."""
    F = apdl.nodal_loads(dm)[:, :3, k]
    held = dm.fixed.reshape(-1, dm.ncomp)[:, :3]
    R = np.where(held, RF - F, 0.0)
    T = apdl.local_frames(dm)
    if T is not None:
        R = np.einsum("nij,nj->ni", T, R)
    out = {}
    if dm.ncomp == 3:                                        # solids: every DOF belongs to one support
        for lab, dofs in dm.support_dofs.items():
            v = np.zeros(3)
            np.add.at(v, np.asarray(dofs) % 3, R.ravel()[dofs])
            out[lab] = v
        return out
    seen = np.zeros(len(dm.nodes), bool)
    for lab, dofs in dm.support_dofs.items():
        nodes = np.unique(np.asarray(dofs, np.int64) // dm.ncomp)
        out[lab] = R[nodes[~seen[nodes]]].sum(axis=0)
        seen[nodes] = True
    return out


def stress_nodes(dm: DiscreteModel) -> np.ndarray:
    """The nodes of the stress comparison: Ansys averages element stresses at corner nodes only; the nodes shared by solids
    and shells are left out (the average there mixes two element types)."""
    solid = np.unique(dm.tets[:, :4])
    if "shell_tris" not in dm.arrays:
        return solid
    return np.setxor1d(solid, np.unique(dm.arrays["shell_tris"][:, :3]))


def compare_static(own, dm: DiscreteModel, folder: Path, tol: dict | None = None) -> dict:
    lim = _limits(dm, tol, ("U", "von_mises", "reactions"))
    n = len(dm.nodes)
    if check_run(dm, "static", folder) != len(dm.case_names):
        raise ResultError("the Ansys results have another number of load cases")
    at, cases = stress_nodes(dm), {}
    for k, name in enumerate(dm.case_names):
        U = _table(folder, "u", k + 1, 3, n)
        vm = von_mises(_table(folder, "s", k + 1, 6, n))
        if "shell_tris" in dm.arrays:
            vm = np.maximum(vm, von_mises(_table(folder, "sb", k + 1, 6, n)))
        R = reactions(dm, _table(folder, "rf", k + 1, 3, n), k)
        Ro = {lab: np.asarray(own.reactions[name][lab], float)[:3] for lab in R}
        largest = max((float(np.linalg.norm(v)) for v in Ro.values()), default=0.0)
        load = float(np.abs(apdl.nodal_loads(dm)[:, :3, k]).sum())
        scale = max(largest, 1e-3 * load) or 1.0
        i, j = int(at[np.argmax(own.vm[at, k])]), int(at[np.argmax(vm[at])])
        cases[name] = {"U": _rel(U, own.U[:, :, k]), "von_mises": _rel(vm[at], own.vm[at, k]),
                       "reactions": max((float(np.abs(R[x] - Ro[x]).max()) for x in R), default=0.0) / scale,
                       "max_U_mm": {"feab": float(np.linalg.norm(own.U[:, :, k], axis=1).max()),
                                    "ansys": float(np.linalg.norm(U, axis=1).max())},
                       "max_von_mises_MPa": {"feab": float(own.vm[i, k]), "at_node": i, "ansys": float(vm[j]), "at_node_ansys": j},
                       "reactions_N": {x: {"feab": Ro[x].tolist(), "ansys": R[x].tolist()} for x in R}}
    return _result(cases, lim)


def _result(cases: dict, lim: dict) -> dict:
    worst = {q: max((c[q] for c in cases.values()), default=0.0) for q in lim}
    return {"cases": cases, "worst": worst, "tolerances": lim, "agrees": all(worst[q] <= lim[q] for q in lim)}


def compare_modal(own, dm: DiscreteModel, folder: Path, tol: dict | None = None) -> dict:
    lim = _limits(dm, tol, ("frequency", "mac"))
    m = check_run(dm, "modal", folder)
    f = read_table(folder, apdl.FILES["freq"], 1, m)[:, 0]
    shapes = np.stack([_table(folder, "u", k + 1, 3, len(dm.nodes)) for k in range(m)], axis=2)
    return _compare_modal(own, CcxModal(f, (2 * np.pi * f) ** 2, shapes, {}), lim, label="ansys")


def compare_heat(own, dm: DiscreteModel, folder: Path, tol: dict | None = None) -> dict:
    lim = _limits(dm, tol, ("T",))
    if check_run(dm, "heat", folder) != len(dm.case_names):
        raise ResultError("the Ansys results have another number of load cases")
    cases = {}
    for k, name in enumerate(dm.case_names):
        T, To = _table(folder, "t", k + 1, 1, len(dm.nodes))[:, 0], own.T.reshape(len(dm.nodes), -1)[:, k]
        d = np.abs(T - To)
        ref = np.concatenate([To, *(np.ravel(dm.arrays[a]) for a in ("film_T", "rad_T") if a in dm.arrays)])   # an even body: against its ambient
        cases[name] = {"T": float(d.max() / (np.ptp(ref) or 1.0)), "largest_difference_K": float(d.max()), "at_node": int(np.argmax(d)),
                       "min_T_C": {"feab": float(To.min()), "ansys": float(T.min())}, "max_T_C": {"feab": float(To.max()), "ansys": float(T.max())}}
    return _result(cases, lim)
