"""Reader of Nastran results (OP2) through pyNastran (BSD-3, an optional package: imported only here, when used).

What is read (`read_op2`), keyed by the GRID id of the file:
- displacements of every SOL 101 subcase (translations; the rotations of solid grids are zero) and the SPC forces
  (the force of the constraint on the structure = the FEAB reaction RF - F on the constrained DOFs);
- CTETRA stresses: Nastran writes per element the centroid ('CEN') and the 4 corner grids, NOT averaged between
  elements (NX: STRESS = element corner output, PSOLID ISOP default). The reader keeps the centroid per element and
  averages the corner values per grid over the elements that meet there, so they can be set against the FEAB nodal
  stresses (also averaged over the elements, but extrapolated from the Gauss points with the ccx rule) - a comparable,
  not an identical quantity;
- SOL 103: eigenvalues, frequencies (cycles) and eigenvectors (mass-normalized with EIGRL NORM = MASS);
- the geometry tables (GRID: id, CP, coordinates, CD) when the file has them (PARAM POST -1 writes them), so the
  grids can be matched to the FEAB nodes by id or by coordinates (`node_map`).

OP2 holds float32: about 7 significant digits of every value.
"""
from __future__ import annotations

import dataclasses as dc
from pathlib import Path

import numpy as np

from feab.modules import pip_install

OP2_TO_FEAB_S = [0, 1, 2, 3, 5, 4]           # pyNastran oxx oyy ozz txy tyz txz -> FEAB xx yy zz xy xz yz
INSTALL_HINT = ("the Nastran cross-check needs the optional package pyNastran (BSD-3); install it into the Python of "
                f"FEAB: {pip_install('pyNastran')}")


class Op2Error(RuntimeError):
    """The OP2 file cannot be read or does not hold what the comparison needs."""


class PyNastranMissing(Op2Error):
    pass


def pynastran():
    """The pyNastran package (imported lazily); PyNastranMissing with the install hint when it is not there."""
    try:
        import pyNastran
        from pyNastran.op2 import op2 as _op2   # noqa: F401  (checks the OP2 part too)
    except ImportError as e:
        raise PyNastranMissing(f"{INSTALL_HINT} ({e})") from None
    return pyNastran


@dc.dataclass
class Op2Data:
    path: str
    grid_ids: np.ndarray                     # (g,) sorted GRID ids of the results and the geometry
    xyz: np.ndarray | None                   # (g, 3) basic coordinates (NaN for a grid without geometry / CP != 0)
    cd: np.ndarray | None                    # (g,) displacement coordinate system of the grid (0 = basic, -1 unknown)
    subcases: list[int]                      # SOL 101 subcases in increasing order
    labels: list[str]
    U: np.ndarray | None                     # (g, 3, nc) translations; NaN where a subcase has no value
    spc: np.ndarray | None                   # (g, 3, nc) SPC forces; 0 where none
    stress_corner: np.ndarray | None         # (g, 6, nc) corner stresses averaged over the elements (FEAB order)
    stress_count: np.ndarray | None          # (g, nc) number of elements averaged at a grid
    stress_centroid: dict | None             # {"eids": (m,), "S": (m, 6, nc)}
    frequencies: np.ndarray | None           # (k,) Hz
    eigenvalues: np.ndarray | None           # (k,) (rad/s)^2
    shapes: np.ndarray | None                # (g, 3, k)
    info: dict = dc.field(default_factory=dict)
    spc_moment: np.ndarray | None = None     # (g, 3, nc) SPC moments (components 4-6); 0 where none
    mass_matrix: np.ndarray | None = None    # (6, 6) MO of the grid point weight generator (PARAM GRDPNT)
    grid_forces: list | None = None          # per static subcase {grid, eid, f (rows, 6)}: element forces (GPFORCE)
    response: dict | None = None             # SOL 108 / 111: {subcases, labels, frequencies (nf,), U (g, 3, nf, nc) complex}

    def index(self, ids) -> np.ndarray:
        """Positions of GRID ids in the arrays (-1 when absent)."""
        ids = np.asarray(ids, np.int64)
        if not len(self.grid_ids):
            return np.full(len(ids), -1, np.int64)
        pos = np.clip(np.searchsorted(self.grid_ids, ids), 0, len(self.grid_ids) - 1)
        return np.where(self.grid_ids[pos] == ids, pos, -1)


def _quiet_log():
    try:
        from cpylog import get_logger
        return get_logger(log=None, level="error")
    except Exception:                                   # noqa: BLE001  (an older pyNastran: its own default log)
        return None


def _load(path: Path, mode: str):
    """(OP2 model, geometry read?) - with the geometry tables when pyNastran can read them, else the results only."""
    pynastran()
    log = _quiet_log()
    try:
        from pyNastran.op2.op2_geom import read_op2_geom
        return read_op2_geom(str(path), mode=mode, xref=False, validate=False, debug=False, log=log,
                             build_dataframe=False), True
    except Exception as e_geom:                         # noqa: BLE001  (a geometry table pyNastran does not know)
        from pyNastran.op2.op2 import read_op2 as _read
        try:
            return _read(str(path), load_geometry=False, mode=mode, debug=False, log=log, build_dataframe=False), False
        except Exception as e:                          # noqa: BLE001
            raise Op2Error(f"pyNastran cannot read {path}: {e} (with the geometry: {e_geom})") from None


def _ctetra_stress(model) -> dict:
    res = getattr(model, "op2_results", None)
    st = getattr(getattr(res, "stress", None), "ctetra_stress", None) if res is not None else None
    if st is None:
        st = getattr(model, "ctetra_stress", None)
    return dict(st or {})


NOT_ELEMENTS = ("F-OF-SPC", "F-OF-MPC", "APP-LOAD", "*TOTALS*", "")


def _element_grid_forces(t) -> dict:
    """The element rows of a grid point force table as the INTERNAL forces of the elements at the grids (K_e u_e): {grid
    (rows,), eid (rows,), f (rows, 6), sign}. The sign of the element rows is read from the file itself: at the grids with
    an applied load or an SPC / MPC force X, the element rows E sum to -X (NX / MSC: every grid sums to *TOTALS* = 0, the
    rows are the forces of the elements ON the grid) or to +X (MYSTRAN 19.0 writes the internal forces); the internal
    force at a grid balances X. Without such a grid the NX convention is taken."""
    ne = np.asarray(t.node_element[0] if t.node_element.ndim == 3 else t.node_element, np.int64)
    names = np.char.strip(np.asarray(t.element_names[0] if t.element_names.ndim == 2 else t.element_names).astype(str))
    data = np.asarray(t.data[0], float)
    el = ~np.isin(names, NOT_ELEMENTS) & (ne[:, 1] > 0)
    ext = np.isin(names, ("F-OF-SPC", "F-OF-MPC", "APP-LOAD"))
    grids, inv = np.unique(ne[:, 0], return_inverse=True)
    E, X = np.zeros((len(grids), 6)), np.zeros((len(grids), 6))
    np.add.at(E, inv[el], data[el])
    np.add.at(X, inv[ext], data[ext])
    corr = float(np.sum(E * X))
    sign = 1.0 if corr > 0 else -1.0
    return {"grid": ne[el, 0], "eid": ne[el, 1], "f": sign * data[el], "sign": sign, "sign_from_data": corr != 0.0}


def read_op2(path: str | Path, mode: str = "nx") -> Op2Data:
    """Read displacements, SPC forces, CTETRA stresses, eigenvalues and eigenvectors (see the module text)."""
    path = Path(path)
    if not path.is_file():
        raise Op2Error(f"no OP2 file {path}")
    model, has_geom = _load(path, mode)
    disp = {k: v for k, v in dict(getattr(model, "displacements", {}) or {}).items()}
    spcf = dict(getattr(model, "spc_forces", {}) or {})
    eigv = dict(getattr(model, "eigenvectors", {}) or {})
    for k in [k for k, v in disp.items() if getattr(v, "analysis_code", 1) == 2]:
        eigv.setdefault(k, disp.pop(k))                 # real eigenvectors stored with the displacement table code
    freq = {k: disp.pop(k) for k in [k for k, v in disp.items() if getattr(v, "analysis_code", 1) == 5]}
    stress = _ctetra_stress(model)
    ids: set[int] = set()
    for tab in (*disp.values(), *spcf.values(), *eigv.values(), *freq.values()):
        ids.update(int(x) for x in tab.node_gridtype[:, 0])
    nodes = dict(getattr(model, "nodes", {}) or {}) if has_geom else {}
    ids.update(int(x) for x in nodes)
    for tab in stress.values():
        ids.update(int(x) for x in tab.element_node[:, 1] if x > 0)
    grid_ids = np.array(sorted(ids), np.int64)
    out = Op2Data(str(path), grid_ids, None, None, [], [], None, None, None, None, None, None, None, None,
                  {"mode": mode, "geometry": bool(nodes), "pynastran": pynastran().__version__,
                   "precision": "float32 (about 7 significant digits)"})
    g = len(grid_ids)
    if nodes:
        xyz = np.full((g, 3), np.nan)
        cd = np.full(g, -1, np.int64)
        local_cp = 0
        for nid, node in nodes.items():
            i = out.index([nid])[0]
            cp = int(getattr(node, "cp", 0) or 0)
            cd[i] = int(getattr(node, "cd", 0) or 0)
            if cp == 0:
                xyz[i] = np.asarray(node.xyz, float)
            else:
                local_cp += 1
        out.xyz, out.cd = xyz, cd
        if local_cp:
            out.info["grids_in_local_systems"] = local_cp
    # ------------------------------------------------------------------ static subcases
    static = sorted(k for k, v in disp.items() if not getattr(v, "is_sort2", False) and k not in eigv)
    if static:
        nc = len(static)
        U = np.full((g, 3, nc), np.nan)
        R = np.zeros((g, 3, nc))
        RM = np.zeros((g, 3, nc))
        for j, sc in enumerate(static):
            t = disp[sc]
            if t.data.shape[0] != 1:
                raise Op2Error(f"subcase {sc} holds {t.data.shape[0]} time steps: only static results (SOL 101) are compared")
            U[out.index(t.node_gridtype[:, 0]), :, j] = np.asarray(t.data[0, :, :3], float)
            if sc in spcf:
                s = spcf[sc]
                R[out.index(s.node_gridtype[:, 0]), :, j] = np.asarray(s.data[0, :, :3], float)
                if s.data.shape[2] >= 6:
                    RM[out.index(s.node_gridtype[:, 0]), :, j] = np.asarray(s.data[0, :, 3:6], float)
        out.subcases, out.U, out.spc, out.spc_moment = static, U, R, RM
        gpf = dict(getattr(model, "grid_point_forces", {}) or {})
        if all(sc in gpf for sc in static):
            out.grid_forces = [_element_grid_forces(gpf[sc]) for sc in static]
            out.info["grid_forces"] = {"element_rows": "internal forces of the elements at the grids",
                                       "sign_of_the_file": [g["sign"] for g in out.grid_forces],
                                       "sign_from_data": all(g["sign_from_data"] for g in out.grid_forces)}
        out.labels = [str(getattr(disp[sc], "label", "") or "").strip() for sc in static]
        out.info["spc_forces"] = all(sc in spcf for sc in static)
        if stress:
            S = np.zeros((g, 6, nc))
            cnt = np.zeros((g, nc))
            cen, cen_eids = [], None
            for j, sc in enumerate(static):
                t = stress.get(sc)
                if t is None:
                    continue
                en = np.asarray(t.element_node, np.int64)
                data = np.asarray(t.data[0], float)[:, OP2_TO_FEAB_S]
                corner = en[:, 1] > 0
                pos = out.index(en[corner, 1])
                np.add.at(S[:, :, j], pos, data[corner])
                np.add.at(cnt[:, j], pos, 1.0)
                if cen_eids is None or np.array_equal(cen_eids, en[~corner, 0]):
                    cen_eids = en[~corner, 0]
                    cen.append(data[~corner])
            ok = cnt > 0
            S = np.where(ok[:, None, :], S / np.where(ok, cnt, 1.0)[:, None, :], np.nan)
            out.stress_corner, out.stress_count = S, cnt
            if cen_eids is not None and len(cen) == nc:
                out.stress_centroid = {"eids": cen_eids, "S": np.stack(cen, axis=-1)}
            out.info["stress"] = ("CTETRA element stresses at the centroid and the 4 corner grids; the corner values are "
                                  "averaged per grid here (Nastran does not average between elements)")
    # ------------------------------------------------------------------ modes
    if eigv:
        sc = sorted(eigv)[0]
        t = eigv[sc]
        k = t.data.shape[0]
        shapes = np.zeros((g, 3, k))
        pos = out.index(t.node_gridtype[:, 0])
        shapes[pos] = np.moveaxis(np.asarray(t.data[:, :, :3], float), 0, -1)
        lam = np.asarray(getattr(t, "eigns", np.full(k, np.nan)), float)[:k]
        cyc = np.asarray(getattr(t, "mode_cycles", np.full(k, np.nan)), float)[:k]
        eigs = list(dict(getattr(model, "eigenvalues", {}) or {}).values())
        if eigs and len(eigs[0].eigenvalues) >= k:              # the LAMA table: the eigenvalue summary of the F06
            lam = np.asarray(eigs[0].eigenvalues[:k], float)
            cyc = np.asarray(eigs[0].cycles[:k], float)
        elif np.isfinite(lam).all():
            # without the LAMA table the header value is not trusted: pyNastran reads the radians of a MYSTRAN OP2 as
            # `mode_cycles` (19.0: 5272 for omega = 5272 rad/s, f = 839 Hz). lambda = omega^2 is unambiguous.
            f_lam = np.sqrt(np.abs(lam)) / (2 * np.pi)
            if np.isfinite(cyc).all() and not np.allclose(cyc, f_lam, rtol=1e-4):
                out.info["mode_cycles_ignored"] = "header frequencies differ from sqrt(eigenvalue)/2pi; the latter used"
            cyc = f_lam
        if np.isnan(cyc).any():
            cyc = np.sqrt(np.abs(lam)) / (2 * np.pi)
        out.frequencies, out.eigenvalues, out.shapes = cyc, lam, shapes
        out.info["modal_subcase"] = int(sc)
        out.info["normalization"] = "as written by Nastran (EIGRL NORM = MASS by default: phi^T M phi = 1)"
    gpw = list(dict(getattr(model, "grid_point_weight", {}) or {}).values())
    if gpw:
        w = gpw[0]
        out.mass_matrix = np.asarray(w.MO, float)
        out.info["grid_point_weight"] = {"reference_point": int(getattr(w, "reference_point", 0) or 0)}
    # ------------------------------------------------------------------ frequency response (complex, SORT1)
    if freq:
        subs = sorted(freq)
        fr = [np.asarray(getattr(freq[sc], "_times", []), float) for sc in subs]
        if any(len(x) != len(fr[0]) or not np.allclose(x, fr[0], rtol=1e-6) for x in fr):
            raise Op2Error("the frequency response subcases have different frequencies")
        Uc = np.full((g, 3, len(fr[0]), len(subs)), np.nan + 0j)
        for j, sc in enumerate(subs):
            t = freq[sc]
            Uc[out.index(t.node_gridtype[:, 0]), :, :, j] = np.moveaxis(np.asarray(t.data[:, :, :3], complex), 0, -1)
        out.response = {"subcases": subs, "labels": [str(getattr(freq[sc], "label", "") or "").strip() for sc in subs],
                        "frequencies": fr[0], "U": Uc}
    if out.U is None and out.shapes is None and out.response is None:
        raise Op2Error(f"{path} holds neither displacements (SOL 101), eigenvectors (SOL 103) nor a frequency response "
                       "(SOL 108 / 111)")
    return out


def node_map(op: Op2Data, nodes: np.ndarray, rel_tol: float = 1e-6) -> tuple[np.ndarray | None, str]:
    """Positions in the OP2 arrays of the FEAB nodes, and how they were found: 'ids' (GRID = FEAB node + 1, checked by
    the coordinates when the file has the geometry), 'coordinates' (every FEAB node has a grid within rel_tol x the model
    size: an exported model renumbered by the pre-processor), 'ids (no geometry in the OP2)', or None when the meshes
    differ (then only global quantities can be compared)."""
    n = len(nodes)
    size = float(np.linalg.norm(nodes.max(axis=0) - nodes.min(axis=0))) if n else 1.0
    tol = rel_tol * max(size, 1e-300)
    by_id = op.index(np.arange(1, n + 1))
    if op.xyz is None:
        return (by_id, "ids (no geometry in the OP2)") if (by_id >= 0).all() else (None, "no geometry and other grid ids")
    if (by_id >= 0).all():
        d = np.linalg.norm(op.xyz[by_id] - nodes, axis=1)
        if np.all(d <= tol):
            return by_id, "ids"
    ok = np.isfinite(op.xyz).all(axis=1)
    if ok.sum() >= n:
        from scipy.spatial import cKDTree
        cand = np.nonzero(ok)[0]
        dist, j = cKDTree(op.xyz[cand]).query(nodes)
        idx = cand[j]
        if np.all(dist <= tol) and len(np.unique(idx)) == n:
            return idx, "coordinates"
    return None, "the meshes differ (no grid within the tolerance for every FEAB node)"
