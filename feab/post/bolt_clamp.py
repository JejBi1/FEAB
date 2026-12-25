"""Clamp force of the clamped parts at the joint interface of every FE bolt (VDI 2230 F_K from the FE model).

The FE bolt (`feab_plugins/bolt.py`) is a beam between two rigid bearing faces; the clamped parts share the mesh at
their interface (bonded contact). The clamp force is the compressive normal force that the parts transmit through
the joint plane inside the cell of the bolt:

- joint plane = the interface between two consecutive clamped parts along the bolt axis (the same search as the bolt
  assessment: lines parallel to the axis at the mean radius of the head face, `bolt_assessment.clamped_parts`);
- bolt cell = the interface nodes of that part pair nearest to this bolt axis (among the bolts that cross the same
  part pair; a node at the same distance from k axes counts 1/k in each cell); a single bolt takes the whole interface
  of the pair;
- F_K = -e . sum s_i (K_u u)_i over the cell nodes i (s_i = the share of the node): the nodal forces of the elements of the head-side part ("upper")
  at the cell nodes are the force of the nut-side part on it; e = axis from the head to the nut, F_K > 0 = compression.
  The interface shear is F_Q,int = |the part of the same sum normal to e|;
- the head-side part is in equilibrium: N = F_A + F_K, so the axial working load through the plane is F_A = N - F_K
  (the case alone: F_A = dN - dF_K). Phi_FE = dN / F_A, VDI estimate F_K,VDI = F_V - (1 - Phi) F_A (VDI 2230 Part 1:
  residual clamp load F_KR = F_V - F_PA, F_PA = (1 - Phi) F_A).

F_K is linear in the displacements: F_K = w . u with w = K_u z, z = -e on the cell nodes (`Clamp.weights`). The response
and time-integration analyses add it as the component F_clamp of the bolt section forces (`Space.bolt_components`),
so it superposes like the other section forces. One plane per bolt there: the plane nearest to the head. The statics
report every plane.

Opening indicator (statics): sigma_nn = n . S n of the nodal stresses on the interface faces of the cell (n = outward
of the head-side part), integrated with the 6-point rule: the tensile force int max(sigma_nn, 0) dA and the area where
sigma_nn > 0. The bonded interface cannot open; where it carries tension the real joint opens.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from feab.analytic.bolt_vdi2230 import slip_clamp
from feab.kernel import integrate
from feab.kernel.elements import TRI_N6
from feab.kernel.recovery import recover

TYPES = {"static", "harmonic", "random_vibration", "response_spectrum", "transient", "explicit_dynamics"}
OPENING_FLOOR = 0.01             # tensile force below 1 % of the compressive force over the cell: rounding, no warning


def incident_elements(mesh, nodes: np.ndarray, part: int | None = None) -> np.ndarray:
    """Indices of the elements (of the part `part`; all when None) that have a node of `nodes`, in element order."""
    on = np.zeros(len(mesh.nodes), bool)
    on[nodes] = True
    hit = on[mesh.tets].any(axis=1)
    if part is not None:
        hit &= mesh.tet_part == part
    return np.nonzero(hit)[0]


def element_forces(nodes, tets, mat_of, Ctab, elems: np.ndarray, U: np.ndarray, alpha=None, dT=None) -> np.ndarray:
    """Internal nodal forces (3n, nc) of the elements `elems` alone for the nodal displacements U (3n, nc). The force at a
    node is the sum over its elements in element order, so with all the elements of a node it equals the one of the
    whole-mesh recovery (bit for bit). The recovery runs on the nodes of `elems` only (renumbered, the same order of the
    sums): its cost follows the elements, not the mesh."""
    U = np.asarray(U)
    F = np.zeros((3 * len(nodes), U.shape[1]))
    T = np.asarray(tets)[elems]
    if not len(T):
        return F
    used, inv = np.unique(T, return_inverse=True)
    dof = (3 * used[:, None] + np.arange(3)).ravel()
    F[dof] = recover(nodes[used], inv.reshape(T.shape), mat_of[elems], Ctab, np.ascontiguousarray(U[dof]), alpha,
                     None if dT is None else np.ascontiguousarray(np.asarray(dT)[used]))[1]
    return F


def required(meta: dict) -> dict:
    """Required clamp force of a bolt (beam meta): F_K,req = max(clamp_min, F_Q / (mu_T q_F)) (VDI 2230 Part 1:
    F_KQ = F_Q / (q_F mu_T))."""
    cmin = float(meta.get("clamp_min") or 0.0)
    fq, mu, q = meta.get("slip_F_Q"), meta.get("mu_T"), float(meta.get("q_F") or 1.0)
    slip = slip_clamp(float(fq), q, float(mu)) if fq and mu else 0.0
    k_peak, k_random = meta.get("k_peak"), meta.get("k_random")            # 0 is a value: the static clamp force alone
    return {"F_K_req": max(cmin, slip), "clamp_min": cmin, "F_K_slip": slip,
            "k_peak": 1.0 if k_peak is None else float(k_peak), "k_random": 3.0 if k_random is None else float(k_random)}


# ------------------------------------------------------------------------------------------------ discretization
def regions(ctx, analysis, beams: list[dict]) -> tuple[dict, dict]:
    """Interface regions of the bolts of an analysis -> (arrays (prefix clamp_), info)."""
    from feab.post.bolt_assessment import (BoltAssessmentError, _Locator, bearing_face, bolt_axis, bolt_features,
                                           cell_share, clamped_parts, joint_planes, match_beams, plane_cells,
                                           rivals_of)
    mesh = ctx.mesh
    nodes = mesh.nodes
    loc = None
    geo, warn = [], []
    for i, f, m in match_beams(bolt_features(analysis), beams):
        name = str(m.get("name") or f"Bolt {i + 1}")
        if "head_point" not in m:
            continue
        pa, _, e, L = bolt_axis(m)
        try:
            loc = loc or _Locator(mesh)
            hf = bearing_face(nodes, ctx.faces(f.head), pa, e, f.d)
            segs = clamped_parts(mesh, pa, e, L, hf["r_probe_mm"], loc, name)["segments"]
        except (BoltAssessmentError, Exception) as ex:          # any geometry failure: no clamp force
            warn.append(f"{name}: no joint plane for the clamp force ({ex})")
            continue
        planes = joint_planes(segs)
        if not planes:
            warn.append(f"{name}: no interface between two clamped parts along the axis: no clamp force")
            continue
        geo.append({"i": i, "name": name, "pa": pa, "e": e, "planes": planes})
    arrays: dict[str, list] = {k: [] for k in ("meta", "dir", "nodes", "nw", "elems", "tris")}
    ptr = {k: [0] for k in ("nodes", "elems", "tris")}
    out = []
    plane_cells(mesh, geo)
    for g in geo:
        for j, pl in enumerate(sorted(g["planes"], key=lambda q: q["s_mm"])):
            a, b = pl["upper"], pl["lower"]
            idx, wn = pl["nodes"], pl["share"]
            up = incident_elements(mesh, idx, a)
            tris = mesh.interface_faces(a, b)                                # outward of the upper part = towards the lower
            if len(tris):
                rivals = rivals_of(geo, tuple(sorted((a, b))))
                tris = tris[cell_share(nodes[tris[:, :3]].mean(axis=1), rivals)[pl["me"]] >= 0.5]
            area = integrate.face_area(nodes, tris) if len(tris) else 0.0
            arrays["meta"].append([g["i"], a, b, 1 if j == 0 else 0])
            arrays["dir"].append(g["e"])
            arrays["nw"].append(np.asarray(wn, float))
            for k, v in (("nodes", idx), ("elems", up), ("tris", tris)):
                arrays[k].append(np.asarray(v, np.int64))
                ptr[k].append(ptr[k][-1] + len(v))
            out.append({"bolt": g["name"], "upper": mesh.part_names[a], "lower": mesh.part_names[b], "s_mm": float(pl["s_mm"]),
                        "nodes": int(len(idx)), "faces": int(len(tris)), "area_mm2": float(area), "dynamic": j == 0})
            if not len(idx):
                warn.append(f"{g['name']}: the interface {mesh.part_names[a]} / {mesh.part_names[b]} has no node in the "
                            "cell of the bolt")
    if not out:
        return {}, {"interfaces": [], "warnings": warn}
    arr = {"clamp_meta": np.array(arrays["meta"], np.int64), "clamp_dir": np.array(arrays["dir"], float),
           "clamp_nodes": np.concatenate(arrays["nodes"]), "clamp_nw": np.concatenate(arrays["nw"]),
           "clamp_elems": np.concatenate(arrays["elems"]),
           "clamp_tris": np.concatenate(arrays["tris"]).reshape(-1, 6)}
    for k in ("nodes", "elems", "tris"):
        arr[f"clamp_{k}_ptr"] = np.array(ptr[k], np.int64)
    return arr, {"interfaces": out, "warnings": warn,
                 "region": "joint plane between consecutive clamped parts; bolt cell = interface nodes nearest to the bolt axis"}


# ------------------------------------------------------------------------------------------------ evaluation
class Clamp:
    """The interface regions of a discrete model (`regions`) and the clamp quantities of displacement fields."""

    def __init__(self, dm):
        a = dm.arrays
        self.dm = dm
        self.meta = np.asarray(a["clamp_meta"], np.int64).reshape(-1, 4)
        self.dir = np.asarray(a["clamp_dir"], float).reshape(-1, 3)
        self._part = {k: (np.asarray(a[f"clamp_{k}"], np.int64), np.asarray(a[f"clamp_{k}_ptr"], np.int64))
                      for k in ("nodes", "elems", "tris")}
        self.tris_all = self._part["tris"][0].reshape(-1, 6)
        self.nw = np.asarray(a["clamp_nw"], float)
        self.info = dm.info.get("constraints", {}).get("clamp", {}).get("interfaces", [])

    @classmethod
    def of(cls, dm) -> "Clamp | None":
        return cls(dm) if "clamp_meta" in dm.arrays else None

    def __len__(self) -> int:
        return len(self.meta)

    def get(self, what: str, j: int) -> np.ndarray:
        v, p = self._part[what]
        if what == "tris":
            return self.tris_all[p[j]:p[j + 1]]
        return v[p[j]:p[j + 1]]

    def share(self, j: int) -> np.ndarray:
        """Share of every cell node of interface j (1; 1/k on a boundary between k cells)."""
        p = self._part["nodes"][1]
        return self.nw[p[j]:p[j + 1]]

    def _z(self, j: int) -> np.ndarray:
        z = np.zeros((len(self.dm.nodes), 3))
        z[self.get("nodes", j)] = -self.dir[j][None, :] * self.share(j)[:, None]
        return z.ravel()

    def resultant(self, j: int, U: np.ndarray, dT: np.ndarray | None = None) -> np.ndarray:
        """(3, nc) force of the lower part on the upper part through the cell of interface j for the mesh fields U (3n, nc)."""
        dm, el = self.dm, self.get("elems", j)
        alpha = dm.arrays.get("alpha") if dT is not None else None
        F = element_forces(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, el, U, alpha, dT)
        n = len(dm.nodes)
        return np.einsum("i,ijc->jc", self.share(j), F.reshape(n, 3, -1)[self.get("nodes", j)])

    def weights(self, n_bolts: int) -> sp.csr_matrix:
        """(b, 3n) sparse: F_K of bolt b = row b . u (the dynamic plane of every bolt; a bolt without a plane: zero row)."""
        dm = self.dm
        rows, cols, vals = [], [], []
        for j, (b, _, _, dyn) in enumerate(self.meta):
            if not dyn:
                continue
            el = self.get("elems", j)
            w = element_forces(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, el, self._z(j)[:, None])[:, 0]
            nz = np.nonzero(w)[0]
            rows.append(np.full(len(nz), b))
            cols.append(nz)
            vals.append(w[nz])
        if not rows:
            return sp.csr_matrix((n_bolts, 3 * len(dm.nodes)))
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                             shape=(n_bolts, 3 * len(dm.nodes)))

    def opening(self, j: int, St: np.ndarray) -> dict:
        """Normal stress of the nodal stresses on the interface faces of the cell j (n outward of the upper part); St (k, 6, 6)
        = S[tris] of the nodal stresses S (n, 6) at the nodes of those faces."""
        tris = self.get("tris", j)
        if not len(tris):
            return {"area_mm2": 0.0, "tension_area_mm2": 0.0, "F_tension": 0.0, "F_compression": 0.0, "sigma_nn_max": None}
        x, a = integrate.face_geometry(self.dm.nodes, tris)
        w = np.linalg.norm(a, axis=2)                                   # (k, q)
        nrm = a / np.maximum(w, 1e-300)[:, :, None]
        s = np.einsum("qi,kir->kqr", TRI_N6, St)                          # Voigt xx yy zz xy xz yz at the points
        T = np.stack([np.stack([s[..., 0], s[..., 3], s[..., 4]], -1), np.stack([s[..., 3], s[..., 1], s[..., 5]], -1),
                      np.stack([s[..., 4], s[..., 5], s[..., 2]], -1)], -2)
        snn = np.einsum("kqi,kqij,kqj->kq", nrm, T, nrm)
        return {"area_mm2": float(w.sum()), "tension_area_mm2": float(w[snn > 0].sum()),
                "F_tension": float((np.maximum(snn, 0) * w).sum()), "F_compression": float((np.maximum(-snn, 0) * w).sum()),
                "sigma_nn_max": float(snn.max())}


def static_report(dm, names: list[str], U: np.ndarray, S: np.ndarray, dT, forces: dict, bnames: list[str],
                  pcase: str | None, F_V: np.ndarray) -> tuple[dict, dict, list[str]]:
    """Clamp quantities of a static analysis with FE bolts.

    U (3n, nc), S (n, 6, nc) of the cases `names` (the last one is the preload case `pcase` when there is preload);
    forces = info["bolts"]["forces"] (F_axial of every case alone). Returns ({bolt: {case: F_clamp of the case alone}},
    {bolt: report}, warnings). A state = preload case + load case (the preload case alone for itself)."""
    cl = Clamp(dm)
    beams = dm.info.get("constraints", {}).get("beams", [])
    kp = names.index(pcase) if pcase in names else None
    per_case: dict = {}
    rep: dict = {}
    warn: list[str] = []
    for j in range(len(cl)):
        b, a_, b_, dyn = (int(v) for v in cl.meta[j])
        nm = bnames[b]
        e = cl.dir[j]
        info = cl.info[j] if j < len(cl.info) else {}
        R = cl.resultant(j, U, dT)                                           # (3, nc)
        FK = -(e @ R)
        if dyn:
            per_case[nm] = {c: float(FK[k]) for k, c in enumerate(names)}
        req = required(beams[b] if b < len(beams) else {})
        FV = float(F_V[b]) if kp is not None else 0.0
        cases = {}
        mphi = (beams[b] if b < len(beams) else {}).get("clamp_phi")
        St = S[cl.get("tris", j)]                                            # (k, 6, 6, nc): the stresses of the faces only
        for k, c in enumerate(names):
            pre = kp is not None and k != kp
            state = float(FK[k] + (FK[kp] if pre else 0.0))
            Rs = R[:, k] + (R[:, kp] if pre else 0.0)
            Sk = St[..., k] + (St[..., kp] if pre else 0.0)
            dN = float(forces[nm][c]["F_axial"]) - (FV if k == kp else 0.0)
            dK = float(FK[k]) - (FV if k == kp else 0.0)
            FA = dN - dK                                                     # head-side part: dN = F_A + dF_K
            scale = max(FV, abs(dN), abs(float(FK[k])), 1.0)
            phi = dN / FA if abs(FA) > 1e-9 * scale else None
            op = cl.opening(j, Sk)
            row = {"F_K": state, "F_K_case": float(FK[k]), "F_Q_interface": float(np.linalg.norm(Rs + e * state)),
                   "F_axial_state": float(forces[nm][c]["F_axial"]) + (float(forces[nm][pcase]["F_axial"]) if pre else 0.0),
                   "F_A": float(FA), "Phi_FE": phi, "opening": op, "F_K_req": req["F_K_req"],
                   "margin": float(state - req["F_K_req"])}
            if phi is not None and kp is not None:
                row["F_K_VDI"] = float(FV - (1 - phi) * FA)                  # VDI 2230 F_KR = F_V - F_PA with Phi_FE
                row["F_K_FE_minus_VDI"] = float(state - row["F_K_VDI"])
            if mphi is not None and kp is not None:
                row["F_K_VDI_input_Phi"] = float(FV - (1 - float(mphi)) * FA)
                row["F_K_FE_minus_VDI_input_Phi"] = float(state - row["F_K_VDI_input_Phi"])
            cases[c] = row
            where = f"{nm}, {info.get('upper', a_)} / {info.get('lower', b_)}, state {c!r}"
            if state < 0:
                warn.append(f"{where}: clamp force F_K = {state:.4g} N < 0: the joint separates (the bonded FE interface "
                            "holds it closed; the linear results are not valid there)")
            elif req["F_K_req"] > 0 and state < req["F_K_req"]:
                warn.append(f"{where}: clamp force F_K = {state:.4g} N < required F_K,req = {req['F_K_req']:.4g} N"
                            + (" (slip F_Q / (mu_T q_F))" if req["F_K_slip"] >= req["clamp_min"] else ""))
            if op["F_tension"] > OPENING_FLOOR * max(op["F_compression"], 1e-300) and op["tension_area_mm2"] > 0:
                frac = op["tension_area_mm2"] / max(op["area_mm2"], 1e-300)
                cone = (" (in the preload state usually outside the pressure cone; the bonded parts are then stiffer "
                        "than the real joint)") if k == kp else ""
                warn.append(f"{where}: the bonded interface carries tension over {100 * frac:.3g} % of the cell area "
                            f"(int sigma_nn+ dA = {op['F_tension']:.4g} N): the real joint opens there (gaping); bonded "
                            f"contact cannot open{cone}")
        pre_FA = float(forces[nm][pcase]["F_axial"] - FK[kp]) if kp is not None else None
        rep.setdefault(nm, {"F_K_req": req, "planes": []})["planes"].append(
            {**{k: info.get(k) for k in ("upper", "lower", "s_mm", "nodes", "faces", "area_mm2")}, "dynamic": bool(dyn),
             "preload_F_K": None if kp is None else float(FK[kp]), "preload_F_A": pre_FA, "cases": cases})
    return per_case, rep, warn
