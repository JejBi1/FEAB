"""Bolted-joint assessment (VDI 2230 Part 1, optional EN 1993-1-8) from the bolt forces of an FE static analysis.

The FE bolt (`feab_plugins/bolt.py`) gives per load case the force increment of the bolt F_SA = F_axial (the case alone,
without the preload). The VDI calculator `bolt_joint` needs the axial working load F_A of the joint, the transverse load
F_Q and the bending moment M_b. Mapping (ported from FEA Studio `fea_core/joints/evaluate.step_forces` and
`assess.bolt_case_forces`):

- joint plane = the interface between two consecutive clamped parts along the bolt axis (found in the mesh);
- force through the plane on the head-side part = F_bolt + F_int: F_bolt = sum (F_int,all - F_ext) over the nodes of the
  head bearing face (the force of the bolt on the head face), F_int = the nodal forces of the elements of the head-side
  part at the interface nodes of the bolt cell (interface nodes nearest to this bolt axis; a node at the same distance
  from k axes counts 1/k, as the clamp force of `bolt_clamp`);
- F_A = (F_bolt + F_int) . e, F_SA = F_bolt . e (= F_axial of the FE), F_PA = F_int . e = F_A - F_SA; e = axis from the
  head to the nut; F_Q = |part of F_bolt + F_int normal to e| (largest over the planes); M_b = M_bending of the FE beam;
- the calculator gets F_A and the load introduction factor n_FE = Phi_FE / Phi_K with Phi_FE = F_SA / F_A, so its
  F_SA = n_FE Phi_K F_A and F_PA are the FE values exactly; n_FE outside 0 ... 1 is used as it is (warning);
- given n, `load_introduction_table` or `load_introduction` 'classic': the calculator uses its own Phi_n (VDI split) and
  the FE values are reported beside it.

When the FE does not give F_A (no interface found, or F_A = 0 while the bolt force changes), the rows that depend on
F_S alone are added with the FE value (working stress, fatigue amplitude of on / off cycles) and the rows that need F_PA
without it are marked informative.

Preload meaning (`preload_meaning`): the FE bolt carries F_V in the preload case. Default "after_settlement": F_V is the
smallest preload after the embedding loss, F_V = F_V,min = F_M,min - F_Z, so F_M,min = F_V + F_Z and F_M,max =
alpha_A F_M,min (VDI 2230 chain R1 / R2). "assembly_max": F_M,max = F_V, F_M,min = F_V / alpha_A. "assembly_mean": F_V =
(F_M,max + F_M,min) / 2, F_M,max = 2 alpha_A F_V / (1 + alpha_A). Overrides `preload` / `preload_value` replace this.

Fatigue from pairs of cases (`pairs` = [(case_a, case_b, cycles)], case_b "" = zero): the bolt force range is
F_SA(a) - F_SA(b), sigma_a = |range| / (2 A_s) + the bending amplitude of the moment range (the vectors at both ends of
the bolt), Miner sum on the VDI 2230 S-N curve of the bolt (sigma_ASV at N_D = 2e6,
k = 3 above, k2 = 5 below, `bolt_vdi2230.fatigue_damage`) with the stress amplitude multiplied by S_D. For a thread rolled
after heat treatment (`rolled`) sigma_ASV is replaced by sigma_AS = (2 - sigma_Sm / Rp0.2) sigma_ASV of the mean bolt force
of each pair / case (`bolt_vdi2230.fatigue_limit_AS`). Without pairs the fatigue row of every case is the range
case - zero (the default), its bending moment included; the moment of the preload case does not alternate.
"""
from __future__ import annotations

import dataclasses as dc
import math

import numpy as np

from feab.analytic import fasteners as fs
from feab.analytic.bolt_vdi2230 import (N_D, bending_amplitude, embedding, fatigue_damage, fatigue_limit, fatigue_limit_AS,
                                        joint_basics, reduced_stress, slip_clamp)
from feab.analytic.checks import Row, check_item
from feab.analytic.joint_calculators import BoltJointCalc
from feab.analytic.registry import jsonable
from feab.discrete import Context
from feab.kernel import integrate
from feab.kernel.constraints import axes
from feab.kernel.recovery import recover
from feab.mesh.transfer import Locator
from feab.model.schema import SchemaError, load
from feab.post.bolt_clamp import element_forces, incident_elements

FE_KEYS = ("F_A", "F_Q", "M_b")                   # come from the FE results, not from the overrides
N_KEYS = ("n", "load_introduction_table", "load_introduction")
SMALL = 1e-6                                       # |F_A| <= SMALL * scale = no axial working load
SIGNIFICANT = 1e-4                                 # |F_SA| > SIGNIFICANT * scale with F_A = 0: the FE rows count
ACROSS = 0.01                                      # F_Q above ACROSS * the largest bolt force: the embedding with shear
PROBES = 4                                         # lines parallel to the axis that find the clamped layers
SAMPLES = 200                                      # samples per line before the boundaries are bisected
HOLE_RATIO = 0.4                                   # a face is an annulus when no node is nearer to the axis than 0.4 d
METHOD = ("FE bolt forces -> VDI 2230 Part 1:2015 calculator (FEA Studio mapping: force through the joint plane = bolt "
          "force on the head face + nodal forces of the head-side part at the interface)")
PRELOAD_MEANINGS = {
    "after_settlement": "F_V of the FE bolt = preload after settlement: F_M,min = F_V + F_Z, F_M,max = alpha_A F_M,min "
                        "(VDI 2230 R1 / R2)",
    "assembly_max": "F_V of the FE bolt = F_M,max, F_M,min = F_M,max / alpha_A",
    "assembly_mean": "F_V of the FE bolt = mean assembly preload (F_M,max + F_M,min) / 2: F_M,max = 2 alpha_A F_V / "
                     "(1 + alpha_A)"}


def assembly_preload(meaning: str, F_V: float, F_Z: float, alpha_A: float) -> tuple[float, float]:
    """(F_M,max, F_M,min) of the assembly from the FE preload F_V; see PRELOAD_MEANINGS."""
    if meaning == "after_settlement":
        F_min = F_V + F_Z
        return alpha_A * F_min, F_min
    if meaning == "assembly_max":
        return F_V, F_V / alpha_A
    if meaning == "assembly_mean":
        F_max = 2 * alpha_A * F_V / (1 + alpha_A)
        return F_max, F_max / alpha_A
    raise BoltAssessmentError(f"preload_meaning {meaning!r} is not one of {', '.join(PRELOAD_MEANINGS)}")


def check_pairs(pairs, cases: list[str], what: str) -> list[tuple[str, str, float]]:
    """[(case_a, case_b, cycles)] with known cases (case_b '' = zero) and positive cycles."""
    out = []
    for i, p in enumerate(pairs or []):
        if not isinstance(p, (list, tuple)) or len(p) != 3:
            raise ValueError(f"{what}[{i}]: a pair is [case_a, case_b, cycles], got {p!r}")
        a, b, n = p
        b = b or ""
        for c in (a, b):
            if c and c not in cases:
                raise ValueError(f"{what}[{i}]: case {c!r} is unknown or not assessed (assessed cases: {', '.join(cases)})")
        if not a:
            raise ValueError(f"{what}[{i}]: case_a is required")
        if isinstance(n, bool) or not isinstance(n, (int, float)) or not n > 0:
            raise ValueError(f"{what}[{i}]: the cycles must be a positive number, got {n!r}")
        out.append((str(a), str(b), float(n)))
    return out


def moment_range(Ma, Mb) -> float:
    """Largest range of the bending moment of the two bolt ends between two cases: the moments (4,) = (M_y, M_z) of both
    ends; a number instead (results without the ends) = |M| of unknown direction: the sum, the largest possible range."""
    if np.ndim(Ma) or np.ndim(Mb):
        a, b = (np.broadcast_to(np.asarray(M, float), 4).reshape(2, 2) for M in (Ma, Mb))
        return float(np.linalg.norm(a - b, axis=1).max())
    return abs(Ma) + abs(Mb)


def pair_fatigue(pairs, F_SA: dict[str, float], A_s: float, d: float, S_D: float, counts: bool, rolled: str = "before",
                 F_Vmax: float = 0.0, Rp02: float = math.inf, M_b: dict | None = None) -> dict:
    """Miner sum of the bolt over the case pairs; sigma_a = |F_SA(a) - F_SA(b)| / (2 A_s) + the bending amplitude of the
    moment range (`M_b` = case -> the moments, `moment_range`). A thread rolled after heat
    treatment has sigma_AS of the mean bolt force F_Vmax + (F_SA(a) + F_SA(b)) / 2 of each pair."""
    rows, D = [], 0.0
    for a, b, n in pairs:
        Fa, Fb = F_SA[a], (F_SA[b] if b else 0.0)
        dF = Fa - Fb
        dM = moment_range(M_b[a], M_b[b] if b else 0.0) if M_b else 0.0
        sab = bending_amplitude(dM, A_s)
        sa = abs(dF) / (2 * A_s) + sab
        s = S_D * sa
        sAS = fatigue_limit_AS(d, rolled, F_Vmax + (Fa + Fb) / 2, A_s, Rp02)
        Di = fatigue_damage([s], [n], d, sASV=sAS)
        N = n / Di if Di > 0 else math.inf
        rows.append({"case_a": a, "case_b": b or None, "cycles": n, "delta_F_SA": dF, "delta_M_b": dM, "sigma_a": sa, "sigma_ab": sab,
                     "S_D_sigma_a": s, "sigma_AS": sAS, "N": N, "damage": Di})
        D += Di
    lim = f"sigma_ASV = {fatigue_limit(d):.4g} MPa"
    if rolled != "before":
        sAS = [r["sigma_AS"] for r in rows]
        lim = f"sigma_AS = {min(sAS):.4g} .. {max(sAS):.4g} MPa (thread rolled after heat treatment)"
    row = Row("fatigue_pairs", f"Miner sum of S_D sigma_a over the case pairs <= 1 (VDI 2230 S-N: {lim} "
              f"at N_D = {N_D:g}, k = 3 / k2 = 5, S_D = {S_D:g})", D, 1.0, "-", counts=counts,
              note="" if counts else "sigma_AS is for steel bolts of ISO 898-1")
    return {"pairs": rows, "D": D, "check": row.to_dict(), "utilization": row.utilization if counts else 0.0}


class BoltAssessmentError(ValueError):
    pass


def select_cases(names: list[str], cases, error: type) -> tuple[list[str], list[int]]:
    """The assessed cases (None or empty = all) and their indices; an unknown case raises `error`."""
    sel = names if not cases else list(cases)
    unknown = [c for c in sel if c not in names]
    if unknown:
        raise error(f"unknown case(s) {', '.join(unknown)} (cases: {', '.join(names)})")
    return sel, [names.index(c) for c in sel]


class CaseState:
    """Displacements U (3n, nc), alpha, temperature changes dT (None without them) and external forces Fext (3n, nc) of
    the cases kc of a static result (temperature-dependent materials: with the E(T), nu(T), alpha(T) of the solution);
    `part(p)` = (nodal stresses, nodal forces) of the elements of part p alone, once;
    `forces_at(nodes, p)` = the nodal forces at some nodes only (the assessments read them at the interface nodes)."""

    def __init__(self, mesh, dm, results, kc: list[int], error: type = BoltAssessmentError):
        n, names = len(mesh.nodes), list(results.case_names)
        self.mesh, self.dm = mesh, dm
        self.U = np.ascontiguousarray(results.U[:, :, kc].reshape(3 * n, len(kc)))
        self.alpha = dm.arrays.get("alpha")
        self.dT = (np.ascontiguousarray(results.dT[:, kc]) if getattr(results, "dT", None) is not None
                   and self.alpha is not None else None)
        self.mat_of, self.Ctab = dm.mat_of, dm.Ctab
        if (results.info or {}).get("temperature_dependent"):    # E(T), nu(T), alpha(T) of the solution: one field (the
            from feab.kernel.temperature import result_elasticity  # static refuses more with connections)
            dT = getattr(results, "dT", None)
            if dT is not None and any(not np.array_equal(dT[:, k], dT[:, kc[0]]) for k in kc):
                raise error("the assessed cases have different temperature fields with temperature-dependent materials: "
                                 "assess one temperature field at a time")
            self.mat_of, self.Ctab, al = result_elasticity(results.info, None if dT is None else dT[:, kc[0]], mesh.tets,
                                                           dm.Ctab, dm.mat_of, self.alpha)
            self.alpha = al if self.alpha is not None else None
        self.Fext = np.zeros((3 * n, len(kc)))
        for i, k in enumerate(kc):
            if k < dm.F.shape[1] and dm.case_names[k] == names[k]:
                self.Fext[:, i] = dm.F[:3 * n, k]
        self._parts: dict[int, tuple] = {}

    def recover(self, sel=slice(None)) -> tuple[np.ndarray, np.ndarray]:
        m = self.mesh
        return recover(m.nodes, m.tets[sel], self.mat_of[sel], self.Ctab, self.U, self.alpha, self.dT)

    def part(self, p: int) -> tuple[np.ndarray, np.ndarray]:
        if p not in self._parts:
            self._parts[p] = self.recover(self.mesh.tet_part == p)
        return self._parts[p]

    def forces_at(self, nodes: np.ndarray, part: int | None = None) -> np.ndarray:
        """(len(nodes), 3, nc) internal nodal forces (of the elements of `part`, all when None) at `nodes`: only the
        elements that touch these nodes are recovered, the values are those of `recover` / `part` bit for bit."""
        m = self.mesh
        el = incident_elements(m, nodes, part)
        F = element_forces(m.nodes, m.tets, self.mat_of, self.Ctab, el, self.U, self.alpha, self.dT)
        return F.reshape(len(m.nodes), 3, -1)[nodes]


def worst_case(per_case: dict) -> tuple:
    """(case, utilization) of the largest utilization; (None, 0) without cases."""
    w = max(per_case.items(), key=lambda kv: kv[1]["utilization"], default=(None, {"utilization": 0.0}))
    return w[0], w[1]["utilization"]


# ------------------------------------------------------------------------------------------------ geometry
def _axes(e: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Two unit axes normal to the bolt axis e (the y, z of `constraints.axes`)."""
    _, t, s = axes(e)
    return t, s


def _perp(v: np.ndarray, e: np.ndarray) -> np.ndarray:
    return v - np.outer(v @ e, e) if v.ndim == 2 else v - (v @ e) * e


def bearing_face(nodes: np.ndarray, tris: np.ndarray, p: np.ndarray, e: np.ndarray, d: float) -> dict:
    """Area, radii and, for an annulus around the axis, d_W and d_h of a bearing face."""
    _, a = integrate.face_geometry(nodes, tris)
    area = float(np.linalg.norm(a, axis=2).sum())
    r = np.linalg.norm(_perp(nodes[np.unique(tris)] - p, e), axis=1)
    out = {"area_mm2": area, "r_min_mm": float(r.min()), "r_max_mm": float(r.max()),
           "d_equivalent_mm": math.sqrt(4 * area / math.pi), "r_probe_mm": float(r.mean())}
    if r.min() > HOLE_RATIO * d:
        d_h = 2 * float(r.min())
        out.update(annulus=True, d_h=d_h, d_W=math.sqrt(4 * area / math.pi + d_h * d_h),
                   r_probe_mm=0.5 * (float(r.min()) + math.sqrt(area / math.pi + r.min() ** 2)))
    else:
        out["annulus"] = False
    return out


class _Locator:
    """Part of the element that contains a point (-1 = outside the mesh): the `feab.mesh.transfer` search of all elements."""

    def __init__(self, mesh):
        self.mesh = mesh
        self.loc = mesh.locator() if hasattr(mesh, "locator") else Locator(mesh.nodes, mesh.tets)   # a Mesh keeps its own

    def parts(self, P: np.ndarray) -> np.ndarray:
        tr = self.loc.locate(P, project=False)
        return np.where(tr.inside, self.mesh.tet_part[tr.elem], -1)


def _segments(loc: _Locator, starts: np.ndarray, e: np.ndarray, L: float) -> list[list[tuple[int, float, float]]]:
    """Per line start + s e (starts (q, 3)), 0 <= s <= L: [(part, s0, s1)]; boundaries bisected to 1e-9 L, all at once."""
    s = (np.arange(SAMPLES) + 0.5) / SAMPLES * L
    p = loc.parts((starts[:, None, :] + s[None, :, None] * e).reshape(-1, 3)).reshape(len(starts), SAMPLES)
    li, i = np.nonzero(p[:, :-1] != p[:, 1:])                                   # the sample intervals that change the part
    lo, hi = s[i].copy(), s[i + 1].copy()
    for _ in range(40):
        m = 0.5 * (lo + hi)
        same = loc.parts(starts[li] + m[:, None] * e) == p[li, i]
        lo, hi = np.where(same, m, lo), np.where(same, hi, m)
    cut = 0.5 * (lo + hi)
    out = []
    for q in range(len(starts)):
        segs, s0 = [], 0.0
        for j in np.nonzero(li == q)[0]:
            segs.append((int(p[q, i[j]]), s0, float(cut[j])))
            s0 = float(cut[j])
        segs.append((int(p[q, -1]), s0, L))
        out.append(segs)
    return out


def clamped_parts(mesh, pa: np.ndarray, e: np.ndarray, L: float, r_probe: float, loc: _Locator, name: str) -> dict:
    """Parts crossed by PROBES lines parallel to the axis at r_probe: the same sequence on all lines, mean thicknesses."""
    t1, t2 = _axes(e)
    ang = 2 * math.pi * np.arange(PROBES) / PROBES
    seqs = _segments(loc, np.array([pa + r_probe * (math.cos(a) * t1 + math.sin(a) * t2) for a in ang]), e, L)
    order = [[p for p, _, _ in s] for s in seqs]
    if any(o != order[0] for o in order[1:]):
        names = [[mesh.part_names[p] if p >= 0 else "(void)" for p in o] for o in order]
        raise BoltAssessmentError(f"{name}: the lines parallel to the bolt axis cross different parts {names}; give the "
                                  "clamped layers as the override layers=[{t, E}, ...]")
    segs = []
    for i, part in enumerate(order[0]):
        lengths = [s[i][2] - s[i][1] for s in seqs]
        segs.append({"part": mesh.part_names[part] if part >= 0 else None, "index": part,
                     "s0": float(np.mean([s[i][1] for s in seqs])), "t": float(np.mean(lengths)),
                     "t_spread": float(max(lengths) - min(lengths))})
    if all(s["index"] < 0 for s in segs):
        raise BoltAssessmentError(f"{name}: no clamped part along the bolt axis; give the layers as the override "
                                  "layers=[{t, E}, ...]")
    return {"segments": segs, "r_probe_mm": r_probe}


def interface_nodes(mesh, a: int, b: int) -> np.ndarray:
    """Sorted nodes that belong to elements of both parts a and b."""
    on = np.zeros((2, len(mesh.nodes)), bool)
    on[0, mesh.tets[mesh.tet_part == a]] = True
    on[1, mesh.tets[mesh.tet_part == b]] = True
    return np.nonzero(on[0] & on[1])[0]


def bolt_axis(m: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """(head point, nut point, unit axis from the head to the nut, grip length) of a bolt beam meta."""
    pa, pb = np.asarray(m["head_point"], float), np.asarray(m["nut_point"], float)
    L = float(np.linalg.norm(pb - pa))
    return pa, pb, (pb - pa) / L, L


def joint_planes(segs: list[dict]) -> list[dict]:
    """The interfaces between consecutive clamped parts of the segments along the axis (`clamped_parts`)."""
    return [{"upper": s0["index"], "lower": s1["index"], "s_mm": s1["s0"]}
            for s0, s1 in zip(segs[:-1], segs[1:]) if s0["index"] >= 0 and s1["index"] >= 0]


def rivals_of(geo: list[dict], key: tuple) -> list[dict]:
    """The bolts (dicts with 'planes') that have a joint plane between the part pair `key` (sorted indices)."""
    return [h for h in geo if any(tuple(sorted((q["upper"], q["lower"]))) == key for q in h["planes"])]


def cell_share(x: np.ndarray, rivals: list[dict]) -> np.ndarray:
    """(rivals, len(x)) share of every point in the cells of the bolt axes of `rivals` (dicts with 'pa', 'e'): the
    nearest axis; a tie (a point on a cell boundary between k axes) counts 1/k in each cell."""
    if len(rivals) < 2:
        return np.ones((1, len(x)))
    D = np.stack([np.linalg.norm(_perp(x - h["pa"], h["e"]), axis=1) for h in rivals])
    tie = D <= D.min(axis=0) + 1e-9 * max(float(D.max(initial=0.0)), 1.0)
    return tie / tie.sum(axis=0)


def plane_cells(mesh, geo: list[dict]) -> None:
    """The bolt cell of every joint plane of every bolt of `geo` (dicts with 'pa', 'e', 'planes'): the plane gets the
    interface nodes of its part pair 'full', its cell 'nodes' and their 'share' (nodes with a share > 0) and its position
    'me' among the `rivals_of` bolts of the part pair."""
    full_of: dict[tuple, np.ndarray] = {}
    for g in geo:
        for pl in g["planes"]:
            key = tuple(sorted((pl["upper"], pl["lower"])))
            if key not in full_of:
                full_of[key] = interface_nodes(mesh, *key)
            full, rivals = full_of[key], rivals_of(geo, key)
            me = rivals.index(g)
            share = cell_share(mesh.nodes[full], rivals)[me] if len(full) else np.zeros(0)
            pl.update(full=full, me=me, nodes=full[share > 0], share=share[share > 0])


# ------------------------------------------------------------------------------------------------ the bolts
def bolt_features(analysis) -> list:
    return [f for f in [*analysis.supports, *getattr(analysis, "connections", [])] if getattr(f, "KIND", "") == "bolt"]


def match_beams(features: list, beams: list[dict]) -> list[tuple]:
    """(index of the beam, feature, beam meta): by the name, the unnamed in order."""
    named = {f.name: f for f in features if f.name}
    rest = [f for f in features if not f.name]
    out = []
    for i, m in enumerate(beams):
        f = named.pop(m.get("name"), None)
        if f is None and rest:
            f = rest.pop(0)
        if f is not None:
            out.append((i, f, m))
    return out


def _fe_rows(j, b: dict, F_SA: float, F_PA: float | None, F_Q: float, M_b: float) -> list[Row]:
    """Rows from the FE values directly: working stress with F_S,max = F_M,max + F_SA(FE), fatigue amplitude of on / off
    cycles F_SA / (2 A_s) + the bending of M_b, and with F_PA the clamp force F_Kerf + F_PA + F_Z <= F_M,min."""
    th, mat = b["th"], b["mat"]
    sig = reduced_stress(b, b["F_Mmax"] + F_SA)[2]
    rows = [Row("fe_working_stress", "sigma_red,B with F_S,max = F_M,max + F_SA(FE) <= Rp0.2", sig, mat.Rp02, "MPa")]
    if F_SA or M_b:
        steel = mat.is_class and not mat.stainless
        sAS = fatigue_limit_AS(j.d, j.rolled, b["F_Mmax"] - b["F_Z"] + F_SA / 2, th.As, mat.Rp02)
        rows.append(Row("fe_fatigue", f"S_D (|F_SA(FE)| / (2 A_s) + sigma_b,a(M_b)) <= sigma_AS (on / off cycles, S_D = "
                        f"{j.S_D_min:g})", j.S_D_min * (abs(F_SA) / (2 * th.As) + bending_amplitude(M_b, th.As)), sAS, "MPa", counts=steel,
                        note="" if steel else "sigma_AS is for steel bolts of ISO 898-1"))
    if F_PA is not None:
        F_Kerf = max(j.F_K_req, slip_clamp(F_Q, j.q_F, j.mu_T))
        rows.append(Row("fe_clamp_force", "F_Kerf + F_PA(FE) + F_Z <= F_M,min", max(F_Kerf + F_PA + b["F_Z"], 0.0), b["F_Mmin"], "N"))
    return rows


def _utilization(checks: list[dict]) -> tuple[float, str | None]:
    counted = [c for c in checks if c["counts"]]
    if not counted:
        return 0.0, None
    g = max(counted, key=lambda c: c["utilization"])
    return float(g["utilization"]), g["key"]


def _check_overrides(overrides: dict, per_bolt: dict) -> None:
    """The overrides name fields of the bolt_joint calculator, and not the quantities that come from the FE results."""
    known = {f.name for f in dc.fields(BoltJointCalc)}
    for where, ov in [("overrides", overrides), *((f"per_bolt[{k}]", v) for k, v in per_bolt.items())]:
        bad = sorted(set(ov) - known)
        if bad:
            raise BoltAssessmentError(f"{where}: unknown field(s) {', '.join(bad)} of the bolt_joint calculator")
        fe = sorted(set(ov) & set(FE_KEYS))
        if fe:
            raise BoltAssessmentError(f"{where}: {', '.join(fe)} come from the FE results and cannot be given")


def _bolt_geometry(project, mesh, st: CaseState, matched: list, overrides: dict, per_bolt: dict) -> list[dict]:
    """Axis, bearing faces, clamped parts, joint planes (with their bolt cells and the nodal forces of the upper part there)
    and head-face nodes of every bolt."""
    nodes = mesh.nodes
    ctx = Context(project, mesh, 0)
    loc = _Locator(mesh)
    geo = []
    for _, f, m in matched:
        name = m.get("name") or "bolt"
        pa, pb, e, L = bolt_axis(m)
        try:
            head_tris, nut_tris = ctx.faces(f.head), ctx.faces(f.nut)
        except Exception as ex:
            raise BoltAssessmentError(f"{name}: {ex}") from None
        head = bearing_face(nodes, head_tris, pa, e, f.d)
        nut = bearing_face(nodes, nut_tris, pb, e, f.d) if f.connection == "nut" else None
        ov = {**overrides, **per_bolt.get(name, {})}
        try:
            parts = clamped_parts(mesh, pa, e, L, head["r_probe_mm"], loc, name)
        except BoltAssessmentError:
            if "layers" not in ov:
                raise
            parts = None
        geo.append({"f": f, "m": m, "name": name, "pa": pa, "e": e, "L": L, "head": head, "nut": nut, "parts": parts,
                    "ov": ov, "head_nodes": np.unique(head_tris)})
    for g in geo:
        g["planes"] = joint_planes(g["parts"]["segments"]) if g["parts"] is not None else []
    plane_cells(mesh, geo)
    for g in geo:
        for pl in g["planes"]:
            pl["F"] = st.forces_at(pl["nodes"], pl["upper"])            # (nodes, 3, nc) force of the lower part on the upper
    return geo


def _base_fields(project, g: dict, F_V: float, preload_meaning: str, bwarn: list[str]) -> tuple[dict, dict]:
    """(calculator fields, their origin) from the bolt feature, the layers and bearing faces of the mesh and the FE preload."""
    f, name, ov = g["f"], g["name"], g["ov"]
    segs = g["parts"]["segments"] if g["parts"] else []
    layers_fe = [s for s in segs if s["index"] >= 0]
    clamp = layers_fe[:-1] if f.connection == "tapped" else layers_fe
    base = {"d": f.d, "pitch": f.pitch, "bolt_class": f.bolt_class, "head": f.head_type, "connection": f.connection,
            "shank": [list(x) for x in f.shank]}
    origin = {"d, pitch, bolt_class, head, connection, shank": "bolt feature"}
    if "layers" not in ov:
        if not clamp:
            raise BoltAssessmentError(f"{name}: a tapped joint needs a clamped part and the threaded part along the axis; "
                                      "give the layers as the override layers=[{t, E}, ...]")
        mats = {s["part"]: project.material_of(s["part"]) for s in clamp}
        base["layers"] = [{"t": s["t"], "E": mats[s["part"]].E, "alpha": mats[s["part"]].alpha} for s in clamp]
        origin["layers"] = "mesh parts crossed by lines parallel to the bolt axis"
        lk = sum(s["t"] for s in clamp)
        if f.connection == "nut" and abs(lk - g["L"]) > 0.01 * g["L"]:
            bwarn.append(f"sum of the layer thicknesses {lk:.4g} mm differs from the FE grip {g['L']:.4g} mm by more than 1 %")
        if any(s["index"] < 0 for s in segs):
            bwarn.append("a gap (no material) lies along the bolt axis between the parts; it is not a clamped layer")
    if f.connection == "tapped" and layers_fe and "E_M" not in ov:
        base["E_M"] = project.material_of(layers_fe[-1]["part"]).E
        origin["E_M"] = f"material of the threaded part {layers_fe[-1]['part']}"
    hd = g["head"]
    if hd["annulus"]:
        base["d_W"], base["d_h"] = hd["d_W"], hd["d_h"]
        origin["d_W, d_h"] = "head bearing face of the mesh (annulus: d_h = 2 r_min, d_W from the area)"
    else:
        origin["d_W, d_h"] = (f"ISO tables (the head face is not an annulus around the axis: area {hd['area_mm2']:.4g} "
                              f"mm^2, equivalent diameter {hd['d_equivalent_mm']:.4g} mm)")
    if g["nut"] is not None and g["nut"]["annulus"]:
        base["d_W_nut"] = g["nut"]["d_W"]
        origin["d_W_nut"] = "nut bearing face of the mesh"
    if F_V > 0:
        base["preload"], base["preload_value"] = "force", F_V
        origin["preload"] = PRELOAD_MEANINGS[preload_meaning]
    else:
        origin["preload"] = "no FE preload: F_M,max = F_M,zul of the calculator"
        bwarn.append("the FE bolt has no preload: the load cases are added to the assembly preload of the calculator")
    return base, origin


def _joint_input(project, g: dict, preload_meaning: str, shear: bool = False) -> dict:
    """The calculator input of one bolt: fields and their origin, the calculator without load (j0) and its load-independent
    values (b), the preload rule, the warnings and whether the VDI load introduction n is given. `shear` = a case loads the
    joint across: the embedding takes those values of the VDI table, one embedding for all the cases."""
    f, name, ov = g["f"], g["name"], g["ov"]
    F_V = float(f.preload or 0.0)
    bwarn: list[str] = []
    base, origin = _base_fields(project, g, F_V, preload_meaning, bwarn)
    own_preload = F_V > 0 and not ({"preload", "preload_value"} & set(ov))
    fields = {**base, **ov}
    vdi_n = any(k in ov for k in N_KEYS)
    if not vdi_n:
        fields["n"] = 1.0
    for k in ov:
        origin[k] = "override"
    preload_info = {"meaning": preload_meaning if own_preload else "override" if F_V > 0 else "F_Mzul", "F_V": F_V}
    try:
        j0 = load(BoltJointCalc, fields, f"bolt_joint {name}")
        if j0.f_Z is None:
            fields["f_Z"] = embedding(dc.replace(j0, F_Q=1.0 if shear else 0.0))
            origin["f_Z"] = f"VDI 2230 table by the roughness{', with a transverse load' if shear else ''}"
            j0 = load(BoltJointCalc, fields, f"bolt_joint {name}")
        b = joint_basics(j0)
        if own_preload:                     # F_Z does not depend on the preload: the second load uses it
            F_max, F_min = assembly_preload(preload_meaning, F_V, b["F_Z"], j0.alpha_A)
            fields["preload_value"] = F_max
            j0 = load(BoltJointCalc, fields, f"bolt_joint {name}")
            b = joint_basics(j0)
            preload_info.update(F_Z=b["F_Z"], alpha_A=j0.alpha_A, F_M_max=b["F_Mmax"], F_M_min=b["F_Mmin"],
                                rule=PRELOAD_MEANINGS[preload_meaning])
            checks0 = [check_item("F_M,min of the calculator - preload rule [N]", b["F_Mmin"] - F_min, 1e-9 * F_max)]
        else:
            checks0 = []
            if F_V > 0:
                bwarn.append("preload / preload_value given as overrides: the FE preload F_V is not used for F_M")
    except (SchemaError, fs.FastenerError) as ex:
        raise BoltAssessmentError(f"{name}: {ex}") from None
    return {"F_V": F_V, "bwarn": bwarn, "origin": origin, "fields": fields, "vdi_n": vdi_n, "preload_info": preload_info,
            "j0": j0, "b": b, "checks0": checks0, "phi_K": b["phi_K"]}


def _plane_forces(g: dict, mesh, Fh: np.ndarray, i: int) -> tuple[np.ndarray, list[dict]]:
    """(force of the bolt on the head face, force through every joint plane) of the case i."""
    e = g["e"]
    Fb = np.ascontiguousarray(Fh[:, :, i]).sum(axis=0)
    planes = []
    for pl in g["planes"]:
        Fi = pl["share"] @ np.ascontiguousarray(pl["F"][:, :, i])
        Ft = Fb + Fi
        planes.append({"upper": mesh.part_names[pl["upper"]], "lower": mesh.part_names[pl["lower"]],
                       "s_mm": pl["s_mm"], "nodes": int(len(pl["nodes"])), "F_A": float(Ft @ e),
                       "F_bolt_axial": float(Fb @ e), "F_interface_axial": float(Fi @ e),
                       "F_Q": float(np.linalg.norm(_perp(Ft, e)))})
    return Fb, planes


def _case_assessment(g: dict, ji: dict, mesh, Fh: np.ndarray, i: int, cn: str, fz: dict,
                     is_pre: bool) -> tuple[dict, dict, float]:
    """(entry of the case, row of the table, F_SA for the pairs) of one bolt in one load case."""
    name, e = g["name"], g["e"]
    j0, b, vdi_n, phi_K, checks0, F_V = ji["j0"], ji["b"], ji["vdi_n"], ji["phi_K"], ji["checks0"], ji["F_V"]
    F_SA = fz["F_axial"] - (F_V if is_pre else 0.0)
    Fb, planes = _plane_forces(g, mesh, Fh, i)
    scale = max(F_V, abs(fz["F_axial"]), float(np.abs(Fb).sum()), 1.0)
    fe = {"F_axial": fz["F_axial"], "F_SA": F_SA, "F_shear_bolt": fz["F_shear"], "M_b": fz["M_bending"],
          "M_torsion": fz["M_torsion"], "F_bolt_on_head_face": Fb.tolist(), "planes": planes}
    checks = [check_item("F_bolt . e - F_axial(FE) [N]", float(Fb @ e) - fz["F_axial"], 1e-6 * scale), *checks0]
    cw: list[str] = []
    if planes:
        gp = max(planes, key=lambda q: q["F_A"])
        F_A = 0.0 if is_pre else gp["F_A"]
        F_Q = max(q["F_Q"] for q in planes)
        fe.update(F_A=F_A, F_PA=F_A - F_SA, F_Q=F_Q, governing_plane=f"{gp['upper']} / {gp['lower']}",
                  origin={"F_A": "force through the joint plane (bolt + interface nodal forces)",
                          "F_SA": "F_axial of the FE bolt beam" + (" minus F_V" if is_pre else ""),
                          "F_Q": "transverse force through the joint plane", "M_b": "M_bending of the FE beam"})
        if is_pre:
            checks.append(check_item("preload case: F_A through the plane [N]", gp["F_A"], 1e-6 * scale))
    else:
        F_A, F_Q = None, fz["F_shear"]
        fe.update(F_A=None, F_PA=None, F_Q=F_Q, origin={"F_SA": "F_axial of the FE bolt beam", "F_Q": "F_shear of "
                  "the FE bolt (no joint plane: the interface force is not known)", "M_b": "M_bending of the FE beam"})
        cw.append("no joint plane found: F_A is not known; the working stress and fatigue use F_SA of the FE, the "
                  "clamp-force and slip rows are informative")
    jc = dc.replace(j0, F_Q=F_Q, M_b=fe["M_b"])
    no_FA = F_A is None or abs(F_A) <= SMALL * scale
    if F_A is not None and not no_FA:
        jc = dc.replace(jc, F_A=F_A)
        if not vdi_n:
            n_fe = F_SA / (phi_K * F_A)
            jc = dc.replace(jc, n=n_fe, load_introduction="vdi2230", load_introduction_table=None)
            if not 0.0 < n_fe <= 1.0:
                cw.append(f"n_FE = Phi_FE / Phi_K = {n_fe:.4g} is outside the VDI range 0 ... 1: the FE split of "
                          "F_A is used as it is")
    else:
        jc = dc.replace(jc, F_A=0.0)
    try:
        r = jsonable(jc.run())
    except (SchemaError, fs.FastenerError) as ex:
        raise BoltAssessmentError(f"{name}, case {cn}: {ex}") from None
    if is_pre:                                       # the moment of the tightening does not alternate
        r["checks"] = [c for c in r["checks"] if c["key"] != "fatigue"]
        r["results"].update(sigma_a=0.0, sigma_ab=0.0, S_D=None)
    fe_rows = _fe_rows(jc, b, F_SA, None if F_A is None else (F_A - F_SA), F_Q, 0.0 if is_pre else fe["M_b"])
    fe_dicts = [x.to_dict() for x in fe_rows]
    if F_A is None:
        for c in r["checks"]:
            if c["key"] in ("clamp_force", "slip"):
                c["counts"], c["note"] = False, "F_PA is not known from the FE (no joint plane)"
        r["checks"] += [c for c in fe_dicts if c["key"] != "fe_clamp_force"]
    elif no_FA and abs(F_SA) > SIGNIFICANT * scale:
        cw.append(f"F_A = 0 but the FE bolt force changes by F_SA = {F_SA:.4g} N (temperature, bending or prying): the rows "
                  "fe_working_stress, fe_fatigue and fe_clamp_force use the FE values")
        r["checks"] += fe_dicts
    elif not vdi_n:
        ws = next(c for c in r["checks"] if c["key"] == "working_stress")
        checks.append(check_item("sigma_red: calculator - FE route [MPa]", ws["demand"] - fe_dicts[0]["demand"],
                                 1e-9 * ws["demand"]))
    res = r["results"]
    phi_fe = None if F_A is None or no_FA else F_SA / F_A
    phi = {"Phi_FE": phi_fe, "Phi_K": phi_K, "n_FE": None if phi_fe is None else phi_fe / phi_K,
           "Phi_n_calculator": res["phi_n"], "n_calculator": res["n"],
           "n_source": "input (VDI split)" if vdi_n else ("FE (n_FE)" if phi_fe is not None else "not used (F_A = 0)")}
    line = (f"Phi_FE = F_SA / F_A = {phi_fe:.4g}" if phi_fe is not None else "Phi_FE: F_A = 0") + \
        f"; VDI Phi_K = {phi_K:.4g} (n = 1)"
    if phi_fe is not None:
        line += f"; n_FE = Phi_FE / Phi_K = {phi_fe / phi_K:.4g}"
    if vdi_n:
        line += f"; VDI Phi_n = n Phi_K = {res['phi_n']:.4g} with n = {res['n']:.4g} (input)"
    phi["line"] = line
    util, gov = _utilization(r["checks"])
    r["self_check"] = list(r.get("self_check", [])) + checks
    r["ok"] = all(c["ok"] for c in r["self_check"])
    r["warnings"] = list(r.get("warnings", [])) + cw
    entry = {"fe": fe, "phi": phi, "F_S_max_FE": b["F_Mmax"] + F_SA, "utilization": util, "governing": gov, "result": r,
             "preload_case": is_pre}
    row = {"bolt": name, "case": cn, "utilization": util, "governing": gov, "F_A": F_A, "F_SA": F_SA,
           "F_S_max": res["F_Smax"], "F_KR_min": res["F_KR_min"], "Phi_FE": phi_fe}
    return entry, row, (res["F_SA"] if (vdi_n and F_A is not None and not no_FA) else F_SA)


def _pairs_assessment(load_pairs: list, F_SA_used: dict, M_used: dict, ji: dict, name: str) -> tuple[dict, dict]:
    """(Miner fatigue of the bolt over the case pairs, its row of the table)."""
    missing = sorted({c for a, bb, _ in load_pairs for c in (a, bb) if c and c not in F_SA_used})
    if missing:
        raise BoltAssessmentError(f"{name}: pairs: no FE bolt force for the case(s) {', '.join(missing)}")
    b, j0, vdi_n = ji["b"], ji["j0"], ji["vdi_n"]
    steel = b["mat"].is_class and not b["mat"].stainless
    fp = pair_fatigue(load_pairs, F_SA_used, b["th"].As, j0.d, j0.S_D_min, steel, rolled=j0.rolled,
                      F_Vmax=b["F_Mmax"] - b["F_Z"], Rp02=b["mat"].Rp02, M_b=M_used)
    fp["F_SA_source"] = ("calculator F_SA = n Phi_K F_A (input n)" if vdi_n else "F_SA of the FE bolt")
    row = {"bolt": name, "case": "fatigue pairs", "utilization": fp["utilization"], "governing": "fatigue_pairs", "F_A": None,
           "F_SA": None, "F_S_max": None, "F_KR_min": None, "Phi_FE": None}
    return fp, row


def _bolt_entry(g: dict, ji: dict, mesh, per_case: dict, fp: dict | None, worst: tuple) -> dict:
    """The result of one bolt: input, origin, geometry, preload, cases, fatigue pairs and utilization."""
    vdi_n = ji["vdi_n"]
    segs = g["parts"]["segments"] if g["parts"] else []
    return {"input": {k: v for k, v in jsonable(ji["fields"]).items() if k not in FE_KEYS and not (k == "n" and not vdi_n)},
            "origin": ji["origin"],
            "geometry": {"grip_FE_mm": g["L"], "axis": g["e"].tolist(), "head_face": g["head"], "nut_face": g["nut"],
                         "segments": segs,
                         "planes": [{"upper": mesh.part_names[p["upper"]], "lower": mesh.part_names[p["lower"]],
                                     "s_mm": p["s_mm"], "interface_nodes": int(len(p["nodes"]))} for p in g["planes"]]},
            "F_V": ji["F_V"], "preload": ji["preload_info"], "Phi_K": ji["phi_K"], "cases": per_case, "fatigue_pairs": fp,
            "warnings": ji["bwarn"], "utilization": worst[1], "governing_case": worst[0]}


def assess(project, mesh, analysis, dm, results, cases: list[str] | None = None, overrides: dict | None = None,
           per_bolt: dict | None = None, preload_meaning: str = "after_settlement", pairs=None) -> dict:
    """Assessment of every bolt of a solved static analysis; see the module text."""
    if preload_meaning not in PRELOAD_MEANINGS:
        raise BoltAssessmentError(f"preload_meaning {preload_meaning!r} is not one of {', '.join(PRELOAD_MEANINGS)}")
    info_b = results.info.get("bolts")
    beams = results.info.get("constraints", {}).get("beams", [])
    if not info_b or not beams:
        raise BoltAssessmentError(f"analysis {analysis.name!r} has no FE bolt results (no bolt feature?)")
    overrides = dict(overrides or {})
    per_bolt = dict(per_bolt or {})
    _check_overrides(overrides, per_bolt)
    pcase = info_b.get("preload_case")
    sel, kc = select_cases(list(results.case_names), cases, BoltAssessmentError)
    try:
        load_pairs = check_pairs(pairs, sel, "pairs")
    except ValueError as ex:
        raise BoltAssessmentError(str(ex)) from None
    matched = match_beams(bolt_features(analysis), beams)
    if per_bolt:
        missing = sorted(set(per_bolt) - {m.get("name") for _, _, m in matched})
        if missing:
            raise BoltAssessmentError(f"per_bolt: unknown bolt(s) {', '.join(missing)}")
    n = len(mesh.nodes)
    st = CaseState(mesh, dm, results, kc)
    Fext = st.Fext.reshape(n, 3, -1)
    geo = _bolt_geometry(project, mesh, st, matched, overrides, per_bolt)
    out_bolts, table, warnings = {}, [], []
    for g in geo:
        name = g["name"]
        forces = info_b["forces"].get(name, {})
        Fh = st.forces_at(g["head_nodes"]) - Fext[g["head_nodes"]]        # (nodes, 3, nc) force of the bolt on the head face
        across = max((max((q["F_Q"] for q in _plane_forces(g, mesh, Fh, i)[1]), default=forces[cn]["F_shear"])
                      for i, cn in enumerate(sel) if cn in forces and cn != pcase), default=0.0)
        largest = max([float(g["f"].preload or 0.0), *(abs(z["F_axial"]) for z in forces.values())])
        ji = _joint_input(project, g, preload_meaning, shear=across > ACROSS * max(largest, 1.0))
        per_case: dict = {}
        F_SA_used: dict[str, float] = {}
        M_used: dict = {}                                                   # case -> the bending moments of the two ends
        for i, cn in enumerate(sel):
            fz = forces.get(cn)
            if fz is None:
                continue
            per_case[cn], row, F_SA_used[cn] = _case_assessment(g, ji, mesh, Fh, i, cn, fz, cn == pcase)
            M_used[cn] = 0.0 if cn == pcase else fz.get("M_ends", fz["M_bending"])
            table.append(row)
        worst = worst_case(per_case)
        fp = None
        if load_pairs:
            fp, row = _pairs_assessment(load_pairs, F_SA_used, M_used, ji, name)
            if fp["utilization"] > worst[1]:
                worst = ("fatigue pairs", fp["utilization"])
            table.append(row)
        out_bolts[name] = _bolt_entry(g, ji, mesh, per_case, fp, worst)
        warnings += [f"{name}: {w}" for w in ji["bwarn"]]
    return {"analysis": analysis.name, "preload_case": pcase, "cases": sel, "method": METHOD,
            "preload_meaning": preload_meaning, "preload_rule": PRELOAD_MEANINGS[preload_meaning],
            "pairs": [list(p) for p in load_pairs],
            "convention": "load cases are the change under the load (no preload); the joint state = preload case + "
                          "load case; F_S,max = F_M,max + F_SA; fatigue: without pairs each case is the range case - "
                          "zero, with pairs the range is F_SA(a) - F_SA(b)", "bolts": out_bolts, "table": table,
            "warnings": warnings}
