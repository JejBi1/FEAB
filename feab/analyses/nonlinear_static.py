"""Nonlinear statics solved by CalculiX: elastic-plastic materials (von Mises; isotropic, linear kinematic or linear
combined hardening, material field `plastic_hardening`), optional large deformation (NLGEOM; always on for kinematic
and combined hardening), a sequence of load-controlled steps in one ccx job.

FEAB builds the same DiscreteModel as for `static` (mesh, supports, consistent nodal loads), writes it to a CalculiX deck
(`feab.backends.calculix.nonlinear`), runs ccx as a separate program and reads the state at the END of every step.

Materials: a material with `plastic_curve` (stress, plastic strain) or with Re > 0 (bilinear: yield Re, tangent modulus
`plastic_Et`, 0 = perfectly plastic) is elastic-plastic when the setting `plasticity` is 1; the other materials stay
elastic. Steps (setting `sequence`): 'Case*factor, Case*factor, ...' (empty = every load case once, factor 1). A step
applies factor x (the loads of the case, the prescribed displacements, the temperature change of the case); the state
(plastic strain, stress) carries over, the loads of a step replace the loads of the step before.

Contact (connection `contact`, `feab_plugins/contact.py`): surface-to-surface penalty contact between two face selections
that share no mesh node, K = 10 x the smallest E per mm, Coulomb friction mu with the stick slope K / 100; nodal fields of
the slave nodes in `NonlinearResults.contact`, the pair forces (*CONTACT PRINT CF) in info["contacts"].

Results (`NonlinearResults` = `StaticResults` + PEEQ + contact fields): one "case" per STEP (name 'Step j: Case xf'), U and RF from the
.dat (7 significant digits), nodal S and PEEQ from the .frd (6 significant digits, ccx extrapolation and averaging).
Reactions = RF - F on the support DOFs; equilibrium = the residual RF - F of the free DOFs (as `static`), limit
`equilibrium_tol` (the Newton iteration of ccx stops at its residual criterion, so the residual is not round-off).
Differences to `static`: the result of a step is not a superposition of cases, the stresses are the ccx nodal values
(not the FEAB recovery).

FE bolts and the other constraint equations (rigid faces of remote loads and supports, supports in local axes):
written as *EQUATION with spring elements on the deformation modes of the bolt beam
(`feab/backends/calculix/constraints.py`). Preloaded bolts: the first step is the preload case (the bolts at F_V, no
other load), every later step keeps their elongation locked, so the bolt force follows the joint: with contact pairs
between the clamped parts the joint can open (separation). The bolt forces per step are in info["bolts"] as in
`static`. Not yet: the thermal expansion of bolts and rigid faces, the inertia of the bolt masses (refused).

Limit load and nonlinear buckling (setting `limit_load` = 1): the output after every increment gives the load path (load
factor and the largest |u| per increment, info["load_path"]); when CalculiX stops because the increments no longer
converge (the structure carries no more load), the result is the last converged state and info["limit_load_factor"] =
its load factor, not an error. With a link `imperfection` to a `buckling` (or `modal`) analysis on the same mesh, the
nodes are moved by `imperfection_amplitude` [mm] x its mode `imperfection_mode` scaled to the largest |phi| = 1 (the
geometric imperfection of a nonlinear buckling analysis, EN 1993-1-6 / -1-5 style); NLGEOM is needed for buckling.
CalculiX has no arc-length (Riks) control: the path ends at the limit point, the post-buckling branch is not followed.
"""
from __future__ import annotations

import dataclasses as dc
import json
import os
import tempfile
import time
from pathlib import Path

import numpy as np

from feab.discrete import DiscreteModel
from feab.kernel.recovery import von_mises
from feab.kernel.solver import add_warnings
from feab.post import EquilibriumError, StaticResults, reactions_and_balance

PHYSICS = "structural"
SETTINGS: dict[str, float | str | None] = {"sequence": "", "plasticity": 1.0, "nlgeom": 0.0, "initial_increment": 0.1,
                                           "min_increment": 1e-5, "max_increment": 1.0, "max_increments": 100.0,
                                           "residual_tol": 1e-5, "equilibrium_tol": 1e-4, "threads": 0.0,
                                           "limit_load": 0.0, "imperfection_mode": 1.0, "imperfection_amplitude": 0.0}
INPUTS = {"imperfection": "buckling | modal"}       # the shape of the geometric imperfection
OPTIONAL_INPUTS = ("imperfection",)
TEXT_SETTINGS = ("sequence",)
MATERIAL_DATA = True                        # the hardening data of the materials (dm.info["material_data"])
CONSTRAINTS = True                          # bolts and constraint equations: *EQUATION + mode springs in the deck
NLGEOM_FORCED = ("NLGEOM is on: kinematic and combined hardening run with NLGEOM in CalculiX 2.23 (without it the "
                 "stresses are wrong)")


class NonlinearError(RuntimeError):
    pass


def attach(dm: DiscreteModel, inputs: dict) -> None:
    """The geometric imperfection: amplitude x the mode of the linked buckling / modal result (largest |phi| = 1) as
    arrays["imperfection"] (n, 3) mm."""
    res = inputs.get("imperfection")
    if res is None:
        return
    st = dm.info.get("settings", {})
    amp = float(st.get("imperfection_amplitude", 0.0) or 0.0)
    shapes = getattr(res, "shapes", None)
    if shapes is None:
        raise NonlinearError("the 'imperfection' link must point to a buckling or modal analysis")
    if shapes.shape[0] != len(dm.nodes):
        raise NonlinearError("the imperfection shape belongs to another mesh (use the mesh of the buckling analysis)")
    k = int(float(st.get("imperfection_mode", 1)))
    if not 1 <= k <= shapes.shape[2]:
        raise NonlinearError(f"imperfection_mode {k}: the linked analysis has modes 1 ... {shapes.shape[2]}")
    phi = shapes[:, :, k - 1]
    peak = float(np.linalg.norm(phi, axis=1).max())
    if not peak > 0:
        raise NonlinearError(f"mode {k} of the imperfection is zero")
    dm.arrays["imperfection"] = amp * phi / peak


@dc.dataclass
class NonlinearResults(StaticResults):
    peeq: np.ndarray | None = None          # (n, steps) equivalent plastic strain at the end of every step
    contact: dict | None = None             # name -> (n, steps): contact_pressure, _opening, _slip, _shear, _status

    def summary(self) -> dict:
        out = super().summary()
        if self.peeq is not None:
            for k, name in enumerate(self.case_names):
                out["cases"][name]["max_peeq"] = float(self.peeq[:, k].max()) if len(self.peeq) else 0.0
        if self.contact:
            for k, name in enumerate(self.case_names):
                out["cases"][name]["max_contact_pressure_MPa"] = float(self.contact["contact_pressure"][:, k].max())
        return out

    def save(self, path: str | Path) -> None:
        extra = {} if self.dT is None else {"dT": self.dT}
        if self.peeq is not None:
            extra["peeq"] = self.peeq
        for k, v in (self.contact or {}).items():
            extra[k] = v
        np.savez(path, U=self.U, S=self.S, vm=self.vm, **extra,
                 meta=np.array(json.dumps({"cases": self.case_names, "reactions": self.reactions,
                                           "equilibrium": self.equilibrium, "info": self.info})))

    @classmethod
    def load(cls, path: str | Path) -> "NonlinearResults":
        with np.load(path, allow_pickle=False) as z:
            m = json.loads(str(z["meta"]))
            return cls(m["cases"], z["U"], z["S"], z["vm"], m["reactions"], m["equilibrium"], m["info"],
                       z["dT"] if "dT" in z.files else None, z["peeq"] if "peeq" in z.files else None,
                       {k: z[k] for k in z.files if k.startswith("contact_")} or None)


Results = NonlinearResults


def _constraint_residual(cp, r: dict, F: np.ndarray, seq, fixed: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The residual RF - F of the independent free DOFs of the deck (the forces of the dependent DOFs moved to their
    masters, `ccxcon.condense`) per step, and the load scale of the preload steps (the sum of the preload forces)."""
    from feab.backends.calculix import constraints as ccxcon
    n3 = len(fixed)
    Fa = np.zeros_like(r["RF_all"])
    Fa[:n3] = F
    anchors = 3 * (cp.anchor_ids() - 1)
    pre = np.nan_to_num(np.array([a[3] for a in cp.axial]), nan=0.0)
    scale = np.zeros(len(seq))
    res = []
    Fa += ccxcon.gap_loads(cp, r["anchors"], len(Fa))[:, None]           # a linear job: k g on the axial nodes
    for j, (k, _) in enumerate(seq):
        force_step = k < 0 and r["anchors"] is None                     # the anchors loaded by -F_V
        if k < 0:
            scale[j] = np.abs(pre).sum()
        if force_step:
            Fa[anchors, j] = -pre
        R = ccxcon.residual(cp, r["RF_all"][:, j:j + 1], Fa[:, j:j + 1])[:, 0]
        held = ccxcon.held_dofs(cp, force_step)
        held[:n3] |= fixed
        R[held] = 0.0                                                    # reactions, not residuals
        res.append(R)
    return np.stack(res, axis=1), scale


def _bolts(cp, U_all: np.ndarray, dm: DiscreteModel, snames: list[str], seq, anchors=None) -> dict:
    """info["bolts"] as in `static`: the preload case, the locked elongation g of the preloaded bolts and the forces of
    every bolt per step (F_axial > 0 tension, F_shear, M_bending, M_torsion)."""
    from feab.analyses.static import _bolt_forces
    from feab.backends.calculix import constraints as ccxcon
    fl, g = ccxcon.bolt_forces(cp, U_all, anchors)
    beams = dm.info.get("constraints", {}).get("beams", [])
    names = [(m.get("name") or f"Bolt {i + 1}") for i, m in enumerate(beams)] or [f"Bolt {i + 1}" for i in range(len(fl))]
    pre = [i for i, a in enumerate(cp.axial) if not np.isnan(a[3])]
    first = 0 if seq and seq[0][0] < 0 else None
    return {"preload_case": snames[0] if first == 0 else None,
            "gaps_mm": {names[i]: float(g[i, 0]) for i in pre} if first == 0 else {},
            "forces": {names[i]: {nm: _bolt_forces(fl[i, :, j]) for j, nm in enumerate(snames)} for i in range(len(fl))}}


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0,
          workdir: str | Path | None = None, keep_files: bool = False) -> NonlinearResults:
    from feab.backends.calculix import nonlinear as ccxnl
    from feab.backends.calculix.deck import DeckError, elastic_constants
    st = {**SETTINGS, **dm.info.get("settings", {})}
    t0 = time.perf_counter()
    mdata = dm.info.get("material_data", {})
    names = dm.info.get("materials", [])
    tables, rules = [], []
    for mi, nm in enumerate(names):
        E = elastic_constants(dm.Ctab[mi])[0]
        mat = mdata.get(nm, {"name": nm})
        tables.append(ccxnl.plastic_table(mat, E) if st["plasticity"] else None)
        rules.append(ccxnl.hardening_cards(mat, tables[-1]))
    seq = ccxnl.parse_sequence(str(st["sequence"]), list(dm.case_names))
    snames = ccxnl.step_names(seq, list(dm.case_names))
    pcase = dm.info.get("constraints", {}).get("preload_case")
    if pcase and not np.all(np.isnan(dm.arrays.get("con_beam_preload", [np.nan]))):
        seq, snames = [(-1, 0.0), *seq], [pcase, *snames]                # the bolt preload step first
    nlgeom_forced = ccxnl.needs_nlgeom(rules) and not st["nlgeom"]
    opts = {"nlgeom": bool(st["nlgeom"]) or nlgeom_forced, "dt0": float(st["initial_increment"]),
            "dt_min": float(st["min_increment"]), "dt_max": float(st["max_increment"]), "max_inc": int(st["max_increments"]),
            "residual_tol": float(st["residual_tol"]), "rules": rules, "every_increment": bool(float(st["limit_load"]))}
    if not dm.supported and not any(c.get("ground") for c in dm.info.get("contacts") or []):
        raise DeckError("nonlinear_static needs a support")
    base = Path(workdir) if workdir else Path(os.environ.get("FEAB_CCX_WORKDIR") or tempfile.gettempdir())
    base.mkdir(parents=True, exist_ok=True)
    wd = Path(tempfile.mkdtemp(prefix="feab_ccx_nl_", dir=base))
    nthreads = int(threads or st["threads"] or 0)
    imp = dm.arrays.get("imperfection")
    deck_dm = dm if imp is None else dc.replace(dm, nodes=dm.nodes + np.asarray(imp, float))   # the imperfect geometry
    r = ccxnl.solve_nonlinear(deck_dm, wd, seq, tables, keep_files=keep_files, deck_options=opts, threads=nthreads)
    n, ns = len(dm.nodes), r["steps_done"]
    seq, snames = seq[:ns], snames[:ns]
    F = np.stack([fac * dm.F[:, max(k, 0)] for k, fac in seq], axis=1)         # the preload step (k = -1): fac 0
    dT = dm.arrays.get("dT")
    dTs = None if dT is None else np.stack([fac * dT[:, max(k, 0)] for k, fac in seq], axis=1)
    stop = r.get("stopped_at_time")
    frac = None if stop is None else float(stop - (ns - 1))  # a step that stopped: the loads ramp from the step before
    if frac is not None:
        for arr in (F, dTs):
            if arr is not None:
                prev = arr[:, -2] if ns > 1 else 0.0
                arr[:, -1] = prev + frac * (arr[:, -1] - prev)
    free = np.where(dm.fixed, -1, 0)
    RF = r["RF"].reshape(3 * n, ns)
    dms = dc.replace(dm, F=F, case_names=snames)
    # an unloaded step (factor 0) holds only the Newton residual and round-off: every step is judged on at least the
    # load scale of the largest step
    step_scale = np.abs(F).sum(axis=0) + np.abs((RF - F)[dm.fixed]).sum(axis=0)
    cp = r.get("plan")
    residual, extra = None, np.maximum(step_scale.max() - step_scale, 0.0)
    if cp is not None:                       # constraints: the residual of the independent DOFs of the whole deck
        residual, pre = _constraint_residual(cp, r, F, seq, dm.fixed)
        extra = extra + pre
    reactions, balance = reactions_and_balance(dms, RF, free, extra, residual=residual)
    tol = float(st["equilibrium_tol"])
    worst = max(balance.values()) if balance else 0.0
    if worst > tol:
        raise EquilibriumError(f"equilibrium check failed: imbalance {worst:.2e} (limit {tol:.0e}); tighten residual_tol "
                               "or the increments")
    info = {"backend": "calculix", "dof": int(dm.ndof), "steps": [{"name": nm, "case": dm.case_names[k], "factor": f}
                                                                  for nm, (k, f) in zip(snames, seq)],
            "nlgeom": opts["nlgeom"], "plastic_materials": {nm: tables[i] for i, nm in enumerate(names) if tables[i]},
            "hardening": {nm: rules[i] for i, nm in enumerate(names) if rules[i]},
            "increments": r["log"]["steps"], "deck": {k: v for k, v in r["deck"].items() if k != "materials"},
            "ccx": {"exe": r["run"]["exe"], "version": r["run"]["version"], "seconds": r["run"]["seconds"],
                    "threads": r["run"]["threads"]},
            "times_s": {"total": round(time.perf_counter() - t0, 3)}, "equilibrium_tol": tol,
            "note": "U and RF from the .dat (7 significant digits), S and PEEQ from the .frd (6 significant digits)",
            **{k: v for k, v in dm.info.items() if k not in ("settings", "material_data")}}
    if keep_files:
        info["workdir"] = str(wd)
    if "load_path" in r:
        info["load_path"] = r["load_path"]
        if frac is not None:
            prev = seq[-2][1] if ns > 1 and seq[-2][0] == seq[-1][0] else 0.0
            info["limit_load_factor"] = float(prev + frac * (seq[-1][1] - prev))
            info["limit_step"] = snames[-1]
            add_warnings(info, "FEAB", [f"CalculiX stopped ({r['run']['incomplete']}): the limit load factor "
                                        f"{info['limit_load_factor']:.6g} of step {snames[-1]!r} (the last converged increment)"])
    if cp is not None:
        if cp.axial:
            info["bolts"] = _bolts(cp, r["U_all"], dm, snames, seq, r["anchors"])
        if opts["nlgeom"]:
            add_warnings(info, "FEAB", ["NLGEOM with constraint equations: the rigid faces and the bolts stay linear "
                                        "(small rotations)"])
    if imp is not None:
        info["imperfection"] = {"amplitude_mm": float(np.linalg.norm(imp, axis=1).max()),
                                "mode": int(float(st["imperfection_mode"]))}
    if nlgeom_forced:
        info["nlgeom_forced"] = NLGEOM_FORCED
        add_warnings(info, "FEAB", [NLGEOM_FORCED])
    add_warnings(info, "CalculiX", r["log"]["warnings"])
    if any(tables) and not r["peeq_read"]:
        add_warnings(info, "CalculiX", ["no PEEQ in the .frd output: the plastic strain is shown as zero"])
    S = r["S"]
    contact = None
    if r["deck"].get("contacts"):
        contact = r["contact_fields"]
        info["contacts"] = [{**c, "forces": {nm: f for nm, f in zip(snames, r["contact_forces"][c["name"]])}}
                            for c in r["deck"]["contacts"]]
        info["contact_status_codes"] = {"0": "open", "1": "slipping (or frictionless closed)", "2": "sticking"}
        if not r["contact_blocks_read"]:
            add_warnings(info, "CalculiX", ["no CONTACT block in the .frd output of a step: the contact fields are zero"])
    return NonlinearResults(snames, r["U"], S, von_mises(S), reactions, balance, info, dTs, r["PEEQ"], contact)
