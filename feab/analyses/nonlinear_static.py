"""Nonlinear statics solved by CalculiX: elastic-plastic materials (von Mises; isotropic, linear kinematic or linear
combined hardening, material field `plastic_hardening`), optional large deformation (NLGEOM; always on for kinematic
and combined hardening), a sequence of load-controlled steps in one ccx job.

FEAB builds the same DiscreteModel as for `static` (mesh, supports, consistent nodal loads), writes it to a CalculiX deck
(`feab.backends.calculix.nonlinear`), runs ccx as a separate program and reads the state at the END of every step.

Materials: a material with `plastic_curve` (stress, plastic strain) or with Re > 0 (bilinear: yield Re, tangent modulus
`plastic_Et`, 0 = perfectly plastic) is elastic-plastic when the setting `plasticity` is 1; the other materials stay
elastic. Steps (setting `sequence`): 'Case*factor, Case*factor, ...' (empty = every load case once, factor 1). A step
applies factor x (the loads of the case, the prescribed displacements, the temperature change of the case); the state
(plastic strain, stress) carries over, the loads of a step replace the loads of the step before: within a step every
load and prescribed value goes linearly from its value at the end of the step before to its new value. The supports hold
the same DOFs in every step; their values may change per load case: the loads `remote_displacement` (the reference point
of a remote_support) and `case_displacement` (the nodes of a displacement support) set the value in the steps of their
case (step 1 'Hold' at uz = 0 with a moment, step 2 'Lift' at uz = 5.5 mm with a larger moment: the lift and the moment
grow together).

Hyperelastic materials (material field `hyperelastic`: neo_hooke, mooney_rivlin, yeoh, ogden N=1, constants hyper_*):
CalculiX *HYPERELASTIC in place of *ELASTIC, always with NLGEOM; E and nu stay the constants of the linear analyses (a
warning when they differ from the small-strain E0, nu0 of the constants, `feab.model.project.hyper_initial`). Creep
(material creep_A > 0, Norton eps_cr' = A sigma^n t^m, MPa, s; setting `creep_time` > 0): every step is followed by a hold
step *VISCO of creep_time s under the same loads; t is the total time (1 s per load step); the equivalent creep strain
is `NonlinearResults.ceeq` (CalculiX PEEQ: one inelastic strain).

Contact (connection `contact`, `feab_plugins/contact.py`): surface-to-surface penalty contact between two face selections
that share no mesh node, K = 10 x the smallest E per mm, Coulomb friction mu with the stick slope K / 100; nodal fields of
the slave nodes in `NonlinearResults.contact`, the pair forces (*CONTACT PRINT CF) in info["contacts"]. The open root of
an FE weld (`feab_plugins/weld.py`, `root_contact`) adds a pair of the same kind (slave = the copied root faces of the
attached part, master = the base part); info["weld_root_contact"] names the welds whose root was modelled so.

Results (`NonlinearResults` = `StaticResults` + PEEQ + contact fields + CEEQ): one "case" per STEP (name 'Step j: Case xf'), U and RF from the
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
Without `limit_load` a stop after a converged increment gives the frames written before it, a warning and
info["stopped"] (the last converged increment, the reference points with their tangent stiffness dRF/du and a reading:
a falling stiffness = a limit point or a bifurcation); a stop before the first frame is a CcxError with that diagnosis.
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
from feab.mesh import NpzArrays
from feab.kernel.recovery import von_mises
from feab.kernel.solver import add_warnings
from feab.post import EquilibriumError, StaticResults, reactions_and_balance

PHYSICS = "structural"
SETTINGS: dict[str, float | str | None] = {"sequence": "", "output_times": "", "rigid_faces": "auto", "plasticity": 1.0, "nlgeom": 0.0,
                                           "initial_increment": 0.1, "min_increment": 1e-5, "max_increment": 1.0, "max_increments": 100.0,
                                           "residual_tol": 1e-5, "equilibrium_tol": 1e-4, "threads": 0.0,
                                           "limit_load": 0.0, "imperfection_mode": 1.0, "imperfection_amplitude": 0.0,
                                           "creep_time": 0.0, "creep_tol": 1e-5, "creep_max_increment": 0.01}
INPUTS = {"imperfection": "buckling | modal"}       # the shape of the geometric imperfection
OPTIONAL_INPUTS = ("imperfection",)
TEXT_SETTINGS = ("sequence", "output_times", "rigid_faces")
CHOICES = {"rigid_faces": ("auto", "equations", "rigid_body")}
SETTINGS_HELP = {
    "sequence": "the steps: 'Case*factor, Case*factor, ...' (exact load case names, factor default 1; empty = every case "
                "once at factor 1). A step applies factor x the loads, the prescribed values (remote_displacement, "
                "case_displacement of the case, else the support values) and the temperature change of its case, going "
                "linearly from the end of the step before; e.g. 'Hold*1, Lift*1, Lift*0' = hold, lift, unload",
    "output_times": "total times of extra result frames, e.g. '0.25, 0.5, 1.5' (step j runs over (j - 1, j]; within a step "
                    "the loads and prescribed values go linearly, so a time is a fraction of the lift of that step); the "
                    "step ends are always written. Empty = the step ends only",
    "limit_load": "1 = output after every increment and the last converged state when ccx stops converging (the limit "
                  "point: info limit_load_factor, load_path), not an error",
    "initial_increment": "the first increment as a fraction of a step (step time 1)",
    "equilibrium_tol": "the largest relative residual RF - F of the free DOFs of a step result",
    "residual_tol": "the residual criterion R_n of the ccx Newton iteration (*CONTROLS, PARAMETERS=FIELD)",
    "rigid_faces": "how the rigid faces of remote loads, supports and point masses are written: rigid_body = *RIGID BODY "
                   "(exact under large rotations), equations = linear *EQUATION (small rotations), auto = rigid_body "
                   "with NLGEOM, else equations",
}
MATERIAL_DATA = True                        # the hardening data of the materials (dm.info["material_data"])
CONSTRAINTS = True                          # bolts and constraint equations: *EQUATION + mode springs in the deck
CONTACTS = True                             # contact pairs and compression-only supports (`nonlinear.model_part`)
CASE_VALUES = True                          # held DOFs with a value per load case (remote_displacement): *BOUNDARY per step
HEX20 = True                                # the deck writes C3D20R / C3D20 / C3D15 of a hex20 mesh
TEMPERATURE_FIELD = True                    # temperature-dependent materials: *ELASTIC / *EXPANSION / *PLASTIC per temperature
NLGEOM_FORCED = ("NLGEOM is on: kinematic and combined hardening run with NLGEOM in CalculiX 2.23 (without it the "
                 "stresses are wrong)")
NLGEOM_HYPER = "NLGEOM is on: a hyperelastic material is a large-strain model"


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
    ceeq: np.ndarray | None = None          # (n, steps) equivalent creep strain at the end of every step

    def summary(self) -> dict:
        out = super().summary()
        for key, arr in (("max_peeq", self.peeq), ("max_ceeq", self.ceeq)):
            if arr is not None:
                for k, name in enumerate(self.case_names):
                    out["cases"][name][key] = float(arr[:, k].max()) if len(arr) else 0.0
        if self.contact:
            for k, name in enumerate(self.case_names):
                out["cases"][name]["max_contact_pressure_MPa"] = float(self.contact["contact_pressure"][:, k].max())
        return out

    def save(self, path: str | Path) -> None:
        extra = {} if self.dT is None else {"dT": self.dT}
        extra.update({k: v for k, v in (("peeq", self.peeq), ("ceeq", self.ceeq)) if v is not None})
        for k, v in (self.contact or {}).items():
            extra[k] = v
        np.savez(path, U=self.U, S=self.S, vm=self.vm, **extra,
                 meta=np.array(json.dumps({"cases": self.case_names, "reactions": self.reactions,
                                           "equilibrium": self.equilibrium, "info": self.info})))

    @classmethod
    def load(cls, path: str | Path) -> "NonlinearResults":
        with NpzArrays(path) as z:
            m = json.loads(str(z["meta"]))
            return cls(m["cases"], z["U"], z["S"], z["vm"], m["reactions"], m["equilibrium"], m["info"],
                       z["dT"] if "dT" in z.files else None, z["peeq"] if "peeq" in z.files else None,
                       {k: z[k] for k in z.files if k.startswith("contact_")} or None, z["ceeq"] if "ceeq" in z.files else None)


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


def _bolts(cp, U_all: np.ndarray, dm: DiscreteModel, snames: list[str], seq, anchors=None, last: int = 0) -> dict:
    """info["bolts"] as in `static`: the preload case, the locked elongation g of the preloaded bolts and the forces of
    every bolt per step (`last` = the frame at the end of the first step; F_axial > 0 tension, F_shear, M_bending, M_torsion)."""
    from feab.analyses.static import _bolt_forces
    from feab.backends.calculix import constraints as ccxcon
    fl, g = ccxcon.bolt_forces(cp, U_all, anchors)
    beams = dm.info.get("constraints", {}).get("beams", [])
    names = [(m.get("name") or f"Bolt {i + 1}") for i, m in enumerate(beams)] or [f"Bolt {i + 1}" for i in range(len(fl))]
    pre = [i for i, a in enumerate(cp.axial) if not np.isnan(a[3])]
    first = last if seq and seq[0][0] < 0 else None         # the end of the preload step, not its first output time
    return {"preload_case": None if first is None else snames[first],
            "gaps_mm": {} if first is None else {names[i]: float(g[i, first]) for i in pre},
            "forces": {names[i]: {nm: _bolt_forces(fl[i, :, j]) for j, nm in enumerate(snames)} for i in range(len(fl))}}


def material_models(dm: DiscreteModel, plasticity: bool) -> tuple[list, dict, list, list, list, list]:
    """The inelastic models of the materials for the CalculiX deck (shared with `nonlinear_dynamic`): (names, material
    data, hardening tables, `hardening_cards` rules, `material_cards` extras (hyperelastic, creep), notes for the
    warnings)."""
    from feab.backends.calculix import nonlinear as ccxnl
    from feab.backends.calculix.deck import DeckError, elastic_constants
    from feab.model.project import hyper_initial
    mdata = dm.info.get("material_data", {})
    names = dm.info.get("materials", [])
    tables, rules, extras, notes = [], [], [], []
    for mi, nm in enumerate(names):
        E, nu = elastic_constants(dm.Ctab[mi])
        mat = mdata.get(nm, {"name": nm})
        extras.append(ccxnl.material_cards(mat))
        tables.append(ccxnl.plastic_table(mat, E) if plasticity and not extras[-1][0] else None)
        rules.append(ccxnl.hardening_cards(mat, tables[-1]))
        if extras[-1][1] and rules[-1] and rules[-1]["rule"] != "isotropic":
            raise DeckError(f"material {nm!r}: creep goes with isotropic hardening only")
        if extras[-1][0]:
            mu0, K0, E0, nu0 = hyper_initial(mat)
            if abs(E - E0) > 0.01 * E0 or abs(nu - nu0) > 0.002:
                notes.append(f"material {nm!r}: E {E:g} MPa, nu {nu:g} (used by the linear analyses) differ from the small-strain "
                             f"values of the hyperelastic constants E0 {E0:.6g} MPa, nu0 {nu0:.6g} (mu0 {mu0:.6g} MPa, K0 {K0:.6g} MPa)")
    return names, mdata, tables, rules, extras, notes


def deck_plan(dm: DiscreteModel) -> dict:
    """What the CalculiX deck of a nonlinear static model is made of (shared by `solve` and the deck export
    `feab.app.calculix_io.export_calculix`): the settings `st`, the material models (names, mdata, tables, rules, extras,
    notes, creeping), the steps `seq` and their names `snames` (the bolt preload step first), the deck options `opts`,
    the NLGEOM forced by a material (`forced`, `nlgeom_forced`) and the model of the deck `deck_dm` (the nodes moved by
    the imperfection)."""
    from feab.backends.calculix import nonlinear as ccxnl
    from feab.backends.calculix.deck import DeckError
    st = {**SETTINGS, **dm.info.get("settings", {})}
    names, mdata, tables, rules, extras, notes = material_models(dm, bool(float(st["plasticity"])))
    creep_time = float(st["creep_time"])
    creeping = [nm for nm, x in zip(names, extras) if x[1]]
    if creep_time > 0 and float(st["limit_load"]):
        raise DeckError("creep (creep_time > 0) and the limit load mode do not go together")
    if creeping and not creep_time > 0:
        notes.append(f"creep_time is 0: no creep of {', '.join(map(repr, creeping))} (the steps are *STATIC)")
    elif creep_time > 0 and not creeping:
        notes.append("creep_time > 0 but no material has creep_A > 0: no hold steps")
    seq = ccxnl.parse_sequence(str(st["sequence"]), list(dm.case_names))
    snames = ccxnl.step_names(seq, list(dm.case_names))
    pcase = dm.info.get("constraints", {}).get("preload_case")
    if pcase and not np.all(np.isnan(dm.arrays.get("con_beam_preload", [np.nan]))):
        seq, snames = [(-1, 0.0), *seq], [pcase, *snames]                # the bolt preload step first
    forced = [m for m, on in ((NLGEOM_FORCED, ccxnl.needs_nlgeom(rules)), (NLGEOM_HYPER, any(x[0] for x in extras))) if on]
    nlgeom_forced = bool(forced) and not st["nlgeom"]
    opts = {"nlgeom": bool(st["nlgeom"]) or nlgeom_forced, "dt0": float(st["initial_increment"]),
            "dt_min": float(st["min_increment"]), "dt_max": float(st["max_increment"]), "max_inc": int(st["max_increments"]),
            "residual_tol": float(st["residual_tol"]), "rules": rules, "every_increment": bool(float(st["limit_load"])),
            "extras": extras, "creep_time": creep_time if creeping else 0.0, "creep_tol": float(st["creep_tol"]),
            "creep_dt_max": float(st["creep_max_increment"])}
    ot = str(st.get("output_times") or "").replace(";", ",")
    try:
        opts["output_times"] = [float(x) for x in ot.split(",") if x.strip()] or None
    except ValueError:
        raise DeckError(f"output_times {ot!r}: numbers separated by commas (total times)") from None
    rf = str(st.get("rigid_faces") or "auto")
    if rf not in CHOICES["rigid_faces"]:
        raise DeckError(f"rigid_faces {rf!r}: one of {', '.join(CHOICES['rigid_faces'])}")
    opts["rigid_bodies"] = rf == "rigid_body" or rf == "auto" and opts["nlgeom"]
    if not dm.supported and not any(c.get("ground") for c in dm.info.get("contacts") or []):
        raise DeckError("nonlinear_static needs a support")
    imp = dm.arrays.get("imperfection")
    deck_dm = dm if imp is None else dc.replace(dm, nodes=dm.nodes + np.asarray(imp, float))   # the imperfect geometry
    return {"st": st, "names": names, "mdata": mdata, "tables": tables, "rules": rules, "extras": extras, "notes": notes,
            "creeping": creeping, "seq": seq, "snames": snames, "opts": opts, "forced": forced, "nlgeom_forced": nlgeom_forced,
            "deck_dm": deck_dm, "imperfection": imp}


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0,
          workdir: str | Path | None = None, keep_files: bool = False) -> NonlinearResults:
    from feab.backends.calculix import nonlinear as ccxnl
    t0 = time.perf_counter()
    pl = deck_plan(dm)
    st, names, mdata, tables, rules, extras, notes = (pl[k] for k in ("st", "names", "mdata", "tables", "rules", "extras", "notes"))
    creeping, seq, snames, opts, forced, nlgeom_forced = (pl[k] for k in ("creeping", "seq", "snames", "opts", "forced",
                                                                           "nlgeom_forced"))
    imp, deck_dm = pl["imperfection"], pl["deck_dm"]
    base = Path(workdir) if workdir else Path(os.environ.get("FEAB_CCX_WORKDIR") or tempfile.gettempdir())
    base.mkdir(parents=True, exist_ok=True)
    wd = Path(tempfile.mkdtemp(prefix="feab_ccx_nl_", dir=base))
    nthreads = int(threads or st["threads"] or 0)
    r = ccxnl.solve_nonlinear(deck_dm, wd, seq, tables, keep_files=keep_files, deck_options=opts, threads=nthreads)
    n, ns = len(dm.nodes), r["frames_done"]
    steps_seq, steps_names = seq[:r["steps_done"]], snames[:r["steps_done"]]
    # the result frames: the step ends, or the output times; the loads of a frame ramp from the end of the step before
    times = np.asarray(r["frame_times"], float)
    ends = np.asarray(r["deck"]["step_end_times"], float)
    step_of = np.clip(np.searchsorted(ends + 1e-9 * np.maximum(1.0, np.abs(ends)), times), 0, len(seq) - 1)
    starts = np.r_[0.0, ends[:-1]]
    frac = np.clip(times - starts[step_of], 0.0, 1.0)        # the load part of a step is its first unit of time
    by_step = r["deck"].get("frame_times") is None

    def at_frames(per_step):
        prev = np.concatenate([np.zeros((per_step.shape[0], 1)), per_step[:, :-1]], axis=1)
        return prev[:, step_of] + frac * (per_step[:, step_of] - prev[:, step_of])
    F = at_frames(np.stack([fac * dm.F[:, max(k, 0)] for k, fac in seq], axis=1))      # the preload step (k = -1): fac 0
    dT = dm.arrays.get("dT")
    dTs = None if dT is None else at_frames(np.stack([fac * dT[:, max(k, 0)] for k, fac in seq], axis=1))
    stop = r.get("stopped_at_time")
    seq = [seq[j] for j in step_of]                          # per frame: the load case of its step
    snames = [snames[j] if by_step or abs(t - ends[j]) <= 1e-9 * max(1.0, ends[j]) else f"{snames[j]} @ t = {t:g}"
              for j, t in zip(step_of.tolist(), times.tolist())]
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
    info = {"backend": "calculix", "dof": int(dm.ndof), "steps": [{"name": nm, "case": dm.case_names[k] if k >= 0 else None,
                                                                   "factor": f, "time_s": t}
                                                                  for nm, (k, f), t in zip(steps_names, steps_seq,
                                                                                           r["deck"]["step_end_times"])],
            "nlgeom": opts["nlgeom"], "plastic_materials": {nm: tables[i] for i, nm in enumerate(names) if tables[i]},
            "hardening": {nm: rules[i] for i, nm in enumerate(names) if rules[i]},
            "hyperelastic": {nm: mdata[nm]["hyperelastic"] for nm, x in zip(names, extras) if x[0]},
            "creep": {nm: {k: float(mdata[nm][f"creep_{k}"]) for k in "Anm"} for nm in creeping},
            "increments": r["log"]["steps"], "deck": {k: v for k, v in r["deck"].items() if k != "materials"},
            "ccx": {"exe": r["run"]["exe"], "version": r["run"]["version"], "seconds": r["run"]["seconds"],
                    "threads": r["run"]["threads"]},
            "times_s": {"total": round(time.perf_counter() - t0, 3)}, "equilibrium_tol": tol,
            "note": "U and RF from the .dat (7 significant digits), S and PEEQ / CEEQ from the .frd (6 significant digits)",
            **{k: v for k, v in dm.info.items() if k not in ("settings", "material_data")}}
    if keep_files:
        info["workdir"] = str(wd)
    if not by_step:
        info["frame_times"] = times.tolist()
    if r.get("reference_blocks"):
        info["reference_history"] = ccxnl.reference_history(r["reference_blocks"], dm.info.get("reference_points", []), n)
    if r.get("stop"):                                    # ccx stopped converging: the frames done, and why
        info["stopped"] = r["stop"]
        if "load_path" not in r:
            lc = r["stop"].get("last_converged", {})
            add_warnings(info, "FEAB", [f"CalculiX stopped converging at total time {lc.get('total_time', 0):g} (step "
                                        f"{lc.get('step', '?')}): {r['stop']['reading']}; the result has the frames before "
                                        "the stop (limit_load = 1 gives the last converged state)"])
    if "load_path" in r:
        info["load_path"] = r["load_path"]
        if stop is not None:
            j = int(step_of[-1])
            full = [s for s in steps_seq]
            prev = full[j - 1][1] if j > 0 and full[j - 1][0] == full[j][0] else 0.0
            info["limit_load_factor"] = float(prev + float(frac[-1]) * (full[j][1] - prev))
            info["limit_step"] = steps_names[j]
            add_warnings(info, "FEAB", [f"CalculiX stopped ({r['run']['incomplete']}): the limit load factor "
                                        f"{info['limit_load_factor']:.6g} of step {snames[-1]!r} (the last converged increment)"])
    if cp is not None:
        if cp.axial:
            info["bolts"] = _bolts(cp, r["U_all"], dm, snames, seq, r["anchors"], int(np.flatnonzero(step_of == 0)[-1]) if len(step_of) and step_of[0] == 0 else 0)
        if opts["nlgeom"] and (cp.axial or len(cp.rigid) < len(dm.info.get("reference_points", [])) or not cp.rigid):
            add_warnings(info, "FEAB", ["NLGEOM with constraint equations: " + (
                f"{len(cp.rigid)} rigid face(s) as *RIGID BODY (large rotations), the other equations and the bolts stay "
                "linear (small rotations)" if cp.rigid else "the rigid faces and the bolts stay linear (small rotations); "
                "setting rigid_faces = rigid_body writes the rigid faces as *RIGID BODY")])
        if cp.rigid:
            info["rigid_bodies"] = len(cp.rigid)
    if imp is not None:
        info["imperfection"] = {"amplitude_mm": float(np.linalg.norm(imp, axis=1).max()),
                                "mode": int(float(st["imperfection_mode"]))}
    if nlgeom_forced:
        info["nlgeom_forced"] = "; ".join(forced)
        add_warnings(info, "FEAB", forced)
    add_warnings(info, "FEAB", notes)
    add_warnings(info, "CalculiX", r["log"]["warnings"])
    creep = r["deck"]["creep_time_s"] > 0
    if (any(tables) or creep) and not r["peeq_read"]:
        add_warnings(info, "CalculiX", ["no PEEQ in the .frd output: the plastic and creep strains are shown as zero"])
    if creep and any(tables):
        info["inelastic_note"] = ("CalculiX gives one equivalent inelastic strain: PEEQ and CEEQ are the same field (in a "
                                  "material with plasticity and creep their sum)")
    S = r["S"]
    contact = None
    if r["deck"].get("contacts"):
        contact = r["contact_fields"]
        info["contacts"] = [{**c, "forces": {nm: f for nm, f in zip(snames, r["contact_forces"][c["name"]])}}
                            for c in r["deck"]["contacts"]]
        roots = [c for c in r["deck"]["contacts"] if c.get("weld_root")]
        if roots:
            info["weld_root_contact"] = {c["name"]: {"parts": c["weld_root"], "welds": c["welds"]} for c in roots}
        info["contact_status_codes"] = {"0": "open", "1": "slipping (or frictionless closed)", "2": "sticking"}
        if not r["contact_blocks_read"]:
            add_warnings(info, "CalculiX", ["no CONTACT block in the .frd output of a step: the contact fields are zero"])
    return NonlinearResults(snames, r["U"], S, von_mises(S), reactions, balance, info, dTs,
                            r["PEEQ"] if any(tables) or not creep else None, contact, r["PEEQ"] if creep else None)
