"""Nonlinear dynamics solved by CalculiX: implicit direct time integration (*DYNAMIC, the alpha method of Hilber, Hughes
and Taylor) with the material models, the large deformation and the contact of `nonlinear_static`.

FEAB builds the same DiscreteModel as for `transient` (mesh, supports, consistent nodal loads with their load-time
curves), writes ONE CalculiX job per load case (`feab.backends.calculix.dynamic`; the model part shared with
`nonlinear_static`) and reads the state at the output times.

Materials and nonlinearity as in `nonlinear_static`: elastic-plastic materials (`plastic_curve` or Re with `plastic_Et`;
isotropic, kinematic, combined hardening; a temperature table with an Re column scales the hardening tables to Re(T)),
hyperelastic materials, NLGEOM (setting `nlgeom`; forced on by kinematic / combined hardening and hyperelasticity),
contact pairs with Coulomb friction and compression-only supports (penalty K = 10 x the smallest E per mm), FE bolts
(a preloaded bolt: a static preload step first, its end is the state at t = 0, then the bolt elongation stays locked).

Loads over time: a load without a curve acts at full value from t = 0 (a step); a load with a `curve` (table, ramp, sine,
half_sine of the transient analyses) is a(t) x its value: the curve goes to the deck as an *AMPLITUDE table (exact for a
table and a ramp; a sine and a half sine sampled at 64 points per period / pulse). Gravity = an `acceleration` load.
The prescribed displacements and the temperature change of the case act from t = 0 (constant). Initial velocity: the
load feature `initial_velocity` of a case (parts or a selection) -> *INITIAL CONDITIONS, TYPE=VELOCITY; the body starts
undeformed. Damping: Rayleigh C = rayleigh_a M + rayleigh_b K (*DAMPING in every material) and the numerical damping of
the alpha method (`alpha` in [-1/3, 0]; 0 = the trapezoidal rule, no numerical damping).

Settings: `end_time` [s], `time_step` [s] (the first increment; with `fixed_increments` = 1 every increment, DIRECT),
`min_increment` / `max_increment` (automatic increments; 0 = time_step / 1000 and time_step), `max_increments`,
`output_interval` [s] (0 = every increment; automatic increments: CalculiX ends an increment at every output time,
fixed increments: a whole number of time steps), `alpha`, `rayleigh_a`, `rayleigh_b`, `nlgeom`, `plasticity`,
`residual_tol` (the residual criterion of the Newton iterations).

Results (`NonlinearDynamicResults` = `TransientResults` + stresses S, velocities V, PEEQ and the contact fields at the
output frames): frame 0 = t = 0 (rest or the initial velocity, or the end of the bolt preload), then every output
time; U and V from the .frd (6 significant digits), S and PEEQ the ccx nodal values. The probes and the max |u| come
from the frames (their curves have the output times as the axis, the acceleration of a probe is the central difference
of its velocity). info["energy"]: per case the kinetic and the internal energy of ccx (ELKE, ELSE of all solid elements;
the internal energy holds the plastic dissipation), the work of the loads (trapezoidal rule over the frames: a fine
output interval for an accurate balance) and the balance error; info["momentum_Ns"]: the momentum (row sums of the
consistent mass x V); info["reactions_N"]: the support reactions over the frames; info["contacts"]: the force of every
pair over the frames and its impulse.

Limits: one load case = one ccx job (the cases do not interact); a base acceleration history and temperature changes
over time are not written (refused); an initial velocity with preloaded bolts is refused; the energy balance does not
hold the contact penalty energy and the bolt springs; a run that stops (the increments no longer converge) keeps the
frames up to the stop with a warning.
"""
from __future__ import annotations

import dataclasses as dc
import os
import tempfile
import time
from pathlib import Path

import numpy as np

from feab.analyses._dynamics import SettingsError, curve_factor
from feab.discrete import DiscreteModel
from feab.kernel.recovery import von_mises
from feab.kernel.solver import add_warnings
from feab.post import TransientResults
from feab.model.units import G

PHYSICS = "structural"
EXCITATIONS = frozenset({"initial_velocity"})      # load features of a case that only this type uses
SETTINGS: dict[str, float | str | None] = {"end_time": None, "time_step": None, "output_interval": 0.0,
                                           "fixed_increments": 0.0, "min_increment": 0.0, "max_increment": 0.0,
                                           "max_increments": 100000.0, "alpha": -0.05, "rayleigh_a": 0.0,
                                           "rayleigh_b": 0.0, "nlgeom": 0.0, "plasticity": 1.0, "residual_tol": 1e-5,
                                           "threads": 0.0}
MATERIAL_DATA = True                        # the hardening data of the materials (dm.info["material_data"])
CONSTRAINTS = True                          # bolts and constraint equations: *EQUATION + mode springs in the deck
CONTACTS = True                             # contact pairs and compression-only supports
PROBES = True                               # the probe curves over the output frames
HEX20 = True                                # the deck writes C3D20R / C3D20 / C3D15 of a hex20 mesh
TEMPERATURE_FIELD = True                    # temperature-dependent materials: *ELASTIC / *EXPANSION / *PLASTIC per temperature
CURVE_POINTS = 64                           # amplitude points per period of a sine / per pulse of a half sine


@dc.dataclass
class NonlinearDynamicResults(TransientResults):
    """`TransientResults` (U, von Mises at the output frames, max |u| per frame) + the ccx stresses, velocities, PEEQ
    and contact fields at the frames."""

    S: np.ndarray | None = None                 # (n, 6, nf, nc) MPa
    V: np.ndarray | None = None                 # (n, 3, nf, nc) mm/s
    peeq: np.ndarray | None = None              # (n, nf, nc)
    contact: dict = dc.field(default_factory=dict)   # name -> (n, nf, nc): contact_pressure, _opening, _slip, _shear, _status
    DICTS = {"contact": "ct_"}

    def summary(self) -> dict:
        out = super().summary()
        for k, name in enumerate(self.case_names):
            c = out["cases"][name]
            if self.peeq is not None:
                c["max_peeq"] = float(self.peeq[:, :, k].max()) if self.peeq.size else 0.0
                c["final_max_peeq"] = float(self.peeq[:, -1, k].max()) if self.peeq.size else 0.0
            if self.V is not None:
                vm = np.linalg.norm(self.V[:, :, :, k], axis=1)
                c["max_velocity_mm_s"] = float(vm.max()) if vm.size else 0.0
            if self.contact:
                c["max_contact_pressure_MPa"] = float(self.contact["contact_pressure"][:, :, k].max())
            en = (self.info.get("energy") or {}).get(name)
            if en:
                c["energy_balance_error"] = en.get("balance_error")
        return out


Results = NonlinearDynamicResults


def amplitude_table(curve: dict, end_time: float) -> np.ndarray:
    """(k, 2) table (step time, factor) of a load-time curve over 0 ... end_time for a CalculiX *AMPLITUDE: the points of
    a table (of every period, with a point just before the next one), the corners of a ramp (exact), a sine / half sine at CURVE_POINTS per period / pulse (and a point just after
    the end of a sine of finite duration: the jump to 0)."""
    shape = curve.get("shape", "table")
    s0, d = float(curve.get("start", 0.0)), float(curve.get("duration", 0.0))
    T = float(end_time)
    ts = [0.0, T]
    if shape == "table":
        p = float(curve.get("period") or 0.0)
        starts = p * np.arange(int(np.ceil(T / p)) + 1) if p else np.zeros(1)
        ts += [float(s + q[0]) for s in starts for q in curve["points"]] + [float(s - 1e-9 * T) for s in starts[1:]]
    elif shape == "ramp":
        ts += [s0, s0 + d]
    elif shape == "half_sine":
        ts += list(np.linspace(s0, s0 + d, CURVE_POINTS + 1))
    elif shape == "sine":
        f = float(curve["frequency"])
        stop = min(s0 + d, T) if d > 0 else T
        if stop > s0:
            ts += list(np.linspace(s0, stop, max(int(np.ceil((stop - s0) * f * CURVE_POINTS)), 1) + 1))
        if d > 0:
            ts.append(s0 + d + 1e-9 * max(T, 1e-300))
    t = np.unique(np.clip(np.asarray(ts, float), 0.0, T))
    return np.column_stack([t, [curve_factor(curve, float(x)) for x in t]])


def case_loads(dm: DiscreteModel, k: int, end_time: float) -> list[tuple[np.ndarray, np.ndarray | None]]:
    """The loads of case k for `dynamic.load_cards`: the loads without a curve (one vector, no amplitude) and every load
    with a curve (its vector and `amplitude_table`)."""
    a = dm.arrays
    if "curve_F" not in a:
        return [(dm.F[:, k], None)]
    out = [(np.asarray(a["F_step"], float)[:, k], None)]
    for i, (c, curve) in enumerate(zip(a["curve_case"], dm.info["curves"])):
        if int(c) == k:
            out.append((np.asarray(a["curve_F"], float)[:, i], amplitude_table(curve, end_time)))
    return out


def initial_velocity(dm: DiscreteModel, name: str) -> np.ndarray | None:
    """(n, 3) velocity at t = 0 of case `name` (its `initial_velocity` features; a later one replaces an earlier one at
    a node), None without one. Another excitation (a base acceleration history) is refused."""
    v = None
    for e in (dm.info.get("excitation") or {}).get(name, []):
        if e["kind"] != "initial_velocity":
            raise SettingsError(f"case {name!r}: a {e['kind']} excitation is not written to the CalculiX dynamics (use the "
                                "transient analysis)")
        if v is None:
            v = np.zeros((len(dm.nodes), 3))
        v[np.asarray(e["nodes"], np.int64)] = np.asarray(e["v"], float)
    return v


def settings(dm: DiscreteModel) -> dict:
    """The settings checked and completed: the increments, the output (`output_times` or `output_every`)."""
    s = {**SETTINGS, **dm.info.get("settings", {})}
    missing = [k for k, v in s.items() if v is None]
    if missing:
        raise SettingsError(f"nonlinear_dynamic needs the setting(s) {', '.join(missing)}")
    T, dt = float(s["end_time"]), float(s["time_step"])
    if not (T > 0 and dt > 0 and dt <= T):
        raise SettingsError("end_time and time_step must be positive, time_step at most end_time")
    if float(s["rayleigh_a"]) < 0 or float(s["rayleigh_b"]) < 0:
        raise SettingsError("Rayleigh damping coefficients must not be negative")
    if float(dm.density.min(initial=1.0)) <= 0:
        raise SettingsError("every material needs a density for a dynamic analysis")
    direct = bool(float(s["fixed_increments"]))
    interval = float(s["output_interval"])
    dt_min = float(s["min_increment"]) or dt / 1000.0
    dt_max = float(s["max_increment"]) or dt
    if interval < 0:
        raise SettingsError("output_interval must not be negative (0 = every increment)")
    out = {"end_time": T, "dt0": dt, "dt_min": min(dt_min, dt), "dt_max": max(dt_max, dt), "direct": direct,
           "max_inc": int(float(s["max_increments"])), "alpha": float(s["alpha"]), "residual_tol": float(s["residual_tol"])}
    if direct:
        nsteps = T / dt
        if abs(nsteps - round(nsteps)) > 1e-6 * nsteps:
            raise SettingsError(f"fixed increments: end_time {T:g} s is not a whole number of time steps {dt:g} s")
        every = 1 if interval == 0 else interval / dt
        if abs(every - round(every)) > 1e-6 * every or round(every) < 1:
            raise SettingsError(f"fixed increments: output_interval {interval:g} s is not a whole number of time steps {dt:g} s")
        out.update(output_times=None, output_every=int(round(every)), max_inc=max(out["max_inc"], int(round(nsteps)) + 1))
    elif interval > 0:
        m = int(np.floor(T / interval * (1 + 1e-9)))
        pts = interval * np.arange(1, m + 1)
        if not len(pts) or pts[-1] < T * (1 - 1e-9):
            pts = np.append(pts, T)
        out.update(output_times=pts, output_every=1)
    else:
        out.update(output_times=None, output_every=1)
    damp = (float(s["rayleigh_a"]), float(s["rayleigh_b"]))
    out["damping"] = damp if any(damp) else None
    return out | {"_raw": s}


def nodal_mass(dm: DiscreteModel) -> np.ndarray:
    """(n,) row sums of the consistent mass (rho dV shared by the shape functions): exact for the momentum and the kinetic
    energy of a rigid translation."""
    from feab.kernel.integrate import body_force
    el = dm.arrays["cells"] if "cells" in dm.arrays else dm.tets
    return body_force(dm.nodes, el, dm.density, np.array([1.0, 0.0, 0.0])).reshape(-1, 3)[:, 0]


def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0,
          workdir: str | Path | None = None, keep_files: bool = False) -> NonlinearDynamicResults:
    from feab.analyses.nonlinear_static import NLGEOM_FORCED, NLGEOM_HYPER, material_models
    from feab.backends.calculix import dynamic as ccxdyn
    from feab.backends.calculix import nonlinear as ccxnl
    from feab.backends.calculix.deck import DeckError
    t0 = time.perf_counter()
    s = settings(dm)
    st = s.pop("_raw")
    if "dT_curve" in dm.arrays or dm.info.get("dT_follow_cases"):
        raise DeckError("temperature changes over time (a curve, a transient heat history) are not written to the CalculiX "
                        "dynamics yet: the temperature change of a case acts from t = 0")
    if not dm.supported and not any(c.get("ground") for c in dm.info.get("contacts") or []) \
            and not any(e["kind"] == "initial_velocity" for v in (dm.info.get("excitation") or {}).values() for e in v):
        raise DeckError("nonlinear_dynamic needs a support, a compression-only support or an initial velocity")
    names, mdata, tables, rules, extras, notes = material_models(dm, bool(float(st["plasticity"])))
    if any(x[1] for x in extras):
        notes.append("creep (creep_A) is not part of the dynamics: the materials creep only in nonlinear_static")
        extras = [(h, "") for h, _ in extras]
    forced = [m for m, on in ((NLGEOM_FORCED, ccxnl.needs_nlgeom(rules)), (NLGEOM_HYPER, any(x[0] for x in extras))) if on]
    nlgeom_forced = bool(forced) and not float(st["nlgeom"])
    opts = {**s, "nlgeom": bool(float(st["nlgeom"])) or nlgeom_forced, "rules": rules, "extras": extras}
    base = Path(workdir) if workdir else Path(os.environ.get("FEAB_CCX_WORKDIR") or tempfile.gettempdir())
    base.mkdir(parents=True, exist_ok=True)
    nthreads = int(threads or float(st["threads"]) or 0)
    n, nc = len(dm.nodes), len(dm.case_names)
    mass = nodal_mass(dm)
    runs, kept = [], []
    for k, name in enumerate(dm.case_names):
        v0 = initial_velocity(dm, name)
        wd = Path(tempfile.mkdtemp(prefix="feab_ccx_dyn_", dir=base))
        r = ccxdyn.solve_dynamic(dm, wd, k, case_loads(dm, k, s["end_time"]), tables, title=name, keep_files=keep_files,
                                 deck_options={**opts, "velocity": v0}, threads=nthreads)
        runs.append(r)
        if keep_files:
            kept.append(str(wd))
    nf = min(len(r["times"]) for r in runs)
    times = runs[0]["times"][:nf]
    if any(len(r["times"]) != nf or not np.allclose(r["times"][:nf], times, rtol=1e-6, atol=1e-12 * s["end_time"])
           for r in runs):
        if any(not np.allclose(r["times"][:nf], times, rtol=1e-6, atol=1e-12 * s["end_time"]) for r in runs):
            raise SettingsError("the load cases have different output times (automatic increments with output_interval 0): "
                                "give an output_interval or fixed increments")
    U = np.stack([r["U"][:, :, :nf] for r in runs], axis=3)
    V = np.stack([r["V"][:, :, :nf] for r in runs], axis=3)
    S = np.stack([r["S"][:, :, :nf] for r in runs], axis=3)
    PE = np.stack([r["PEEQ"][:, :nf] for r in runs], axis=2)
    vm = von_mises(S.reshape(n, 6, nf * nc)).reshape(n, nf, nc)
    umax = np.linalg.norm(U, axis=1).max(axis=0)                          # (nf, nc)
    info: dict = {"backend": "calculix", "dof": int(dm.ndof), "method": f"implicit HHT-alpha in CalculiX (alpha {s['alpha']:g}, "
                  f"{'fixed' if s['direct'] else 'automatic'} increments)", "end_time_s": s["end_time"],
                  "time_step_s": s["dt0"], "output": "every increment" if s["output_times"] is None and s["output_every"] == 1
                  else (f"every {s['output_every']} increments" if s["output_times"] is None else f"{len(s['output_times'])} time points"),
                  "nlgeom": opts["nlgeom"], "rayleigh": s["damping"], "frames": int(nf),
                  "plastic_materials": {nm: tables[i] for i, nm in enumerate(names) if tables[i]},
                  "hardening": {nm: rules[i] for i, nm in enumerate(names) if rules[i]},
                  "hyperelastic": {nm: mdata[nm]["hyperelastic"] for nm, x in zip(names, extras) if x[0]},
                  "increments": {nm: r["log"]["steps"] for nm, r in zip(dm.case_names, runs)},
                  "deck": {k: v for k, v in runs[0]["deck"].items() if k != "materials"},
                  "ccx": {"exe": runs[0]["run"]["exe"], "version": runs[0]["run"]["version"],
                          "seconds": round(sum(r["run"]["seconds"] for r in runs), 3), "threads": runs[0]["run"]["threads"]},
                  "note": "U, V, S and PEEQ from the .frd (6 significant digits); energies, reactions and contact forces from the .dat",
                  **{k: v for k, v in dm.info.items() if k not in ("settings", "material_data", "excitation")}}
    if kept:
        info["workdir"] = kept
    energy, momentum, reactions, bolts = {}, {}, {}, {}
    for k, (name, r) in enumerate(zip(dm.case_names, runs)):
        energy[name] = _energy(dm, k, r, nf, s["end_time"], mass)
        momentum[name] = [[float(x) for x in mass @ V[:, :, j, k]] for j in range(nf)]
        reactions[name] = _reactions(dm, r, times, n, case_loads(dm, k, s["end_time"]))
        if r["plan"] is not None and r["plan"].axial:
            bolts[name] = _bolts(dm, r, times)
        if r["stopped_at"] is not None:
            add_warnings(info, "FEAB", [f"case {name!r}: CalculiX stopped at t = {r['stopped_at']:.6g} s "
                                        f"({r['run']['incomplete']}); the frames end there"])
        add_warnings(info, "CalculiX", r["log"]["warnings"])
        if not r["peeq_read"]:
            add_warnings(info, "CalculiX", [f"case {name!r}: no PEEQ in the .frd output: the plastic strains are shown as zero"])
    if nf < max(len(r["times"]) for r in runs):
        add_warnings(info, "FEAB", [f"the cases are cut to their common {nf} frames (a case stopped earlier)"])
    if bolts:
        info["bolts"] = bolts
    info.update(energy=energy, momentum_Ns=momentum, reactions_N=reactions,
                energy_note="balance_error = max |kinetic + internal - kinetic(0) - work| / max(work, kinetic(0), internal); "
                            "the work of the loads by the trapezoidal rule over the frames")
    contact = {}
    if runs[0]["deck"].get("contacts"):
        contact = {key: np.stack([r["contact_fields"][key][:, :nf] for r in runs], axis=2)
                   for key in runs[0]["contact_fields"]}
        info["contacts"] = []
        for c in runs[0]["deck"]["contacts"]:
            per = {}
            for name, r in zip(dm.case_names, runs):
                rows = r["contact_forces"][c["name"]][:nf]
                Fv = np.array([x["force_N"] for x in rows])
                per[name] = {"time_s": [float(t) for t in times], "force_N": Fv.tolist(),
                             "normal_N": [x["normal_N"] for x in rows],
                             "impulse_Ns": [float(x) for x in _trapz(Fv, times)] if nf > 1 else [0.0] * 3}
            info["contacts"].append({**c, "forces": per})
        info["contact_status_codes"] = {"0": "open", "1": "slipping (or frictionless closed)", "2": "sticking"}
    if nlgeom_forced:
        info["nlgeom_forced"] = "; ".join(forced)
        add_warnings(info, "FEAB", forced)
    add_warnings(info, "FEAB", notes)
    if runs[0]["plan"] is not None and opts["nlgeom"]:
        add_warnings(info, "FEAB", ["NLGEOM with constraint equations: the rigid faces and the bolts stay linear (small rotations)"])
    if runs[0]["plan"] is not None and runs[0]["plan"].axial:
        add_warnings(info, "FEAB", ["the bolt beams are springs without mass in the CalculiX dynamics"])
    probes = _probes(dm, U, V, S, times)
    info["times_s"] = {"total": round(time.perf_counter() - t0, 3)}
    E = np.array([[energy[nm]["total"][j] for nm in dm.case_names] for j in range(nf)])
    return NonlinearDynamicResults(list(dm.case_names), times, U, vm, times.copy(), umax, E, info, accel_g=None,
                                   probes=probes, S=S, V=V, peeq=PE if any(tables) else None, contact=contact)


def _energy(dm: DiscreteModel, k: int, r: dict, nf: int, T: float, mass: np.ndarray) -> dict:
    """Kinetic and internal energy of ccx, the work of the loads over the frames (trapezoidal rule: the load at the frame
    times from the amplitude tables) and the balance kinetic + internal - kinetic(0) - work [N mm]."""
    t = r["times"][:nf]
    U = r["U"][:, :, :nf].reshape(-1, nf)
    loads = case_loads(dm, k, T)
    F = np.zeros((U.shape[0], nf))
    for f, tab in loads:
        a = np.ones(nf) if tab is None else np.interp(t, tab[:, 0], tab[:, 1])
        F += np.outer(np.asarray(f, float), a)
    free = ~dm.fixed
    dU = np.diff(U, axis=1)
    W = np.concatenate([[0.0], np.cumsum(0.5 * np.einsum("ij,ij->j", (F[:, 1:] + F[:, :-1])[free], dU[free]))])
    v0 = r["V"][:, :, 0]
    ke0 = 0.5 * float(np.einsum("i,ij,ij->", mass, v0, v0))
    kin, internal = r["energy"]["kinetic"][:nf].copy(), r["energy"]["internal"][:nf].copy()
    kin[0], internal[0] = ke0, (internal[0] if np.isfinite(internal[0]) else 0.0)
    total = kin + internal - W
    scale = max(float(np.nanmax(np.abs(W))), ke0, float(np.nanmax(internal)), 1e-300)
    bal = np.abs(total - total[0])
    return {"time_s": [float(x) for x in t], "kinetic": _list(kin), "internal": _list(internal), "external_work": _list(W),
            "total": _list(total), "balance_error": float(np.nanmax(bal[1:]) / scale) if nf > 1 and np.isfinite(bal[1:]).any() else 0.0}


def _trapz(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Trapezoidal integral of y (nf, ...) over x (nf,)."""
    return (0.5 * (y[1:] + y[:-1]) * np.diff(x).reshape(-1, *([1] * (y.ndim - 1)))).sum(axis=0)


def _list(a) -> list:
    return [None if not np.isfinite(x) else float(x) for x in a]


def _reactions(dm: DiscreteModel, r: dict, times: np.ndarray, n: int, loads: list) -> dict:
    """{support: [[Fx, Fy, Fz] per frame]} from RF of the supported nodes (frame 0: no print, zero). The RF of CalculiX is
    the force of the elements; the loads that act on the held DOFs themselves (`loads` = `case_loads`) go into the support
    too: reaction = RF - F(t)."""
    from feab.backends.calculix import frd
    out = {lab: [[0.0, 0.0, 0.0] for _ in times] for lab in dm.support_dofs}
    for j, blk in enumerate(r["RF"][:len(times)]):
        if blk is None:
            continue
        R = frd.nodal(blk, n, 3).ravel()
        for F, table in loads:
            R = R - F[:3 * n] * (1.0 if table is None else np.interp(times[j], table[:, 0], table[:, 1]))
        for lab, dofs in dm.support_dofs.items():
            v = np.zeros(3)
            np.add.at(v, dofs % 3, R[dofs])
            out[lab][j] = [float(x) for x in v]
    return out


def _bolts(dm: DiscreteModel, r: dict, times: np.ndarray) -> dict:
    """{bolt: {'time_s', 'F_axial', 'F_shear', 'M_bending', 'M_torsion' per frame (N, N mm)}} of the FE bolts: the
    section forces of the bolt beams from the displacements of all the deck DOFs (`constraints.bolt_forces`; frame 0 =
    the end of the preload step)."""
    from feab.analyses.static import _bolt_forces
    from feab.backends.calculix import constraints as ccxcon
    cp = r["plan"]
    nf = len(times)
    fl, _ = ccxcon.bolt_forces(cp, r["U_all"][:, :nf])
    beams = dm.info.get("constraints", {}).get("beams", [])
    names = [(m.get("name") or f"Bolt {i + 1}") for i, m in enumerate(beams)] or [f"Bolt {i + 1}" for i in range(len(fl))]
    out = {}
    for i, nm in enumerate(names[:len(fl)]):
        rows = [_bolt_forces(fl[i, :, j]) for j in range(nf)]
        out[nm] = {"time_s": [float(t) for t in times], **{k: [x[k] for x in rows] for k in rows[0]}}
    return out


def _probes(dm: DiscreteModel, U, V, S, times: np.ndarray) -> dict:
    """The probe curves over the frames: displacement, acceleration (central difference of the velocity) [g], stress
    (interpolated ccx nodal stresses) and the von Mises stress of the interpolated tensor."""
    from feab.post.probes import Probes
    pr = Probes.of(dm)
    if pr is None:
        return {}
    n, _, nf, nc = U.shape
    pu = pr.vectors(U.reshape(3 * n, nf, nc))                          # (np, 3, nf, nc)
    pv = pr.vectors(V.reshape(3 * n, nf, nc))
    pa = np.gradient(pv, times, axis=2) / G if nf > 1 else np.full_like(pv, np.nan)
    ps = pr.nodal(S)                                                   # (np, 6, nf, nc)
    arrays = {"u_mm": np.moveaxis(pu, 2, 1), "acc_g": np.moveaxis(pa, 2, 1), "S_MPa": np.moveaxis(ps, 2, 1)}
    arrays["von_mises_MPa"] = von_mises(arrays["S_MPa"], axis=2)
    return pr.collect(arrays)
