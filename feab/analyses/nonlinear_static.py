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
(not the FEAB recovery), no bolts / constraint equations (refused).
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
                                           "residual_tol": 1e-5, "equilibrium_tol": 1e-4, "threads": 0.0}
TEXT_SETTINGS = ("sequence",)
MATERIAL_DATA = True                        # the hardening data of the materials (dm.info["material_data"])
CONSTRAINTS = False                         # no bolts / constraint equations in the CalculiX deck yet
NLGEOM_FORCED = ("NLGEOM is on: kinematic and combined hardening run with NLGEOM in CalculiX 2.23 (without it the "
                 "stresses are wrong)")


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
    nlgeom_forced = ccxnl.needs_nlgeom(rules) and not st["nlgeom"]
    opts = {"nlgeom": bool(st["nlgeom"]) or nlgeom_forced, "dt0": float(st["initial_increment"]),
            "dt_min": float(st["min_increment"]), "dt_max": float(st["max_increment"]), "max_inc": int(st["max_increments"]),
            "residual_tol": float(st["residual_tol"]), "rules": rules}
    if not dm.fixed.any():
        raise DeckError("nonlinear_static needs a support")
    base = Path(workdir) if workdir else Path(os.environ.get("FEAB_CCX_WORKDIR") or tempfile.gettempdir())
    base.mkdir(parents=True, exist_ok=True)
    wd = Path(tempfile.mkdtemp(prefix="feab_ccx_nl_", dir=base))
    nthreads = int(threads or st["threads"] or 0)
    r = ccxnl.solve_nonlinear(dm, wd, seq, tables, keep_files=keep_files, deck_options=opts, threads=nthreads)
    n, ns = len(dm.nodes), len(seq)
    F = np.stack([fac * dm.F[:, k] for k, fac in seq], axis=1)
    dT = dm.arrays.get("dT")
    dTs = None if dT is None else np.stack([fac * dT[:, k] for k, fac in seq], axis=1)
    free = np.where(dm.fixed, -1, 0)
    RF = r["RF"].reshape(3 * n, ns)
    dms = dc.replace(dm, F=F, case_names=snames)
    # an unloaded step (factor 0) holds only the Newton residual and round-off: every step is judged on at least the
    # load scale of the largest step
    step_scale = np.abs(F).sum(axis=0) + np.abs((RF - F)[dm.fixed]).sum(axis=0)
    reactions, balance = reactions_and_balance(dms, RF, free, np.maximum(step_scale.max() - step_scale, 0.0))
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
