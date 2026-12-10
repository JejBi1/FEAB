"""Nonlinear dynamics in CalculiX: implicit direct integration `*DYNAMIC` (the alpha method of Hilber, Hughes and Taylor)
with everything the nonlinear statics deck holds (`nonlinear.model_part`: plasticity with its temperature tables,
hyperelasticity, NLGEOM, contact pairs with friction, FE bolts and rigid faces). ONE ccx job per load case.

Deck (after the model part of `nonlinear.model_part`, `*DAMPING, ALPHA, BETA` in every material = Rayleigh damping
C = alpha M + beta K):
- `*INITIAL CONDITIONS, TYPE=VELOCITY` (node, DOF, value) of the initial velocity field (a drop, an impact);
- `*AMPLITUDE` tables of the load-time curves (step time, linear between the points): every loaded DOF gets ONE *CLOAD
  (ccx replaces a second *CLOAD of the same node and direction in a step): a DOF loaded by one vector takes the amplitude
  of its curve, a DOF loaded by several vectors with curves takes an amplitude of its own, the sum of the tables on the
  union of their times (exact: the tables are linear between their points) - DOFs with the same mix share it. A load
  without a curve acts from t = 0 at full value (the default of *DYNAMIC: a step, measured);
- the bolt preload (preloaded FE bolts): a `*STATIC` step first (the preload alone, as in nonlinear statics), then the
  dynamic step with the bolt elongation locked (`constraints.step_cards`); the end of the preload step is the state at
  t = 0; the added nodes of the constraints (set NXTRA) get a `*NODE PRINT` U in both steps (the .frd leaves out the
  nodes of no element), for the bolt forces of every frame;
- `*STEP, INC=n[, NLGEOM]` + `*DYNAMIC, ALPHA=a[, DIRECT]` (initial increment, end time, minimum, maximum increment;
  DIRECT = fixed increments) + `*CONTROLS` (the residual criterion); the prescribed displacements, the temperature
  change of the case and the loads act from t = 0;
- outputs at the output times: `*TIME POINTS` with automatic increments (ccx then ends an increment at every point), or
  `FREQUENCY=k` with fixed increments (ccx refuses TIME POINTS with DIRECT); the frequency / time points of ccx hold for
  every output request of the step: `*NODE FILE` U, V, `*EL FILE` S [, PEEQ], `*CONTACT FILE` CDIS, CSTR (.frd), `*NODE
  PRINT` RF of the supported nodes, `*EL PRINT, TOTALS=ONLY` ELSE, ELKE of all solid elements (internal and kinetic
  energy) and `*CONTACT PRINT` CF of every pair (.dat).

User text (case and material names) only in comment lines through `deck.text`.
"""
from __future__ import annotations

import re
import shutil
from pathlib import Path

import numpy as np

from feab.backends import groups
from feab.backends.calculix import constraints as ccxcon
from feab.backends.calculix import deck, frd
from feab.backends.calculix import nonlinear as ccxnl
from feab.backends.calculix.check import CCX_TO_FEAB_S, prepare
from feab.backends.calculix.deck import REAL, DeckError, _f, _lines
from feab.backends.calculix.run import run_ccx
from feab.discrete import DiscreteModel

JOB = ccxnl.JOB                              # the file names that `nonlinear.contact_results` reads
PRELOAD_SHARE = 1e-6                        # step time of the bolt preload step / end_time: the dynamic step starts at
                                            # this total time, a shift below the printed digits of the output times


def _amp_card(name: str, table: np.ndarray) -> str:
    return f"*AMPLITUDE, NAME={name}\n" + _lines("%s, %s", ((_f(t), _f(a)) for t, a in table))


def load_cards(loads: list[tuple[np.ndarray, np.ndarray | None]], op: str = "") -> tuple[str, str, int]:
    """(*AMPLITUDE cards, *CLOAD cards, number of amplitudes) of the loads of a case: [(nodal vector (3n,), amplitude
    table (k, 2) of (step time, factor) or None = full value from t = 0)]. Every loaded DOF gets ONE *CLOAD line (see
    the module text); `op` goes on the first *CLOAD card (', OP=NEW' after a preload step)."""
    if not loads:
        return "", f"*CLOAD{op}\n1, 1, {_f(0.0)}\n", 0
    V = np.stack([np.asarray(f, float) for f, _ in loads], axis=1)          # (3n, m)
    tabs = [None if t is None else np.asarray(t, float) for _, t in loads]
    rows = np.nonzero(np.any(V != 0.0, axis=1))[0]
    curved = np.array([t is not None for t in tabs])
    plain_cl, amp_cards, curve_cl = [], [], {}
    names: dict = {}
    if len(rows):
        C = V[rows]
        has_curve = (C[:, curved] != 0.0).any(axis=1) if curved.any() else np.zeros(len(rows), bool)
        plain_cl = list(zip(rows[~has_curve].tolist(), C[~has_curve].sum(axis=1).tolist()))  # no curve: one value, no amplitude
        cr, CC = rows[has_curve], C[has_curve]
        if len(cr):
            big = np.abs(CC).argmax(axis=1)
            val = CC[np.arange(len(cr)), big]
            norm = np.round(CC / val[:, None], 12)                               # the mix of the vectors of the DOF
            uniq, inv = np.unique(norm, axis=0, return_inverse=True)
            for g, w in enumerate(uniq):
                nz = np.nonzero(w)[0]
                if len(nz) == 1 and tabs[nz[0]] is not None and w[nz[0]] == 1.0:  # one curve: its own amplitude
                    key = ("curve", int(nz[0]))
                    table = tabs[nz[0]]
                else:                                                             # a mix: the sum on the union of times
                    key = ("mix", g)
                    ts = np.unique(np.concatenate([tabs[j][:, 0] for j in nz if tabs[j] is not None]))
                    table = np.column_stack([ts, sum(w[j] * (np.interp(ts, tabs[j][:, 0], tabs[j][:, 1])
                                                             if tabs[j] is not None else np.ones_like(ts)) for j in nz)])
                if key not in names:
                    names[key] = f"A{len(names) + 1}"
                    amp_cards.append(_amp_card(names[key], table))
                curve_cl.setdefault(names[key], []).extend((int(d), float(x)) for d, x in zip(cr[inv.ravel() == g],
                                                                                             val[inv.ravel() == g]))
    first = f"*CLOAD{op}\n" + (_lines(f"%d, %d, {REAL}", ((d // 3 + 1, d % 3 + 1, v) for d, v in plain_cl)) if plain_cl
                               else f"1, 1, {_f(0.0)}\n")
    rest = "".join(f"*CLOAD, AMPLITUDE={nm}\n" + _lines("%d, %d, %s", ((d // 3 + 1, d % 3 + 1, _f(v)) for d, v in cl))
                   for nm, cl in curve_cl.items())
    return "".join(amp_cards), first + rest, len(names)


def _points(times: np.ndarray) -> str:
    t = [_f(x) for x in times]
    return "".join(", ".join(t[i:i + 8]) + "\n" for i in range(0, len(t), 8))


def write_dynamic_deck(dm: DiscreteModel, path: str | Path, case: int, loads: list, tables: list, *, end_time: float,
                       dt0: float, dt_min: float, dt_max: float, direct: bool = False, max_inc: int = 100000,
                       alpha: float = -0.05, output_times: np.ndarray | None = None, output_every: int = 1,
                       residual_tol: float = 1e-5, nlgeom: bool = False, rules: list | None = None,
                       extras: list | None = None, damping: tuple[float, float] | None = None,
                       velocity: np.ndarray | None = None, title: str = "") -> dict:
    """Write the deck of load case `case`: `loads` = [(vector (3n,), amplitude table or None)] (`load_cards`), `tables`,
    `rules`, `extras` as in `nonlinear.write_nonlinear_deck`, `velocity` (n, 3) the initial velocity [mm/s] (None = at
    rest), `damping` = Rayleigh (alpha [1/s], beta [s]). Output at `output_times` (automatic increments: *TIME POINTS)
    or every `output_every` increments (direct: fixed increments dt0). Returns what was written."""
    deck.check_model(dm, constraints=True)
    rules, extras = list(rules or []), list(extras or [])
    ccxnl.check_options(nlgeom, rules, extras)
    if not end_time > 0:
        raise DeckError("end_time must be positive")
    if not 0 < dt_min <= dt0 <= dt_max <= end_time:
        raise DeckError("increments: 0 < min_increment <= time_step <= max_increment <= end_time is required")
    if not -1.0 / 3.0 - 1e-12 <= alpha <= 0.0:
        raise DeckError("alpha (HHT) must be between -1/3 and 0")
    if max_inc < 1:
        raise DeckError("max_increments must be at least 1")
    if not 0 < residual_tol < 0.1:
        raise DeckError("residual_tol must be between 0 and 0.1")
    if direct and output_times is not None:
        raise DeckError("fixed increments (DIRECT) write every output_every increments, not at time points")
    dT = dm.arrays.get("dT")
    mp = ccxnl.model_part(dm, tables, title=title, rules=rules, extras=extras, default_title="FEAB nonlinear dynamic model",
                          damping=damping)
    out, cp, pairs, grounds = mp["cards"], mp["plan"], mp["pairs"], mp["grounds"]
    preload = bool(cp is not None and cp.preloaded)
    n = len(dm.nodes)
    ng = len(groups(dm))
    out.append("*ELSET, ELSET=EALL\n" + _points_names([f"EG{i + 1}" for i in range(ng)]))
    fixed = np.nonzero(dm.fixed)[0]
    sup = np.unique(fixed // 3)
    if len(sup):
        out.append("*NSET, NSET=NSUP\n" + _lines("%d", (sup + 1)[:, None]))
    # the added nodes of the constraints (bolt beam ends, ...): the .frd leaves out the nodes of no element (measured),
    # their displacements (for the bolt forces) come from a *NODE PRINT
    xtra = "*NODE PRINT, NSET=NXTRA{}\nU\n" if cp is not None and cp.n_nodes else ""
    if xtra:
        out.append(f"*NSET, NSET=NXTRA, GENERATE\n{n + 1}, {n + cp.n_nodes}, 1\n")
    v0 = None if velocity is None else np.asarray(velocity, float).reshape(n, 3)
    if v0 is not None and np.any(v0):
        if preload:
            raise DeckError("an initial velocity with preloaded bolts is not written yet (the preload step is static)")
        nz = np.argwhere(v0 != 0.0)
        out.append("*INITIAL CONDITIONS, TYPE=VELOCITY\n" + _lines(f"%d, %d, {REAL}", zip(*(nz + 1).T.tolist(), v0[v0 != 0.0].tolist())))
    amps, cloads, n_amp = load_cards(loads, ", OP=NEW" if preload else "")
    out.append(amps)
    nl = ", NLGEOM" if nlgeom else ""
    el_vars = "S, PEEQ" if any(tables) else "S"
    controls = ccxnl.controls_card(residual_tol)
    if preload:                                   # the preload alone, static; its end = the state at t = 0
        tp = PRELOAD_SHARE * end_time
        out.append("** step 1: the bolt preload\n"
                   f"*STEP, INC=100{nl}\n*STATIC\n{_f(0.1 * tp)}, {_f(tp)}, {_f(1e-5 * tp)}, {_f(tp)}\n" + controls
                   + deck.load_cards(dm, case, "", dT, 0.0) + ("*BOUNDARY\n" + "".join(grounds) if grounds else "")
                   + ccxcon.step_cards(cp, 0.0, True, True, None)
                   # ccx 2.23: an energy output must be requested in the first step already (measured: "energy output
                   # requests ... must be specified in the first step"), and *EL PRINT TOTALS in a static step with the
                   # bolt springs crashes it (measured): ENER in the .frd
                   + f"*NODE FILE, FREQUENCY=99999\nU\n*EL FILE, FREQUENCY=99999\n{el_vars}, ENER\n"
                   + xtra.format(", FREQUENCY=99999") + "*END STEP\n")
    if output_times is not None:
        times = np.asarray(output_times, float)
        out.append("*TIME POINTS, NAME=TOUT\n" + _points(times))
        sched = ", TIME POINTS=TOUT"
    else:
        sched = f", FREQUENCY={int(output_every)}"
    op = ", OP=NEW" if preload else ""
    outputs = f"*NODE FILE{sched}\nU, V\n*EL FILE{sched}\n{el_vars}\n" + xtra.format(sched)
    if len(sup):
        outputs += f"*NODE PRINT, NSET=NSUP{sched}\nRF\n"
    outputs += f"*EL PRINT, ELSET=EALL{sched}, TOTALS=ONLY\nELSE, ELKE\n"
    if pairs:
        outputs += f"*CONTACT FILE{sched}\nCDIS, CSTR\n" + "".join(
            f"*CONTACT PRINT, SLAVE=CS{i}, MASTER=CM{i}{sched}\nCF\n" for i in range(1, len(pairs) + 1))
    j = 2 if preload else 1
    out.append(f"** step {j}: load case {deck.text(dm.case_names[case])}, dynamic\n"
               f"*STEP, INC={int(max_inc)}{nl}\n*DYNAMIC, ALPHA={_f(alpha)}{', DIRECT' if direct else ''}\n"
               f"{_f(dt0)}, {_f(end_time)}, {_f(dt_min)}, {_f(dt_max)}\n" + controls
               + deck.boundary_card(fixed, dm.g[fixed], op) + cloads
               + (deck.temperature_card(dm, dT[:, case]) if dT is not None else "")
               + ("*BOUNDARY\n" + "".join(grounds) if grounds else "")
               + (ccxcon.step_cards(cp, 1.0, False, not preload, None) if cp is not None else "")
               + outputs + "*END STEP\n")
    Path(path).write_text("".join(out), encoding="ascii", newline="\n")
    return {"procedure": "nonlinear_dynamic", "nodes": n, "elements": deck.n_elements(dm), "materials": mp["materials"],
            "boundary_dofs": int(len(fixed)), "nlgeom": bool(nlgeom), "thermal": dT is not None, "contacts": pairs,
            "amplitudes": n_amp, "preload_step": preload, "start_time": PRELOAD_SHARE * end_time if preload else 0.0,
            "direct": bool(direct), "alpha": float(alpha), "damping": None if damping is None else list(damping),
            "initial_velocity": v0 is not None and bool(np.any(v0)),
            "constraints": None if cp is None else {"extra_nodes": int(cp.con.n_extra), "equations": int(len(cp.con.dep)),
                                                    "bolts": len(cp.axial), "added_nodes": int(cp.n_nodes)}, "_plan": cp}


def _points_names(names: list[str]) -> str:
    return "".join(", ".join(names[i:i + 8]) + "\n" for i in range(0, len(names), 8))


_ENERGY = re.compile(r"total (internal|kinetic) energy for set \S+ and time\s+(\S+)\s*\n\s*\n\s*(\S+)", re.I)


def read_energies(dat: str | Path, text: str | None = None) -> dict[float, dict]:
    """{time: {'internal', 'kinetic'}} of the *EL PRINT TOTALS=ONLY ELSE / ELKE blocks of the .dat [N mm] (`text` = its
    text when it is already read, `frd.read_dat_text`)."""
    out: dict[float, dict] = {}
    for m in _ENERGY.finditer(frd.read_dat_text(dat) if text is None else text):
        t = float(m.group(2).replace("D", "E"))
        out.setdefault(t, {})[m.group(1).lower()] = float(m.group(3).replace("D", "E"))
    return out


def solve_dynamic(dm: DiscreteModel, workdir: str | Path, case: int, loads: list, tables: list, *, title: str = "",
                  keep_files: bool = False, deck_options: dict | None = None, **run) -> dict:
    """Write, run and read one load case. The frames: the state at t = 0 (rest with the initial velocity, or the end of
    the preload step) and every output time. Returns {'times' (nf,) s from the start of the dynamic step, 'U', 'V'
    (n, 3, nf), 'S' (n, 6, nf), 'PEEQ' (n, nf), 'energy' {'internal', 'kinetic'} (nf,) (nan where not printed), 'RF'
    [(time, ids, values)] of the supported nodes, contact fields and forces (with pairs), 'deck', 'run', 'log',
    'stopped_at' (the time where ccx stopped, None = the end time was reached)}."""
    wd = prepare(workdir)
    try:
        opts = dict(deck_options or {})
        winfo = write_dynamic_deck(dm, wd / f"{JOB}.inp", case, loads, tables, title=title, **opts)
        rinfo = run_ccx(wd, JOB, accept_incomplete=True, **run)
        sta = wd / f"{JOB}.sta"
        log = ccxnl.log_stats(Path(rinfo["log"]).read_text(encoding="latin-1", errors="replace"),
                              sta.read_text(encoding="latin-1", errors="replace") if sta.is_file() else "")
        n = len(dm.nodes)
        cp = winfo.pop("_plan")
        N = n if cp is None else n + cp.n_nodes                    # with constraints: also the extra and aux nodes
        t_off = winfo["start_time"]
        T = float(opts["end_time"])
        # the frames in file order: a DISP block opens one (the .frd prints the time with 6 digits only, too coarse to
        # tell frames a few increments apart); the first one of a preload step is the state at t = 0. The blocks are
        # located first and read frame by frame (one frame of blocks in memory at a time).
        with frd.FrdFile(wd / f"{JOB}.frd") as fr:
            groups_: list[dict] = []
            for r in fr.refs:
                if r.name == "DISP":
                    groups_.append({})
                if groups_:
                    groups_[-1].setdefault(r.name, r)
            pre = groups_.pop(0) if winfo["preload_step"] and groups_ else None
            groups_ = [g for g in groups_ if "STRESS" in g]
            if not groups_:
                raise DeckError(f"CalculiX output in {wd}: no results of the dynamic step ({rinfo['incomplete'] or 'no output'})")
            times = frame_times(np.array([g["DISP"].time - t_off for g in groups_]), opts, T)
            nf = len(times) + 1
            U, V, S, PE = np.zeros((n, 3, nf)), np.zeros((n, 3, nf)), np.zeros((n, 6, nf)), np.zeros((n, nf))
            U_all = np.zeros((3 * N, nf))
            v0 = opts.get("velocity")
            if v0 is not None:
                V[:, :, 0] = np.asarray(v0, float).reshape(n, 3)
            for j, g in enumerate([pre or {}, *groups_]):
                if "DISP" in g:
                    U_all[:, j] = frd.nodal(fr.read(g["DISP"]), N, 3).ravel()
                    U[:, :, j] = U_all[:3 * n, j].reshape(n, 3)
                if "VELO" in g:
                    V[:, :, j] = frd.nodal(fr.read(g["VELO"]), n, 3)
                if "STRESS" in g:
                    S[:, :, j] = frd.nodal(fr.read(g["STRESS"]), n, 6)[:, CCX_TO_FEAB_S]
                if "PE" in g:
                    PE[:, j] = frd.nodal(fr.read(g["PE"]), n, 1)[:, 0]
            contact = [fr.read(g["CONTACT"]) if "CONTACT" in g else None for g in groups_] if winfo["contacts"] else []
        printed = times + t_off                                     # the total times of the .dat (7 digits)
        tol = 1e-6 * np.maximum(np.abs(printed), 1e-300) + 1e-9 * T

        def at_frames(items, time_of):
            """The item of every frame (index 1 ...) whose printed time is nearest to the frame time (or none)."""
            out = [None] * nf
            if not items:
                return out
            tk = np.array([time_of(x) for x in items])
            for j, t in enumerate(printed, 1):
                i = int(np.argmin(np.abs(tk - t)))
                if abs(tk[i] - t) <= tol[j - 1]:
                    out[j] = items[i]
            return out
        dat_text = frd.read_dat_text(wd / f"{JOB}.dat")                # the .dat read once
        en = read_energies(wd / f"{JOB}.dat", dat_text)
        en_rows = at_frames(sorted(en.items()), lambda x: x[0])
        energy = {k: np.array([np.nan if r is None else r[1].get(k, np.nan) for r in en_rows]) for k in ("internal", "kinetic")}
        dat = frd.read_dat_blocks(wd / f"{JOB}.dat", text=dat_text)
        rf = at_frames(dat["forces"], lambda x: x[0])
        if N > n:                                                   # the added nodes: from the .dat
            dsp = dat["displacements"]
            rows = at_frames(dsp, lambda x: x[0])
            if winfo["preload_step"] and dsp and dsp[0][0] <= t_off * (1 + 1e-3):
                rows[0] = dsp[0]                                    # the end of the preload step
            for j, blk in enumerate(rows):
                if blk is not None:
                    U_all[3 * n:, j] = frd.nodal(blk, N, 3)[n:].ravel()
        times_a = np.array([0.0, *times])
        stopped = float(times[-1]) if rinfo["incomplete"] else None
        out = {"times": times_a, "U": U, "V": V, "S": S, "PEEQ": PE, "U_all": U_all,
               "peeq_read": any("PE" in g for g in groups_) or not any(tables), "energy": energy, "RF": rf,
               "deck": winfo, "run": rinfo, "log": log, "stopped_at": stopped, "plan": cp}
        if winfo["contacts"]:
            pairs = winfo["contacts"]
            out["contact_fields"] = ccxnl.contact_fields([None, *contact], pairs, n, ccxnl._slave_nodes(dm))
            out["contact_forces"] = ccxnl.pair_forces(wd, pairs, nf, _halfway(np.array([t_off, *printed])), dat_text)
            out["contact_blocks_read"] = all("CONTACT" in g for g in groups_)
        return out
    finally:
        if not keep_files:
            shutil.rmtree(wd, ignore_errors=True)


def frame_times(printed: np.ndarray, opts: dict, T: float) -> np.ndarray:
    """The times of the dynamic frames from the printed ones (6 digits): snapped to the requested output times
    (*TIME POINTS) or to whole increments (fixed increments); automatic increments every increment: as printed."""
    t = np.asarray(printed, float)
    pts = opts.get("output_times")
    if pts is not None and len(pts):
        pts = np.asarray(pts, float)
        return pts[np.clip(np.searchsorted(pts, t - 1e-5 * np.abs(t)), 0, len(pts) - 1)]
    if opts.get("direct"):
        dt = float(opts["dt0"])
        return np.minimum(np.round(t / dt) * dt, T)
    return t


def _halfway(ends: np.ndarray) -> np.ndarray:
    """The upper limits of the frames for `nonlinear._by_step`: halfway to the next output time, so that each printed
    time falls into its own frame (frame 0 = t = 0 gets none: ccx prints nothing there; the last frame is open)."""
    e = np.asarray(ends, float)
    mid = np.append(0.5 * (e[:-1] + e[1:]), e[-1] * (1 + 1e-6) + 1e-12)
    return mid
