"""Fatigue of the FE model (post-processing of a linked analysis; no equations are solved).

Link role `source`:
- a `static` analysis = stress-life fatigue from a load history. Every case of this analysis is one load block; its
  `load_history` channels give the factor f_i(t) of a static case i. Stress at a node: sigma(t) = sum_i f_i(t) S_i
  (superposition of the linear static stresses); equivalent stress with a sign (setting `equivalent`): signed von Mises
  (sign of the principal stress of the largest magnitude) or that principal stress; rainflow counting (ASTM E1049-85,
  three-point method; a repeated block is closed first, setting `closed_blocks`); mean-stress correction Goodman or
  Gerber with Rm (tensile mean only); S-N curve of the material (Basquin with a knee; given or estimated from Rm for
  steels, see `_sn`); Miner damage per block; life in blocks = 1 / D; safety = the multiple of the stress at which
  `blocks` repetitions give D = 1 (bisection).
- a `random_vibration` analysis = spectral fatigue: from the spectral moments m0, m1, m2, m4 of the equivalent von Mises
  stress process (Preumont and Piefort) the damage over the exposure time `exposure_s` by Dirlik (1985) and, as a
  comparison, by the narrow-band (Rayleigh) formula of Bendat (1964); life in seconds; safety on the stress. No mean
  stress (the process has zero mean).

  Options of the load history mode:
  - `equivalent` critical_plane: multiaxial critical-plane method (`feab_fatigue.critical_plane`): Findley
    (`cp_criterion` findley, k from `cp_ratio` s = f_-1 / t_-1) or the normal stress on the plane (`cp_criterion`
    normal, with the mean-stress correction); plane search over `cp_planes` normals of a hemisphere + refinement; the
    shear is projected onto `cp_directions` directions of the plane. Extra fields: the critical plane normal plane_nx,
    plane_ny, plane_nz.
  - `life_model` strain_life: epsilon-N (`feab_fatigue.strain_life`) on the equivalent stress history: notch rule
    `notch` (neuber, glinka, none) with the cyclic Ramberg-Osgood curve, Coffin-Manson-Basquin with the mean-stress
    correction `en_mean_stress` (swt, morrow, none); material parameters en_* (or an ESTIMATE by the uniform material law,
    `en_estimate`). The field amplitude_MPa is replaced by strain_amplitude (local strain amplitude).
    `sequence_memory` 1 (default): the local notch stress-strain path along the turning points with Masing branches and
    the memory rule, every closed loop takes its own local mean stress; 0: every rainflow cycle on its own (as before).
  - `equivalent` critical_plane with `life_model` strain_life and `cp_criterion` fatemi_socie or brown_miller: the
    strain-based critical-plane criteria (`feab_fatigue.strain_critical_plane`): local strain tensor from the notch rule
    on the equivalent von Mises amplitude (proportional assumption, J2 plastic strain), plane of the largest shear
    strain amplitude, Fatemi-Socie or Brown-Miller life equation; extra material fields en_tau_f, en_b0, en_gamma_f,
    en_c0 (missing = ESTIMATE from the axial parameters), en_k_fs, en_sigma_y, en_bm_s. strain_amplitude = the
    largest engineering shear strain amplitude on the critical plane; plane_nx, plane_ny, plane_nz as above.

A node shared by parts of different materials is assessed with each material; the worse result is kept.
Stress-life: linear elastic, high-cycle, the stresses are the nodal stresses of the FE model (no notch or size correction
except the Marin factor `marin` on S_D).
"""
from __future__ import annotations

import dataclasses as dc
import math
import time

import numpy as np

from feab_fatigue import sn as _sn
from feab_fatigue.load_history import SINE_SAMPLES
from feab.discrete import DiscreteModel
from feab.post import FatigueResults

PHYSICS = "structural"
INPUTS = {"source": "static | random_vibration"}
EXCITATIONS = frozenset({"load_history"})
REQUIRES_SUPPORT = False
MATERIAL_DATA = True            # the session copies the material fields (S-N curves, Rm, Re) into dm.info["material_data"]
GROUP = ("fatigue", "Fatigue")
NO_LOADS = True
TEMPERATURE_OWN = True          # Re(T), Rm(T) at the node temperatures of the source (`_source_temperatures`)
SETTINGS: dict[str, float | str | None] = {"blocks": 1e6, "closed_blocks": 1.0, "equivalent": "signed_von_mises",
                                           "mean_stress": "goodman", "refine": 1.0, "marin": 1.0, "exposure_s": 0.0,
                                           "spectral_method": "dirlik", "worst": 10.0,
                                           "cp_criterion": "findley", "cp_ratio": 1.7320508075688772, "cp_planes": 100.0,
                                           "cp_directions": 18.0, "cp_candidates": 3.0,
                                           "life_model": "stress_life", "en_mean_stress": "swt", "notch": "neuber",
                                           "en_estimate": "none", "sequence_memory": 1.0}
CHOICES = {"equivalent": ("signed_von_mises", "max_principal", "critical_plane"), "mean_stress": ("goodman", "gerber", "none"),
           "spectral_method": ("dirlik", "narrow_band"), "cp_criterion": ("findley", "normal", "fatemi_socie", "brown_miller"),
           "life_model": ("stress_life", "strain_life"), "en_mean_stress": ("swt", "morrow", "none"),
           "notch": ("neuber", "glinka", "none"), "en_estimate": ("none", "uniform_material_law")}
SWITCHES = ("closed_blocks", "sequence_memory")
SETTINGS_HELP = {
    "blocks": "How many repetitions of the load history the part must survive. The safety is calculated for this number.",
    "closed_blocks": "The load history repeats without a break, so every cycle of it closes. 1 = yes, 0 = no: an open rest counts as "
                     "half cycles.",
    "equivalent": "One stress that stands for the whole stress state: von Mises with the sign of the largest principal stress, that "
                  "principal stress, or the search for the critical plane (loads that turn the principal directions).",
    "mean_stress": "How a tensile mean stress lowers the allowed amplitude (stress-life). It needs the tensile strength Rm of the "
                   "material.",
    "refine": "1 = only the given points of the history. A larger number divides every interval, for loads that change at different "
              "times.",
    "marin": "Multiplies the fatigue limit of the material: surface, size, reliability and other effects together, for example 0.7. "
             "1 = none.",
    "exposure_s": "How long the random vibration acts. Needed when the source is a random vibration analysis.",
    "spectral_method": "Random vibration: how the cycles are counted from the spectrum. Dirlik is the usual choice, narrow band is "
                       "on the safe side.",
    "worst": "How many nodes with the largest damage the result lists.",
    "cp_criterion": "Critical plane: Findley and the normal stress belong to stress-life, Fatemi-Socie and Brown-Miller to "
                    "strain-life.",
    "cp_ratio": "Findley: fatigue limit in alternating bending divided by the one in alternating torsion, above 1 and at most 2. "
                "1.732 = ductile steel (von Mises).",
    "cp_planes": "How many planes are tried at every node, at least 10. More planes are more accurate and slower.",
    "cp_directions": "In how many directions of a plane the shear stress is followed, at least 4.",
    "cp_candidates": "How many of the worst planes are searched again with a finer step, at least 1.",
    "life_model": "Stress-life: elastic stresses and many cycles. Strain-life: local plastic strain in a notch and few cycles.",
    "en_mean_stress": "Strain-life: how the mean stress changes the life.",
    "notch": "Strain-life: how the elastic stress of the model is turned into the local stress and strain. None = the stress is "
             "taken as it is.",
    "en_estimate": "Strain-life: what to do when the material has no strain-life data. The estimate takes them from the tensile "
                   "strength Rm.",
    "sequence_memory": "Strain-life: 1 = the order of the loads counts, every cycle has its own local mean stress. 0 = every cycle "
                       "on its own.",
}
SETTINGS_UNITS = {"exposure_s": "s"}
Results = FatigueResults
STRAIN_CRITERIA = ("fatemi_socie", "brown_miller")   # strain-based critical-plane criteria (life_model strain_life)


class FatigueError(ValueError):
    pass


def attach(dm: DiscreteModel, inputs: dict) -> None:
    """Copy the stresses of the static cases the channels use (or the spectral moments of a random vibration analysis)."""
    res = inputs.get("source")
    n = len(dm.nodes)
    hist = {c: [e for e in dm.info.get("excitation", {}).get(c, []) if e.get("kind") == "history"] for c in dm.case_names}
    mats = getattr(res, "info", {}).get("materials")
    if mats is not None and mats != dm.info.get("materials"):
        raise FatigueError("the source analysis has other materials than this analysis")
    if hasattr(res, "S") and hasattr(res, "case_names") and hasattr(res, "reactions"):
        if res.S.shape[0] != n:
            raise FatigueError("the source analysis belongs to another mesh")
        used = sorted({e["load_case"] for es in hist.values() for e in es})
        if not used:
            raise FatigueError("a stress-life fatigue analysis needs load cases with load_history channels (command add_load)")
        missing = [c for c in used if c not in res.case_names]
        if missing:
            raise FatigueError(f"the static analysis has no load case(s) {', '.join(map(repr, missing))} "
                               f"(cases: {', '.join(res.case_names)})")
        empty = [c for c, es in hist.items() if not es]
        if empty:
            raise FatigueError(f"fatigue case(s) {', '.join(map(repr, empty))} have no load_history channel")
        cols = [res.case_names.index(c) for c in used]
        S = res.S[:, :, cols]
        if getattr(res, "side_S", None) is not None:      # nodes shared by parts: the stress of each part on its own below
            S = np.concatenate([S, res.side_S[:, :, cols]])
            dm.arrays["src_side_node"] = np.asarray(res.side_node, np.int64)
            dm.arrays["src_side_part"] = np.asarray(res.side_part, np.int64)
        dm.arrays["src_S"] = np.ascontiguousarray(S, float)
        dm.info["fatigue"] = {"mode": "history", "source_cases": used}
        from feab.kernel.temperature import result_temperatures
        T = result_temperatures(res.info, getattr(res, "dT", None), n, len(res.case_names))
        if T is not None:                                 # temperature-dependent materials: the hottest case of a node
            dm.arrays["src_T"] = T[:, [res.case_names.index(c) for c in used]].max(axis=1)
        return
    mom = getattr(res, "moments", {}).get("vm_eq")
    if mom is not None:
        if mom.shape[0] != n:
            raise FatigueError("the source analysis belongs to another mesh")
        if any(hist.values()):
            raise FatigueError("spectral fatigue takes the random vibration as it is: load_history channels are not used")
        dm.arrays["src_m"] = np.ascontiguousarray(mom, float)
        dm.info["fatigue"] = {"mode": "spectral", "source_cases": list(res.case_names)}
        return
    raise FatigueError("the 'source' link must point to a static or a random_vibration analysis")


# ------------------------------------------------------------------------------------------------- load blocks

def block_factors(channels: list[dict], cases: list[str], refine: int = 1) -> tuple[np.ndarray, np.ndarray]:
    """(t, F): F[i, j] = factor of cases[j] at time t[i] (sum of its channels). Times = the table points and the sine
    samples (with their exact peaks) of all channels; `refine` > 1 adds refine - 1 points inside every interval (the
    equivalent stress of a non-proportional path can have a reversal between the points)."""
    ts = []
    for ch in channels:
        if ch["shape"] == "table":
            ts.append(np.array([p[0] for p in ch["points"]], float))
        else:
            T, cyc = float(ch["duration"]), float(ch["cycles"])
            npts = max(int(math.ceil(cyc * SINE_SAMPLES)), 2)
            kk = np.arange(-1, int(math.ceil(2 * cyc)) + 2)
            peaks = (kk * 0.5 + 0.25 - float(ch["phase_deg"]) / 360.0) * T / cyc
            ts.append(np.union1d(np.linspace(0.0, T, npts + 1), peaks[(peaks >= 0) & (peaks <= T)]))
    t = np.unique(np.concatenate(ts))
    if refine > 1 and len(t) > 1:
        a = np.linspace(0.0, 1.0, refine + 1)[:-1]
        t = np.concatenate([(t[:-1, None] + np.diff(t)[:, None] * a[None, :]).ravel(), t[-1:]])
    F = np.zeros((len(t), len(cases)))
    for ch in channels:
        if ch["shape"] == "table":
            p = np.asarray(ch["points"], float)
            f = np.interp(t, p[:, 0], p[:, 1])
        else:
            T = float(ch["duration"])
            f = float(ch["mean"]) + float(ch["amplitude"]) * np.sin(2 * np.pi * float(ch["cycles"]) * t / T
                                                                       + math.radians(float(ch["phase_deg"])))
        F[:, cases.index(ch["load_case"])] += float(ch.get("scale", 1.0)) * f
    return t, F


# ------------------------------------------------------------------------------------------------ S-N per node

def _split_sides(dm: DiscreteModel, node: np.ndarray, mat: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(pair, row): the (node, material) pairs with one entry per part at a node shared by several parts, and the row of
    `src_S` each reads: the average stress of the node, or that of the part alone (the average mixes the two sides of a
    material step and hides the higher one)."""
    sn_, sp = dm.arrays.get("src_side_node"), dm.arrays.get("src_side_part")
    parts = dm.arrays.get("elem_part")
    if sn_ is None or not len(sn_) or parts is None:
        return np.arange(len(node)), node
    nn = len(dm.nodes)
    mat_of_part = np.full(int(max(parts.max(), sp.max())) + 1, -1, np.int64)
    mat_of_part[parts] = dm.mat_of
    skey = sn_ + nn * mat_of_part[sp]
    key = node + nn * mat                                          # sorted (np.unique in `_pairs`)
    at = np.searchsorted(key, skey)
    ok = (at < len(key)) & (key[np.minimum(at, len(key) - 1)] == skey)
    alone = np.ones(len(node), bool)
    alone[at[ok]] = False
    pair = np.concatenate([np.flatnonzero(alone), at[ok]])
    row = np.concatenate([node[alone], nn + np.flatnonzero(ok)])
    order = np.argsort(pair, kind="stable")
    return pair[order], row[order]


def _sign_warning(F, S, eq, cname: str, strain: bool = False) -> str | None:
    """A combined history whose signed equivalent stress loses a part of its range (a shear reversal under several cases)."""
    from feab_fatigue import rainflow as rf
    own, full = np.zeros(len(S)), np.zeros(len(S))
    rf.range_loss(F, S, eq, own, full)
    bad = (own < 0.9 * full) & (full > 0.2 * full.max(initial=0.0))
    if not bad.any():
        return None
    i = int(np.argmax(np.where(bad, full - own, -1.0)))
    return (f"case {cname!r}: at {int(bad.sum())} node(s) the signed equivalent stress does not follow a shear reversal of the "
            f"combined load cases: amplitude {own[i]:.4g} MPa in place of {full[i]:.4g} MPa. The damage there is too low (NOT "
            "conservative): use equivalent critical_plane (" + ("fatemi_socie or brown_miller" if strain else "findley") + ")")


def _pairs(dm: DiscreteModel, marin: float, need_sn: bool = True):
    """(node, material) pairs of the element nodes and the S-N curve of every material (None without need_sn)."""
    data = dm.info.get("material_data")
    if not data:
        raise FatigueError("the material data are missing (the fatigue analysis must be solved through the session)")
    names = dm.info["materials"]
    curves = []
    for nm in names:
        try:
            curves.append(_sn.sn_of(data[nm], marin) if need_sn else _sn.SNCurve(0.0, 0.0, 0.0, 0.0, "not used"))
        except _sn.SNError as e:
            raise FatigueError(str(e)) from None
    nn = len(dm.nodes)
    key = np.unique(dm.tets.astype(np.int64).ravel() + nn * np.repeat(dm.mat_of.astype(np.int64), dm.tets.shape[1]))
    node, mat = key % nn, key // nn
    arr = {f: np.array([getattr(curves[m], f) for m in mat], float) for f in ("SD", "ND", "k", "k2")}
    arr["Rm"] = np.array([float(data[names[m]].get("Rm", 0.0) or 0.0) for m in mat])
    return node, mat, arr, curves


def _at_temperature(dm, node, mat, sn: dict, curves: list, marin: float, stress_life: bool) -> list[str]:
    """Temperature-dependent materials (a static source with node temperatures `src_T`, the hottest assessed case): Rm(T)
    of every (node, material) pair for the mean-stress correction and the S-N ESTIMATE from Rm (`_sn.sn_of`: S_D = 0.5 Rm
    (max 700 MPa) x Marin, k from 0.9 Rm at 1e3); in place. Returns the warnings (a given curve is used at every T)."""
    from feab.kernel import temperature as kt
    data, names = dm.info.get("material_data") or {}, dm.info["materials"]
    tabs = [(data.get(nm) or {}).get("temperature_table") or [] for nm in names]
    if not any(tabs):
        return []
    T = dm.arrays.get("src_T")
    if T is None:
        return [kt.table_warning(names, tabs, "the fatigue analysis", "the source result has no node temperatures")]
    Tp, out = T[node], []
    for m, tab in enumerate(tabs):
        sel = mat == m
        if not (tab and sel.any() and kt.given(tab, "Rm")):
            continue
        Rm = kt.property_at(tab, "Rm", float(data[names[m]].get("Rm", 0.0) or 0.0), Tp[sel])
        sn["Rm"][sel] = Rm
        if stress_life and "ESTIMATE" in curves[m].source:
            se = np.where(Rm <= 1400.0, 0.5 * Rm, 700.0) * marin
            sn["SD"][sel], sn["k"][sel] = se, 3.0 / np.log10(0.9 * Rm / se)
        elif stress_life:
            out.append(f"material {names[m]!r}: the given S-N curve is used at every temperature (only Rm(T) of the mean "
                       "stress correction follows the temperature table)")
    out.append(f"temperature-dependent materials: Rm(T) at the node temperatures of the source (the hottest assessed case, "
               f"{float(Tp.min()):.4g} .. {float(Tp.max()):.4g} degC)")
    return out


def _reduce(nn: int, node: np.ndarray, D: np.ndarray, sf: np.ndarray, values: dict) -> tuple[dict, np.ndarray]:
    """Per node the values of the worst pair (largest damage, then smallest safety); returns the fields and that pair."""
    order = np.lexsort((sf, -D, node))                            # per node: the worst pair first
    first = order[np.r_[True, node[order][1:] != node[order][:-1]]]
    pick = np.full(nn, -1, np.int64)
    pick[node[first]] = first
    out = {}
    for name, v in values.items():
        f = np.full(nn, np.nan)
        f[pick >= 0] = v[pick[pick >= 0]]
        out[name] = f
    return out, pick


def _worst(dm, fields, pick, mat, names, k: int) -> list[dict]:
    d = np.nan_to_num(fields["damage"], nan=-1.0)
    safety = np.nan_to_num(fields["safety"], nan=np.inf)
    idx = np.lexsort((safety, -d))[:k]                        # no damage anywhere: the smallest safety first
    return [{"node": int(i), "x_mm": [float(x) for x in dm.nodes[i]], "material": names[mat[pick[i]]],
             **{f: float(v[i]) for f, v in fields.items()}} for i in idx if pick[i] >= 0]


# ------------------------------------------------------------------------------------------------------- solve

def solve(dm: DiscreteModel, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0) -> FatigueResults:
    s = {**SETTINGS, **dm.info.get("settings", {})}
    mode = dm.info.get("fatigue", {}).get("mode")
    if mode is None:
        raise FatigueError("fatigue needs a link source -> a static or a random_vibration analysis (command link_analysis)")
    strain = mode == "history" and s["life_model"] == "strain_life"
    if s["life_model"] == "strain_life" and mode != "history":
        raise FatigueError("strain-life (life_model strain_life) needs a static source with load_history channels")
    strain_cp = s["cp_criterion"] in STRAIN_CRITERIA
    if s["equivalent"] == "critical_plane" and strain_cp and not strain:
        raise FatigueError("the critical plane criteria fatemi_socie and brown_miller are strain-life criteria: they need "
                           "the load history mode (static source) and life_model strain_life")
    if s["equivalent"] == "critical_plane" and not strain_cp and (strain or mode != "history"):
        raise FatigueError("the critical plane method is a stress-life option of the load history mode "
                           "(static source, life_model stress_life)")
    node, mat, sn, curves = _pairs(dm, float(s["marin"]), need_sn=not strain)
    if mode == "history":                                      # one entry per part at the nodes between parts
        pair, row = _split_sides(dm, node, mat)
        node, mat, sn = node[pair], mat[pair], {k: v[pair] for k, v in sn.items()}
    names = dm.info["materials"]
    hot = _at_temperature(dm, node, mat, sn, curves, float(s["marin"]), not strain)
    info = {"mode": mode, "sn_curves": None if strain else {nm: dc.asdict(c) for nm, c in zip(names, curves)}, "warnings": [],
            "validity": "linear elastic high-cycle fatigue at the nodal stresses (no notch, size or plasticity correction "
                        "besides the Marin factor); check by the design code as well", **dm.info}
    if strain:
        info["validity"] = ("strain-life at the nodal stresses of the linear elastic FE model, local elastic-plastic "
                            "strain by the notch rule, " + ("local path with sequence memory (Masing, stabilised cyclic "
                            "curve)" if float(s["sequence_memory"]) else "every cycle evaluated on its own (no sequence "
                            "memory)") + "; check by the design code as well")
    info.pop("material_data", None)
    if any("ESTIMATE" in c.source for c in curves):
        info["warnings"].append("an S-N curve is an ESTIMATE from Rm (Shigley); give the curve of the material for a design value")
    info["warnings"] += hot
    t0 = time.perf_counter()
    if mode == "history":
        out = _history(dm, s, node, row, mat, sn, names, info)
    else:
        out = _spectral(dm, s, node, mat, sn, names, info)
    info["times_s"] = {"fatigue": round(time.perf_counter() - t0, 3)}
    return out


def _history(dm, s, node, row, mat, sn, names, info) -> FatigueResults:
    from feab_fatigue import rainflow as rf
    blocks, closed = float(s["blocks"]), bool(float(s["closed_blocks"]))
    refine = int(float(s["refine"]))
    if not blocks > 0 or refine < 1:
        raise FatigueError("blocks must be positive and refine at least 1")
    cp = s["equivalent"] == "critical_plane"
    strain = s["life_model"] == "strain_life"
    findley = cp and s["cp_criterion"] == "findley"
    eq = rf.EQ_MAX_PRINCIPAL if s["equivalent"] == "max_principal" else rf.EQ_SIGNED_VM
    mean = {"none": rf.MEAN_NONE, "goodman": rf.MEAN_GOODMAN, "gerber": rf.MEAN_GERBER}[s["mean_stress"]]
    if findley or strain:
        mean = rf.MEAN_NONE                                   # Findley: sigma_n term; strain-life: en_mean_stress
    if mean != rf.MEAN_NONE and not (sn["Rm"] > 0).all():
        raise FatigueError("a mean-stress correction needs Rm of every material (or mean_stress none)")
    extra = _cp_setup(s) if cp else {}
    if strain:
        extra.update(_en_setup(dm, s, mat, names, info, node))
    if cp and strain:
        extra.update(_ecp_setup(dm, s, mat, names, info, node))
    S = dm.arrays["src_S"]
    used = dm.info["fatigue"]["source_cases"]
    nn, npair = len(dm.nodes), len(node)
    amp_name = "strain_amplitude" if strain else "amplitude_MPa"
    names_f = ("damage", "total_damage", "life_blocks", "safety", amp_name) + (("plane_nx", "plane_ny", "plane_nz") if cp else ())
    fields = {f: np.zeros((nn, len(dm.case_names))) for f in names_f}
    worst, blocks_info = {}, {}
    k = max(int(float(s["worst"])), 1)
    for c, cname in enumerate(dm.case_names):
        chans = [e for e in dm.info["excitation"][cname] if e.get("kind") == "history"]
        cases = sorted({e["load_case"] for e in chans})
        t, F = block_factors(chans, cases, refine)
        Sc = np.ascontiguousarray(S[:, :, [used.index(x) for x in cases]])
        D, sf, amp = np.zeros(npair), np.zeros(npair), np.zeros(npair)
        more = {}
        if cp:
            nrm = (_ecp_run(F, Sc, row, extra, blocks, closed, D, sf, amp) if strain
                   else _cp_run(F, Sc, row, extra, mean, sn, blocks, closed, D, sf, amp))
            more = dict(zip(("plane_nx", "plane_ny", "plane_nz"), nrm.T))
        elif strain:
            _en_run(F, Sc, row, eq, extra, blocks, closed, D, sf, amp)
        else:
            args = (row, eq, mean, sn["SD"], sn["ND"], sn["k"], sn["k2"], sn["Rm"], blocks, closed, D, sf, amp)
            if len(cases) == 1:
                rf.proportional_nodes(np.ascontiguousarray(F[:, 0]), np.ascontiguousarray(Sc[:, :, 0]), *args)
            else:
                rf.history_nodes(F, Sc, *args)
        if not cp and len(cases) > 1 and (w := _sign_warning(F, Sc, eq, cname, strain)):
            info["warnings"].append(w)
        with np.errstate(divide="ignore"):
            life = np.where(D > 0, 1.0 / np.where(D > 0, D, 1.0), np.inf)
        vals, pick = _reduce(nn, node, D, sf, {"damage": D, "total_damage": D * blocks, "life_blocks": life,
                                               "safety": sf, amp_name: amp, **more})
        for f in fields:
            fields[f][:, c] = vals[f]
        worst[cname] = _worst(dm, vals, pick, mat, names, k)
        blocks_info[cname] = {"points": int(len(t)), "cases": cases, "proportional": len(cases) == 1,
                              "duration_s": float(t[-1] - t[0]) if len(t) > 1 else 0.0}
    info.update({"method": {"equivalent": s["equivalent"], "mean_stress": s["mean_stress"], "counting": "rainflow ASTM E1049-85"
                            + (", repeated block closed" if closed else ""), "damage": "Miner", "design_blocks": blocks,
                            "refine": refine, "marin": float(s["marin"]), "life_model": s["life_model"]},
                 "blocks": blocks_info, "worst_nodes": worst})
    if cp and not strain:
        info["method"]["critical_plane"] = {key: v for key, v in extra.items() if key != "planes"}
        info["method"]["mean_stress"] = "none (Findley sigma_n term)" if findley else s["mean_stress"]
    if strain and not cp:
        info["method"]["mean_stress"] = s["en_mean_stress"]
        info["method"]["strain_life"] = {"notch": s["notch"], "mean_stress": s["en_mean_stress"],
                                         "equation": "Coffin-Manson-Basquin", "curve": "cyclic Ramberg-Osgood, Masing",
                                         "sequence_memory": bool(extra["memory"])}
    if cp and strain:
        info["method"]["critical_plane"] = {key: extra[key] for key in ("criterion", "n_planes", "spacing_rad", "directions",
                                                                        "candidates", "plane")}
        info["method"]["mean_stress"] = extra["mean_text"]
        info["method"]["strain_life"] = {"notch": s["notch"], "mean_stress": extra["mean_text"], "equation": extra["equation"],
                                         "curve": "cyclic Ramberg-Osgood, Masing",
                                         "local_strain": "equivalent von Mises amplitude by the notch rule, proportional "
                                                         "scaling of the stress tensor, plastic strain by J2 (nu_p = 0.5)"}
    return FatigueResults("history", list(dm.case_names), fields, info)


CHUNK = 20000           # (node, material) pairs per kernel call: small output buffers, progress per chunk


def _cp_setup(s) -> dict:
    from feab_fatigue import critical_plane as cpk
    m, nd, nc = int(float(s["cp_planes"])), int(float(s["cp_directions"])), int(float(s["cp_candidates"]))
    if not (m >= 10 and nd >= 4 and nc >= 1):
        raise FatigueError("cp_planes must be at least 10, cp_directions at least 4 and cp_candidates at least 1")
    crit = {"findley": cpk.CRIT_FINDLEY, "normal": cpk.CRIT_NORMAL, "fatemi_socie": cpk.CRIT_FATEMI_SOCIE,
            "brown_miller": cpk.CRIT_BROWN_MILLER}[s["cp_criterion"]]
    try:
        kf = cpk.findley_k(float(s["cp_ratio"])) if crit == cpk.CRIT_FINDLEY else 0.0
    except ValueError as e:
        raise FatigueError(str(e)) from None
    return {"criterion": s["cp_criterion"], "crit": crit, "k": kf, "lambda": cpk.findley_lambda(kf) if kf else 1.0,
            "ratio_s": float(s["cp_ratio"]), "planes": cpk.hemisphere(m), "n_planes": m,
            "spacing_rad": float(np.sqrt(2 * np.pi / m)), "directions": nd, "candidates": nc}


def _chunked(node, D, sf, amp, normals: bool, call) -> np.ndarray:
    """Run a (node, material) pair kernel over chunks of CHUNK pairs: call(node chunk, cut, outputs) with cut(a) = the
    chunk of a per-pair array and the outputs D, safety, amplitude (+ the plane normals); returns the normals (pairs, 3)."""
    nrm = np.zeros((len(node), 3))
    for a in range(0, len(node), CHUNK):
        b = min(a + CHUNK, len(node))
        o = [np.zeros(b - a) for _ in range(3)] + ([np.zeros((b - a, 3))] if normals else [])
        call(np.ascontiguousarray(node[a:b]), lambda x: np.ascontiguousarray(x[a:b]), o)
        D[a:b], sf[a:b], amp[a:b] = o[0], o[1], o[2]
        if normals:
            nrm[a:b] = o[3]
    return nrm


def _cp_run(F, Sc, node, x, mean, sn, blocks, closed, D, sf, amp) -> np.ndarray:
    from feab_fatigue import critical_plane as cpk
    return _chunked(node, D, sf, amp, True, lambda nd, c, o: cpk.critical_plane_nodes(
        F, Sc, nd, x["planes"], x["candidates"], x["spacing_rad"], x["crit"], x["k"], x["lambda"], mean,
        *(c(sn[f]) for f in ("SD", "ND", "k", "k2", "Rm")), blocks, closed, x["directions"], *o))


def _at_node_temperatures(dm, data: dict, sel: np.ndarray, node, props: tuple[str, ...]) -> list[tuple[dict, np.ndarray]]:
    """[(the material data with `props` at a temperature, its pairs)] over the node temperatures of the pairs `sel` of one
    material; empty without node temperatures or a temperature table."""
    from feab.kernel import temperature as kt
    T, tab = dm.arrays.get("src_T"), data.get("temperature_table") or []
    if T is None or not (tab and len(sel)):
        return []
    Tp = T[node[sel]]
    return [({**data, **{p: float(kt.property_at(tab, p, float(data.get(p, 0.0) or 0.0), t)) for p in props}}, sel[Tp == t])
            for t in np.unique(Tp)]


def _en_setup(dm, s, mat, names, info, node) -> dict:
    from feab_fatigue import en as _en
    from feab_fatigue import strain_life as enk
    data = dm.info["material_data"]
    try:
        par = [_en.en_of(data[nm], str(s["en_estimate"])) for nm in names]
    except _en.ENError as e:
        raise FatigueError(str(e)) from None
    info["en_parameters"] = {nm: dc.asdict(p) for nm, p in zip(names, par)}
    if any("ESTIMATE" in p.source for p in par):
        info["warnings"].append("strain-life parameters are an ESTIMATE by the uniform material law (Baeumel and Seeger); "
                                "give measured parameters of the material for a design value")
    out = {f: np.array([getattr(par[m], f) for m in mat], float) for f in ("E", "K", "n", "sigma_f", "b", "eps_f", "c")}
    for m, nm in enumerate(names):                  # temperature-dependent materials: the estimate from Rm(T), E(T) per pair
        if "ESTIMATE" not in par[m].source:
            continue
        at_T = _at_node_temperatures(dm, data[nm], np.nonzero(mat == m)[0], node, ("E", "Rm"))
        for at, sel in at_T:
            q = _en.en_of(at, str(s["en_estimate"]))
            for f in ("E", "K", "n", "sigma_f", "b", "eps_f", "c"):
                out[f][sel] = getattr(q, f)
        if at_T:
            info["warnings"].append(f"material {nm!r}: the strain-life estimate from Rm(T), E(T) at the node temperatures")
    out["notch"] = {"none": enk.NOTCH_NONE, "neuber": enk.NOTCH_NEUBER, "glinka": enk.NOTCH_GLINKA}[s["notch"]]
    out["mean"] = {"none": enk.EN_NONE, "morrow": enk.EN_MORROW, "swt": enk.EN_SWT}[s["en_mean_stress"]]
    out["memory"] = bool(float(s["sequence_memory"]))
    return out


def _en_run(F, Sc, node, eq, x, blocks, closed, D, sf, amp) -> None:
    from feab_fatigue import strain_life as enk
    _chunked(node, D, sf, amp, False, lambda nd, c, o: enk.strain_life_nodes(
        F, Sc, nd, eq, x["mean"], x["notch"], *(c(x[f]) for f in ("E", "K", "n", "sigma_f", "b", "eps_f", "c")), blocks,
        closed, x["memory"], *o))


def _ecp_setup(dm, s, mat, names, info, node) -> dict:
    """Material arrays of the strain-based critical-plane criteria (after _cp_setup and _en_setup). With a temperature table
    the parameters that come from the axial estimate or from Re are those of the node temperature, as the axial ones."""
    from feab_fatigue import en as _en
    data = dm.info["material_data"]
    en = info["en_parameters"]
    try:
        mp = [_en.multiaxial_of(data[nm], _en.ENParameters(**en[nm])) for nm in names]
    except _en.ENError as e:
        raise FatigueError(str(e)) from None
    fs = s["cp_criterion"] == "fatemi_socie"
    info["cp_strain_parameters"] = {nm: dc.asdict(p) for nm, p in zip(names, mp)}
    if fs and any(p.estimates for p in mp):
        info["warnings"].append("Fatemi-Socie: the shear strain-life parameters are an ESTIMATE from the axial ones "
                                "(tau'_f = sigma'_f / sqrt(3), gamma'_f = sqrt(3) eps'_f, b0 = b, c0 = c); give en_tau_f, "
                                "en_b0, en_gamma_f, en_c0 of the material for a design value")
    if fs and any("assumed" in p.source for p in mp):
        info["warnings"].append("Fatemi-Socie: k = 1.0 assumed (en_k_fs not given)")
    out = {f: np.array([getattr(mp[m], f) for m in mat], float)
           for f in ("nu", "tau_f", "b0", "gamma_f", "c0", "k_fs", "sigma_y", "S")}
    for m, nm in enumerate(names):
        for at, sel in _at_node_temperatures(dm, data[nm], np.nonzero(mat == m)[0], node, ("E", "Rm", "Re")):
            axial = (_en.en_of(at, str(s["en_estimate"])) if "ESTIMATE" in en[nm]["source"] else _en.ENParameters(**en[nm]))
            q = _en.multiaxial_of(at, axial)
            for f in ("tau_f", "b0", "gamma_f", "c0", "sigma_y"):
                out[f][sel] = getattr(q, f)
    morrow = s["en_mean_stress"] != "none"
    if not fs and s["en_mean_stress"] == "swt":
        info["warnings"].append("Brown-Miller: SWT is a uniaxial correction; the Morrow term (sigma'_f - 2 sigma_n,m) on "
                                "the critical plane is used (en_mean_stress morrow or none)")
    out["morrow"] = bool(morrow and not fs)
    out["plane"] = "largest engineering shear strain amplitude"
    if fs:
        out["equation"] = "Fatemi-Socie: gamma_a (1 + k sigma_n,max / sigma_y) = tau'_f / G (2N)^b0 + gamma'_f (2N)^c0"
        out["mean_text"] = "Fatemi-Socie k sigma_n,max / sigma_y term"
    else:
        out["equation"] = ("Brown-Miller: gamma_a + S d_eps_n = A (sigma'_f - 2 sigma_n,m) / E (2N)^b + B eps'_f (2N)^c, "
                           "A = (1 + nu) + (1 - nu) S, B = 1.5 + 0.5 S")
        out["mean_text"] = "Morrow on the plane (sigma'_f - 2 sigma_n,m)" if morrow else "none"
    return out


def _ecp_run(F, Sc, node, x, blocks, closed, D, sf, amp) -> np.ndarray:
    from feab_fatigue import strain_critical_plane as eck
    keys = ("E", "nu", "K", "n")
    keys2 = ("sigma_f", "b", "eps_f", "c", "tau_f", "b0", "gamma_f", "c0", "k_fs", "sigma_y", "S")
    return _chunked(node, D, sf, amp, True, lambda nd, c, o: eck.strain_plane_nodes(
        F, Sc, nd, x["planes"], x["candidates"], x["spacing_rad"], x["directions"], x["crit"], *(c(x[f]) for f in keys),
        x["notch"], *(c(x[f]) for f in keys2), x["morrow"], blocks, closed, *o))


def _spectral(dm, s, node, mat, sn, names, info) -> FatigueResults:
    T = float(s["exposure_s"])
    if not T > 0:
        raise FatigueError("spectral fatigue needs the exposure time exposure_s > 0 (s)")
    if s["equivalent"] != "signed_von_mises":
        raise FatigueError("spectral fatigue uses the equivalent von Mises stress process (equivalent signed_von_mises)")
    method = str(s["spectral_method"])
    m_all = dm.arrays["src_m"]
    cases = dm.info["fatigue"]["source_cases"]
    nn = len(dm.nodes)
    names_f = ("damage", "damage_dirlik", "damage_narrow_band", "life_s", "safety", "vm_rms_MPa", "zero_crossing_Hz",
               "peak_rate_Hz", "irregularity")
    fields = {f: np.zeros((nn, len(cases))) for f in names_f}
    worst, checks = {}, {}
    k = max(int(float(s["worst"])), 1)
    re_of = {nm: float(dm.info["material_data"][nm].get("Re", 0.0) or 0.0) for nm in names}
    total = np.zeros(nn)
    for c, cname in enumerate(cases):
        m = m_all[node, :, c]                                   # (pairs, 4)
        p = _sn.process_parameters(m)
        args = (sn["SD"], sn["ND"], sn["k"], sn["k2"])
        Ddir = T * _sn.damage_rate(m, *args, "dirlik")
        Dnb = T * _sn.damage_rate(m, *args, "narrow_band")
        D = Ddir if method == "dirlik" else Dnb
        sf = _sn.spectral_safety(m, T, *args, method)
        with np.errstate(divide="ignore"):
            life = np.where(D > 0, T / np.where(D > 0, D, 1.0), np.inf)
        vals, pick = _reduce(nn, node, D, sf,
                             {"damage": D, "damage_dirlik": Ddir, "damage_narrow_band": Dnb, "life_s": life, "safety": sf,
                              "vm_rms_MPa": np.sqrt(np.maximum(m[:, 0], 0.0)), "zero_crossing_Hz": p["nu0"],
                              "peak_rate_Hz": p["nup"], "irregularity": p["gamma"]})
        for f in names_f:
            fields[f][:, c] = vals[f]
        total += np.nan_to_num(vals["damage"])
        worst[cname] = _worst(dm, vals, pick, mat, names, k)
        i = int(np.nanargmax(np.nan_to_num(vals["vm_rms_MPa"], nan=-1.0)))
        sig = float(vals["vm_rms_MPa"][i])
        mname = names[mat[pick[i]]]
        kk = float(sn["k"][pick[i]])
        share = float(_sn.tail_share(np.array([[sig ** 2, 0, 0, 0]]), kk)[0])
        chk = {"node": i, "vm_rms_MPa": sig, "vm_3sigma_MPa": 3 * sig, "material": mname, "Re_MPa": re_of[mname] or None,
               "narrow_band_damage_share_above_3sigma": share}
        if re_of[mname] > 0 and 3 * sig > re_of[mname]:
            info["warnings"].append(f"case {cname!r}: the 3-sigma von Mises stress {3 * sig:.4g} MPa at node {i} is above "
                                    f"Re = {re_of[mname]:g} MPa: the linear elastic estimate is not valid there")
        if share > 0.05:
            info["warnings"].append(f"case {cname!r}: {100 * share:.0f} % of the narrow-band damage at node {i} comes from "
                                    "amplitudes above 3 sigma: a test input clipped at 3 sigma would give less damage")
        checks[cname] = chk
    info.update({"method": {"spectral": method, "comparison": "narrow_band" if method == "dirlik" else "dirlik",
                            "process": "equivalent von Mises stress (Preumont and Piefort)", "exposure_s": T,
                            "marin": float(s["marin"])},
                 "three_sigma": checks, "worst_nodes": worst,
                 "total_damage_max": float(total.max()) if len(cases) > 1 else None})
    return FatigueResults("spectral", list(cases), fields, info)
