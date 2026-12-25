"""Bolt section forces of the response analyses and the structural time integrations (FE bolt, `feab_plugins/bolt.py`).

The analyses keep per bolt one compact array over their axis (`feab.analyses._space.COMPONENTS` = N, Vy, Vz, T, My and Mz
at the head and at the nut end, then the clamp force F_clamp; N > 0 = tension):
    harmonic           "forces"  complex (nf, 9, nc): amplitude and phase of every component per frequency
    random_vibration   "psd"     (nf, 9, nc): one-sided PSD [N^2/Hz, (N mm)^2/Hz] of every component
    response_spectrum  "peak"    (1, 9, nc): the combined (SRSS / CQC + missing mass) peak of every component
    transient, explicit_dynamics  "forces" (ns, 9, nc): the TOTAL forces (preload included) at every time step

The response analyses are a linear perturbation about the static state of the bolt (`info["bolt_preload"]`): from a
linked static analysis, or F_V of the bolt. `peaks` gives the dynamic amplitude (harmonic: the largest amplitude over the
frequencies; random: 3 sigma; spectrum: the combined peak) and the total axial force N_static +/- that amplitude. A
minimum below zero is a warning: the bolt goes into compression, the joint opens, and the bonded linear model is not
valid there.

Clamp force F_clamp (the 9th component, `feab/post/bolt_clamp.py`: the compressive normal force of the clamped parts
through the joint plane nearest to the head, linear in the displacements): the dynamic amplitude (harmonic: largest
amplitude; random: RMS; spectrum: combined peak; transient: the total history) and the separation check
F_K,static - k x amplitude >= F_K,req (k = `k_peak` of the bolt for harmonic and spectrum, `k_random` for random; the
transient checks the minimum of the history). F_K,req = max(clamp_min, slip_F_Q / (mu_T q_F)) of the bolt feature.
A bolt without a joint plane has no clamp entries.
"""
from __future__ import annotations

import numpy as np

from feab.post.bolt_clamp import required
from feab.post.probes import AXIS_NAMES, _r, case_indices, curve_json, trapz_weights

COMPONENTS = ("N", "Vy", "Vz", "T", "My_head", "Mz_head", "My_nut", "Mz_nut", "F_clamp")
UNITS = ("N", "N", "N", "N mm", "N mm", "N mm", "N mm", "N mm", "N")
KEY = {"harmonic": "forces", "random": "psd", "spectrum": "peak", "transient": "forces"}


def _phase_max(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Largest |(x, y)| over the phase of the complex pair (a, b) (same shape)."""
    A = a.real ** 2 + b.real ** 2
    B = a.imag ** 2 + b.imag ** 2
    C = a.real * a.imag + b.real * b.imag
    return np.sqrt(np.maximum(0.5 * (A + B) + np.sqrt(0.25 * (A - B) ** 2 + C ** 2), 0.0))


def _clamp_info(info: dict) -> tuple[set[str], dict]:
    """(bolts with a dynamic joint plane, {bolt: required clamp of `bolt_clamp.required`})."""
    con = info.get("constraints", {})
    have = {str(i["bolt"]) for i in con.get("clamp", {}).get("interfaces", []) if i.get("dynamic")}
    beams = con.get("beams", [])
    req = {str(m.get("name") or f"Bolt {i + 1}"): required(m) for i, m in enumerate(beams)}
    return have, req


def _clamp(kind: str, nm: str, cn: str, b: np.ndarray, axis: np.ndarray, s0: dict, req: dict, preload: float) -> tuple[dict, list]:
    """Clamp entries of one bolt and case (b = the array of the case (na, 9)) and their warnings."""
    if b.shape[1] < len(COMPONENTS):
        return {}, []
    v = b[:, 8]
    r = req or required({})
    FKr = r["F_K_req"]
    if kind == "transient":
        j = int(np.argmin(v.real))
        e = {"F_clamp_min": float(v[j].real), "at_time_clamp_min_s": float(axis[j]), "F_clamp_max": float(v.real.max()),
             "F_clamp_final": float(v[-1].real), "F_clamp_start": float(v[0].real), "F_K_req": FKr}
        low, what = e["F_clamp_min"], f"minimum at {e['at_time_clamp_min_s']:.4g} s"
    else:
        K0 = s0.get("F_clamp")
        K0 = float(preload if K0 is None else K0)
        if kind == "harmonic":
            mag = np.abs(v)
            j = int(np.argmax(mag))
            amp, k = float(mag[j]), r["k_peak"]
            e = {"F_clamp_amplitude": amp, "F_clamp_at_Hz": float(axis[j])}
            what = f"{k:g} x amplitude {amp:.4g} N"
        elif kind == "random":
            amp, k = float(np.sqrt(max(float(trapz_weights(axis) @ v.real), 0.0))), r["k_random"]
            e = {"F_clamp_rms": amp, "F_clamp_3sigma": 3 * amp, "F_clamp_k_sigma": k * amp}
            what = f"{k:g} x RMS {amp:.4g} N"
        else:
            amp, k = float(abs(v[0])), r["k_peak"]
            e = {"F_clamp_peak": amp}
            what = f"{k:g} x peak {amp:.4g} N"
        low = K0 - k * amp
        e.update({"static_F_clamp": K0, "k": k, "F_clamp_min": low, "F_clamp_max": K0 + k * amp, "F_K_req": FKr})
        what = f"static {K0:.4g} N - {what}"
    e["clamp_margin"] = float(low - FKr)
    warn = []
    if low < 0:
        warn.append(f"bolt {nm}, case {cn!r}: clamp force {what} = {low:.4g} N < 0: the joint separates (loss of clamping); "
                    "the bonded linear model is not valid there")
    elif low < FKr:
        slip = " (slip: F_Q / (mu_T q_F))" if r["F_K_slip"] >= r["clamp_min"] else ""
        warn.append(f"bolt {nm}, case {cn!r}: clamp force {what} = {low:.4g} N < required F_K,req = {FKr:.4g} N{slip}")
    return e, warn


def peaks(kind: str, bolts: dict, axis: np.ndarray, case_names: list[str], info: dict) -> tuple[dict, list[str]]:
    """({bolt: {case: peak values}}, warnings) of the bolt arrays (see the module text)."""
    static = (info.get("bolt_preload") or {}).get("bolts", {})
    have, reqs = _clamp_info(info)
    out: dict = {}
    warn: list[str] = []
    for nm, d in bolts.items():
        B = d[KEY[kind]]
        row = {}
        for c, cn in enumerate(case_names):
            b = B[:, :, c]
            if nm in have:
                ce, cw = _clamp(kind, nm, cn, b, axis, static.get(nm, {}), reqs.get(nm, {}),
                                float(info.get("bolt_preload_N", {}).get(nm, static.get(nm, {}).get("F_axial", 0.0))))
                warn += cw
            else:
                ce = {}
            if kind == "harmonic":
                mag = np.abs(b)
                j = int(np.argmax(mag[:, 0]))
                e = {"F_axial_amplitude": float(mag[j, 0]), "at_Hz": float(axis[j]),
                     "F_shear_amplitude": float(_phase_max(b[:, 1], b[:, 2]).max(initial=0.0)),
                     "M_bending_amplitude": float(max(_phase_max(b[:, 4], b[:, 5]).max(initial=0.0),
                                                      _phase_max(b[:, 6], b[:, 7]).max(initial=0.0))),
                     "M_torsion_amplitude": float(mag[:, 3].max(initial=0.0))}
                dyn, what = e["F_axial_amplitude"], "amplitude"
            elif kind == "random":
                var = trapz_weights(axis) @ b                                    # (8,)
                e = {"F_axial_rms": float(np.sqrt(var[0])), "F_axial_3sigma": float(3 * np.sqrt(var[0])),
                     "F_shear_rms": float(np.sqrt(var[1] + var[2])),
                     "M_bending_rms": float(np.sqrt(max(var[4] + var[5], var[6] + var[7]))),
                     "M_torsion_rms": float(np.sqrt(var[3]))}
                dyn, what = e["F_axial_3sigma"], "3 sigma"
            elif kind == "spectrum":
                p = b[0]
                e = {"F_axial_peak": float(p[0]), "F_shear_peak": float(np.hypot(p[1], p[2])),
                     "M_bending_peak": float(max(np.hypot(p[4], p[5]), np.hypot(p[6], p[7]))), "M_torsion_peak": float(p[3])}
                dyn, what = e["F_axial_peak"], "peak"
            else:                                                           # transient: totals at every step
                N = b[:, 0]
                jx, jn = int(np.argmax(N)), int(np.argmin(N))
                e = {"F_axial_max": float(N[jx]), "at_time_max_s": float(axis[jx]), "F_axial_min": float(N[jn]),
                     "at_time_min_s": float(axis[jn]), "F_axial_final": float(N[-1]),
                     "F_shear_max": float(np.hypot(b[:, 1], b[:, 2]).max()),
                     "M_bending_max": float(np.maximum(np.hypot(b[:, 4], b[:, 5]), np.hypot(b[:, 6], b[:, 7])).max()),
                     "M_torsion_max": float(np.abs(b[:, 3]).max()), "preload_N": float(info.get("bolt_preload_N", {}).get(nm, 0.0))}
                if e["F_axial_min"] < 0:
                    warn.append(f"bolt {nm}, case {cn!r}: the axial force falls to {e['F_axial_min']:.4g} N at "
                                f"{e['at_time_min_s']:.4g} s (compression: the joint opens; the bonded linear model is not valid there)")
                row[cn] = {**e, **ce}
                continue
            s0 = static.get(nm, {})
            N0 = float(s0.get("F_axial", 0.0))
            e.update({"static_F_axial": N0, "static_F_shear": float(s0.get("F_shear", 0.0)),
                      "static_M_bending": float(s0.get("M_bending", 0.0)), "F_axial_max": N0 + dyn, "F_axial_min": N0 - dyn})
            if N0 - dyn < 0:
                warn.append(f"bolt {nm}, case {cn!r}: static axial force {N0:.4g} N - dynamic {what} {dyn:.4g} N = "
                            f"{N0 - dyn:.4g} N < 0: the joint can separate (loss of clamping); the linear model with bonded "
                            "parts is not valid there")
            row[cn] = {**e, **ce}
        out[nm] = row
    return out, warn


def curves(kind: str, bolts: dict, axis: np.ndarray, case_names: list[str], bolt: str, case: str = "") -> dict:
    """The array of one bolt as compact JSON (complex: magnitude and phase in degrees)."""
    if bolt not in bolts:
        raise KeyError(f"no bolt {bolt!r} (bolts: {', '.join(bolts) or 'none'})")
    cs = case_indices(case_names, case)
    key = KEY[kind]
    v = bolts[bolt][key]
    units = [u + "^2/Hz" for u in UNITS] if kind == "random" else list(UNITS)
    ax = AXIS_NAMES.get(kind, "")
    return {"bolt": bolt, "kind": kind, "key": key, "axis": ax, "values": [_r(x) for x in axis] if ax else [],
            "components": list(COMPONENTS), "units": units, "cases": {case_names[c]: curve_json(v[:, :, c]) for c in cs}}
