"""Nastran frequency response deck of a FEAB harmonic analysis: SOL 111 (method modal) or SOL 108 (method direct), solid
models (tet10 and the parts outside the mesh of `extras`), for NX / Simcenter or MSC Nastran (MYSTRAN has no frequency
response, so the deck is not solved here).

The same model and the same excitation as the FEAB solution:
- the frequencies: `FREQ` with exactly the FEAB frequency points (its grid with the points around every mode), so both
  programs give the response at the same frequencies;
- the load columns of every case (the columns of `feab.analyses.harmonic`): a structural load (the FEAB nodal forces of
  the case, amplitude 1 at every frequency) and every `sine_base` excitation as its inertia load per 1 g, the FEAB vector
  -M r d of the free DOFs (`feab.analyses.harmonic.base_load_vector`: the fixed-base convention of the FEAB
  participation factors, without the coupling of the free DOFs with the base nodes through the consistent mass; a
  native Nastran model with an enforced base motion includes that coupling: a small difference, from the elements at
  the base); Each column = a static load set of FORCE / MOMENT cards
  (`LSEQ`, `LOADSET`) with an `RLOAD1` whose `TABLED1` holds its amplitude AT the FEAB frequencies (a sine table: the
  log-log interpolated level of FEAB, zero outside the table); the columns of a case are one `DLOAD` of its SUBCASE;
- damping: a modal damping ratio as `TABDMP1` (CRIT, `SDAMPING`), structural damping eta as `PARAM G`, Rayleigh a, b as
  `PARAM ALPHA1`, `ALPHA2` (NX, MSC: B = ALPHA1 M + ALPHA2 K);
- SOL 111: `EIGRL` with the number of elastic modes of the FEAB basis and `PARAM RESVEC YES` (residual vectors of the
  loads: the counterpart of the static correction of FEAB; the two are not identical, so the comparison has its own
  tolerance); SOL 108: the direct solution;
- output: `DISPLACEMENT(PLOT) = ALL` (complex, relative to the base); the absolute acceleration of the comparison is
  -w^2 u + the base acceleration.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from feab.discrete import DiscreteModel
from feab.post.sine import loglog
from feab_nastran import extras
from feab_nastran.bdf import SPC_SID, BdfError, _Cards, check_model, model_cards, text

G = 9810.0                                  # mm/s^2 per g (as feab.analyses._response)
METHOD_SID, FREQ_SID, SDAMP_SID, LOADSET_SID = 1, 2, 3, 4
DLOAD_SID0, RLOAD_SID0, EXCITE_SID0, LID0, TABLE_ID0 = 1000, 2000, 3000, 4000, 5000
RANDOM_SID0, PSD_TABLE_ID0 = 6000, 7000


def columns(dm: DiscreteModel) -> list[dict]:
    """The load columns of the cases: {case, kind ('load' | 'sine' | 'psd'), excitation} (the order of
    `feab.analyses.harmonic`; a random analysis has psd columns only)."""
    acc = dm.arrays.get("con_accel")
    out = []
    for k, name in enumerate(dm.case_names):
        if np.any(dm.F[:, k]) or (acc is not None and np.any(np.asarray(acc, float).reshape(3, -1)[:, k])):
            out.append({"case": k, "kind": "load", "excitation": None})
        for e in dm.info.get("excitation", {}).get(name, []):
            if e["kind"] not in ("sine", "psd"):
                raise BdfError(f"case {name!r}: a {e['kind']} excitation has no frequency response deck")
            out.append({"case": k, "kind": e["kind"], "excitation": e})
    if not out:
        raise BdfError("no load: give a force / pressure or a base excitation in a load case")
    if any(c["kind"] == "psd" for c in out) and not all(c["kind"] == "psd" for c in out):
        raise BdfError("a random deck takes random_base excitations only")
    return out


def amplitude(col: dict, f: np.ndarray) -> np.ndarray:
    """The amplitude of a column at the frequencies: 1 (a structural load, a random base column: the transfer function
    per g) or the sine base level in g."""
    e = col["excitation"]
    if e is None or col["kind"] == "psd":
        return np.ones(len(f))
    if e.get("g") is not None:
        return np.full(len(f), float(e["g"]))
    return loglog(e["table"], np.asarray(f, float))


def base_load(dm: DiscreteModel, lo, d) -> np.ndarray:
    """The FEAB base load of a unit acceleration (1 mm/s^2) along d on the extended DOFs (mesh, then the extra nodes):
    `feab.analyses.harmonic.base_load_vector` (-M r d of the free DOFs, the fixed-base convention of FEAB)."""
    from feab.analyses.harmonic import base_load_vector
    f = base_load_vector(dm, d)
    n_ext = 3 * len(dm.nodes) if lo is None else extras.extended_size(lo)
    if len(f) != n_ext:
        raise BdfError("the base load does not fit the extended DOFs of the deck")
    return f


def write_frequency_bdf(dm: DiscreteModel, path: str | Path, frequencies, title: str = "") -> dict:
    """Write the SOL 111 / 108 deck of a harmonic or random discrete model at the given frequencies (the FEAB grid).
    Random: one SUBCASE per random_base column (unit base acceleration of 1 g: the transfer functions), its PSD as RANDPS
    (J = K = the subcase, uncorrelated) + TABRND1 (LOG LOG, as FEAB) in the RANDOM set of its case."""
    check_model(dm)
    s = dm.info.get("settings", {})
    method = str(s.get("method", "modal"))
    if method not in ("modal", "direct"):
        raise BdfError(f"unknown harmonic method {method!r}")
    if "dT" in dm.arrays or np.any(dm.g):
        raise BdfError("a harmonic deck has no temperature change and no prescribed displacement")
    f = np.asarray(frequencies, float)
    if not len(f) or not (f > 0).all():
        raise BdfError("the frequencies must be positive")
    zeta, eta, ra, rb = (float(s.get(k, 0.0) or 0.0) for k in ("damping", "eta", "rayleigh_a", "rayleigh_b"))
    if method == "direct" and zeta > 0:
        raise BdfError("the direct method has no modal damping ratio")
    lam = dm.arrays.get("lam")
    if method == "modal" and lam is None:
        raise BdfError("the modal method needs the modal basis of the analysis")
    try:
        lo = extras.layout(dm)
    except extras.ExtrasError as e:
        raise BdfError(str(e)) from None
    cols = columns(dm)
    random = cols[0]["kind"] == "psd"
    # ------------------------------------------------------------------ executive and case control
    sol = 111 if method == "modal" else 108
    head = [f"SOL {sol}", "CEND", f"TITLE = {text(title) or 'FEAB model'}", "ECHO = NONE", "DISPLACEMENT(PLOT) = ALL",
            f"FREQUENCY = {FREQ_SID}", f"LOADSET = {LOADSET_SID}"]
    if method == "modal":
        head.append(f"METHOD = {METHOD_SID}")
        if zeta > 0:
            head.append(f"SDAMPING = {SDAMP_SID}")
    held_extra = lo is not None and lo.con is not None and bool(lo.con.extra_fixed.any())
    if dm.fixed.any() or held_extra:
        head.append(f"SPC = {SPC_SID}")
    if lo is not None and extras.has_mpc(lo, "modal"):
        head.append(f"MPC = {extras.MPC_SID}")
    if random:                                               # one subcase per column, the RANDOM set of its case
        for j, col in enumerate(cols):
            label = text(f"{dm.case_names[col['case']]} psd {j + 1}")
            head += [f"SUBCASE {j + 1}", f"  LABEL = {label}", f"  DLOAD = {DLOAD_SID0 + j}",
                     f"  RANDOM = {RANDOM_SID0 + col['case']}"]
    else:
        for k, case in enumerate(dm.case_names):
            if any(c["case"] == k for c in cols):
                head += [f"SUBCASE {k + 1}", f"  LABEL = {text(case) or f'case {k + 1}'}", f"  DLOAD = {DLOAD_SID0 + k}"]
    c = _Cards()
    c.lines += head + ["BEGIN BULK"]
    c.comment("written by FEAB (GPL-3.0-or-later); units mm, t, s, N, MPa")
    for name, v in (("POST", -1), ("COUPMASS", 1), ("GRDPNT", 0)):
        c.small("PARAM", [name, v])
    if method == "modal":
        c.small("PARAM", ["RESVEC", "YES"])
        c.small("EIGRL", [METHOD_SID, None, None, int(len(lam)), None, None, None, "MASS"])
        if zeta > 0:
            c.large("TABDMP1", [SDAMP_SID, "CRIT", None, None, None, None, None, None,
                                0.0, zeta, float(f.max()) * 10.0, zeta, "ENDT"])
    if eta > 0:
        c.large("PARAM", ["G", eta])
    if ra > 0:
        c.large("PARAM", ["ALPHA1", ra])
    if rb > 0:
        c.large("PARAM", ["ALPHA2", rb])
    for i in range(0, len(f), 1000):
        c.large("FREQ", [FREQ_SID, *(float(x) for x in f[i:i + 1000])])       # cards of one set add up
    # ------------------------------------------------------------------ the model (as the solid deck, masses as in SOL 103)
    mats_info, _, xinfo = model_cards(c, dm, "modal", lo, None, {})
    # ------------------------------------------------------------------ the load columns
    acc = dm.arrays.get("con_accel")
    dl: dict[int, list] = {}
    out_cols = []
    for j, col in enumerate(cols):
        k = col["case"]
        lid, exc, rid, tid = LID0 + j, EXCITE_SID0 + j, RLOAD_SID0 + j, TABLE_ID0 + j
        if col["kind"] == "load":
            vec = np.zeros(3 * len(dm.nodes) if lo is None else extras.extended_size(lo))
            vec[:3 * len(dm.nodes)] = dm.F[:, k]
            if lo is not None and acc is not None:
                a3 = np.asarray(acc, float).reshape(3, -1)[:, k]
                if np.any(a3):
                    v = extras.inertia_forces(dm, lo, a3)
                    v[:3 * len(dm.nodes)] = 0.0                    # the mesh part is in the FEAB loads already
                    vec += v
            scale = 1.0
        else:
            vec = base_load(dm, lo, col["excitation"]["direction"])
            scale = G                                              # the table holds g
        cards = extras.write_vector(c, lid, vec, len(dm.nodes), lo, scale)
        if not cards:
            c.large("FORCE", [lid, 1, None, 0.0, 1.0, 0.0, 0.0])
        c.small("LSEQ", [LOADSET_SID, exc, lid])
        c.small("RLOAD1", [rid, exc, None, None, tid])
        amp = amplitude(col, f)
        c.large("TABLED1", [tid, "LINEAR", "LINEAR", None, None, None, None, None,
                            *(float(v) for pair in zip(f, amp) for v in pair), "ENDT"])
        dl.setdefault(j if random else k, []).append(rid)
        if random:
            c.small("RANDPS", [RANDOM_SID0 + k, j + 1, j + 1, 1.0, 0.0, PSD_TABLE_ID0 + j])
            c.large("TABRND1", [PSD_TABLE_ID0 + j, "LOG", "LOG", None, None, None, None, None,
                                *(float(v) for pt in col["excitation"]["table"] for v in pt), "ENDT"])
        out_cols.append({"case": dm.case_names[k], "kind": col["kind"], "lseq_lid": lid, "rload": rid, "table": tid,
                         "cards": cards})
    for k, rids in dl.items():                                    # k = the case (harmonic) or the column (random)
        c.large("DLOAD", [DLOAD_SID0 + k, 1.0, *(v for r in rids for v in (1.0, r))])
    c.lines.append("ENDDATA")
    Path(path).write_text("\n".join(c.lines) + "\n", encoding="ascii", newline="\n")
    return {"sol": sol, "path": str(path), "method": method, "nodes": int(len(dm.nodes)), "elements": int(len(dm.tets)),
            "frequencies": int(len(f)), "modes": int(len(lam)) if method == "modal" else 0,
            "damping": {"zeta": zeta, "eta": eta, "rayleigh_a": ra, "rayleigh_b": rb}, "columns": out_cols,
            "random": random,
            "cases": ([{"subcase": j + 1, "name": dm.case_names[col["case"]], "dload": DLOAD_SID0 + j,
                        "random": RANDOM_SID0 + col["case"]} for j, col in enumerate(cols)] if random else
                      [{"subcase": k + 1, "name": n, "dload": DLOAD_SID0 + k} for k, n in enumerate(dm.case_names) if k in dl]),
            "materials": mats_info, "outside_mesh": xinfo, "units": "mm, t, s, N, MPa; tables in g (base) or 1 (loads)",
            "solver_note": "MYSTRAN has no frequency response: run the deck in NX / Simcenter or MSC Nastran"}
