"""Nonlinear statics in CalculiX: elastic-plastic materials (isotropic, linear kinematic or linear combined hardening),
optional geometric nonlinearity (NLGEOM), load-controlled steps, all in ONE ccx job (no restart).

Deck (in addition to the linear deck of `deck.py`, the same nodes, elements and material groups):
- `*PLASTIC, HARDENING=ISOTROPIC` after `*ELASTIC` for every material with a hardening table (true stress, equivalent
  plastic strain; the first plastic strain is 0, the stress stays constant beyond the last point - CalculiX 2.23 User's
  Manual, *PLASTIC); `HARDENING=KINEMATIC` (the table of the linear kinematic hardening) or `HARDENING=COMBINED` + `*CYCLIC
  HARDENING` (kinematic part in *PLASTIC, size of the yield surface in *CYCLIC HARDENING) for the material field
  `plastic_hardening`; these two need NLGEOM (CalculiX 2.23 gives wrong stresses without it - measured); a temperature
  table with an Re column (and a temperature load): the tables of every rule (and *CYCLIC HARDENING) once per point of
  the column with the temperature as the third value, scaled to Re(T) (`plastic_temperatures`);
- `*HYPERELASTIC, NEO HOOKE | MOONEY-RIVLIN | YEOH | OGDEN, N=1` in place of `*ELASTIC` for a hyperelastic material
  (`material_cards`; NLGEOM required), `*CREEP, LAW=NORTON` (A, n, m) after `*ELASTIC` / `*PLASTIC` for a creeping one;
- one `*STEP, INC=n[, NLGEOM]` + `*STATIC` (initial increment, step time 1, minimum, maximum increment) per entry of the
  step sequence; a step applies `factor x` the loads of its load case (`*CLOAD, OP=NEW`), `factor x` the prescribed
  displacements (`*BOUNDARY, OP=NEW`) and `factor x` the temperature change of the case. The state carries over from
  step to step (plastic strain, stresses), the loads of a step replace the loads of the step before, linear in the
  step time (load control);
- creep (`creep_time` > 0 and a material with *CREEP): after every load step a hold step `*VISCO, CETOL` of creep_time s
  with the same loads (no creep in a *STATIC step: measured); the load step lasts 1 s, so the total time t of the
  Norton law (CalculiX uses the total time: measured) is 1 s at the start of the first hold;
- `*CONTROLS, PARAMETERS=FIELD`: the residual criterion R_n (default of ccx 0.005, here the setting `residual_tol`) and the
  correction criterion C_n = 100 R_n;
- contact pairs (dm.info["contacts"], faces `ct{i}_s` / `ct{i}_m` = element + C3D10 face number): `*SURFACE, TYPE=ELEMENT`,
  `*SURFACE INTERACTION` + `*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR` (K) [+ `*FRICTION` mu, lambda], `*CONTACT PAIR,
  TYPE=SURFACE TO SURFACE`; per step `*CONTACT FILE` CDIS, CSTR and `*CONTACT PRINT` CF;
- a compression-only support (a pair with "ground"): the master is a generated rigid ground, one C3D10 per slave face
  (`ground_elements`: its face S1 = a copy of the slave face, the apex outside the part), nodes in the set NG{i} (not in
  NALL: not printed), held in every step by `*BOUNDARY` after the loads of the step (OP=NEW of the step would drop it);
- outputs only at the end of a step (`FREQUENCY=99999`; ccx always writes the last increment of a step): `*NODE PRINT`
  U, RF (.dat, 7 significant digits) and `*EL FILE` S, PEEQ (.frd, nodal values extrapolated and averaged by ccx).

User text (titles, case, material and contact names) appears only in comment lines and on the title line of *HEADING,
through `deck.text`.
"""
from __future__ import annotations

import json
import re
import shutil
from pathlib import Path

import numpy as np

from feab.backends.calculix import constraints as ccxcon
from feab.backends.calculix import deck, frd
from feab.backends.calculix.check import CCX_TO_FEAB_S, prepare
from feab.backends.calculix.deck import REAL, DeckError, _f, _lines
from feab.backends.calculix.run import CcxError, run_ccx
from feab.discrete import DiscreteModel

JOB = "feab_nl"
EPS_PL_END = 1.0                            # last plastic strain of a bilinear table (the line goes on to 100 %)


def plastic_table(mat: dict, E: float) -> list[tuple[float, float]] | None:
    """Hardening table (stress, plastic strain) of a material dict, or None (elastic).

    `plastic_curve` (if given) is used as it is; otherwise Re > 0 gives the bilinear curve: yield at Re, plastic
    hardening modulus H = E Et / (E - Et) (Et = tangent modulus of the total strain, 0 = perfectly plastic)."""
    curve = [tuple(map(float, p)) for p in (mat.get("plastic_curve") or [])]
    name = mat.get("name", "?")
    if curve:
        if curve[0][1] != 0.0:
            raise DeckError(f"material {name!r}: the first plastic strain of plastic_curve must be 0")
        if any(b[1] <= a[1] for a, b in zip(curve, curve[1:])):
            raise DeckError(f"material {name!r}: the plastic strains of plastic_curve must increase")
        if any(s <= 0 for s, _ in curve) or any(b[0] < a[0] for a, b in zip(curve, curve[1:])):
            raise DeckError(f"material {name!r}: the stresses of plastic_curve must be positive and not decrease")
        return curve
    Re = float(mat.get("Re", 0.0) or 0.0)
    if Re <= 0:
        return None
    Et = float(mat.get("plastic_Et", 0.0) or 0.0)
    if Et <= 0:
        return [(Re, 0.0)]
    if Et >= E:
        raise DeckError(f"material {name!r}: plastic_Et {Et:g} MPa must be below E {E:g} MPa")
    H = E * Et / (E - Et)
    return [(Re, 0.0), (Re + H * EPS_PL_END, EPS_PL_END)]


HARDENING_RULES = ("isotropic", "kinematic", "combined")


def hardening_cards(mat: dict, table: list[tuple[float, float]] | None) -> dict | None:
    """The hardening rule of a material dict and the tables of its CalculiX cards, or None (elastic).

    {'rule', 'plastic' (the *PLASTIC table), 'cyclic' (the *CYCLIC HARDENING table or None)}:
    - isotropic: *PLASTIC = `table`;
    - kinematic: *PLASTIC, HARDENING=KINEMATIC = `table` (linear hardening only: at most two points);
    - combined: linear hardening H = (s1 - s0) / e1 split by `plastic_kinematic_share` b: *PLASTIC, HARDENING=COMBINED =
      (s0, 0), (s0 + b H e1, e1) (the kinematic part), *CYCLIC HARDENING = (s0, 0), (s0 + (1 - b) H e1, e1) (the size of
      the yield surface). The CalculiX meaning of the two tables was measured: see docs/methods, nonlinear_static."""
    if not table:
        return None
    name = mat.get("name", "?")
    rule = str(mat.get("plastic_hardening") or "isotropic")
    if rule not in HARDENING_RULES:
        raise DeckError(f"material {name!r}: plastic_hardening {rule!r} is not one of {', '.join(HARDENING_RULES)}")
    if rule == "isotropic":
        return {"rule": rule, "plastic": list(table), "cyclic": None}
    if len(table) > 2:
        raise DeckError(f"material {name!r}: {rule} hardening needs linear hardening (Re and plastic_Et, or a plastic_curve "
                        "of at most two points)")
    if rule == "kinematic":
        return {"rule": rule, "plastic": list(table), "cyclic": None}
    b = float(mat.get("plastic_kinematic_share", 0.5))
    if not 0.0 <= b <= 1.0:
        raise DeckError(f"material {name!r}: plastic_kinematic_share must be between 0 and 1")
    s0 = table[0][0]
    if len(table) == 1:
        return {"rule": rule, "plastic": [(s0, 0.0)], "cyclic": [(s0, 0.0)]}
    s1, e1 = table[1]
    dH = (s1 - s0)
    return {"rule": rule, "plastic": [(s0, 0.0), (s0 + b * dH, e1)], "cyclic": [(s0, 0.0), (s0 + (1.0 - b) * dH, e1)],
            "kinematic_share": b}


def plastic_temperatures(dm: DiscreteModel, mi: int, yield0: float) -> list[tuple[float, float]] | None:
    """[(T, Re(T) / yield0)] at the points of the Re column of the temperature table of material `mi` (yield0 = the first
    stress of its hardening table), or None (no table, no Re column or no temperature load: the constant curve)."""
    from feab.kernel import temperature as kt
    tabs = dm.info.get("temperature_tables") or []
    if "T_ref" not in dm.arrays or mi >= len(tabs) or not kt.given(tabs[mi], "Re") or not yield0 > 0:
        return None
    T, Re = kt.points(tabs[mi], "Re")
    return [(float(t), float(r) / yield0) for t, r in zip(T, Re)]


NO_TERM = 1e20                      # 1/MPa: a compressibility D so large that its term 1 / D vanishes
HYPER_CARD = {"neo_hooke": "NEO HOOKE", "mooney_rivlin": "MOONEY-RIVLIN", "yeoh": "YEOH", "ogden": "OGDEN, N=1"}


def material_cards(mat: dict) -> tuple[str, str]:
    """(*HYPERELASTIC card, *CREEP card) of a material dict ('' = none). Data lines in the order of the CalculiX 2.23
    manual: NEO HOOKE C10, D1; MOONEY-RIVLIN C10, C01, D1; YEOH C10, C20, C30, D1, D2, D3 (the terms (J - 1)^4 / D2 and
    (J - 1)^6 / D3 are left out: D = `NO_TERM`, CalculiX 2.24 refuses 0); OGDEN, N=1 mu1,
    alpha1, D1; *CREEP, LAW=NORTON A, n, m (eps_cr' = A sigma^n t^m, t = the total time). The constants are checked by
    `Material.validate`."""
    from feab.model.project import HYPERELASTIC
    kind = mat.get("hyperelastic") or ""
    hyper = ""
    if kind:
        v = [float(mat.get(f"hyper_{k}") or 0.0) for k in HYPERELASTIC[kind]] + ([NO_TERM, NO_TERM] if kind == "yeoh" else [])
        hyper = f"*HYPERELASTIC, {HYPER_CARD[kind]}\n" + ", ".join(map(_f, v)) + "\n"
    A = float(mat.get("creep_A") or 0.0)
    creep = (f"*CREEP, LAW=NORTON\n{_f(A)}, {_f(float(mat.get('creep_n', 1.0)))}, {_f(float(mat.get('creep_m') or 0.0))}\n"
             if A > 0 else "")
    return hyper, creep


def needs_nlgeom(rules) -> bool:
    """CalculiX 2.23 gives wrong stresses for kinematic and combined hardening without NLGEOM (measured: a monotonic
    uniaxial path gave 181 MPa in place of 309 MPa), so these rules run with NLGEOM."""
    return any(r and r["rule"] != "isotropic" for r in rules)


def parse_sequence(text: str, case_names: list[str]) -> list[tuple[int, float]]:
    """'Case*factor, Case*factor, ...' -> [(case index, factor)]; an entry without '*' has the factor 1; an empty text =
    every load case once with the factor 1. Case names are matched exactly (spaces at the ends ignored)."""
    if not text.strip():
        return [(k, 1.0) for k in range(len(case_names))]
    out = []
    for entry in text.split(","):
        e = entry.strip()
        if not e:
            continue
        name, _, fac = e.rpartition("*") if "*" in e else (e, "", "1")
        name = name.strip()
        if name not in case_names:
            raise DeckError(f"step sequence: no load case {name!r} (cases: {', '.join(case_names)})")
        try:
            f = float(fac)
        except ValueError:
            raise DeckError(f"step sequence: {fac!r} is not a factor") from None
        out.append((case_names.index(name), f))
    if not out:
        raise DeckError("step sequence: no step")
    return out


def step_names(seq, case_names) -> list[str]:
    return [f"Step {j + 1}: {case_names[k]} x{f:g}" for j, (k, f) in enumerate(seq)]


def check_options(nlgeom: bool, rules, extras) -> None:
    """The material models that need NLGEOM (CalculiX 2.23: kinematic and combined hardening; hyperelasticity)."""
    if needs_nlgeom(rules) and not nlgeom:
        raise DeckError("kinematic and combined hardening need NLGEOM in CalculiX 2.23")
    if any(h for h, _ in extras) and not nlgeom:
        raise DeckError("a hyperelastic material needs NLGEOM")


def model_part(dm: DiscreteModel, tables: list, *, title: str = "", rules: list | None = None, extras: list | None = None,
               default_title: str = "FEAB nonlinear model", damping: tuple[float, float] | None = None,
               rigid_bodies: bool = False) -> dict:
    """The model definition shared by the nonlinear procedures (`write_nonlinear_deck`, `dynamic.write_dynamic_deck`):
    heading, nodes, elements, the materials with their inelastic cards (*PLASTIC per rule and temperature, *CYCLIC
    HARDENING, *HYPERELASTIC, *CREEP; `damping` = (alpha, beta) adds *DAMPING, ALPHA, BETA = Rayleigh damping of the
    direct integration to every material), the constraint equations (bolts, rigid faces) and the contact pairs with
    their generated rigid grounds. Returns {'cards' (list), 'materials', 'plan' (constraints or None), 'pairs',
    'grounds' (*BOUNDARY lines of the ground nodes), 'nodes', 'elements' (the last node and element numbers)}."""
    rules, extras = list(rules or []), list(extras or [])
    dT = dm.arrays.get("dT")
    damp = "" if damping is None else f"*DAMPING, ALPHA={_f(damping[0])}, BETA={_f(damping[1])}\n"

    def plastic(mi, rho, a):
        tab = tables[mi] if mi < len(tables) else None
        rule = (rules[mi] if mi < len(rules) else None) if tab else None
        rule = rule or ({"rule": "isotropic", "plastic": tab, "cyclic": None} if tab else None)
        cards = ""
        temps = plastic_temperatures(dm, mi, rule["plastic"][0][0]) if rule else None
        if temps:              # the hardening tables scaled to the yield Re(T) at each point of the Re column (every rule)
            def scaled(rows):
                return "".join(_lines("%s, %s, %s", ((_f(f * s), _f(e), _f(T)) for s, e in rows)) for T, f in temps)
            cards = f"*PLASTIC, HARDENING={rule['rule'].upper()}\n" + scaled(rule["plastic"])
            if rule["cyclic"]:
                cards += "*CYCLIC HARDENING\n" + scaled(rule["cyclic"])
        elif rule:
            cards = f"*PLASTIC, HARDENING={rule['rule'].upper()}\n" + _lines("%s, %s", ((_f(s), _f(e)) for s, e in rule["plastic"]))
            if rule["cyclic"]:
                cards += "*CYCLIC HARDENING\n" + _lines("%s, %s", ((_f(s), _f(e)) for s, e in rule["cyclic"]))
        hyper, creep = extras[mi] if mi < len(extras) else ("", "")
        return hyper + cards + creep + damp, {"plastic": tab, "hardening": rule["rule"] if rule else None,
                                              **({"hyperelastic": hyper.split("\n")[0][15:]} if hyper else {}),
                                              **({"creep": creep.split("\n")[1]} if creep else {})}

    out, mats, _ = deck.model_cards(dm, title, default_title, dT, plastic)
    cp = ccxcon.plan(dm, deck.n_elements(dm) + 1, rigid_bodies)
    nn, ne = len(dm.nodes), deck.n_elements(dm)                # the ground: node and element numbers after the model
    if cp is not None:
        out.append(ccxcon.model_cards(cp))
        nn, ne = nn + cp.n_nodes, ne + sum(len(r) + 1 for r in cp.modes)
    pairs = contact_pairs(dm)
    grounds = []
    for i, c in enumerate(pairs, 1):
        out.append(f"** contact {i}: {deck.text(c['name'])}\n")
        for side, tag in (("s", "CS"), ("m", "CM")):
            if side == "m" and c["ground"]:
                gx, gt = ground_elements(dm.nodes, dm.tets, dm.arrays[f"ct{i - 1}_s"])
                ids = np.arange(ne + 1, ne + 1 + len(gt))
                out.append(f"*NODE, NSET=NG{i}\n" + _lines(f"%d, {REAL}, {REAL}, {REAL}", zip(range(nn + 1, nn + 1 + len(gx)),
                                                                                   *np.asarray(gx, np.float64).T.tolist())))
                out.append(f"*ELEMENT, TYPE=C3D10, ELSET=EGR{i}\n" + _lines("%d" + ", %d" * 10, np.column_stack([ids, gt + nn + 1])))
                out.append(f"*SOLID SECTION, ELSET=EGR{i}, MATERIAL=M1\n*SURFACE, NAME=CM{i}, TYPE=ELEMENT\n"
                           + _lines("%d, S1", ids[:, None]))
                grounds.append(f"NG{i}, 1, 3\n")
                nn, ne = nn + len(gx), ne + len(gt)
                continue
            ef = dm.arrays[f"ct{i - 1}_{side}"]
            out.append(f"*SURFACE, NAME={tag}{i}, TYPE=ELEMENT\n" + _lines("%d, S%d", np.asarray(ef, np.int64).reshape(-1, 2) + [1, 0]))
        out.append(f"*SURFACE INTERACTION, NAME=SI{i}\n*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR\n{_f(c['K'])}\n")
        if c["mu"] > 0:
            out.append(f"*FRICTION\n{_f(c['mu'])}, {_f(c['lambda'])}\n")
        out.append(f"*CONTACT PAIR, INTERACTION=SI{i}, TYPE=SURFACE TO SURFACE\nCS{i}, CM{i}\n")
        if c["interference"]:                             # the gap of the pair = - interference (a press fit)
            out.append(f"*CLEARANCE, MASTER=CM{i}, SLAVE=CS{i}, VALUE={_f(-c['interference'])}\n")
    return {"cards": out, "materials": mats, "plan": cp, "pairs": pairs, "grounds": grounds, "nodes": nn, "elements": ne}


def write_nonlinear_deck(dm: DiscreteModel, path: str | Path, seq: list[tuple[int, float]], tables: list, *,
                         nlgeom: bool = False, dt0: float = 0.1, dt_min: float = 1e-5, dt_max: float = 1.0,
                         max_inc: int = 100, residual_tol: float = 1e-5, title: str = "", rules: list | None = None,
                         every_increment: bool = False, anchors: np.ndarray | None = None, extras: list | None = None,
                         creep_time: float = 0.0, creep_tol: float = 1e-5, creep_dt_max: float = 0.01,
                         rigid_bodies: bool = False, output_times=None) -> dict:
    """Write the deck; `tables[m]` = hardening table of material m (None = elastic), `rules[m]` = `hardening_cards` of
    material m (None or missing = isotropic with `tables[m]`); `every_increment` = output after every increment (the load
    path of a limit load analysis), else at the end of a step. A step (-1, 0) of `seq` = the bolt preload step (no load
    of a case; `feab.backends.calculix.constraints`), `anchors` = the bolt anchors held at these displacements (a linear
    job, from its preload job). `extras[m]` = `material_cards` of material m; `creep_time` > 0: every step is followed by a
    hold step `*VISCO, CETOL=creep_tol` of creep_time s with the same loads (`creep_dt_max` = its largest increment as a
    fraction of creep_time). `output_times` (total times; step j runs over (j - 1, j]): the fields are written at these
    times and at the end of every step (*TIME POINTS, TIME=TOTAL TIME), not only at the step ends; info["frame_times"]
    = all of them. `rigid_bodies`: rigid faces as *RIGID BODY (`constraints.plan`). The reference nodes (the extra nodes
    of the rigid faces) are printed after every increment (*NODE PRINT, NSET=NREF: their history). Returns what was
    written."""
    deck.check_model(dm, constraints=True)
    rules, extras = list(rules or []), list(extras or [])
    check_options(nlgeom, rules, extras)
    if creep_time < 0 or creep_time > 0 and not (0 < creep_tol < 1 and 0 < creep_dt_max <= 1):
        raise DeckError("creep: creep_time >= 0, 0 < creep_tol < 1 and 0 < creep_max_increment <= 1 are required")
    if not 0 < dt_min <= dt0 <= dt_max <= 1:
        raise DeckError("increments: 0 < min_increment <= initial_increment <= max_increment <= 1 is required")
    if max_inc < 1:
        raise DeckError("max_increments must be at least 1")
    if not 0 < residual_tol < 0.1:
        raise DeckError("residual_tol must be between 0 and 0.1")
    dT = dm.arrays.get("dT")
    mp = model_part(dm, tables, title=title, rules=rules, extras=extras, rigid_bodies=rigid_bodies)
    out, mats, cp, pairs, grounds = mp["cards"], mp["materials"], mp["plan"], mp["pairs"], mp["grounds"]
    if any(k < 0 for k, _ in seq) and not (cp and cp.preloaded):
        raise DeckError("a preload step without a preloaded bolt")
    fixed = np.nonzero(dm.fixed)[0]
    nl = ", NLGEOM" if nlgeom else ""
    creeps = creep_time > 0 and any(c for _, c in extras)
    el_vars = "S, PEEQ" if any(tables) or creeps else "S"     # PEEQ without an inelastic material is a ccx warning
    fq = 1 if every_increment else 99999
    T = creep_time if creeps else 0.0
    ends = np.cumsum([1.0 + (T if k >= 0 else 0.0) for k, _ in seq])
    frames = None
    if output_times is not None and len(output_times):
        if T:
            raise DeckError("output_times with creep hold steps: not written yet")
        ts = sorted({round(float(t), 12) for t in output_times if 0.0 < float(t) <= ends[-1] + 1e-12} | set(ends.round(12).tolist()))
        frames = ts
        out.append("*TIME POINTS, NAME=TOUT, TIME=TOTAL TIME\n" + "".join(
            ", ".join(_f(t) for t in ts[i:i + 6]) + "\n" for i in range(0, len(ts), 6)))
    at = "TIME POINTS=TOUT" if frames else f"FREQUENCY={fq}"
    outputs = (f"*NODE PRINT, NSET=NALL, {'FREQUENCY=1' if every_increment else at}\nU, RF\n"
               f"*EL FILE, {at}\n{el_vars}\n")
    if cp is not None and cp.con.n_extra:                # the reference nodes after every increment: their history
        ref = [len(dm.nodes) + i + 1 for i in range(cp.con.n_extra)]
        out.append("*NSET, NSET=NREF\n" + "".join(", ".join(map(str, ref[i:i + 16])) + "\n" for i in range(0, len(ref), 16)))
        outputs += "*NODE PRINT, NSET=NREF, FREQUENCY=1\nU, RF\n"
    if pairs:
        cat = at if frames else "FREQUENCY=99999"
        outputs += f"*CONTACT FILE, {cat}\nCDIS, CSTR\n" + "".join(
            f"*CONTACT PRINT, SLAVE=CS{i}, MASTER=CM{i}, {cat}\nCF\n" for i in range(1, len(pairs) + 1))
    controls = controls_card(residual_tol)
    for j, (k, fac) in enumerate(seq):
        op = "" if j == 0 else ", OP=NEW"
        what = "the bolt preload" if k < 0 else f"load case {deck.text(dm.case_names[k])} x {fac:g}"
        out.append(f"** step {j + 1}: {what}\n"
                   f"*STEP, INC={int(max_inc)}{nl}\n*STATIC\n{_f(dt0)}, {_f(1.0)}, {_f(dt_min)}, {_f(dt_max)}\n"
                   + controls + deck.load_cards(dm, max(k, 0), op, dT, fac if k >= 0 else 0.0)
                   + ("*BOUNDARY\n" + "".join(grounds) if grounds else "")
                   + (ccxcon.step_cards(cp, fac if k >= 0 else 0.0, k < 0, j == 0, anchors,
                                        dm.arrays["case_extra_g"][:, k] if k >= 0 and "case_extra_g" in dm.arrays else None)
                      if cp is not None else "")
                   + outputs + "*END STEP\n")
        if T and k >= 0:                                  # creep under the loads of the step (they stay, no OP=NEW)
            dtc = min(dt0, creep_dt_max)
            out.append(f"** step {j + 1}: creep for {T:g} s\n*STEP, INC={max(int(max_inc), int(np.ceil(2 / creep_dt_max)))}{nl}\n"
                       f"*VISCO, CETOL={_f(creep_tol)}\n{_f(dtc * T)}, {_f(T)}, {_f(min(dt_min, dtc) * T)}, {_f(creep_dt_max * T)}\n"
                       + controls + outputs + "*END STEP\n")
    Path(path).write_text("".join(out), encoding="ascii", newline="\n")
    return {"procedure": "nonlinear_static", "nodes": len(dm.nodes), "elements": deck.n_elements(dm), "materials": mats,
            "boundary_dofs": int(len(fixed)), "steps": len(seq), "nlgeom": bool(nlgeom), "thermal": dT is not None,
            "contacts": pairs, "creep_time_s": T, "step_end_times": ends.tolist(), "frame_times": frames,
            "constraints": None if cp is None else
            {"extra_nodes": int(cp.con.n_extra), "equations": int(len(cp.con.dep)), "bolts": len(cp.axial),
             "added_nodes": int(cp.n_nodes), "rigid_bodies": len(cp.rigid)}, "_plan": cp}


def controls_card(residual_tol: float) -> str:
    """*CONTROLS, PARAMETERS=FIELD: the residual criterion R_n and the correction criterion C_n = 100 R_n."""
    return f"*CONTROLS, PARAMETERS=FIELD\n{_f(residual_tol)}, {_f(100 * residual_tol)}\n"


K_FACTOR = 10.0                             # penalty stiffness K = 10 x the smallest E per mm (FEA Studio default)
LAMBDA_FACTOR = 0.01                        # stick slope of the friction lambda = K / 100


def ground_elements(nodes: np.ndarray, tets: np.ndarray, faces: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The rigid ground of a compression-only support: per face (element e, C3D10 face number f) one tet10 whose face
    1-2-3 (S1) is the face (its nodes copied once, shared by neighbouring faces), the apex at the height of the mean edge
    length outside the part (away from the corner of e opposite the face). Returns (node coordinates, tets into them)."""
    from feab.mesh.transfer import FACES6, TET_OPPOSITE
    e, f = faces[:, 0], faces[:, 1] - 1
    fn = tets[e[:, None], FACES6[f]]                                   # (m, 6) a, b, c, ab, bc, ca
    x = nodes[fn[:, :3]]
    c = x.mean(axis=1)
    nrm = np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])
    inward = np.einsum("ij,ij->i", nrm, c - nodes[tets[e, TET_OPPOSITE[f]]]) < 0
    nrm[inward] *= -1                                                  # away from the part
    nrm /= np.linalg.norm(nrm, axis=1)[:, None]
    apex = c + np.linalg.norm(x - np.roll(x, 1, axis=1), axis=2).mean(axis=1)[:, None] * nrm
    fn[inward] = fn[inward][:, [0, 2, 1, 5, 4, 3]]    # C3D10: the apex on the right-hand side of a, b, c (positive volume)
    uniq, base = np.unique(fn, return_inverse=True)
    base = base.reshape(-1, 6)
    m, nu = len(fn), len(uniq)
    gx = np.vstack([nodes[uniq], apex, ((nodes[fn[:, :3]] + apex[:, None]) / 2).reshape(-1, 3)])
    mid = nu + m + 3 * np.arange(m)[:, None] + np.arange(3)            # a-apex, b-apex, c-apex
    return gx, np.column_stack([base[:, :3], nu + np.arange(m), base[:, 3:], mid])


def contact_pairs(dm: DiscreteModel) -> list[dict]:
    """The contact pairs of the discrete model with their penalty K [MPa/mm] and stick slope lambda [MPa/mm]."""
    if not dm.info.get("contacts"):
        return []
    Emin = min(deck.elastic_constants(C)[0] for C in dm.Ctab)
    out = []
    for c in dm.info["contacts"]:
        K = float(c.get("stiffness") or 0.0) or K_FACTOR * Emin
        out.append({"name": c["name"], "slave": c["slave"], "master": c["master"], "mu": float(c.get("mu", 0.0)),
                    "K": K, "lambda": LAMBDA_FACTOR * K, "interference": float(c.get("interference", 0.0)),
                    "ground": bool(c.get("ground", False)),
                    **({"weld_root": c["weld_root"], "welds": c["welds"]} if c.get("weld_root") else {})})
    return out


_STAT = re.compile(r"statistics for slave set (\S+),\s*master set (\S+) and time\s+(\S+)", re.I)
_NUM = re.compile(r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?")


def read_contact_forces(dat: str | Path, text: str | None = None) -> list[dict]:
    """*CONTACT PRINT CF blocks of the .dat: [{'slave', 'master', 'time', 'force' (3,) on the slave face, 'moment',
    'center', 'normal' (mean normal of the slave face)}] (12 numbers after the heading, the layout of CalculiX 2.23).
    `text` = the text of the .dat when it is already read (`frd.read_dat_text`, line ends as on disk)."""
    txt = frd.read_dat_text(dat) if text is None else text
    out = []
    for m in _STAT.finditer(txt):
        win = txt[m.end(): m.end() + 3000].replace("\r\n", "\n").replace("\r", "\n")[:1500]   # 1500 characters of LF text
        nums = [float(x.replace("D", "E").replace("d", "E")) for x in _NUM.findall(win)[:12]]
        if len(nums) == 12:
            out.append({"slave": m.group(1).upper(), "master": m.group(2).upper(), "time": float(m.group(3).replace("D", "E")),
                        "force": np.array(nums[0:3]), "moment": np.array(nums[3:6]), "center": np.array(nums[6:9]),
                        "normal": np.array(nums[9:12])})
    return out


STATUS_OPEN, STATUS_SLIP, STATUS_STICK = 0, 1, 2
SLIP_REL = 1e-3                             # |shear| >= (1 - SLIP_REL) mu p counts as slipping


def contact_results(wd: Path, blocks, pairs: list[dict], n: int, ns: int, slave_nodes: list | None = None,
                    ends=None, dat_text: str | None = None) -> dict:
    """Nodal contact fields of the slave nodes per step (frd block CONTACT: COPEN, CSLIP1, CSLIP2, CPRESS, CSHEAR1,
    CSHEAR2; 0 at the other nodes) and the force of every pair from *CONTACT PRINT CF (on the slave face; no row = open: 0).
    `slave_nodes[i]` = node indices of the slave face of pair i: stick / slip of a node uses the mu of its own pair;
    `dat_text` = the text of the .dat when it is already read."""
    cblk = _by_step([b for b in blocks if b.name == "CONTACT"], ns, lambda b: b.time, ends)
    return {"contact_fields": contact_fields(cblk, pairs, n, slave_nodes),
            "contact_forces": pair_forces(wd, pairs, ns, ends, dat_text),
            "contact_blocks_read": all(b is not None for b in cblk)}


def contact_fields(cblk: list, pairs: list[dict], n: int, slave_nodes: list | None = None) -> dict:
    """The contact fields (n, len(cblk)) of the CONTACT blocks of the steps / frames (None = no block: zero; see
    `contact_results`)."""
    ns = len(cblk)
    fields = {k: np.zeros((n, ns)) for k in ("contact_pressure", "contact_opening", "contact_slip", "contact_shear",
                                             "contact_status")}
    for j, b in enumerate(cblk):
        if b is None:
            continue
        v = frd.nodal(b, n, 6)
        fields["contact_opening"][:, j] = v[:, 0]
        fields["contact_slip"][:, j] = np.hypot(v[:, 1], v[:, 2])
        fields["contact_pressure"][:, j] = v[:, 3]
        fields["contact_shear"][:, j] = np.hypot(v[:, 4], v[:, 5])
    # status per node with the mu of its own pair (a node on the slave faces of two pairs: the larger mu); nodes outside
    # every listed slave face (no slave_nodes given) take the largest mu of the pairs
    mu = np.full(n, max((c["mu"] for c in pairs), default=0.0))
    if slave_nodes is not None:
        own = np.full(n, -1.0)
        for c, nodes in zip(pairs, slave_nodes):
            idx = np.asarray(nodes, np.int64)
            own[idx] = np.maximum(own[idx], c["mu"])
        mu = np.where(own >= 0, own, mu)
    mu = mu[:, None]
    p, t = fields["contact_pressure"], fields["contact_shear"]
    st = np.where(p > 0, STATUS_STICK, STATUS_OPEN).astype(float)
    st[(p > 0) & ((mu == 0) | (t >= (1 - SLIP_REL) * mu * p))] = STATUS_SLIP
    fields["contact_status"] = st
    return fields


def pair_forces(wd: Path, pairs: list[dict], ns: int, ends=None, dat_text: str | None = None) -> dict:
    """{pair name: [per step / frame {'force_N', 'normal_N', 'tangential_N', 'normal'}]} from *CONTACT PRINT CF of the
    .dat (the last row of every step / frame by `_by_step`; no row = open: 0; `dat_text` = its text when already read)."""
    cf = read_contact_forces(wd / f"{JOB}.dat", dat_text)
    forces = {}
    for i, c in enumerate(pairs, 1):
        rows = _by_step([x for x in cf if x["slave"] == f"CS{i}" and x["master"] == f"CM{i}"], ns, lambda x: x["time"], ends)
        per = []
        for r in rows:
            if r is None:                     # no *CONTACT PRINT row: no contact element active, the pair is open
                per.append({"force_N": [0.0, 0.0, 0.0], "normal_N": 0.0, "tangential_N": 0.0, "normal": None})
                continue
            nrm = r["normal"] / max(float(np.linalg.norm(r["normal"])), 1e-300)
            fn = float(r["force"] @ nrm)
            per.append({"force_N": [float(x) for x in r["force"]], "normal_N": abs(fn),
                        "tangential_N": float(np.linalg.norm(r["force"] - fn * nrm)), "normal": [float(x) for x in nrm]})
        forces[c["name"]] = per
    return forces


def _slave_nodes(dm: DiscreteModel) -> list[np.ndarray]:
    """Nodes of the slave face of every contact pair (`ct{i}_n`; an older model without it: the corner nodes of
    `ct{i}_s` = element, face number 1..4)."""
    from feab.mesh.worker import TET_FACES
    out = []
    for i in range(len(dm.info["contacts"])):
        if f"ct{i}_n" in dm.arrays:
            out.append(np.asarray(dm.arrays[f"ct{i}_n"], np.int64))
            continue
        ef = np.asarray(dm.arrays[f"ct{i}_s"], np.int64).reshape(-1, 2)
        faces = np.asarray(TET_FACES)[ef[:, 1] - 1]                      # (m, 3) local corner indices
        out.append(np.unique(np.take_along_axis(dm.tets[ef[:, 0], :4], faces, axis=1)))
    return out


def _by_step(items, nsteps: int, time_of, ends=None):
    """The last item of every step (step j runs over the total time (ends[j - 1], ends[j]], default (j, j + 1]; a step
    that stopped early: its last converged increment). The tolerance of the printed times is relative (the frames of a
    dynamic step may lie microseconds apart)."""
    out = [None] * nsteps
    last = [-1.0] * nsteps
    ends = np.arange(1.0, nsteps + 1.0) if ends is None else np.asarray(ends, float)
    for it in items:
        t = time_of(it)
        j = int(np.searchsorted(ends + 1e-6 * np.abs(ends), t))
        if 0 <= j < nsteps and t >= last[j]:
            out[j], last[j] = it, t
    return out


def last_blocks(path: Path, names, nsteps: int, ends=None) -> dict[str, list]:
    """{name: the last .frd result block of every step (`_by_step`; None = none)} of the names, only those blocks parsed
    (with an output of every increment the others are located and skipped)."""
    with frd.FrdFile(path) as fr:
        return {nm: [None if r is None else fr.read(r)
                     for r in _by_step([r for r in fr.refs if r.name == nm], nsteps, lambda r: r.time, ends)] for nm in names}


def reference_history(dat: dict, refs: list[dict], n: int) -> dict:
    """The history of the reference points from the *NODE PRINT blocks of their nodes ({kind: [(time, ids, values)]}):
    {'<selection> @ (x, y, z)': [{time, U, UR (the rotations: the displacements of the ROT node), RF, RM}]} for the
    reference points `refs` ({selection, point, pair}: `DiscreteModel.info['reference_points']`, or with ref_node /
    rot_node as in the map of the deck export); n = the mesh nodes (REF = n + 2 pair + 1, ROT = n + 2 pair + 2)."""
    out = {}
    for rp in refs:
        ref = int(rp.get("ref_node") or n + 2 * int(rp["pair"]) + 1)
        rot = int(rp.get("rot_node") or ref + 1)
        rows: dict[float, dict] = {}
        for kind, (a, b) in (("displacements", ("U", "UR")), ("forces", ("RF", "RM"))):
            for t, ids, vals in dat.get(kind, []):
                for key, node in ((a, ref), (b, rot)):
                    hit = np.flatnonzero(ids == node)
                    if len(hit):
                        rows.setdefault(round(float(t), 12), {})[key] = [float(x) for x in vals[hit[0]]]
        if rows:
            out[f"{rp['selection']} @ ({', '.join(f'{c:g}' for c in rp['point'])})"] = [
                {"time": t, **v} for t, v in sorted(rows.items())]
    return out


def reference_stiffness(history: dict, last: int = 3) -> dict:
    """The tangent stiffness of every held component of the reference points in the last increments of their history:
    {point: {component: [dRF/du of the last `last` increments]}} (N/mm; a component whose displacement changes). A drop
    to zero or below on a displacement-controlled path = a limit point (snap-through) of the structure."""
    out = {}
    for name, rows in history.items():
        u = np.array([r.get("U", [np.nan] * 3) for r in rows], float)
        f = np.array([r.get("RF", [np.nan] * 3) for r in rows], float)
        if len(u) < 2:
            continue
        du, df = np.diff(u, axis=0), np.diff(f, axis=0)
        comps = {}
        for c, ax in enumerate("xyz"):
            ok = np.abs(du[:, c]) > 1e-12
            if ok.sum() >= 1 and np.abs(f[:, c]).max() > 0:
                k = (df[ok, c] / du[ok, c])[-last:]
                comps[f"u{ax}"] = [float(x) for x in k]
        if comps:
            out[name] = comps
    return out


def stop_diagnosis(why: str, sta_text: str, history: dict) -> dict:
    """What is known when ccx stopped converging: the error line, the last converged increment (step, increment, total
    time), the cutbacks of the steps, the last state of every reference point and its tangent stiffness
    (`reference_stiffness`), and the reading: a limit point or a bifurcation when the stiffness falls."""
    rows = [ln.split() for ln in sta_text.splitlines()]
    rows = [p for p in rows if len(p) >= 5 and all(x.isdigit() for x in p[:4])]
    out: dict = {"error": why}
    if rows:
        p = rows[-1]
        out["last_converged"] = {"step": int(p[0]), "increment": int(p[1]), "total_time": float(p[4])}
    if history:
        out["reference_points"] = {nm: rows_[-1] for nm, rows_ in history.items() if rows_}
        k = reference_stiffness(history)
        if k:
            out["reference_stiffness_N_per_mm"] = k
            falling = [f"{nm} {c}" for nm, cs in k.items() for c, ks in cs.items()
                       if len(ks) >= 2 and (ks[-1] <= 0 or abs(ks[-1]) < 0.2 * max(abs(x) for x in ks))]
            if falling:
                out["reading"] = ("the tangent stiffness of " + ", ".join(falling) + " falls to zero or below: a limit point "
                                  "(snap-through) or a bifurcation of the structure at the last converged state")
    out.setdefault("reading", "no convergence after the last converged increment: a limit point, a bifurcation, a contact "
                              "that does not settle or too large increments (min_increment, residual_tol)")
    return out


def load_path(disp: list, seq, ends) -> dict:
    """The load path of the increments: total time, load factor (within step j, which ends at ends[j], the loads
    ramp over its first unit of time (a creep step then holds them) from the step before: the
    factor of the step before when it has the same load case, else 0, to the factor of step j) and the largest nodal |u|
    (of all the *NODE PRINT displacement blocks, in file order)."""
    t = np.array([b[0] for b in disp])
    ends = np.asarray(ends, float)[:len(seq)]
    j = np.clip(np.searchsorted(ends + 1e-6, t), 0, len(ends) - 1)
    frac = np.clip(t - np.r_[0.0, ends[:-1]][j], 0.0, 1.0)
    start = np.array([seq[k - 1][1] if k > 0 and seq[k - 1][0] == seq[k][0] else 0.0 for k in j])
    lf = start + frac * (np.array([seq[k][1] for k in j]) - start)
    um = np.array([float(np.linalg.norm(b[2], axis=1).max()) for b in disp])
    return {"time": t.tolist(), "load_factor": lf.tolist(), "max_displacement_mm": um.tolist()}


def log_stats(log_text: str, sta_text: str = "") -> dict:
    """Converged increments, Newton iterations and cutbacks per step from the .sta file (rows STEP INC ATT ITRS ...;
    ATT > 1 = the increment was cut back ATT - 1 times) and the distinct *WARNING lines of the ccx output."""
    steps: dict[int, dict] = {}
    for ln in sta_text.splitlines():
        p = ln.split()
        if len(p) >= 4 and all(x.isdigit() for x in p[:4]):
            st = steps.setdefault(int(p[0]), {"increments": 0, "iterations": 0, "cutbacks": 0})
            st["increments"] += 1
            st["iterations"] += int(p[3])
            st["cutbacks"] += int(p[2]) - 1
    warns = list(dict.fromkeys(ln.strip() for ln in log_text.splitlines() if "*WARNING" in ln))
    return {"steps": [steps[k] for k in sorted(steps)], "warnings": warns}


def _preload_anchors(dm, wd: Path, tables, cp, title, opts, run) -> np.ndarray:
    """The anchor displacements of the preload step alone (job `feab_pre`)."""
    write_nonlinear_deck(dm, wd / "feab_pre.inp", [(-1, 0.0)], tables, title=title,
                         **{k: v for k, v in opts.items() if k != "every_increment"})
    run_ccx(wd, "feab_pre", **run)
    blk = frd.read_dat_blocks(wd / "feab_pre.dat", ("displacements",), nset="NALL")["displacements"]
    if not blk:
        raise DeckError(f"CalculiX output in {wd}: no displacements of the preload job")
    return ccxcon.anchor_displacements(cp, frd.nodal(blk[-1], len(dm.nodes) + cp.n_nodes).ravel())


def solve_nonlinear(dm: DiscreteModel, workdir: str | Path, seq, tables, *, title: str = "", keep_files: bool = False,
                    deck_options: dict | None = None, **run) -> dict:
    """Write, run and read. Returns {'U' (n,3,s), 'RF' (n,3,s), 'S' (n,6,s), 'PEEQ' (n,s), 'deck', 'run', 'log'}."""
    wd = prepare(workdir)
    try:
        opts = dict(deck_options or {})
        cp = ccxcon.plan(dm, deck.n_elements(dm) + 1)
        anchors = None
        if cp is not None and cp.preloaded and seq[0][0] < 0 and not (any(tables) or opts.get("nlgeom") or contact_pairs(dm)):
            anchors = _preload_anchors(dm, wd, tables, cp, title, opts, run)      # a linear job: hold the anchors at g
        winfo = write_nonlinear_deck(dm, wd / f"{JOB}.inp", seq, tables, title=title, anchors=anchors, **opts)
        rinfo = run_ccx(wd, JOB, accept_incomplete=True, **run)       # a stop: the frames done and a diagnosis
        sta = wd / f"{JOB}.sta"
        sta_text = sta.read_text(encoding="latin-1", errors="replace") if sta.is_file() else ""
        log = log_stats(Path(rinfo["log"]).read_text(encoding="latin-1", errors="replace"), sta_text)
        n = len(dm.nodes)
        dat_text = frd.read_dat_text(wd / f"{JOB}.dat")                # the .dat read once
        href = frd.read_dat_blocks(wd / f"{JOB}.dat", text=dat_text, nset="NREF") if cp is not None and cp.con.n_extra else None
        history = reference_history(href, dm.info.get("reference_points", []), n) if href else {}
        stop = stop_diagnosis(rinfo["incomplete"], sta_text, history) if rinfo["incomplete"] else None
        dat = frd.read_dat_blocks(wd / f"{JOB}.dat", text=dat_text, nset="NALL")
        all_disp = dat["displacements"]
        ends = winfo["step_end_times"]
        frames = winfo.get("frame_times") or ends                # the result frames: the step ends, or the output times
        ns = len(frames)
        disp = _by_step(all_disp, ns, lambda b: b[0], frames)
        forc = _by_step(dat["forces"], ns, lambda b: b[0], frames)
        last = last_blocks(wd / f"{JOB}.frd", ("STRESS", "PE", "CONTACT") if winfo["contacts"] else ("STRESS", "PE"),
                           ns, frames)
        stress, pe = last["STRESS"], last["PE"]
        missing = [j + 1 for j in range(ns) if disp[j] is None or forc[j] is None or stress[j] is None]
        if missing and rinfo["incomplete"] and missing == list(range(missing[0], ns + 1)) and missing[0] > 1:
            ns = missing[0] - 1                               # the frames after the stop: none
            disp, forc, stress, pe = disp[:ns], forc[:ns], stress[:ns], pe[:ns]
        elif missing and stop is not None:
            lc = stop.get("last_converged", {})
            raise CcxError(f"CalculiX stopped converging ({stop['error']}) at total time {lc.get('total_time', 0):g} (step "
                            f"{lc.get('step', '?')}, increment {lc.get('increment', '?')}) before the first result frame: "
                            f"{stop['reading']}. Set limit_load = 1 (the state and the load path up to the stop) or "
                            f"output_times before that time. Diagnosis: {json.dumps(stop, default=float)[:1500]}")
        elif missing:
            raise DeckError(f"CalculiX output in {wd}: no results at the end of step(s) / output time(s) {missing}")
        U, RF, S, PE = np.zeros((n, 3, ns)), np.zeros((n, 3, ns)), np.zeros((n, 6, ns)), np.zeros((n, ns))
        cp = winfo.pop("_plan")
        N = n if cp is None else n + cp.n_nodes                       # with constraints: also the extra and aux nodes
        U_all, RF_all = np.zeros((3 * N, ns)), np.zeros((3 * N, ns))
        for j in range(ns):
            U_all[:, j], RF_all[:, j] = frd.nodal(disp[j], N).ravel(), frd.nodal(forc[j], N).ravel()
            U[:, :, j], RF[:, :, j] = U_all[:3 * n, j].reshape(n, 3), RF_all[:3 * n, j].reshape(n, 3)
            S[:, :, j] = frd.nodal(stress[j], n, 6)[:, CCX_TO_FEAB_S]
            if pe[j] is not None:
                PE[:, j] = frd.nodal(pe[j], n, 1)[:, 0]
        times = [float(d[0]) for d in disp]
        out = {"U": U, "RF": RF, "S": S, "PEEQ": PE, "deck": winfo, "run": rinfo, "log": log,
               "peeq_read": all(p is not None for p in pe), "frames_done": ns, "frame_times": times,
               "steps_done": int(np.searchsorted(np.asarray(ends) + 1e-9 * np.maximum(1.0, np.abs(ends)), times[-1]) + 1)
               if times else 0}
        if href:                                              # the history of the reference nodes (every increment)
            out["reference_blocks"] = href
        if stop is not None:
            out["stop"] = stop
        if cp is not None:
            out.update(plan=cp, U_all=U_all, RF_all=RF_all, anchors=anchors)
        if opts.get("every_increment"):
            out["load_path"] = load_path(all_disp, seq, ends)
            out["stopped_at_time"] = float(disp[-1][0]) if rinfo["incomplete"] else None
        if winfo["contacts"]:
            out.update(contact_results(wd, [b for b in last["CONTACT"] if b is not None], winfo["contacts"], n, ns,
                                       slave_nodes=_slave_nodes(dm), ends=frames, dat_text=dat_text))
        return out
    finally:
        if not keep_files:
            shutil.rmtree(wd, ignore_errors=True)
