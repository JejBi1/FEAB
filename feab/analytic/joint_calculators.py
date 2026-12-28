"""Calculators of bolted joints and welds: bolt_joint (VDI 2230 + optional EN 1993-1-8), bolt_group, weld."""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from feab.analytic import bolt_en1993 as en
from feab.analytic import fasteners as fs
from feab.analytic import welds
from feab.analytic.bolt_vdi2230 import BoltJointInput, material, vdi2230
from feab.analytic.checks import Row, check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError, field

LOAD_KEYS = ("N", "V_y", "V_z", "M_x", "M_y", "M_z")
LOAD_UNITS = {"N": "N", "V_*": "N", "M_*": "N mm"}


def _fs_call(fn, *a, **k):
    try:
        return fn(*a, **k)
    except fs.FastenerError as e:
        raise SchemaError(str(e)) from None


@dataclass
class EN1993Input:
    """Data of EN 1993-1-8:2005 for one bolt (steel plates)."""
    fu: float = field(unit="MPa", min=0.0, help="ultimate strength of the plates")
    t: float | None = field(None, unit="mm", help="plate thickness for bearing (None = from the layers); with "
                            "several shear planes the inner plate, which takes the force of two of them")
    e1: float | None = field(None, unit="mm", help="end distance in the force direction (None = not an end bolt)")
    e2: float | None = field(None, unit="mm", help="edge distance across the force (None = not an edge bolt)")
    p1: float | None = field(None, unit="mm", help="spacing in the force direction (None = no inner bolt)")
    p2: float | None = field(None, unit="mm", help="spacing across the force")
    n_shear: int = field(1, min=1, help="shear planes (F_Q is shared by them)")
    thread_in_shear: bool = True
    countersunk: bool = False
    category: str = field("A", choices=("A", "B", "C"), help="B / C = slip-resistant (slip row)")
    slip_mu: float = field(0.3, min=0.0, help="slip factor (category B / C)")
    k_s: float = field(1.0, min=0.0)
    gamma_M2: float = field(1.25, min=0.0)
    gamma_M3: float = field(1.25, min=0.0)


def _bearing_share(e: EN1993Input, t_layers) -> tuple[float, float]:
    """(force of the plate in F_v,Ed of one shear plane, thickness) of the plate that governs the bearing: an outer plate
    takes the force of one shear plane, a plate between two shear planes that of both. Without a layer per plate (n_shear +
    1) the governing one is not known: the given or the thinnest one as an inner plate (conservative)."""
    n = e.n_shear
    if n == 1:
        return 1.0, e.t or min(t_layers)
    if e.t is None and len(t_layers) == n + 1:
        return max(((1.0 if i in (0, n) else 2.0, t) for i, t in enumerate(t_layers)), key=lambda p: p[0] / p[1])
    return 2.0, e.t or min(t_layers)


def _en_rows(e: EN1993Input, d: float, d0: float, mat: fs.BoltMaterial, head: str, F_Q: float, F_A: float, t_layers,
             warns: list) -> tuple[list[Row], dict]:
    th = fs.thread(d)
    fub, counts = mat.fub or mat.Rm, mat.fub is not None
    if not counts:
        warns.append(f"{mat.name}: not a class of EN 1993-1-8 table 3.1, the EN 1993-1-8 rows are informative (f_ub = Rm)")
    note = "" if counts else "not an EN 1993-1-8 bolt class"
    own = f"f_ub and alpha_v of a stainless bolt: {en.EDITION_STAINLESS} (table 2.2, 6.2)" if mat.stainless else note
    Fv_Rd, av = en.shear_resistance(fub, th.As if e.thread_in_shear else th.AN, mat.name, e.thread_in_shear, e.gamma_M2)
    Ft_Rd = en.tension_resistance(fub, th.As, e.countersunk, e.gamma_M2)
    Fv, Ft = F_Q / e.n_shear, max(F_A, 0.0)
    rows = [Row("en_shear", f"F_v,Ed <= F_v,Rd ({en.EDITION} table 3.4)", Fv, Fv_Rd, "N", counts, own),
            Row("en_tension", "F_t,Ed <= F_t,Rd (table 3.4)", Ft, Ft_Rd, "N", counts, own),
            Row("en_combined", "F_v,Ed / F_v,Rd + F_t,Ed / (1.4 F_t,Rd) <= 1 (table 3.4)", en.combined(Fv, Fv_Rd, Ft, Ft_Rd), 1.0,
                "-", counts, note)]
    hd = _fs_call(fs.head, d, head)
    d_m = hd["dk"] if head == "socket" else en.mean_head_width(hd["s"])
    Bp = en.punching_resistance(d_m, min(t_layers), e.fu, e.gamma_M2)
    rows.append(Row("en_punching", "F_t,Ed <= B_p,Rd (thinnest layer)", Ft, Bp, "N", counts, note))
    share, t_b = _bearing_share(e, t_layers)
    b = en.bearing_resistance(d, d0, t_b, fub, e.fu, e.e1, e.e2, e.p1, e.p2, e.gamma_M2)
    warns += b.pop("warnings")
    rows.append(Row("en_bearing", "F_b,Ed <= F_b,Rd (table 3.4)", share * Fv, b["F_b_Rd"], "N", counts,
                    note or ("a plate between two shear planes takes 2 F_v,Ed" if share > 1 else "")))
    out = {"F_v_Rd": Fv_Rd, "alpha_v": av, "F_t_Rd": Ft_Rd, "B_p_Rd": Bp, "d_m": d_m, **b}
    if e.category in ("B", "C"):
        s = en.slip_resistance(fub, th.As, e.slip_mu, e.n_shear, Ft, e.k_s, e.gamma_M3)
        rows.append(Row("en_slip", f"F_v,Ed <= F_s,Rd (category {e.category}, 3.9)", F_Q, s["F_s_Rd"], "N",
                        counts and not mat.stainless, "F_p,C = 0.7 f_ub A_s (EN), not the VDI preload"))
        if mat.stainless:
            warns.append("stainless bolts are not used as preloaded bolts for a slip resistance unless tests show it (EN "
                         "1993-1-4, 2.2.2): the slip row is informative")
        out.update(s)
    return rows, out


def _finish(res, units, method, validity, warns, rows, checks) -> dict:
    return {"results": res, "units": units, "method": method, "validity": validity, "warnings": warns,
            "checks": [r.to_dict() for r in rows], "self_check": checks}


@calculator("bolt_joint", "Bolted joint (VDI 2230, EN 1993-1-8)")
class BoltJointCalc(BoltJointInput):
    """One concentric bolted joint by VDI 2230 Part 1: compliances, load factor, preload and torque, embedding, thermal
    preload change, residual clamp force, slip, working stress, fatigue, surface pressure, thread stripping; optionally the
    resistances of EN 1993-1-8:2005."""
    en1993: EN1993Input | None = None

    def run(self) -> dict:
        v = _fs_call(vdi2230, self)
        res, rows, warns = v["results"], v["rows"], v["warnings"]
        units = {"M_A": "N mm", "M_A_Nm": "N m", "delta_S": "mm/N", "delta_P": "mm/N", "f_Z": "mm", "sigma_*": "MPa",
                 "tau": "MPa", "p_B": "MPa", "F_*": "N", "dF_Vth": "N (> 0 = loss)", "phi_*": "-", "l_K": "mm", "d_*": "mm",
                 "d0": "mm", "A_s": "mm^2", "load_introduction_height": "mm", "delta_S_pieces": "mm/N", "cone": {"D_A_Gr": "mm"},
                 "phi_deg": "deg",
                 "stripping": {"A_*": "mm^2", "Rm_*": "MPa", "m": "mm", "m_*": "mm"}}
        method = ["VDI 2230-1:2015: delta_S by pieces, delta_P by the deformation cone (tan phi, D_A,Gr), Phi_n = n Phi_K",
                  "F_M,zul = A0 nu Rp0.2 / sqrt(1 + 3 [3/2 d2/d0 (P/(pi d2) + 1.155 mu_G)]^2); M_A = F_M (0.16 P + 0.58 d2 mu_G"
                  " + mu_K D_Km / 2)", "F_Z = f_Z / (delta_S + delta_P); dF_Vth = (alpha_S dT_S - alpha_P dT_P) l_K / "
                  "(delta_S + delta_P)", "F_KR,min = F_M,max / alpha_A - F_PA - F_Z - dF_Vth"]
        validity = v["validity"]
        if self.en1993 is not None:
            mat = _fs_call(material, self)
            er, eo = _en_rows(self.en1993, self.d, res["d_h"], mat, self.head, self.F_Q, self.F_A,
                              [L.t for L in self.layers], warns)
            rows += er
            res["en1993"] = eo
            method.append(f"{en.EDITION}: resistances of table 3.4 (shear, tension, combined, punching, bearing), slip 3.9")
            validity["en1993"] = f"{en.EDITION}; steel plates, no prying, F_t,Ed = F_A"
        return _finish(res, units, method, validity, warns, rows, v["self_check"])


@calculator("bolt_group", "Bolt group (elastic method)")
class BoltGroupCalc:
    """Forces of equal bolts under a rigid plate: in-plane shear and torsion (Q = V/n + M_x r / sum r^2), axial force and
    bending linear over the bolt positions; optional EN 1993-1-8 rows for the most loaded bolt."""
    points: list[tuple[float, float]] = field(unit="mm", help="bolt positions (y, z) in the joint plane")
    N: float = field(0.0, unit="N", help="along x, normal to the joint plane (> 0 tension)")
    V_y: float = field(0.0, unit="N")
    V_z: float = field(0.0, unit="N")
    M_x: float = field(0.0, unit="N mm", help="torsion about the plane normal")
    M_y: float = field(0.0, unit="N mm")
    M_z: float = field(0.0, unit="N mm")
    centre: tuple[float, float] | None = field(None, unit="mm", help="point of the loads (None = bolt centroid)")
    d: float | None = field(None, unit="mm", help="thread for the EN 1993-1-8 rows")
    bolt_class: str = "8.8"
    d_h: float | None = field(None, unit="mm", help="hole (None = ISO 273 medium)")
    head: str = field("hex", choices=("hex", "socket"))
    t: float | None = field(None, unit="mm", help="plate thickness (bearing, punching)")
    en1993: EN1993Input | None = None

    def run(self) -> dict:
        if len(self.points) < 1:
            raise SchemaError("points: give at least one bolt")
        try:
            g = en.group_forces(self.points, (self.V_y, self.V_z), self.N, (self.M_x, self.M_y, self.M_z), self.centre)
        except ValueError as e:
            raise SchemaError(str(e)) from None
        i_q, i_t = int(np.argmax(g["Q_abs"])), int(np.argmax(g["F"]))
        res = {"centroid": g["centroid"], "Q": g["Q"], "Q_abs": g["Q_abs"], "F": g["F"], "Q_max": g["Q_abs"][i_q],
               "Q_max_bolt": i_q, "F_max": g["F"][i_t], "F_max_bolt": i_t, "loads_at_centroid": g["loads_at_centroid"]}
        scale = max(1.0, *(abs(x) for x in (self.N, self.V_y, self.V_z)))
        lever = max(1.0, float(np.abs(np.asarray(self.points, float) - g["centroid"]).max()))
        checks = [check_item(f"sum back - load {k}", g["back"][k] - g["loads_at_centroid"][k],
                             1e-9 * (scale * (lever if k.startswith("M") else 1.0) + abs(g["loads_at_centroid"][k])))
                  for k in LOAD_KEYS]
        warns, rows = [], []
        if self.en1993 is not None:
            if self.d is None or self.t is None:
                raise SchemaError("en1993 rows need d and t")
            mat = _fs_call(fs.strength_class, self.bolt_class, self.d)
            d0 = self.d_h if self.d_h is not None else _fs_call(fs.clearance, self.d)
            rows, res["en1993"] = _en_rows(self.en1993, self.d, d0, mat, self.head, float(g["Q_abs"].max()),
                                           float(g["F"].max()), [self.t], warns)
            warns.append("EN 1993-1-8 rows for the most loaded bolt: max |Q| and max F (they may be different bolts)")
        if np.any(g["F"] < 0):
            warns.append("negative axial bolt forces: the plate presses on the joint there (contact is not modelled)")
        return _finish(res, {"Q*": "N", "F*": "N", "Q_max_bolt": "-", "F_max_bolt": "-", "centroid": "mm", "loads_at_centroid": LOAD_UNITS},
                       ["rigid plate: Q_i = V / n + M_x (e_x x r_i) / sum r^2", "F_i = a + b y_i + c z_i from N, M_y, M_z"],
                       {"theory": "elastic, rigid plate, equal bolts; axial forces linear about the bolt centroid without "
                                  "plate contact or prying"}, warns, rows, checks)


@dataclass
class WeldLineInput:
    start: tuple[float, float] = field(unit="mm", help="(y, z) in the joint plane")
    end: tuple[float, float] = field(unit="mm")
    a: float = field(unit="mm", min=0.0, help="throat thickness")
    side: int = field(0, choices=(-1, 0, 1), help="side of the fillet (+1 / -1 along e_l turned +90 deg; 0 = both)")


@dataclass(kw_only=True)
class WeldFatigueInput(welds.FatigueSettings):
    load_range: dict[str, float] = field(help="load ranges with the keys N V_y V_z M_x M_y M_z [N, N mm]")
    spectrum: list[tuple[float, float]] = field(help="[(fraction of the range, cycles)]")


@calculator("weld", "Fillet weld line / group (EN 1993-1-8, fatigue)")
class WeldCalc:
    """Fillet welds as lines with a throat a in the joint plane under N, V and M: throat stresses (elastic method), the
    directional method of EN 1993-1-8 4.5.3.2, the simplified method as information, and S-N fatigue (EN 1993-1-9 or IIW)."""
    lines: list[WeldLineInput]
    fu: float = field(unit="MPa", min=0.0, help="ultimate strength of the weaker part")
    fy: float = field(unit="MPa", min=0.0, help="yield strength of the weaker part (beta_w)")
    N: float = field(0.0, unit="N")
    V_y: float = field(0.0, unit="N")
    V_z: float = field(0.0, unit="N")
    M_x: float = field(0.0, unit="N mm")
    M_y: float = field(0.0, unit="N mm")
    M_z: float = field(0.0, unit="N mm")
    ref: tuple[float, float] = field((0.0, 0.0), unit="mm", help="point of the loads")
    beta_w: float | None = field(None, min=0.0, help="None = EN 1993-1-8 table 4.1 by fy")
    gamma_M2: float = field(1.25, min=0.0)
    filler: str = field("", help="filler metal name (empty = matching)")
    base_material: str = field("steel", choices=("steel", "other"), help="other = the results are only informative (e.g. aluminium)")
    fatigue: WeldFatigueInput | None = None

    def run(self) -> dict:
        if not self.lines:
            raise SchemaError("lines: give at least one weld line")
        warns, fu = [], self.fu
        if self.filler:
            try:
                fu, w = welds.filler_strength(self.filler, fu, self.fy)
            except ValueError as e:
                raise SchemaError(str(e)) from None
            if w:
                warns.append(w)
        steel = self.base_material == "steel"
        if not steel:
            warns.append("not steel: EN 1993-1-8 does not apply (aluminium welds need EN 1999-1-1 with the HAZ); rows informative")
        if any(ln.a < 3.0 for ln in self.lines):
            warns.append("a < 3 mm (EN 1993-1-8, 4.5.2)")
        lines = [(ln.start, ln.end, ln.a) for ln in self.lines]
        sides = [ln.side for ln in self.lines]
        loads = {k: getattr(self, k) for k in LOAD_KEYS}
        try:
            g = welds.group(lines, loads, self.ref)
        except ValueError as e:
            raise SchemaError(str(e)) from None
        r = welds.resistances(fu, self.fy, self.gamma_M2, self.beta_w)
        pts = welds.points(g, sides)
        for p in pts:
            p["sigma_eq"] = welds.directional(p["sigma_perp"], p["tau_perp"], p["tau_par"])
        w_eq = max(pts, key=lambda p: p["sigma_eq"] / r["f_eq"])
        w_sp = max(pts, key=lambda p: abs(p["sigma_perp"]))
        w_f = max(pts, key=lambda p: p["f"] / self.lines[p["line"]].a)
        a_f = self.lines[w_f["line"]].a
        rows = [*welds.directional_rows(w_eq["sigma_eq"], w_sp["sigma_perp"], r, steel),
                Row("simplified", "F_w,Ed <= f_vw,d a (4.5.3.3)", w_f["f"], r["f_vw_d"] * a_f, "N/mm", False,
                    "simplified method, informative")]
        res = {"A": g["A"], "centroid": g["centroid"], "I_p": g["I_p"], "loads_at_centroid": g["loads"], "points": pts,
               "governing": w_eq, **r, "f_u_used": fu}
        back = welds.back_integrate(g, sides)
        scale = max(1.0, *(abs(g["loads"][k]) for k in ("N", "V_y", "V_z")))
        lever = max(1.0, *(float(np.abs(p0).max()) for p0, _, _ in g["lines"]), *(float(np.abs(p1).max()) for _, p1, _ in g["lines"]))
        checks = [check_item(f"throat stresses integrated - load {k}", back[k] - g["loads"][k],
                             1e-9 * scale * (lever if k.startswith("M") else 1.0)) for k in LOAD_KEYS]
        method = ["elastic method on the throat area folded into the joint plane; 45 deg throat of an equal-leg fillet",
                  "EN 1993-1-8 4.5.3.2 directional method; 4.5.3.3 simplified method (informative)"]
        validity = {"standard": welds.EDITION, "material": "steel S235 ... S460 (beta_w of table 4.1)" if steel else
                    "not covered", "weld": "fillet welds as lines, equal legs; the throat's own bending stiffness neglected"}
        if self.fatigue is not None:
            self._fatigue(lines, sides, rows, res, checks, method, validity, warns)
        return _finish(res, {"A": "mm^2", "sigma_*": "MPa", "tau_*": "MPa", "f": "N/mm", "f_*": "MPa", "I_p": "mm^4",
                             "centroid": "mm", "y": "mm", "z": "mm", "loads_at_centroid": LOAD_UNITS},
                       method, validity, warns, rows, checks)

    def _fatigue(self, lines, sides, rows, res, checks, method, validity, warns):
        f = self.fatigue
        bad = set(f.load_range) - set(LOAD_KEYS)
        if bad:
            raise SchemaError(f"fatigue.load_range: unknown key(s) {', '.join(sorted(bad))}")
        gr = welds.group(lines, f.load_range, self.ref)
        if f.curve == "IIW" and f.amplitude == "constant":
            self._fatigue_iiw_constant(gr, sides, rows, res, checks, method, validity, warns)
            return
        if f.amplitude == "constant":
            warns.append("fatigue: amplitude 'constant' changes only the IIW curve; EN 1993-1-9 uses its spectrum curve")
        frac, cyc = [s for s, _ in f.spectrum], [n for _, n in f.spectrum]
        worst = None
        for p in welds.points(gr, sides):
            ds, dt = math.hypot(p["sigma_perp"], p["tau_perp"]), abs(p["tau_par"])
            r = f.sn_throat([abs(x) * ds for x in frac], [abs(x) * dt for x in frac], cyc)
            if worst is None or r["D"] > worst["D"]:
                worst = {**p, "d_sigma_w": ds, "d_tau_w": dt, "D_sigma": r["D_sigma"], "D_tau": r["D_tau"], "D": r["D"]}
        lim = f.damage_limit()
        if f.curve != "IIW" and f.D_limit is None and f.mean_stress == "varying":
            warns.append("fatigue: mean_stress 'varying' changes the damage limit only for the IIW curve")
        rows.append(Row("fatigue", f"D_sigma + D_tau <= {lim:g} ({f.curve})", worst["D"], lim, "-"))
        res["fatigue"] = worst
        checks.append(check_item("S-N curve: damage of 2e6 cycles at FAT - 1",
                                 welds.damage([f.fat_sigma], [2e6], f.fat_sigma, False, f.curve) - 1, 1e-12))
        method.append("fatigue: Delta sigma_w = sqrt(Delta s_perp^2 + Delta t_perp^2), Delta tau_w = Delta t_par; Miner "
                      "D_sigma + D_tau with gamma_Ff gamma_Mf")
        validity["fatigue"] = (welds.IIW if f.curve == "IIW" else
                               "EN 1993-1-9:2005, 7.1: m = 3 / 5, cut-off at 1e8; FAT 36* as the normal FAT 36 curve "
                               "(7.1(3) NOTE 3); EN 1993-1-9:2025 not read")

    def _fatigue_iiw_constant(self, gr, sides, rows, res, checks, method, validity, warns):
        """IIW constant amplitude (IIW-1823-07, 4.3): the design ranges against the design resistance ranges at the
        required cycles on the S-N curve of 3.2 (m = 22 beyond the knee), combined by eq. (4.2) with CV = 1.0."""
        f = self.fatigue
        if len(f.spectrum) != 1:
            raise SchemaError("fatigue: amplitude 'constant' needs exactly one spectrum entry (one stress range); "
                              "use amplitude 'variable' for a spectrum")
        x, n = f.spectrum[0]
        if n <= 0:
            raise SchemaError("fatigue: the number of cycles must be positive")
        if f.D_limit is not None:
            warns.append("fatigue: D_limit is not used with a constant amplitude (IIW eq. (4.2), CV = 1.0)")
        if f.mean_stress == "varying":
            warns.append("fatigue: mean_stress 'varying' (D = 0.2, IIW 4.3.1) applies to a variable amplitude only")
        worst = None
        for p in welds.points(gr, sides):
            ds, dt = math.hypot(p["sigma_perp"], p["tau_perp"]), abs(p["tau_par"])
            r = f.sn_throat([abs(x) * ds], [abs(x) * dt], [n])
            (R_s, R_t), (ds_d, dt_d), cv = r["R_d"], r["S_d"], r["CV"]
            if worst is None or cv > worst["CV"]:
                g = f.gamma_Ff * f.gamma_Mf
                worst = {**p, "d_sigma_w": ds, "d_tau_w": dt, "d_sigma_S_d": ds_d, "d_tau_S_d": dt_d, "d_sigma_R_d": R_s,
                         "d_tau_R_d": R_t, "CV": cv, "cycles": n,
                         "D_sigma": welds.damage([abs(x) * ds], [n], f.fat_sigma, False, "IIW", g, "constant"),
                         "D_tau": welds.damage([abs(x) * dt], [n], f.fat_tau, True, "IIW", g, "constant")}
        rows.append(Row("fatigue_sigma", "gamma_Ff Delta sigma_w <= Delta sigma_R,k(n) / gamma_Mf (IIW 4.3, S-N curve 3.2)",
                        worst["d_sigma_S_d"], R_s, "MPa"))
        rows.append(Row("fatigue_tau", "gamma_Ff Delta tau_w <= Delta tau_R,k(n) / gamma_Mf (IIW 4.3, S-N curve 3.2)",
                        worst["d_tau_S_d"], R_t, "MPa"))
        rows.append(Row("fatigue", f"(Ds_S,d / Ds_R,d)^2 + (Dt_S,d / Dt_R,d)^2 <= CV = {welds.IIW_CV:g} "
                        "(IIW eq. (4.2), table {4.3}-1)", worst["CV"], welds.IIW_CV, "-"))
        res["fatigue"] = worst
        for fat, sh in ((f.fat_sigma, False), (f.fat_tau, True)):
            checks.append(check_item(f"S-N curve ({'shear' if sh else 'normal'}): range at 2e6 cycles / FAT - 1",
                                     welds.sn_range(2e6, fat, sh, "IIW", "constant") / fat - 1, 1e-12))
            checks.append(check_item(f"S-N curve ({'shear' if sh else 'normal'}): N(range at n) / n - 1",
                                     welds.sn_cycles(welds.sn_range(n, fat, sh, "IIW", "constant"), fat, sh, "IIW",
                                                     "constant") / n - 1, 1e-9))
        method.append("fatigue, IIW constant amplitude: Delta sigma_w = sqrt(Delta s_perp^2 + Delta t_perp^2), Delta tau_w = "
                      "Delta t_par, design ranges x gamma_Ff against the resistance ranges at the required cycles / gamma_Mf; "
                      "no Miner sum (D = 0.5 of IIW 4.3.1 is for a variable amplitude only)")
        validity["fatigue"] = welds.IIW_CONSTANT
