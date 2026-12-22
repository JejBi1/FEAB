"""Form-locked machine joints: parallel key (DIN 6885-1 sizes, DIN 6892 method C), involute spline (DIN 5480) and
straight-sided spline (ISO 14) as bearing pressure; pins and clevis pins (Roloff/Matek); riveted lap and butt joints
(EN 1993-1-8:2005 table 3.4 or allowable stresses). Units mm, N, MPa, N mm."""
from __future__ import annotations

import math

from feab.analytic import bolt_en1993 as en
from feab.analytic.checks import NeedsFields, Row, check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError, field

# DIN 6885-1:1968 high parallel key: shaft diameter (over, up to], b, h, t1 (shaft groove), t2 (hub groove)
KEYS = ((6, 8, 2, 2, 1.2, 1.0), (8, 10, 3, 3, 1.8, 1.4), (10, 12, 4, 4, 2.5, 1.8), (12, 17, 5, 5, 3.0, 2.3),
        (17, 22, 6, 6, 3.5, 2.8), (22, 30, 8, 7, 4.0, 3.3), (30, 38, 10, 8, 5.0, 3.3), (38, 44, 12, 8, 5.0, 3.3),
        (44, 50, 14, 9, 5.5, 3.8), (50, 58, 16, 10, 6.0, 4.3), (58, 65, 18, 11, 7.0, 4.4), (65, 75, 20, 12, 7.5, 4.9),
        (75, 85, 22, 14, 9.0, 5.4), (85, 95, 25, 14, 9.0, 5.4), (95, 110, 28, 16, 10.0, 6.4), (110, 130, 32, 18, 11.0, 7.4),
        (130, 150, 36, 20, 12.0, 8.4), (150, 170, 40, 22, 13.0, 9.4), (170, 200, 45, 25, 15.0, 10.4),
        (200, 230, 50, 28, 17.0, 11.4), (230, 260, 56, 32, 20.0, 12.4), (260, 290, 63, 32, 20.0, 12.4),
        (290, 330, 70, 36, 22.0, 14.4), (330, 380, 80, 40, 25.0, 15.4), (380, 440, 90, 45, 28.0, 17.4),
        (440, 500, 100, 50, 31.0, 19.5))
KEY_ENDS = {"A": 1.0, "B": 0.0, "C": 0.5}       # rounded ends: l_tr = l - c b
PIN_FACTORS = {"static": (0.2, 0.3, 0.35), "pulsating": (0.15, 0.2, 0.25), "alternating": (0.1, 0.15, 0.15)}  # x Rm: tau, sigma_b, p


def key_size(d: float) -> tuple[float, float, float, float]:
    """(b, h, t1, t2) of DIN 6885-1 for the shaft diameter d."""
    for lo, hi, *size in KEYS:
        if lo < d <= hi:
            return tuple(float(x) for x in size)
    raise SchemaError(f"d = {d:g} mm is outside DIN 6885-1 (over 6 up to 500 mm): give b, h, t1, t2")


def _out(res, units, method, validity, warns, rows, checks) -> dict:
    return {"results": res, "units": units, "method": method, "validity": validity, "warnings": warns,
            "checks": [r.to_dict() for r in rows], "self_check": checks}


@calculator("key_spline", "Parallel key and spline (DIN 6892, DIN 5480, ISO 14)")
class KeySplineCalc(NeedsFields):
    """Shaft-hub connection transmitting a torque by form: a parallel key of DIN 6885-1 checked by DIN 6892 method C
    (bearing pressure on the shaft and the hub side with the load share of one or two keys, key shear), or an involute
    spline (DIN 5480) or a straight-sided spline (ISO 14) by the mean bearing pressure with 75 % of the teeth bearing (or
    a given share phi);
    allowable pressures from the yield strengths of shaft, hub and key, the required length."""
    _VARIANT = "connection"
    connection: str = field(choices=("parallel_key", "involute_spline", "straight_spline"), help="type of the connection")
    T: float = field(unit="N mm", min=0.0, help="nominal torque")
    L: float = field(unit="mm", min=0.0, help="key length l (parallel key) or engaged spline length")
    Re_shaft: float = field(unit="MPa", min=0.0, help="yield strength of the shaft")
    Re_hub: float = field(unit="MPa", min=0.0, help="yield strength of the hub")
    Re_key: float = field(295.0, unit="MPa", min=0.0, help="yield strength of the key (E295+C, the usual key steel)")
    K_A: float = field(1.0, min=1.0, help="peak torque factor, T_max = K_A T")
    f_S: float = field(1.0, min=0.0, help="support factor of the allowable pressure, p_zul = f_S Re / S_F")
    S_F: float = field(1.0, min=0.1, help="safety factor against yield")
    p_allow: float | None = field(None, unit="MPa", min=0.0, help="allowable pressure (None = from Re of the weaker part)")
    d: float | None = field(None, unit="mm", min=0.0, help="shaft diameter (key) or minor diameter (straight-sided spline)")
    form: str = field("A", choices=tuple(KEY_ENDS), help="key form: A both ends round, B square, C one end round")
    n_keys: int = field(1, choices=(1, 2), help="number of keys (two keys at 180 deg)")
    b: float | None = field(None, unit="mm", min=0.0, help="key width (None = DIN 6885-1 by d)")
    h: float | None = field(None, unit="mm", min=0.0, help="key height (None = DIN 6885-1 by d)")
    t1: float | None = field(None, unit="mm", min=0.0, help="shaft groove depth (None = DIN 6885-1 by d)")
    t2: float | None = field(None, unit="mm", min=0.0, help="hub groove depth (None = DIN 6885-1 by d)")
    L_hub: float | None = field(None, unit="mm", min=0.0, help="hub length if shorter than the straight part of the key")
    K_lambda: float = field(1.0, min=1.0, help="load peak factor along the key (DIN 6892 method B; 1 = uniform)")
    z: int | None = field(None, min=1, help="spline: number of teeth")
    m: float | None = field(None, unit="mm", min=0.0, help="involute spline: module")
    d_B: float | None = field(None, unit="mm", min=0.0, help="involute spline: reference diameter (nominal size)")
    D: float | None = field(None, unit="mm", min=0.0, help="straight-sided spline: major diameter")
    g: float = field(0.0, unit="mm", min=0.0, help="straight-sided spline: chamfer of the tooth edges")
    d_m: float | None = field(None, unit="mm", min=0.0, help="spline: mean bearing diameter (None = from the geometry)")
    h_eff: float | None = field(None, unit="mm", min=0.0, help="spline: bearing height of a tooth (None = from the geometry)")
    phi: float = field(0.75, min=0.05, max=1.0, help="spline: share of the teeth bearing (Roloff/Matek 0.75)")

    def run(self) -> dict:
        T = self.K_A * self.T
        allow = [self.p_allow if self.p_allow is not None else self.f_S * Re / self.S_F for Re in
                 ((min(self.Re_shaft, self.Re_key), min(self.Re_hub, self.Re_key)) if self.connection == "parallel_key"
                  else (self.Re_shaft, self.Re_hub))]
        units = {"T_max": "N mm", "p_*": "MPa", "tau_*": "MPa", "l_*": "mm", "L_*": "mm", "h_*": "mm", "d_m": "mm",
                 "key_*": "mm", "phi": "-"}
        warns = []
        if self.connection == "parallel_key":
            return self._key(T, allow, units, warns)
        if self.connection == "involute_spline":
            self._need("z", *(() if self.d_m and self.h_eff else ("m", "d_B")))
            # Roloff/Matek: d_m = pitch diameter m z, h' = 0.5 (d_a1 - (d_a2 + 0.16 m)) with the DIN 5480 tip diameters
            # d_a1 = d_B - 0.2 m (shaft) and d_a2 = d_B - 2 m (hub) (= 0.82 m)
            d_m = self.d_m or self.m * self.z
            h = self.h_eff or 0.5 * ((self.d_B - 0.2 * self.m) - (self.d_B - 2 * self.m + 0.16 * self.m))
            geo = ("d_m = m z, h' = 0.5 (d_a1 - (d_a2 + 0.16 m)) = 0.82 m with d_a1 = d_B - 0.2 m, d_a2 = d_B - 2 m "
                   "(Roloff/Matek, DIN 5480)")
        else:
            self._need("z", *(() if self.d_m and self.h_eff else ("d", "D")))
            d_m = self.d_m or (self.D + self.d) / 2
            h = self.h_eff or (self.D - self.d) / 2 - 2 * self.g
            geo = "d_m = (D + d) / 2, h' = (D - d) / 2 - 2 g"
        if d_m <= 0 or h <= 0:
            raise SchemaError(f"{self.connection}: the bearing diameter and height must be positive (d_m {d_m:g}, h' {h:g})")
        phi = self.phi
        p = 2 * T / (d_m * h * self.L * self.z * phi)
        rows = [Row("p_shaft", "p <= p_zul,shaft", p, allow[0], "MPa"), Row("p_hub", "p <= p_zul,hub", p, allow[1], "MPa")]
        L_req = self.L * max(r.utilization for r in rows)
        res = {"T_max": T, "d_m": d_m, "h_eff": h, "phi": phi, "p": p, "p_allow_shaft": allow[0], "p_allow_hub": allow[1],
               "L_required": L_req}
        if self.L > 1.5 * d_m:
            warns.append("L > 1.5 d_m: the torsion of the shaft loads the teeth unevenly, a longer spline does not help")
        checks = [check_item("p d_m h' L z phi / (2 T_max) - 1", p * d_m * h * self.L * self.z * phi / (2 * T) - 1 if T else 0.0, 1e-12)]
        std = "DIN 5480" if self.connection == "involute_spline" else "ISO 14 / DIN 5462"
        return _out(res, units, [f"p = 2 T_max / (d_m h' L z phi), phi = {phi:g} ({std}, simplified)", geo,
                                 "p_zul = f_S Re / S_F of the shaft and of the hub (or given)"],
                    {"theory": f"mean bearing pressure, {100 * phi:g} % of the teeth bearing, no tooth bending or root shear, no "
                               "shaft torsion along L", "standard": std}, warns, rows, checks)

    def _key(self, T, allow, units, warns):
        self._need("d")
        d = self.d
        given = (self.b, self.h, self.t1, self.t2)
        b, h, t1, t2 = given if None not in given else [g if g is not None else s for g, s in zip(given, key_size(d))]
        if t1 >= h:
            raise SchemaError(f"parallel_key: t1 = {t1:g} must be smaller than h = {h:g}")
        end = KEY_ENDS[self.form] * b
        l_tr = self.L - end if self.L_hub is None else min(self.L - end, self.L_hub)
        if l_tr <= 0:
            raise SchemaError(f"parallel_key: the bearing length l_tr = {l_tr:g} mm is not positive (form {self.form}, b = {b:g})")
        phi = 1.0 if self.n_keys == 1 else 0.75
        Ft = 2 * T * self.K_lambda / (d * self.n_keys * phi)       # circumferential force carried per key
        h_hub = min(t2, h - t1)                                    # DIN 6885: t1 + t2 > h, the top clearance is in the hub
        p_s, p_h, tau = Ft / (t1 * l_tr), Ft / (h_hub * l_tr), Ft / (b * l_tr)
        tau_allow = self.Re_key / (math.sqrt(3) * self.S_F)
        rows = [Row("p_shaft", "p_shaft <= p_zul,shaft (DIN 6892, h' = t1)", p_s, allow[0], "MPa"),
                Row("p_hub", "p_hub <= p_zul,hub (DIN 6892, h' = h - t1)", p_h, allow[1], "MPa"),
                Row("tau_key", "tau_key <= Re_key / (sqrt 3 S_F)", tau, tau_allow, "MPa")]
        l_tr_req = l_tr * max(r.utilization for r in rows)
        res = {"T_max": T, "key_b": b, "key_h": h, "key_t1": t1, "key_t2": t2, "h_shaft": t1, "h_hub": h_hub, "l_tr": l_tr, "phi": phi, "p_shaft": p_s,
               "p_hub": p_h, "tau_key": tau, "p_allow_shaft": allow[0], "p_allow_hub": allow[1], "tau_allow": tau_allow,
               "l_tr_required": l_tr_req, "l_required": l_tr_req + end}
        if self.L > 1.3 * d:
            warns.append("l > 1.3 d: the load along the key is uneven (DIN 6892 method B, K_lambda > 1)")
        checks = [check_item("p_hub h'_hub l_tr d n phi / (2 T_max K_lambda) - 1",
                             p_h * h_hub * l_tr * d * self.n_keys * phi / (2 * T * self.K_lambda) - 1 if T else 0.0, 1e-12),
                  check_item("required length: max utilization at l_tr,req - 1",
                             max(r.utilization for r in rows) * l_tr / l_tr_req - 1 if T else 0.0, 1e-12)]
        return _out(res, units, ["p = 2 T_max K_lambda / (d h' l_tr n phi), h' = t1 (shaft), min(h - t1, t2) (hub), phi = 1 (one key), "
                                 "0.75 (two keys) (DIN 6892 method C)", "l_tr = l - b (form A), l - b/2 (C), l (B); "
                                 "tau = 2 T_max K_lambda / (d b l_tr n phi)",
                                 "p_zul = f_S min(Re_part, Re_key) / S_F (or given)"],
                    {"theory": "uniform pressure on the flank (K_lambda = 1), chamfers of key and groove neglected",
                     "standard": "DIN 6885-1:1968 key sizes, DIN 6892:2012 method C"}, warns, rows, checks)


@calculator("pin", "Pin and clevis pin (Roloff/Matek)")
class PinCalc(NeedsFields):
    """Pin joints: a clevis pin in a fork and an eye (double shear, bearing in the rod and the fork, pin bending for a
    loose pin, a pin fixed in the fork or in the rod), a pin in single shear between two plates, a radial pin through a
    shaft and a hub under torque and a longitudinal pin in the joint of shaft and hub; allowable stresses given or
    estimated from the tensile strength (Roloff/Matek style)."""
    case: str = field(choices=("clevis", "single_shear", "radial_pin", "longitudinal_pin"), help="type of the pin joint")
    d: float = field(unit="mm", min=0.0, help="pin diameter")
    F: float | None = field(None, unit="N", min=0.0, help="clevis, single shear: force on the pin")
    T: float | None = field(None, unit="N mm", min=0.0, help="radial, longitudinal pin: torque")
    K_A: float = field(1.0, min=1.0, help="peak load factor")
    t_rod: float | None = field(None, unit="mm", min=0.0, help="clevis: thickness of the eye (rod)")
    t_fork: float | None = field(None, unit="mm", min=0.0, help="clevis: thickness of one fork plate")
    fit: str = field("loose", choices=("loose", "fixed_fork", "fixed_rod"), help="clevis: where the pin is fitted tight")
    t1: float | None = field(None, unit="mm", min=0.0, help="single shear: thickness of plate 1")
    t2: float | None = field(None, unit="mm", min=0.0, help="single shear: thickness of plate 2")
    D: float | None = field(None, unit="mm", min=0.0, help="radial, longitudinal pin: shaft diameter")
    D_hub: float | None = field(None, unit="mm", min=0.0, help="radial pin: outer diameter of the hub")
    l: float | None = field(None, unit="mm", min=0.0, help="longitudinal pin: bearing length")
    Rm: float | None = field(None, unit="MPa", min=0.0, help="tensile strength of the pin (estimate of the allowables)")
    Rm_part: float | None = field(None, unit="MPa", min=0.0, help="tensile strength of the weaker joined part (None = pin)")
    load: str = field("static", choices=tuple(PIN_FACTORS), help="load type for the estimated allowables")
    tau_allow: float | None = field(None, unit="MPa", min=0.0, help="allowable shear stress (None = estimate from Rm)")
    sigma_b_allow: float | None = field(None, unit="MPa", min=0.0, help="allowable bending stress (None = estimate from Rm)")
    p_allow: float | None = field(None, unit="MPa", min=0.0, help="allowable bearing pressure (None = estimate from Rm)")

    def run(self) -> dict:
        fac = PIN_FACTORS[self.load]
        given = (self.tau_allow, self.sigma_b_allow, self.p_allow)
        if None in given and self.Rm is None:
            raise SchemaError("pin: give Rm or all of tau_allow, sigma_b_allow, p_allow")
        Rp = min(self.Rm, self.Rm_part or self.Rm) if self.Rm is not None else None
        ta, sa, pa = (g if g is not None else f * (Rp if i == 2 else self.Rm) for i, (g, f) in enumerate(zip(given, fac)))
        d, A, c = self.d, math.pi * self.d ** 2 / 4, self.case
        if c in ("clevis", "single_shear"):
            self._need("F", *(("t_rod", "t_fork") if c == "clevis" else ("t1", "t2")))
            F = self.K_A * self.F
        else:
            self._need("T", "D", "D_hub" if c == "radial_pin" else "l")
            T, D = self.K_A * self.T, self.D
        warns, rows = [], []
        if c == "clevis":
            tr, tf = self.t_rod, self.t_fork
            M = {"loose": F * (tr + 2 * tf) / 8, "fixed_fork": F * tr / 8, "fixed_rod": F * tf / 4}[self.fit]
            tau, sig = 4 / 3 * F / (2 * A), 32 * M / (math.pi * d ** 3)          # peak shear at the neutral axis
            pres = {"p_rod": F / (d * tr), "p_fork": F / (2 * d * tf)}
            rows.append(Row("sigma_b", "sigma_b = M / W <= sigma_b,zul", sig, sa, "MPa"))
            res = {"F_max": F, "M_b": M, "sigma_b": sig}
            # moment at mid-span of the loose pin from the distributed loads (rod F / t_rod, forks F / (2 t_fork))
            m0 = F / (2 * tf) * ((tr / 2 + tf) ** 2 - (tr / 2) ** 2) / 2 - F / tr * (tr / 2) ** 2 / 2
            checks = [check_item("loose pin: M from the load distribution / M - 1", m0 / (F * (tr + 2 * tf) / 8) - 1 if F else 0.0, 1e-12)]
            method = ["tau_max = 4/3 F / (2 A) (Roloff/Matek), p_rod = F / (d t_rod), p_fork = F / (2 d t_fork)",
                      "M = F (t_rod + 2 t_fork) / 8 (loose), F t_rod / 8 (fixed in the fork), F t_fork / 4 (fixed in the rod)"]
        elif c == "single_shear":
            tau = 4 / 3 * F / A
            pres = {"p_1": F / (d * self.t1), "p_2": F / (d * self.t2)}
            res = {"F_max": F}
            warns.append("single shear: the pin bending is taken by the tilting of the plates and is not checked")
            checks = [check_item("3 tau A / (4 F) - 1", 0.75 * tau * A / F - 1 if F else 0.0, 1e-12)]
            method = ["tau_max = 4/3 F / A (Roloff/Matek), p_i = F / (d t_i)"]
        elif c == "radial_pin":
            Dh = self.D_hub
            if Dh <= D:
                raise SchemaError("radial_pin: D_hub must be larger than D")
            tau = T / (D * A)
            pres = {"p_shaft": 6 * T / (d * D ** 2), "p_hub": 4 * T / (d * (Dh ** 2 - D ** 2))}
            res = {"T_max": T}
            # torque of the triangular shaft pressure and the uniform hub pressure on both sides (midpoint rule)
            n = 2000
            rs = [(i + 0.5) * D / 2 / n for i in range(n)]
            Ts = 2 * sum(pres["p_shaft"] * r / (D / 2) * d * r for r in rs) * D / 2 / n
            Th = 2 * pres["p_hub"] * d * ((Dh / 2) ** 2 - (D / 2) ** 2) / 2
            checks = [check_item("shaft: torque of the pressure / T - 1", Ts / T - 1 if T else 0.0, 1e-6),
                      check_item("hub: torque of the pressure / T - 1", Th / T - 1 if T else 0.0, 1e-12)]
            if not 0.2 <= d / D <= 0.3:
                warns.append(f"d / D = {d / D:.2f}: radial pins are usually d = (0.2 ... 0.3) D")
            warns.append("the cross hole weakens the shaft (notch): check the shaft separately")
            method = ["tau = T / (D A) (two shear planes, force T / D each)", "p_shaft = 6 T / (d D^2) (linear, triangular), "
                      "p_hub = 4 T / (d (D_hub^2 - D^2)) (uniform)"]
        else:
            tau = 2 * T / (d * D * self.l)
            pres = {"p": 4 * T / (d * D * self.l)}
            res = {"T_max": T}
            checks = [check_item("tau d l D / (2 T) - 1", tau * d * self.l * D / (2 * T) - 1 if T else 0.0, 1e-12)]
            method = ["F = 2 T / D, tau = F / (d l), p = F / (l d / 2)"]
        rows = [Row("tau", "tau <= tau_zul", tau, ta, "MPa")] + rows + [
            Row(k, f"{k} <= p_zul", v, pa, "MPa") for k, v in pres.items()]
        res.update(tau=tau, **pres, tau_allow=ta, sigma_b_allow=sa, p_allow=pa)
        method.append(f"allowables given or estimated: tau_zul, sigma_b,zul = ({fac[0]:g}, {fac[1]:g}) Rm of the pin, "
                      f"p_zul = {fac[2]:g} Rm of the weaker part ({self.load})")
        return _out(res, {"F_max": "N", "T_max": "N mm", "M_b": "N mm", "sigma_*": "MPa", "tau*": "MPa", "p*": "MPa"},
                    method, {"theory": "nominal stresses: peak shear 4/3 of the mean in a pin under a force (clevis, "
                                       "single shear), mean shear in radial and longitudinal pins, bearing pressure on "
                                       "the projected area"},
                    warns, rows, checks)


@calculator("rivet", "Riveted joint (EN 1993-1-8, allowable stresses)")
class RivetCalc(NeedsFields):
    """Riveted lap joint (one shear plane) or butt joint with two cover plates (two shear planes) under a force along
    the joint: rivet shear per shear plane, bearing on the plate, net section tension and the end and edge distances, by
    EN 1993-1-8:2005 tables 3.3 and 3.4 for hot-driven steel rivets or by allowable stresses for aluminium and sheet
    metal; blind rivets with the shear and tension capacity of the maker."""
    _VARIANT = "method"
    method: str = field(choices=("en1993", "allowable"), help="EN 1993-1-8 (steel) or allowable stresses")
    F: float = field(unit="N", min=0.0, help="force along the joint")
    n: int = field(min=1, help="number of rivets (in a butt joint: on one side of the joint)")
    d0: float = field(unit="mm", min=0.0, help="hole diameter (= diameter of the driven rivet)")
    t1: float = field(unit="mm", min=0.0, help="plate 1 (lap) or main plate (butt) thickness")
    t2: float = field(unit="mm", min=0.0, help="plate 2 (lap) or one cover plate (butt) thickness")
    joint: str = field("lap", choices=("lap", "butt"), help="lap joint or butt joint with two cover plates")
    rivet: str = field("solid", choices=("solid", "blind"), help="solid rivet or blind rivet (capacities of the maker)")
    rows: int = field(1, min=1, help="rows of rivets across the force")
    F_t: float = field(0.0, unit="N", min=0.0, help="tension along the rivet axes (whole joint)")
    b: float | None = field(None, unit="mm", min=0.0, help="plate width for the net section (None = no net section row)")
    e1: float | None = field(None, unit="mm", min=0.0, help="end distance in the force direction")
    e2: float | None = field(None, unit="mm", min=0.0, help="edge distance across the force")
    p1: float | None = field(None, unit="mm", min=0.0, help="spacing of the rows in the force direction")
    p2: float | None = field(None, unit="mm", min=0.0, help="spacing across the force")
    f_ur: float | None = field(None, unit="MPa", min=0.0, help="EN: ultimate strength of the rivet (e.g. 400)")
    fu: float | None = field(None, unit="MPa", min=0.0, help="EN: ultimate strength of the plates")
    fy: float | None = field(None, unit="MPa", min=0.0, help="EN: yield strength of the plates (gross section row)")
    gamma_M0: float = field(1.0, min=0.0, help="EN: partial factor of the gross section")
    gamma_M2: float = field(1.25, min=0.0, help="EN: partial factor of rivets, bearing and net section")
    tau_allow: float | None = field(None, unit="MPa", min=0.0, help="allowable: shear stress of the rivet")
    p_allow: float | None = field(None, unit="MPa", min=0.0, help="allowable: bearing pressure of the plate")
    sigma_allow: float | None = field(None, unit="MPa", min=0.0, help="allowable: tension stress of the plate")
    F_v_rivet: float | None = field(None, unit="N", min=0.0, help="blind rivet: shear capacity per rivet")
    F_t_rivet: float | None = field(None, unit="N", min=0.0, help="blind rivet: tension capacity per rivet")

    def run(self) -> dict:
        if self.n % self.rows:
            raise SchemaError(f"n = {self.n} is not divisible by rows = {self.rows}")
        blind, EN = self.rivet == "blind", self.method == "en1993"
        if blind:
            self._need("F_v_rivet", *(("F_t_rivet",) if self.F_t else ()))
        if EN:
            self._need("fu", *(() if blind else ("f_ur",)))
        else:
            self._need("p_allow", *(() if blind else ("tau_allow",)), *(("sigma_allow",) if self.b else ()))
        n, d0, k = self.n, self.d0, self.n // self.rows
        m = 1 if self.joint == "lap" else 2
        tb = min(self.t1, self.t2) if m == 1 else min(self.t1, 2 * self.t2)
        A0 = math.pi * d0 ** 2 / 4
        Fv, Fb, Ft = self.F / (n * m), self.F / n, self.F_t / n
        warns, res = [], {"F_v_Ed": Fv, "F_b_Ed": Fb, "t_bearing": tb, "A0": A0}
        L_j = (self.rows - 1) * (self.p1 or 0.0)
        beta = min(1.0, max(0.75, 1 - (L_j - 15 * d0) / (200 * d0)))
        p1 = self.p1 if self.rows > 1 else None
        p2 = self.p2 if k > 1 else None
        if (self.rows > 1 and self.p1 is None) or (k > 1 and self.p2 is None):
            warns.append("spacing p1 / p2 not given: the inner rivets are not checked for spacing")
        A_net = (self.b - k * d0) * tb if self.b else None
        if A_net is not None and A_net <= 0:
            raise SchemaError(f"b = {self.b:g} mm leaves no net section for {k} holes of d0 = {d0:g}")
        if EN:
            g = self.gamma_M2
            Fv_Rd = self.F_v_rivet if blind else 0.6 * self.f_ur * A0 / g
            Fv_Rd *= beta if not blind else 1.0
            Ft_Rd = self.F_t_rivet if blind else 0.6 * self.f_ur * A0 / g
            br = en.bearing_resistance(d0, d0, tb, self.f_ur or self.fu, self.fu, self.e1, self.e2, p1, p2, g)
            br.pop("warnings")
            rows = [Row("shear", "F_v,Ed <= F_v,Rd per shear plane (table 3.4" + (", beta_Lf 3.8)" if beta < 1 else ")"),
                        Fv, Fv_Rd, "N"),
                    Row("bearing", "F_b,Ed <= F_b,Rd (table 3.4)", Fb, br["F_b_Rd"], "N")]
            if A_net is not None:
                rows.append(Row("net_section", "F <= N_u,Rd = 0.9 A_net fu / gamma_M2 (6.2.3)", self.F,
                                0.9 * A_net * self.fu / g, "N"))
                if self.fy:
                    rows.append(Row("gross_section", "F <= N_pl,Rd = A fy / gamma_M0 (6.2.3)", self.F,
                                    self.b * tb * self.fy / self.gamma_M0, "N"))
            if Ft:
                rows += [Row("tension", "F_t,Ed <= F_t,Rd (table 3.4)", Ft, Ft_Rd, "N"),
                         Row("combined", "F_v,Ed / F_v,Rd + F_t,Ed / (1.4 F_t,Rd) <= 1 (table 3.4)",
                             en.combined(Fv, Fv_Rd, Ft, Ft_Rd), 1.0, "-")]
                if not blind:
                    warns.append("solid rivets in tension: EN 1993-1-8 3.4.1 (and practice) avoid it")
            res.update(F_v_Rd=Fv_Rd, F_t_Rd=Ft_Rd, beta_Lf=beta, **{k_: br[k_] for k_ in ("F_b_Rd", "k1", "alpha_b")})
            if not blind and not 400 <= self.f_ur <= 500:
                warns.append(f"f_ur = {self.f_ur:g} MPa: rivet steels of EN 1993-1-8 have about 400 MPa")
        else:
            Fv_Rd = self.F_v_rivet if blind else self.tau_allow * A0
            rows = [Row("shear", "F_v <= F_v,zul per shear plane" if blind else "tau = F_v / A0 <= tau_zul",
                        Fv if blind else Fv / A0, Fv_Rd if blind else self.tau_allow, "N" if blind else "MPa"),
                    Row("bearing", "p = F / (n d0 t) <= p_zul", Fb / (d0 * tb), self.p_allow, "MPa")]
            if A_net is not None:
                rows.append(Row("net_section", "sigma = F / A_net <= sigma_zul", self.F / A_net, self.sigma_allow, "MPa"))
            if Ft:
                if not blind:
                    raise SchemaError("allowable: solid rivets in tension are not covered; give rivet 'blind' with F_t_rivet")
                rows += [Row("tension", "F_t <= F_t,zul per rivet", Ft, self.F_t_rivet, "N"),
                         Row("combined", "F_v / F_v,zul + F_t / F_t,zul <= 1", Fv / Fv_Rd + Ft / self.F_t_rivet, 1.0, "-")]
            res.update(F_v_allow=Fv_Rd, tau=Fv / A0, p=Fb / (d0 * tb))
            if A_net is not None:
                res["sigma_net"] = self.F / A_net
        for key, v, f in (("e1", self.e1, 1.2), ("e2", self.e2, 1.2), ("p1", p1, 2.2), ("p2", p2, 2.4)):
            if v is not None:
                rows.append(Row(f"min_{key}", f"{f:g} d0 <= {key} (table 3.3)", f * d0, v, "mm", EN,
                                "" if EN else "EN 1993-1-8 minimum, informative"))
                hi = 4 * tb + 40 if key[0] == "e" else min(14 * tb, 200)
                if v > hi:
                    warns.append(f"{key} = {v:g} mm > {hi:g} mm (table 3.3 maximum for exposed steel / local buckling)")
        main = [r for r in rows if r.key in ("shear", "bearing", "net_section", "gross_section")]
        u = max(r.utilization for r in main)
        res.update(utilization=u, F_Rd=self.F / u if u else math.inf, A_net=A_net)
        checks = [check_item("n m F_v,Ed / F - 1", n * m * Fv / self.F - 1 if self.F else 0.0, 1e-12),
                  check_item("F_Rd at its own force: max utilization - 1",
                             max(r.utilization * res["F_Rd"] / self.F for r in main) - 1 if self.F and u else 0.0, 1e-12)]
        method = ["F_v,Ed = F / (n m), m = 1 (lap) / 2 (butt); F_b,Ed = F / n; t = min(t1, t2) (lap), min(t1, 2 t2) (butt)",
                  ("F_v,Rd = 0.6 f_ur A0 / gamma_M2 (A0 = pi d0^2 / 4), F_b,Rd = k1 alpha_b fu d0 t / gamma_M2 (smallest of "
                   "end / inner and edge / inner), N_u,Rd = 0.9 A_net fu / gamma_M2, beta_Lf for L_j > 15 d0"
                   if EN else "tau = F_v / A0, p = F_b / (d0 t), sigma = F / A_net against the allowables"),
                  "F_Rd = F / max utilization of shear, bearing and section"]
        return _out(res, {"F_*": "N", "A0": "mm^2", "A_net": "mm^2", "t_bearing": "mm", "tau": "MPa", "p": "MPa",
                          "sigma_net": "MPa", "beta_Lf": "-", "k1": "-", "alpha_b": "-", "utilization": "-"}, method,
                    {"standard": en.EDITION + " tables 3.3, 3.4, 3.8" if EN else "allowable stresses (given)",
                     "theory": "equal share of the rivets, no eccentricity of the lap joint (bending of the plates)"},
                    warns, rows, checks)
