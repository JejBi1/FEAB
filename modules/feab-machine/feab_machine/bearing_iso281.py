"""Rolling bearing life after ISO 281:2007 and static safety after ISO 76. Units N, 1/min, h, mm, mm^2/s.

L10 = (C / P)^p [10^6 rev], p = 3 ball, 10/3 roller; L_nm = a1 a_ISO L10; L_h = 10^6 L / (60 n). P = X Fr + Y Fa with the
factors of the bearing type: single-row deep-groove ball (e, Y interpolated in f0 Fa / C0, X = 0.56 when Fa / Fr > e) and
angular contact ball (alpha 15 ... 45 deg, single / tandem or a pair back-to-back / face-to-face) by ISO 281 table 3;
self-aligning ball, spherical roller and tapered roller from the catalogue e (cot alpha = 1.5 / e, ISO 281 tables 3, 8;
catalogue Y's take precedence); cylindrical roller P = Fr (locating with flanges: SKF 0.92 Fr + Y Fa); thrust ball
P = Fa; spherical roller thrust P = Fa + X Fr (SKF). P0 = max(X0 Fr + Y0 Fa, Fr) with X0, Y0 of ISO 76 (thrust: Y0 = 1),
s0 = C0 / P0. a_ISO from kappa and e_C C_u / P by the equations of ISO 281:2007 (thrust ball e_C C_u / (3 P), thrust
roller e_C C_u / (2.5 P)).
"""
from __future__ import annotations

import math

import numpy as np

from feab.analytic.checks import Row, check_item
from feab.model.schema import SchemaError
from feab.analytic.registry import calculator
from feab.model.schema import field as sfield

# ISO 281:2007 table 3, single-row radial ball bearings (normal clearance): f0 Fa / C0, e, Y (X = 0.56 for Fa / Fr > e)
DGBB = np.array([[0.172, 0.345, 0.689, 1.03, 1.38, 2.07, 3.45, 5.17, 6.89],
                 [0.19, 0.22, 0.26, 0.28, 0.30, 0.34, 0.38, 0.42, 0.44],
                 [2.30, 1.99, 1.71, 1.55, 1.45, 1.31, 1.15, 1.04, 1.00]])
# ISO 281:2007 table 3, angular contact ball bearings, alpha [deg] -> single row / tandem (X, Y, e) for Fa / Fr > e (X = 1,
# Y = 0 below e) and a pair back-to-back / face-to-face = double row (Y1 for Fa / Fr <= e, X2, Y2 above e); ISO 76: single
# row X0 = 0.5, Y0 [alpha], double row X0 = 1, 2 Y0
ACBB = {20.0: (0.43, 1.00, 0.57), 25.0: (0.41, 0.87, 0.68), 30.0: (0.39, 0.76, 0.80), 35.0: (0.37, 0.66, 0.95),
        40.0: (0.35, 0.57, 1.14), 45.0: (0.33, 0.50, 1.34)}
ACBB_PAIR = {20.0: (1.09, 0.70, 1.63), 25.0: (0.92, 0.67, 1.41), 30.0: (0.78, 0.63, 1.24), 35.0: (0.66, 0.60, 1.07),
             40.0: (0.55, 0.57, 0.93), 45.0: (0.47, 0.54, 0.81)}
ACBB_Y0 = {15.0: 0.46, 20.0: 0.42, 25.0: 0.38, 30.0: 0.33, 35.0: 0.29, 40.0: 0.26, 45.0: 0.22}
# alpha = 15 deg: rows f0 i Fa / C0, e, Y (single, X = 0.44), Y1 (pair, X = 1), Y2 (pair, X = 0.72)
ACBB15 = np.array([[0.178, 0.357, 0.714, 1.07, 1.43, 2.14, 3.57, 5.35, 7.14],
                   [0.38, 0.40, 0.43, 0.46, 0.47, 0.50, 0.55, 0.56, 0.56],
                   [1.47, 1.40, 1.30, 1.23, 1.19, 1.12, 1.02, 1.00, 1.00],
                   [1.65, 1.57, 1.46, 1.38, 1.34, 1.26, 1.14, 1.12, 1.12],
                   [2.39, 2.28, 2.11, 2.00, 1.93, 1.82, 1.66, 1.63, 1.63]])
# SKF spherical roller thrust bearings by series: (X, X0) of P = Fa + X Fr, P0 = Fa + X0 Fr (Fr <= 0.55 Fa)
THRUST_SRB = {"292": (1.1, 2.5), "293": (1.2, 2.7), "294": (1.3, 2.9)}
TYPES = ("deep_groove_ball", "angular_contact_ball", "self_aligning_ball", "cylindrical_roller", "tapered_roller",
         "spherical_roller", "thrust_ball", "thrust_spherical_roller", "ball", "roller")
ROLLERS = ("cylindrical_roller", "tapered_roller", "spherical_roller", "thrust_spherical_roller", "roller")
# ISO 281:2007 table 12: reliability [%] -> a1
A1 = {90.0: 1.0, 95.0: 0.64, 96.0: 0.55, 97.0: 0.47, 98.0: 0.37, 99.0: 0.25, 99.2: 0.22, 99.4: 0.19, 99.6: 0.16,
      99.8: 0.12, 99.9: 0.093, 99.92: 0.087, 99.94: 0.08, 99.95: 0.077}
# a_ISO = 0.1 [1 - (c1 - c2 / kappa^x)^q (e_C C_u / P)^s]^-w; x by kappa range [0.1, 0.4), [0.4, 1), [1, 4]
A_ISO = {"ball": (2.5671, (2.2649, 1.9987, 1.9987), 0.83, 1 / 3, 9.3),
         "roller": (1.5859, (1.3993, 1.2348, 1.2348), 1.0, 0.4, 9.185)}
KAPPA_EXP = (0.054381, 0.19087, 0.071739)


def a_iso(family: str, kappa: float, x: float) -> float:
    """Life modification factor of ISO 281:2007 (x = e_C C_u / P), limited to 50."""
    c1, c2, q, s, w = A_ISO[family]
    i = 0 if kappa < 0.4 else 1 if kappa < 1 else 2
    br = 1 - max(c1 - c2[i] / kappa ** KAPPA_EXP[i], 0.0) ** q * x ** s
    return 50.0 if br <= 0 else min(0.1 * br ** -w, 50.0)


def nu1(n: float, dm: float) -> float:
    """Rated viscosity nu1 [mm^2/s] of ISO 281:2007 for the speed n [1/min] and the mean diameter dm [mm]."""
    return 45000 * n ** -0.83 * dm ** -0.5 if n < 1000 else 4500 * n ** -0.5 * dm ** -0.5


@calculator("rolling_bearing", "Rolling bearing life (ISO 281)")
class RollingBearingCalc:
    """Basic and modified rating life of a rolling bearing after ISO 281:2007: equivalent dynamic load from the radial
    and axial force with the factors of the bearing type (deep-groove, angular contact, self-aligning ball, cylindrical,
    tapered, spherical roller, thrust ball, spherical roller thrust; or X, Y given), L10 in revolutions and hours,
    the reliability factor a1, the life modification factor a_ISO (given, or from the viscosity ratio kappa and the
    contamination factor e_C), and the static safety s0 = C0 / P0 after ISO 76."""
    C: float = sfield(unit="N", min=0.0, help="basic dynamic load rating")
    C0: float = sfield(unit="N", min=0.0, help="basic static load rating")
    Fr: float = sfield(unit="N", min=0.0, help="radial force")
    n: float = sfield(unit="1/min", min=0.0, help="speed")
    Fa: float = sfield(0.0, unit="N", min=0.0, help="axial force")
    type: str = sfield("deep_groove_ball", choices=TYPES, labels={"ball": "Ball, own X and Y", "roller": "Roller, own X and Y"},
                       help="deep_groove_ball = X, Y from the ISO 281 table; ball, roller = X, Y given; the other types "
                            "by ISO 281 / ISO 76 and the catalogue e, Y")
    f0: float | None = sfield(None, min=0.0, help="deep_groove_ball, angular_contact_ball 15 deg: factor f0 of the bearing "
                                                  "(catalogue, about 12-17)")
    alpha: float | None = sfield(None, unit="deg", choices=tuple(ACBB_Y0),
                                 help="angular_contact_ball: nominal contact angle (SKF B = 40, AC = 25)")
    arrangement: str = sfield("single", choices=("single", "pair"),
                              help="angular_contact_ball, tapered_roller: single bearing or tandem set (single), or a pair "
                                   "back-to-back / face-to-face (pair: factors of a double-row bearing, C and C0 of the pair)")
    X: float = sfield(1.0, min=0.0, help="ball, roller: radial factor")
    Y: float = sfield(0.0, min=0.0, help="ball, roller: axial factor; tapered_roller (single), cylindrical_roller "
                                         "(locating): Y of the catalogue")
    e: float | None = sfield(None, min=0.0, help="ball, roller: limit of Fa / Fr (Fa / Fr <= e: X = 1, Y = 0; None = X, Y "
                                                 "always); self_aligning_ball, tapered_roller, spherical_roller, "
                                                 "cylindrical_roller: e of the catalogue")
    Y1: float | None = sfield(None, min=0.0, help="double row (self-aligning, spherical, pair): Y for Fa / Fr <= e "
                                                  "(None = from e by ISO 281)")
    Y2: float | None = sfield(None, min=0.0, help="double row (self-aligning, spherical, pair): Y for Fa / Fr > e "
                                                  "(None = from e by ISO 281)")
    series: str = sfield("293", choices=tuple(THRUST_SRB), help="thrust_spherical_roller: series (X, X0 of SKF)")
    X0: float | None = sfield(None, min=0.0, help="static radial factor (None = by the type; 0.6 for ball bearings)")
    Y0: float | None = sfield(None, min=0.0, help="static axial factor (None = by the type; 0.5 for ball bearings)")
    reliability: float = sfield(90.0, unit="%", choices=tuple(A1), help="required reliability")
    a_ISO: float = sfield(1.0, min=0.0, max=50.0, help="life modification factor (used when C_u is not given)")
    C_u: float | None = sfield(None, unit="N", min=0.0, help="fatigue load limit (given = a_ISO after ISO 281)")
    e_C: float | None = sfield(None, min=0.0, max=1.0, help="contamination factor (with C_u)")
    kappa: float | None = sfield(None, min=0.0, help="viscosity ratio nu / nu1 (with C_u; None = from nu and dm)")
    nu: float | None = sfield(None, unit="mm^2/s", min=0.0, help="operating viscosity of the lubricant")
    dm: float | None = sfield(None, unit="mm", min=0.0, help="mean bearing diameter (d + D) / 2")
    L_req: float | None = sfield(None, unit="h", min=0.0, help="required life L_nmh (None = no check)")
    s0_min: float = sfield(1.0, min=0.0, help="required static safety")

    def _from_e(self, kY1: float, kY2: float, kY0: float) -> tuple[float, float, float, float]:
        """e and the double-row Y1, Y2, Y0 = k cot alpha with cot alpha = 1.5 / e (ISO 281, ISO 76), catalogue values first."""
        if self.e is None or self.e <= 0:
            raise SchemaError(f"{self.type}: give e of the catalogue")
        cot = 1.5 / self.e
        return (self.e, self.Y1 if self.Y1 is not None else kY1 * cot, self.Y2 if self.Y2 is not None else kY2 * cot,
                self.Y0 if self.Y0 is not None else kY0 * cot)

    def _factors(self, res: dict, warns: list) -> tuple[float, float, float | None, float | None, str]:
        """X, Y, X0, Y0 of the bearing type and the rule written to the method."""
        t, Fr, Fa = self.type, self.Fr, self.Fa
        over = Fa > (self.e if self.e is not None else 0.0) * Fr
        if t == "angular_contact_ball":
            if self.alpha is None:
                raise SchemaError("angular_contact_ball: give the contact angle alpha")
            pair = self.arrangement == "pair"
            if self.alpha == 15.0:
                if Fa > 0 and self.f0 is None:
                    raise SchemaError("angular_contact_ball 15 deg: give f0 (axial force)")
                r = (self.f0 or 0.0) * (2 if pair else 1) * Fa / self.C0
                e, Ys, Y1, Y2 = (float(np.interp(r, ACBB15[0], ACBB15[k])) for k in (1, 2, 3, 4))
                X2, Ys2 = (0.72, Y2) if pair else (0.44, Ys)
                res["f0_i_Fa_C0"] = r
                if Fa and not ACBB15[0, 0] <= r <= ACBB15[0, -1]:
                    warns.append(f"f0 i Fa / C0 = {r:.3g} outside the table 0.178..7.14: e and Y taken at the end")
            else:
                (Xs, Ys, e), (Y1, X2p, Y2p) = ACBB[self.alpha], ACBB_PAIR[self.alpha]
                X2, Ys2 = (X2p, Y2p) if pair else (Xs, Ys)
            res["e"] = e
            if pair:
                X, Y = (X2, Ys2) if Fa > e * Fr else (1.0, Y1)
                return X, Y, 1.0, 2 * ACBB_Y0[self.alpha], "ISO 281 table 3 / ISO 76, angular contact pair (double row)"
            X, Y = (X2, Ys2) if Fa > e * Fr else (1.0, 0.0)
            return X, Y, 0.5, ACBB_Y0[self.alpha], "ISO 281 table 3 / ISO 76, angular contact single row or tandem"
        if t == "self_aligning_ball":
            e, Y1, Y2, Y0 = self._from_e(0.42, 0.65, 0.44)
            res.update(e=e, Y1=Y1, Y2=Y2)
            X, Y = (0.65, Y2) if Fa > e * Fr else (1.0, Y1)
            return X, Y, 1.0, Y0, "self-aligning ball (double row), ISO 281 table 3 / ISO 76 with cot alpha = 1.5 / e"
        if t in ("spherical_roller", "tapered_roller") and (t == "spherical_roller" or self.arrangement == "pair"):
            e, Y1, Y2, Y0 = self._from_e(0.45, 0.67, 0.44)
            res.update(e=e, Y1=Y1, Y2=Y2)
            X, Y = (0.67, Y2) if Fa > e * Fr else (1.0, Y1)
            return X, Y, 1.0, Y0, f"{t.replace('_', ' ')} (double row), ISO 281 table 8 / ISO 76 with cot alpha = 1.5 / e"
        if t == "tapered_roller":
            if self.e is None or not self.Y > 0:
                raise SchemaError("tapered_roller: give e and Y of the catalogue")
            Y0 = self.Y0 if self.Y0 is not None else 0.22 * 1.5 / self.e
            res["e"] = self.e
            X, Y = (0.4, self.Y) if over else (1.0, 0.0)
            return X, Y, 0.5, Y0, "tapered roller single row or tandem, ISO 281 table 8 / ISO 76"
        if t == "cylindrical_roller":
            if Fa > 0:
                if self.e is None or not self.Y > 0:
                    raise SchemaError("cylindrical_roller with an axial force: give e and Y of the maker (SKF: e = 0.2, "
                                      "Y = 0.6 for series 10, 18, 19, 2, 3, 4; e = 0.3, Y = 0.4 for 12, 20, 22, 23, ...)")
                if Fa > 0.5 * Fr:
                    warns.append("cylindrical_roller: Fa > 0.5 Fr is beyond the SKF rule for flanged bearings")
                res["e"] = self.e
            X, Y = (0.92, self.Y) if Fa > 0 and over else (1.0, 0.0)
            return X, Y, 1.0, 0.0, "cylindrical roller: P = Fr; locating with flanges P = 0.92 Fr + Y Fa for Fa / Fr > e (SKF)"
        if t == "thrust_ball":
            if Fr > 0:
                raise SchemaError("thrust_ball: carries no radial force (Fr = 0)")
            return 0.0, 1.0, 0.0, 1.0, "thrust ball (alpha = 90 deg): P = Fa, P0 = Fa (ISO 281, ISO 76)"
        if t == "thrust_spherical_roller":
            X, X0 = THRUST_SRB[self.series]
            if Fr > 0.55 * Fa:
                raise SchemaError("thrust_spherical_roller: Fr > 0.55 Fa (SKF: carry the radial force by another bearing)")
            return X, 1.0, X0, 1.0, f"spherical roller thrust {self.series}: P = Fa + {X:g} Fr, P0 = Fa + {X0:g} Fr (SKF)"
        X, Y = (1.0, 0.0) if self.e is not None and Fa <= self.e * Fr else (self.X, self.Y)
        return X, Y, None, None, "X, Y given"

    def run(self) -> dict:
        roller = self.type in ROLLERS
        thrust = self.type.startswith("thrust")
        p = 10 / 3 if roller else 3.0
        Fr, Fa, res, warns, checks = self.Fr, self.Fa, {}, [], []
        rule = "X, Y from the deep-groove table (ISO 281 table 3)"
        X0t = Y0t = None
        if self.type == "deep_groove_ball":
            if Fa > 0 and self.f0 is None:
                raise SchemaError("deep_groove_ball: give f0 (axial force)")
            r = (self.f0 or 0.0) * Fa / self.C0
            e, Ytab = np.interp(r, DGBB[0], DGBB[1]), np.interp(r, DGBB[0], DGBB[2])
            X, Y = (0.56, Ytab) if Fa > e * Fr else (1.0, 0.0)
            res.update({"f0_Fa_C0": r, "e": e})
            if Fa and not DGBB[0, 0] <= r <= DGBB[0, -1]:
                warns.append(f"f0 Fa / C0 = {r:.3g} outside the table 0.172..6.89: e and Y taken at the end")
            if Fa > 0.5 * self.C0:
                warns.append("Fa > 0.5 C0: too high an axial load for a deep-groove ball bearing")
        else:
            X, Y, X0t, Y0t, rule = self._factors(res, warns)
        X0 = self.X0 if self.X0 is not None else X0t if X0t is not None else (None if roller else 0.6)
        Y0 = self.Y0 if self.Y0 is not None else Y0t if Y0t is not None else (None if roller else 0.5)
        if X0 is None or Y0 is None:
            raise SchemaError("roller: give X0 and Y0")
        P = X * Fr + Y * Fa
        if P <= 0:
            raise SchemaError("no load: give Fr or Fa")
        P0 = max(X0 * Fr + Y0 * Fa, Fr)
        L10 = (self.C / P) ** p
        hours = 1e6 / (60 * self.n) if self.n else math.inf
        a1 = A1[self.reliability]
        aiso, method = self.a_ISO, []
        if self.C_u is not None:
            if self.e_C is None:
                raise SchemaError("a_ISO: give e_C with C_u")
            kappa = self.kappa
            if kappa is None:
                if None in (self.nu, self.dm) or not self.n:
                    raise SchemaError("a_ISO: give kappa or nu, dm and n > 0")
                res["nu1"] = nu1(self.n, self.dm)
                kappa = self.nu / res["nu1"]
            if kappa < 0.1:
                raise SchemaError(f"kappa = {kappa:.3g} < 0.1: outside ISO 281 (a_ISO not defined)")
            if kappa > 4:
                warns.append(f"kappa = {kappa:.3g} > 4: a_ISO taken at kappa = 4 (ISO 281)")
            div = (2.5 if roller else 3.0) if thrust else 1.0     # thrust bearings: e_C C_u / (2.5 P) or / (3 P)
            aiso = a_iso("roller" if roller else "ball", min(kappa, 4.0), self.e_C * self.C_u / (div * P))
            res.update({"kappa": kappa, "eC_Cu_P": self.e_C * self.C_u / P})
            method.append(f"a_ISO = 0.1 [1 - (c1 - c2 / kappa^x)^q (e_C C_u / ({div:g} P))^s]^-w <= 50 (ISO 281:2007, "
                          + ("thrust " if thrust else "radial ") + ("roller" if roller else "ball") + " bearings)")
        Lnm = a1 * aiso * L10
        res.update({"X": X, "Y": Y, "P": P, "P0": P0, "p": p, "L10": L10, "L10h": L10 * hours, "a1": a1, "a_ISO": aiso,
                    "L_nm": Lnm, "L_nmh": Lnm * hours, "s0": self.C0 / P0, "C_P": self.C / P})
        checks.append(check_item("C / L10^(1/p) - P", self.C / L10 ** (1 / p) - P, 1e-9 * P))
        rows = [Row("static", "s0_min <= s0 = C0 / P0 (ISO 76)", self.s0_min, res["s0"], "-")]
        if self.L_req is not None:
            rows.insert(0, Row("life", "L_req <= L_nmh (ISO 281)", self.L_req, res["L_nmh"], "h"))
        if P > 0.5 * self.C:
            warns.append("P > 0.5 C: outside the usual range of the life equation (plastic deformation possible)")
        if self.reliability > 99 or aiso != 1:
            warns.append("a1 of a reliability above 99 % and a_ISO other than 1 hold only for the lubrication and cleanliness that the bearing maker confirms")
        units = {k: "N" for k in ("P", "P0")}
        units.update({"L10": "10^6 rev", "L_nm": "10^6 rev", "L10h": "h", "L_nmh": "h", "nu1": "mm^2/s"})
        units.update({k: "-" for k in res if k not in units})
        return {"results": res, "units": units, "warnings": warns, "checks": rows, "self_check": checks,
                "method": ["P = X Fr + Y Fa, L10 = (C / P)^p (p = 3 ball, 10/3 roller), L_h = 10^6 L / (60 n)", rule,
                           "L_nm = a1 a_ISO L10, a1 from ISO 281:2007 table 12", "P0 = max(X0 Fr + Y0 Fa, Fr), s0 = C0 / P0 "
                           "(ISO 76)", *method],
                "validity": {"theory": "ISO 281:2007 constant load and speed, normal operating temperature; the axial "
                                       "force on the bearing given (induced forces of pairs not computed); deep-groove "
                                       "table for normal clearance, single row", "type": self.type}}
