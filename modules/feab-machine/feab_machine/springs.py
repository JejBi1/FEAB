"""Springs: cylindrical helical compression, extension and torsion springs of round wire (EN 13906-1, -2, -3 style) and
disc springs (Almen-Laszlo, EN 16983 / DIN 2092 form). Units mm, N, MPa, t, s, rad.

Helical (EN 13906-1): R = G d^4 / (8 D^3 n), tau = 8 F D / (pi d^3), tau_k = k tau with the Bergstraesser factor
k = (w + 0.5) / (w - 0.75), w = D / d (Wahl: (4w - 1)/(4w - 4) + 0.615 / w, for comparison). Buckling (EN 13906-1):
s_K = L0 0.5 / (1 - G/E) [1 - sqrt(1 - (1 - G/E) / (0.5 + G/E) (pi D / (nu L0))^2)]. Surge frequency (both ends fixed):
f_e = d / (2 pi n D^2) sqrt(G / (2 rho)).
Torsion spring (EN 13906-3): R_M = E d^4 / (64 D n) per rad, sigma_q = q 32 M / (pi d^3), q = (w + 0.07) / (w - 0.75).
Disc spring: delta = De / Di, K1 = (1/pi) ((delta - 1)/delta)^2 / ((delta + 1)/(delta - 1) - 2 / ln delta),
F = 4 E / (1 - mu^2) t^4 / (K1 De^2) (s/t) [(h0/t - s/t)(h0/t - s/(2t)) + 1].
"""
from __future__ import annotations

import math

from feab.analytic.checks import NeedsFields, check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield


def bergstraesser(w: float) -> float:
    return (w + 0.5) / (w - 0.75)


def wahl(w: float) -> float:
    return (4 * w - 1) / (4 * w - 4) + 0.615 / w


def buckling_sk(L0, D, nu, G, E) -> float | None:
    """Theoretical buckling deflection s_K (EN 13906-1); None = the spring does not buckle (radicand < 0)."""
    gE = G / E
    rad = 1 - (1 - gE) / (0.5 + gE) * (math.pi * D / (nu * L0)) ** 2
    if rad < 0:
        return None
    return L0 * 0.5 / (1 - gE) * (1 - math.sqrt(rad))


def disc_constants(De, Di):
    dl = De / Di
    L = math.log(dl)
    K1 = ((dl - 1) / dl) ** 2 / ((dl + 1) / (dl - 1) - 2 / L) / math.pi
    K2 = 6 / math.pi * ((dl - 1) / L - 1) / L
    K3 = 3 / math.pi * (dl - 1) / L
    return dl, K1, K2, K3


def disc_force(s, t, h0, De, K1, E, mu):
    c = 4 * E / (1 - mu * mu) * t ** 4 / (K1 * De * De)
    return c * (s / t) * ((h0 / t - s / t) * (h0 / t - s / (2 * t)) + 1)


def disc_stiffness(s, t, h0, De, K1, E, mu):
    c = 4 * E / (1 - mu * mu) * t ** 3 / (K1 * De * De)
    x, hh = s / t, h0 / t
    return c * ((hh * hh - 3 * hh * x + 1.5 * x * x) + 1)


def disc_stresses(s, t, h0, De, dl, K1, K2, K3, E, mu):
    c = -4 * E / (1 - mu * mu) * t * t / (K1 * De * De) * (s / t)
    m = h0 / t - s / (2 * t)
    return {"sigma_OM": c * 3 / math.pi, "sigma_I": c * (K2 * m + K3), "sigma_II": c * (K2 * m - K3),
            "sigma_III": c / dl * ((K2 - 2 * K3) * m - K3), "sigma_IV": c / dl * ((K2 - 2 * K3) * m + K3)}


UNITS = {"R": "N/mm", "F": "N", "s": "mm", "tau": "MPa", "tau_k": "MPa", "k_bergstraesser": "-", "k_wahl": "-", "w": "-",
         "s_K": "mm", "L_K": "mm", "f_e": "Hz", "m_active": "t", "L_c": "mm", "s_c": "mm", "F_c": "N", "tau_c": "MPa", "tau_kc": "MPa", "s_other_roots": "mm",
         "R_M": "N mm/rad", "M": "N mm", "phi": "rad", "phi_deg": "deg", "sigma": "MPa", "sigma_q": "MPa", "q": "-",
         "sigma_OM": "MPa", "sigma_I": "MPa", "sigma_II": "MPa", "sigma_III": "MPa", "sigma_IV": "MPa", "F_flat": "N",
         "delta": "-", "K1": "-", "K2": "-", "K3": "-", "wire_length": "mm"}


@calculator("helical_spring", "Helical and disc springs")
class HelicalSpringCalc(NeedsFields):
    """Cylindrical helical compression, extension and torsion springs of round wire (rate, corrected shear or bending
    stress, solid length, buckling of compression springs, surge frequency) and disc springs (Almen-Laszlo force,
    stiffness and stresses at the points OM, I-IV)."""
    type: str = sfield(choices=("compression", "extension", "torsion", "disc"),
                       help="Kind of the spring; it decides which of the fields are used.")
    d: float | None = sfield(None, unit="mm", min=0.0, help="wire diameter")
    D: float | None = sfield(None, unit="mm", min=0.0, help="mean coil diameter")
    n: float | None = sfield(None, unit="-", min=0.0, help="number of active coils")
    n_total: float | None = sfield(None, unit="-", min=0.0, help="total coils (compression: solid length); empty = n + 2")
    L0: float | None = sfield(None, unit="mm", min=0.0, help="free length (compression: buckling)")
    seating: float = sfield(0.5, min=0.0, help="buckling seating coefficient nu (0.5 both ends fixed, 0.7, 1 both guided, 2 free)")
    F0: float = sfield(0.0, unit="N", min=0.0, help="extension: initial tension")
    s: float | None = sfield(None, unit="mm", help="deflection (or for the disc spring: deflection of one disc)")
    F: float | None = sfield(None, unit="N", help="force (instead of s, not both)")
    M: float | None = sfield(None, unit="N mm", help="torsion: moment")
    G: float = sfield(81500.0, unit="MPa", min=0.0)
    E: float = sfield(206000.0, unit="MPa", min=0.0)
    rho: float = sfield(7.85e-9, unit="t/mm^3", min=0.0)
    mu: float = sfield(0.3, min=0.0, max=0.5, help="disc spring: Poisson ratio")
    De: float | None = sfield(None, unit="mm", min=0.0, help="disc: outer diameter")
    Di: float | None = sfield(None, unit="mm", min=0.0, help="disc: inner diameter")
    t: float | None = sfield(None, unit="mm", min=0.0, help="disc: thickness")
    h0: float | None = sfield(None, unit="mm", min=0.0, help="disc: free cone height (l0 - t)")
    _VARIANT = "type"

    def run(self) -> dict:
        if self.type != "torsion" and self.s is not None and self.F is not None:
            raise SchemaError(f"{self.type}: give the deflection s or the force F, not both (one follows from the other)")
        return self._disc() if self.type == "disc" else self._helical()

    def _helical(self):
        self._need("d", "D", "n")
        d, D, n, G = self.d, self.D, self.n, self.G
        w = D / d
        if w <= 0.75 + 1e-9:
            raise SchemaError("D / d too small")
        res: dict = {"w": w}
        warns, items = [], []
        if not 4 <= w <= 20:
            warns.append(f"spring index w = {w:.3g} outside 4..20 (EN 13906 recommends this range)")
        if self.type == "torsion":
            return self._torsion(w, res, warns, items)
        R = G * d ** 4 / (8 * D ** 3 * n)
        kB, kW = bergstraesser(w), wahl(w)
        res.update({"R": R, "k_bergstraesser": kB, "k_wahl": kW, "wire_length": math.pi * D * (self.n_total or n + 2)})
        F0 = self.F0 if self.type == "extension" else 0.0
        if self.F is not None:
            Fv = self.F
            sv = max(Fv - F0, 0.0) / R
        elif self.s is not None:
            sv = self.s
            Fv = F0 + R * sv
        else:
            Fv = sv = None
        if Fv is not None:
            tau = 8 * Fv * D / (math.pi * d ** 3)
            res.update({"F": Fv, "s": sv, "tau": tau, "tau_k": kB * tau})
            items.append(check_item("tau from the deflection G d s / (pi n D^2) / (8 (F - F0) D / (pi d^3)) - 1",
                                    (G * d * sv / (math.pi * n * D * D)) / (8 * (Fv - F0) * D / (math.pi * d ** 3)) - 1
                                    if Fv - F0 > 0 else 0.0, 1e-12))
        # energy check of the rate: torsion of the wire, U = T^2 l / (2 G Ip), T = F D / 2, l = pi D n
        Ip = math.pi * d ** 4 / 32
        items.append(check_item("rate from wire torsion energy: 4 G Ip / (pi D^3 n) / R - 1",
                                4 * G * Ip / (math.pi * D ** 3 * n) / R - 1, 1e-12))
        m = self.rho * math.pi * d * d / 4 * math.pi * D * n
        fe = d / (2 * math.pi * n * D * D) * math.sqrt(G / (2 * self.rho))
        res.update({"m_active": m, "f_e": fe})
        items.append(check_item("surge frequency f_e / (0.5 sqrt(R / m)) - 1", fe / (0.5 * math.sqrt(R / m)) - 1, 1e-12))
        if self.type == "compression":
            nt = self.n_total if self.n_total is not None else n + 2
            Lc = nt * d
            res["L_c"] = Lc
            if self.L0 is not None:
                sc = self.L0 - Lc
                tau_c = 8 * R * sc * D / (math.pi * d ** 3)
                res.update({"s_c": sc, "F_c": R * sc, "tau_c": tau_c, "tau_kc": kB * tau_c})
                if sv is not None and sv > sc > 0:
                    warns.append(f"s = {sv:.4g} mm is beyond the solid length (s_c = {sc:.4g} mm): the coils touch, the spring "
                                 "cannot take this deflection and the force and stress are not valid")
                if sc <= 0:
                    warns.append("L0 <= solid length")
                sk = buckling_sk(self.L0, D, self.seating, G, self.E)
                res["s_K"] = sk
                if sk is None:
                    res["buckling"] = "no buckling (theoretically stable for any deflection)"
                else:
                    res["L_K"] = self.L0 - sk
                    res["buckling"] = "buckles at s_K" if sk < sc else "stable up to solid length"
                    if sv is not None and sv >= sk:
                        warns.append("the deflection reaches the buckling deflection s_K: guide the spring or change it")
            warns.append("tau_c at solid length is the uncorrected stress for the static check of EN 13906-1; tau_kc and "
                         "tau_k (with the Bergstraesser factor) are for fatigue; the limits of the wire material are not checked here")
        else:
            warns.append("extension spring: the stresses in the hooks / loops are not included")
        method = ["R = G d^4 / (8 D^3 n), tau = 8 F D / (pi d^3), tau_k = k tau, k = (w + 0.5)/(w - 0.75) (EN 13906-1)",
                  "Wahl factor (4w - 1)/(4w - 4) + 0.615/w for comparison",
                  "f_e = d / (2 pi n D^2) sqrt(G / 2 rho) (both ends fixed, first mode)"]
        if self.type == "compression":
            method.append("buckling: s_K = L0 0.5/(1 - G/E) [1 - sqrt(1 - (1 - G/E)/(0.5 + G/E) (pi D/(nu L0))^2)]")
        if self.type == "extension":
            method.append("F = F0 + R s (initial tension F0)")
        return {"results": res, "units": UNITS, "method": method,
                "validity": {"theory": "linear, small pitch angle, round wire, active coils only"}, "warnings": warns,
                "self_check": items}

    def _torsion(self, w, res, warns, items):
        d, D, n, E = self.d, self.D, self.n, self.E
        RM = E * d ** 4 / (64 * D * n)
        q = (w + 0.07) / (w - 0.75)
        res.update({"R_M": RM, "q": q})
        if self.M is not None:
            phi = self.M / RM
            sig = 32 * self.M / (math.pi * d ** 3)
            res.update({"M": self.M, "phi": phi, "phi_deg": math.degrees(phi), "sigma": sig, "sigma_q": q * sig})
        I = math.pi * d ** 4 / 64
        items.append(check_item("rate from wire bending energy: E I / (pi D n) / R_M - 1", E * I / (math.pi * D * n) / RM - 1, 1e-12))
        warns.append("legs and friction on a mandrel are not included; the coil diameter shrinks when the spring winds up")
        return {"results": res, "units": UNITS,
                "method": ["R_M = E d^4 / (64 D n) per rad, sigma = 32 M / (pi d^3), sigma_q = q sigma, q = (w + 0.07)/(w - 0.75) "
                           "(EN 13906-3)"],
                "validity": {"theory": "linear bending of the wire, active coils only"}, "warnings": warns, "self_check": items}

    def _disc(self):
        self._need("De", "Di", "t", "h0")
        if not self.De > self.Di > 0:
            raise SchemaError("disc: need De > Di > 0")
        if not (self.h0 > 0 and self.t > 0):
            raise SchemaError("disc: need h0 > 0 and t > 0 (a flat disc has no characteristic of a disc spring)")
        De, t, h0, E, mu = self.De, self.t, self.h0, self.E, self.mu
        dl, K1, K2, K3 = disc_constants(De, self.Di)
        Fc = disc_force(h0, t, h0, De, K1, E, mu)
        res = {"delta": dl, "K1": K1, "K2": K2, "K3": K3, "F_flat": Fc}
        items = [check_item("F(h0) / (4 E t^3 h0 / ((1 - mu^2) K1 De^2)) - 1",
                            Fc / (4 * E * t ** 3 * h0 / ((1 - mu * mu) * K1 * De * De)) - 1, 1e-12)]
        warns = []
        sv = self.s
        if sv is None and self.F is not None:
            # F(s) is not monotonic for h0 / t > sqrt(2): sample [0, h0], refuse F above the maximum, take the first
            # crossing (the rising branch) and report the other deflections with the same force
            ns = 400
            ss = [h0 * i / ns for i in range(ns + 1)]
            fs = [disc_force(x, t, h0, De, K1, E, mu) for x in ss]
            if self.F > max(fs) * (1 + 1e-12):
                raise SchemaError(f"disc: F = {self.F:g} N is above the largest force of the characteristic "
                                  f"{max(fs):g} N on 0 <= s <= h0")
            roots = []
            for i in range(ns):
                a, b = fs[i] - self.F, fs[i + 1] - self.F
                if a == 0.0:
                    r = ss[i]
                elif a * b < 0 or b == 0.0:
                    lo, hi = ss[i], ss[i + 1]
                    for _ in range(200):
                        mid = 0.5 * (lo + hi)
                        if (disc_force(mid, t, h0, De, K1, E, mu) - self.F) * a > 0:
                            lo = mid
                        else:
                            hi = mid
                    r = 0.5 * (lo + hi)
                else:
                    continue
                if not roots or abs(r - roots[-1]) > 1e-9 * h0:
                    roots.append(r)
            sv = roots[0]
            if len(roots) > 1:
                res["s_other_roots"] = roots[1:]
                warns.append("F is reached at more than one deflection (falling part of the characteristic): s = "
                             + ", ".join(f"{r:.6g}" for r in roots) + " mm; the first one (loading from s = 0) is used")
        if sv is not None:
            Fv = disc_force(sv, t, h0, De, K1, E, mu)
            res.update({"s": sv, "F": Fv, "R": disc_stiffness(sv, t, h0, De, K1, E, mu)})
            res.update(disc_stresses(sv, t, h0, De, dl, K1, K2, K3, E, mu))
            hs = 1e-6 * h0
            dF = (disc_force(sv + hs, t, h0, De, K1, E, mu) - disc_force(sv - hs, t, h0, De, K1, E, mu)) / (2 * hs)
            items.append(check_item("stiffness: analytic / central difference - 1", res["R"] / dF - 1, 1e-6))
            if sv > h0 * (1 + 1e-9):
                warns.append(f"s = {sv:g} mm is beyond the flat position (h0 = {h0:g} mm): the disc cannot be deflected so far, "
                             "the force and the stresses are not valid")
            elif sv > 0.75 * h0:
                warns.append("s > 0.75 h0: the Almen-Laszlo force is less accurate near the flat position (EN 16983)")
        if h0 / t > math.sqrt(2):
            warns.append("h0 / t > sqrt(2): the characteristic has a falling part (snap-through possible)")
        if not 1.5 <= dl <= 3.5:
            warns.append("De / Di outside the usual 1.5..3.5")
        warns.append("no contact flats (K4 = 1); stacks: parallel n_p multiplies F, series n_s multiplies s; friction is not included")
        return {"results": res, "units": UNITS,
                "method": ["Almen-Laszlo: F = 4E/(1 - mu^2) t^4/(K1 De^2) (s/t)[(h0/t - s/t)(h0/t - s/(2t)) + 1]",
                           "stresses at OM, I, II, III, IV (EN 16983 / DIN 2092 form, negative = compression)"],
                "validity": {"theory": "Almen-Laszlo: rigid rotation of the cross-section, no flats"}, "warnings": warns,
                "self_check": items}
