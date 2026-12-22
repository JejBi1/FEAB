"""Shaft strength and fatigue at one cross-section after DIN 743-1, -2, -3:2012. Units mm, N, MPa, N mm, um for Rz.

The three stress components are handled as arrays in the order tension-compression (zd), bending (b), torsion (t):
nominal stress -> notch factor beta (from the form factor alpha and the support number n, or from the tests of DIN 743-2 for
key seats and interference fits) -> K = (beta / K2 + 1 / K_F - 1) / K_V -> sigma_WK = K1 sigma_W(d_B) / K ->
psi = sigma_WK / (2 K1 R_m - sigma_WK) -> sigma_ADK (load case 1: sigma_mv constant, 2: sigma_mv / sigma_a constant,
limited by the part yield strength sigma_FK) ->
S_D = 1 / sqrt((sigma_zda / sigma_zdADK + sigma_ba / sigma_bADK)^2 + (tau_ta / tau_tADK)^2), static S_F the same with
the maximum stresses against sigma_FK = K1 K2F gamma_F R_e.
"""
from __future__ import annotations

import math

import numpy as np

from feab.analytic.checks import NeedsFields, Row, check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield

S = ("zd", "b", "t")                                    # tension-compression, bending, torsion
STRESS = ("sigma_zd", "sigma_b", "tau_t")
LG20 = math.log10(20.0)
NOTCHES = ("plain", "shoulder", "groove", "hole", "key_seat", "interference_fit", "alpha", "beta")
# (C_r/t, C_r/d, C_extra, extra power of r/t) of alpha = 1 + 1 / sqrt(a r/t + b r/d (1 + 2 r/d)^2 + c (r/t)^k d/D)
ALPHA = {"shoulder": ((0.62, 7.0, 0.0, 0), (0.62, 11.6, 0.2, 3), (3.4, 38.0, 1.0, 2)),
         "groove": ((0.22, 2.74, 0.0, 0), (0.2, 5.5, 0.0, 0), (0.7, 20.6, 0.0, 0))}
# transverse hole, u = 2 r / d (DIN 743-2, up to 0.3): alpha = A + B u + C sqrt(u) on the stresses of the net section
ALPHA_HOLE = ((3.0, -1.0, 0.0), (3.0, 1.4, -2.8), (2.023, 0.0, -1.125))
G_COEF = {"shoulder": (2.3, 1.15), "groove": (2.0, 1.0), "hole": (2.3, 1.15), "alpha": (2.3, 1.15)}  # G' = c (1 + phi) / r
TESTED = {"key_seat": (3.0, 0.38, lambda b: 0.56 * b + 0.1), "interference_fit": (2.7, 0.43, lambda b: 0.65 * b)}
D_BK = 40.0
GAMMA_F = (1.0, 1.05, 1.1, 1.15)                        # static notch factor by alpha: <= 1.5, <= 2, <= 3, > 3


def k1(d: float, group: str, which: str) -> float:
    """Technological size factor K1(d_eff) of R_m ('Rm', also the fatigue strengths) or R_e ('Re')."""
    if group == "none":
        return 1.0
    if group == "quenched_tempered":                    # DIN 743-2:2012 6.2: R_e 0.34 (new in 2012), R_m 0.26
        dB, c = 16.0, 0.26 if which == "Rm" else 0.34
    else:
        dB, c = (100.0, 0.23) if which == "Rm" else (32.0, 0.26)
    return 1 - c * math.log10(min(max(d, dB), 300.0) / dB)


def k2(d: float) -> float:
    """Geometric size factor K2(d) of bending and torsion (tension: 1)."""
    return 1 - 0.2 * math.log10(min(max(d, 7.5), 150.0) / 7.5) / LG20


def k3(d: float, a: float) -> float:
    """Geometric size factor K3(d) of the notch (alpha, or beta(d_BK) for the tested notches)."""
    return 1 - 0.2 * math.log10(a) * math.log10(min(max(d, 7.5), 150.0) / 7.5) / LG20


def form_factors(kind: str, d: float, D: float, r: float) -> np.ndarray:
    t = (D - d) / 2
    return np.array([1 + 1 / math.sqrt(a * r / t + b * r / d * (1 + 2 * r / d) ** 2 + c * (r / t) ** k * d / D)
                     for a, b, c, k in ALPHA[kind]])


def hole_form_factors(u: float) -> np.ndarray:
    """alpha (zd, b, t) of a transverse hole of the diameter u d, for the nominal stresses of the net section."""
    return np.array([a + b * u + c * math.sqrt(u) for a, b, c in ALPHA_HOLE])


@calculator("shaft", "Shaft strength and fatigue (DIN 743)")
class ShaftCalc(NeedsFields):
    """Strength of a solid or hollow round shaft at one cross-section after DIN 743 (2012): nominal stresses of tension,
    bending and torsion, notch factors of a shoulder, groove, transverse hole, key seat or interference fit, size,
    roughness and surface hardening factors, fatigue limits of the part, mean stress sensitivity, permissible amplitudes
    for load case 1 or 2 and the safety against fatigue S_D and against yielding S_F."""
    d: float = sfield(unit="mm", min=0.0, help="shaft diameter at the section (the smaller one at a shoulder, the root of a groove)")
    Rm: float = sfield(unit="MPa", min=0.0, help="tensile strength at the reference diameter d_B")
    Re: float = sfield(unit="MPa", min=0.0, help="yield strength at the reference diameter d_B")
    d_i: float = sfield(0.0, unit="mm", min=0.0, help="bore of a hollow shaft (0 = solid)")
    d_eff: float | None = sfield(None, unit="mm", min=0.0, help="diameter of the heat-treated blank for K1 (None = d)")
    notch: str = sfield("shoulder", choices=NOTCHES, help="notch at the section")
    D: float | None = sfield(None, unit="mm", min=0.0, help="shoulder, groove: larger diameter")
    r: float | None = sfield(None, unit="mm", min=0.0, help="shoulder, groove: fillet or groove radius; alpha: notch radius")
    d_hole: float | None = sfield(None, unit="mm", min=0.0, help="hole: diameter of the transverse hole")
    alpha_sigma: float | None = sfield(None, min=1.0, help="form factor of bending (alpha; overrides the formula of a shoulder, groove or hole; hole: for the net section)")
    alpha_zd: float | None = sfield(None, min=1.0, help="form factor of tension (None = the bending one, hole: the formula)")
    alpha_tau: float | None = sfield(None, min=1.0, help="form factor of torsion (alpha; overrides the formula; hole: for the net section)")
    beta_sigma: float | None = sfield(None, min=1.0, help="beta: notch factor of bending and tension at the diameter d")
    beta_tau: float | None = sfield(None, min=1.0, help="beta: notch factor of torsion at the diameter d")
    material: str = sfield("quenched_tempered", choices=("quenched_tempered", "structural", "none"),
                           help="steel group of K1 (none = the strengths already hold for the part size)")
    sigma_bW: float | None = sfield(None, unit="MPa", min=0.0, help="bending fatigue strength (None = 0.5 R_m)")
    sigma_zdW: float | None = sfield(None, unit="MPa", min=0.0, help="tension-compression fatigue strength (None = 0.4 R_m)")
    tau_tW: float | None = sfield(None, unit="MPa", min=0.0, help="torsion fatigue strength (None = 0.3 R_m)")
    Rz: float = sfield(6.3, unit="um", min=0.0, help="mean roughness depth at the notch")
    K_V: float = sfield(1.0, min=0.5, help="surface hardening factor (1 = none)")
    Mb_m: float = sfield(0.0, unit="N mm", help="bending moment, mean")
    Mb_a: float = sfield(0.0, unit="N mm", min=0.0, help="bending moment, amplitude (rotating shaft: the whole bending moment)")
    T_m: float = sfield(0.0, unit="N mm", help="torque, mean")
    T_a: float = sfield(0.0, unit="N mm", min=0.0, help="torque, amplitude")
    F_m: float = sfield(0.0, unit="N", help="axial force, mean (> 0 tension)")
    F_a: float = sfield(0.0, unit="N", min=0.0, help="axial force, amplitude")
    load_case: int = sfield(1, choices=(1, 2), help="DIN 743-1 load case: 1 = sigma_mv constant, 2 = sigma_mv / sigma_a constant")
    S_min: float = sfield(1.2, min=1.0, help="minimum safety against fatigue and yielding")
    _VARIANT = "notch"

    def _alpha(self, d: float) -> tuple[np.ndarray, float]:
        """Form factors (zd, b, t) and the notch radius of G'."""
        n = self.notch
        if n in ("shoulder", "groove"):
            self._need("D", "r")
            if not self.D > d:
                raise SchemaError(f"{n}: need D > d")
            a = form_factors(n, d, self.D, self.r)
            r = self.r
        elif n == "hole":
            a, r = hole_form_factors(self.d_hole / d), self.d_hole / 2
        else:
            self._need("r", "alpha_sigma", "alpha_tau")
            a, r = np.ones(3), self.r
        zd = self.alpha_zd or (None if n == "hole" else self.alpha_sigma)       # a hole: tension is well above bending
        for i, v in ((1, self.alpha_sigma), (0, zd), (2, self.alpha_tau)):
            if v is not None:
                a[i] = v
        return a, r

    def run(self) -> dict:
        d, di, n = self.d, self.d_i, self.notch
        if not 0 <= di < d:
            raise SchemaError("need 0 <= d_i < d")
        de = self.d_eff or d
        K1m, K1e = k1(de, self.material, "Rm"), k1(de, self.material, "Re")
        sB, sS = K1m * self.Rm, K1e * self.Re
        if not self.Re < self.Rm:
            raise SchemaError("need Re < Rm")
        q = di / d
        A, Wb = math.pi / 4 * d * d * (1 - q * q), math.pi / 32 * d ** 3 * (1 - q ** 4)
        W = np.array([A, Wb, 2 * Wb])
        res, warns = {}, []
        if n == "hole":                                 # net section: the strip d_0 wide over the diameter is missing
            self._need("d_hole")
            u, dW = self.d_hole / d, self.d_hole * (d ** 3 - di ** 3) / (6 * d)
            W = W - [self.d_hole * (d - di), dW, dW]
            if u >= 1 or W.min() <= 0:
                raise SchemaError(f"d_hole = {self.d_hole:g} mm leaves no net section of the shaft d = {d:g} mm")
            if u > 0.3:
                warns.append(f"d_hole / d = {u:.3g}: the alpha formulas of DIN 743-2 for a transverse hole end at 0.3")
            res.update({"A_net": W[0], "W_b_net": W[1], "W_t_net": W[2]})
        sm = np.array([self.F_m, self.Mb_m, self.T_m]) / W
        sa = np.array([self.F_a, self.Mb_a, self.T_a]) / W
        alpha = np.ones(3)
        if n in ("plain", "beta"):
            beta = np.ones(3) if n == "plain" else np.array([*[self._req("beta_sigma")] * 2, self._req("beta_tau")])
            nn = G = None
        elif n in TESTED:
            c, ex, tau_of = TESTED[n]
            bs = c * (sB / 1000) ** ex
            bk = np.array([bs, bs, tau_of(bs)])
            beta = bk * np.array([k3(D_BK, b) / k3(d, b) for b in bk])
            nn = G = None
            res["beta_d_BK"] = bk.tolist()
        else:
            alpha, r = self._alpha(d)
            cs, ct = G_COEF[n]
            phi = 0.0
            if n in ("shoulder", "groove"):
                t = (self.D - d) / 2
                phi = 1 / (4 * math.sqrt(t / r) + 2) if t / d <= 0.25 or self.D / d <= 1.5 else 0.0
                if self.D / d > 2 or r / d < 0.02:
                    warns.append(f"D / d = {self.D / d:.3g}, r / d = {r / d:.3g}: check the range of the alpha formulas of DIN 743-2")
            G = np.array([cs * (1 + phi) / r] * 2 + [ct / r])
            nn = 1 + np.sqrt(G) * 10 ** -(0.33 + sS / 712.0)
            beta = alpha / nn
            res.update({"phi": phi, "G_sigma": G[1], "G_tau": G[2]})
        KFs = 1 - 0.22 * math.log10(max(self.Rz, 1.0)) * (math.log10(sB / 20) - 1)
        KF = np.array([KFs, KFs, 0.575 * KFs + 0.425])
        K2 = np.array([1.0, k2(d), k2(d)])
        K = (beta / K2 + 1 / KF - 1) / self.K_V
        W0 = np.array([self.sigma_zdW or 0.4 * self.Rm, self.sigma_bW or 0.5 * self.Rm, self.tau_tW or 0.3 * self.Rm])
        WK = W0 * K1m / K
        psi = WK / (2 * sB - WK)
        hard, hollow = self.K_V > 1, di > 0
        # DIN 743-1 tables 3 and 4 (solid / hollow): no hard layer b 1.2 / 1.1, t 1.2 / 1.0; hard layer b, t 1.1 / 1.0
        K2F = np.array([1.0, 1.2 - 0.1 * hard - 0.1 * hollow, 1.0 if hollow else 1.2 - 0.1 * hard])
        gam = np.array([1.0 if hard else GAMMA_F[int(np.searchsorted((1.5, 2.0, 3.0), a))] for a in alpha[:2]] + [1.0])
        FK = K1e * K2F * gam * self.Re * np.array([1, 1, 1 / math.sqrt(3)])
        smv = math.hypot(sm[0] + sm[1], math.sqrt(3) * sm[2])
        mv = np.array([smv, smv, smv / math.sqrt(3)])
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(sa > 0, mv / sa, np.inf)
            ADK = (np.maximum(np.minimum(WK - psi * mv, FK - mv), 0.0) if self.load_case == 1
                   else np.minimum(WK / (1 + psi * ratio), FK / (1 + ratio)))
            u = np.where(sa > 0, sa / ADK, 0.0)
        S_D = 1 / math.hypot(u[0] + u[1], u[2]) if u.any() else math.inf
        smax = np.abs(sm) + sa
        uF = smax / FK
        S_F = 1 / math.hypot(uF[0] + uF[1], uF[2]) if uF.any() else math.inf
        if (ADK[sa > 0] <= 0).any():
            raise SchemaError("the mean stress reaches the yield strength of the part: no fatigue strength is left")
        for nm, v in (("alpha", alpha), ("n", nn), ("beta", beta), ("K", K)):
            if v is not None:
                res.update({f"{nm}_{s}": float(x) for s, x in zip(S, v)})
        for c, m_, a_, wk, adk, fk, p in zip(STRESS, sm, sa, WK, ADK, FK, psi):
            res.update({f"{c}_m": m_, f"{c}_a": a_, f"{c}WK": wk, f"{c}FK": fk, f"{c}ADK": None if self.load_case == 2 and not a_ else adk,
                        f"psi_{c}K": p})
        res.update({"sigma_mv": smv, "tau_mv": smv / math.sqrt(3), "K1_Rm": K1m, "K1_Re": K1e, "R_m_d": sB, "R_e_d": sS,
                    "K2": k2(d), "K_F_sigma": KF[0], "K_F_tau": KF[2], "K2F_b": K2F[1], "K2F_t": K2F[2], "gamma_F": gam[1],
                    "S_D": S_D, "S_F": S_F})
        units = {k: "MPa" for k in res if k.startswith(("sigma", "tau", "R_"))}
        units.update({"G_sigma": "1/mm", "G_tau": "1/mm", "S_D": "-", "S_F": "-"})
        units.update({k: u_ for k, u_ in (("A_net", "mm^2"), ("W_b_net", "mm^3"), ("W_t_net", "mm^3")) if k in res})
        units.update({k: "-" for k in res if k not in units})
        # self-check: each permissible amplitude lies on the boundary of the Haigh diagram of the part
        checks = []
        for i in np.nonzero(sa > 0)[0]:
            m_lim = mv[i] if self.load_case == 1 else ADK[i] * ratio[i]
            checks.append(check_item(f"{STRESS[i]}ADK on the Haigh boundary", min(WK[i] - psi[i] * m_lim, FK[i] - m_lim) - ADK[i],
                                     1e-9 * WK[i]))
        rows = [Row("fatigue", f"S_min <= S_D (DIN 743-1, load case {self.load_case})", self.S_min, S_D, "-"),
                Row("yield", "S_min <= S_F (DIN 743-1, static)", self.S_min, S_F, "-")]
        if self.K_V != 1:
            warns.append("K_V is taken as given: it must belong to the surface treatment and the notch (DIN 743-2 table)")
        if self.sigma_bW is None or self.tau_tW is None:
            warns.append("fatigue strengths estimated from R_m (0.5, 0.4, 0.3 R_m, steel after DIN 743-3)")
        if n in TESTED:
            warns.append("key seat / interference fit: the notch factors are test values of DIN 743-2 for d_BK = 40 mm")
        return {"results": res, "units": units, "warnings": warns, "checks": rows, "self_check": checks,
                "method": ["sigma = F / A, M_b / W_b, T / W_t (W_b = pi d^3 / 32 (1 - (d_i/d)^4), W_t = 2 W_b); transverse hole: "
                           "net section A - d_0 (d - d_i), W_b and W_t less d_0 (d^3 - d_i^3) / (6 d)",
                           "beta = alpha / n, n = 1 + sqrt(G' mm) 10^-(0.33 + sigma_S(d) / 712 MPa) (DIN 743-2); key seat "
                           "and interference fit beta(d_BK = 40) converted with K3(d_BK) / K3(d)",
                           "K = (beta / K2(d) + 1 / K_F - 1) / K_V, K_F,sigma = 1 - 0.22 lg Rz (lg(sigma_B(d) / 20) - 1), "
                           "K_F,tau = 0.575 K_F,sigma + 0.425",
                           "sigma_WK = K1 sigma_W(d_B) / K, psi = sigma_WK / (2 K1 sigma_B - sigma_WK), sigma_FK = K1 K2F "
                           "gamma_F sigma_S (tau: / sqrt 3)",
                           "load case 1 (sigma_mv constant): sigma_ADK = min(sigma_WK - psi sigma_mv, sigma_FK - sigma_mv); "
                           "load case 2 (sigma_mv / sigma_a constant): min(sigma_WK / (1 + psi sigma_mv / sigma_a), "
                           "sigma_FK / (1 + sigma_mv / sigma_a))",
                           "S_D = 1 / sqrt((sigma_zda / sigma_zdADK + sigma_ba / sigma_bADK)^2 + (tau_ta / tau_tADK)^2), "
                           "S_F the same with the maximum stresses and sigma_FK"],
                "validity": {"theory": "DIN 743 (2012), infinite life (no Zeitfestigkeit), nominal stresses of a round "
                                       "shaft, one notch per section, steel; d_eff = d unless given",
                             "simplifications": "shoulder alpha and G' reproduce DIN 743 Beiblatt 1 and Decker / ZN743; the "
                                                "groove formulas are not verified against a published example; the hole "
                                                "in the direction of the bending load; other notches need alpha; K1 only for quenched and tempered and "
                                                "structural steels; no shoulder with an undercut"}}

    def _req(self, name):
        self._need(name)
        return getattr(self, name)
