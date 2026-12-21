"""Margins of safety of a bolted joint in the form of ECSS-E-HB-32-23 (threaded fasteners handbook) from the FE bolt
forces of a static analysis (the force split of `bolt_assessment`: F_SA = the bolt force increment, F_PA = F_A - F_SA
the unloading of the clamped parts, F_Q the transverse force through the joint plane).

Preload: the FE preload F_V is the nominal preload; with the scatter Gamma of the tightening method
    F_V,max = (1 + Gamma) F_V,    F_V,min = (1 - Gamma) F_V - F_Z - dF_th
(F_Z the embedding loss, dF_th a thermal loss given by the user). Design factor of the loads Kd = KM KP KQ.
    separation:  MoS_sep = F_V,min / (FOS_sep Kd F_PA) - 1                       (F_PA > 0; else the joint is pressed more)
    yield:       MoS_y   = 1 / sqrt((sigma / Rp0.2)^2 + 3 (tau / Rp0.2)^2) - 1        with FOS = FOSY
    ultimate:    MoS_u   = 1 / sqrt((sigma / Rm)^2 + 3 (tau / Rm)^2) - 1              with FOS = FOSU
        sigma = (F_V,max + FOS Kd F_SA+) / A_s + FOS Kd |M_b| / W_s,  W_s = pi d_s^3 / 32, d_s = sqrt(4 A_s / pi)
        tau   = FOS Kd F_Q / A_s when the bolt carries the transverse force, 0 when friction does
    slip:        MoS_slip = mu q_F (F_V,min - Kd F_PA+) / (FOS_slip Kd F_Q) - 1   (mu > 0 and F_Q > 0)
The friction carries F_Q only when mu is given and MoS_slip >= 0; else the joint is a bearing one and F_Q goes through the
bolt (the thread in the shear plane; the von Mises form of tension with shear).
(x+ = max(x, 0); forces below 1e-6 F_V are round-off and count as zero). The preload is not multiplied by the factors
of safety (it is not an external load). A margin >= 0 passes.
"""
from __future__ import annotations

import dataclasses as dc
import math

SMALL = 1e-6                                # forces below SMALL x F_V are round-off (no external load)


class BoltMarginError(ValueError):
    pass


@dc.dataclass
class BoltFactors:
    scatter: float = 0.25                   # Gamma of the tightening method (torque control, typical)
    FOSY: float = 1.1
    FOSU: float = 1.25
    FOS_sep: float = 1.2                    # separation (gapping)
    FOS_slip: float = 1.1
    KM: float = 1.0
    KP: float = 1.0
    KQ: float = 1.0

    def check(self) -> None:
        if not 0.0 <= self.scatter < 1.0:
            raise BoltMarginError(f"scatter must be in 0 ... 1 (given {self.scatter})")
        for k in ("FOSY", "FOSU", "FOS_sep", "FOS_slip", "KM", "KP", "KQ"):
            if not getattr(self, k) >= 1.0:
                raise BoltMarginError(f"the factor {k} must be at least 1 (given {getattr(self, k)})")

    @property
    def load(self) -> float:
        return self.KM * self.KP * self.KQ


def preload_range(F_V: float, f: BoltFactors, F_Z: float = 0.0, dF_th: float = 0.0) -> tuple[float, float]:
    """(F_V,min, F_V,max) of the nominal preload F_V."""
    return (1.0 - f.scatter) * F_V - F_Z - dF_th, (1.0 + f.scatter) * F_V


def case_margins(F_V: float, F_SA: float, F_PA: float, F_Q: float, A_s: float, Rp: float, Rm: float, f: BoltFactors,
                 F_Z: float = 0.0, dF_th: float = 0.0, mu: float = 0.0, q_F: float = 1.0, M_b: float = 0.0) -> dict:
    """The margins of one bolt in one case; None = not applicable."""
    f.check()
    lo, hi = preload_range(F_V, f, F_Z, dF_th)
    if lo <= 0:
        raise BoltMarginError(f"the smallest preload F_V,min = {lo:.6g} N is not positive (scatter and losses exceed F_V)")
    k = f.load
    tiny = SMALL * F_V
    sa, pa = (x if x > tiny else 0.0 for x in (F_SA, F_PA))
    F_Q = F_Q if abs(F_Q) > tiny else 0.0
    d_s = math.sqrt(4 * A_s / math.pi)
    M_b = abs(M_b) if abs(M_b) > tiny * d_s else 0.0
    slip = mu * q_F * (lo - k * pa) / (f.FOS_slip * k * F_Q) - 1.0 if mu > 0 and F_Q > 0 else None
    bearing = F_Q > 0 and (slip is None or slip < 0)

    def strength(R: float, fos: float) -> float:
        sigma = (hi + fos * k * sa) / A_s + fos * k * M_b / (math.pi * d_s ** 3 / 32)
        return R / math.hypot(sigma, math.sqrt(3) * fos * k * F_Q / A_s if bearing else 0.0) - 1.0
    out = {"F_V_min_N": lo, "F_V_max_N": hi, "F_SA_N": F_SA, "F_PA_N": F_PA, "F_Q_N": F_Q, "M_b_Nmm": M_b,
           "F_Q_carried_by": None if F_Q == 0 else "bolt" if bearing else "friction",
           "F_bolt_yield_design_N": hi + f.FOSY * k * sa, "F_bolt_ultimate_design_N": hi + f.FOSU * k * sa,
           "MoS_separation": lo / (f.FOS_sep * k * pa) - 1.0 if pa > 0 else None,
           "MoS_yield": strength(Rp, f.FOSY), "MoS_ultimate": strength(Rm, f.FOSU), "MoS_slip": slip}
    ms = [v for kk, v in out.items() if kk.startswith("MoS_") and v is not None]
    out["MoS_min"] = min(ms)
    out["governing"] = min((kk for kk, v in out.items() if kk.startswith("MoS_") and kk != "MoS_min" and v is not None),
                           key=lambda kk: out[kk])
    return out
