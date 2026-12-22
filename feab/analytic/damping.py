"""Damping conversions and Rayleigh coefficients (calculator damping). Units Hz, 1/s, s.

Damping: zeta = eta / 2 = 1 / (2 Q), the half-power bandwidth zeta = (f2 - f1) / (2 f_n) (small damping), logarithmic
decrement delta = 2 pi zeta / sqrt(1 - zeta^2); Rayleigh zeta(w) = alpha / (2 w) + beta w / 2 through two points.
"""
from __future__ import annotations

import math

from feab.analytic.checks import check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield


@calculator("damping", "Damping (ratio, loss factor, Q, bandwidth, Rayleigh)")
class DampingCalc:
    """Conversions of a damping value given as one of zeta, eta, Q, the half-power bandwidth or the logarithmic
    decrement, and the Rayleigh coefficients alpha, beta of two (frequency, zeta) points."""
    zeta: float | None = sfield(None, min=0.0, help="damping ratio")
    eta: float | None = sfield(None, min=0.0, help="loss factor")
    Q: float | None = sfield(None, min=0.0, help="amplification at resonance")
    f_n: float | None = sfield(None, unit="Hz", min=0.0, help="bandwidth: natural frequency")
    f1: float | None = sfield(None, unit="Hz", min=0.0, help="bandwidth: lower half-power frequency / Rayleigh: f1")
    f2: float | None = sfield(None, unit="Hz", min=0.0, help="bandwidth: upper half-power frequency / Rayleigh: f2")
    log_decrement: float | None = sfield(None, min=0.0, help="logarithmic decrement")
    zeta1: float | None = sfield(None, min=0.0, help="Rayleigh: damping ratio at f1")
    zeta2: float | None = sfield(None, min=0.0, help="Rayleigh: damping ratio at f2")

    def run(self) -> dict:
        out, method, checks = {}, [], []
        if self.zeta1 is not None or self.zeta2 is not None:
            if None in (self.f1, self.f2, self.zeta1, self.zeta2) or self.f1 == self.f2:
                raise SchemaError("Rayleigh: give f1 != f2 and zeta1, zeta2")
            w1, w2 = 2 * math.pi * self.f1, 2 * math.pi * self.f2
            beta = 2 * (self.zeta2 * w2 - self.zeta1 * w1) / (w2 * w2 - w1 * w1)
            alpha = 2 * self.zeta1 * w1 - beta * w1 * w1
            out.update({"rayleigh_alpha": alpha, "rayleigh_beta": beta})
            method.append("zeta(w) = alpha / (2 w) + beta w / 2 through (f1, zeta1), (f2, zeta2)")
            for w, z in ((w1, self.zeta1), (w2, self.zeta2)):
                checks.append(check_item("alpha / (2 w) + beta w / 2 - zeta", alpha / (2 * w) + beta * w / 2 - z, 1e-12))
            return {"results": out, "units": {"rayleigh_alpha": "1/s", "rayleigh_beta": "s"}, "method": method,
                    "validity": {"theory": "Rayleigh damping C = alpha M + beta K"}, "self_check": checks}
        given = {k: v for k, v in (("zeta", self.zeta), ("eta", self.eta), ("Q", self.Q), ("log_decrement", self.log_decrement))
                 if v is not None}
        if self.f_n is not None and self.f1 is not None and self.f2 is not None:
            given["bandwidth"] = (self.f2 - self.f1) / (2 * self.f_n)
        if len(given) != 1:
            raise SchemaError("give exactly one of zeta, eta, Q, log_decrement or the bandwidth (f_n, f1, f2)")
        key, v = next(iter(given.items()))
        z = {"zeta": v, "eta": v / 2, "Q": 1 / (2 * v) if v else math.inf, "bandwidth": v,
             "log_decrement": v / math.sqrt(4 * math.pi ** 2 + v * v)}[key]
        if not 0 <= z < 1:
            raise SchemaError(f"the damping ratio {z:g} is not below 1 (an oscillation needs zeta < 1)")
        out = {"zeta": z, "eta": 2 * z, "Q": 1 / (2 * z) if z else math.inf,
               "log_decrement": 2 * math.pi * z / math.sqrt(1 - z * z), "percent_critical": 100 * z}
        checks.append(check_item("log decrement back to zeta", out["log_decrement"] / math.sqrt(4 * math.pi ** 2 + out["log_decrement"] ** 2) - z, 1e-12))
        return {"results": out, "units": {"zeta": "-", "eta": "-", "Q": "-", "log_decrement": "-", "percent_critical": "%"},
                "method": ["zeta = eta / 2 = 1 / (2 Q) = (f2 - f1) / (2 f_n), delta = 2 pi zeta / sqrt(1 - zeta^2)"],
                "validity": {"theory": "viscous single-mode damping; eta = 2 zeta and the bandwidth hold at resonance for "
                                       "small damping"}, "self_check": checks}
