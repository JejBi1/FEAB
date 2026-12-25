"""Bending critical speed of a shaft. Units mm, N, t, s, MPa; speeds in 1/min.

Uniform shaft: omega = lambda^2 / L^2 sqrt(E I / (rho A)) (Euler-Bernoulli, lambda = pi simply supported, 4.7300 clamped,
1.8751 overhung). Shaft with discs: a Hermite beam model (cubic elements, consistent mass, bearings as springs) gives the
reference value; Dunkerley 1 / omega^2 = 1 / omega_shaft^2 + sum m_i a_ii (a_ii = flexibility at disc i) is a lower bound,
Rayleigh omega^2 = (y^T f) / (y^T M y) with the static deflection y under the weights f an upper bound.
Gyroscopic moments and the rotary inertia of the discs are not included.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from feab.analytic.checks import NeedsFields, Row, check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield

LAMBDA1 = {"simply_supported": math.pi, "clamped": 4.730040745, "overhung": 1.875104069}
NEL = 48                                                 # beam elements of the shaft (plus the nodes at the discs)
G_ACC = 9810.0                                           # mm/s^2


@dataclass
class Disc:
    m: float = sfield(unit="t", min=0.0, help="mass of the disc")
    x: float = sfield(unit="mm", min=0.0, help="position from the left bearing (overhung: from the clamped end)")


def beam_model(L: float, EI: float, mu: float, support: str, span: float, k_b: float | None, discs: list[Disc]):
    """Stiffness K, shaft mass Ms, disc mass Md, weight vector f (g = 1) on the free dofs, the disc dofs and the mask of
    the deflection dofs."""
    x = np.unique(np.r_[np.linspace(0.0, L, NEL + 1), [q.x for q in discs], span])
    le = np.diff(x)[:, None, None]
    l = le[:, 0, 0]
    t = np.array([[12, 6, -12, 6], [6, 4, -6, 2], [-12, -6, 12, -6], [6, 2, -6, 4]], float)
    p = np.array([0, 1, 0, 1])                                       # powers of l of the element matrices
    ke = EI / le ** 3 * t * le ** (p[:, None] + p[None, :])
    tm = np.array([[156, 22, 54, -13], [22, 4, 13, -3], [54, 13, 156, -22], [-13, -3, -22, 4]], float)
    me = mu * le / 420 * tm * le ** (p[:, None] + p[None, :])
    nd = 2 * len(x)
    idx = 2 * np.arange(len(l))[:, None] + np.arange(4)
    K, Ms, Md = np.zeros((nd, nd)), np.zeros((nd, nd)), np.zeros((nd, nd))
    np.add.at(K, (idx[:, :, None], idx[:, None, :]), ke)
    np.add.at(Ms, (idx[:, :, None], idx[:, None, :]), me)
    f = np.zeros(nd)
    np.add.at(f, idx, mu * l[:, None] / 12 * np.array([6, 1, 6, -1]) * l[:, None] ** p)
    dd = 2 * np.searchsorted(x, [q.x for q in discs])
    np.add.at(Md, (dd, dd), [q.m for q in discs])
    np.add.at(f, dd, [q.m for q in discs])
    nodes = [0] if support == "overhung" else [0, int(np.searchsorted(x, span))]
    fixed = [2 * i + j for i in nodes for j in ((0, 1) if support != "simply_supported" else (0,))]
    if k_b is not None:                                              # elastic bearings: springs on the deflection
        for i in nodes:
            K[2 * i, 2 * i] += k_b
        fixed = []
    if np.isin(dd, fixed).any():
        raise SchemaError("discs: a disc on a rigid bearing does not move (remove it)")
    free = np.setdiff1d(np.arange(nd), fixed)
    sub = np.ix_(free, free)
    return K[sub], Ms[sub], Md[sub], f[free], np.searchsorted(free, dd), free % 2 == 0


def lowest(M, K, n=1):
    """The n lowest omega of K - omega^2 M (M may be singular: eigenvalues 1 / omega^2 of M v = lambda K v)."""
    k = M.shape[0]
    from scipy.linalg import eigh                  # imported on use: the calculators open faster
    lam = eigh(M, K, eigvals_only=True, subset_by_index=[max(k - n, 0), k - 1])[::-1]
    return [1 / math.sqrt(v) if v > 0 else math.inf for v in lam]


def speeds(omega: float) -> tuple[float, float]:
    return omega / (2 * math.pi), omega * 30 / math.pi


@calculator("critical_speed", "Critical speed of a shaft (Dunkerley, Rayleigh)")
class CriticalSpeedCalc(NeedsFields):
    """Bending critical speed of a shaft: a uniform shaft between bearings (simply supported, clamped or overhung, exact
    Euler-Bernoulli first frequency), a shaft with discs (Dunkerley lower bound, Rayleigh upper bound from the static
    deflection under the disc weights, and a beam model as the reference) with optional elastic bearings, or a given
    spring and mass; the ratio of the operating speed to the critical speed against a resonance margin."""
    model: str = sfield("uniform", choices=("uniform", "discs", "spring_mass"), help="calculation model")
    support: str = sfield("simply_supported", choices=tuple(LAMBDA1), help="bearing arrangement")
    L: float | None = sfield(None, unit="mm", min=0.0, help="bearing span (overhung: free length)")
    overhang: float = sfield(0.0, unit="mm", min=0.0, help="simply supported: shaft length beyond the right bearing")
    d: float | None = sfield(None, unit="mm", min=0.0, help="shaft diameter")
    d_i: float = sfield(0.0, unit="mm", min=0.0, help="bore of a hollow shaft")
    I: float | None = sfield(None, unit="mm^4", min=0.0, help="second moment of area (None = from d, d_i)")
    E: float = sfield(210000.0, unit="MPa", min=0.0)
    density: float = sfield(7.85e-9, unit="t/mm^3", min=0.0)
    shaft_mass: bool = sfield(True, help="discs: include the mass of the shaft")
    discs: list[Disc] = sfield(default_factory=list, help="discs: masses and positions")
    k_bearing: float | None = sfield(None, unit="N/mm", min=0.0, help="radial stiffness of each bearing (None = rigid; simply supported only); "
                                                                      "spring_mass: one spring in series with k (two equal bearings: their sum)")
    k: float | None = sfield(None, unit="N/mm", min=0.0, help="spring_mass: stiffness of the shaft at the mass")
    m: float | None = sfield(None, unit="t", min=0.0, help="spring_mass: mass")
    n: float | None = sfield(None, unit="1/min", min=0.0, help="operating speed")
    margin: float = sfield(0.3, min=0.0, max=1.0, help="required distance |n / n_cr - 1| from resonance")
    _VARIANT = "model"

    def run(self) -> dict:
        res, warns, checks, method = {}, [], [], []
        if self.model == "spring_mass":
            self._need("k", "m")
            k = self.k if self.k_bearing is None else 1 / (1 / self.k + 1 / self.k_bearing)
            w = math.sqrt(k / self.m)
            res.update({"k_eff": k})
            gov = w
            method.append("omega = sqrt(k / m), bearing in series: 1 / k_eff = 1 / k + 1 / k_bearing")
        else:
            gov = self._shaft(res, warns, checks, method)
            method.append("resonance: against every critical speed of the beam model, not only the first")
        res["f_cr"], res["n_cr"] = speeds(gov)
        rows = []
        if self.n is not None:
            q = self.n / res["n_cr"]
            res["speed_ratio"] = q
            order, near = min(enumerate((self.n / speeds(w)[1] for w in getattr(self, "_modes", [gov])), 1),
                              key=lambda p: abs(p[1] - 1))
            rows.append(Row("resonance", f"margin <= |n / n_cr - 1| (keep n / n_cr below {1 - self.margin:.2g} or above "
                                         f"{1 + self.margin:.2g}, for every critical speed)", self.margin, abs(near - 1), "-",
                            note=f"nearest: critical speed {order}" if order > 1 else ""))
            if abs(near - 1) < self.margin:
                warns.append(f"n / n_cr{order if order > 1 else ''} = {near:.3g}: the operating speed is near the critical speed"
                             + (f" of the mode {order}" if order > 1 else ""))
            if q > 1 + self.margin:
                warns.append("supercritical operation: the shaft passes the critical speed when starting and stopping")
        units = {k: ("Hz" if k.startswith("f_") else "1/min" if k.startswith("n_") else "-") for k in res}
        units.update({"k_eff": "N/mm", "EI": "N mm^2", "mass_per_length": "t/mm", "static_deflection_max": "mm"})
        return {"results": res, "units": units, "method": method, "warnings": warns, "checks": rows, "self_check": checks,
                "validity": {"theory": "Euler-Bernoulli bending, linear, no gyroscopic effect, no rotary inertia of the "
                                       "discs, no shear deformation, no damping; bearings rigid or radial springs"}}

    def _shaft(self, res, warns, checks, method) -> float:
        self._need("L")
        if self.I is None:
            self._need("d")
        if self.model == "uniform" and self.discs:
            raise SchemaError("uniform: no discs (use model discs)")
        if self.model == "discs" and not self.discs:
            raise SchemaError("discs: give at least one disc")
        if self.support != "simply_supported" and (self.k_bearing is not None or self.overhang):
            raise SchemaError(f"{self.support}: k_bearing and overhang only with simply_supported")
        L = self.L + self.overhang
        if any(q.x > L for q in self.discs):
            raise SchemaError(f"discs: a position beyond the shaft end {L:g} mm")
        A = math.pi / 4 * (self.d ** 2 - self.d_i ** 2) if self.d else 0.0
        if self.d is not None and not self.d_i < self.d:
            raise SchemaError("need d_i < d")
        I = self.I if self.I is not None else math.pi / 64 * (self.d ** 4 - self.d_i ** 4)
        mu = self.density * A if (self.shaft_mass or self.model == "uniform") else 0.0
        if self.model == "uniform" and mu == 0:
            raise SchemaError("uniform: give d (the mass of the shaft) and density > 0")
        EI = self.E * I
        res.update({"EI": EI, "mass_per_length": mu})
        K, Ms, Md, f, dd, wm = beam_model(L, EI, mu, self.support, self.L, self.k_bearing, self.discs)
        w_fe = [w for w in lowest(Ms + Md, K, len(K)) if math.isfinite(w)]
        top = 0.0 if self.n is None else 2 * self.n * math.pi / 30              # the modes that the speed can meet
        self._modes = [w for i, w in enumerate(w_fe) if i == 0 or w <= top]
        res["f_cr_beam_model"], res["n_cr_beam_model"] = speeds(w_fe[0])
        if len(w_fe) > 1 and (mu or len(self.discs) > 1):                                # a massless shaft with one disc has one mode
            res["f_cr2"], res["n_cr2"] = speeds(w_fe[1])
        from scipy.linalg import solve
        y = solve(K, f, assume_a="pos")
        w_r = math.sqrt(y @ f / (y @ (Ms + Md) @ y))
        res["f_cr_rayleigh"], res["n_cr_rayleigh"] = speeds(w_r)
        res["static_deflection_max"] = float(np.abs(y[wm]).max() * G_ACC)
        method.append(f"beam model: {len(K) // 2 + 1} Hermite elements, consistent mass, eigenvalue of K - omega^2 M")
        method.append("Rayleigh: omega^2 = y^T f / (y^T M y), y = K^-1 f (static deflection under the weights)")
        if mu and self.overhang == 0 and self.k_bearing is None:
            w0 = LAMBDA1[self.support] ** 2 / self.L ** 2 * math.sqrt(EI / mu)
            res["f_cr_shaft"], res["n_cr_shaft"] = speeds(w0)
            method.append(f"shaft alone: omega = lambda^2 / L^2 sqrt(E I / (rho A)), lambda = {LAMBDA1[self.support]:.6g}")
            checks.append(check_item("shaft alone: beam model / Euler-Bernoulli - 1", lowest(Ms, K)[0] / w0 - 1, 1e-6))
        if self.discs:
            ws = lowest(Ms, K)[0] if mu else math.inf
            a = solve(K, np.eye(len(K))[:, dd], assume_a="pos")[dd, np.arange(len(dd))]
            w_d = 1 / math.sqrt(1 / ws ** 2 + float(np.dot([q.m for q in self.discs], a)))
            res["f_cr_dunkerley"], res["n_cr_dunkerley"] = speeds(w_d)
            method.append("Dunkerley: 1 / omega^2 = 1 / omega_shaft^2 + sum m_i a_ii (lower bound)")
            checks.append(check_item("Dunkerley <= beam model: n_D / n_beam - 1", w_d / w_fe[0] - 1, 1e-9, signed=True))
        checks.append(check_item("beam model <= Rayleigh: n_beam / n_R - 1", w_fe[0] / w_r - 1, 1e-9, signed=True))
        if self.support == "simply_supported" and (y[wm] < 0).any() and (y[wm] > 0).any():
            warns.append("the static deflection changes sign (overhang): the Rayleigh value is a poor upper bound")
        return w_fe[0]
