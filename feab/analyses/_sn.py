"""S-N curves of the fatigue analysis and the spectral (frequency-domain) damage of a Gaussian stress process.

S-N in stress AMPLITUDES s (Basquin 1910 with a knee): N(s) = N_D (S_D / s)^k for s >= S_D, N_D (S_D / s)^k2 below;
k2 = 0 = fatigue limit (no damage below S_D). A material gives the curve with its fields fatigue_SD, fatigue_ND,
fatigue_k, fatigue_k2; fatigue_SD = 0 = an ESTIMATE from Rm, for steels only (Budynas and Nisbett, Shigley's Mechanical
Engineering Design: S_e' = 0.5 Rm for Rm <= 1400 MPa, else 700 MPa, at 10^6 cycles; f Rm with f = 0.9 at 10^3
cycles; a straight line in log-log between them; an endurance limit below). The Marin factor (product
k_a k_b k_c k_d k_e ...) multiplies S_D; for the estimate the point f Rm at 10^3 stays and the slope follows (the
same book: a = (f S_ut)^2 / S_e, b = -log10(f S_ut / S_e) / 3 with the corrected S_e).

Spectral damage (one-sided stress PSD G(f) in Hz, moments m_p = integral f^p G df, p = 0 1 2 4):
    nu_0 = sqrt(m2 / m0) (upward zero crossings), nu_p = sqrt(m4 / m2) (peaks), gamma = m2 / sqrt(m0 m4) (irregularity).
    narrow band (Bendat 1964): amplitudes Rayleigh(sigma = sqrt(m0)) at the rate nu_0; without a knee
        E[D] = nu_0 T / C (sqrt(2) sigma)^k Gamma(1 + k / 2),  C = N_D S_D^k.
    Dirlik (1985): amplitudes s, Z = s / sqrt(m0), at the rate nu_p, density
        p(Z) = D1 / Q e^(-Z / Q) + D2 Z / R^2 e^(-Z^2 / (2 R^2)) + D3 Z e^(-Z^2 / 2)
        x_m = m1 / m0 sqrt(m2 / m4), D1 = 2 (x_m - gamma^2) / (1 + gamma^2), R = (gamma - x_m - D1^2) / (1 - gamma - D1 + D1^2),
        D2 = (1 - gamma - D1 + D1^2) / (1 - R), D3 = 1 - D1 - D2, Q = 1.25 (gamma - D3 - D2 R) / D1.
    (Dirlik wrote the density for RANGES S = 2 s with Z = S / (2 sqrt(m0)): the same Z.)
    The integrals of s^k p(s) over the two branches of the S-N are exact (regularised incomplete gamma functions).
"""
from __future__ import annotations

import dataclasses as dc
import math

import numpy as np

STEEL_E = 150000.0           # MPa: a material with E at or above this is taken as a steel for the estimate from Rm


class SNError(ValueError):
    pass


@dc.dataclass
class SNCurve:
    SD: float
    ND: float
    k: float
    k2: float
    source: str

    def N(self, s: float) -> float:
        if s <= 0:
            return math.inf
        if s >= self.SD:
            return self.ND * (self.SD / s) ** self.k
        return math.inf if self.k2 <= 0 else self.ND * (self.SD / s) ** self.k2

    def as_dict(self) -> dict:
        return dc.asdict(self)


def sn_of(material: dict, marin: float = 1.0) -> SNCurve:
    """The S-N curve of a material (dict of `Material` fields) with the Marin factor applied to S_D."""
    name = material.get("name", "?")
    if not 0 < marin <= 1.5:
        raise SNError(f"the Marin factor must be in (0, 1.5], got {marin}")
    SD, ND, k, k2 = (float(material.get(f, 0.0) or 0.0) for f in ("fatigue_SD", "fatigue_ND", "fatigue_k", "fatigue_k2"))
    note = "" if marin == 1.0 else f"; Marin factor {marin:g} on S_D"
    if SD > 0:
        if not (ND > 0 and k > 0) or k2 < 0:
            raise SNError(f"material {name!r}: an S-N curve needs fatigue_ND > 0, fatigue_k > 0 and fatigue_k2 >= 0")
        return SNCurve(SD * marin, ND, k, k2, "given by the material" + note)
    Rm, E = float(material.get("Rm", 0.0) or 0.0), float(material.get("E", 0.0) or 0.0)
    if Rm <= 0:
        raise SNError(f"material {name!r}: no S-N curve (fatigue_SD) and no Rm for an estimate")
    if E < STEEL_E:
        raise SNError(f"material {name!r}: the estimate from Rm is for steels only (E >= {STEEL_E:g} MPa); give the S-N "
                      "curve (fatigue_SD, fatigue_ND, fatigue_k, fatigue_k2)")
    se = (0.5 * Rm if Rm <= 1400.0 else 700.0) * marin
    f = 0.9
    if f * Rm <= se:
        raise SNError(f"material {name!r}: the corrected endurance limit {se:g} MPa is not below 0.9 Rm")
    k = 3.0 / math.log10(f * Rm / se)
    return SNCurve(se, 1e6, k, 0.0, "ESTIMATE from Rm (steel, Shigley): S_e' = 0.5 Rm (max 700 MPa) at 1e6 cycles, "
                                     "0.9 Rm at 1e3 cycles, endurance limit below" + note)


# ------------------------------------------------------------------------------------------- spectral damage

def process_parameters(m: np.ndarray) -> dict:
    """m (n, 4) = m0 m1 m2 m4 -> nu0, nup [1/s], gamma, xm (arrays); a zero process has rates 0."""
    m = np.asarray(m, float)
    m0, m1, m2, m4 = m[:, 0], m[:, 1], m[:, 2], m[:, 3]
    ok = (m0 > 0) & (m2 > 0) & (m4 > 0)
    s0, s2, s4 = np.where(ok, m0, 1.0), np.where(ok, m2, 1.0), np.where(ok, m4, 1.0)
    return {"ok": ok, "nu0": np.where(ok, np.sqrt(s2 / s0), 0.0), "nup": np.where(ok, np.sqrt(s4 / s2), 0.0),
            "gamma": np.where(ok, np.minimum(s2 / np.sqrt(s0 * s4), 1.0), 1.0),
            "xm": np.where(ok, m1 / s0 * np.sqrt(s2 / s4), 1.0)}


def dirlik_coefficients(m: np.ndarray) -> dict:
    """D1, D2, D3, Q, R of the Dirlik density (arrays); a narrow-band limit (gamma -> 1) gives D3 = 1 (Rayleigh)."""
    p = process_parameters(m)
    g, xm = p["gamma"], p["xm"]
    D1 = 2.0 * (xm - g * g) / (1.0 + g * g)
    den = 1.0 - g - D1 + D1 * D1
    with np.errstate(divide="ignore", invalid="ignore"):
        R = np.where(np.abs(den) > 1e-14, (g - xm - D1 * D1) / den, 0.0)
        D2 = np.where(np.abs(1.0 - R) > 1e-14, den / (1.0 - R), 0.0)
        D3 = 1.0 - D1 - D2
        Q = np.where(D1 > 1e-12, 1.25 * (g - D3 - D2 * R) / D1, 1.0)
    narrow = (D1 <= 1e-12) | (g >= 1.0 - 1e-9) | ~p["ok"]
    return {"D1": np.where(narrow, 0.0, D1), "D2": np.where(narrow, 0.0, D2), "D3": np.where(narrow, 1.0, D3),
            "Q": np.abs(Q), "R": np.abs(R)}


def _rayleigh_terms(sigma, k, k2) -> dict:
    """What E[1 / N(s)] for Rayleigh amplitudes (parameter sigma) takes from sigma and the S-N exponents alone."""
    from scipy.special import gammaln
    sigma = np.asarray(sigma, float)
    ok = sigma > 0
    s = np.where(ok, sigma, 1.0)
    k2s = np.where(k2 > 0, k2, 1.0)
    return {"ok": ok, "twos2": 2.0 * s * s, "rs": math.sqrt(2.0) * s, "k": k, "a": 1.0 + k / 2.0, "ga": gammaln(1.0 + k / 2.0),
            "low": k2 > 0, "k2s": k2s, "a2": 1.0 + k2s / 2.0, "ga2": gammaln(1.0 + k2s / 2.0)}


def _rayleigh(t: dict, SD, ND):
    """E[1 / N(s)] for Rayleigh amplitudes: the terms `_rayleigh_terms`, the S-N amplitude SD and the cycles ND."""
    from scipy.special import gammainc, gammaincc
    x = SD ** 2 / t["twos2"]
    lr = np.log(t["rs"] / SD)
    with np.errstate(over="ignore", invalid="ignore"):
        hi = np.exp(t["k"] * lr + t["ga"]) * gammaincc(t["a"], x)
        lo = np.where(t["low"], np.exp(t["k2s"] * lr + t["ga2"]) * gammainc(t["a2"], x), 0.0)
    return np.where(t["ok"], np.nan_to_num(hi, nan=0.0) + np.nan_to_num(lo, nan=0.0), 0.0) / ND


def _exponential_terms(mu, k, k2) -> dict:
    """The same for exponential amplitudes with the mean mu."""
    from scipy.special import gammaln
    mu = np.asarray(mu, float)
    ok = mu > 0
    u = np.where(ok, mu, 1.0)
    k2s = np.where(k2 > 0, k2, 1.0)
    return {"ok": ok, "u": u, "k": k, "a": 1.0 + k, "ga": gammaln(1.0 + k), "low": k2 > 0, "k2s": k2s, "a2": 1.0 + k2s,
            "ga2": gammaln(1.0 + k2s)}


def _exponential(t: dict, SD, ND):
    """E[1 / N(s)] for exponential amplitudes (`_exponential_terms`)."""
    from scipy.special import gammainc, gammaincc
    x = SD / t["u"]
    lr = np.log(t["u"] / SD)
    with np.errstate(over="ignore", invalid="ignore"):
        hi = np.exp(t["k"] * lr + t["ga"]) * gammaincc(t["a"], x)
        lo = np.where(t["low"], np.exp(t["k2s"] * lr + t["ga2"]) * gammainc(t["a2"], x), 0.0)
    return np.where(t["ok"], np.nan_to_num(hi, nan=0.0) + np.nan_to_num(lo, nan=0.0), 0.0) / ND


class _Damage:
    """Damage per second of the stress processes m (n, 4) with the S-N data (n,) or scalars as a function of the stress
    multiple lam: `self(lam)`. Everything that does not depend on lam (the process parameters, the Dirlik coefficients,
    the gamma functions of the S-N exponents) is made once, so a search for lam only evaluates what changes with it."""

    def __init__(self, m: np.ndarray, SD, ND, k, k2, method: str):
        m = np.asarray(m, float)
        n = m.shape[0]
        self.SD, self.ND, k, k2 = (np.broadcast_to(np.asarray(v, float), (n,)) for v in (SD, ND, k, k2))
        self.k = k
        p = process_parameters(m)
        s0 = np.sqrt(np.maximum(m[:, 0], 0.0))
        self.ok, self.method = p["ok"], method
        if method == "narrow_band":
            self.rate, self.t = p["nu0"], {"r": _rayleigh_terms(s0, k, k2)}
        elif method == "dirlik":
            c = dirlik_coefficients(m)
            self.rate, self.c = p["nup"], {name: c[name] for name in ("D1", "D2", "D3")}
            self.t = {"e": _exponential_terms(c["Q"] * s0, k, k2), "r2": _rayleigh_terms(c["R"] * s0, k, k2),
                      "r": _rayleigh_terms(s0, k, k2)}
        else:
            raise SNError(f"unknown spectral method {method!r} (dirlik, narrow_band)")

    def take(self, idx: np.ndarray) -> "_Damage":
        """The same for the processes idx only."""
        def pick(x):
            return {key: pick(v) for key, v in x.items()} if isinstance(x, dict) else x[idx]
        out = object.__new__(_Damage)
        for key, v in vars(self).items():
            setattr(out, key, pick(v) if isinstance(v, (dict, np.ndarray)) else v)
        return out

    def __call__(self, lam) -> np.ndarray:
        SDe = self.SD / lam                              # stress x lam  ==  S_D / lam
        if self.method == "narrow_band":
            d = self.rate * _rayleigh(self.t["r"], SDe, self.ND)
        else:
            c, t = self.c, self.t
            d = self.rate * (c["D1"] * _exponential(t["e"], SDe, self.ND) + c["D2"] * _rayleigh(t["r2"], SDe, self.ND)
                             + c["D3"] * _rayleigh(t["r"], SDe, self.ND))
        return np.where(self.ok, d, 0.0)


def damage_rate(m: np.ndarray, SD, ND, k, k2, method: str = "dirlik", lam=1.0) -> np.ndarray:
    """Damage per second (n,) of the processes m (n, 4) with every stress multiplied by lam; S-N data (n,) or scalars."""
    m = np.asarray(m, float)
    return _Damage(m, SD, ND, k, k2, method)(np.broadcast_to(np.asarray(lam, float), (m.shape[0],)))


LAM_MIN, LAM_MAX = 1e-6, 1e6                  # the range of the safety factor
SAFETY_FTOL = 1e-13                           # the damage is found to this relative accuracy (the multiple lam to the same or better)


def spectral_safety(m: np.ndarray, T: float, SD, ND, k, k2, method: str) -> np.ndarray:
    """Multiple lam of the stress at which the damage over T is 1 (inf when even LAM_MAX does not reach it). The damage
    is increasing in lam and close to a power law, so F(x) = log D(exp x) (x = log lam) is nearly a straight line: a
    secant search from the power-law first guess, kept inside a bracket (a bisection step whenever the secant leaves it
    or the log damage did not halve), a handful of evaluations per process instead of 80 bisections."""
    n = len(m)
    out = np.full(n, np.inf)
    dmg = _Damage(m, SD, ND, k, k2, method)
    top = math.log(LAM_MAX)
    d_top = T * dmg(np.exp(np.full(n, top)))
    act = np.flatnonzero(d_top >= 1.0)
    if not len(act):
        return out
    dmg = dmg.take(act)

    def F(x):                                         # log damage (a flat floor where it underflows to 0)
        return np.log(np.maximum(T * dmg(np.exp(x)), 1e-300))

    pos = np.arange(len(act))                         # the processes still searched (their place in `act`)
    a, b = np.full(len(act), math.log(LAM_MIN)), np.full(len(act), top)
    x0, F0 = b.copy(), np.log(np.maximum(d_top[act], 1e-300))
    x1 = np.clip(x0 - F0 / np.maximum(dmg.k, 0.1), a, b)             # D ~ lam^k
    sec = np.ones(len(act), bool)                     # the last step was a secant (not a bisection) step
    res = np.empty(len(act))
    for it in range(400):
        F1 = F(x1)
        up = F1 >= 0.0
        b, a = np.where(up, x1, b), np.where(up, a, x1)
        near = np.abs(F1) <= SAFETY_FTOL
        narrow = b - a <= 4e-16 * np.maximum(1.0, np.abs(b))
        done = near | narrow
        if done.any():
            res[pos[done]] = np.where(near, x1, 0.5 * (a + b))[done]
            keep = ~done
            if not keep.any():
                break
            pos, a, b, x0, F0, x1, F1, sec = (v[keep] for v in (pos, a, b, x0, F0, x1, F1, sec))
            dmg = dmg.take(np.flatnonzero(keep))
        with np.errstate(divide="ignore", invalid="ignore"):
            x2 = x1 - F1 * (x1 - x0) / (F1 - F0)
        bad = ~np.isfinite(x2) | (x2 <= a) | (x2 >= b) | (sec & (np.abs(F1) >= 0.5 * np.abs(F0)))   # outside or no progress
        x0, F0, x1, sec = x1, F1, np.where(bad, 0.5 * (a + b), x2), ~bad
    else:
        res[pos] = 0.5 * (a + b)
    out[act] = np.exp(res)
    return out


def tail_share(m: np.ndarray, k: float, level: float = 3.0) -> np.ndarray:
    """Narrow-band share of the damage (no knee) made by amplitudes above level sigma: Q(1 + k / 2, level^2 / 2)."""
    from scipy.special import gammaincc
    return np.where(np.asarray(m, float)[:, 0] > 0, gammaincc(1.0 + k / 2.0, level * level / 2.0), 0.0)
