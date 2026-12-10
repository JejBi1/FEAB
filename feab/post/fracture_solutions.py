"""Stress intensity factors and reference stresses of the crack geometries of `crack_assessment`, pure numpy: one registry
`SOLUTIONS[(geometry, crack)]` of K solution, reference stress, validity limits, limit size and source.

A solution gives Y(flaw, a, c): a 2 x 2 array, rows = the two crack-front points (A = deepest point / tip of a, C = surface
point / tip of c; the same row twice for a one-point solution; through-wall cracks in a cylinder: the tips on the `start` and
the `end` surface), columns = (membrane, bending): K = Y @ (sigma_m, sigma_b) in MPa sqrt(m), sqrt(pi a) included (a mm).
sigma_m, sigma_b = the linearized membrane and bending stress of the wall (bar: of the diameter) with the bending taken at the
cracked surface (the `start` of the path), tension positive. Lengths in mm, stresses in MPa. Sources and limits per geometry
in the table `SOLUTIONS` and in docs/methods/en/results.md (crack_assessment):
  plate  surface    Newman & Raju 1981 (NASA TM-85793 eq. 14-36), finite width, optional weld toe M_k (Bowness & Lee 2000)
         embedded   SSM 2018:18 tables K4-K5 (Le Delliou & Barthelet 2007), any depth d of the centre
         corner     Newman & Raju, NASA TM-85793 (1984) eq. 37-52
         through    K = sigma sqrt(pi c) sqrt(sec(pi c / W)) (Feddersen)
         edge       Tada (0.5 %), bending free (default) or restrained in the reference stress
  cylinder surface  SSM 2018:18 tables K7, K8, K10, K11 (axial), K15, K16, K18, K19 (circumferential), inside / outside;
                    t / Ri -> 0 = the flat plate tables K1, K2 (axial) / K15 Ri/t = inf (circumferential); optional weld toe
         through    SSM 2018:18 tables K13, K14 (axial, shell bulging included), K21, K22 (circumferential)
  bar    surface    Raju & Newman 1985 (NASA TM-87594) table 3, semi-elliptical crack in a rod, tension and bending
         circumferential  Benthem & Koiter via Tada 27.1 / 27.2 (BS 7910 / FITNET A.92, A.93)
  hole   through    Bowie, fit of Newman (NASA TN D-8244 eq. 14), one or two cracks, finite width eq. 11, 13
Reference stresses (sigma_ref = L_r Re): the plate ones of BS 7910 Annex P (surface, through; edge restrained), SSM 2018:18
appendix L for the rest (edge free to bend L4, embedded L7, cylinders L13, L19, L25, L28-L29, L40-L41, bar L49-L52), the bar
with a surface crack by the plastic net section (as SSM L5.1, solved on a grid)."""
from __future__ import annotations

import functools
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np

SQM = math.sqrt(math.pi / 1000.0)          # sqrt(pi a) with a in mm -> sqrt(m)
HALF_PI = (math.pi / 2, 0.0)               # parametric angles of the points A (deepest) and C (surface)


class FractureError(ValueError):
    pass


@dataclass(frozen=True)
class Flaw:
    """The cracked body. t = wall thickness (bar: diameter D), W = plate width (0 = wide), Ri = inner radius of a cylinder,
    location = 'inside' / 'outside' (the surface of the cylinder at `start`), orientation = 'axial' / 'circumferential',
    hole_radius and cracks = 1 / 2 (hole), d = depth of the centre of an embedded crack below `start` (0 = mid-wall),
    bending_restrained (edge crack), weld_L = attachment footprint L at a weld toe (toe to toe, mm; 0 = no weld)."""
    crack: str = "surface"
    t: float = 0.0
    W: float = 0.0
    geometry: str = "plate"
    Ri: float = 0.0
    location: str = "inside"
    orientation: str = "axial"
    hole_radius: float = 0.0
    cracks: int = 1
    d: float = 0.0
    bending_restrained: bool = False
    weld_L: float = 0.0

    @property
    def solution(self) -> Solution:
        try:
            return SOLUTIONS[(self.geometry, self.crack)]
        except KeyError:
            ok = ", ".join(f"{g}/{c}" for g, c in SOLUTIONS)
            raise FractureError(f"no solution for a {self.crack!r} crack in a {self.geometry!r} (one of {ok})") from None


@dataclass(frozen=True)
class Solution:
    Y: Callable                          # (flaw, a, c) -> (2, 2) array
    sref: Callable                       # (flaw, a, c, sm, sb) -> MPa
    check: Callable                      # (flaw, a, c) -> message of a broken validity limit or None
    limit: Callable                      # flaw -> the largest lead size (mm)
    lead: str = "a"                      # the size integrated in growth: 'a' or 'c'
    growth: str = "ac"                   # 'ac': a from A, c from C; 'a': c fixed; 'c': a fixed; 'similar': a / c kept
    points: tuple = ("deepest", "surface")
    source: str = ""
    weld: bool = False                   # a weld toe M_k may multiply it


def _need(cond, msg):
    return None if cond else msg


def _first(*msgs):
    return next((m for m in msgs if m), None)


# ---------------------------------------------------------------- tables
@functools.lru_cache(maxsize=1)
def _tables() -> dict:
    """The tables of data/fracture_tables.json on ascending axes in the interpolation variables (t/Ri, a/l, a/c, ...):
    name -> (axes, F[..., point, f], valid mask). NaN cells (no value in the source) are filled along the last axis with the
    nearest value (embedded crack: a/d < 2a/t, which no real crack has; circumferential through crack below the shortest
    tabulated length) and marked in the mask."""
    raw = json.loads((Path(__file__).parent / "data" / "fracture_tables.json").read_text(encoding="utf-8"))["tables"]
    inv = {"Ri / t", "l / a"}                                   # interpolated in the inverse (0 = infinite)
    out = {}
    for name, tb in raw.items():
        F = np.array(json.loads(json.dumps(tb["F"]).replace("null", "NaN")), float)
        axes = []
        for k, (nm, vals) in enumerate(tb["axes"]):
            v = np.array(vals, float)
            v = np.where(v > 1e299, 0.0, 1.0 / np.where(v > 1e299, 1.0, v)) if nm in inv else v
            o = np.argsort(v)
            F = np.take(F, o, axis=k)
            axes.append(v[o])
        mask = ~np.isnan(F)
        n = len(axes) - 1                                       # fill along the last axis
        Fm = np.moveaxis(F, n, -1)
        for idx in np.ndindex(Fm.shape[:-1]):
            row = Fm[idx]
            ok = np.nonzero(~np.isnan(row))[0]
            if 0 < len(ok) < len(row):
                row[:] = row[ok[np.abs(np.arange(len(row))[:, None] - ok[None, :]).argmin(1)]]
        out[name] = (axes, F, mask)
    # cylinders: add the flat plate (t / Ri = 0) where the table stops at Ri / t = 10
    pa, pF, _ = out["plate_surface"]
    for name in ("axial_inside", "axial_outside"):
        axes, F, mask = out[name]
        P = np.array([[_lerp(pa, pF, (al, at)) for at in axes[2]] for al in axes[1]])
        out[name] = ([np.r_[0.0, axes[0]], axes[1], axes[2]], np.concatenate([P[None], F]),
                     np.concatenate([np.ones_like(mask[:1], bool), mask]))
    ca, cF, _ = out["circumferential_inside"]
    out["circumferential_inside"] = ([ca[0], ca[1][1:], ca[2]], cF[:, 1:], np.ones_like(cF[:, 1:], bool))   # no l/a = inf
    axes, F, mask = out["circumferential_outside"]
    P = np.array([[_lerp(ca, cF, (0.0, al, at)) for at in axes[2]] for al in axes[1]])
    out["circumferential_outside"] = ([np.r_[0.0, axes[0]], axes[1], axes[2]], np.concatenate([P[None], F]),
                                      np.concatenate([np.ones_like(mask[:1], bool), mask]))
    return out


def _lerp(axes, F, x):
    """Multilinear interpolation of F[len(ax0), len(ax1), ..., *rest] at the point x (inside the axes; clamped)."""
    out = F
    for ax, xi in zip(axes, x):
        i = int(np.clip(np.searchsorted(ax, xi) - 1, 0, len(ax) - 2))
        w = min(max((xi - ax[i]) / (ax[i + 1] - ax[i]), 0.0), 1.0)
        out = (1 - w) * out[i] + w * out[i + 1]
    return out


def table(name, *x, strict=False):
    """f0, f1 at the points A and B ([[f0A, f1A], [f0B, f1B]]) of a table; strict: every cell used must hold a value."""
    axes, F, mask = _tables()[name]
    if strict and _lerp(axes, mask.astype(float)[..., 0, 0], x) < 1 - 1e-9:
        raise FractureError(f"{name.replace('_', ' ')}: {x} is outside the tabulated range")
    return _lerp(axes, F, x)


def _poly_Y(f, a, t, root):
    """Y of sigma(u) = sigma_m + sigma_b (1 - 2u/t) from the geometry functions f0, f1 of sigma(u) = sum sigma_i (u / a)^i
    (surface crack, root = a) or (u / t)^i (through crack, root = c): sigma_0 = sigma_m + sigma_b, sigma_1 = -2 sigma_b
    a / t (surface) or -2 sigma_b (through, a = t)."""
    f0, f1 = f[:, 0], f[:, 1]
    return np.stack([f0, f0 - 2 * (a / t) * f1], 1) * math.sqrt(root) * SQM


# ---------------------------------------------------------------- plate
def newman_raju_Y(a, c, t, W=0.0, phi=HALF_PI) -> np.ndarray:
    """Y of a semi-elliptical surface crack (Newman & Raju 1981 = NASA TM-85793 eq. 14-36) at the parametric angles `phi`."""
    p = np.asarray(phi, float)
    at, s, co = a / t, np.sin(p), np.cos(p)
    if a <= c:
        ac = a / c
        Q = 1 + 1.464 * ac ** 1.65
        M = (1.13 - 0.09 * ac, -0.54 + 0.89 / (0.2 + ac), 0.5 - 1 / (0.65 + ac) + 14 * (1 - ac) ** 24)
        g = 1 + (0.1 + 0.35 * at * at) * (1 - s) ** 2
        fp = (ac * ac * co * co + s * s) ** 0.25
        pw, H1 = 0.2 + ac + 0.6 * at, 1 - 0.34 * at - 0.11 * ac * at
        G1, G2 = -1.22 - 0.12 * ac, 0.55 - 1.05 * ac ** 0.75 + 0.47 * ac ** 1.5
    else:
        ca = c / a
        Q = 1 + 1.464 * ca ** 1.65
        M = (math.sqrt(ca) * (1 + 0.04 * ca), 0.2 * ca ** 4, -0.11 * ca ** 4)
        g = 1 + (0.1 + 0.35 * ca * at * at) * (1 - s) ** 2
        fp = (ca * ca * s * s + co * co) ** 0.25
        pw = 0.2 + ca + 0.6 * at
        H1 = 1 - (0.04 + 0.41 * ca) * at + (0.55 - 1.93 * ca ** 0.75 + 1.38 * ca ** 1.5) * at * at
        G1, G2 = -2.11 + 0.77 * ca, 0.55 - 0.72 * ca ** 0.75 + 0.14 * ca ** 1.5
    fw = math.sqrt(1 / math.cos(min(math.pi * c / W * math.sqrt(at), 1.5))) if W > 0 else 1.0
    F = (M[0] + M[1] * at ** 2 + M[2] * at ** 4) * fp * g * fw
    H = H1 + (1 + G1 * at + G2 * at * at - H1) * s ** pw
    return np.stack([F, H * F], -1) * math.sqrt(a / Q) * SQM


def corner_Y(a, c, t, W=0.0, phi=HALF_PI) -> np.ndarray:
    """Y of a quarter-elliptical corner crack in a plate (NASA TM-85793 eq. 37-52), finite width eq. 44 (W = plate width)."""
    p = np.asarray(phi, float)
    at, s, co = a / t, np.sin(p), np.cos(p)
    if a <= c:
        ac = a / c
        Q = 1 + 1.464 * ac ** 1.65
        M = (1.08 - 0.03 * ac, -0.44 + 1.06 / (0.3 + ac), -0.5 + 0.25 * ac + 14.8 * (1 - ac) ** 15)
        g1, g2 = 1 + (0.08 + 0.4 * at * at) * (1 - s) ** 3, 1 + (0.08 + 0.15 * at * at) * (1 - co) ** 3
        fp = (ac * ac * co * co + s * s) ** 0.25
        pw, H1 = 0.2 + ac + 0.6 * at, 1 - 0.34 * at - 0.11 * ac * at
        H2 = 1 + (-1.22 - 0.12 * ac) * at + (0.64 - 1.05 * ac ** 0.75 + 0.47 * ac ** 1.5) * at * at
    else:
        ca, ct = c / a, c / t
        Q = 1 + 1.464 * ca ** 1.65
        M = (math.sqrt(ca) * (1.08 - 0.03 * ca), 0.375 * ca * ca, -0.25 * ca * ca)
        g1, g2 = 1 + (0.08 + 0.4 * ct * ct) * (1 - s) ** 3, 1 + (0.08 + 0.15 * ct * ct) * (1 - co) ** 3
        fp = (ca * ca * s * s + co * co) ** 0.25
        pw = 0.2 + ca + 0.6 * at
        H1 = 1 + (-0.04 - 0.41 * ca) * at + (0.55 - 1.93 * ca ** 0.75 + 1.38 * ca ** 1.5) * at * at
        H2 = 1 + (-2.11 + 0.77 * ca) * at + (0.64 - 0.72 * ca ** 0.75 + 0.14 * ca ** 1.5) * at * at
    lam = c / W * math.sqrt(at) if W > 0 else 0.0
    fw = 1 - 0.2 * lam + 9.4 * lam ** 2 - 19.4 * lam ** 3 + 27.1 * lam ** 4
    F = (M[0] + M[1] * at ** 2 + M[2] * at ** 4) * g1 * g2 * fp * fw
    H = H1 + (H2 - H1) * s ** pw
    return np.stack([F, H * F], -1) * math.sqrt(a / Q) * SQM


def bowie_f(c, r, n=2) -> float:
    """Bowie factor of one (n = 1) or two (n = 2) through cracks of length c at a hole of radius r: K = S sqrt(pi c) f;
    the fit of Newman, NASA TN D-8244 (1976) eq. 14 (within 2 % of Bowie's values)."""
    lam = 1 / (1 + c / r)
    k = (0.707, -0.18, 6.55, -10.54, 6.85) if n == 1 else (1.0, -0.15, 3.46, -4.47, 3.52)
    return sum(ki * lam ** i for i, ki in enumerate(k))


def edge_Y(a, t) -> np.ndarray:
    """Y of an edge crack of depth a in a plate of thickness t, tension and bending (Tada, 0.5 %)."""
    x = a / t
    h = math.pi * x / 2
    r = math.sqrt(math.tan(h) / h) / math.cos(h)
    return np.array([r * (0.752 + 2.02 * x + 0.37 * (1 - math.sin(h)) ** 3), r * (0.923 + 0.199 * (1 - math.sin(h)) ** 4)]) \
        * math.sqrt(a) * SQM


# ---------------------------------------------------------------- weld toe (Bowness & Lee 2000, as FITNET A.80-A.83)
def weld_toe_mk(a, c, B, L) -> np.ndarray:
    """M_k (2 x 2: points A, C x membrane, bending) of a semi-elliptical crack at the toe of a T-butt / fillet weld, 45 deg
    weld, sharp toe (Bowness & Lee 2000, the 3D fits as printed in FITNET FFS MK7 Annex A, A.80-A.83). Below 1 -> 1; L/B
    above 2.75 -> 2.75; the bending fit at the deepest point is given for a/B <= 0.5 only (1 above)."""
    x, ac, ca, lb = a / B, a / c, c / a, min(L / B, 2.75)
    # deepest point, membrane (A.80)
    g1, g2, g3 = -1.0343 * ac ** 2 - 0.15657 * ac + 1.3409, 1.3218 * ac ** -0.61153, -0.87238 * ac + 1.2788
    g4 = -0.46190 * ac ** 3 + 0.67090 * ac ** 2 - 0.37571 * ac + 4.6511
    f1 = 0.43358 * x ** (g1 + (g2 * x) ** g3) + 0.93163 * math.exp(x ** -0.050966) + g4
    f2 = -0.21521 * (1 - x) ** 176.4199 + 2.8141 * x ** (-0.10740 * x)
    g5 = -0.015647 * lb ** 3 + 0.090889 * lb ** 2 - 0.17180 * lb - 0.24587
    g6, g7 = -0.20136 * lb ** 2 + 0.93311 * lb - 0.41496, 0.20188 * lb ** 2 - 0.97857 * lb + 0.068225
    g8 = -0.027338 * lb ** 2 + 0.12551 * lb - 11.218
    f3 = 0.33994 * x ** g5 + 1.9493 * x ** 0.23003 + (g6 * x * x + g7 * x + g8)
    mA_m = f1 + f2 + f3
    # deepest point, bending (A.81), a/B <= 0.5
    if x <= 0.5:
        g1, g2, g3 = -0.014992 * ac ** 2 - 0.021401 * ac - 0.23851, 0.61775 * ac ** -1.0278, 0.00013242 * ac - 1.4744
        g4 = -0.28783 * ac ** 3 + 0.58706 * ac ** 2 - 0.37198 * ac - 0.89887
        f1 = 0.065916 * x ** (g1 + (g2 * x) ** g3) + 0.52086 * math.exp(x ** -0.10364) + g4
        g5 = -17.195 * x * x + 12.468 * x - 0.51662
        f2 = -0.21995 * (1 - x) ** 2.8086 + 0.021403 * x ** g5
        g6 = -0.059798 * lb ** 3 + 0.38091 * lb ** 2 - 0.80220 * lb + 0.31906
        g7, g8 = -0.35848 * lb ** 2 + 1.3975 * lb - 1.7535, 0.31288 * lb ** 2 - 1.3599 * lb + 1.6611
        g9 = -0.0014701 * lb ** 2 - 0.0025074 * lb - 0.0089846
        f3 = 0.23344 * x ** g6 - 0.14827 * x ** -0.20077 + (g7 * x * x + g8 * x + g9)
        mA_b = f1 + f2 + f3
    else:
        mA_b = 1.0
    # surface point, membrane (A.82)
    g1 = 0.0078157 * ca ** 2 - 0.070664 * ca + 1.8508
    g2 = -0.000054546 * lb ** 2 + 0.00013651 * lb - 0.00047844
    g3 = 0.00049192 * lb ** 2 - 0.0013595 * lb + 0.011400
    g4 = 0.0071654 * lb ** 2 - 0.033399 * lb - 0.25064
    g5 = -0.018640 * ca ** 2 + 0.24311 * ca - 1.7644
    g6 = -0.0016713 * lb ** 2 + 0.0090620 * lb - 0.016479
    g7 = -0.0031615 * lb ** 2 - 0.010944 * lb + 0.13967
    g8 = -0.045206 * lb ** 3 + 0.32380 * lb ** 2 - 0.68935 * lb + 1.4954
    f1 = g1 * x ** (g2 * ca ** 2 + g3 * ca + g4) + g5 * (1 - x) ** (g6 * ca ** 2 + g7 * ca + g8)
    g9, g10 = -0.25473 * ac ** 2 + 0.40928 * ac + 0.0021892, 37.423 * ac ** 2 - 15.741 * ac + 64.903
    f2 = (-0.28639 * ac ** 2 + 0.35411 * ac + 1.6430) * x ** g9 + 0.27449 * (1 - x) ** g10
    g11 = -0.10553 * lb ** 3 + 0.59894 * lb ** 2 - 1.0942 * lb - 1.2650
    g12 = 0.043891 * lb ** 3 - 0.24898 * lb ** 2 + 0.44732 * lb + 0.60136
    g13 = -0.011411 * ac ** 2 + 0.004369 * ac + 0.51732
    f3 = g11 * x ** 0.75429 + g12 * math.exp(x ** g13)
    mC_m = f1 * f2 * f3
    # surface point, bending (A.83)
    g1 = 0.0023232 * ca ** 2 - 0.00037156 * ca + 4.5985
    g2 = -0.000044010 * lb ** 2 + 0.00014425 * lb - 0.00086706
    g3 = 0.00039951 * lb ** 2 - 0.0013715 * lb + 0.014251
    g4 = 0.0046169 * lb ** 2 - 0.017917 * lb - 0.16335
    g5 = -0.018524 * ca ** 2 + 0.27810 * ca - 5.4253
    g6 = -0.00037981 * lb ** 2 + 0.0025078 * lb + 0.00014693
    g7 = -0.0038508 * lb ** 2 + 0.0023212 * lb - 0.026862
    g8 = -0.011911 * lb ** 3 + 0.082625 * lb ** 2 - 0.16086 * lb + 1.2302
    g9 = 0.27798 * x ** 3 - 1.2144 * x ** 2 - 2.4680 * x + 0.099981
    f1 = g1 * x ** (g2 * ca ** 2 + g3 * ca + g4) + g5 * (1 - x) ** (g6 * ca ** 2 + g7 * ca + g8) + g9
    g10, g11 = -0.25922 * ac ** 2 + 0.39566 * ac + 0.011759, 6.5974 * ac ** 2 + 55.787 * ac + 37.053
    f2 = (-0.35006 * ac ** 2 + 0.40768 * ac + 1.7053) * x ** g10 + 0.24988 * (1 - x) ** g11
    g12 = -0.14895 * lb ** 3 + 0.81526 * lb ** 2 - 1.4795 * lb - 0.89808
    g13 = 0.055459 * lb ** 3 - 0.30180 * lb ** 2 + 0.54154 * lb + 0.53433
    g14 = -0.01343 * ac ** 2 + 0.0066702 * ac + 0.75939
    f3 = g12 * x ** 0.94761 + g13 * math.exp(x ** g14)
    mC_b = f1 * f2 * f3
    return np.maximum(np.array([[mA_m, mA_b], [mC_m, mC_b]]), 1.0)


def _weld_check(f, a, c):
    if f.weld_L <= 0:
        return None
    return _first(_need(0.005 < a / f.t < 1.0, f"weld toe M_k: a/B = {a / f.t:.4g} outside 0.005 ... 1"),
                  _need(0.05 <= a / (2 * c) <= 0.5, f"weld toe M_k: a/2c = {a / (2 * c):.4g} outside 0.05 ... 0.5"),
                  _need(f.weld_L >= 0.5 * f.t, f"weld toe M_k: L/B = {f.weld_L / f.t:.4g} below 0.5"))


# ---------------------------------------------------------------- reference stresses
def plate_sref(crack, a, c, t, sm, sb, W=0.0, restrained=True) -> float:
    """BS 7910 Annex P reference stress of a plate (|P_m|, |P_b|): surface flaw alpha = (a/t) / (1 + t/c) (W >= 2 (c + t),
    else 2 a c / (t W)), through flaw (P_b + sqrt(P_b^2 + 9 P_m^2)) / (3 (1 - 2c/W)); the edge flaw with normal bending
    restraint (alpha = a/t, the c -> infinity limit) or free to bend (SSM 2018:18 L4, Willoughby & Davey)."""
    pb, pm = abs(sb), abs(sm)
    if crack == "through":
        return (pb + math.sqrt(pb * pb + 9 * pm * pm)) / (3 * (1 - min(2 * c / W if W > 0 else 0.0, 0.999)))
    if crack == "edge" and not restrained:
        z = min(a / t, 0.999)
        q = z * pm + pb / 3
        return (q + math.sqrt(q * q + (1 - z) ** 2 * pm * pm)) / (1 - z) ** 2
    al = (a / t / (1 + t / c) if W <= 0 or W >= 2 * (c + t) else 2 * a * c / (t * W)) if crack != "edge" else a / t
    q = (1 - min(al, 0.999)) ** 2
    return (pb + math.sqrt(pb * pb + 9 * pm * pm * q)) / (3 * q)


def _bending_increment(crack, a, c, t, sm, sb):
    """The share of the through-wall bending in the plate reference stress: added to the membrane-only cylinder solutions."""
    return plate_sref(crack, a, c, t, sm, sb) - plate_sref(crack, a, c, t, sm, 0.0) if sb else 0.0


def _circ_sm(a, t, theta):
    """s_m / sigma_Y of a circumferential crack (depth a, half angle theta) under axial membrane only (SSM 2018:18 L29 / L41
    with sigma_bg = 0: s_bg = 0 gives sin beta = (a / 2t) sin alpha)."""
    beta = math.asin(min(a / (2 * t) * math.sin(min(theta, math.pi)), 1.0))
    alpha = theta
    if theta > math.pi - beta:                                  # the crack reaches the compressive side: complete
        alpha, beta = math.pi, 0.0
    return 1 - 2 * beta / math.pi - a / t * alpha / math.pi


@functools.lru_cache(maxsize=256)
def _bar_section(a, c, D, n=241):
    """Ligament of a round bar with a semi-elliptical surface crack (depth a, half length c, centred on the surface at
    z = -R): z of the cells sorted, their areas (unit yield)."""
    R = D / 2
    h = D / n
    y, z = np.meshgrid((np.arange(n) + 0.5) * h - R, (np.arange(n) + 0.5) * h - R)
    keep = (y * y + z * z <= R * R) & ~((y / c) ** 2 + ((z + R) / a) ** 2 <= 1)
    zs = np.sort(z[keep])
    return zs, h * h


def bar_net_section_sref(a, c, D, sm, sb) -> float:
    """Plastic net-section reference stress of a round bar with a surface crack under tension sm and bending sb (outer
    fibre, tension at the crack): the limit load of the fully plastic ligament (sigma = +/- 1 on the two sides of a neutral
    axis parallel to the crack front) on the ray (N, M) = lambda (sm pi R^2, sb pi R^3 / 4); sigma_ref = 1 / lambda."""
    R = D / 2
    zs, dA = _bar_section(round(a, 9), round(c, 9), round(D, 9))
    N0, M0 = abs(sm) * math.pi * R * R, abs(sb) * math.pi * R ** 3 / 4
    if N0 == 0 and M0 == 0:
        return 0.0
    A, S = len(zs) * dA, np.cumsum(-zs) * dA                   # tension below the neutral axis (crack side)
    k = np.arange(len(zs) + 1)
    At = k * dA
    St = np.r_[0.0, S]
    N = 2 * At - A                                              # tension area minus compression area
    M = 2 * St - St[-1]                                         # moment about the bar axis, tension at the crack positive
    cross = N * M0 - M * N0                                     # zero on the load ray
    i = int(np.nonzero(np.diff(np.sign(cross)) != 0)[0][-1]) if np.any(np.diff(np.sign(cross)) != 0) else len(k) - 1
    w = cross[i] / (cross[i] - cross[i + 1]) if i + 1 < len(k) else 0.0
    Nl, Ml = N[i] + w * (N[min(i + 1, len(k) - 1)] - N[i]), M[i] + w * (M[min(i + 1, len(k) - 1)] - M[i])
    lam = math.hypot(Nl, Ml) / math.hypot(N0, M0)
    return 1 / lam


# ---------------------------------------------------------------- the registry
def _plate_surface_Y(f, a, c):
    Y = newman_raju_Y(a, c, f.t, f.W)
    return Y * weld_toe_mk(a, c, f.t, f.weld_L) if f.weld_L > 0 else Y


def _embedded_geom(f, a):
    d = f.d if f.d > 0 else f.t / 2
    return (d, False) if d <= f.t / 2 else (f.t - d, True)


def _embedded_Y(f, a, c):
    d, flip = _embedded_geom(f, a)
    fA = table("embedded", a / c, 2 * a / f.t, a / d)
    Y = np.stack([fA[:, 0], (1 - 2 * d / f.t) * fA[:, 0] - 2 * a / f.t * fA[:, 1]], 1) * math.sqrt(a) * SQM
    return Y * [1, -1] if flip else Y


def _embedded_sref(f, a, c, sm, sb):
    d, _ = _embedded_geom(f, a)
    t, pm, pb = f.t, abs(sm), abs(sb)
    z = 4 * a * c / (t * (2 * c + 2 * t))
    g = 0.5 - a / t - abs(t / 2 - d) / t
    q = z * pm + pb / 3
    den = (1 - z) ** 2 + 4 * z * g
    return (q + math.sqrt(q * q + den * pm * pm)) / den


def _embedded_check(f, a, c):
    d, _ = _embedded_geom(f, a)
    return _first(_need(a <= c, f"embedded crack: a/c = {a / c:.4g} above 1 (the tables stop at the circle)"),
                  _need(2 * a / f.t <= 0.5, f"embedded crack: 2a/t = {2 * a / f.t:.4g} above 0.5"),
                  _need(a / d <= 0.9, f"embedded crack: a/d = {a / d:.4g} above 0.9 (d = {d:.4g} mm to the nearer surface)"))


def _cyl_name(f):
    return f"{f.orientation}_{f.location}"


def _cyl_surface_Y(f, a, c):
    F = table(_cyl_name(f), f.t / f.Ri, a / (2 * c), a / f.t)
    Y = _poly_Y(F, a, f.t, a)
    return Y * weld_toe_mk(a, c, f.t, f.weld_L) if f.weld_L > 0 else Y


def _cyl_surface_sref(f, a, c, sm, sb):
    if f.orientation == "axial":                                # SSM L13 / L19 (Dillstrom & Sattari-Far 2002)
        z = a / f.t / (1 + f.t / c)
        s = abs(sm) / math.sqrt((1 - min(z, 0.999) ** 3.11) ** 1.9)
    else:                                                       # SSM L28-L29 / L34-L35 (Delfin 1996), sigma_bg = 0
        R = f.Ri if f.location == "inside" else f.Ri + f.t
        s = abs(sm) / _circ_sm(a, f.t, c / R)
    return s + _bending_increment("surface", a, c, f.t, sm, sb)


def _cyl_check(f, a, c):
    lo = {"axial": 4.0, "circumferential": 1.0 if f.location == "inside" else 5.0}[f.orientation]
    la = (2, 10) if f.orientation == "axial" else (2, 32)
    return _first(_need(f.Ri > 0, "a cylinder needs Ri > 0"),
                  _need(f.Ri / f.t >= lo, f"{f.orientation} {f.location} surface crack: Ri/t = {f.Ri / f.t:.4g} below {lo:g}"),
                  _need(la[0] <= 2 * c / a <= la[1], f"{f.orientation} surface crack: 2c/a = {2 * c / a:.4g} outside {la[0]} ... {la[1]}"),
                  _need(a < 0.8 * f.t, f"a = {a:.4g} mm is not below 0.8 t = {0.8 * f.t:.4g} mm"),
                  _weld_check(f, a, c))


def _through_tables(f, c):
    Rm = f.Ri + f.t / 2
    if f.orientation == "axial":
        F = table("axial_through", f.t / f.Ri, 2 * c / f.t)
    else:
        F = table("circumferential_through", f.t / f.Ri, 2 * c / Rm, strict=True)
    return F


def _cyl_through_Y(f, a, c):
    Y = _poly_Y(_through_tables(f, c), f.t, f.t, c)            # rows: inner (u = 0), outer surface
    if f.location == "outside":                                  # start on the outer surface: bending sign and rows swap
        Y = (Y * [1, -1])[::-1]
    return Y


def _cyl_through_sref(f, a, c, sm, sb):
    if f.orientation == "axial":                                # SSM L25 (Kiefner et al. 1973)
        s = abs(sm) * math.sqrt(1 + 1.05 * c * c / (f.Ri * f.t))
    else:                                                       # SSM L40-L41 (Delfin 1996), sigma_bg = 0
        s = abs(sm) / _circ_sm(f.t, f.t, c / (f.Ri + f.t / 2))
    return s + _bending_increment("through", f.t, c, f.t, sm, sb)


def _cyl_through_check(f, a, c):
    if f.Ri <= 0:
        return "a cylinder needs Ri > 0"
    rt = f.Ri / f.t
    if f.orientation == "axial":
        return _first(_need(5 <= rt <= 100, f"axial through crack: Ri/t = {rt:.4g} outside 5 ... 100"),
                      _need(1 <= 2 * c / f.t <= 50, f"axial through crack: 2c/t = {2 * c / f.t:.4g} outside 1 ... 50"))
    lm = 2 * c / (f.Ri + f.t / 2)
    return _first(_need(5 <= rt <= 100, f"circumferential through crack: Ri/t = {rt:.4g} outside 5 ... 100"),
                  _need(lm <= 1.0, f"circumferential through crack: 2c/Rm = {lm:.4g} above 1"))


def _rod_Y(f, a, c):
    F = table("rod", a / c, a / f.t)                            # (point, [tension, bending]), K / (S sqrt(pi a / Q))
    Q = 1 + 1.464 * (a / c) ** 1.65
    return F * math.sqrt(a / Q) * SQM


def _bar_circ_Y(f, a, c):
    r = f.t / 2
    x = (r - a) / r
    Mm = 0.5 * x ** -1.5 * (1 + 0.5 * x + 0.375 * x ** 2 - 0.363 * x ** 3 + 0.731 * x ** 4)
    Mb = 0.375 * x ** -2.5 * (1 + 0.5 * x + 0.375 * x ** 2 + 0.3125 * x ** 3 + 0.2734 * x ** 4 + 0.537 * x ** 5)
    return np.array([[Mm, Mb], [Mm, Mb]]) * math.sqrt(a) * SQM


def _bar_circ_sref(f, a, c, sm, sb):
    R = f.t / 2
    b = a / R
    nL = 1 - 0.0077 * b - 1.5287 * b * b if b <= 0.65 else 2.85 * (1 - b) ** 2
    m, g = abs(sm) / nL, abs(sb) * 3 * math.pi / 16 * R ** 3 / (R - a) ** 3
    return g / 2 + math.sqrt(m * m + g * g / 4)


def _hole_W_ok(f, c):
    if f.W <= 0:
        return None
    return _need((2 * f.hole_radius + f.cracks * c) / (f.W - 2 * c + f.cracks * c) <= 0.8 and 2 * f.hole_radius < 0.8 * f.W,
                 f"hole: the hole and the crack(s) take more than 80 % of the width W = {f.W:g} mm")


def _hole_through_Y(f, a, c):
    r, n, W = f.hole_radius, f.cracks, f.W
    fw = math.sqrt(1 / math.cos(math.pi * r / W) / math.cos(math.pi / 2 * (2 * r + n * c) / (W - 2 * c + n * c))) if W > 0 else 1.0
    y = bowie_f(c, r, n) * fw * math.sqrt(c) * SQM
    return np.full((2, 2), y)


def _hole_sref(f, a, c, sm, sb):
    """Net section of a plate with the hole and the through crack(s) (BS 7910 P.3 with alpha = (2r + n c) / W)."""
    pm, pb = abs(sm), abs(sb)
    al = (2 * f.hole_radius + f.cracks * c) / f.W if f.W > 0 else 0.0
    return (pb + math.sqrt(pb * pb + 9 * pm * pm)) / (3 * (1 - min(al, 0.999)))


def _plate_check(f, a, c):
    return _first(_need(0 < a / c <= 2, f"surface crack: a/c = {a / c:.4g} outside 0 ... 2"),
                  _need(a < 0.8 * f.t, f"a = {a:.4g} mm is not below 0.8 t = {0.8 * f.t:.4g} mm"), _weld_check(f, a, c))


def _hole_through_limit(f):
    r, n, W = f.hole_radius, f.cracks, f.W
    if W <= 0:
        return 1e6 * f.t
    return 0.4 * W - r if n == 2 else (0.8 * W - 2 * r) / 1.8          # (2r + n c) / (W - 2c + n c) = 0.8


SOLUTIONS: dict[tuple[str, str], Solution] = {
    ("plate", "surface"): Solution(
        _plate_surface_Y, lambda f, a, c, sm, sb: plate_sref("surface", a, c, f.t, sm, sb, f.W), _plate_check,
        lambda f: 0.8 * f.t, source="Newman & Raju 1981 (NASA TM-85793 eq. 14-36); BS 7910 Annex P", weld=True),
    ("plate", "embedded"): Solution(
        _embedded_Y, _embedded_sref, _embedded_check,
        lambda f: min(0.25 * f.t, 0.9 * _embedded_geom(f, 0)[0]), growth="similar", points=("near surface", "far surface"),
        source="SSM 2018:18 tables K4, K5 (Le Delliou & Barthelet 2007); L7 (Willoughby & Davey 1989)"),
    ("plate", "corner"): Solution(
        lambda f, a, c: corner_Y(a, c, f.t, f.W), lambda f, a, c, sm, sb: plate_sref("surface", a, c, f.t, sm, sb, f.W),
        lambda f, a, c: _first(_need(0.2 <= a / c <= 2, f"corner crack: a/c = {a / c:.4g} outside 0.2 ... 2"),
                               _need(a < 0.8 * f.t, f"a = {a:.4g} mm is not below 0.8 t = {0.8 * f.t:.4g} mm"),
                               _need(f.W <= 0 or c / f.W < 0.5, f"corner crack: c/W = {c / (f.W or 1):.4g} not below 0.5")),
        lambda f: 0.8 * f.t, source="Newman & Raju, NASA TM-85793 (1984) eq. 37-52; BS 7910 Annex P surface flaw"),
    ("plate", "through"): Solution(
        lambda f, a, c: np.full((2, 2), (math.sqrt(1 / math.cos(min(math.pi * c / f.W, 1.5))) if f.W > 0 else 1.0)
                                * math.sqrt(c) * SQM),
        lambda f, a, c, sm, sb: plate_sref("through", a, c, f.t, sm, sb, f.W),
        lambda f, a, c: _need(f.W <= 0 or c <= 0.4 * f.W, f"through crack: c = {c:.4g} mm above 0.4 W"),
        lambda f: 0.4 * f.W if f.W > 0 else 1e6 * f.t, lead="c", growth="c", points=("tip", "tip"),
        source="Feddersen sqrt(sec(pi c / W)); BS 7910 Annex P"),
    ("plate", "edge"): Solution(
        lambda f, a, c: np.tile(edge_Y(a, f.t), (2, 1)),
        lambda f, a, c, sm, sb: plate_sref("edge", a, c, f.t, sm, sb, restrained=f.bending_restrained),
        lambda f, a, c: _need(a < 0.8 * f.t, f"a = {a:.4g} mm is not below 0.8 t = {0.8 * f.t:.4g} mm"),
        lambda f: 0.8 * f.t, growth="a", points=("tip", "tip"),
        source="Tada (0.5 %); free to bend SSM 2018:18 L4, restrained BS 7910 Annex P (alpha = a/t)"),
    ("cylinder", "surface"): Solution(
        _cyl_surface_Y, _cyl_surface_sref, _cyl_check, lambda f: 0.8 * f.t, weld=True,
        source="SSM 2018:18 tables K7-K8, K10-K11, K15-K16, K18-K19; L13, L19, L28-L29, L34-L35"),
    ("cylinder", "through"): Solution(
        _cyl_through_Y, _cyl_through_sref, _cyl_through_check,
        lambda f: 25 * f.t if f.orientation == "axial" else 0.5 * (f.Ri + f.t / 2), lead="c", growth="c",
        points=("tip at start", "tip at end"), source="SSM 2018:18 tables K13-K14, K21-K22 (Zang 1997); L25, L40-L41"),
    ("bar", "surface"): Solution(
        _rod_Y, lambda f, a, c, sm, sb: bar_net_section_sref(a, c, f.t, sm, sb),
        lambda f, a, c: _first(_need(0.6 <= a / c <= 1.0, f"surface crack in a bar: a/c = {a / c:.4g} outside 0.6 ... 1"),
                               _need(0.05 <= a / f.t <= 0.35, f"surface crack in a bar: a/D = {a / f.t:.4g} outside 0.05 ... 0.35")),
        lambda f: 0.35 * f.t, source="Raju & Newman 1985 (NASA TM-87594) table 3; plastic net section"),
    ("bar", "circumferential"): Solution(
        _bar_circ_Y, _bar_circ_sref,
        lambda f, a, c: _need(a <= 0.4 * f.t, f"circumferential crack in a bar: a/R = {2 * a / f.t:.4g} above 0.8"),
        lambda f: 0.4 * f.t, growth="a", points=("front", "front"),
        source="Tada 27.1, 27.2 (Benthem & Koiter) as BS 7910 / FITNET A.92-A.93; SSM 2018:18 L49-L52"),
    ("hole", "through"): Solution(
        _hole_through_Y, _hole_sref,
        lambda f, a, c: _first(_need(f.hole_radius > 0, "a hole needs hole_radius > 0"), _hole_W_ok(f, c)),
        _hole_through_limit, lead="c", growth="c", points=("tip", "tip"),
        source="Bowie, fit of Newman NASA TN D-8244 eq. 14 (2 %); net section"),
}
GEOMETRIES = {g: tuple(c for gg, c in SOLUTIONS if gg == g) for g, _ in SOLUTIONS}
