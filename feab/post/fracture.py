"""Engineering crack assessment on a linearized wall stress (BS 7910:2019 / API 579-1 Part 9 style), pure numpy.

Lengths in mm, stresses in MPa, K in MPa sqrt(m) (K = Y sigma sqrt(pi a[mm] / 1000)), Paris da/dN = C dK^m in mm/cycle.
The crack geometries (plate, cylinder, bar, plate with a hole) and their K solutions, reference stresses, validity limits and
sources are one registry in `feab.post.fracture_solutions` (`Flaw`, `SOLUTIONS`); here the assessment that is the same for
all of them. The functions take the crack shape `crack`, the sizes a, c, the wall thickness t (bar: the diameter), the plate
width W (0 = wide) and the other geometry as keywords of `Flaw` (geometry, Ri, location, orientation, hole_radius, cracks,
d, bending_restrained, weld_L); a `Flaw` may be given instead of the shape.
Option 1 FAD (BS 7910:2019 7.3.3, continuous yielding): K_r = K / K_mat, L_r = sigma_ref / Re,
f(L_r) = (1 + L_r^2/2)^-0.5 (0.3 + 0.7 exp(-mu L_r^6)) for L_r <= 1, mu = min(0.001 E / Re, 0.6),
f(L_r) = f(1) L_r^((N - 1) / (2 N)) for 1 < L_r <= L_r,max, N = 0.3 (1 - Re / Rm), cut-off L_r,max = (Re + Rm) / (2 Re);
E defaults to steel (210000 MPa). All stresses are primary (no secondary stress, no plasticity correction rho).
"""
from __future__ import annotations

import math

import numpy as np

from feab.post.fracture_solutions import (GEOMETRIES, HALF_PI, SOLUTIONS, SQM, Flaw, FractureError, edge_Y,
                                          newman_raju_Y)

__all__ = ["GEOMETRIES", "SHAPES", "SOLUTIONS", "SQM", "Flaw", "FractureError", "assess", "critical_size", "edge", "fad",
           "fad_parameters", "flaw_of", "geometry_factors", "grow", "newman_raju", "ref_stress", "stress_intensity"]
SHAPES = GEOMETRIES["plate"]
E_STEEL = 210000.0                         # MPa, default modulus of mu


def flaw_of(crack, t=0.0, W=0.0, **geo) -> Flaw:
    return crack if isinstance(crack, Flaw) else Flaw(crack=crack, t=float(t), W=float(W), **geo)


def newman_raju(a, c, t, sm, sb, W=0.0, phi=HALF_PI) -> np.ndarray:
    """K_I (MPa sqrt(m)) of a semi-elliptical surface crack (a, c, t mm) under membrane sm and bending sb (MPa, tension at
    the cracked face) at the parametric angles `phi` (default: deepest point, surface point). Newman & Raju (1981)."""
    return newman_raju_Y(a, c, t, W, phi) @ np.array([sm, sb], float)


def edge(a, t, sm, sb) -> float:
    """K_I of an edge crack of depth a in a plate of thickness t under tension sm and bending sb (Tada, 0.5 %)."""
    return float(edge_Y(a, t) @ np.array([sm, sb], float))


def geometry_factors(flaw: Flaw, a, c) -> np.ndarray:
    """Y (2 points x (membrane, bending)) of the crack after the check of the validity limits of its solution."""
    sol = flaw.solution
    if not flaw.t > 0:
        raise FractureError("the wall thickness (bar: diameter) must be > 0")
    if (sol.lead == "c" and not c > 0) or (sol.lead == "a" and not a > 0) or (sol.growth in ("ac", "similar") and not c > 0):
        raise FractureError(f"{flaw.geometry} {flaw.crack} crack: the sizes must be > 0 (a = {a:.4g}, c = {c:.4g} mm)")
    msg = sol.check(flaw, a, c)
    if msg:
        raise FractureError(msg)
    return sol.Y(flaw, a, c)


def stress_intensity(crack, a, c, t=0.0, sm=0.0, sb=0.0, W=0.0, **geo) -> tuple[float, float]:
    """(K at the point A, K at the point C): the deepest and the surface point; one value twice for a one-point solution."""
    f = flaw_of(crack, t, W, **geo)
    k = geometry_factors(f, a, c) @ np.array([sm, sb], float)
    return float(k[0]), float(k[1])


def ref_stress(crack, a, c, t=0.0, sm=0.0, sb=0.0, W=0.0, **geo) -> float:
    """The reference stress of the crack (sigma_ref = L_r Re) at the primary stresses (|sm|, |sb|)."""
    f = flaw_of(crack, t, W, **geo)
    return float(f.solution.sref(f, a, c, sm, sb))


def fad(Lr, Lr_max=math.inf, mu=0.6, N=None):
    """BS 7910:2019 Option 1 failure assessment line f(L_r) (continuous yielding), 0 beyond the cut-off. mu = min(0.001 E /
    Re, 0.6); N = 0.3 (1 - Re / Rm) gives the branch f(1) L_r^((N - 1) / (2 N)) above L_r = 1 (None: the L_r <= 1 equation
    continued, the curve of the older editions)."""
    Lr = np.asarray(Lr, float)
    f = (1 + 0.5 * Lr ** 2) ** -0.5 * (0.3 + 0.7 * np.exp(-mu * Lr ** 6))
    if N is not None and N > 0:
        f1 = 1.5 ** -0.5 * (0.3 + 0.7 * math.exp(-mu))
        with np.errstate(divide="ignore", invalid="ignore"):
            f = np.where(Lr > 1, f1 * np.maximum(Lr, 1.0) ** ((N - 1) / (2 * N)), f)
    return np.where(Lr <= Lr_max, f, 0.0)


_fad = fad


def fad_parameters(Re, Rm, E=E_STEEL) -> tuple[float, float]:
    """(mu, N) of the Option 1 line of BS 7910:2019 for the yield and tensile strengths and the modulus."""
    return min(0.001 * E / Re, 0.6), 0.3 * (1 - Re / Rm)


def _fad_point(Y, sref, sm, sb, K_mat, Re, Rm, E) -> dict:
    """The FAD point of the geometry factors Y and the reference stress, and the load factor onto the FAD line."""
    k = Y @ np.array([sm, sb], float)
    kA, kC = float(k[0]), float(k[1])
    Lr, Kr, Lmax = sref / Re, max(kA, kC, 0.0) / K_mat, (Re + Rm) / (2 * Re)
    mu, N = fad_parameters(Re, Rm, E)

    def line(x, cut=math.inf):
        return _fad(x, cut, mu, N)
    lam_max = Lmax / Lr if Lr > 0 else math.inf
    if Kr <= 0:
        lam = lam_max
    elif math.isfinite(lam_max) and float(line(lam_max * Lr)) >= lam_max * Kr:
        lam = lam_max                                           # the cut-off governs
    else:
        lo, hi = 0.0, min(lam_max, 1.0 / Kr)                    # f <= 1: the line is reached before lam = 1 / Kr
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if float(line(mid * Lr)) > mid * Kr else (lo, mid)
        lam = 0.5 * (lo + hi)
    return {"K_deepest": kA, "K_surface": kC, "sigma_ref": float(sref), "L_r": Lr, "K_r": Kr, "L_r_max": Lmax,
            "f_L_r": float(line(Lr, Lmax)), "mu": mu, "N": N, "load_factor": lam, "ok": bool(lam >= 1.0)}


def _assess(f: Flaw, a, c, sm, sb, K_mat, Re, Rm, E=E_STEEL) -> dict:
    return _fad_point(geometry_factors(f, a, c), f.solution.sref(f, a, c, sm, sb), sm, sb, K_mat, Re, Rm, E)


def assess(crack, a, c, t=0.0, sm=0.0, sb=0.0, K_mat=1.0, Re=1.0, Rm=1.0, W=0.0, E=E_STEEL, **geo) -> dict:
    """The FAD point of the crack (a, c) at the stresses (sm, sb) and the load factor that brings it onto the FAD line."""
    return _assess(flaw_of(crack, t, W, **geo), a, c, sm, sb, K_mat, Re, Rm, E)


def critical_size(crack, a, c, t=0.0, sm=0.0, sb=0.0, K_mat=1.0, Re=1.0, Rm=1.0, W=0.0, E=E_STEEL, **geo) -> float | None:
    """The scale s of the crack (s a, s c, same aspect) on the FAD line at the stresses; None = not reached before the
    limit size of the solution (the wall) or the end of its validity range."""
    f = flaw_of(crack, t, W, **geo)
    sol = f.solution
    smax = sol.limit(f) / (c if sol.lead == "c" else a)

    def lam(s):
        try:
            return _assess(f, s * a, s * c, sm, sb, K_mat, Re, Rm, E)["load_factor"] - 1.0
        except FractureError:
            return None

    def edge_of_validity(ok, bad):                              # the last valid scale between a valid and an invalid one
        for _ in range(40):
            mid = math.sqrt(ok * bad)
            ok, bad = (mid, bad) if lam(mid) is not None else (ok, mid)
        return ok
    l1 = lam(1.0)
    if l1 is None:
        raise FractureError(sol.check(f, a, c) or "the crack is outside the validity range of its solution")
    if l1 > 0:
        hi = smax if lam(smax) is not None else edge_of_validity(1.0, smax)
        if lam(hi) > 0:
            return None
        lo = 1.0
    else:
        lo = 1e-6 if lam(1e-6) is not None else edge_of_validity(1.0, 1e-6)
        if lam(lo) <= 0:
            return lo
        hi = 1.0
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        lo, hi = (mid, hi) if lam(mid) > 0 else (lo, mid)
    return math.sqrt(lo * hi)


def grow(crack, a0, c0, t=0.0, dsm=0.0, dsb=0.0, C=1.65e-8, m=3.0, dK_th=0.0, sm=0.0, sb=0.0, K_mat=1.0, Re=1.0, Rm=1.0,
         W=0.0, steps=200, E=E_STEEL, **geo) -> dict:
    """Paris growth of the crack under the stress range (dsm, dsb): RK4 in log of the lead size (a; c of a through crack)
    with the cycles and the other size as the state. Two-point solutions grow a from the point A and c from the point C
    (da/dN = C dK_A^m, dc/dN = C dK_C^m); one-point solutions grow the lead size only (an embedded crack keeps a/c, a
    through crack in a cylinder takes the larger tip K). The geometry factors are evaluated once per crack size for both
    points and both the range and the maximum stresses. Stops at the limit size of the solution, when the FAD point at the
    maximum stresses (sm, sb) leaves the line (interpolated) or at the end of the validity range. Below dK_th no growth."""
    f = flaw_of(crack, t, W, **geo)
    sol = f.solution
    by_c, mode = sol.lead == "c", sol.growth
    x0, x1 = (c0 if by_c else a0), sol.limit(f)
    if x0 >= x1:
        raise FractureError(f"the crack is already at the limit size ({x1:.4g} mm)")
    ratio = c0 / a0 if mode == "similar" else 0.0
    dS = np.array([dsm, dsb], float)

    def size(x, y):
        return {"ac": (x, y), "a": (x, y), "similar": (x, ratio * x), "c": (y, x)}[mode]
    memo: dict = {}

    def Y(x, y):                                                # one evaluation per crack size (k1 of a step = the last margin)
        if memo.get("key") != (x, y):
            memo["key"], memo["Y"] = (x, y), geometry_factors(f, *size(x, y))
        return memo["Y"]

    def rates(x, y):                                            # (dN/du, dy/du), u = ln x
        dk = Y(x, y) @ dS
        kx = dk[0] if mode in ("ac", "a") else max(dk)
        vx = C * kx ** m if kx > dK_th else 0.0
        if vx <= 0:
            return math.inf, 0.0
        vy = C * dk[1] ** m if mode == "ac" and dk[1] > dK_th else 0.0
        return x / vx, x * vy / vx

    def margin(x, y):
        a, c = size(x, y)
        return _fad_point(Y(x, y), sol.sref(f, a, c, sm, sb), sm, sb, K_mat, Re, Rm, E)["load_factor"] - 1.0
    y = a0 if by_c else c0
    N, us = 0.0, np.linspace(math.log(x0), math.log(x1), steps + 1)
    hist, g, reason = [(0.0, x0, y)], margin(x0, y), "limit"
    if g <= 0:
        reason = "fad"
    for u0, u1 in zip(us[:-1], us[1:]):
        if reason != "limit":
            break
        h, x = u1 - u0, math.exp(u0)
        try:
            k1 = rates(x, y)
            if not math.isfinite(k1[0]):
                return {"N": [0.0], "a": [a0], "c": [c0], "life": math.inf, "end": "threshold"}
            xm = math.exp(u0 + h / 2)
            k2 = rates(xm, y + h / 2 * k1[1])
            k3 = rates(xm, y + h / 2 * k2[1])
            k4 = rates(math.exp(u1), y + h * k3[1])
            N1, y1 = N + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]), y + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            g1 = margin(math.exp(u1), y1)
        except FractureError:                                   # the next size is outside the validity range
            reason = "validity"
            break
        if g1 <= 0:                                             # left the FAD: linear interpolation to margin 0
            w = g / (g - g1)
            N1, y1, u1, reason = N + w * (N1 - N), y + w * (y1 - y), u0 + w * h, "fad"
        N, y, g = N1, y1, g1
        hist.append((N, math.exp(u1), y))
    H = np.array(hist)
    a, c = zip(*(size(xx, yy) for xx, yy in H[:, 1:])) if len(H) else ((), ())
    return {"N": H[:, 0].tolist(), "a": [float(v) for v in a], "c": [float(v) for v in c], "life": float(N), "end": reason}
