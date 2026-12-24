"""Column buckling: Euler with effective length factors, the Engesser shear correction, EN 1993-1-1 buckling curves, and the
Tetmajer straight line (parabola for cast iron) of the inelastic range below the proportional limit.

Every result states its validity as data: elastic bifurcation of a perfect straight column; the chi curves are for steel
members only (EN 1993-1-1:2005, 6.3.1.2). Units mm, N, MPa.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

from feab.analytic.beams import stiffness

_KL = 4.493409457909064                              # first root of tan x = x (fixed-pinned)
BETA = {"fixed-free": 2.0, "pinned-pinned": 1.0, "fixed-pinned": math.pi / _KL, "fixed-fixed": 0.5}
ALPHA = {"a0": 0.13, "a": 0.21, "b": 0.34, "c": 0.49, "d": 0.76}   # imperfection factors, EN 1993-1-1 table 6.1


def chi_buckling(lam: float, alpha: float) -> float:
    """Reduction factor chi of EN 1993-1-1, 6.3.1.2 (6.49)."""
    if lam <= 0.2:
        return 1.0
    phi = 0.5 * (1.0 + alpha * (lam - 0.2) + lam * lam)
    return min(1.0, 1.0 / (phi + math.sqrt(max(phi * phi - lam * lam, 0.0))))


OPEN_SHAPES = ("angle", "tee", "channel", "sheet_channel")     # sections whose flexural-torsional buckling can govern


@dataclass
class BucklingResult:
    F_cr: float                      # critical force [N] (with the shear correction when asked)
    F_cr_euler: float                # pi^2 EI / L_cr^2 [N]
    beta: float                      # effective length factor
    L_cr: float                      # beta L [mm]
    axis: str                        # bending axis of the buckling mode (y | z)
    i: float | None = None           # radius of gyration [mm]
    slenderness: float | None = None
    sigma_cr: float | None = None    # [MPa]
    rel_slenderness: float | None = None   # sqrt(A fy / F_cr)
    chi: float | None = None
    N_b_Rd: float | None = None      # chi A fy / gamma_M1 [N]
    validity: dict = field(default_factory=dict)
    warnings: list = field(default_factory=list)


def euler_buckling(L: float, *, E: float, I: float | None = None, section=None, axis: str | None = None,
                   case: str = "pinned-pinned", beta: float | None = None, A: float | None = None,
                   fy: float | None = None, shear: bool = False, G: float | None = None, nu: float = 0.3,
                   A_s: float | None = None, curve: str | None = None, gamma_M1: float = 1.0) -> BucklingResult:
    """F_cr = pi^2 EI / (beta L)^2; case fixed-free (2), pinned-pinned (1), fixed-pinned (0.699 = pi/4.4934),
    fixed-fixed (0.5), or `beta`. With a section and no axis the weaker axis is taken. shear: Engesser
    F_cr / (1 + F_cr / (G A_s)) with A_s given or the shear area of the section in the buckling plane.
    curve (a0 ... d) with fy: chi and N_b,Rd by EN 1993-1-1 (steel only).
    """
    if axis is None:
        axis = "z" if section is not None and section.Iz <= section.Iy else "y"
    if case not in BETA and beta is None:
        raise ValueError(f"unknown end condition {case!r} (known: {', '.join(BETA)})")
    if curve is not None and curve not in ALPHA:
        raise ValueError(f"unknown buckling curve {curve!r} (known: {', '.join(ALPHA)})")
    EI, cs = stiffness(E, I, section, axis, shear, G, nu, A, A_s)
    A = A if A is not None else (section.A if section is not None else None)
    b = BETA[case] if beta is None else float(beta)
    Lcr = b * L
    Fe = math.pi ** 2 * EI / Lcr ** 2
    Fcr = Fe / (1.0 + Fe * cs)
    r = BucklingResult(Fcr, Fe, b, Lcr, axis)
    r.validity = {"theory": "elastic bifurcation of a perfect straight column (Euler)",
                  "shear": "Engesser F_cr / (1 + F_cr / (G A_s))" if shear else "neglected"}
    if A:
        r.i = math.sqrt(EI / E / A)
        r.slenderness, r.sigma_cr = Lcr / r.i, Fcr / A
    if A and fy:
        r.rel_slenderness = math.sqrt(A * fy / Fcr)
        if r.sigma_cr > fy:
            r.warnings.append(f"sigma_cr = {r.sigma_cr:.4g} MPa > fy = {fy:.4g} MPa: the column yields before it buckles "
                              "elastically, the Euler force is not valid (inelastic range)")
        if curve:
            r.chi = chi_buckling(r.rel_slenderness, ALPHA[curve])
            r.N_b_Rd = r.chi * A * fy / gamma_M1
            if section is not None and section.shape in OPEN_SHAPES:
                r.warnings.append(f"open section ({section.shape}): torsional and torsional-flexural buckling (EN 1993-1-1, "
                                  "6.3.1.4) are not checked; for a short column they can govern, N_b,Rd is then too high (NOT "
                                  "conservative)")
            r.validity["chi"] = f"EN 1993-1-1:2005, 6.3.1.2, curve {curve} (alpha = {ALPHA[curve]}): steel members only"
    return r


# Tetmajer-Jasinski coefficients: sigma_k = a - b lam + c lam^2 [MPa] for lam_0 <= lam < lam_p; Re = lower bound of the
# book's yield range (sigma_k for lam < lam_0, "check on plain compression"). Strojnicke tabulky, 6th ed., p. 37 (also p. 50).
TETMAJER = {
    "steel_11373": dict(a=289.0, b=0.82, c=0.0, lambda_p=100.0, lambda_0=60.0, Re=200.0),
    "steel_11500": dict(a=335.0, b=0.62, c=0.0, lambda_p=100.0, lambda_0=60.0, Re=260.0),
    "steel_class17": dict(a=589.0, b=3.82, c=0.0, lambda_p=86.0, lambda_0=22.0, Re=380.0),
    "grey_cast_iron": dict(a=776.0, b=12.0, c=0.053, lambda_p=80.0, lambda_0=0.0, Re=None),
    "softwood": dict(a=29.3, b=0.194, c=0.0, lambda_p=100.0, lambda_0=0.0, Re=None),
    "hardwood": dict(a=37.5, b=0.275, c=0.0, lambda_p=100.0, lambda_0=0.0, Re=None),
}


@dataclass
class TetmajerResult:
    regime: str                      # euler | tetmajer | short
    sigma_k: float                   # critical stress [MPa]
    lambda_p: float                  # limit of the Euler range
    lambda_0: float                  # limit of the short-column range
    jump_lambda_p: float             # sigma_Tetmajer(lam_p) / sigma_Euler(lam_p) - 1
    jump_lambda_0: float | None      # sigma_Tetmajer(lam_0) / f_y - 1 (None without a short range)
    warnings: list = field(default_factory=list)


def tetmajer(lam: float, sigma_euler: float, *, E: float, a: float, b: float, c: float = 0.0, lambda_p: float | None = None,
             sigma_p: float | None = None, lambda_0: float = 0.0, fy: float | None = None) -> TetmajerResult:
    """Critical stress by regime: Euler (sigma_euler, unchanged) for lam >= lam_p; Tetmajer a - b lam + c lam^2 for
    lam_0 <= lam < lam_p, limited to fy when fy is given; fy for lam < lam_0. lam_p is given or pi sqrt(E / sigma_p)."""
    if (lambda_p is None) == (sigma_p is None):
        raise ValueError("Tetmajer: give exactly one of lambda_p or sigma_p")
    if sigma_p is not None:
        if sigma_p <= 0:
            raise ValueError("Tetmajer: sigma_p must be > 0")
        lambda_p = math.pi * math.sqrt(E / sigma_p)
    if not 0.0 <= lambda_0 < lambda_p:
        raise ValueError(f"Tetmajer: need 0 <= lambda_0 < lambda_p (lambda_0 = {lambda_0:.4g}, lambda_p = {lambda_p:.4g})")
    line = lambda x: a - b * x + c * x * x
    if b < 0 or line(lambda_p) <= 0 or line(lambda_0) < line(lambda_p) or 2 * c * lambda_p > b:
        raise ValueError("Tetmajer: sigma_k = a - b lam + c lam^2 must be positive and decreasing on [lambda_0, lambda_p]")
    if lambda_0 > 0 and fy is None:
        raise ValueError("Tetmajer: the short-column range (lambda_0 > 0) needs fy")
    se_p = math.pi ** 2 * E / lambda_p ** 2
    r = TetmajerResult("euler", sigma_euler, lambda_p, lambda_0, line(lambda_p) / se_p - 1,
                       line(lambda_0) / fy - 1 if lambda_0 > 0 else None)
    if lam < lambda_0:
        r.regime, r.sigma_k = "short", fy
    elif lam < lambda_p:
        r.regime, r.sigma_k = "tetmajer", line(lam)
        if fy is not None and r.sigma_k > fy:
            r.regime, r.sigma_k = "short", fy
    if abs(r.jump_lambda_p) > 0.02:
        r.warnings.append(f"Tetmajer and Euler differ by {100 * r.jump_lambda_p:+.3g} % at lambda_p = {lambda_p:.4g} "
                          f"(E = {E:.4g} MPa): the coefficients do not fit this E")
    if r.jump_lambda_0 is not None and abs(r.jump_lambda_0) > 0.02:
        r.warnings.append(f"Tetmajer at lambda_0 = {lambda_0:.4g} differs from fy by {100 * r.jump_lambda_0:+.3g} %")
    return r
