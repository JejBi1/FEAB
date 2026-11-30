"""Stress concentration: elastic factor K_t from fitted formulas, notch sensitivity q (Peterson, Neuber), fatigue notch factor
K_f = 1 + q (K_t - 1), nominal and peak stress. Units mm, N, MPa.

Fits (Pilkey, Peterson's Stress Concentration Factors, 2nd ed., 1997; the same polynomials are in Roark 7th ed., table 17.1):
- finite-width plate with a central circular hole in tension, net-section basis: K_tn = 3 - 3.140 x + 3.667 x^2 - 1.527 x^3,
  x = d / H;
- the same plate in simple out-of-plane bending, net section: K_tn = [3 - 0.947 sqrt(y) + 0.192 y] [1 - 1.04 x + 1.22 x^2],
  y = d / t (0..7), x = d / H (0..0.3);
- round bar with a shoulder fillet and with a U-groove (tension, bending, torsion):
  K_t = C1 + C2 (2h/D) + C3 (2h/D)^2 + C4 (2h/D)^3, C_i = c_i0 + c_i1 sqrt(h/r) + c_i2 h/r, h = (D - d) / 2.
"""
from __future__ import annotations

import math

from feab.analytic.checks import check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield

# (h/r range, [(c0, c1, c2) for C1..C4]) per case; the nominal stress is on the small diameter d.
FITS = {
    ("shoulder", "tension"): [((0.1, 2.0), [(0.926, 1.157, -0.099), (0.012, -3.036, 0.961), (-0.302, 3.977, -1.744), (0.365, -2.098, 0.878)]),
                              ((2.0, 20.0), [(1.200, 0.860, -0.022), (-1.805, -0.346, -0.038), (2.198, -0.486, 0.165), (-0.593, -0.028, -0.106)])],
    ("shoulder", "bending"): [((0.1, 2.0), [(0.947, 1.206, -0.131), (0.022, -3.405, 0.915), (0.869, 1.777, -0.555), (-0.810, 0.422, -0.260)]),
                              ((2.0, 20.0), [(1.232, 0.832, -0.008), (-3.813, 0.968, -0.260), (7.423, -4.868, 0.869), (-3.839, 3.070, -0.600)])],
    ("shoulder", "torsion"): [((0.25, 4.0), [(0.905, 0.783, -0.075), (-0.437, -1.969, 0.553), (1.557, 1.073, -0.578), (-1.061, 0.171, 0.086)])],
    ("groove", "tension"): [((0.25, 2.0), [(0.455, 3.354, -0.769), (3.129, -15.955, 7.404), (-6.909, 29.286, -16.104), (4.325, -16.685, 9.469)]),
                            ((2.0, 50.0), [(0.935, 1.922, 0.004), (0.537, -3.708, 0.040), (-2.538, 3.438, -0.012), (2.066, -1.652, -0.031)])],
    # U-groove bending and torsion: Pilkey 2nd ed. (bending p. 122, torsion p. 128 after Rushton 1964); the tables were
    # checked against two published implementations of the same fits and against FEAB FE runs (tests/test_notch_kt_more.py)
    ("groove", "bending"): [((0.25, 2.0), [(0.594, 2.958, -0.520), (0.422, -10.545, 2.692), (0.501, 14.375, -4.486), (-0.613, -6.573, 2.177)]),
                            ((2.0, 50.0), [(0.965, 1.926, 0.0), (-2.773, -4.414, -0.017), (4.785, 4.681, 0.096), (-1.995, -2.241, -0.074)])],
    ("groove", "torsion"): [((0.25, 2.0), [(0.966, 1.056, -0.022), (-0.192, -4.037, 0.674), (0.808, 5.321, -1.231), (-0.567, -2.364, 0.566)]),
                            ((2.0, 50.0), [(1.089, 0.924, 0.018), (-1.504, -2.141, -0.047), (2.486, 2.289, 0.091), (-1.056, -1.104, -0.059)])],
}


def _coeffs(rows, hr):
    s = math.sqrt(hr)
    return [c0 + c1 * s + c2 * hr for c0, c1, c2 in rows]


def _kt_poly(C, x):
    return C[0] + C[1] * x + C[2] * x ** 2 + C[3] * x ** 3


def _range_jump(rows, nxt, hr, n=101):
    """Largest relative difference of K_t from the two constant sets at the shared limit h/r, over 0 <= 2h/D <= 1."""
    a, b = _coeffs(rows, hr), _coeffs(nxt, hr)
    return max(abs(_kt_poly(a, i / (n - 1)) - _kt_poly(b, i / (n - 1))) / _kt_poly(a, i / (n - 1)) for i in range(n))


def kt_bar(geometry: str, load: str, D: float, d: float, r: float) -> tuple[float, float, list[str]]:
    """K_t of a round bar (shoulder D / d or groove D / d with radius r). Returns (K_t, h/r, warnings)."""
    fits = FITS.get((geometry, load))
    if fits is None:
        raise SchemaError(f"{geometry}: load {load!r} has no fitted formula (use 'tension', 'bending' or 'torsion', "
                          "or give Kt)")
    if not D > d > 0 or r <= 0:
        raise SchemaError("need D > d > 0 and r > 0")
    h = (D - d) / 2
    hr = h / r
    warns = []
    lo, hi = fits[0][0][0], fits[-1][0][1]
    if not lo <= hr <= hi:
        warns.append(f"h/r = {hr:.3g} outside the range of the fit {lo:g}..{hi:g}: extrapolated")
    if (geometry, load) == ("groove", "tension"):
        # FEAB FE (tet10, docs analytic.md, stress_concentration Validation): the fit is 1.8-2.5 % below FE up to
        # h/r = 2.5 and about 5 % below at h/r = 3 - on the unsafe side. Owner decision 29. 11. 2026: warn, no margin.
        warns.append("groove in tension: this fit can be up to about 5 % below the FE value (unsafe side); "
                     "check with FE when the margin is small")
    rows = next((f for (a, b), f in fits if a <= hr <= b), fits[0][1] if hr < lo else fits[-1][1])
    x = 2 * h / D
    return _kt_poly(_coeffs(rows, hr), x), hr, warns


def kt_plate_hole(d: float, H: float) -> float:
    """Finite-width plate, central circular hole, tension, net-section basis (Pilkey chart 4.1 fit)."""
    x = d / H
    return 3.0 - 3.140 * x + 3.667 * x ** 2 - 1.527 * x ** 3


def kt_plate_hole_bending(d: float, H: float, t: float) -> tuple[float, list[str]]:
    """Finite-width plate, central circular hole, simple out-of-plane bending, net-section basis. Infinite plate
    (Reissner plate theory, nu = 0.3; Pilkey chart 4.82 fit) times the finite-width factor of Pilkey. Range of the fits
    0 <= d/t <= 7, d/H <= 0.3. Returns (K_t, warnings)."""
    if not (0 < d < H and t > 0):
        raise SchemaError("plate_hole bending: need 0 < d < H and t > 0")
    x, y = d / H, d / t
    if x > 0.5:
        raise SchemaError(f"plate_hole bending: d/H = {x:.3g} > 0.5 is outside the fit; give Kt")
    warns = []
    if y > 7.0:
        warns.append(f"d/t = {y:.3g} > 7: outside the range of the fit 0..7, extrapolated (thin-plate limit 1.79)")
        y = 7.0                                        # the infinite-plate fit is flat near d/t = 7; do not extrapolate it
    if x > 0.3:
        warns.append(f"d/H = {x:.3g} > 0.3: outside the range of the width factor 0..0.3, extrapolated")
    return kt_inf_plate_bending(y) * (1.0 - 1.04 * x + 1.22 * x * x), warns


def kt_inf_plate_bending(y: float) -> float:
    """Infinite plate with a circular hole in simple out-of-plane bending, y = d/t (0..7): 3 - 0.947 sqrt(y) + 0.192 y."""
    return 3.0 - 0.947 * math.sqrt(y) + 0.192 * y


def peterson_a(Rm: float) -> float:
    """Peterson characteristic length a [mm] for steels: a = 0.0254 (2070 / Rm)^1.8 (Rm in MPa)."""
    return 0.0254 * (2070.0 / Rm) ** 1.8


def neuber_sqrt_a(Rm: float, torsion: bool) -> float:
    """Neuber constant sqrt(rho') [sqrt(mm)] for steels (Shigley 9th ed., eq. 6-35a/b; Rm converted to kpsi)."""
    S = Rm / 6.894757
    if torsion:
        v = 0.190 - 2.51e-3 * S + 1.35e-5 * S ** 2 - 2.67e-8 * S ** 3
    else:
        v = 0.246 - 3.08e-3 * S + 1.51e-5 * S ** 2 - 2.67e-8 * S ** 3
    return v * math.sqrt(25.4)


UNITS = {"Kt": "-", "Kf": "-", "q": "-", "sigma_nom": "MPa", "sigma_peak": "MPa", "sigma_fatigue": "MPa", "h_over_r": "-",
         "a_peterson": "mm", "sqrt_a_neuber": "mm^0.5", "A_nom": "mm^2", "d_over_t": "-"}


@calculator("stress_concentration", "Stress concentration factor K_t, notch sensitivity q, K_f")
class StressConcentrationCalc:
    """Elastic stress concentration factor K_t of a plate with a central hole (tension or out-of-plane bending, finite
    width) or of a round bar with a shoulder fillet or a U-groove (tension, bending, torsion), from the fitted formulas of
    Peterson / Pilkey;
    notch sensitivity q (Peterson or Neuber), fatigue notch factor K_f, nominal and peak stress. A known K_t can be given."""
    geometry: str = sfield(choices=("plate_hole", "shoulder", "groove", "given"))
    load: str = sfield("tension", choices=("tension", "bending", "torsion"))
    d: float | None = sfield(None, unit="mm", min=0.0, help="hole diameter (plate) or small diameter (bar)")
    H: float | None = sfield(None, unit="mm", min=0.0, help="plate: width")
    t: float | None = sfield(None, unit="mm", min=0.0, help="plate: thickness")
    D: float | None = sfield(None, unit="mm", min=0.0, help="bar: large diameter")
    r: float | None = sfield(None, unit="mm", min=0.0, help="notch radius (fillet or groove; for q)")
    Kt: float | None = sfield(None, min=1.0, help="geometry 'given': the known K_t")
    F: float = sfield(0.0, unit="N", help="axial force (tension)")
    M: float = sfield(0.0, unit="N mm", help="bending moment (bar; plate: out-of-plane, about the axis across the width)")
    T: float = sfield(0.0, unit="N mm", help="torque (bar)")
    sigma_nom: float | None = sfield(None, unit="MPa", help="nominal stress, overrides F / M / T")
    sensitivity: str = sfield("peterson", choices=("peterson", "neuber", "given", "none"))
    Rm: float | None = sfield(None, unit="MPa", min=0.0, help="tensile strength (steel) for q")
    a: float | None = sfield(None, unit="mm", min=0.0, help="sensitivity 'given': Peterson a [mm]")

    def run(self) -> dict:
        warns, items, method = [], [], []
        res: dict = {}
        g = self.geometry
        if g == "plate_hole" and self.load == "bending":
            if self.d is None or self.H is None or self.t is None:
                raise SchemaError("plate_hole bending: give d, H and t")
            Kt, w = kt_plate_hole_bending(self.d, self.H, self.t)
            warns += w
            Z = (self.H - self.d) * self.t ** 2 / 6
            snom = self.M / Z
            res["d_over_t"] = self.d / self.t
            method += ["K_tn = [3 - 0.947 sqrt(d/t) + 0.192 d/t] [1 - 1.04 (d/H) + 1.22 (d/H)^2] (out-of-plane bending, "
                       "Pilkey; d/t > 7 taken as 7)",
                       "sigma_nom = 6 M / ((H - d) t^2) (net section, M about the axis across the width)"]
            items.append(check_item("thick plate: K_t(d/t = 0) - 3 (uniaxial surface stress, Kirsch)",
                                    kt_inf_plate_bending(0.0) - 3.0, 1e-12))
            items.append(check_item("thin plate: K_t(d/t = 7) / ((5 + 3 nu)/(3 + nu), nu = 0.3) - 1 (Kirchhoff limit)",
                                    kt_inf_plate_bending(7.0) / (5.9 / 3.3) - 1.0, 0.03))
            r = self.r if self.r is not None else self.d / 2
        elif g == "plate_hole":
            if self.load != "tension":
                raise SchemaError("plate_hole: only 'tension' and 'bending' (out of plane) have a fitted formula here")
            if self.d is None or self.H is None:
                raise SchemaError("plate_hole: give d and H")
            if not 0 < self.d < self.H:
                raise SchemaError("plate_hole: need 0 < d < H")
            Kt = kt_plate_hole(self.d, self.H)
            if self.d / self.H > 0.5:
                warns.append("d / H > 0.5: outside the usual range of the fit (not verified)")
            A = (self.H - self.d) * (self.t or 0.0)
            snom = self.F / A if A > 0 else None
            res["A_nom"] = A
            method += ["K_tn = 3 - 3.140 (d/H) + 3.667 (d/H)^2 - 1.527 (d/H)^3 (Pilkey chart 4.1)",
                       "sigma_nom = F / ((H - d) t) (net section)"]
            items.append(check_item("infinite plate: K_t(d/H -> 0) - 3", kt_plate_hole(0.0, 1.0) - 3.0, 1e-12))
            r = self.r if self.r is not None else self.d / 2
        elif g in ("shoulder", "groove"):
            if self.D is None or self.d is None or self.r is None:
                raise SchemaError(f"{g}: give D, d and r")
            Kt, hr, w = kt_bar(g, self.load, self.D, self.d, self.r)
            warns += w
            res["h_over_r"] = hr
            d = self.d
            snom = {"tension": 4 * self.F / (math.pi * d * d), "bending": 32 * self.M / (math.pi * d ** 3),
                    "torsion": 16 * self.T / (math.pi * d ** 3)}[self.load]
            method += ["K_t = C1 + C2 (2h/D) + C3 (2h/D)^2 + C4 (2h/D)^3, C_i = c_i0 + c_i1 sqrt(h/r) + c_i2 h/r, h = (D - d)/2 "
                       "(Pilkey / Roark table 17.1)",
                       "nominal stress on d: 4F/(pi d^2), 32M/(pi d^3) or tau = 16T/(pi d^3)"]
            fits = FITS[(g, self.load)]
            for ((_, b), rows), (_, nxt) in zip(fits[:-1], fits[1:]):
                items.append(check_item(f"fit table continuity at h/r = {b:g}: max relative K_t jump, 0 <= 2h/D <= 1",
                                        _range_jump(rows, nxt, b), 0.05))
            r = self.r
        else:
            if self.Kt is None:
                raise SchemaError("given: give Kt")
            Kt = self.Kt
            snom = None
            r = self.r
        if self.sigma_nom is not None:
            snom = self.sigma_nom
        res["Kt"] = Kt
        # notch sensitivity
        q = None
        tors = self.load == "torsion"
        if self.sensitivity != "none":
            if r is None:
                raise SchemaError("notch sensitivity: give r")
            if self.sensitivity == "given":
                if self.a is None:
                    raise SchemaError("sensitivity 'given': give a")
                q = 1.0 / (1.0 + self.a / r)
                method.append("q = 1 / (1 + a / r) (Peterson, a given)")
            else:
                if self.Rm is None:
                    raise SchemaError(f"sensitivity {self.sensitivity!r}: give Rm")
                if not 345 <= self.Rm <= 1725:
                    warns.append("Rm outside 345..1725 MPa (50..250 kpsi): the steel correlations are extrapolated")
                if self.sensitivity == "peterson":
                    a = peterson_a(self.Rm)
                    if tors:                # shear: a_shear = 0.6 a (Peterson / Pilkey; not verified against the book)
                        a *= 0.6
                    q = 1.0 / (1.0 + a / r)
                    res["a_peterson"] = a
                    method.append("q = 1 / (1 + a / r), a = 0.0254 (2070 / Rm)^1.8 mm (Peterson, steels)"
                                  + ("; torsion: a_shear = 0.6 a (Peterson / Pilkey, not verified)" if tors else ""))
                else:
                    sa = neuber_sqrt_a(self.Rm, tors)
                    q = 1.0 / (1.0 + sa / math.sqrt(r))
                    res["sqrt_a_neuber"] = sa
                    method.append("q = 1 / (1 + sqrt(rho') / sqrt(r)), sqrt(rho') from Rm (Neuber, Kuhn-Hardrath fit in Shigley)")
            Kf = 1.0 + q * (Kt - 1.0)
            res["q"], res["Kf"] = q, Kf
            method.append("K_f = 1 + q (K_t - 1)")
            items.append(check_item("1 <= K_f <= K_t: (K_f - 1) / (K_t - 1) - q", ((Kf - 1) / (Kt - 1) - q) if Kt > 1 else 0.0, 1e-12))
        if snom is not None:
            res["sigma_nom"] = snom
            res["sigma_peak"] = Kt * snom
            if q is not None:
                res["sigma_fatigue"] = res["Kf"] * snom
        warns.append("K_t is elastic; above yield use Neuber's rule or an elastic-plastic analysis")
        validity = {"theory": "linear elastic, fitted to photoelastic / numerical data (Peterson)",
                    "q": "steel correlations (Peterson a, Neuber constant); other metals need their own constant"}
        return {"results": res, "units": UNITS, "method": method, "validity": validity, "warnings": warns, "self_check": items}
