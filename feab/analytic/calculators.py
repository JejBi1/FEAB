"""Built-in calculators: section, beam, continuous_beam, curved_beam, column, arc, ring; the joint calculators (bolt_joint,
bolt_group, weld) are in `joint_calculators`."""
from __future__ import annotations

import math
from dataclasses import dataclass

from feab.analytic import beams, buckling, curved, profiles, shapes
from feab.analytic.checks import Row, check_item
from feab.analytic.registry import calculator
from feab.analytic.section import UNITS, SectionError, SectionProps, check
from feab.model.schema import SchemaError, field

SUPPORTS = ("free", "pinned", "fixed", "guided")
BEAM_UNITS = {"x": "mm", "V": "N", "M": "N mm", "phi": "rad", "w": "mm (positive down)", "R_*": "N", "M_*": "N mm"}


@dataclass
class SectionInput:
    profile: str = field("", help="EN profile name, e.g. 'IPE 200', 'CHS 60.3x4', 'L 50x5'")
    shape: str = field("", help=f"or a parametric shape: {', '.join(shapes.SHAPES)}")
    dims: dict[str, float] = field(default_factory=dict, unit="mm", help="dimensions of the shape, e.g. {'h': 200, 'b': 100}")

    def validate(self):
        if bool(self.profile) == bool(self.shape):
            raise SchemaError("section: give exactly one of 'profile' or 'shape' (with 'dims')")

    def resolve(self) -> SectionProps:
        try:
            return profiles.get(self.profile) if self.profile else shapes.parametric(self.shape, **self.dims)
        except SectionError as e:
            raise SchemaError(f"section: {e}") from None


@dataclass
class BeamLoad:
    kind: str = field(choices=("force", "moment", "distributed"), help="positive down (force, q); moment = jump of M by +C")
    value: float = field(help="force [N], moment [N mm] or q at x [N/mm]")
    x: float = field(0.0, unit="mm", help="position, or the start of a distributed load")
    end: float | None = field(None, unit="mm", help="end of a distributed load (None = end of the beam)")
    value_end: float | None = field(None, unit="N/mm", help="q at the end (None = uniform)")

    def make(self):
        if self.kind == "force":
            return beams.Force(self.value, self.x)
        if self.kind == "moment":
            return beams.Moment(self.value, self.x)
        return beams.Distributed(self.value, self.x, self.end, self.value_end)


def _stiffness_source(I, section):
    if (I is None) == (section is None):
        raise SchemaError("give exactly one of 'I' or 'section'")
    return I, (section.resolve() if section is not None else None)


def _beam_out(calc, fn, first, method: list, **kw) -> dict:
    """Run `fn(first, loads, E=, I=, section=, axis=, **kw)` (beams.beam or continuous_beam) for a beam calculator."""
    I, sec = _stiffness_source(calc.I, calc.section)
    loads = [ld.make() for ld in calc.loads]
    r = fn(first, loads, E=calc.E, I=I, section=sec, axis=calc.axis, **kw)
    ex = {q: {k: {"value": v[0], "x": v[1]} for k, v in d.items()} for q, d in r.extremes.items()}
    res = {"reactions": r.reactions, "extremes": ex, "at": [{"x": x, **r.at(x)} for x in calc.points]}
    if r.support_moments:
        res["support_moments"] = r.support_moments
    if calc.diagram:
        res["diagram"] = {"x": r.x.tolist(), **{q: getattr(r, q).tolist() for q in beams.QUANTITIES}}
    return {"results": res, "units": BEAM_UNITS, "method": method, "warnings": list(r.warnings),
            "validity": {"theory": "linear elastic, small displacements, " + ("Timoshenko" if r.info.get("GA_s") else
                                                                              "Euler-Bernoulli") + " beam"},
            "self_check": beams.self_check(r, loads)}


@calculator("section", "Section properties")
class SectionCalc(SectionInput):
    """Properties of an EN profile or a parametric shape (principal axes y strong, z weak) and its mass per length."""
    density: float = field(7.85e-9, unit="t/mm^3", min=0.0, help="for the mass per length (steel 7.85e-9)")

    def run(self) -> dict:
        p = self.resolve()
        res = {**p.to_dict(), "iy": p.iy, "iz": p.iz, "mass_per_length": p.mass_kg_per_m(self.density)}
        thin = p.shape in ("channel", "sheet_channel", "angle", "tee")
        return {"results": res, "units": {**UNITS, "iy": "mm", "iz": "mm", "mass_per_length": "kg/m"},
                "method": [p.source, "A, I, W by closed formulas or by Green integration of the outline"],
                "validity": {"warping_and_shear_centre": "thin-walled approximation" if thin else "exact / not needed",
                             "Wt": "nominal I_t / t_max" if thin or p.shape == "i" else "per the formula",
                             "shear_areas": "Av: EN 1993-1-1, 6.2.6 (resistance, eta = 1); As: elastic shear areas "
                                            "for the stiffness (Timoshenko / Cowper where known, else Av)"},
                "self_check": check(p)}


@calculator("beam", "Beam (one span, Macaulay)")
class BeamCalc:
    """One-span beam of constant EI: supports free / pinned / fixed / guided at the ends, interior pinned supports,
    settlements, point forces, moments and linear distributed loads; optional Timoshenko shear deflection."""
    length: float = field(unit="mm", min=0.0)
    E: float = field(unit="MPa", min=0.0)
    loads: list[BeamLoad] = field(default_factory=list)
    I: float | None = field(None, unit="mm^4", help="second moment of area (or give a section)")
    section: SectionInput | None = None
    axis: str = field("y", choices=("y", "z"), help="bending axis of the section (y = strong)")
    left: str = field("pinned", choices=SUPPORTS)
    right: str = field("pinned", choices=SUPPORTS)
    inner: list[float] = field(default_factory=list, unit="mm", help="interior pinned supports")
    settlement: list[float] | None = field(None, unit="mm", help="support settlements: left end, interior, right end")
    shear: bool = field(False, help="Timoshenko shear deflection")
    G: float | None = field(None, unit="MPa", help="shear modulus (default E / 2(1 + nu))")
    nu: float = field(0.3, min=0.0, max=0.5)
    A_s: float | None = field(None, unit="mm^2", help="shear area (default Av of the section)")
    points: list[float] = field(default_factory=list, unit="mm", help="positions to report V, M, phi, w at")
    diagram: bool = field(False, help="return the sampled diagrams")

    def run(self) -> dict:
        return _beam_out(self, beams.beam, self.length, ["Macaulay singularity functions, closed form (Roark table 8.1); "
                                                         "boundary conditions solved exactly"],
                         supports=(self.left, self.right), inner=self.inner, settlement=self.settlement, shear=self.shear,
                         G=self.G, nu=self.nu, A_s=self.A_s)


@calculator("continuous_beam", "Continuous beam (three-moment equation)")
class ContinuousBeamCalc:
    """Continuous beam over several spans (Clapeyron), EI per span, settlements, clamped ends, overhangs."""
    spans: list[float] = field(unit="mm")
    E: float = field(unit="MPa", min=0.0)
    loads: list[BeamLoad] = field(default_factory=list, help="positions in the global x (0 = left end with overhang)")
    I: float | list[float] | None = field(None, unit="mm^4", help="one value or one per span")
    section: SectionInput | None = None
    axis: str = field("y", choices=("y", "z"))
    left: str = field("pinned", choices=("pinned", "fixed"))
    right: str = field("pinned", choices=("pinned", "fixed"))
    overhang: tuple[float, float] = field((0.0, 0.0), unit="mm")
    settlement: list[float] | None = field(None, unit="mm", help="n + 1 support settlements")
    points: list[float] = field(default_factory=list, unit="mm")
    diagram: bool = False

    def run(self) -> dict:
        return _beam_out(self, beams.continuous_beam, self.spans, ["three-moment equation (Clapeyron), Euler-Bernoulli; "
                                                                   "spans as simple beams with the support moments"],
                         left=self.left, right=self.right, overhang=self.overhang, settlement=self.settlement)


@calculator("curved_beam", "Curved bar (Winkler-Bach)")
class CurvedBeamCalc:
    """Stress in a bar curved in its plane under M and N; the width across the radius comes from the whole outline."""
    section: SectionInput
    radial: str = field("+z", choices=tuple(curved.RADIAL), help="section axis pointing away from the centre of curvature")
    R: float | None = field(None, unit="mm", min=0.0, help="radius of the centroidal axis (or r_inner)")
    r_inner: float | None = field(None, unit="mm", min=0.0, help="radius of the inner fibre")
    M: float = field(0.0, unit="N mm", help="> 0 increases the curvature")
    N: float = field(0.0, unit="N", help="> 0 tension")

    def run(self) -> dict:
        r = curved.curved_beam(self.section.resolve(), radial=self.radial, M=self.M, N=self.N, r_inner=self.r_inner, R=self.R)
        keys = ("A", "R", "r_n", "e", "r_i", "r_o", "I", "sigma_i", "sigma_o", "sigma_i_straight", "sigma_o_straight", "K_i",
                "K_o")
        units = {"A": "mm^2", "I": "mm^4", "K_i": "-", "K_o": "-", **{k: "MPa" for k in keys if k.startswith("sigma")}}
        return {"results": {k: getattr(r, k) for k in keys}, "units": {k: units.get(k, "mm") for k in keys},
                "method": ["Winkler-Bach: sigma(r) = N/A + M (r - r_n) / (A e r), r_n = A / int dA/r",
                           "e = R Q / (A R + Q), Q = int (r - R)^2 / r dA (stable for large R)"],
                "validity": {"theory": "linear elastic, plane sections, bending in the plane of curvature"},
                "warnings": r.warnings, "self_check": r.check}


@calculator("column", "Column buckling")
class ColumnCalc:
    """Euler critical force with an effective length factor, optional Engesser shear correction, for steel the
    EN 1993-1-1 buckling resistance, and optionally the critical stress by regime (Euler / Tetmajer / short column)."""
    length: float = field(unit="mm", min=0.0)
    E: float = field(unit="MPa", min=0.0)
    I: float | None = field(None, unit="mm^4")
    section: SectionInput | None = None
    axis: str | None = field(None, choices=("y", "z"), help="bending axis of the buckling mode (None = the weaker)")
    case: str = field("pinned-pinned", choices=tuple(buckling.BETA))
    beta: float | None = field(None, min=0.0, help="effective length factor (overrides case)")
    A: float | None = field(None, unit="mm^2")
    fy: float | None = field(None, unit="MPa", min=0.0)
    curve: str | None = field(None, choices=tuple(buckling.ALPHA), help="EN 1993-1-1 buckling curve (steel only)")
    gamma_M1: float = field(1.0, min=0.0)
    N_Ed: float | None = field(None, unit="N", help="compressive design force (positive)")
    shear: bool = field(False, help="Engesser shear correction")
    G: float | None = field(None, unit="MPa")
    nu: float = field(0.3, min=0.0, max=0.5)
    A_s: float | None = field(None, unit="mm^2")
    tetmajer: str | None = field(None, choices=(*buckling.TETMAJER, "custom"),
                                 help="regimes Euler / Tetmajer / short column: a book material or 'custom' (tet_a ...)")
    tet_a: float | None = field(None, unit="MPa", help="custom: sigma_k = a - b lambda + c lambda^2")
    tet_b: float | None = field(None, unit="MPa", min=0.0)
    tet_c: float = field(0.0, unit="MPa")
    lambda_p: float | None = field(None, min=0.0, help="custom: limit slenderness of Euler (or give sigma_p)")
    sigma_p: float | None = field(None, unit="MPa", min=0.0, help="custom: proportional limit, lambda_p = pi sqrt(E / sigma_p)")
    lambda_0: float = field(0.0, min=0.0, help="custom: below it sigma_k = fy (short column)")

    def _tetmajer(self, r) -> dict | None:
        custom = (self.tet_a, self.tet_b, self.lambda_p, self.sigma_p)
        if self.tetmajer is None:
            if any(v is not None for v in custom) or self.tet_c or self.lambda_0:
                raise SchemaError("tet_a, tet_b, tet_c, lambda_p, sigma_p, lambda_0 need tetmajer = 'custom'")
            return None
        if r.slenderness is None:
            raise SchemaError("tetmajer: give A or a section (the slenderness needs the area)")
        if self.tetmajer == "custom":
            if self.tet_a is None or self.tet_b is None:
                raise SchemaError("tetmajer custom: give tet_a and tet_b")
            kw = dict(a=self.tet_a, b=self.tet_b, c=self.tet_c, lambda_p=self.lambda_p, sigma_p=self.sigma_p,
                      lambda_0=self.lambda_0, fy=self.fy)
        else:
            if any(v is not None for v in custom) or self.tet_c or self.lambda_0:
                raise SchemaError(f"tetmajer {self.tetmajer!r} is a book material: do not give tet_a ... lambda_0")
            t = buckling.TETMAJER[self.tetmajer]
            kw = dict(a=t["a"], b=t["b"], c=t["c"], lambda_p=t["lambda_p"], lambda_0=t["lambda_0"],
                      fy=self.fy if self.fy is not None else t["Re"])
        try:
            return buckling.tetmajer(r.slenderness, r.sigma_cr, E=self.E, **kw)
        except ValueError as e:
            raise SchemaError(str(e)) from None

    def run(self) -> dict:
        I, sec = _stiffness_source(self.I, self.section)
        r = buckling.euler_buckling(self.length, E=self.E, I=I, section=sec, axis=self.axis, case=self.case, beta=self.beta,
                                    A=self.A, fy=self.fy, shear=self.shear, G=self.G, nu=self.nu, A_s=self.A_s,
                                    curve=self.curve, gamma_M1=self.gamma_M1)
        keys = ("F_cr", "F_cr_euler", "beta", "L_cr", "axis", "i", "slenderness", "sigma_cr", "rel_slenderness", "chi",
                "N_b_Rd")
        units = {"F_cr": "N", "F_cr_euler": "N", "beta": "-", "L_cr": "mm", "i": "mm", "slenderness": "-",
                 "sigma_cr": "MPa", "rel_slenderness": "-", "chi": "-", "N_b_Rd": "N"}
        rows = []
        if self.N_Ed is not None:
            rows.append(Row("buckling", "N_Ed <= N_b,Rd (EN 1993-1-1, 6.3.1)", self.N_Ed, r.N_b_Rd, "N") if r.N_b_Rd else
                        Row("elastic_buckling", "N_Ed <= F_cr", self.N_Ed, r.F_cr, "N", counts=False,
                            note="elastic critical force without imperfections: not a design resistance"))
        EI = self.E * (I if I is not None else (sec.Iy if r.axis == "y" else sec.Iz))
        items = [check_item("F_cr,Euler L_cr^2 / (pi^2 E I) - 1", r.F_cr_euler * r.L_cr ** 2 / (math.pi ** 2 * EI) - 1, 1e-12)]
        if r.chi is not None and r.rel_slenderness > 0.2 and r.chi < 1:
            lam, phi = r.rel_slenderness, 0.5 * (1 + buckling.ALPHA[self.curve] * (r.rel_slenderness - 0.2) + r.rel_slenderness ** 2)
            items.append(check_item("chi^2 lam^2 - 2 Phi chi + 1 (6.49 root)", r.chi ** 2 * lam ** 2 - 2 * phi * r.chi + 1, 1e-12))
        out = {"results": {k: getattr(r, k) for k in keys}, "units": units,
               "method": ["F_cr = pi^2 E I / (beta L)^2"] + (["Engesser: F_cr / (1 + F_cr / (G A_s))"] if self.shear else [])
               + (["chi by EN 1993-1-1 (6.49), N_b,Rd = chi A fy / gamma_M1"] if r.chi is not None else []),
               "validity": r.validity, "warnings": r.warnings, "checks": rows, "self_check": items}
        t = self._tetmajer(r)
        if t is not None:
            A = self.A if self.A is not None else sec.A
            F_k = r.F_cr if t.regime == "euler" else t.sigma_k * A
            out["results"].update(regime=t.regime, sigma_k=t.sigma_k, F_k=F_k, lambda_p=t.lambda_p, lambda_0=t.lambda_0,
                                  jump_lambda_p=t.jump_lambda_p, jump_lambda_0=t.jump_lambda_0,
                                  safety=F_k / self.N_Ed if self.N_Ed else None)
            units.update(regime="", sigma_k="MPa", F_k="N", lambda_p="-", lambda_0="-", jump_lambda_p="-",
                         jump_lambda_0="-", safety="-")
            out["method"].append("regimes: lambda >= lambda_p Euler; lambda_0 <= lambda < lambda_p Tetmajer a - b lambda + "
                                 "c lambda^2 (at most fy); lambda < lambda_0 fy; F_k = sigma_k A")
            out["validity"]["tetmajer"] = (f"{self.tetmajer}: Strojnicke tabulky, 6th ed., p. 37" if self.tetmajer != "custom"
                                           else "custom coefficients")
            out["warnings"] += t.warnings
            if self.N_Ed is not None:
                rows.append(Row("critical_stress", f"N_Ed <= F_k ({t.regime})", self.N_Ed, F_k, "N", counts=False,
                                note="critical force without a safety factor (the books take k = 1.5 to 4)"))
        return out



@dataclass(kw_only=True)
class _CurvedStiffness:
    """Shared fields of the arc and ring calculators: bending stiffness and the optional axial and shear terms."""
    E: float = field(unit="MPa", min=0.0)
    I: float | None = field(None, unit="mm^4", help="second moment of area (or give a section)")
    section: SectionInput | None = None
    axis: str = field("y", choices=("y", "z"), help="bending axis of the section in the plane of the bar")
    axial: bool = field(False, help="add the axial compliance (needs A or a section)")
    shear: bool = field(False, help="add the shear compliance")
    A: float | None = field(None, unit="mm^2")
    A_s: float | None = field(None, unit="mm^2", help="shear area (default Av of the section or 5/6 A)")
    G: float | None = field(None, unit="MPa")
    nu: float = field(0.3, min=0.0, max=0.5)

    def _kw(self) -> dict:
        I, sec = _stiffness_source(self.I, self.section)
        return dict(E=self.E, I=I, section=sec, axis=self.axis, axial=self.axial, shear=self.shear, A=self.A, A_s=self.A_s,
                    G=self.G, nu=self.nu)

    def _validity(self) -> dict:
        terms = ["bending"] + (["axial"] if self.axial else []) + (["shear"] if self.shear else [])
        return {"theory": "linear elastic thin curved bar (R >> section height), " + " + ".join(terms) + " energy"}


@calculator("arc", "Circular arc cantilever (Castigliano)")
class ArcCalc(_CurvedStiffness):
    """Circular arc of radius R and angle theta, clamped at angle 0 (point (R, 0)) and running anticlockwise; at the free end
    a radial force F_r (outwards), a tangential force F_t (towards increasing angle) and a moment M (anticlockwise)."""
    R: float = field(unit="mm", min=0.0, help="radius of the centroidal axis")
    theta: float = field(unit="deg", min=0.0, max=360.0, help="angle of the arc")
    Fr: float = field(0.0, unit="N")
    Ft: float = field(0.0, unit="N")
    M: float = field(0.0, unit="N mm")

    def run(self) -> dict:
        a = curved.arc_cantilever(self.R, math.radians(self.theta), Fr=self.Fr, Ft=self.Ft, M=self.M, **self._kw())
        keys = ("u_r", "u_t", "rot", "ux", "uy", "M_fixed", "M_absmax")
        units = {"rot": "rad", "M_fixed": "N mm", "M_absmax": "N mm", "compliance": "mm/N, 1/N, rad/(N mm)"}
        C = a.compliance
        return {"results": {**{k: getattr(a, k) for k in keys}, "compliance": C},
                "units": {k: units.get(k, "mm") for k in (*keys, "compliance")},
                "method": ["Castigliano: u_i = sum_j C_ij P_j, C_ij = int (m_i m_j / EI + n_i n_j / EA + v_i v_j / GA_s) ds",
                           "Gauss-Legendre quadrature (exact for the trigonometric integrand)"],
                "validity": self._validity(),
                "self_check": [check_item("compliance asymmetry max|C - C^T| / max|C| (Maxwell)",
                                          float(abs(C - C.T).max() / abs(C).max()), 1e-12)]}


@calculator("ring", "Ring pinched by two forces (Castigliano)")
class RingCalc(_CurvedStiffness):
    """Closed thin ring of mid-line radius R pinched by two opposite forces F (Roark table 9.2, case 1)."""
    R: float = field(unit="mm", min=0.0, help="radius of the mid-line")
    F: float = field(unit="N", help="> 0 pinches (presses the ring together)")

    def run(self) -> dict:
        kw = self._kw()
        r = curved.ring_pinch(self.F, self.R, **kw)
        keys = ("dD_load", "dD_perp", "M_load", "M_side", "N_side")
        units = {"dD_load": "mm", "dD_perp": "mm", "M_load": "N mm", "M_side": "N mm", "N_side": "N"}
        items = []
        if not (self.axial or self.shear):
            EI = self.E * (kw["I"] if kw["I"] is not None else getattr(kw["section"], "I" + self.axis))
            c = self.F * self.R ** 3 / EI
            items = [check_item("dD_load / (-(pi/4 - 2/pi) F R^3 / EI) - 1", r.dD_load / (-(math.pi / 4 - 2 / math.pi) * c) - 1, 1e-10),
                     check_item("M_load / (-F R / pi) - 1", r.M_load / (-self.F * self.R / math.pi) - 1, 1e-10)]
        items.append(check_item("(M_side - M_load - F R / 2) / (F R)", (r.M_side - r.M_load - self.F * self.R / 2) / (self.F * self.R), 1e-12))
        return {"results": {k: getattr(r, k) for k in keys}, "units": units,
                "method": ["Castigliano on a quarter; the moment at the force from zero rotation on the symmetry axis",
                           "M > 0 increases the curvature; dD < 0 = the diameter shortens"],
                "validity": self._validity(), "self_check": items}


from feab.analytic import joint_calculators  # noqa: E402,F401  (registers bolt_joint, bolt_group, weld)
from feab.analytic import frequencies, plate_buckling, shell_buckling, torsion  # noqa: E402,F401  (stability, vibration, torsion)
from feab.analytic import plates, thermal_stress, vessels  # noqa: E402,F401  (plate, pressure_cylinder, press_fit, rotating_disc, thermal_mismatch)
from feab.analytic import bonded, contact, impact, notch, springs  # noqa: E402,F401  (stress_concentration, hertz_contact, helical_spring, impact, bonded_lap)
from feab.analytic import convection, machine, printing  # noqa: E402,F401  (convection, snap_fit, friction, damping, drop, fdm_print)
