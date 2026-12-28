"""Straight beams in closed form: one span by Macaulay functions, continuous beam by the three-moment equation.

Numpy only. Units mm, N, MPa, N mm.

Signs: x along the beam to the right; loads POSITIVE DOWNWARDS; w = deflection, positive downwards; phi = rotation of the
section (Euler-Bernoulli phi = dw/dx); M = bending moment, positive = tension at the bottom (sagging); V = dM/dx; a
concentrated moment C is a jump of M(x) by +C; reactions positive UPWARDS; M_A, M_B, M_i = bending moment of the section at
the support (a clamp under q gives M_A = -qL^2/12). Timoshenko (shear=True): EI phi' = -M, w' = phi + V/(kappa G A).

One span: Macaulay (singularity) functions with the unknown initial values V0, M0, phi0, w0 (and the reactions of interior
supports) from the boundary conditions - a small linear system, exact closed form (Roark table 8.1). Continuous beam:
Clapeyron with EI per span, support settlements, clamped ends, overhangs; each span is then a simple span with its
support moments.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from math import factorial
from typing import Callable, Sequence

import numpy as np

from feab.analytic.checks import check_item

QUANTITIES = ("V", "M", "phi", "w")


# ------------------------------------------------------------------------------------------------ loads
@dataclass
class Force:
    """Concentrated force P [N] at x = a [mm], positive downwards."""
    P: float
    a: float


@dataclass
class Moment:
    """Concentrated moment C [N mm] at x = a (jump of M(x) by +C)."""
    C: float
    a: float


@dataclass
class Distributed:
    """Distributed load [N/mm], linear q1 at x = a -> q2 at x = b (b None = end of the beam, q2 None = q1)."""
    q1: float
    a: float = 0.0
    b: float | None = None
    q2: float | None = None


def uniform(q: float, a: float = 0.0, b: float | None = None) -> Distributed:
    return Distributed(q, a, b, q)


def triangular(q: float, a: float, b: float, peak: str = "b") -> Distributed:
    """0 -> q (peak at b) or q -> 0 (peak="a")."""
    return Distributed(0.0, a, b, q) if peak == "b" else Distributed(q, a, b, 0.0)


def stiffness(E, I=None, section=None, axis="y", shear=False, G=None, nu=0.3, A=None, A_s=None, kappa=5 / 6):
    """-> (EI, 1/(kappa G A) or 0). Bending about y (load along z) takes Iy and the shear area for V_z, about z Iz and
    V_y (`SectionProps.shear_area`: Timoshenko value where known, else Av; without one kappa A)."""
    if I is None:
        if section is None:
            raise ValueError("give the second moment of area I or a section")
        I = section.Iy if axis == "y" else section.Iz
    if E is None or E <= 0 or I <= 0:
        raise ValueError("E and I must be positive")
    if not shear:
        return E * I, 0.0
    G = E / (2 * (1 + nu)) if G is None else G
    if A_s is None:
        av = 0.0 if section is None else section.shear_area("z" if axis == "y" else "y")
        area = A if A is not None else (section.A if section is not None else None)
        A_s = av if av > 0 else (kappa * area if area else None)
    if not A_s or A_s <= 0:
        raise ValueError("shear deformation needs A_s (shear area), A (with kappa) or a section")
    return E * I, 1.0 / (G * A_s)


# ------------------------------------------------------------------------------------------------ one span
_SUP = {"free": ("V", "M"), "pinned": ("w", "M"), "fixed": ("w", "phi"), "guided": ("phi", "V")}
CASES = {"simple": ("pinned", "pinned"), "cantilever": ("fixed", "free"), "fixed": ("fixed", "fixed"),
         "propped": ("fixed", "pinned")}
_QI = {q: i for i, q in enumerate(QUANTITIES)}


def _fk(d, k, incl):
    """<d>^k / k!; k = 0 = Heaviside (incl = value 1 at d = 0, the right limit)."""
    if k < 0:
        return np.zeros_like(d)
    on = (d > 0) | (incl & (d == 0)) if k == 0 else d > 0
    return np.where(on, np.abs(d) ** k / factorial(k), 0.0)


def _clip(ld: Distributed, x0: float, x1: float, L_full: float) -> Distributed | None:
    """Distributed load cut to [x0, x1] in local coordinates (None = outside)."""
    a, b = ld.a, (L_full if ld.b is None else ld.b)
    q1 = ld.q1
    q2 = q1 if ld.q2 is None else ld.q2
    if b <= a:
        raise ValueError(f"distributed load: the end b = {b} must lie beyond the start a = {a}")
    lo, hi = max(a, x0), min(b, x1)
    if hi <= lo:
        return None

    def q(x):
        return q1 + (q2 - q1) * (x - a) / (b - a)
    return Distributed(q(lo), lo - x0, hi - x0, q(hi))


def _terms(loads, L):
    """Loads -> Macaulay terms (a, m, k): contribution m <x - a>^k / k! to M(x)."""
    t = []
    eps = 1e-9 * L
    for ld in loads:
        if isinstance(ld, (Force, Moment)) and not -eps <= ld.a <= L + eps:
            raise ValueError(f"a load at x = {ld.a:g} mm lies outside the beam (0 ... {L:g} mm)")
        if isinstance(ld, Force):
            t.append((ld.a, -ld.P, 1))
        elif isinstance(ld, Moment):
            t.append((ld.a, ld.C, 0))
        elif isinstance(ld, Distributed):
            c = _clip(ld, 0.0, L, L)
            if c is None:
                raise ValueError(f"the distributed load from x = {ld.a:g} mm lies outside the beam (0 ... {L:g} mm)")
            s = (c.q2 - c.q1) / (c.b - c.a)                    # a part beyond the ends is cut
            t += [(c.a, -c.q1, 2), (c.a, -s, 3), (c.b, c.q2, 2), (c.b, s, 3)]
        else:
            raise TypeError(f"unknown load {ld!r}")
    return t


def _contrib(x, incl, terms, EI, cs):
    """(V, M, phi, w) of the Macaulay terms; a moment (k = 0) gives no V and no shear deflection."""
    V, M, phi, w = (np.zeros_like(x) for _ in range(4))
    for a, m, k in terms:
        d = x - a
        if k > 0:
            V += m * _fk(d, k - 1, incl)
            w += cs * m * _fk(d, k, incl)
        M += m * _fk(d, k, incl)
        phi -= m * _fk(d, k + 1, incl) / EI
        w -= m * _fk(d, k + 2, incl) / EI
    return np.array([V, M, phi, w])


class Span:
    """One span of length L, constant EI: unknowns u = [V0, M0, phi0, w0, R_1 ... R_m] (state at x = 0-)."""

    def __init__(self, L, loads, EI, cs, bcs, inner=(), inner_w=()):
        self.L, self.EI, self.cs = float(L), EI, cs
        self.terms = _terms(loads, L)
        self.inner = [float(s) for s in inner]
        n = 4 + len(self.inner)
        rows, rhs = [], []
        for end, q, val in bcs:          # (end 0|1, quantity, value); left = state 0-, right = L+ (with the load at L)
            x, inc = np.array([0.0 if end == 0 else self.L]), np.array([end == 1])
            rows.append(self._basis(x, inc)[_QI[q], 0])
            rhs.append(val - self._part(x, inc)[_QI[q], 0])
        for s, ws in zip(self.inner, inner_w):
            x, inc = np.array([s]), np.array([True])
            rows.append(self._basis(x, inc)[3, 0])
            rhs.append(ws - self._part(x, inc)[3, 0])
        A = np.array(rows).reshape(len(rows), n)
        sc = np.linalg.norm(A, axis=0)                 # the columns have different units -> scale
        sc[sc == 0] = 1.0
        As = A / sc
        sr = np.linalg.norm(As, axis=1)                # and the rows (deflection against force)
        sr[sr == 0] = 1.0
        As = As / sr[:, None]
        sc2 = np.linalg.norm(As, axis=0)
        sc2[sc2 == 0] = 1.0
        As, sc = As / sc2, sc * sc2
        if len(rows) != n or np.linalg.matrix_rank(As, tol=1e-10 * np.abs(As).max()) < n:
            raise ValueError("the beam is a mechanism or its supports are unsuitable (singular boundary conditions)")
        self.u = np.linalg.solve(As, np.array(rhs) / sr) / sc

    def _part(self, x, incl):
        return _contrib(x, incl, self.terms, self.EI, self.cs)

    def _basis(self, x, incl):
        EI, cs, z, one = self.EI, self.cs, np.zeros_like(x), np.ones_like(x)
        cols = [np.array([one, x, -x ** 2 / (2 * EI), -x ** 3 / (6 * EI) + cs * x]),      # V0
                np.array([z, one, -x / EI, -x ** 2 / (2 * EI)]),                         # M0
                np.array([z, z, one, x]),                                                 # phi0
                np.array([z, z, z, one])]                                                 # w0
        cols += [_contrib(x, incl, [(s, 1.0, 1)], EI, cs) for s in self.inner]           # upward reactions
        return np.stack(cols, axis=-1)

    def eval(self, x, incl=None):
        x = np.atleast_1d(np.asarray(x, float))
        incl = np.ones(x.shape, bool) if incl is None else np.asarray(incl, bool)
        return self._part(x, incl) + self._basis(x, incl) @ self.u

    def jumps(self):
        """Positions of jumps of V or M inside the span."""
        return sorted({a for a in [a for a, m, k in self.terms if k <= 1] + self.inner if 0.0 < a < self.L})


# ------------------------------------------------------------------------------------------------ result
@dataclass
class BeamResult:
    x: np.ndarray             # points [mm] (twice at jumps: left and right limit)
    V: np.ndarray             # [N]
    M: np.ndarray             # [N mm]
    phi: np.ndarray           # [rad]
    w: np.ndarray             # [mm], positive downwards
    reactions: dict           # R_A, M_A, R_B, M_B, R_1 ... [N, N mm]
    extremes: dict            # {"w": {"max": (value, x), "min": ..., "abs": ...}, "M": ..., "V": ..., "phi": ...}
    info: dict = field(default_factory=dict)
    warnings: list = field(default_factory=list)
    at: Callable = field(default=None, repr=False)   # at(x) -> {"V", "M", "phi", "w"} (right limit)
    support_moments: dict = field(default_factory=dict)   # continuous beam: M_1 ... bending moment over each support


def _grid(L, n, jumps, extra=()):
    """Points 0 ... L + load positions; at jumps a pair (left limit incl=False, right limit incl=True)."""
    xs = np.unique(np.concatenate([np.linspace(0.0, L, max(int(n), 2)), [p for p in extra if 0 <= p <= L], jumps]))
    jx = np.array(jumps, float)
    inc = np.concatenate([np.ones(xs.shape, bool), np.zeros(jx.shape, bool)])
    xs = np.concatenate([xs, jx])
    o = np.lexsort((inc, xs))
    return xs[o], inc[o]


def _extremes(x, vals, at):
    """Extremes on the grid, refined by sampling the neighbourhood (4 rounds of 33 points); always a real value, the round-off beside
    the largest one is 0."""
    out = {}
    for qi, name in enumerate(QUANTITIES):
        y, d = vals[qi], {}
        noise = 1e-12 * float(np.abs(y).max())
        for key, sgn in (("max", 1.0), ("min", -1.0)):
            i = int(np.argmax(sgn * y))
            best = (float(y[i]), float(x[i]))
            lo, hi = x[max(i - 1, 0)], x[min(i + 1, len(x) - 1)]
            if name != "V" and hi > lo:
                for _ in range(4):
                    t = np.linspace(lo, hi, 33)
                    f = at(t)[name]
                    k = int(np.argmax(sgn * f))
                    if sgn * f[k] > sgn * best[0]:
                        best = (float(f[k]), float(t[k]))
                    lo, hi = t[max(k - 1, 0)], t[min(k + 1, 32)]
            d[key] = best if abs(best[0]) > noise else (0.0, best[1])
        d["abs"] = d["max"] if abs(d["max"][0]) >= abs(d["min"][0]) else d["min"]
        out[name] = d
    return out


def _at_fn(segments):
    """Evaluation by segments [(x0, x1, fn(x_local) -> (4, n))]."""
    def at(x):
        x = np.atleast_1d(np.asarray(x, float))
        out = np.zeros((4, x.size))
        for j, (x0, x1, fn) in enumerate(segments):
            last = j == len(segments) - 1
            m = (x >= x0) & ((x < x1) | (last & (x <= x1 + 1e-12 * max(abs(x1), 1.0))))
            if j == 0:
                m |= x < x0
            if m.any():
                out[:, m] = fn(x[m] - x0)
        if out.shape[1] == 1:
            return {k: float(out[i, 0]) for i, k in enumerate(QUANTITIES)}
        return {k: out[i] for i, k in enumerate(QUANTITIES)}
    return at


# ------------------------------------------------------------------------------------------------ 1. one span
def _settlements(left, right, inner, settlement):
    """Settlements in the order left end (if supported), interior supports, right end."""
    sup = ("pinned", "fixed")
    nsup = (left in sup) + len(inner) + (right in sup)
    dl = list(settlement) if settlement is not None else [0.0] * nsup
    if len(dl) != nsup:
        raise ValueError(f"settlement: {nsup} values are expected (supported ends and interior supports)")
    it = iter(dl)
    d_left = next(it) if left in sup else 0.0
    d_inner = [next(it) for _ in inner]
    return d_left, d_inner, (next(it) if right in sup else 0.0)


def beam(L: float, loads: Sequence = (), supports=("pinned", "pinned"), *, E: float, I: float | None = None,
         section=None, axis: str = "y", inner: Sequence[float] = (), settlement: Sequence[float] | None = None,
         shear: bool = False, G: float | None = None, nu: float = 0.3, A: float | None = None, A_s: float | None = None,
         kappa: float = 5 / 6, n: int = 201) -> BeamResult:
    """Beam of length L with constant EI under any number of Force, Moment, Distributed loads.

    supports: (left, right) of "free" | "pinned" | "fixed" | "guided" (phi = 0, V = 0), or a case of CASES.
    inner: positions of interior pinned supports [mm]. settlement: support deflections (positive down), order left end,
    interior, right end. shear: Timoshenko shear deflection (G default E/2(1+nu), A_s default: `stiffness`).
    """
    left, right = CASES[supports] if isinstance(supports, str) else supports
    if left not in _SUP or right not in _SUP:
        raise ValueError(f"unknown support type in {supports} (known: {', '.join(_SUP)})")
    EI, cs = stiffness(E, I, section, axis, shear, G, nu, A, A_s, kappa)
    inner = sorted(float(s) for s in inner)
    if any(not 0 < s < L for s in inner):
        raise ValueError("interior supports must lie inside the beam (0 < x < L)")
    d_left, d_inner, d_right = _settlements(left, right, inner, settlement)
    bcs = [(end, q, (d if q == "w" else 0.0)) for end, typ, d in ((0, left, d_left), (1, right, d_right)) for q in _SUP[typ]]
    span = Span(L, loads, EI, cs, bcs, inner, d_inner)
    x, inc = _grid(L, n, span.jumps(), [p for ld in loads for p in (getattr(ld, "a", 0), getattr(ld, "b", 0) or 0)])
    vals = span.eval(x, inc)
    at = _at_fn([(0.0, L, span.eval)])
    u, endR = span.u, span.eval([L])[:, 0]
    reac = {}
    if left in ("pinned", "fixed"):
        reac["R_A"] = float(u[0])
    if left in ("fixed", "guided"):
        reac["M_A"] = float(u[1])
    for i in range(len(inner)):
        reac[f"R_{i + 1}"] = float(u[4 + i])
    if right in ("pinned", "fixed"):
        reac["R_B"] = float(-endR[0])
    if right in ("fixed", "guided"):
        reac["M_B"] = float(endR[1])
    warn = []
    if shear and cs * EI / L ** 2 > 0.1:
        warn.append("shear deformation is significant (low slenderness): beam theory is only approximate")
    held = ("pinned", "fixed")
    sup = ([(0.0, d_left)] if left in held else []) + list(zip(inner, d_inner)) + ([(L, d_right)] if right in held else [])
    info = {"EI": EI, "GA_s": (1 / cs if cs else None), "supports": (left, right), "inner": inner, "length": L,
            "supports_x": [p for p, _ in sup], "settlement": [d for _, d in sup],
            "R_keys": [k for k in ("R_A", *[f"R_{i + 1}" for i in range(len(inner))], "R_B") if k in reac]}
    return BeamResult(x, *vals, reac, _extremes(x, vals, at), info, warn, at)


# ------------------------------------------------------------------------------------------------ 2. continuous beam
def _per(v, n, name):
    if v is None or np.isscalar(v) or not isinstance(v, (list, tuple, np.ndarray)):
        return [v] * n
    if len(v) != n:
        raise ValueError(f"{name}: {n} values are expected (one per span)")
    return list(v)


def _split_loads(loads, xs, bounds, Ltot, tol):
    """Loads to the segments (-1 = left overhang, ns = right overhang); point loads over a support go to the support."""
    ns = len(xs) - 1
    P_sup, C_sup = np.zeros(ns + 1), np.zeros(ns + 1)
    seg = {k: [] for k in range(-1, ns + 1)}
    for ld in loads:
        if isinstance(ld, (Force, Moment)):
            near = np.nonzero(np.abs(xs - ld.a) < tol)[0]
            if near.size:
                if isinstance(ld, Force):
                    P_sup[near[0]] += ld.P
                else:
                    C_sup[near[0]] += ld.C
                continue
            if not -tol <= ld.a <= Ltot + tol:
                raise ValueError(f"load outside the beam (x = {ld.a})")
            for k, (x0, x1) in zip(range(-1, ns + 1), bounds):
                if x0 - tol <= ld.a <= x1 + tol and x1 > x0:
                    seg[k].append(Force(ld.P, ld.a - x0) if isinstance(ld, Force) else Moment(ld.C, ld.a - x0))
                    break
        else:
            for k, (x0, x1) in zip(range(-1, ns + 1), bounds):
                if x1 > x0 and (c := _clip(ld, x0, x1, Ltot)) is not None:
                    seg[k].append(c)
    return seg, P_sup, C_sup


def _support_moments(Ls, EIs, seg, dl, C_sup, left, right, ML0, MRn):
    """Three-moment equation: X_i = moment to the left of support i; the moment to the right is X_i + C_i."""
    ns = len(Ls)
    th0 = []                               # end rotations of the simple spans under their loads
    for j in range(ns):
        s0 = Span(Ls[j], seg[j], EIs[j], 0.0, [(0, "w", 0), (0, "M", 0), (1, "w", 0), (1, "M", 0)])
        th0.append((float(s0.eval([0.0], [False])[2, 0]), float(s0.eval([Ls[j]])[2, 0])))
    A, b = np.zeros((ns + 1, ns + 1)), np.zeros(ns + 1)
    f = [Ls[j] / EIs[j] for j in range(ns)]
    rot = [(dl[j + 1] - dl[j]) / Ls[j] for j in range(ns)]
    for i in range(1, ns):                # continuity of the rotation over an interior support
        jl, jr = i - 1, i
        A[i, jl] += f[jl] / 6
        A[i, i] += f[jl] / 3 + f[jr] / 3
        A[i, i + 1] += f[jr] / 6
        b[i] = th0[jl][1] - th0[jr][0] + rot[jl] - rot[jr] - C_sup[jl] * f[jl] / 6 - C_sup[i] * f[jr] / 3
    if left == "fixed":
        A[0, 0], A[0, 1] = f[0] / 3, f[0] / 6
        b[0] = -th0[0][0] - rot[0] - C_sup[0] * f[0] / 3
    else:
        A[0, 0], b[0] = 1.0, ML0
    if right == "fixed":
        A[ns, ns - 1], A[ns, ns] = -f[-1] / 6, -f[-1] / 3
        b[ns] = -th0[-1][1] - rot[-1] + C_sup[ns - 1] * f[-1] / 6
    else:
        A[ns, ns], b[ns] = 1.0, MRn - C_sup[ns]
    X = np.linalg.solve(A, b)
    return X, X + C_sup


def _shifted(sp, d0, th, x_ref):
    """An overhang solved as a clamped cantilever, moved by the settlement and the rotation of its support."""
    def fn(x, incl=None):
        v = sp.eval(x, incl)
        v[2] += th
        v[3] += d0 + th * (np.atleast_1d(x) - x_ref)
        return v
    return fn


def continuous_beam(spans: Sequence[float], loads: Sequence = (), *, E, I=None, section=None, axis: str = "y",
                    left: str = "pinned", right: str = "pinned", overhang=(0.0, 0.0),
                    settlement: Sequence[float] | None = None, n: int = 101) -> BeamResult:
    """Continuous beam of n spans (three-moment equation, Euler-Bernoulli).

    E, I or section: one value or a list per span (overhangs take the EI of the adjacent span). left / right: "pinned" |
    "fixed". overhang: (left, right) [mm], only with a pinned end support. settlement: n + 1 support values [mm], positive
    down. loads in the GLOBAL x (0 = left end incl. the overhang). Reactions R_1 ... R_{n+1}; `support_moments` M_i = bending moment
    over support i (at support 1 to the right of it, otherwise to the left).
    """
    Ls = [float(s) for s in spans]
    ns = len(Ls)
    if ns < 1 or min(Ls) <= 0:
        raise ValueError("give at least one span of positive length")
    cl, cr = float(overhang[0]), float(overhang[1])
    if (cl > 0 and left == "fixed") or (cr > 0 and right == "fixed"):
        raise ValueError("an overhang cannot be combined with a fixed end support")
    if left not in ("pinned", "fixed") or right not in ("pinned", "fixed"):
        raise ValueError("end support of a continuous beam: 'pinned' or 'fixed' (a free end = an overhang)")
    Es, Is, secs = _per(E, ns, "E"), _per(I, ns, "I"), _per(section, ns, "section")
    EIs = [stiffness(Es[j], Is[j], secs[j], axis)[0] for j in range(ns)]
    xs = cl + np.concatenate([[0.0], np.cumsum(Ls)])
    Ltot = xs[-1] + cr
    dl = np.zeros(ns + 1) if settlement is None else np.asarray(settlement, float)
    if dl.shape != (ns + 1,):
        raise ValueError(f"settlement: {ns + 1} values are expected")
    bounds = [(0.0, cl)] + [(xs[j], xs[j + 1]) for j in range(ns)] + [(xs[-1], Ltot)]
    seg, P_sup, C_sup = _split_loads(loads, xs, bounds, Ltot, 1e-9 * Ltot)
    oh_l = Span(cl, seg[-1], EIs[0], 0.0, [(0, "V", 0), (0, "M", 0), (1, "w", 0), (1, "phi", 0)]) if cl > 0 else None
    oh_r = Span(cr, seg[ns], EIs[-1], 0.0, [(0, "w", 0), (0, "phi", 0), (1, "V", 0), (1, "M", 0)]) if cr > 0 else None
    ML0 = float(oh_l.eval([cl])[1, 0]) if oh_l else 0.0
    MRn = float(oh_r.eval([0.0], [False])[1, 0]) if oh_r else 0.0
    ML, MR = _support_moments(Ls, EIs, seg, dl, C_sup, left, right, ML0, MRn)
    spans_s = [Span(Ls[j], seg[j], EIs[j], 0.0, [(0, "w", dl[j]), (0, "M", MR[j]), (1, "w", dl[j + 1]),
                                                  (1, "M", ML[j + 1])]) for j in range(ns)]
    segs = []                              # (x0, x1, fn, jumps)
    if oh_l:
        segs.append((0.0, cl, _shifted(oh_l, dl[0], float(spans_s[0].eval([0.0], [False])[2, 0]), cl), oh_l.jumps()))
    segs += [(xs[j], xs[j + 1], sp.eval, sp.jumps()) for j, sp in enumerate(spans_s)]
    if oh_r:
        segs.append((xs[-1], Ltot, _shifted(oh_r, dl[-1], float(spans_s[-1].eval([Ls[-1]])[2, 0]), 0.0), oh_r.jumps()))
    xx, vv = [], []
    for x0, x1, fn, jm in segs:
        xl, inc = _grid(x1 - x0, n, jm)
        xx.append(xl + x0)
        vv.append(fn(xl, inc))
    x, vals = np.concatenate(xx), np.concatenate(vv, axis=1)
    at = _at_fn([(x0, x1, fn) for x0, x1, fn, _ in segs])
    reac = {}
    for i in range(ns + 1):                # R_i = V right - V left + force over the support
        vr = float(spans_s[i].eval([0.0], [False])[0, 0]) if i < ns else (float(oh_r.eval([0.0], [False])[0, 0]) if oh_r else 0.0)
        vl = float(spans_s[i - 1].eval([Ls[i - 1]])[0, 0]) if i > 0 else (float(oh_l.eval([cl])[0, 0]) if oh_l else 0.0)
        reac[f"R_{i + 1}"] = vr - vl + P_sup[i]
    sup_m = {f"M_{i + 1}": float(MR[0] if i == 0 else ML[i]) for i in range(ns + 1)}
    info = {"supports_x": xs.tolist(), "M_left": ML.tolist(), "M_right": MR.tolist(), "EI": EIs, "length": Ltot,
            "supports": (left, right), "settlement": dl.tolist(), "R_keys": [f"R_{i + 1}" for i in range(ns + 1)]}
    return BeamResult(x, *vals, reac, _extremes(x, vals, at), info, [], at, sup_m)


# ------------------------------------------------------------------------------------------------ self-check
def _load_resultants(loads, L):
    """Sum of the downward loads [N] and their moment about x = 0 (clockwise positive) [N mm], incl. moments C."""
    F = Mo = 0.0
    for ld in loads:
        if isinstance(ld, Force):
            F, Mo = F + ld.P, Mo + ld.P * ld.a
        elif isinstance(ld, Moment):
            Mo += ld.C
        elif (c := _clip(ld, 0.0, L, L)) is not None:
            F += 0.5 * (c.q1 + c.q2) * (c.b - c.a)
            Mo += (c.b - c.a) * (c.q1 * (2 * c.a + c.b) + c.q2 * (c.a + 2 * c.b)) / 6
    return F, Mo


def self_check(r: BeamResult, loads, tol: float = 1e-9) -> list[dict]:
    """Force and moment balance (to tol of the load scale) and the deflections at the supports re-evaluated."""
    L, xs = r.info["length"], r.info["supports_x"]
    F, Mo = _load_resultants(loads, L)
    R = [r.reactions[k] for k in r.info["R_keys"]]
    left, right = r.info["supports"]
    M_A = r.reactions.get("M_A", r.support_moments.get("M_1", 0.0)) if left in ("fixed", "guided") else 0.0
    M_B = r.reactions.get("M_B", r.support_moments.get(f"M_{len(xs)}", 0.0)) if right in ("fixed", "guided") else 0.0
    scale_F = sum(abs(ld.P) if isinstance(ld, Force) else 0.0 for ld in loads) + 1e-300
    scale_F += sum(max(abs(ld.q1), abs(ld.q2 or 0.0)) * L for ld in loads if isinstance(ld, Distributed))
    scale_M = scale_F * L + sum(abs(ld.C) for ld in loads if isinstance(ld, Moment))
    items = [check_item("(sum of reactions - sum of loads) / load scale", (sum(R) - F) / scale_F, tol),
             check_item("moment balance about x = 0 / load scale",
                        (Mo - sum(Ri * xi for Ri, xi in zip(R, xs)) + M_A - M_B) / scale_M, tol)]
    wscale = max(float(np.abs(r.w).max()), 1e-300)
    for xi, d in zip(xs, r.info["settlement"]):
        items.append(check_item(f"(w - settlement) at the support x = {xi:g} / max |w|", (r.at(xi)["w"] - d) / wscale, tol))
    for end, x_end in ((left, 0.0), (right, L)):
        if end == "fixed":
            items.append(check_item(f"phi at the clamp x = {x_end:g} * L / max |w|", r.at(x_end)["phi"] * L / wscale, tol))
    return items
