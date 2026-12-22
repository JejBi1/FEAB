"""Thin elastic plates (Kirchhoff): the calculator `plate`.

- Circular and annular plates: the exact axisymmetric solution w = A + B rho^2 + C ln rho + K rho^2 ln rho + q a^4 rho^4 /
  (64 D) (rho = r / a) per radial segment, joined at the load radii (w, slope, M_r continuous, the shear jumps by the ring
  load) and fitted to the edge conditions; any mix of uniform pressure on radial bands, ring loads and a central force.
- Rectangular plate, simply supported on all edges: the Navier double sine series (uniform pressure, a rectangular patch
  or a point force at any position).
- Rectangular plate, clamped on all edges, uniform pressure: the Ritz method with clamped polynomial functions
  x^2 (a - x)^2 y^2 (b - y)^2 P_i P_j; checked against the table of Timoshenko and Woinowsky-Krieger.

Units mm, N, MPa. w > 0 in the direction of the load (q > 0). Moments per unit length [N mm / mm]; sigma = 6 M / t^2 at
the surface (tension on the side away from the load for a positive moment).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from feab.analytic.checks import check_item
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError, field

EDGES = ("clamped", "simply_supported", "free", "guided")
HELD = ("clamped", "simply_supported")

# Timoshenko & Woinowsky-Krieger, Theory of Plates and Shells, 2nd ed. 1959, table 8 (simply supported, uniform load,
# nu = 0.3): b/a -> (alpha: w_max = alpha q a^4 / D, beta: M_x,max = beta q a^2, delta: edge reaction at the middle of
# the long edge V = delta q a, n: corner force R = n q a^2 (None = not used)); a = the shorter side
SS_TABLE = {1.0: (0.00406, 0.0479, 0.420, 0.065), 1.5: (0.00772, 0.0812, None, None), 2.0: (0.01013, 0.1017, None, None)}
# the same book, table 35 (clamped, uniform load, nu = 0.3): b/a -> (w_max / (q a^4 / D), M_x at the middle of the long
# edge x = 0 / (q a^2), M_x at the centre / (q a^2)); the square row by the accurate series of Taylor & Govindjee 2004
CLAMPED_TABLE = {1.0: (0.00126532, -0.0513338, 0.0229051), 1.5: (0.00220, -0.0757, 0.0368), 2.0: (0.00254, -0.0829, 0.0412)}
# Leissa, Vibration of Plates, NASA SP-160, 1969: lambda^2 = omega a^2 sqrt(rho t / D) of the fundamental mode
LEISSA = {"circle_clamped": 10.2158, "square_clamped": 35.99}
VALIDITY = {"theory": "linear elastic thin plate, small deflection (w << t), no shear deformation"}


@dataclass
class RingLoad:
    radius: float = field(unit="mm", min=0.0, help="radius of the ring")
    F: float = field(unit="N", help="total force of the ring (positive = with the pressure)")


def rigidity(E, t, nu):
    return E * t ** 3 / (12 * (1 - nu ** 2))


# ------------------------------------------------------------------------------------------------ circular plates

class CircularPlate:
    """Exact axisymmetric solution. Segments between the break radii; unknowns (A, B, C, K) per segment."""

    def __init__(self, a, t, E, nu, r_i=0.0, outer="clamped", inner="free", bands=(), rings=(), P=0.0):
        if not 0 <= r_i < a:
            raise SchemaError(f"radii: need 0 <= r_i < a, got r_i = {r_i}, a = {a}")
        self.a, self.t, self.E, self.nu, self.r_i = a, t, E, nu, r_i
        self.D = rigidity(E, t, nu)
        self.outer, self.inner, self.P = outer, inner if r_i > 0 else "centre", P
        if r_i > 0 and P:
            raise SchemaError("central force: only on a solid plate (use a ring load at the inner edge)")
        if outer not in HELD and self.inner not in HELD:
            raise SchemaError("the plate needs a held edge: make the outer or the inner edge clamped or simply_supported")
        self.bands = [(max(r1, r_i), min(r2, a), q) for r1, r2, q in bands if min(r2, a) > max(r1, r_i)]
        cuts = {r_i, a} | {r for b in self.bands for r in b[:2]} | {r for r, _ in rings}
        for r, _ in rings:
            if not r_i <= r <= a:
                raise SchemaError(f"ring load at r = {r} lies outside the plate ({r_i} ... {a})")
        self.cuts = np.array(sorted(cuts)) / a                  # break radii rho
        self.n = len(self.cuts) - 1
        self.q = np.array([sum(q for r1, r2, q in self.bands if r1 / a <= 0.5 * (lo + hi) <= r2 / a)
                           for lo, hi in zip(self.cuts[:-1], self.cuts[1:])])
        self.rings = {}
        for r, F in rings:
            self.rings[r / a] = self.rings.get(r / a, 0.0) + F
        self._solve()

    # --- basis: value of (w, theta, M_r, M_t, V) as a row over (A, B, C, K) plus the particular part, at rho in segment k
    def _rows(self, rho, k):
        a, D, nu, q = self.a, self.D, self.nu, self.q[k]
        lr = math.log(rho) if rho > 0 else 0.0
        irho = 1.0 / rho if rho > 0 else 0.0
        w = np.array([1.0, rho ** 2, lr, rho ** 2 * lr]), q * a ** 4 * rho ** 4 / (64 * D)
        th = np.array([0.0, 2 * rho, irho, 2 * rho * lr + rho]) / a, q * a ** 3 * rho ** 3 / (16 * D)
        d2 = np.array([0.0, 2.0, -irho ** 2, 2 * lr + 3]) / a ** 2, 3 * q * a ** 2 * rho ** 2 / (16 * D)
        d1r = np.array([0.0, 2.0, irho ** 2, 2 * lr + 1]) / a ** 2, q * a ** 2 * rho ** 2 / (16 * D)
        Mr = -D * (d2[0] + nu * d1r[0]), -D * (d2[1] + nu * d1r[1])
        Mt = -D * (d1r[0] + nu * d2[0]), -D * (d1r[1] + nu * d2[1])
        V = np.array([0.0, 0.0, 0.0, -8 * math.pi * D / a ** 2]), -math.pi * q * a ** 2 * rho ** 2
        return {"w": w, "theta": th, "M_r": Mr, "M_t": Mt, "V": V}

    def _solve(self):
        n = self.n
        Am, rhs, eq = np.zeros((4 * n, 4 * n)), np.zeros(4 * n), 0

        def put(k, rho, q, value=0.0, sign=1.0):
            nonlocal eq
            row, part = self._rows(rho, k)[q]
            Am[eq, 4 * k:4 * k + 4] += sign * row
            rhs[eq] += value - sign * part

        def edge(kind, k, rho, side):
            nonlocal eq
            F = self.rings.get(rho, 0.0)
            vfree = -F if side == "inner" else F
            conds = {"clamped": (("w", 0.0), ("theta", 0.0)), "simply_supported": (("w", 0.0), ("M_r", 0.0)),
                     "free": (("M_r", 0.0), ("V", vfree)), "guided": (("theta", 0.0), ("V", vfree))}[kind]
            for qn, v in conds:
                put(k, rho, qn, v)
                eq += 1

        if self.inner == "centre":
            Am[eq, 2] = 1.0                                       # no ln rho term
            eq += 1
            Am[eq, 3], rhs[eq] = 1.0, self.P * self.a ** 2 / (8 * math.pi * self.D)   # V(0) = -P
            eq += 1
        else:
            edge(self.inner, 0, self.cuts[0], "inner")
        for k in range(n - 1):
            rho = self.cuts[k + 1]
            for qn in ("w", "theta", "M_r"):
                put(k + 1, rho, qn)
                put(k, rho, qn, sign=-1.0)
                eq += 1
            put(k + 1, rho, "V", -self.rings.get(rho, 0.0))
            put(k, rho, "V", sign=-1.0)
            eq += 1
        edge(self.outer, n - 1, self.cuts[-1], "outer")
        self.c = np.linalg.solve(Am, rhs).reshape(n, 4)
        self.cond = float(np.linalg.cond(Am))

    def segment(self, rho):
        return int(min(max(np.searchsorted(self.cuts, rho, side="right") - 1, 0), self.n - 1))

    def at(self, r: float, k: int | None = None) -> dict:
        rho = r / self.a
        k = self.segment(rho) if k is None else k
        return {q: float(row @ self.c[k] + part) for q, (row, part) in self._rows(rho, k).items()}

    def reactions(self) -> dict:
        """Upward edge reactions (total force) and the edge moments of the held edges."""
        out = {}
        o = self.at(self.a, self.n - 1)
        if self.outer in HELD:
            out["outer"] = {"R": -o["V"] + self.rings.get(1.0, 0.0), "M_r": o["M_r"], "theta": o["theta"]}
        if self.inner in HELD:
            i = self.at(self.r_i, 0)
            out["inner"] = {"R": i["V"] + self.rings.get(self.r_i / self.a, 0.0), "M_r": i["M_r"], "theta": i["theta"]}
        return out

    def total_load(self) -> float:
        return sum(math.pi * q * (r2 ** 2 - r1 ** 2) for r1, r2, q in self.bands) + sum(self.rings.values()) + self.P


def circular_closed_forms(a, D, nu, q, P, outer) -> dict:
    """Textbook formulas for a solid plate under full uniform pressure or a central force (Timoshenko & W.-K. ch. 3)."""
    if outer == "clamped":
        return {"w_q": q * a ** 4 / (64 * D), "M_edge_q": -q * a ** 2 / 8, "M_centre_q": (1 + nu) * q * a ** 2 / 16,
                "w_P": P * a ** 2 / (16 * math.pi * D)}
    return {"w_q": (5 + nu) * q * a ** 4 / (64 * (1 + nu) * D), "M_centre_q": (3 + nu) * q * a ** 2 / 16,
            "w_P": (3 + nu) * P * a ** 2 / (16 * math.pi * (1 + nu) * D)}


def circular_lambda2(edge: str, nu: float) -> float:
    """Fundamental lambda^2 of a solid circular plate from the characteristic equation (Leissa 1969, ch. 2), by the
    root search of the natural-frequency calculator (`frequencies.circular_plate`)."""
    from feab.analytic.frequencies import circular_plate
    return circular_plate(1, edge, nu)[0]["lam"] ** 2


# ------------------------------------------------------------------------------------------------ rectangular plates

def navier(a, b, D, nu, q=0.0, P=0.0, x0=None, y0=None, u=0.0, v=0.0, N=None):
    """Navier coefficients W_mn (m, n = 1..N) of a simply supported plate: uniform q plus a patch / point force P."""
    x0 = a / 2 if x0 is None else x0
    y0 = b / 2 if y0 is None else y0
    if N is None:
        N = 200 if not P or (u > 0 and v > 0 and min(u / a, v / b) > 0.1) else min(1000, int(20 / max(min(u / a, v / b), 0.02)))
    m = np.arange(1, N + 1)
    al, be = m * math.pi / a, m * math.pi / b
    qmn = np.zeros((N, N))
    if q:
        odd = (m % 2).astype(float)
        qmn += 16 * q / (math.pi ** 2 * np.outer(m, m)) * np.outer(odd, odd)
    if P:
        fx = np.sin(al * x0) * (np.sin(al * u / 2) / (al * u / 2) if u > 0 else 1.0)
        fy = np.sin(be * y0) * (np.sin(be * v / 2) / (be * v / 2) if v > 0 else 1.0)
        qmn += 4 * P / (a * b) * np.outer(fx, fy)
    W = qmn / (D * (al[:, None] ** 2 + be[None, :] ** 2) ** 2)
    return W, al, be


def navier_fields(W, al, be, D, nu, x, y):
    sx, sy = np.sin(np.outer(al, x)), np.sin(np.outer(be, y))
    cx, cy = np.cos(np.outer(al, x)), np.cos(np.outer(be, y))
    w = sx.T @ W @ sy
    Mx = D * (sx.T @ (W * (al[:, None] ** 2 + nu * be[None, :] ** 2)) @ sy)
    My = D * (sx.T @ (W * (be[None, :] ** 2 + nu * al[:, None] ** 2)) @ sy)
    Mxy = -D * (1 - nu) * (cx.T @ (W * np.outer(al, be)) @ cy)
    return w, Mx, My, Mxy


def navier_reactions(W, al, be, D, nu, a, b):
    """Total upward edge reactions (Kirchhoff shear) and the four corner forces (positive = the corner must be held down)."""
    N = len(al)
    sgn = (-1.0) ** np.arange(1, N + 1)
    Ix = (1 - sgn) / al                                            # int_0^a sin(alpha x) dx
    Iy = (1 - sgn) / be
    kx = W * al[:, None] * (al[:, None] ** 2 + (2 - nu) * be[None, :] ** 2)
    ky = W * be[None, :] * (be[None, :] ** 2 + (2 - nu) * al[:, None] ** 2)
    edges = D * (np.sum(kx * (1 - sgn)[:, None] * Iy[None, :]) + np.sum(ky * (1 - sgn)[None, :] * Ix[:, None]))
    mid = {"x=0": D * np.sum(kx * np.sin(be * b / 2)[None, :]), "x=a": D * np.sum(kx * (-sgn)[:, None] * np.sin(be * b / 2)[None, :]),
           "y=0": D * np.sum(ky * np.sin(al * a / 2)[:, None]), "y=b": D * np.sum(ky * (-sgn)[None, :] * np.sin(al * a / 2)[:, None])}
    wxy = W * np.outer(al, be)
    c = 2 * D * (1 - nu)
    corners = {"(0,0)": c * wxy.sum(), "(a,0)": -c * (wxy * sgn[:, None]).sum(), "(0,b)": -c * (wxy * sgn[None, :]).sum(),
               "(a,b)": c * (wxy * np.outer(sgn, sgn)).sum()}
    return edges, corners, mid


def _legendre_bubble(p: int):
    """1D functions s^2 (1 - s)^2 P_i(2 s - 1), i = 0..p-1, on s in [0, 1], as numpy polynomials."""
    from numpy.polynomial import Polynomial as Poly
    from numpy.polynomial import legendre as L
    bub = Poly([0, 0, 1]) * Poly([1, -1]) ** 2
    out = []
    for i in range(p):
        c = np.zeros(i + 1)
        c[i] = 1.0
        Pi = Poly(L.leg2poly(c))(Poly([-1, 2]))
        out.append(bub * Pi)
    return out


def clamped_ritz(a, b, D, nu, q, p=12, rho_t=None):
    """Ritz solution of a clamped rectangle under uniform q (even functions only: the load is symmetric)."""
    f = _legendre_bubble(p)[::2]                                  # even about the middle
    s, wq = np.polynomial.legendre.leggauss(40)
    s, wq = 0.5 * (s + 1), 0.5 * wq
    F = [np.array([g.deriv(d)(s) if d else g(s) for g in f]) for d in (0, 1, 2)]
    I = {(i, j): (F[i] * wq) @ F[j].T for i in range(3) for j in range(3)}   # int f_i^(d1) f_k^(d2) ds
    n = len(f)
    K = D * a * b * (np.kron(I[2, 2], I[0, 0]) / a ** 4 + (np.kron(I[2, 0], I[0, 2]) + np.kron(I[0, 2], I[2, 0])) / (a * b) ** 2
                     + np.kron(I[0, 0], I[2, 2]) / b ** 4)          # the Gauss-curvature term is zero for clamped edges
    load = q * a * b * np.kron(F[0] @ wq, F[0] @ wq)
    c = np.linalg.solve(K, load)
    lam2 = None
    if rho_t is not None:
        from scipy.linalg import eigh
        Mm = rho_t * a * b * np.kron(I[0, 0], I[0, 0])
        om2 = eigh(K, Mm, eigvals_only=True)[0]
        lam2 = math.sqrt(om2) * a ** 2 * math.sqrt(rho_t / D)

    def field_at(x, y):
        sx, sy = x / a, y / b
        g = [np.array([h.deriv(d)(sx) if d else h(sx) for h in f]) for d in (0, 1, 2)]
        k = [np.array([h.deriv(d)(sy) if d else h(sy) for h in f]) for d in (0, 1, 2)]
        cc = c.reshape(n, n)
        w = g[0] @ cc @ k[0]
        wxx = g[2] @ cc @ k[0] / a ** 2
        wyy = g[0] @ cc @ k[2] / b ** 2
        return float(w), float(-D * (wxx + nu * wyy)), float(-D * (wyy + nu * wxx))

    return field_at, lam2, n * n


# ------------------------------------------------------------------------------------------------ calculator

@calculator("plate", "Plate bending (circular, annular, rectangular)")
class PlateCalc:
    """Thin plate (Kirchhoff) of constant thickness. Circular / annular: any edge pair (clamped, simply_supported, free,
    guided), uniform pressure on a radial band, ring loads, a central force. Rectangular: simply supported on all edges
    (Navier series: uniform pressure, a patch or a point force) or clamped on all edges (uniform pressure, Ritz).
    Outputs w_max, the moments, sigma_max with its place, the reactions and optionally the first natural frequency."""
    t: float = field(unit="mm", min=0.0, help="thickness")
    E: float = field(unit="MPa", min=0.0)
    a: float = field(unit="mm", min=0.0, help="outer radius (circular) or side along x (rectangular)")
    shape: str = field("circular", choices=("circular", "rectangular"))
    nu: float = field(0.3, min=0.0, max=0.5)
    edge: str = field("clamped", choices=EDGES, help="outer edge (circular) or all four edges (rectangular: clamped / "
                                                     "simply_supported)")
    q: float = field(0.0, unit="MPa", help="uniform pressure")
    b: float | None = field(None, unit="mm", min=0.0, help="side along y (rectangular)")
    r_i: float = field(0.0, unit="mm", min=0.0, help="inner radius of an annular plate (0 = solid)")
    inner_edge: str = field("free", choices=EDGES, help="inner edge of an annular plate")
    q_from: float = field(0.0, unit="mm", min=0.0, help="circular: the pressure acts from this radius ...")
    q_to: float | None = field(None, unit="mm", min=0.0, help="... to this radius (None = the outer edge)")
    rings: list[RingLoad] = field(default_factory=list, help="circular: ring loads (total force per ring)")
    P: float = field(0.0, unit="N", help="central force (circular, solid) or patch / point force (rectangular)")
    load_radius: float = field(0.0, unit="mm", min=0.0, help="circular: radius of the circle the central force acts on "
                                                              "(0 = point)")
    x0: float | None = field(None, unit="mm", help="rectangular: centre of the patch (None = middle of the plate)")
    y0: float | None = field(None, unit="mm")
    u: float = field(0.0, unit="mm", min=0.0, help="rectangular: patch size along x (0 = point force)")
    v: float = field(0.0, unit="mm", min=0.0, help="rectangular: patch size along y (0 = point force)")
    rho: float | None = field(None, unit="t/mm^3", min=0.0, help="density for the first natural frequency (None = skip)")
    points: int = field(41, min=3, help="radii (circular) or points per side (rectangular) in the returned profile")

    def run(self) -> dict:
        if self.shape == "circular":
            return self._circular()
        return self._rectangular()

    # ------------------------------------------------------------------ circular
    def _circular(self) -> dict:
        a, t, nu = self.a, self.t, self.nu
        if self.b is not None or self.u or self.v or self.x0 is not None or self.y0 is not None:
            raise SchemaError("b, u, v, x0, y0 are for a rectangular plate")
        bands = []
        if self.q:
            bands.append((self.q_from, a if self.q_to is None else self.q_to, self.q))
        other = list(bands)                                       # the loads except the central force
        P_pt, r0 = self.P, self.load_radius
        if P_pt and r0 > 0:
            if self.r_i > 0:
                raise SchemaError("central force: only on a solid plate")
            bands.append((0.0, r0, P_pt / (math.pi * r0 ** 2)))
            P_pt = 0.0
        rings = [(g.radius, g.F) for g in self.rings]
        pl = CircularPlate(a, t, self.E, nu, self.r_i, self.edge, self.inner_edge, bands, rings, P_pt)
        warns, checks = [], []
        lo = self.r_i if self.r_i > 0 else 0.0
        r = np.unique(np.concatenate([np.linspace(lo, a, max(self.points, 3)), pl.cuts * a]))
        if self.r_i == 0 and P_pt:
            r = r[r > 0]                                          # the point force: M is singular at r = 0
        vals = [pl.at(x) for x in r]
        w = np.array([v["w"] for v in vals])
        Mr, Mt = np.array([v["M_r"] for v in vals]), np.array([v["M_t"] for v in vals])
        sig_r, sig_t = 6 * Mr / t ** 2, 6 * Mt / t ** 2
        pe = None
        if self.r_i == 0 and self.P and (P_pt or r0 < 0.5 * t):   # concentrated: the stress by the equivalent radius, so it
            r_eq = math.sqrt(1.6 * r0 ** 2 + t ** 2) - 0.675 * t  # does not depend on the nearest output point
            pe = CircularPlate(a, t, self.E, nu, 0.0, self.edge, self.inner_edge,
                               other + [(0.0, r_eq, self.P / (math.pi * r_eq ** 2))], rings, 0.0)
            for i in np.flatnonzero(r < r_eq):
                at = pe.at(r[i])
                sig_r[i], sig_t[i] = 6 * at["M_r"] / t ** 2, 6 * at["M_t"] / t ** 2
        iw = int(np.argmax(np.abs(w)))
        sabs = np.maximum(np.abs(sig_r), np.abs(sig_t))
        js = int(np.argmax(sabs))
        res = {"D": pl.D, "r": r, "w": w, "M_r": Mr, "M_t": Mt, "w_max": float(w[iw]), "r_w_max": float(r[iw]),
               "sigma_max": float(sig_r[js] if abs(sig_r[js]) >= abs(sig_t[js]) else sig_t[js]),
               "sigma_max_component": "radial" if abs(sig_r[js]) >= abs(sig_t[js]) else "tangential",
               "r_sigma_max": float(r[js]), "sigma_vm_max": float(np.max(np.sqrt(sig_r ** 2 - sig_r * sig_t + sig_t ** 2))),
               "reactions": pl.reactions(), "total_load": pl.total_load()}
        if self.r_i == 0 and P_pt and abs(pl.at(0.0)["w"]) >= abs(res["w_max"]):    # w is finite under the point force
            res["w_max"], res["r_w_max"] = pl.at(0.0)["w"], 0.0
        for side, rx in res["reactions"].items():
            rad = a if side == "outer" else self.r_i
            rx["R_per_length"] = rx["R"] / (2 * math.pi * rad) if rad > 0 else None
        if pe is not None:
            c0 = pe.at(0.0)
            res["sigma_centre_equivalent_radius"] = 6 * c0["M_r"] / t ** 2
            res["equivalent_radius"] = r_eq
            if 6 * abs(c0["M_r"]) / t ** 2 > abs(res["sigma_max"]):
                res.update(sigma_max=6 * c0["M_r"] / t ** 2, sigma_max_component="radial = tangential", r_sigma_max=0.0)
            res["sigma_vm_max"] = max(res["sigma_vm_max"], 6 * abs(c0["M_r"]) / t ** 2)   # M_r = M_t at the centre
            warns.append("concentrated central force: the centre stress uses the equivalent radius r'_o = sqrt(1.6 r_o^2 + "
                         "t^2) - 0.675 t (Roark)")
        R = sum(rx["R"] for rx in res["reactions"].values())
        checks.append(check_item("(sum of reactions - total load) / total load", (R - pl.total_load()) / max(abs(pl.total_load()), 1e-30), 1e-9))
        # equilibrium of a plate element, by central differences (independent of the solve): d(r M_r)/dr - M_t = r Q_r
        h = 1e-6 * a
        Mscale = max(np.abs(Mr).max(), np.abs(Mt).max(), 1e-30)
        bad = 0.0
        for k in range(pl.n):
            lo_k, hi_k = pl.cuts[k] * a, pl.cuts[k + 1] * a
            for x in np.linspace(lo_k, hi_k, 5)[1:-1]:
                if x < 1e-3 * a:
                    continue
                p1, p0, m = pl.at(x + h, k), pl.at(x - h, k), pl.at(x, k)
                lhs = ((x + h) * p1["M_r"] - (x - h) * p0["M_r"]) / (2 * h) - m["M_t"]
                bad = max(bad, abs(lhs - m["V"] / (2 * math.pi)) / Mscale)
        checks.append(check_item("element equilibrium max|d(r M_r)/dr - M_t - r Q_r| / max|M|", bad, 1e-5))
        single = (self.r_i == 0 and self.edge in HELD and not rings and
                  ((self.q and self.q_from == 0 and self.q_to in (None, a) and not self.P) or (self.P and not self.q and r0 == 0)))
        if single:
            cf = circular_closed_forms(a, pl.D, nu, self.q, self.P, self.edge)
            if self.q:
                checks.append(check_item("w(0) / closed form - 1 (Timoshenko & W.-K. ch. 3)", pl.at(0.0)["w"] / cf["w_q"] - 1, 1e-9))
                checks.append(check_item("M_r(0) / closed form - 1", pl.at(0.0)["M_r"] / cf["M_centre_q"] - 1, 1e-9))
                if self.edge == "clamped":
                    checks.append(check_item("M_r(a) / (-q a^2 / 8) - 1", pl.at(a)["M_r"] / cf["M_edge_q"] - 1, 1e-9))
            else:
                checks.append(check_item("w(0) / closed form - 1 (point force)", pl.at(1e-12 * a)["w"] / cf["w_P"] - 1, 1e-9))
        if self.rho is not None:
            if self.r_i > 0 or self.edge not in HELD:
                warns.append("natural frequency: only for a solid clamped or simply supported circular plate")
            else:
                lam2 = circular_lambda2(self.edge, nu)
                res["lambda2"] = lam2
                res["f1"] = lam2 / (2 * math.pi * a ** 2) * math.sqrt(pl.D / (self.rho * t))
                if self.edge == "clamped":
                    checks.append(check_item("lambda^2 / 10.2158 - 1 (Leissa)", lam2 / LEISSA["circle_clamped"] - 1, 5e-5))
        if pl.cond > 1e12:
            warns.append(f"ill-conditioned segment system (cond {pl.cond:.1e})")
        self._common_warnings(res["w_max"], 2 * a, warns)
        units = {"D": "N mm", "r": "mm", "w*": "mm", "M_*": "N mm / mm", "sigma_*": "MPa", "R": "N", "R_per_length": "N/mm",
                 "theta": "rad", "total_load": "N", "f1": "Hz", "lambda2": "-", "equivalent_radius": "mm"}
        return {"results": res, "units": units,
                "method": ["Kirchhoff plate, axisymmetric: w = A + B rho^2 + C ln rho + K rho^2 ln rho + q a^4 rho^4 / (64 D) "
                           "per segment; w, slope, M_r continuous, 2 pi r Q_r jumps by the ring force",
                           "M_r = -D (w'' + nu w' / r), M_t = -D (w' / r + nu w''), sigma = 6 M / t^2",
                           "f1 = lambda^2 / (2 pi a^2) sqrt(D / (rho t)), lambda from the Bessel characteristic equation"],
                "validity": VALIDITY, "warnings": warns, "self_check": checks}

    # ------------------------------------------------------------------ rectangular
    def _rectangular(self) -> dict:
        if self.b is None:
            raise SchemaError("rectangular plate: give b")
        if self.r_i or self.rings or self.load_radius or self.q_from or self.q_to is not None:
            raise SchemaError("r_i, rings, load_radius, q_from, q_to are for a circular plate")
        a, b, t, nu = self.a, self.b, self.t, self.nu
        D = rigidity(self.E, t, nu)
        warns, checks = [], []
        if self.edge == "simply_supported":
            res = self._navier(a, b, t, D, nu, warns, checks)
        elif self.edge == "clamped":
            if self.P:
                raise SchemaError("clamped rectangular plate: only the uniform pressure q")
            res = self._clamped(a, b, t, D, nu, warns, checks)
        else:
            raise SchemaError("rectangular plate: edge must be clamped or simply_supported (on all four edges)")
        self._common_warnings(res["w_max"], min(a, b), warns)
        units = {"D": "N mm", "w*": "mm", "M_*": "N mm / mm", "sigma_*": "MPa", "*_reaction": "N", "corner_forces": "N",
                 "x*": "mm", "y*": "mm", "f1": "Hz", "lambda2": "-"}
        method = (["Navier: w = sum W_mn sin(m pi x / a) sin(n pi y / b), W_mn = q_mn / (pi^4 D ((m/a)^2 + (n/b)^2)^2)",
                   "edge reactions V = Q + dM_xy/ds (2000 terms), corner forces 2 M_xy"] if self.edge == "simply_supported" else
                  ["Ritz: w = x^2 (a - x)^2 y^2 (b - y)^2 sum c_ij P_i P_j (even Legendre polynomials), energy "
                   "D/2 int (Laplace w)^2 dA - q int w dA (the Gauss-curvature term vanishes for clamped edges)"]) + \
            ["sigma = 6 M / t^2", "f1: m = n = 1 of the Navier series / the lowest Ritz eigenvalue"]
        return {"results": res, "units": units, "method": method,
                "validity": VALIDITY, "warnings": warns, "self_check": checks}

    def _navier(self, a, b, t, D, nu, warns, checks) -> dict:
        x0, y0 = self.x0, self.y0
        for name, c, L in (("x0", x0, a), ("y0", y0, b)):
            if c is not None and not 0 <= c <= L:
                raise SchemaError(f"{name} = {c} lies outside the plate (0 ... {L})")
        for name, c, size, L in (("u", x0, self.u, a), ("v", y0, self.v, b)):
            if c is None:
                c = L / 2
            if self.P and size and (c - size / 2 < -1e-9 * L or c + size / 2 > L * (1 + 1e-9)):
                raise SchemaError(f"the loaded patch ({name} = {size}) reaches beyond the edge of the plate")
        W, al, be = navier(a, b, D, nu, self.q, self.P, x0, y0, self.u, self.v)
        n = max(self.points, 3)
        xs = np.unique(np.concatenate([np.linspace(0, a, n), [a / 2] + ([x0] if x0 is not None else [])]))
        ys = np.unique(np.concatenate([np.linspace(0, b, n), [b / 2] + ([y0] if y0 is not None else [])]))
        w, Mx, My, Mxy = navier_fields(W, al, be, D, nu, xs, ys)
        iw = np.unravel_index(np.argmax(np.abs(w)), w.shape)
        res = {"D": D, "terms": len(al), "w_max": float(w[iw]), "x_w_max": float(xs[iw[0]]), "y_w_max": float(ys[iw[1]])}
        point = self.P and (self.u == 0 or self.v == 0)
        if point:
            warns.append("point force: the moments are singular under it; give a patch size u, v for the stresses")
            res.update({"sigma_max": None, "M_x_max": None, "M_y_max": None})
        else:
            sx, sy, sxy = 6 * Mx / t ** 2, 6 * My / t ** 2, 6 * Mxy / t ** 2
            vm = np.sqrt(sx ** 2 - sx * sy + sy ** 2 + 3 * sxy ** 2)
            k = np.unravel_index(np.argmax(np.maximum(np.abs(sx), np.abs(sy))), sx.shape)
            kv = np.unravel_index(np.argmax(vm), vm.shape)
            res.update({"M_x_max": float(Mx.flat[np.argmax(np.abs(Mx))]), "M_y_max": float(My.flat[np.argmax(np.abs(My))]),
                        "M_xy_max": float(np.abs(Mxy).max()),
                        "sigma_max": float(sx[k] if abs(sx[k]) >= abs(sy[k]) else sy[k]),
                        "x_sigma_max": float(xs[k[0]]), "y_sigma_max": float(ys[k[1]]),
                        "sigma_vm_max": float(vm[kv]), "x_vm_max": float(xs[kv[0]]), "y_vm_max": float(ys[kv[1]])})
            W2, al2, be2 = navier(a, b, D, nu, self.q, self.P, x0, y0, self.u, self.v, N=len(al) // 2)
            m_half = navier_fields(W2, al2, be2, D, nu, xs[[k[0]]], ys[[k[1]]])
            ref = Mx[k] if abs(sx[k]) >= abs(sy[k]) else My[k]
            half = m_half[1][0, 0] if abs(sx[k]) >= abs(sy[k]) else m_half[2][0, 0]
            checks.append(check_item("series truncation |M(N) - M(N/2)| / |M(N)| at sigma_max", abs(ref - half) / max(abs(ref), 1e-30), 5e-3))
        Wr, alr, ber = (W, al, be) if len(al) >= 2000 else navier(a, b, D, nu, self.q, self.P, x0, y0, self.u, self.v, N=2000)
        edges, corners, mid = navier_reactions(Wr, alr, ber, D, nu, a, b)
        res.update({"edge_reaction": edges, "edge_reaction_mid": mid, "corner_forces": corners,
                    "total_load": self.q * a * b + self.P})
        tot = self.q * a * b + self.P
        checks.append(check_item("(edge reactions - corner forces - load) / load (2000 terms)",
                                 (edges - sum(corners.values()) - tot) / max(abs(tot), 1e-30), 1e-3))
        ratio = max(a, b) / min(a, b)
        if self.q and not self.P and abs(nu - 0.3) < 1e-12 and round(ratio, 9) in SS_TABLE:
            al_t, be_t, de_t, n_t = SS_TABLE[round(ratio, 9)]
            s = min(a, b)
            Mshort = (Mx if a <= b else My)[np.argmin(abs(xs - a / 2)), np.argmin(abs(ys - b / 2))]
            checks += [check_item("w_max / (alpha q a^4 / D) - 1 (Timoshenko & W.-K. table 8)", res["w_max"] / (al_t * self.q * s ** 4 / D) - 1, 2e-3),
                       check_item("M_max / (beta q a^2) - 1 (table 8)", Mshort / (be_t * self.q * s ** 2) - 1, 2e-3)]
            if de_t is not None:
                checks.append(check_item("V at the middle of the edge / (delta q a) - 1 (table 8)",
                                         mid["x=0" if a <= b else "y=0"] / (de_t * self.q * s) - 1, 3e-3))
            if n_t is not None:
                checks.append(check_item("corner force / (n q a^2) - 1 (table 8)", corners["(0,0)"] / (n_t * self.q * s ** 2) - 1, 1e-2))
        if self.rho is not None:
            lam2 = math.pi ** 2 * (1 + (a / b) ** 2)
            res["lambda2"] = lam2
            res["f1"] = math.pi / 2 * ((1 / a) ** 2 + (1 / b) ** 2) * math.sqrt(D / (self.rho * self.t))
        return res

    def _clamped(self, a, b, t, D, nu, warns, checks) -> dict:
        field_at, lam2, nfun = clamped_ritz(a, b, D, nu, self.q, 14, None if self.rho is None else self.rho * t)
        f_lo, _, _ = clamped_ritz(a, b, D, nu, self.q, 10)
        wc, Mxc, Myc = field_at(a / 2, b / 2)
        _, Mx_e, _ = field_at(0.0, b / 2)                         # middle of the edge x = 0 (length b)
        _, _, My_e = field_at(a / 2, 0.0)                         # middle of the edge y = 0 (length a)
        e_lo = f_lo(0.0, b / 2)[1] if a <= b else f_lo(a / 2, 0.0)[2]
        M_edge = Mx_e if a <= b else My_e
        res = {"D": D, "functions": nfun, "w_max": wc, "x_w_max": a / 2, "y_w_max": b / 2,
               "M_x_centre": Mxc, "M_y_centre": Myc, "M_x_edge_mid": Mx_e, "M_y_edge_mid": My_e,
               "sigma_max": 6 * M_edge / t ** 2, "x_sigma_max": 0.0 if a <= b else a / 2, "y_sigma_max": b / 2 if a <= b else 0.0,
               "sigma_centre": 6 * max(Mxc, Myc, key=abs) / t ** 2, "edge_reaction": self.q * a * b}
        checks.append(check_item("Ritz convergence |M_edge(p=14) - M_edge(p=10)| / |M_edge|", abs(M_edge - e_lo) / max(abs(M_edge), 1e-30), 2e-3))
        ratio = max(a, b) / min(a, b)
        if abs(nu - 0.3) < 1e-12 and round(ratio, 9) in CLAMPED_TABLE:
            wt, me, mc = CLAMPED_TABLE[round(ratio, 9)]
            s = min(a, b)
            Mc_short = Mxc if a <= b else Myc
            checks += [check_item("w_max / table - 1 (Timoshenko & W.-K. table 35)", wc / (wt * self.q * s ** 4 / D) - 1, 5e-3),
                       check_item("M_edge / table - 1 (table 35)", M_edge / (me * self.q * s ** 2) - 1, 5e-3),
                       check_item("M_centre / table - 1 (table 35)", Mc_short / (mc * self.q * s ** 2) - 1, 5e-3)]
        if lam2 is not None:
            res["lambda2"] = lam2
            res["f1"] = lam2 / (2 * math.pi * a ** 2) * math.sqrt(D / (self.rho * t))
            if abs(a - b) < 1e-12 * a:
                checks.append(check_item("lambda^2 / 35.99 - 1 (Leissa, clamped square)", lam2 / LEISSA["square_clamped"] - 1, 1e-3))
        warns.append("clamped rectangle: the edge moment converges more slowly than w; see the Ritz convergence self-check")
        return res

    def _common_warnings(self, w_max, span, warns):
        if abs(w_max) > 0.5 * self.t:
            warns.append(f"w_max = {w_max:.3g} mm > t / 2: membrane action is not small; the linear result overestimates "
                         "w and sigma")
        if self.t > 0.1 * span:
            warns.append("t > span / 10: a thick plate; shear deformation (Mindlin) is not included")
