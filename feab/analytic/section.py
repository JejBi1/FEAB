"""Section properties and the outline of a section (outer ring + holes) with exact Green integration.

Axes (EN 1993): y = principal strong axis, z = principal weak axis, origin at the centroid. `alpha` = angle of the
principal axis y from the axis y0 of the input frame of the shape. A ring is a polygon (array (n, 2) of (y, z)) or an
exact `Circle`; the first ring of an outline is the outer one, the others are holes. Units mm, mm^2, mm^4, mm^6.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from feab.analytic.checks import check_item

NSEG = 32            # arc segments per quarter circle of a rounded corner (area error < 1e-5)
CIRCLE_POLY = 1024   # points of a circle where a polygon is needed (plastic modulus by clipping)


class SectionError(ValueError):
    """Unknown section or invalid dimensions."""


def num(v: float) -> str:
    """Number in a name: 60.3 / 5 / 12.5."""
    return f"{float(v):.4g}"


@dataclass(frozen=True)
class Circle:
    """Exact circular ring: centre (y, z), radius r."""
    y: float
    z: float
    r: float


@dataclass
class SectionProps:
    """Properties of a section in its principal axes (y strong, z weak, origin at the centroid)."""
    name: str
    shape: str                          # parametric shape name (shapes.SHAPES) that rebuilds the outline from `dims`
    dims: dict = field(default_factory=dict)
    source: str = ""
    A: float = 0.0                      # area [mm^2]
    Iy: float = 0.0                     # principal second moments [mm^4]
    Iz: float = 0.0
    alpha: float = 0.0                  # angle of the principal axis y from the input axis y0 [rad]
    yc: float = 0.0                     # centroid in the input frame [mm]
    zc: float = 0.0
    J: float = 0.0                      # Saint-Venant torsion constant I_t [mm^4]
    Iw: float = 0.0                     # warping constant [mm^6] (0 = neglected / closed section)
    Wel_y: float = 0.0                  # elastic moduli (extreme fibre) [mm^3]
    Wel_z: float = 0.0
    Wpl_y: float = 0.0                  # plastic moduli [mm^3]
    Wpl_z: float = 0.0
    Av_y: float = 0.0                   # shear areas (EN 1993-1-1, 6.2.6) for V_y, V_z [mm^2]
    Av_z: float = 0.0
    As_y: float = 0.0                   # elastic (Timoshenko) shear areas for the stiffness [mm^2]; 0 = take Av
    As_z: float = 0.0
    Wt: float = 0.0                     # torsion modulus tau_max = T / Wt [mm^3] (nominal for open sections)
    ys: float = 0.0                     # shear centre from the centroid, principal axes [mm]
    zs: float = 0.0
    fab: str = ""                       # rolled | welded | cold | hot
    outline: list = field(default_factory=list, repr=False)   # rings in the principal axes

    @property
    def iy(self) -> float:
        return math.sqrt(self.Iy / self.A)

    @property
    def iz(self) -> float:
        return math.sqrt(self.Iz / self.A)

    @property
    def Ip(self) -> float:
        return self.Iy + self.Iz

    def shear_area(self, axis: str) -> float:
        """Elastic shear area for the shear STIFFNESS of V_y (axis 'y') or V_z ('z'): the Timoshenko value where a
        closed form exists (rectangle 5/6 A, circle 0.9 A, tube by Cowper), else the plastic Av of EN 1993-1-1 6.2.6,
        which for thin-walled I, U, RHS is the web area - the usual approximation."""
        s, v = (self.As_y, self.Av_y) if axis == "y" else (self.As_z, self.Av_z)
        return s if s > 0 else v

    def mass_kg_per_m(self, rho_t_per_mm3: float = 7.85e-9) -> float:
        """Mass per length [kg/m] at the density rho [t/mm^3] (steel 7.85e-9)."""
        return self.A * rho_t_per_mm3 * 1e6

    def to_dict(self) -> dict:
        keys = ("name", "shape", "dims", "source", "fab", "A", "Iy", "Iz", "alpha", "yc", "zc", "J", "Iw", "Wel_y",
                "Wel_z", "Wpl_y", "Wpl_z", "Av_y", "Av_z", "As_y", "As_z", "Wt", "ys", "zs")
        return {k: getattr(self, k) for k in keys}


UNITS = {"A": "mm^2", "Iy": "mm^4", "Iz": "mm^4", "J": "mm^4", "Iw": "mm^6", "Wel_y": "mm^3", "Wel_z": "mm^3",
         "Wpl_y": "mm^3", "Wpl_z": "mm^3", "Av_y": "mm^2", "Av_z": "mm^2", "As_y": "mm^2", "As_z": "mm^2", "Wt": "mm^3", "alpha": "rad", "yc": "mm",
         "zc": "mm", "ys": "mm", "zs": "mm"}


# ------------------------------------------------------------------------------------------------ rings
def rounded(points, radii, nseg: int = NSEG) -> np.ndarray:
    """Polygon with rounded corners: corners `points` (CCW), radius per corner (0 = sharp), convex or concave."""
    P = np.asarray(points, float)
    n = len(P)
    out = []
    for i in range(n):
        r, p = float(radii[i]), P[i]
        if r <= 0:
            out.append(p)
            continue
        d1, d2 = P[i - 1] - p, P[(i + 1) % n] - p
        l1, l2 = np.linalg.norm(d1), np.linalg.norm(d2)
        d1, d2 = d1 / l1, d2 / l2
        half = math.acos(float(np.clip(d1 @ d2, -1.0, 1.0))) / 2.0
        if half < 1e-9 or abs(half - math.pi / 2) < 1e-12:
            out.append(p)
            continue
        dist = r / math.tan(half)
        if dist > min(l1, l2) + 1e-9:
            raise SectionError(f"fillet r = {r} does not fit into the corner")
        t1, t2 = p + d1 * dist, p + d2 * dist
        bis = (d1 + d2) / np.linalg.norm(d1 + d2)
        c = p + bis * (r / math.sin(half))
        a1 = math.atan2(t1[1] - c[1], t1[0] - c[0])
        da = (math.atan2(t2[1] - c[1], t2[0] - c[0]) - a1 + math.pi) % (2 * math.pi) - math.pi   # the shorter arc
        k = max(1, int(math.ceil(abs(da) / (math.pi / 2) * nseg)))
        a = a1 + da * np.arange(k + 1) / k
        out.extend(c + r * np.column_stack([np.cos(a), np.sin(a)]))
    return np.asarray(out)


def polygonize(ring, hole: bool, n: int = CIRCLE_POLY) -> np.ndarray:
    """A polygon of the ring (a circle as n points, CCW for the outer ring and CW for a hole)."""
    if not isinstance(ring, Circle):
        return ring
    a = np.linspace(0.0, 2 * math.pi, n, endpoint=False) * (-1 if hole else 1)
    return np.column_stack([ring.y + ring.r * np.cos(a), ring.z + ring.r * np.sin(a)])


def _poly_int(P: np.ndarray) -> np.ndarray:
    """Green integrals of a polygon (sign by its orientation): A, int y, int z, int y^2, int z^2, int yz."""
    y, z = P[:, 0], P[:, 1]
    y1, z1 = np.roll(y, -1), np.roll(z, -1)
    cr = y * z1 - y1 * z
    return np.array([cr.sum() / 2, ((y + y1) * cr).sum() / 6, ((z + z1) * cr).sum() / 6,
                     ((y * y + y * y1 + y1 * y1) * cr).sum() / 12, ((z * z + z * z1 + z1 * z1) * cr).sum() / 12,
                     ((y * z1 + 2 * y * z + 2 * y1 * z1 + y1 * z) * cr).sum() / 24])


def ring_integrals(ring, hole: bool) -> np.ndarray:
    if isinstance(ring, Circle):
        A = math.pi * ring.r ** 2 * (-1 if hole else 1)
        q = ring.r ** 2 / 4
        return A * np.array([1, ring.y, ring.z, ring.y ** 2 + q, ring.z ** 2 + q, ring.y * ring.z])
    return _poly_int(ring)


def orient(rings) -> list:
    """Outer polygon CCW, hole polygons CW; a closing duplicate point is dropped. Circles pass unchanged."""
    out = []
    for i, R in enumerate(rings):
        if not isinstance(R, Circle):
            R = np.asarray(R, float)
            if len(R) > 1 and np.allclose(R[0], R[-1]):
                R = R[:-1]
            if (_poly_int(R)[0] < 0) == (i == 0):
                R = R[::-1]
        out.append(R)
    return out


def integrals(rings) -> np.ndarray:
    """Sum of the ring integrals of an oriented outline."""
    return sum(ring_integrals(R, i > 0) for i, R in enumerate(rings))


def rotate(ring, c, alpha: float):
    """To the principal axes: p' = R(alpha)^T (p - c)."""
    ca, sa = math.cos(alpha), math.sin(alpha)
    if isinstance(ring, Circle):
        y, z = ring.y - c[0], ring.z - c[1]
        return Circle(y * ca + z * sa, -y * sa + z * ca, ring.r)
    Q = np.asarray(ring, float) - c
    return np.column_stack([Q[:, 0] * ca + Q[:, 1] * sa, -Q[:, 0] * sa + Q[:, 1] * ca])


def swap_yz(ring):
    """Rotation by +90 deg: (y, z) -> (z, -y)."""
    if isinstance(ring, Circle):
        return Circle(ring.z, -ring.y, ring.r)
    return np.column_stack([ring[:, 1], -ring[:, 0]])


def extent(rings) -> tuple[float, float]:
    """max |y|, max |z| over the outline."""
    ys, zs = [], []
    for R in rings:
        if isinstance(R, Circle):
            ys.append(abs(R.y) + R.r)
            zs.append(abs(R.z) + R.r)
        else:
            ys.append(float(np.abs(R[:, 0]).max()))
            zs.append(float(np.abs(R[:, 1]).max()))
    return max(ys), max(zs)


def _clip_above(P: np.ndarray, c: float) -> np.ndarray:
    """Sutherland-Hodgman: the part of a polygon with z >= c (right for the integrals also of non-convex ones)."""
    z = P[:, 1] - c
    Pn, zn = np.roll(P, -1, axis=0), np.roll(z, -1)
    keep = z >= 0
    cross = keep != (zn >= 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(cross, z / (z - zn), 0.0)
    pts = np.stack([P, P + t[:, None] * (Pn - P)], axis=1).reshape(-1, 2)
    return pts[np.stack([keep, cross], axis=1).reshape(-1)]


def plastic_modulus_y(rings) -> float:
    """W_pl about the centroidal axis y: 2 int_{z >= c} z dA with c the equal-area axis (bisection)."""
    polys = [polygonize(R, i > 0) for i, R in enumerate(rings)]
    A = integrals(polys)[0]
    zs = np.concatenate([P[:, 1] for P in polys])
    lo, hi = float(zs.min()), float(zs.max())

    def above(c):
        return sum((_poly_int(Q) for P in polys if len(Q := _clip_above(P, c)) >= 3), np.zeros(6))

    for _ in range(60):
        c = 0.5 * (lo + hi)
        lo, hi = (c, hi) if above(c)[0] > A / 2 else (lo, c)
        if hi - lo < 1e-9 * (zs.max() - zs.min()):
            break
    return 2.0 * above(0.5 * (lo + hi))[2]


def outline_props(rings) -> dict:
    """Properties of an outline in any frame: A, centroid c, alpha, principal Iy >= Iz, Wel, Wpl and the rings in the
    principal axes. Exact for polygons and circles (W_pl of a circle through a fine polygon)."""
    rings = orient(rings)
    A, Qy, Qz, Iyy, Izz, Iyz = integrals(rings)
    if A <= 0:
        raise SectionError("the outline has no positive area")
    c = np.array([Qy / A, Qz / A])
    Iz0, Iy0, Iyz0 = Iyy - A * c[0] ** 2, Izz - A * c[1] ** 2, Iyz - A * c[0] * c[1]
    if abs(Iyz0) < 1e-7 * (Iy0 + Iz0):            # symmetric shape (noise of the rounded outline)
        Iyz0 = 0.0
    alpha = 0.5 * math.atan2(-2.0 * Iyz0, Iy0 - Iz0)
    if Iyz0 == 0.0 and abs(Iy0 - Iz0) < 1e-9 * (Iy0 + Iz0):
        alpha = 0.0
    m, R = 0.5 * (Iy0 + Iz0), math.hypot(0.5 * (Iy0 - Iz0), Iyz0)
    pr = [rotate(Rg, c, alpha) for Rg in rings]
    ymax, zmax = extent(pr)
    return dict(A=A, c=c, alpha=alpha, Iy=m + R, Iz=m - R, Wel_y=(m + R) / zmax, Wel_z=(m - R) / ymax,
                Wpl_y=plastic_modulus_y(pr), Wpl_z=plastic_modulus_y([swap_yz(Q) for Q in pr]), rings=pr)


def from_outline(name: str, shape: str, dims: dict, rings, *, J: float, Iw: float, Av_y0: float, Av_z0: float,
                 sc0, source: str, t_max: float, fab: str = "") -> SectionProps:
    """Section from its outline in the input frame; the shear areas and the shear centre sc0 are given in that frame."""
    g = outline_props(rings)
    c, al = g["c"], g["alpha"]
    sc = rotate(np.array([sc0], float), c, al)[0]
    # shear areas of unsymmetric shapes are approximate: in rotated principal axes the smaller one is taken
    Avy, Avz = (Av_y0, Av_z0) if abs(al) < 1e-9 else (min(Av_y0, Av_z0),) * 2
    return SectionProps(name=name, shape=shape, dims=dims, source=source, A=g["A"], Iy=g["Iy"], Iz=g["Iz"], alpha=al,
                        yc=float(c[0]), zc=float(c[1]), J=J, Iw=Iw, Wel_y=g["Wel_y"], Wel_z=g["Wel_z"],
                        Wpl_y=g["Wpl_y"], Wpl_z=g["Wpl_z"], Av_y=Avy, Av_z=Avz, Wt=J / t_max, ys=float(sc[0]),
                        zs=float(sc[1]), fab=fab, outline=g["rings"])


def check(p: SectionProps, tol: float = 2e-4) -> list[dict]:
    """Self-check: closed-form values against the outline integration of the same shape, and plausibility."""
    g = outline_props(p.outline)
    items = [check_item(f"{k} formula / outline integration - 1", getattr(p, k) / g[k] - 1.0, tol)
             for k in ("A", "Iy", "Iz", "Wpl_y", "Wpl_z")]
    items.append(check_item("Iz - Iy (<= 0)", (p.Iz - p.Iy) / p.Iy, 1e-12, signed=True))
    items.append(check_item("max(Av_y, Av_z) / A - 1 (<= 0)", max(p.Av_y, p.Av_z) / p.A - 1, 1e-12, signed=True))
    items.append(check_item("-min(W) (<= 0)", -min(p.Wel_y, p.Wel_z, p.Wpl_y, p.Wpl_z), 0.0, signed=True))
    return items

