"""Frames and trusses: the exact spatial Timoshenko beam element, assembly, loads and the recovery of the member forces.

Numpy only; the equations are solved by the frame analyses (`feab/analyses/frame_*.py`) through the kernel solver.

Element (local axes x = member axis, y, z = principal axes of the section; DOFs u v w rx ry rz at both nodes):
- axial EA/L, torsion GJ/L (J = Saint-Venant constant, not I_p);
- bending in the plane xy (v, rz; I_z, shear area A_sy) and xz (w, ry; I_y, A_sz) independently with
  phi = 12 EI / (G A_s L^2): the exact Timoshenko matrix, so one element is exact for nodal loads; in the plane xz
  w' = -ry + V_z / (G A_s) (opposite sign of the coupling terms);
- shear areas: `SectionProps.shear_area` - Timoshenko values for a rectangle (5/6 A), circle (0.9 A) and tube (Cowper),
  else the web area Av of EN 1993-1-1 6.2.6 (thin-walled I, U, RHS); A_s = inf without shear deformation
  (Euler-Bernoulli); shear centre = centroid, no warping;
- equivalent loads of a linear distributed q = int N^T q dx with the shape functions of the element (nodally exact),
  temperature: axial alpha dT and the curvature alpha dT_g / h;
- a hinge (released end force) = static condensation of the element K* = K_rr - K_rc K_cc^-1 K_cr; the same transformation
  P is applied to the mass and the geometric stiffness;
- consistent mass (translation, rotary inertia rho I, torsion rho (I_y + I_z)); geometric stiffness K_G = int N(x) N_v'^T
  N_v' dx with the Timoshenko functions (Engesser's shear correction automatically), torsion term optional.
Signs: f_loc = K u - f_eq = the forces ON the element ends; N = -F_ax - int q, V = -F_a - int q, M_y = -M_ay - x F_z - ...,
M_z = -M_az + x F_y + ... (My > 0 = tension at +z; sigma = N/A + My z / Iy - Mz y / Iz). Units mm, N, MPa, t, s.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, replace

import numpy as np

from feab.analytic import profiles, shapes
from feab.analytic.section import SectionError, SectionProps, polygonize
from feab.model.frame import COMPONENTS, END_FORCES, Frame, FrameMember, FrameSection

CIRCLE_FIBRES = 72                       # points of a circular outline for the extreme normal stress


class FrameError(ValueError):
    """Invalid frame model or a mechanism; the message names the member or node."""


def _gauss(n: int):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1.0) / 2.0, w / 2.0


GAUSS3 = _gauss(3)                       # exact up to degree 5 (loads, K_G)
GAUSS4 = _gauss(4)                       # up to degree 7 (mass)
IDX_XY = np.array([1, 5, 7, 11])         # v, rz (start), v, rz (end)
IDX_XZ = np.array([2, 4, 8, 10])         # w, ry
SGN_XZ = np.array([1.0, -1.0, 1.0, -1.0])


# ------------------------------------------------------------------------------------------------ sections
def section_of(fs: FrameSection) -> SectionProps:
    try:
        p = profiles.get(fs.profile) if fs.profile else shapes.parametric(fs.shape, **fs.dims)
    except (SectionError, TypeError) as e:
        raise FrameError(f"section {fs.name!r}: {e}") from None
    return replace(p, **fs.override) if fs.override else p


def shear_areas(sec: SectionProps) -> tuple[float, float]:
    """A_sy (shear V_y, bending in the plane xy), A_sz (V_z): `SectionProps.shear_area`, else 5/6 A."""
    ay, az = sec.shear_area("y"), sec.shear_area("z")
    return (ay if ay > 0 else 5 / 6 * sec.A), (az if az > 0 else 5 / 6 * sec.A)


def fibres(sec: SectionProps) -> np.ndarray:
    """(p, 2) points (y, z) of the outer ring in the principal axes: the extreme normal stress lies at one of them."""
    if not sec.outline:
        return np.zeros((1, 2))
    return np.asarray(polygonize(sec.outline[0], False, CIRCLE_FIBRES), float)



def hull_fibres(P: np.ndarray) -> np.ndarray:
    """The points (p, 2) that can carry the extreme of an affine function of (y, z): the vertices of their convex hull
    (monotone chain). Points on an edge and points within round-off of it are kept, so the extreme value is the one
    of all the points."""
    pts = np.unique(P, axis=0)
    if len(pts) <= 3:
        return pts
    tol = 1e-12 * float(np.ptp(pts, axis=0).max()) ** 2

    def chain(seq):
        h: list = []
        for p in seq:
            while len(h) >= 2 and ((h[-1][0] - h[-2][0]) * (p[1] - h[-2][1]) - (h[-1][1] - h[-2][1]) * (p[0] - h[-2][0])) < -tol:
                h.pop()
            h.append(p)
        return h
    lo, up = chain(pts), chain(pts[::-1])
    return np.unique(np.array(lo + up), axis=0)


def depth(sec: SectionProps) -> tuple[float, float]:
    """Extent of the section along the local y and z (for a temperature gradient)."""
    P = fibres(sec)
    return float(np.ptp(P[:, 0])), float(np.ptp(P[:, 1]))


# ------------------------------------------------------------------------------------------------ element matrices
def _phi(E, G, I, As, L):
    return 12 * E * I / (G * As * L * L)


def _bend(EI, phi, L, sign):
    c = EI / ((1 + phi) * L ** 3)
    s = sign * 6 * L
    m = np.zeros((len(L), 4, 4))
    m[:, 0, 0], m[:, 0, 1], m[:, 0, 2], m[:, 0, 3] = 12, s, -12, s
    m[:, 1, 1], m[:, 1, 2], m[:, 1, 3] = (4 + phi) * L * L, -s, (2 - phi) * L * L
    m[:, 2, 2], m[:, 2, 3] = 12, -s
    m[:, 3, 3] = (4 + phi) * L * L
    m = m + np.triu(m, 1).transpose(0, 2, 1)
    return m * c[:, None, None]


def beam_k(L, E, G, A, Iy, Iz, J, Asy, Asz) -> np.ndarray:
    """Local stiffness (n, 12, 12) of the exact Timoshenko element (arrays (n,); A_s = inf: Euler-Bernoulli)."""
    L, E, G, A, Iy, Iz, J, Asy, Asz = (np.atleast_1d(np.asarray(v, float)) for v in (L, E, G, A, Iy, Iz, J, Asy, Asz))
    K = np.zeros((len(L), 12, 12))
    ea, gj = E * A / L, G * J / L
    for i, j, v in ((0, 0, ea), (0, 6, -ea), (6, 6, ea), (3, 3, gj), (3, 9, -gj), (9, 9, gj)):
        K[:, i, j] = K[:, j, i] = v
    K[:, IDX_XY[:, None], IDX_XY[None, :]] += _bend(E * Iz, _phi(E, G, Iz, Asy, L), L, +1)
    K[:, IDX_XZ[:, None], IDX_XZ[None, :]] += _bend(E * Iy, _phi(E, G, Iy, Asz, L), L, -1)
    return K


def shapes_tim(xi, phi, L):
    """Shape functions (n, 4, g) for (v_a, r_a, v_b, r_b): displacement N_v, slope dN_v/dx, section rotation N_r."""
    x, p, Lc = xi[None, :], phi[:, None], L[:, None]
    d = 1.0 + p
    Nv = np.stack([(2 * x ** 3 - 3 * x ** 2 - p * x + 1 + p) / d, Lc * (x ** 3 - (2 + p / 2) * x ** 2 + (1 + p / 2) * x) / d,
                   (-2 * x ** 3 + 3 * x ** 2 + p * x) / d, Lc * (x ** 3 - (1 - p / 2) * x ** 2 - (p / 2) * x) / d], axis=1)
    dNv = np.stack([(6 * x ** 2 - 6 * x - p) / d / Lc, (3 * x ** 2 - (4 + p) * x + 1 + p / 2) / d,
                    (-6 * x ** 2 + 6 * x + p) / d / Lc, (3 * x ** 2 - (2 - p) * x - p / 2) / d], axis=1)
    Nr = np.stack([6 * (x ** 2 - x) / (Lc * d), (3 * x ** 2 - (4 + p) * x + 1 + p) / d,
                   -6 * (x ** 2 - x) / (Lc * d), (3 * x ** 2 - (2 - p) * x) / d], axis=1)
    return Nv, dNv, Nr


@dataclass
class Elements:
    """Element arrays (n,) of a discretized frame; R (n, 3, 3) rows = local axes in global; rel (n, 12) released DOFs."""
    member: list
    a: np.ndarray
    b: np.ndarray
    L: np.ndarray
    R: np.ndarray
    s0: np.ndarray
    sec: np.ndarray
    E: np.ndarray
    G: np.ndarray
    rho: np.ndarray
    alpha: np.ndarray
    A: np.ndarray
    Iy: np.ndarray
    Iz: np.ndarray
    J: np.ndarray
    Asy: np.ndarray
    Asz: np.ndarray
    rel: np.ndarray

    @property
    def n(self) -> int:
        return len(self.L)

    def planes(self):
        """(dof indices, phi, I, sign) of the bending planes xy and xz."""
        return ((IDX_XY, _phi(self.E, self.G, self.Iz, self.Asy, self.L), self.Iz, np.ones(4)),
                (IDX_XZ, _phi(self.E, self.G, self.Iy, self.Asz, self.L), self.Iy, SGN_XZ))


def beam_m(el: Elements) -> np.ndarray:
    """Consistent mass (n, 12, 12): translation rho A, rotary inertia rho I, torsion rho (I_y + I_z)."""
    xi, w = GAUSS4
    M = np.zeros((el.n, 12, 12))
    for (i, j, v), c in zip(((0, 0, 2), (0, 6, 1), (6, 6, 2), (3, 3, 2), (3, 9, 1), (9, 9, 2)), [el.A] * 3 + [el.Iy + el.Iz] * 3):
        M[:, i, j] = M[:, j, i] = el.rho * c * el.L / 6.0 * v
    for idx, phi, I, sgn in el.planes():
        Nv, _, Nr = shapes_tim(xi, phi, el.L)
        m = (el.rho * el.A * el.L)[:, None, None] * ((Nv * w) @ Nv.transpose(0, 2, 1)) \
            + (el.rho * I * el.L)[:, None, None] * ((Nr * w) @ Nr.transpose(0, 2, 1))
        M[:, idx[:, None], idx[None, :]] += m * np.outer(sgn, sgn)
    return M


def beam_kg(el: Elements, N_gauss: np.ndarray, torsion: bool = False) -> np.ndarray:
    """Geometric stiffness (n, 12, 12) from the axial force at the GAUSS3 points (n, 3), tension positive."""
    xi, w = GAUSS3
    K = np.zeros((el.n, 12, 12))
    for idx, phi, _, sgn in el.planes():
        _, dNv, _ = shapes_tim(xi, phi, el.L)
        m = el.L[:, None, None] * ((dNv * (N_gauss * w)[:, None, :]) @ dNv.transpose(0, 2, 1))
        K[:, idx[:, None], idx[None, :]] += m * np.outer(sgn, sgn)
    if torsion:
        kt = (N_gauss @ w) * (el.Iy + el.Iz) / (el.A * el.L)
        for i, j, v in ((3, 3, 1), (3, 9, -1), (9, 3, -1), (9, 9, 1)):
            K[:, i, j] += kt * v
    return K


def equivalent_loads(el: Elements, qa, qb, eps, kz, ky) -> np.ndarray:
    """Local equivalent nodal loads (n, 12) of a linear q (qa -> qb, local (n, 3)), thermal strain eps = alpha dT and the
    thermal curvatures kz (ry' along z), ky (rz')."""
    xi, w = GAUSS3
    q = qa[:, None, :] + (qb - qa)[:, None, :] * xi[None, :, None]
    f = np.zeros((el.n, 12))
    L = el.L
    f[:, 0] = L * (q[:, :, 0] * (1 - xi) * w).sum(1)
    f[:, 6] = L * (q[:, :, 0] * xi * w).sum(1)
    for (idx, phi, _, sgn), comp in zip(el.planes(), (1, 2)):
        Nv, _, _ = shapes_tim(xi, phi, L)
        f[:, idx] = L[:, None] * np.einsum("nig,g,ng->ni", Nv, w, q[:, :, comp]) * sgn
    for i, v in ((0, el.E * el.A * eps), (4, el.E * el.Iy * kz), (5, el.E * el.Iz * ky)):
        f[:, i] -= v
        f[:, i + 6] += v
    return f


def condensation(K: np.ndarray, rel: np.ndarray, names) -> tuple[np.ndarray, list]:
    """Static condensation of the released DOFs: P (n, 12, 12) with u_full = P u_kept + u_p, and the groups (idx, c, K_cc)."""
    P = np.tile(np.eye(12), (len(K), 1, 1))
    groups = []
    has = rel.any(axis=1)
    if not has.any():
        return P, groups
    pats, inv = np.unique(rel[has], axis=0, return_inverse=True)
    which = np.flatnonzero(has)
    for k, pat in enumerate(pats):
        idx = which[inv.ravel() == k]
        c, r = np.flatnonzero(pat), np.flatnonzero(~pat)
        Kcc, Kcr = K[idx][:, c][:, :, c], K[idx][:, c][:, :, r]
        ok = np.linalg.cond(Kcc).max() < 1e14
        if ok:
            X = np.linalg.solve(Kcc, Kcr)
            ok = bool(np.isfinite(X).all())
        if not ok:
            raise FrameError(f"member {names[idx[0]]!r}: the released end forces exclude each other (the member would move "
                             "freely, e.g. the axial force released at both ends)")
        Pi = np.zeros((len(idx), 12, 12))
        Pi[:, r, r] = 1.0
        Pi[:, c[:, None], r[None, :]] = -X
        P[idx] = Pi
        groups.append((idx, c, Kcc))
    return P, groups


def to_global(R: np.ndarray, K: np.ndarray) -> np.ndarray:
    T = np.zeros((len(R), 12, 12))
    for k in range(4):
        T[:, 3 * k:3 * k + 3, 3 * k:3 * k + 3] = R
    return T.transpose(0, 2, 1) @ K @ T


def _to_local(R, v):
    return np.einsum("nkp,nip->nik", R, v.reshape(-1, 4, 3)).reshape(-1, 12)


def _to_global_v(R, v):
    return np.einsum("nkp,nik->nip", R, v.reshape(-1, 4, 3)).reshape(-1, 12)


# ------------------------------------------------------------------------------------------------ discretization
def member_axes(x, up=None, roll_deg: float = 0.0, alpha: float = 0.0) -> np.ndarray:
    """Local axes (rows x, y, z) of an element along x: z = the part of `up` normal to x, y = z x x, then the rotation by
    roll + alpha (principal axes of the section) about x."""
    x = np.asarray(x, float) / np.linalg.norm(x)
    u = np.asarray(up, float) if up is not None else (np.array([0.0, 0, 1]) if abs(x[2]) < 0.95 else np.array([1.0, 0, 0]))
    z = u - (u @ x) * x
    if np.linalg.norm(z) < 1e-9 * max(np.linalg.norm(u), 1e-300):
        raise FrameError("the section orientation 'up' is parallel to the member axis")
    z /= np.linalg.norm(z)
    y = np.cross(z, x)
    a = math.radians(roll_deg) + alpha
    c, s = math.cos(a), math.sin(a)
    return np.array([x, c * y + s * z, -s * y + c * z])


def arc(p0, p1, p2):
    """Circle through p0, p1 (on the arc), p2: centre, radius, plane normal, e1, e2 and the angle p0 -> p2 through p1."""
    a, b, c = (np.asarray(p, float) for p in (p0, p1, p2))
    ab, ac = b - a, c - a
    n = np.cross(ab, ac)
    if np.linalg.norm(n) < 1e-12 * max(np.linalg.norm(ab), 1) ** 2:
        raise FrameError("the arc points lie on a straight line")
    n /= np.linalg.norm(n)
    cen = a + np.linalg.solve(np.array([ab, ac, n]), [ab @ ab / 2, ac @ ac / 2, 0.0])
    r = float(np.linalg.norm(a - cen))
    e1 = (a - cen) / r
    e2 = np.cross(n, e1)
    ang = lambda p: math.atan2((p - cen) @ e2, (p - cen) @ e1) % (2 * math.pi)  # noqa: E731
    if not ang(b) < ang(c):                              # through p1 the other way round
        n, e2 = -n, -e2
    return cen, r, n, e1, e2, ang(c)


@dataclass
class FrameMesh:
    """A frame discretized into elements: node coordinates (system nodes first), elements and the member -> elements map."""
    xyz: np.ndarray
    joint: dict
    el: Elements
    member_segs: dict
    sections: list

    def node(self, name: str) -> int:
        if name not in self.joint:
            raise FrameError(f"unknown frame node {name!r}")
        return self.joint[name]

    def node_name(self, i: int) -> str:
        return next((k for k, v in self.joint.items() if v == i), f"interior node {i} of a member")


def _releases(m: FrameMember):
    ra = [c in m.release_start for c in END_FORCES]
    rb = [c in m.release_end for c in END_FORCES]
    if m.through is not None and m.kind != "truss":        # an arc: T changes along the axis with the bending moment, so the
        return ra, rb, False                               # released end torque is condensed in the end element like a hinge
    no_torsion = m.kind == "truss" or ra[3] or rb[3]      # straight: T = 0 along the member: J = 0, the release is dropped
    if m.kind == "truss":
        ra[4] = ra[5] = rb[4] = rb[5] = True
    ra[3] = rb[3] = False
    return ra, rb, no_torsion


def _points(m: FrameMember, pa, pb, arc_angle, segments):
    """Points along the member axis and the arc data (centre, normal) or None."""
    if m.through is not None:
        cen, r, n, e1, e2, th = arc(pa, m.through, pb)
        nseg = m.segments or max(8, math.ceil(math.degrees(th) / arc_angle))
        return [cen + r * (math.cos(t) * e1 + math.sin(t) * e2) for t in np.linspace(0, th, nseg + 1)], (cen, n)
    if np.linalg.norm(pb - pa) < 1e-9:
        raise FrameError(f"member {m.name!r} has zero length")
    nseg = m.segments or segments or 1
    return [pa + (pb - pa) * (j / nseg) for j in range(nseg + 1)], None


def discretize(frame: Frame, material, segments: int | None = None) -> FrameMesh:
    """Elements of a frame; `material(name)` gives a project material, `segments` = elements per straight member."""
    if not frame.members:
        raise FrameError("the frame has no members")
    joint = {n.name: i for i, n in enumerate(frame.nodes)}
    xyz = [np.asarray(n.xyz, float) for n in frame.nodes]
    sec_ix = {fs.name: i for i, fs in enumerate(frame.sections)}
    secs = [section_of(fs) for fs in frame.sections]
    mats = [material(fs.material) for fs in frame.sections]
    rows, member_segs = [], {}
    for m in frame.members:
        si = sec_ix[m.section]
        sec, mat = secs[si], mats[si]
        ra, rb, no_t = _releases(m)
        pts, arc_ = _points(m, xyz[joint[m.start]], xyz[joint[m.end]], frame.arc_angle, segments)
        ids = [joint[m.start]] + list(range(len(xyz), len(xyz) + len(pts) - 2)) + [joint[m.end]]
        xyz += pts[1:-1]
        Asy, Asz = shear_areas(sec) if frame.shear else (math.inf, math.inf)
        G = mat.E / (2 * (1 + mat.nu))
        s0, segs = 0.0, []
        for j in range(len(pts) - 1):
            d = pts[j + 1] - pts[j]
            up = m.up
            if up is None and arc_ is not None:
                up = arc_[1] if m.arc_up == "normal" else arc_[0] - 0.5 * (pts[j] + pts[j + 1])
            R = member_axes(d, up, m.roll, sec.alpha)
            rel = (ra if j == 0 else [False] * 6) + (rb if j == len(pts) - 2 else [False] * 6)
            L = float(np.linalg.norm(d))
            rows.append((m.name, ids[j], ids[j + 1], L, R, s0, si, mat.E, G, mat.rho, mat.alpha, sec.A, sec.Iy, sec.Iz,
                         0.0 if no_t else sec.J, Asy, Asz, rel))
            segs.append(len(rows) - 1)
            s0 += L
        member_segs[m.name] = segs
    cols = list(zip(*rows))
    arr = [np.array(c, float) for c in cols[5:17]]
    el = Elements(list(cols[0]), np.array(cols[1], np.int64), np.array(cols[2], np.int64), np.array(cols[3], float),
                  np.array(cols[4], float).reshape(-1, 3, 3), arr[0], arr[1].astype(np.int64), *arr[2:],
                  np.array(cols[17], bool).reshape(-1, 12))
    return FrameMesh(np.array(xyz), joint, el, member_segs, secs)


# ------------------------------------------------------------------------------------------------ supports and loads
class Supports:
    """Constraints and springs (also rotational) in the global components of the system nodes."""

    def __init__(self, fm: FrameMesh):
        self.fm = fm
        self.fixed = np.zeros(6 * len(fm.xyz), bool)
        self.k = np.zeros(6 * len(fm.xyz))

    def fix(self, node: str, comps) -> None:
        j = self.fm.node(node)
        for c in comps:
            self.fixed[6 * j + COMPONENTS.index(c)] = True

    def spring(self, node: str, comp: str, k: float) -> None:
        self.k[6 * self.fm.node(node) + COMPONENTS.index(comp)] += k


class Loads:
    """Loads of one case: node forces / moments, linear member loads (global, per element), temperature, acceleration."""

    def __init__(self, fm: FrameMesh):
        self.fm = fm
        n = fm.el.n
        self.Fn = np.zeros((len(fm.xyz), 6))
        self.qa, self.qb = np.zeros((n, 3)), np.zeros((n, 3))
        self.eps, self.kz, self.ky = np.zeros(n), np.zeros(n), np.zeros(n)

    def _segs(self, member: str) -> list:
        if member not in self.fm.member_segs:
            raise FrameError(f"unknown frame member {member!r}")
        return self.fm.member_segs[member]

    def node(self, name: str, force=(0, 0, 0), moment=(0, 0, 0)) -> None:
        j = self.fm.node(name)
        self.Fn[j, :3] += force
        self.Fn[j, 3:] += moment

    def member(self, member: str, q, q_end=None, axes: str = "global") -> None:
        """q [N/mm] at the start -> q_end at the end (None = uniform), linear along the member length."""
        el, segs = self.fm.el, self._segs(member)
        q0 = np.asarray(q, float)
        q1 = q0 if q_end is None else np.asarray(q_end, float)
        Lm = float(el.L[segs].sum())
        for i in segs:
            a, b = q0 + (q1 - q0) * el.s0[i] / Lm, q0 + (q1 - q0) * (el.s0[i] + el.L[i]) / Lm
            if axes == "local":
                a, b = el.R[i].T @ a, el.R[i].T @ b
            self.qa[i] += a
            self.qb[i] += b

    def temperature(self, members, dT: float = 0.0, grad_z: float = 0.0, grad_y: float = 0.0) -> None:
        """dT = uniform change [K]; grad_z = T(+z edge) - T(-z edge) [K] (bending My), grad_y likewise along y."""
        el = self.fm.el
        if not (dT or grad_z or grad_y):
            return
        for mn in members or list(self.fm.member_segs):
            for i in self._segs(mn):
                if not el.alpha[i] > 0:
                    raise FrameError(f"temperature load: the material of member {mn!r} has no thermal expansion alpha")
                hy, hz = depth(self.fm.sections[el.sec[i]])
                if (grad_z and hz <= 0) or (grad_y and hy <= 0):
                    raise FrameError(f"temperature gradient: the section of member {mn!r} has no outline (unknown depth)")
                self.eps[i] += el.alpha[i] * dT
                self.kz[i] += el.alpha[i] * grad_z / hz if grad_z else 0.0
                self.ky[i] += -el.alpha[i] * grad_y / hy if grad_y else 0.0

    def acceleration(self, a) -> None:
        """Inertia load rho A a of all members (gravity = (0, 0, -9810) mm/s^2)."""
        q = (self.fm.el.rho * self.fm.el.A)[:, None] * np.asarray(a, float)
        self.qa += q
        self.qb += q


@dataclass
class Case:
    """A load case prepared for the solution: global load vector F and what the recovery needs."""
    loads: Loads
    F: np.ndarray            # (ndof,)
    f_eq: np.ndarray         # (n, 12) local
    up: np.ndarray           # (n, 12) part of the released DOFs from the loads
    qa: np.ndarray           # (n, 3) local
    qb: np.ndarray


@dataclass
class Solution:
    case: Case
    u: np.ndarray            # (ndof,) global
    u_full: np.ndarray       # (n, 12) local, released DOFs included
    f_loc: np.ndarray        # (n, 12) local end forces on the elements


# ------------------------------------------------------------------------------------------------ assembled system
class System:
    """Condensed element matrices, springs, the free DOFs and ONE sparse pattern (upper CSR of the free DOFs) shared by the
    stiffness, the mass and the geometric stiffness (so a Sturm count can factor K - sigma B on the same analysis)."""

    def __init__(self, fm: FrameMesh, sup: Supports):
        self.fm, el = fm, fm.el
        self.nn, self.ndof = len(fm.xyz), 6 * len(fm.xyz)
        self.K0 = beam_k(el.L, el.E, el.G, el.A, el.Iy, el.Iz, el.J, el.Asy, el.Asz)
        self.P, self.cond = condensation(self.K0, el.rel, el.member)
        Ke = self.condense(self.K0)
        scale = np.abs(Ke).max(axis=(1, 2), keepdims=True)
        self.Kg = to_global(el.R, np.where(np.abs(Ke) < 1e-12 * scale, 0.0, Ke))      # condensation noise -> exact 0
        self.dofs = np.concatenate([6 * el.a[:, None] + np.arange(6), 6 * el.b[:, None] + np.arange(6)], axis=1)
        self.ks = sup.k
        diag = np.bincount(self.dofs.ravel(), np.einsum("nii->ni", self.Kg).ravel(), self.ndof) + self.ks
        self.pen_dofs, self.pen = self._spin_penalty(diag)
        np.add.at(diag, self.pen_dofs.ravel(), np.einsum("nii->ni", self.pen).ravel())
        connected = np.zeros(self.nn, bool)
        connected[el.a] = connected[el.b] = True
        rot = np.arange(self.ndof) % 6 >= 3
        self.active = np.repeat(connected, 6) & ~(rot & (diag == 0.0))     # a rotation that all members release
        self.fixed = sup.fixed & self.active
        self.held = sorted(set(np.flatnonzero((sup.fixed | (sup.k > 0)) & np.repeat(connected, 6)) // 6))
        self.free = np.flatnonzero(self.active & ~self.fixed)
        zero = self.free[diag[self.free] == 0.0]
        if len(zero):
            raise FrameError(f"node {self.dof_name(zero[0])} is not held at all (mechanism): add a support or members")
        self.fmap = np.full(self.ndof, -1, np.int64)
        self.fmap[self.free] = np.arange(len(self.free))
        self._pattern()
        self.tension_scale = float((el.E * el.A).max())

    def dof_name(self, dof: int) -> str:
        n, d = divmod(int(dof), 6)
        return f"{self.fm.node_name(n)!r}, component {COMPONENTS[d]}"

    def condense(self, Kloc: np.ndarray) -> np.ndarray:
        return self.P.transpose(0, 2, 1) @ Kloc @ self.P if self.cond else Kloc

    def _spin_penalty(self, diag):
        """Interior nodes of members without torsion (J = 0): the rotation about the member axis has no stiffness and is
        neither loaded nor held -> a spring along the axis only (e e^T) of the largest rotational stiffness; the solution
        does not change and the spin modes lie at the top of the spectrum."""
        el, nodes, axes = self.fm.el, [], []
        for segs in self.fm.member_segs.values():
            if el.J[segs[0]] > 0:
                continue
            for j in range(len(segs) - 1):
                for si in (segs[j], segs[j + 1]):
                    nodes.append(el.b[segs[j]])
                    axes.append(el.R[si, 0])
        if not nodes:
            return np.zeros((0, 3), np.int64), np.zeros((0, 3, 3))
        rd = diag.reshape(-1, 6)[:, 3:]
        eps = float(rd.max()) if rd.max() > 0 else 1.0          # decoupled: any value; this one keeps K well scaled
        e = np.array(axes)
        return 6 * np.array(nodes)[:, None] + 3 + np.arange(3), eps * e[:, :, None] * e[:, None, :]

    def _pattern(self):
        n = len(self.free)
        r12, r3 = self.fmap[self.dofs], self.fmap[self.pen_dofs]
        rows = np.concatenate([np.repeat(r12, 12, axis=1).ravel(), np.repeat(r3, 3, axis=1).ravel(), np.arange(n)])
        cols = np.concatenate([np.tile(r12, 12).ravel(), np.tile(r3, 3).ravel(), np.arange(n)])
        self._mask = (rows >= 0) & (cols >= 0) & (rows <= cols)
        key = rows[self._mask] * n + cols[self._mask]
        uk, self._pos = np.unique(key, return_inverse=True)
        self.indices = (uk % n).astype(np.int64)
        self.indptr = np.concatenate([[0], np.cumsum(np.bincount(uk // n, minlength=n))]).astype(np.int64)
        self.n = n

    def data(self, blocks_global: np.ndarray, pen: np.ndarray | None = None, diag: np.ndarray | None = None) -> np.ndarray:
        """Values on the pattern from global element blocks (n, 12, 12), penalty blocks and a diagonal over all DOFs."""
        v = np.concatenate([blocks_global.ravel(), np.zeros(self.pen.size) if pen is None else pen.ravel(),
                            np.zeros(self.n) if diag is None else diag[self.free]])
        return np.bincount(self._pos, v[self._mask], len(self.indices))

    def stiffness(self) -> np.ndarray:
        return self.data(self.Kg, self.pen, self.ks)

    def mass(self) -> np.ndarray:
        return self.data(to_global(self.fm.el.R, self.condense(beam_m(self.fm.el))))

    def geometric(self, sol: Solution, torsion: bool = False) -> np.ndarray:
        """K_G from the axial forces of a solution (tension positive)."""
        return self.data(to_global(self.fm.el.R, self.condense(beam_kg(self.fm.el, self.axial_gauss(sol), torsion))))

    def axial_gauss(self, sol: Solution) -> np.ndarray:
        """Axial force (n, 3) at the GAUSS3 points, tension positive."""
        el, c = self.fm.el, sol.case
        x = GAUSS3[0][None, :] * el.L[:, None]
        q1 = (c.qb[:, [0]] - c.qa[:, [0]]) / el.L[:, None]
        return -sol.f_loc[:, [0]] - c.qa[:, [0]] * x - q1 * x ** 2 / 2

    # --------------------------------------------------------------------------- loads and recovery
    def prepare(self, ld: Loads) -> Case:
        el = self.fm.el
        qa, qb = np.einsum("nij,nj->ni", el.R, ld.qa), np.einsum("nij,nj->ni", el.R, ld.qb)
        f_eq = equivalent_loads(el, qa, qb, ld.eps, ld.kz, ld.ky)
        up = np.zeros_like(f_eq)
        for idx, c, Kcc in self.cond:
            up[idx[:, None], c[None, :]] = np.linalg.solve(Kcc, f_eq[idx][:, c][..., None])[..., 0]
        fred = np.einsum("nji,nj->ni", self.P, f_eq - np.einsum("nij,nj->ni", self.K0, up)) if self.cond else f_eq
        F = np.bincount(self.dofs.ravel(), _to_global_v(el.R, fred).ravel(), self.ndof) + ld.Fn.ravel()
        bad = np.flatnonzero((F != 0.0) & ~self.active)
        if len(bad):
            raise FrameError(f"a load acts on node {self.dof_name(bad[0])}, which no member carries (a moment on a node "
                             "where every member is hinged, or a node without members)")
        return Case(ld, F, f_eq, up, qa, qb)

    def recover(self, case: Case, u_free: np.ndarray) -> Solution:
        u = np.zeros(self.ndof)
        u[self.free] = u_free
        ue = _to_local(self.fm.el.R, u[self.dofs])
        u_full = np.einsum("nij,nj->ni", self.P, ue) + case.up
        return Solution(case, u, u_full, np.einsum("nij,nj->ni", self.K0, u_full) - case.f_eq)

    def expand(self, v_free: np.ndarray) -> np.ndarray:
        """Free-DOF vectors (nf, k) -> (nn, 6, k) at all nodes."""
        out = np.zeros((self.ndof, v_free.shape[1]))
        out[self.free] = v_free
        return out.reshape(self.nn, 6, -1)

    def rigid_motions(self) -> np.ndarray:
        """(nf, 6) unit translations x y z and rotations rx ry rz about the origin, free DOFs only."""
        X, r = self.fm.xyz, np.zeros((self.ndof, 6))
        for d in range(3):
            r[d::6, d] = r[3 + d::6, 3 + d] = 1.0
            rot = np.cross(np.eye(3)[d], X)
            r[0::6, 3 + d], r[1::6, 3 + d], r[2::6, 3 + d] = rot[:, 0], rot[:, 1], rot[:, 2]
        return r[self.free]

    def reactions(self, sol: Solution) -> np.ndarray:
        """(nn, 6) sum of the element end forces minus the node loads: what the supports and springs give to the nodes."""
        acc = np.bincount(self.dofs.ravel(), _to_global_v(self.fm.el.R, sol.f_loc).ravel(), self.ndof)
        return acc.reshape(self.nn, 6) - sol.case.loads.Fn

    def equilibrium(self, sol: Solution) -> dict:
        """Global force and moment balance with the exactly integrated loads, and the nodal residual of the free DOFs."""
        el, X, ld = self.fm.el, self.fm.xyz, sol.case.loads
        c0 = 0.5 * (X.min(axis=0) + X.max(axis=0))
        Fn, Fs = ld.Fn, el.L[:, None] * (ld.qa + ld.qb) / 2
        Fa = Fn[:, :3].sum(axis=0) + Fs.sum(axis=0)
        Ma = (Fn[:, 3:] + np.cross(X - c0, Fn[:, :3])).sum(axis=0) + (np.cross(X[el.a] - c0, Fs) + np.cross(
            el.R[:, 0], (el.L ** 2)[:, None] * (ld.qa + 2 * ld.qb) / 6)).sum(axis=0)
        R = self.reactions(sol)
        Rh = R[self.held]
        Rf, Rm = Rh[:, :3].sum(axis=0), (Rh[:, 3:] + np.cross(X[self.held] - c0, Rh[:, :3])).sum(axis=0)
        size = float(np.linalg.norm(X.max(axis=0) - X.min(axis=0))) or 1.0
        f0 = max(float(np.linalg.norm(Fa)), float(np.linalg.norm(Rh[:, :3], axis=1).sum()))
        m0 = max(float(np.linalg.norm(Ma)), float(np.linalg.norm(Rh[:, 3:], axis=1).sum()))
        fl = 1e-9 * self.tension_scale                      # force of a strain 1e-9: the noise of zero reactions
        imb = max(float(np.linalg.norm(Fa + Rf)) / max(f0, m0 / size, fl),
                  float(np.linalg.norm(Ma + Rm)) / max(m0, f0 * size, fl * size))
        res = (R.ravel() + self.ks * sol.u)[self.free]
        trans = self.free % 6 < 3
        scale = max(float(np.abs(Fn[:, :3]).sum() + np.abs(Fs).sum()), float(np.abs(Rh[:, :3]).sum()), fl)
        return {"imbalance": imb, "node_residual": float(np.abs(res[trans]).max(initial=0.0)) / scale,
                "force_residual": (Fa + Rf).tolist(), "moment_residual": (Ma + Rm).tolist(), "moment_point": c0.tolist()}


# ------------------------------------------------------------------------------------------------ diagrams
def _roots_v(F, q0, q1, L):
    """x in (0, L) where V = -F - q0 x - q1 x^2 / 2 = 0 (moment extremes): (n, 2), nan outside."""
    a, b, c = q1 / 2.0, q0, F
    out = np.full((len(L), 2), np.nan)
    quad = (np.abs(a) * L > 1e-9 * np.abs(b) + 1e-300) & (np.abs(a) > 0)
    with np.errstate(all="ignore"):
        disc = b * b - 4 * a * c
        sq = np.sqrt(np.where(disc >= 0, disc, np.nan))
        qq = -0.5 * (b + np.sign(b + (b == 0)) * sq)
        r1 = np.where(quad, qq / a, np.where(np.abs(b) > 0, -c / b, np.nan))
        r2 = np.where(quad, np.where(qq != 0, c / qq, np.nan), np.nan)
    for k, r in enumerate((r1, r2)):
        out[:, k] = np.where(np.isfinite(r) & (r > 1e-6 * L) & (r < (1 - 1e-6) * L), r, np.nan)
    return out


def fields_at(sys_: System, sol: Solution, X: np.ndarray) -> dict:
    """End-force-exact internal forces (local) and displacements (global) at the distances X (n, K) from each element
    start: N, V quadratic, M cubic, displacements up to degree 5 (q linear); theta' = M / EI (+ thermal curvature),
    v' = rz + V_y / (G A_sy), w' = -ry + V_z / (G A_sz)."""
    el, c, f, ue = sys_.fm.el, sol.case, sol.f_loc, sol.u_full
    ld = c.loads
    q0, q1 = c.qa, (c.qb - c.qa) / el.L[:, None]
    F, M = f[:, 0:3], f[:, 3:6]

    def ax(v):
        return v[:, None]
    P1, P2, P3, P4, P5 = X, X ** 2 / 2, X ** 3 / 6, X ** 4 / 24, X ** 5 / 120
    out = {"N": -ax(F[:, 0]) - ax(q0[:, 0]) * P1 - ax(q1[:, 0]) * P2,
           "Vy": -ax(F[:, 1]) - ax(q0[:, 1]) * P1 - ax(q1[:, 1]) * P2,
           "Vz": -ax(F[:, 2]) - ax(q0[:, 2]) * P1 - ax(q1[:, 2]) * P2,
           "T": -ax(M[:, 0]) + 0 * X,
           "My": -ax(M[:, 1]) - ax(F[:, 2]) * P1 - ax(q0[:, 2]) * P2 - ax(q1[:, 2]) * P3,
           "Mz": -ax(M[:, 2]) + ax(F[:, 1]) * P1 + ax(q0[:, 1]) * P2 + ax(q1[:, 1]) * P3}
    EA, EIz, EIy = el.E * el.A, el.E * el.Iz, el.E * el.Iy
    gy, gz = 1.0 / (el.G * el.Asy), 1.0 / (el.G * el.Asz)
    u_ = ax(ue[:, 0]) + ax(1 / EA) * (-ax(F[:, 0]) * P1 - ax(q0[:, 0]) * P2 - ax(q1[:, 0]) * P3) + ax(ld.eps) * X
    v_ = (ax(ue[:, 1]) + ax(ue[:, 5]) * X
          + ax(1 / EIz) * (-ax(M[:, 2]) * P2 + ax(F[:, 1]) * P3 + ax(q0[:, 1]) * P4 + ax(q1[:, 1]) * P5)
          + ax(gy) * (-ax(F[:, 1]) * P1 - ax(q0[:, 1]) * P2 - ax(q1[:, 1]) * P3) + ax(ld.ky) * P2)
    w_ = (ax(ue[:, 2]) - ax(ue[:, 4]) * X
          - ax(1 / EIy) * (-ax(M[:, 1]) * P2 - ax(F[:, 2]) * P3 - ax(q0[:, 2]) * P4 - ax(q1[:, 2]) * P5)
          + ax(gz) * (-ax(F[:, 2]) * P1 - ax(q0[:, 2]) * P2 - ax(q1[:, 2]) * P3) - ax(ld.kz) * P2)
    out["u"] = np.einsum("nkp,nik->nip", el.R, np.stack([u_, v_, w_], axis=2))
    return out


def _sample_points(sys_: System, sol: Solution, n_base: int) -> np.ndarray:
    """Relative positions (n, K) in [0, 1] of the samples of each element (uniform + moment extremes), 2 = unused."""
    fm, el, c = sys_.fm, sys_.fm.el, sol.case
    nm = max(len(fm.member_segs), 1)
    n_base = min(n_base, 7) if nm > 600 else min(n_base, 11) if nm > 150 else n_base   # large frames: fewer samples
    per = el.n / nm
    K = n_base if per <= 1.5 else int(min(n_base, max(3, math.ceil((n_base - 1) / per) + 1)))
    q1 = (c.qb - c.qa) / el.L[:, None]
    ex = np.concatenate([_roots_v(sol.f_loc[:, k], c.qa[:, k], q1[:, k], el.L) for k in (1, 2)], axis=1)
    tt = np.concatenate([np.tile(np.linspace(0.0, 1.0, K), (el.n, 1)), np.where(np.isfinite(ex), ex / el.L[:, None], 2.0)], 1)
    return np.sort(tt, axis=1)


def diagrams(sys_: System, sol: Solution, n_base: int = 21) -> dict:
    """Per member: s (along the member), N Vy Vz T My Mz, points x, displacements u and the extreme normal stress sigma at
    the outline |N/A + My z/Iy - Mz y/Iz|, sampled uniformly plus at every moment extreme (V = 0)."""
    fm, el = sys_.fm, sys_.fm.el
    tt = _sample_points(sys_, sol, n_base)
    valid = tt <= 1.0
    t = np.where(valid, tt, 1.0)
    fv = fields_at(sys_, sol, t * el.L[:, None])
    X = fm.xyz
    fv["x"] = X[el.a][:, None, :] + t[:, :, None] * (X[el.b] - X[el.a])[:, None, :]
    fv["s"] = el.s0[:, None] + t * el.L[:, None]
    flat = {k: v[valid] for k, v in fv.items()}
    sec_of = np.repeat(el.sec, valid.sum(axis=1))
    sig = np.zeros(len(flat["s"]))
    for k in np.unique(sec_of):
        m, sec = sec_of == k, fm.sections[k]
        P = hull_fibres(fibres(sec))
        s_ = flat["N"][m, None] / sec.A + flat["My"][m, None] * P[None, :, 1] / sec.Iy - flat["Mz"][m, None] * P[None, :, 0] / sec.Iz
        sig[m] = np.abs(s_).max(axis=1)
    flat["sigma"] = sig
    off = np.concatenate([[0], np.cumsum(valid.sum(axis=1))])
    return {name: {k: v[off[segs[0]]:off[segs[-1] + 1]] for k, v in flat.items()} for name, segs in fm.member_segs.items()}


def end_forces(sys_: System, sol: Solution) -> dict:
    """Per member the 12 local end forces ON the member: the start of its first element, the end of its last element."""
    f = sol.f_loc
    return {name: np.concatenate([f[segs[0], :6], f[segs[-1], 6:]]) for name, segs in sys_.fm.member_segs.items()}


VALIDITY = {"theory": "linear elastic, small displacements, exact Timoshenko element (one element is exact for nodal "
                      "loads), shear centre = centroid, no warping",
            "shear_areas": "Timoshenko shear coefficients for rectangle, circle and tube (Cowper); for other shapes "
                           "the web area Av of EN 1993-1-1 6.2.6 (an approximation for thin-walled sections)",
            "arcs": "a circular arc as chords of at most arc_angle (error O(h^2))"}
