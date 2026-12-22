"""Cavity radiation (view factors + radiosity): view factors against the analytic catalogue formulas (Howell), closure of
a closed cube, the net exchange of parallel plates, concentric spheres and cylinders against the closed forms, and the
heat analyses (steady, transient) with a cavity between two parts. Synthetic tri6 surfaces, no Gmsh."""
import math

import numpy as np
import pytest

from feab.kernel.cavity import Cavity, ViewFactorError, view_factors, SUB

SIGMA = 5.670374419e-8 * 1e-3          # mW/(mm^2 K^4), as feab.discrete.SIGMA_SB


# ------------------------------------------------------------------------------------------------ tri6 surfaces
class Surf:
    """Collects tri6 faces; the nodes of every face are its own (no sharing needed for the radiation kernel)."""

    def __init__(self):
        self.nodes, self.tris, self.group = [], [], []

    def add(self, P, g):
        """P (k, 6, 3) node coordinates of tri6 faces (corners 0 1 2, mid-sides 0-1 1-2 2-0), group number g."""
        n0 = sum(len(x) for x in self.nodes)
        self.nodes.append(P.reshape(-1, 3))
        self.tris.append(n0 + np.arange(P.shape[0] * 6).reshape(-1, 6))
        self.group.append(np.full(P.shape[0], g))

    def arrays(self):
        return np.concatenate(self.nodes), np.concatenate(self.tris), np.concatenate(self.group)


def _tri6(f, a, b, c):
    """tri6 node coordinates of the parameter triangle (a, b, c) mapped by f."""
    pts = [a, b, c, (a + b) / 2, (b + c) / 2, (c + a) / 2]
    return np.array([f(p) for p in pts])


def grid(f, nu, nv, flip=False):
    """tri6 faces of the map f(u, v), u, v in [0, 1]^2; normal = f_u x f_v (or reversed)."""
    out = []
    for i in range(nu):
        for j in range(nv):
            p = [np.array([i / nu, j / nv]), np.array([(i + 1) / nu, j / nv]), np.array([(i + 1) / nu, (j + 1) / nv]),
                 np.array([i / nu, (j + 1) / nv])]
            for t in ((0, 1, 2), (0, 2, 3)):
                a, b, c = (p[k] for k in t)
                out.append(_tri6(f, *(a, c, b) if flip else (a, b, c)))
    return np.array(out)


def rect(o, u, v, nu, nv, flip=False):
    o, u, v = (np.asarray(x, float) for x in (o, u, v))
    return grid(lambda p: o + p[0] * u + p[1] * v, nu, nv, flip)


def disc(r, z, n, flip=False):
    """Disc of radius r at height z: a fan of n straight-edged triangles (corners on the circle), normal +z (or -z)."""
    c = np.array([0.0, 0.0, z])
    out = []
    for i in range(n):
        a = np.array([r * math.cos(2 * math.pi * i / n), r * math.sin(2 * math.pi * i / n), z])
        b = np.array([r * math.cos(2 * math.pi * (i + 1) / n), r * math.sin(2 * math.pi * (i + 1) / n), z])
        for t in ((c, 0.5 * (c + a), 0.5 * (c + b)), (0.5 * (c + a), a, b), (0.5 * (c + a), b, 0.5 * (c + b))):
            p, q, w = t if not flip else (t[0], t[2], t[1])
            out.append(np.array([p, q, w, 0.5 * (p + q), 0.5 * (q + w), 0.5 * (w + p)]))
    return np.array(out)


def cylinder(r, L, n, nz, inward=False):
    return grid(lambda p: np.array([r * math.cos(2 * math.pi * p[0]), r * math.sin(2 * math.pi * p[0]), L * p[1]]), n, nz, inward)


def sphere(r, level, inward=False):
    t = (1 + 5 ** 0.5) / 2
    V = [np.array(x, float) for x in [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t),
                                      (0, 1, -t), (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]]
    F = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
         (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    tris = [tuple(V[k] / np.linalg.norm(V[k]) for k in f) for f in F]
    for _ in range(level):
        new = []
        for a, b, c in tris:
            ab, bc, ca = (x / np.linalg.norm(x) for x in ((a + b), (b + c), (c + a)))
            new += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
        tris = new
    out = []
    for a, b, c in tris:
        if inward:
            b, c = c, b
        mids = [(x / np.linalg.norm(x)) for x in (a + b, b + c, c + a)]
        out.append(r * np.array([a, b, c, *mids]))
    return np.array(out)


def factors(*groups, closed=False, rays=16, obstruction=True, patch_size=0.0):
    s = Surf()
    for g, P in enumerate(groups):
        s.add(P, g)
    nodes, tris, grp = s.arrays()
    cav = Cavity(nodes, tris, np.ones(len(tris)), grp, closed=closed, T_space=-270.15, patch_size=patch_size, max_patches=4000,
                 rays=rays, obstruction=obstruction, sigma=SIGMA, abs_zero=273.15)
    # group view factor = area-weighted patch factors
    pg = np.zeros(len(cav.A), int)
    pg[cav.patch] = grp
    ng = len(groups)
    Ag = np.bincount(pg, cav.A, minlength=ng)
    G = np.zeros((ng, ng))
    for i in range(ng):
        for j in range(ng):
            G[i, j] = (cav.A[pg == i, None] * cav.F[np.ix_(pg == i, pg == j)]).sum() / Ag[i]
    return G, cav


def parallel_rects(a, b, c):
    X, Y = a / c, b / c
    return 2 / (math.pi * X * Y) * (math.log(math.sqrt((1 + X * X) * (1 + Y * Y) / (1 + X * X + Y * Y)))
                                    + X * math.sqrt(1 + Y * Y) * math.atan(X / math.sqrt(1 + Y * Y))
                                    + Y * math.sqrt(1 + X * X) * math.atan(Y / math.sqrt(1 + X * X)) - X * math.atan(X) - Y * math.atan(Y))


def perpendicular_rects(l, w, h):
    """Howell C-14: from the rectangle w x l to the rectangle h x l with the common edge l."""
    H, W = h / l, w / l
    A = (1 + W * W) * (1 + H * H) / (1 + W * W + H * H)
    B = (W * W * (1 + W * W + H * H) / ((1 + W * W) * (W * W + H * H))) ** (W * W)
    C = (H * H * (1 + H * H + W * W) / ((1 + H * H) * (H * H + W * W))) ** (H * H)
    return 1 / (math.pi * W) * (W * math.atan(1 / W) + H * math.atan(1 / H) - math.sqrt(H * H + W * W) * math.atan(1 / math.sqrt(H * H + W * W))
                                + 0.25 * math.log(A * B * C))


def coaxial_discs(r1, r2, h):
    R1, R2 = r1 / h, r2 / h
    X = 1 + (1 + R2 * R2) / (R1 * R1)
    return 0.5 * (X - math.sqrt(X * X - 4 * (R2 / R1) ** 2))


# ------------------------------------------------------------------------------------------------ view factors
def test_parallel_squares_against_the_catalogue():
    G, cav = factors(rect((0, 0, 0), (10, 0, 0), (0, 10, 0), 6, 6), rect((0, 0, 5), (10, 0, 0), (0, 10, 0), 6, 6, flip=True))
    ref = parallel_rects(10, 10, 5)
    assert G[0, 1] == pytest.approx(ref, rel=2e-3)
    assert G[1, 0] == pytest.approx(ref, rel=2e-3)
    assert cav.stats["reciprocity_error"] < 1e-3 and cav.stats["blocked_pairs"] == 0


def test_perpendicular_rectangles_with_a_common_edge():
    l, w, h = 10.0, 6.0, 4.0
    G, _ = factors(rect((0, 0, 0), (l, 0, 0), (0, w, 0), 8, 6), rect((0, 0, 0), (0, 0, h), (l, 0, 0), 4, 8))
    assert G[0, 1] == pytest.approx(perpendicular_rects(l, w, h), rel=5e-3)


def test_coaxial_discs():
    r1, r2, h = 5.0, 8.0, 6.0
    n = 48
    G, _ = factors(disc(r1, 0.0, n), disc(r2, h, n, flip=True))
    # the polygonal discs: compare with the formula for the discs of the same area
    a1, a2 = (r * math.sqrt(n * math.sin(2 * math.pi / n) / (2 * math.pi)) for r in (r1, r2))
    assert G[0, 1] == pytest.approx(coaxial_discs(a1, a2, h), rel=1e-2)


def test_closed_cube_closure_and_obstruction_free_faces():
    L, n = 10.0, 3
    faces = [rect((0, 0, 0), (0, L, 0), (L, 0, 0), n, n), rect((0, 0, L), (L, 0, 0), (0, L, 0), n, n),
             rect((0, 0, 0), (L, 0, 0), (0, 0, L), n, n), rect((0, L, 0), (0, 0, L), (L, 0, 0), n, n),
             rect((0, 0, 0), (0, 0, L), (0, L, 0), n, n), rect((L, 0, 0), (0, L, 0), (0, 0, L), n, n)]
    G, cav = factors(*[f[:, :, :][:, [0, 2, 1, 5, 4, 3]] for f in faces], closed=True)     # normals into the cube
    assert cav.stats["closure_error"] < 5e-3                          # before the correction
    assert np.abs(cav.F.sum(axis=1) - 1).max() < 1e-12                # after
    assert G[0, 1] == pytest.approx(parallel_rects(L, L, L), rel=5e-3)  # opposite faces: 0.19982
    assert G[0, 2] == pytest.approx(perpendicular_rects(L, L, L), rel=5e-3)


def test_sphere_inside_a_sphere_with_shadowing():
    r1, r2 = 4.0, 10.0
    G, cav = factors(sphere(r1, 2), sphere(r2, 2, inward=True), closed=True, rays=32)
    # inner -> outer 1, outer -> inner A1 / A2 (areas of the tri6 surfaces), outer -> outer the rest: the inner sphere shadows
    A1, A2 = cav.Af[:320].sum(), cav.Af[320:].sum()
    assert cav.stats["blocked_pairs"] > 0
    assert G[0, 1] == pytest.approx(1.0, abs=1e-12)
    assert G[1, 0] == pytest.approx(A1 / A2, rel=1e-9)               # reciprocity after the correction
    assert cav.stats["closure_error"] < 0.05                          # the error of the ray estimate before the correction


# ------------------------------------------------------------------------------------------------ radiosity
def exchange(groups, eps, T, closed, T_space=-270.15, **kw):
    """Net heat into each group [mW] for uniform group temperatures [degC]."""
    s = Surf()
    for g, P in enumerate(groups):
        s.add(P, g)
    nodes, tris, grp = s.arrays()
    cav = Cavity(nodes, tris, np.asarray(eps)[grp], grp, closed=closed, T_space=T_space, patch_size=kw.get("patch_size", 0.0),
                 max_patches=4000,
                 rays=kw.get("rays", 16), obstruction=True, sigma=SIGMA, abs_zero=273.15)
    Tn = np.zeros(len(nodes))
    for g, t in enumerate(T):
        Tn[np.unique(tris[grp == g])] = t
    f, qface, _, _ = cav.evaluate(Tn)
    return np.bincount(grp, qface, minlength=len(groups)), f, cav


def network(e1, e2, T1, T2, Ts, F12, A):
    """Two equal facing plates and space: the classical net radiation method (uniform radiosity per plate) -> heat into each."""
    E = [SIGMA * (t + 273.15) ** 4 for t in (T1, T2, Ts)]
    M = np.array([[1, -(1 - e1) * F12], [-(1 - e2) * F12, 1]])
    b = np.array([e1 * E[0] + (1 - e1) * (1 - F12) * E[2], e2 * E[1] + (1 - e2) * (1 - F12) * E[2]])
    J = np.linalg.solve(M, b)
    H = np.array([F12 * J[1] + (1 - F12) * E[2], F12 * J[0] + (1 - F12) * E[2]])
    return -A * np.array([e1, e2]) * (np.array(E[:2]) - H)


def squares(L, gap, n):
    return [rect((0, 0, 0), (L, 0, 0), (0, L, 0), n, n), rect((0, 0, gap), (L, 0, 0), (0, L, 0), n, n, flip=True)]


def test_large_parallel_plates_net_flux():
    e1, e2, T1, T2 = 0.8, 0.3, 300.0, 20.0
    L = 1000.0
    q, f, cav = exchange(squares(L, 2.0, 4), [e1, e2], [T1, T2], closed=False, T_space=T2, patch_size=2 * L)
    K = 273.15
    infinite = SIGMA * ((T1 + K) ** 4 - (T2 + K) ** 4) / (1 / e1 + 1 / e2 - 1) * L * L
    assert len(cav.A) == 2
    # facets 125 times the gap: the refined outer rule (at most 4^4 sub-triangles) leaves 8e-4
    assert q == pytest.approx(network(e1, e2, T1, T2, T2, parallel_rects(L, L, 2.0), L * L), rel=1.5e-3)
    # 1.6 % above: the edge gap (1 - F12 = 0.4 %) sees black space directly, much better than the reflecting plate 2
    assert -q[0] == pytest.approx(infinite, rel=2e-2) and -q[0] > infinite
    assert f.sum() == pytest.approx(q.sum(), rel=1e-12)               # nodal heat = face heat


def test_finite_parallel_squares_open_to_space_against_the_three_surface_network():
    """Two 10 x 10 squares 5 apart, the rest to space at 3 K: hand radiosity with the catalogue view factor (one patch per
    square = the uniform radiosity of the hand method); black plates = exact for any patch size."""
    e1, e2, T1, T2, Ts = 0.7, 0.4, 150.0, 40.0, -270.15
    ref = network(e1, e2, T1, T2, Ts, parallel_rects(10, 10, 5), 100.0)
    q, _, _ = exchange(squares(10.0, 5.0, 6), [e1, e2], [T1, T2], closed=False, T_space=Ts, patch_size=20.0)
    assert q == pytest.approx(ref, rel=1e-4)
    q, _, _ = exchange(squares(10.0, 5.0, 6), [1.0, 1.0], [T1, T2], closed=False, T_space=Ts)
    assert q == pytest.approx(network(1.0, 1.0, T1, T2, Ts, parallel_rects(10, 10, 5), 100.0), rel=1e-5)


def test_concentric_spheres_net_exchange_and_closed_energy_balance():
    e1, e2, T1, T2, r1, r2 = 0.6, 0.5, 200.0, 0.0, 4.0, 10.0
    q, f, cav = exchange([sphere(r1, 2), sphere(r2, 2, inward=True)], [e1, e2], [T1, T2], closed=True, rays=32)
    A1, A2 = cav.Af[:320].sum(), cav.Af[320:].sum()
    ref = SIGMA * A1 * ((T1 + 273.15) ** 4 - (T2 + 273.15) ** 4) / (1 / e1 + A1 / A2 * (1 / e2 - 1))
    assert -q[0] == pytest.approx(ref, rel=2e-3)
    assert abs(q.sum()) < 1e-12 * abs(q[0])                           # closed: what one sphere loses the other gains


def test_long_concentric_cylinders():
    e1, e2, T1, T2, r1, r2, L = 0.9, 0.8, 120.0, 10.0, 3.0, 6.0, 240.0
    q, _, cav = exchange([cylinder(r1, L, 16, 8), cylinder(r2, L, 16, 8, inward=True)], [e1, e2], [T1, T2], closed=False,
                         T_space=T2)
    A1 = cav.Af[:256].sum()                                           # the polygonal inner cylinder
    ref = SIGMA * A1 * ((T1 + 273.15) ** 4 - (T2 + 273.15) ** 4) / (1 / e1 + r1 / r2 * (1 / e2 - 1))
    assert -q[0] == pytest.approx(ref, rel=1e-2)                      # open ends (L / r2 = 40)


def test_patches_limit_and_grouping():
    P = rect((0, 0, 0), (10, 0, 0), (0, 10, 0), 8, 8)
    with pytest.raises(ViewFactorError, match="max_patches"):
        s = Surf()
        s.add(P, 0)
        nodes, tris, grp = s.arrays()
        Cavity(nodes, tris, np.ones(len(tris)), grp, closed=False, T_space=0.0, patch_size=0.0, max_patches=10, rays=4,
               obstruction=True, sigma=SIGMA, abs_zero=273.15)
    G, cav = factors(P, rect((0, 0, 5), (10, 0, 0), (0, 10, 0), 8, 8, flip=True), patch_size=5.0)
    assert len(cav.A) == 8                                            # 2 x 2 cubes per square
    assert G[0, 1] == pytest.approx(parallel_rects(10, 10, 5), rel=2e-3)


def test_view_factors_of_bare_facets():
    V = rect((0, 0, 0), (10, 0, 0), (0, 10, 0), 2, 2)[:, SUB[:1]].reshape(-1, 3, 3)
    F, Fs, A, st = view_factors(V, np.zeros(len(V), int), 1, closed=False)
    assert F[0, 0] == 0.0 and Fs[0] == 1.0                            # a plane does not see itself


# ------------------------------------------------------------------------------------------------ heat analyses
def two_plates(gap=5.0, t=2.0, n=(2, 2, 1)):
    """Plate A z in [0, t], plate B z in [t + gap, 2 t + gap]; faces 1-6 of A, 7-12 of B (box face numbers + 6)."""
    import dataclasses as dc

    from tests.helpers import box_mesh
    a = box_mesh((10.0, 10.0, t), n)
    b = box_mesh((10.0, 10.0, t), n)
    nn = len(a.nodes)
    nodes = np.vstack([a.nodes, b.nodes + [0.0, 0.0, t + gap]])
    tp = b.tri_parts.copy()
    tp[tp >= 0] = 1
    return dc.replace(a, nodes=nodes, tets=np.vstack([a.tets, b.tets + nn]),
                      tet_part=np.concatenate([a.tet_part, np.ones(len(b.tets), np.int32)]), part_names=["A", "B"],
                      tris=np.vstack([a.tris, b.tris + nn]), tri_face=np.concatenate([a.tri_face, b.tri_face + 6]),
                      tri_parts=np.vstack([a.tri_parts, tp]), key=f"two_plates{gap}{t}{n}")


def heat_project(type_, supports, settings=None, k=50.0):
    from feab.model import Analysis, LoadCase, Project, Selection, load_feature
    p = Project.from_json('{"materials": [{"name": "Steel", "E": 210000.0, "rho": 7.85e-09, "k": %r, "cp": 460.0, '
                          '"alpha": 1.2e-05}]}' % k)
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 13)]
    p.analyses = [Analysis(name="A", type=type_, supports=[load_feature(s) for s in supports], cases=[LoadCase(name="C", loads=[])],
                           settings=settings or {})]
    return p


def run_heat(mod, p, mesh):
    from feab.discrete import build
    dm = build(p, mesh, p.analyses[0], mod.PHYSICS, None, {**mod.SETTINGS, **p.analyses[0].settings})
    return mod.solve(dm)


def cav(eps, patch_size=0.0, closed=False, **kw):
    return {"kind": "cavity_radiation", "selections": ["F6", "F11"], "emissivity": eps, "patch_size": patch_size, "closed": closed,
            **kw}


def test_steady_heat_two_plates_against_the_network_with_conduction():
    from scipy.optimize import fsolve

    from feab.analyses import heat
    T1, T2, e1, e2, k, t = 300.0, 20.0, 0.8, 0.5, 50.0, 2.0
    m = two_plates(t=t)
    p = heat_project("heat", [{"kind": "temperature", "selection": "F5", "value": T1},
                              {"kind": "temperature", "selection": "F12", "value": T2}, cav([e1, e2], patch_size=50.0)], k=k)
    r = run_heat(heat, p, m)
    F12 = parallel_rects(10, 10, 5)

    def eqs(x):
        q = network(e1, e2, x[0], x[1], -270.15, F12, 100.0) / 1e3          # W into each face
        return [k * (T1 - x[0]) / (t * 1e-3) * 1e-4 + q[0], q[1] - k * (x[1] - T2) / (t * 1e-3) * 1e-4]
    Ts1, Ts2 = fsolve(eqs, [T1, T2], xtol=1e-14)
    ref = network(e1, e2, Ts1, Ts2, -270.15, F12, 100.0) / 1e3
    h = r.heat["C"]
    assert h["F6"] == pytest.approx(ref[0], rel=1e-5) and h["F11"] == pytest.approx(ref[1], rel=1e-5)
    assert h["F5"] == pytest.approx(-ref[0], rel=1e-5)                        # conduction = what the face radiates
    assert r.balance["C"] < 1e-8
    st = r.info["cavity_radiation"][0]
    assert st["patches"] == 2 and r.info["nonlinear"]["iterations"]["C"] <= 15


def test_steady_heat_energy_balance_with_space_and_one_patch_per_face():
    from feab.analyses import heat
    m = two_plates(gap=3.0)
    # an open cavity with one patch per mesh face; plate B only radiates: its heat in = its loss to space
    p = heat_project("heat", [{"kind": "temperature", "selection": "F5", "value": 200.0}, cav([0.9, 0.9])], k=20.0)
    r = run_heat(heat, p, m)
    h = r.heat["C"]
    assert r.balance["C"] < 1e-8
    assert h["F6"] < 0 and h["F11"] <= 1e-9 * abs(h["F5"])                   # B loses heat to 3 K space (F11 is round-off)
    assert h["F5"] == pytest.approx(-(h["F6"] + h["F11"]), rel=1e-8)          # all heat leaves through the cavity to space
    assert r.info["cavity_radiation"][0]["patches"] == 16


def test_transient_heat_reaches_the_steady_state():
    from feab.analyses import heat, transient_heat
    m = two_plates(t=1.0)
    sup = [{"kind": "temperature", "selection": "F5", "value": 250.0}, cav([0.8, 0.6], patch_size=50.0)]
    rs = run_heat(heat, heat_project("heat", sup), m)
    rt = run_heat(transient_heat, heat_project("transient_heat", sup, {"end_time": 6000.0, "dt": 200.0, "frames": 3,
                                                                       "initial_temperature": 20.0}), m)
    B = m.tet_part[np.arange(len(m.tets))] == 1
    nb = np.unique(m.tets[B])
    TB_s, TB_t = rs.temperature("C")[nb].mean(), rt.T[nb, -1, 0].mean()
    assert TB_t > 20.0 + 0.99 * (TB_s - 20.0)                                 # long against the time constant
    assert TB_t == pytest.approx(TB_s, rel=1e-3)
    assert rt.info["nonlinear"]["max_iterations_per_step"] <= 12
    assert np.all(np.diff(rt.T[nb, :, 0].mean(axis=0)) > 0)                 # B warms up monotonically


def test_cavity_feature_checks():
    from feab.model import SchemaError
    with pytest.raises(SchemaError, match="one per selection"):
        heat_project("heat", [cav([0.5, 0.5, 0.5])])
    with pytest.raises(SchemaError, match="between 0 and 1"):
        heat_project("heat", [cav([1.5])])
    from feab.analyses import heat
    from feab.analyses.heat import NonlinearError
    p = heat_project("heat", [{"kind": "temperature", "selection": "F5", "value": 20.0}, cav([0.5], max_patches=3)])
    with pytest.raises(NonlinearError, match="max_patches"):
        run_heat(heat, p, two_plates())


def test_cavity_with_radiation_to_the_ambient_and_explicit_transient():
    from feab.analyses import heat, transient_heat
    m = two_plates(t=1.0)
    sup = [{"kind": "temperature", "selection": "F5", "value": 250.0}, cav([0.8, 0.6], patch_size=50.0),
           {"kind": "radiation", "selection": "F12", "emissivity": 0.5, "ambient": 20.0}]
    r = run_heat(heat, heat_project("heat", sup), m)
    h = r.heat["C"]
    assert r.balance["C"] < 1e-8
    assert h["F12"] < 0 and h["F11"] > 0                                     # B: heated by the cavity, cooled to the ambient
    assert h["F5"] + h["F6"] + h["F11"] + h["F12"] == pytest.approx(0.0, abs=1e-8 * h["F5"])   # steady: the heats sum to 0
    st = {"end_time": 40.0, "dt": 4.0, "frames": 2, "initial_temperature": 20.0}
    ri = run_heat(transient_heat, heat_project("transient_heat", sup, {**st, "theta": 1.0}), m)   # CN oscillates after the jump
    re = run_heat(transient_heat, heat_project("transient_heat", sup, {**st, "theta": 0.0}), m)
    assert re.info["substeps"] >= 1 and re.info["radiation_bound_per_K3"] > 0
    B = np.unique(m.tets[m.tet_part == 1])
    rise_i, rise_e = ri.T[B, -1, 0].mean() - 20.0, re.T[B, -1, 0].mean() - 20.0
    assert rise_i > 0.5 and rise_e == pytest.approx(rise_i, rel=1e-2)


def test_space_temperature_time_curve_in_transient_heat():
    from feab.analyses import heat, transient_heat
    m = two_plates(t=1.0)
    st = {"end_time": 2000.0, "dt": 200.0, "frames": 2, "initial_temperature": 20.0}
    B = np.unique(m.tets[m.tet_part == 1])

    def run(mod, space, curve=None, settings=None):
        c = cav([0.8, 0.6], patch_size=50.0, space_temperature=space, **({"curve": curve} if curve else {}))
        r = run_heat(mod, heat_project(mod.__name__.rsplit(".", 1)[1], [{"kind": "temperature", "selection": "F5",
                                                                           "value": 150.0}, c], settings), m)
        return r, (r.T[B, -1, 0] if mod is transient_heat else r.temperature("C")[B]).mean()

    two = {"shape": "table", "points": [(0.0, 2.0), (2000.0, 2.0)]}
    _, T100 = run(transient_heat, 100.0, settings=st)
    r200, T200 = run(transient_heat, 200.0, settings=st)
    rc, Tc = run(transient_heat, 100.0, two, st)                              # value * a(t) = 200 degC at all times
    assert Tc == pytest.approx(T200, rel=1e-12)
    assert rc.heat["C"]["F11"] == pytest.approx(r200.heat["C"]["F11"], rel=1e-10)
    ramp = {"shape": "table", "points": [(0.0, 1.0), (2000.0, 2.0)]}
    _, Tr = run(transient_heat, 100.0, ramp, st)
    assert T100 + 0.05 * (T200 - T100) < Tr < T200 - 0.05 * (T200 - T100)  # between the two constant spaces
    _, Ts = run(heat, 100.0, two)                                            # the steady analysis uses factor 1
    _, Ts100 = run(heat, 100.0)
    assert Ts == pytest.approx(Ts100, rel=1e-12)
    with pytest.raises(Exception, match="below absolute zero"):
        run(transient_heat, -200.0, two, st)


def test_ray_pairing_is_a_permutation_for_every_ray_count():
    """Sample i of patch P is paired with sample (s i + 1) mod nr of Q; s must be coprime with nr (5 failed for 10, 20)."""
    from feab.kernel import cavity
    assert cavity._coprime_stride(16) == 5                       # the default 16 rays keep the earlier pairing
    for nr in range(1, 65):
        s = cavity._coprime_stride(nr)
        assert sorted((s * i + 1) % nr for i in range(nr)) == list(range(nr))


def test_cavity_refuses_faces_counted_twice():
    """A face in two selections of one cavity, or a face both in a cavity and under radiation to the ambient, would radiate
    twice: refused with a clear error."""
    from feab.analyses import heat
    from feab.discrete import DiscretizationError
    from feab.model import Selection
    m = two_plates()
    temp = {"kind": "temperature", "selection": "F5", "value": 200.0}
    p = heat_project("heat", [temp, {"kind": "cavity_radiation", "selections": ["F6", "F11", "X"], "emissivity": [0.5]}])
    p.selections.append(Selection(name="X", faces=[6]))
    with pytest.raises(DiscretizationError, match="share faces"):
        run_heat(heat, p, m)
    for order in (0, 1):
        sup = [cav([0.5]), {"kind": "radiation", "selection": "F6", "emissivity": 0.5, "ambient": 20.0}]
        p = heat_project("heat", [temp] + (sup if order == 0 else sup[::-1]))
        with pytest.raises(DiscretizationError, match="not in both"):
            run_heat(heat, p, m)


@pytest.mark.parametrize("patch_size,tol", [(0.0, 0.02), (2.5, 0.04), (5.0, 0.06)])
def test_half_a_screen_between_patches_of_many_facets(patch_size, tol):
    """Squares 10 x 10 at the distance 5 with a screen over one half at mid height: F12 = 0.2071 (Monte Carlo, 1 %). The rays of a
    large patch used to start in its first facets only."""
    lower, upper = rect([0, 0, 0], [10, 0, 0], [0, 10, 0], 8, 8), rect([0, 0, 5], [10, 0, 0], [0, 10, 0], 8, 8, flip=True)
    screen = [rect([0, 0, 2.5], [5, 0, 0], [0, 10, 0], 4, 8, flip=f) for f in (False, True)]
    G, _ = factors(lower, upper, *screen, patch_size=patch_size)
    assert G[0, 1] == pytest.approx(0.2071, rel=tol)


def test_a_cavity_where_nothing_radiates_is_refused():
    L = 10.0
    with pytest.raises(ValueError, match="emissivity 0"):
        exchange([rect((0, 0, 0), (0, L, 0), (L, 0, 0), 2, 2), rect((0, 0, L), (L, 0, 0), (0, L, 0), 2, 2)], [0.0, 0.0], [0.0, 100.0], False)
