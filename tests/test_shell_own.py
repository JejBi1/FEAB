"""The own solver of the mixed model (shell_static / shell_modal with the setting solver 'feab', feab/analyses/_mixed.py)
and its shell element (feab/kernel/shell.py): patch tests and benchmarks of the element, the rigid shell-solid joint, the
frame members of any section and release against the own frame kernel, truss members, and the comparison with CalculiX."""
import math

import numpy as np
import pytest
pytestmark = pytest.mark.slow
import scipy.sparse as sp
import scipy.sparse.linalg as sla

from feab.app.session import Session
from feab.discrete import DiscretizationError
from feab.kernel import shell as SH
from feab.post import EquilibriumError
from tests.test_shell_beams import E, NU, RHO, extension, needs_ccx, session


# ------------------------------------------------------------------------------------------------ the element
def tri6_rect(a, b, nx, ny):
    """Structured tri6 mesh of [0, a] x [0, b] (z = 0), FEAB node order (corners, mid-sides 0-1, 1-2, 2-0)."""
    gx, gy = 2 * nx + 1, 2 * ny + 1
    X = np.array([[a * i / (gx - 1), b * j / (gy - 1), 0.0] for j in range(gy) for i in range(gx)])
    tris = []
    for j in range(ny):
        for i in range(nx):
            p = lambda di, dj: (2 * j + dj) * gx + 2 * i + di      # noqa: E731
            tris.append([p(0, 0), p(2, 0), p(2, 2), p(1, 0), p(2, 1), p(1, 1)])
            tris.append([p(0, 0), p(2, 2), p(0, 2), p(1, 1), p(1, 2), p(0, 1)])
    return X, np.array(tris)


def assemble(X, tris, E_, nu, t):
    C = SH.plane_stress(np.full(len(tris), E_), np.full(len(tris), nu))
    ABD = SH.section_ABD(t * C, np.zeros_like(C), t ** 3 / 12 * C, np.zeros(len(tris)))
    Ke, _ = SH.element_K(X[tris], ABD, np.full(len(tris), E_ / (2 * (1 + nu)) * t))
    dofs = (6 * tris[:, :, None] + np.arange(6)).reshape(len(tris), 36)
    n = 6 * len(X)
    K = sp.coo_matrix((Ke.ravel(), (np.repeat(dofs, 36, axis=1).ravel(), np.tile(dofs, (1, 36)).ravel())), shape=(n, n)).tocsr()
    fac = tris[:, SH.TRI6_SUB].reshape(-1, 3)
    P = X[fac]
    area = 0.5 * np.linalg.norm(np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), axis=1)
    load = np.zeros(len(X))
    np.add.at(load, fac.ravel(), np.repeat(area / 3, 3))
    return K, load


def solve(K, F, fixed):
    free = np.setdiff1d(np.arange(K.shape[0]), fixed)
    u = np.zeros(K.shape[0])
    u[free] = sla.spsolve(K[free][:, free].tocsc(), F[free])
    return u


def test_patch_tests_of_the_element():
    """DKT: a quadratic w gives its constant curvature exactly; the element has exactly six rigid-body modes; the membrane
    reproduces a constant strain."""
    X6 = np.array([[[0.0, 0, 0], [3.0, 0.4, 0], [1.2, 2.5, 0], [1.5, 0.2, 0], [2.1, 1.45, 0], [0.6, 1.25, 0]]])
    C = SH.plane_stress([E], [NU])
    ABD = SH.section_ABD(2 * C, np.zeros((1, 3, 3)), 8 / 12 * C, np.zeros(1))
    K, axes = SH.element_K(X6, ABD, np.array([E / 2.6 * 2]))
    ev, V = np.linalg.eigh(K[0])
    zero = np.abs(ev) < 1e-9 * ev.max()
    # 6 rigid modes and, in a lone element, 2 of the drilling rotations alone (4 facet penalties on 6 node rotations;
    # in a mesh the shared nodes hold them): the zero space has rank 6 outside the drilling DOFs
    assert zero.sum() <= 8
    other = np.setdiff1d(np.arange(36), 6 * np.arange(6) + 5)
    assert np.linalg.matrix_rank(V[other][:, zero], tol=1e-8) == 6
    a, b, c = 0.3, -0.2, 0.15
    xy = X6[0, :3, :2]
    U = np.array([[a * x * x / 2 + b * y * y / 2 + c * x * y, b * y + c * x, -(a * x + c * y)] for x, y in xy]).ravel()
    for pt in ((0.2, 0.3), (1 / 3, 1 / 3)):
        assert np.allclose(SH.dkt_B(xy[None], *pt)[0] @ U, [-a, -b, -2 * c], atol=1e-12)
    u = np.zeros(36)
    for k, (x, y, _) in enumerate(X6[0]):
        u[6 * k:6 * k + 2] = 0.1 * x + 0.2 * y, -0.05 * x + 0.3 * y
    eps, _ = SH.element_strains(X6, u[None], axes)
    R = axes[0, 0][:2, :2]                                         # element axes x, y (rows) in the plane
    e = R @ np.array([[0.1, 0.075], [0.075, 0.3]]) @ R.T
    assert np.allclose(eps[0], [e[0, 0], e[1, 1], 2 * e[0, 1]], atol=1e-12)


def test_plates_strip_and_roof():
    """Benchmarks: simply supported and clamped square plate under uniform load against Kirchhoff (16 x 16: 0.9994, 1.002),
    a cantilever strip bent in its plane against Timoshenko (20 x 2: 0.9965), the Scordelis-Lo roof (8 x 8: 1.0008 of
    0.3024)."""
    t, a, q = 1.0, 100.0, 0.01
    D = E * t ** 3 / (12 * (1 - NU ** 2))
    X, tris = tri6_rect(a, a, 16, 16)
    K, load = assemble(X, tris, E, NU, t)
    F = np.zeros(K.shape[0])
    F[2::6] = q * load
    edge = np.nonzero((X[:, 0] < 1e-9) | (X[:, 0] > a - 1e-9) | (X[:, 1] < 1e-9) | (X[:, 1] > a - 1e-9))[0]
    inplane = np.concatenate([6 * np.arange(len(X)) + c for c in (0, 1, 5)])
    c = int(np.argmin(np.linalg.norm(X - [a / 2, a / 2, 0], axis=1)))
    u = solve(K, F, np.concatenate([inplane, 6 * edge + 2]))
    assert abs(u[6 * c + 2] / (0.00406235 * q * a ** 4 / D) - 1) < 1e-3
    u = solve(K, F, np.concatenate([inplane, 6 * edge + 2, 6 * edge + 3, 6 * edge + 4]))
    assert abs(u[6 * c + 2] / (0.00126532 * q * a ** 4 / D) - 1) < 3e-3
    L, b, P = 100.0, 10.0, 1.0
    X, tris = tri6_rect(L, b, 20, 2)
    K, _ = assemble(X, tris, E, NU, t)
    root, tip = np.nonzero(X[:, 0] < 1e-9)[0], np.nonzero(X[:, 0] > L - 1e-9)[0]
    F = np.zeros(K.shape[0])
    F[6 * tip + 1] = P / len(tip)
    u = solve(K, F, (6 * root[:, None] + np.arange(6)).ravel())
    ref = P * L ** 3 / (3 * E * t * b ** 3 / 12) + P * L / (5 / 6 * E / (2 * (1 + NU)) * b * t)
    assert abs(u[6 * tip + 1].mean() / ref - 1) < 0.005
    Xp, tris = tri6_rect(25.0, 40.0, 8, 8)                       # quarter roof: x along the axis, the angle in degrees
    th = np.radians(Xp[:, 1])
    X = np.column_stack([Xp[:, 0], 25.0 * np.sin(th), 25.0 * np.cos(th)])
    K, load = assemble(X, tris, 4.32e8, 0.0, 0.25)
    F = np.zeros(K.shape[0])
    F[2::6] = -90.0 * load
    x0, x1, crown = (np.nonzero(m)[0] for m in (X[:, 0] < 1e-9, X[:, 0] > 25 - 1e-9, Xp[:, 1] < 1e-9))
    fixed = np.unique(np.concatenate([6 * x0 + 1, 6 * x0 + 2, 6 * x1, 6 * x1 + 4, 6 * x1 + 5, 6 * crown + 1, 6 * crown + 3,
                                      6 * crown + 5]))
    u = solve(K, F, fixed)
    pt = int(np.argmin(np.linalg.norm(Xp[:, :2] - [25.0, 40.0], axis=1)))
    assert abs(-u[6 * pt + 2] / 0.3024 - 1) < 0.01


# ------------------------------------------------------------------------------------------------ the solver
def plate_on_block(tmp_path):
    from tests.test_shell_mixed import model
    tmp_path.mkdir(parents=True, exist_ok=True)
    return model(tmp_path)[0]


def test_rigid_shell_solid_joint(tmp_path):
    """A plate 20 x 30 x 2 standing on a stiff block: with the joint 'rigid' its edge rotates with the block (a clamp):
    a transverse tip force bends it as a cantilever (F L^3 / 3 E I: 1.0002), the axial stiffness is the plate's (1.0001,
    no local compliance), the first frequency is the cantilever's; with the joint 'hinge' the transverse load is a
    mechanism and the first mode is a rigid one."""
    from tests.test_shell_mixed import B, L, T
    s = plate_on_block(tmp_path)
    for name, joint in (("R", "rigid"), ("H", "hinge")):
        s.run("add_analysis", name=name, type="shell_static", solver="feab", joint=joint)
        s.run("add_support", analysis=name, kind="shell_support", selection="Bottom", type="fixed")
        s.run("add_load", analysis=name, case="Bend", kind="shell_force", selection="Top", F=[0, 1.0, 0])
        s.run("add_load", analysis=name, case="Axial", kind="shell_force", selection="Top", F=[0, 0, 100.0])
    s.run("solve", analysis="R")
    r = s.results("R")
    m = s._mesh_for()
    plate = np.unique(m.tris[m.tri_parts[:, 0] == 1])
    top = plate[np.isclose(m.nodes[plate, 2], 40.0)]
    assert abs(r.U[top, 1, 0].mean() / (L ** 3 / (3 * E * B * T ** 3 / 12)) - 1) < 2e-3
    assert abs(r.U[top, 2, 1].mean() / (100 * L / (E * B * T)) - 1) < 2e-3
    assert r.info["rigid_joint_nodes"] == 17 and max(r.equilibrium.values()) < 1e-9
    assert r.reactions["Bend"]["Bottom"][1] == pytest.approx(-1.0, rel=1e-9)
    with pytest.raises(EquilibriumError, match="mechanism"):
        s.run("solve", analysis="H")
    for name, joint in (("MR", "rigid"), ("MH", "hinge")):
        s.run("add_analysis", name=name, type="shell_modal", modes=2, solver="feab", joint=joint)
        s.run("add_support", analysis=name, kind="shell_support", selection="Bottom", type="fixed")
        s.run("solve", analysis=name)
    f1 = 1.875104 ** 2 / (2 * math.pi * L ** 2) * math.sqrt(E * B * T ** 3 / 12 / (RHO * B * T))
    assert abs(s.results("MR").frequencies[0] / f1 - 1) < 0.005                    # measured -0.16 %
    assert s.results("MH").frequencies[0] < 1e-3 * s.results("MH").frequencies[1]
    with pytest.raises(DiscretizationError, match="own solver"):
        s.run("add_analysis", name="C", type="shell_static", joint="rigid", solver="calculix")
        s.run("add_support", analysis="C", kind="shell_support", selection="Bottom", type="fixed")
        s.run("add_load", analysis="C", case="A", kind="shell_force", selection="Top", F=[0, 0, 1.0])
        s.run("solve", analysis="C")


@pytest.mark.parametrize("sec", [{"shape": "i", "dims": {"h": 20, "b": 10, "tw": 1.0, "tf": 1.5}},
                                 {"shape": "angle", "dims": {"h": 20, "b": 12, "t": 2.0}}, {"profile": "UPE 80"}])
def test_members_of_any_section_and_release(tmp_path, sec):
    """Two members J - M - T from a strip node (held by a frame support), the second with My released at M, T pinned:
    I, L (principal axes) and U profiles; node force and moment at M and gravity; the displacement of M and the end forces
    = the own frame kernel (frame_static) to 1e-10; the released moment is zero."""
    frame = dict(nodes=[{"name": "J", "xyz": [50, 5, 0]}, {"name": "M", "xyz": [80, 5, 10]}, {"name": "T", "xyz": [110, 25, 10]}],
                 sections=[{"name": "S", "material": "Steel", **sec}],
                 members=[{"name": "a", "start": "J", "end": "M", "section": "S"},
                          {"name": "b", "start": "M", "end": "T", "section": "S", "release_start": ["My"]}])
    s = session(tmp_path / "m", "occ.addRectangle(0, 0, 0, 50, 10)", 2.5, 2.0)
    s.run("set_frame", **frame)
    s2 = Session(workdir=tmp_path / "f", in_process=True)
    s2.run("add_material", name="Steel", E=E, nu=NU, rho=RHO)
    s2.run("set_frame", **frame)
    for ss, name, typ, grav in ((s, "A", "shell_static", "shell_acceleration"), (s2, "S", "frame_static", "frame_acceleration")):
        ss.run("add_analysis", name=name, type=typ, **({"beams": 1, "solver": "feab"} if ss is s else {}))
        if ss is s:
            ss.run("add_support", analysis=name, kind="shell_support", selection="Root", type="fixed")
        ss.run("add_support", analysis=name, kind="frame_support", node="J")
        ss.run("add_support", analysis=name, kind="frame_support", node="T", fixed=["ux", "uy", "uz"])
        ss.run("add_load", analysis=name, case="F", kind="node_load", node="M", force=[10.0, -20.0, -30.0], moment=[100.0, 0, 50.0])
        ss.run("add_load", analysis=name, case="G", kind=grav, a=[0, 0, -9810.0])
        ss.run("solve", analysis=name)
    r, f = s.results("A"), s2.results("S")
    M = r.info["beams"]["joints"]["M"]
    for k, c in enumerate(("F", "G")):
        ref = f.node("M", c)[:3]
        assert np.linalg.norm(r.U[M, :, k] - ref) < 1e-10 * np.linalg.norm(ref)
    a0 = [r.beam_forces["F"]["a"][q][0] for q in ("N", "Vy", "Vz", "T", "My", "Mz")]
    assert np.allclose(a0, -f.end_forces[0][:6, 0], rtol=1e-9, atol=1e-9)
    assert abs(r.beam_forces["F"]["b"]["My"][0]) < 1e-8


def test_truss_member_and_moments_on_inclined_members(tmp_path):
    """A truss member of the own solver: elongation F L / (E A) and N = F exactly, half of its weight at each end."""
    D, t, Lb, F = 12.0, 1.5, 50.0, 100.0
    A = math.pi / 4 * (D ** 2 - (D - 2 * t) ** 2)
    s = extension(tmp_path, member={"kind": "truss", "segments": 0})
    s.run("add_analysis", name="A", type="shell_static", beams=1, solver="feab")
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_support", analysis="A", kind="frame_support", node="T", fixed=["uy", "uz"])
    s.run("add_load", analysis="A", case="F", kind="node_load", node="T", force=[F, 0, 0])
    s.run("add_load", analysis="A", case="G", kind="shell_acceleration")
    s.run("solve", analysis="A")
    r = s.results("A")
    J, T = r.info["beams"]["joints"]["J"], r.info["beams"]["joints"]["T"]
    assert abs((r.U[T, 0, 0] - r.U[J, 0, 0]) / (F * Lb / (E * A)) - 1) < 1e-10
    assert r.beam_forces["F"]["Arm"]["N"] == pytest.approx([F, F], rel=1e-10)
    assert abs(r.reactions["G"]["frame node T"][2] / (RHO * 9810 * A * Lb / 2) - 1) < 1e-9


@needs_ccx
def test_against_calculix(tmp_path):
    """The same models in CalculiX (S6, B32R) and in the own solver: a cantilever plate strip (out of plane 0.17 % at
    t 1: DKT has no transverse shear; in plane 1e-5), its modes (first 0.1 %), the stiffened strip (Timoshenko: CalculiX
    -0.06 %, own +0.01 %)."""
    from tests.test_shell_beams import G, stiffened
    out = {}
    for solver in ("calculix", "feab"):
        s = session(tmp_path / solver, "occ.addRectangle(0, 0, 0, 100, 10)", 2.5, 1.0)
        s.run("add_selection", name="Tip", plane={"point": [100, 0, 0], "normal": [1, 0, 0], "tol": 1e-6})
        s.run("add_analysis", name="A", type="shell_static", solver=solver)
        s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
        s.run("add_load", analysis="A", case="Z", kind="shell_force", selection="Tip", F=[0, 0, -1.0])
        s.run("add_load", analysis="A", case="Y", kind="shell_force", selection="Tip", F=[0, -1.0, 0])
        s.run("add_analysis", name="M", type="shell_modal", modes=3, solver=solver)
        s.run("add_support", analysis="M", kind="shell_support", selection="Root", type="fixed")
        s.run("solve", analysis="A")
        s.run("solve", analysis="M")
        r = s.results("A")
        tip = np.abs(s._mesh_for().nodes[:, 0] - 100) < 1e-9
        out[solver] = (r.U[tip, 2, 0].mean(), r.U[tip, 1, 1].mean(), s.results("M").frequencies[0])
        st = stiffened(tmp_path / f"st{solver}")
        st.run("add_analysis", name="A", type="shell_static", beams=1, solver=solver)
        st.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
        st.run("add_load", analysis="A", case="F", kind="node_load", node="T", force=[0, 0, -10.0])
        st.run("solve", analysis="A")
        rs = st.results("A")
        I = 4.0 * 8.0 ** 3 / 12 + 10.0 / 12 / (1 - NU ** 2)
        ref = 10.0 * 100.0 ** 3 / (3 * E * I) + 10.0 * 100.0 / (5 / 6 * G * 32.0)
        assert abs(-rs.U[rs.info["beams"]["joints"]["T"], 2, 0] / ref - 1) < 2e-3
    c, o = out["calculix"], out["feab"]
    assert abs(o[0] / c[0] - 1) < 5e-3 and abs(o[1] / c[1] - 1) < 1e-4 and abs(o[2] / c[2] - 1) < 5e-3


def _both(s, typ, setup, **kw):
    """The same analysis in the own solver and in CalculiX: (own result, CalculiX result)."""
    out = []
    for solver in ("feab", "calculix"):
        name = f"{typ}_{solver}"
        s.run("add_analysis", name=name, type=typ, solver=solver, **kw)
        setup(name)
        s.run("solve", analysis=name)
        out.append(s.results(name))
    return out


@needs_ccx
def test_curved_panel_layup_and_offset_against_calculix(tmp_path):
    """A cylindrical panel R 50, 60 deg, 100 long, t 1 clamped along a straight edge: pressure and gravity (U, the forces
    of the reactions), the first modes of the free panel; a [0 / 90 / 0] CFRP strip and a strip with its mesh on the bottom
    face (offset -0.5). Own solver against CalculiX on the same mesh; the limits hold the measured differences (DKT
    without transverse shear, lumped mass) with a margin."""
    from tests.test_shell import plane
    code = ("p = [occ.addPoint(0, 50 * math.sin(a), 50 * math.cos(a)) for a in (-0.5236, 0.0, 0.5236)]; "
            "c = occ.addPoint(0, 0, 0); arc = occ.addCircleArc(p[0], c, p[2]); occ.extrude([(1, arc)], 100, 0, 0)")
    s = session(tmp_path / "panel", "import math; " + code, 5.0, 1.0)
    plane("Edge", s, 0, 0.0)
    out = {}

    def setup(name):
        s.run("add_support", analysis=name, kind="shell_support", selection="Edge", type="fixed")
        s.run("add_load", analysis=name, case="P", kind="shell_pressure", selection="All", value=0.01)
        s.run("add_load", analysis=name, case="G", kind="shell_acceleration", a=[0, 0, -9810.0])
    s.run("add_selection", name="All", parts=s.run("mesh")["parts"])
    own, ccx = _both(s, "shell_static", setup)
    for k, case in enumerate(own.case_names):
        u_o, u_c = np.linalg.norm(own.U[:, :, k], axis=1).max(), np.linalg.norm(ccx.U[:, :, k], axis=1).max()
        out[case] = u_o / u_c - 1
        assert abs(out[case]) < 0.03, (case, out[case])                     # measured 0.3 %
        rc = np.asarray(ccx.reactions[case]["Edge"][:3])
        assert np.abs(np.asarray(own.reactions[case]["Edge"][:3]) - rc).max() < 1e-5 * np.abs(rc).max()
    mo, mc = _both(s, "shell_modal", lambda name: None, modes=4)
    fo, fc = mo.frequencies[~mo.rigid][:4], mc.frequencies[~mc.rigid][:4]
    assert mo.rigid.sum() == mc.rigid.sum() == 6 and np.abs(fo / fc - 1).max() < 0.03, (fo, fc)
    # a CFRP layup strip and the offset
    s2 = session(tmp_path / "lay", "occ.addRectangle(0, 0, 0, 100, 10)", 2.5, 1.0)
    s2.run("add_material", name="CFRP", model="orthotropic", E=130000.0, E2=9000.0, E3=9000.0, nu=0.3, nu13=0.3, nu23=0.4,
           G12=5000.0, G13=5000.0, G23=3200.0, rho=1.6e-9)
    part = s2.run("mesh")["parts"][0]
    s2.run("set_shell_layup", part=part, reference=[1, 0, 0], plies=[{"material": "CFRP", "thickness": 0.4, "angle": a}
                                                                    for a in (0.0, 90.0, 0.0)])
    s2.run("add_selection", name="Tip", plane={"point": [100, 0, 0], "normal": [1, 0, 0], "tol": 1e-6})

    def tip_load(name):
        s2.run("add_support", analysis=name, kind="shell_support", selection="Root", type="fixed")
        s2.run("add_load", analysis=name, case="Z", kind="shell_force", selection="Tip", F=[0, 0, -1.0])
        s2.run("add_load", analysis=name, case="X", kind="shell_force", selection="Tip", F=[100.0, 0, 0])
    own, ccx = _both(s2, "shell_static", tip_load)
    tip = np.abs(s2._mesh_for().nodes[:, 0] - 100) < 1e-9
    for k in range(2):
        c = 2 if k == 0 else 0
        assert abs(own.U[tip, c, k].mean() / ccx.U[tip, c, k].mean() - 1) < 0.03
    s3 = session(tmp_path / "off", "occ.addRectangle(0, 0, 0, 100, 10)", 2.5, 2.0)
    s3.run("set_shell_thickness", part=s3.run("mesh")["parts"][0], thickness=2.0, offset=-0.5)
    s3.run("add_selection", name="Tip", plane={"point": [100, 0, 0], "normal": [1, 0, 0], "tol": 1e-6})

    def axial(name):
        s3.run("add_support", analysis=name, kind="shell_support", selection="Root", type="fixed")
        s3.run("add_load", analysis=name, case="X", kind="shell_force", selection="Tip", F=[100.0, 0, 0])
    own, ccx = _both(s3, "shell_static", axial)
    tip = np.abs(s3._mesh_for().nodes[:, 0] - 100) < 1e-9
    assert abs(own.U[tip, 0, 0].mean() / ccx.U[tip, 0, 0].mean() - 1) < 0.01
    assert abs(own.reactions["X"]["Root"][4] / ccx.reactions["X"]["Root"][4] - 1) < 1e-4    # the moment of the offset


def test_a_combination_of_shell_cases_is_the_case_of_the_combined_loads(tmp_path):
    """Stresses of both faces, ply failure, member forces and reactions (forces and moments) of a combination against a
    load case that holds the scaled loads themselves."""
    from feab.app.session import CommandError
    s = session(tmp_path, "a = occ.addRectangle(0, 0, 0, 60, 10); c = occ.addRectangle(0, 10, 0, 60, 10); "
                          "occ.fragment([(2, a)], [(2, c)])", 5.0, 1.0)
    part = s.run("mesh")["parts"][0]
    s.run("add_material", name="CFRP", E=70000.0, nu=0.3, model="orthotropic", E2=8000.0, E3=8000.0, nu13=0.3, nu23=0.4, G12=4000.0,
          G13=4000.0, G23=3000.0, rho=1.6e-9, ply_Xt=1500.0, ply_Xc=1000.0, ply_Yt=50.0, ply_Yc=200.0, ply_S=70.0)
    s.run("set_shell_layup", part=part, reference=[1, 0, 0], plies=[{"material": "CFRP", "thickness": 0.25, "angle": a}
                                                                    for a in (0, 90, 90, 0)])
    s.run("set_frame", nodes=[{"name": "R", "xyz": [0, 10, 0]}, {"name": "T", "xyz": [60, 10, 0]}],
          sections=[{"name": "Bar", "material": "Steel", "shape": "rect", "dims": {"b": 2.0, "h": 4.0}}],
          members=[{"name": "Rib", "start": "R", "end": "T", "section": "Bar"}])
    s.run("add_analysis", name="A", type="shell_static", beams=1)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    for case, tip, weight in (("Tip", 1.0, 0.0), ("Weight", 0.0, 1.0), ("Both", 1.5, -2.0)):
        if tip:
            s.run("add_load", analysis="A", case=case, kind="node_load", node="T", force=[3.0 * tip, 0, -5.0 * tip])
        if weight:
            s.run("add_load", analysis="A", case=case, kind="shell_acceleration", a=[0.0, 0.0, -9810.0 * weight])
    s.run("add_combination", analysis="A", name="C", factors={"Tip": 1.5, "Weight": -2.0}, kind="ULS")
    s.run("solve", analysis="A")
    r = s.results("A")
    assert r.case_names == ["Tip", "Weight", "Both", "C"]
    for f in ("U", "S", "vm", "S_top", "S_bot", "rotation"):
        x = getattr(r, f)
        assert np.allclose(x[..., 3], x[..., 2], rtol=0, atol=1e-8 * np.abs(x[..., 2]).max()), f
    size = np.abs(r.reactions["Both"]["Root"]).max()
    assert np.allclose(r.reactions["C"]["Root"], r.reactions["Both"]["Root"], atol=1e-7 * size) and len(r.reactions["C"]["Root"]) == 6
    for k in ("N", "Vz", "My"):
        b = np.array(r.beam_forces["Both"]["Rib"][k])
        assert np.allclose(r.beam_forces["C"]["Rib"][k], b, atol=1e-6 * np.abs(b).max())
    lam = r.info["laminate"]["cases"]
    assert lam["C"]["min_reserve_factor"] == pytest.approx(lam["Both"]["min_reserve_factor"], rel=1e-6)
    env = s.run("envelope", analysis="A", over="all", field="von Mises [MPa]")
    assert env
    s.project.analysis("A").settings["solver"] = "calculix"
    with pytest.raises((CommandError, DiscretizationError), match="own solver"):
        s.run("solve", analysis="A")
    s.close()
