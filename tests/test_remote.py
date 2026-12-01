"""Remote force and moment, remote (rigid) support, supports in local axes and the cylindrical support (no Gmsh)."""
import numpy as np
import pytest

from feab.analyses import modal, static
from feab.discrete import DiscretizationError, build
from feab.kernel import integrate
from feab.kernel.csys import fit_cylinder
from feab.model import CoordinateSystem
from tests.helpers import box_mesh
from tests.test_static import SYM, project

E, NU = 210000.0, 0.3


def solve(p, mesh):
    dm = build(p, mesh, p.analyses[0])
    return dm, static.solve(dm)


def moment_about(nodes, f, p):
    F = f.reshape(-1, 3)
    return np.cross(nodes - p, F).sum(axis=0)


def test_distributing_load_has_the_force_and_moment_of_the_point():
    m = box_mesh((10.0, 20.0, 30.0), (2, 2, 3))
    tris = m.tris[m.tri_face == 6]
    F, M, p = np.array([10.0, -20.0, 30.0]), np.array([500.0, -300.0, 700.0]), np.array([3.0, 4.0, 60.0])
    f = integrate.remote_load(m.nodes, tris, F, M, p)
    assert np.allclose(f.reshape(-1, 3).sum(axis=0), F, rtol=1e-12)
    assert np.allclose(moment_about(m.nodes, f, p), M, rtol=1e-10, atol=1e-9)


def test_remote_force_at_the_centroid_equals_a_force():
    m = box_mesh((10.0, 10.0, 80.0), (2, 2, 8))
    load = {"T": [{"kind": "force", "selection": "F6", "F": [0, 50.0, 0]}]}
    _, a = solve(project([{"kind": "fixed", "selection": "F5"}], load), m)
    rload = {"T": [{"kind": "remote_force", "selection": "F6", "F": [0, 50.0, 0]}]}
    _, b = solve(project([{"kind": "fixed", "selection": "F5"}], rload), m)
    assert np.allclose(a.U, b.U, rtol=1e-12, atol=1e-15)


def test_remote_moment_bends_a_cantilever_like_a_beam():
    """End moment M on a cantilever: the tip deflection M L^2 / (2 E I) (pure bending, no shear)."""
    L, h = 100.0, 10.0
    m = box_mesh((h, h, L), (2, 2, 10))
    M = 1.0e4
    _, r = solve(project([{"kind": "fixed", "selection": "F5"}],
                         {"M": [{"kind": "remote_force", "selection": "F6", "M": [M, 0, 0]}]}), m)
    I = h ** 4 / 12
    tip = np.isclose(m.nodes[:, 2], L)
    assert r.U[tip, 1, 0].mean() == pytest.approx(-M * L ** 2 / (2 * E * I), rel=0.03)
    assert sum(v[1] for v in r.reactions["M"].values()) == pytest.approx(0.0, abs=1e-6)


def test_rigid_remote_force_keeps_the_face_rigid():
    m = box_mesh((10.0, 10.0, 60.0), (2, 2, 6))
    dm, r = solve(project([{"kind": "fixed", "selection": "F5"}],
                          {"T": [{"kind": "remote_force", "selection": "F6", "F": [30, 0, -10], "M": [0, 0, 2000],
                                  "point": [5, 5, 80], "behavior": "rigid"}]}), m)
    top = np.isclose(m.nodes[:, 2], 60.0)
    X, U = m.nodes[top], r.U[top, :, 0]
    A = np.zeros((3 * len(X), 6))                             # u = u0 + theta x x: least squares, exact for a rigid face
    for i, x in enumerate(X):
        A[3 * i:3 * i + 3, :3] = np.eye(3)
        A[3 * i:3 * i + 3, 3:] = -np.array([[0, -x[2], x[1]], [x[2], 0, -x[0]], [-x[1], x[0], 0]])
    sol, *_ = np.linalg.lstsq(A, U.ravel(), rcond=None)
    assert np.abs(A @ sol - U.ravel()).max() < 1e-9 * np.abs(U).max()
    assert r.equilibrium["T"] < 1e-9 and dm.info["constraints"]["rigid_bodies"] == 1


def test_remote_support_clamping_everything_equals_a_fixed_face():
    m = box_mesh((10.0, 10.0, 50.0), (2, 2, 5))
    loads = {"T": [{"kind": "force", "selection": "F6", "F": [10, -20, 5]}]}
    _, a = solve(project([{"kind": "fixed", "selection": "F5"}], loads), m)
    _, b = solve(project([{"kind": "remote_support", "selection": "F5", "rx": 0, "ry": 0, "rz": 0}], loads), m)
    assert np.allclose(a.U, b.U, rtol=1e-9, atol=1e-13)
    assert np.allclose(a.reactions["T"]["F5"], b.reactions["T"]["F5"], rtol=1e-9)


def test_remote_displacement_moves_the_face_and_the_reaction_balances():
    m = box_mesh((10.0, 10.0, 40.0), (2, 2, 4))
    d = 0.02
    sup = SYM[:2] + [{"kind": "displacement", "selection": "F5", "uz": 0},
                     {"kind": "remote_support", "selection": "F6", "ux": None, "uy": None, "uz": d, "rx": 0, "ry": 0, "rz": 0}]
    _, r = solve(project(sup, {"A": []}), m)
    top = np.isclose(m.nodes[:, 2], 40.0)
    assert np.allclose(r.U[top, 2, 0], d, rtol=1e-12)
    rz = r.reactions["A"]["F6"][2] + r.reactions["A"]["F5"][2]
    assert abs(rz) < 1e-8 * abs(r.reactions["A"]["F6"][2]) and r.reactions["A"]["F6"][2] > 0     # it pulls the face up


def test_a_free_body_on_a_remote_support_only_is_accepted_and_modal_sees_the_holds():
    m = box_mesh((10.0, 10.0, 40.0), (2, 2, 4))
    p = project([{"kind": "remote_support", "selection": "F5", "rx": 0, "ry": 0, "rz": 0}], {})
    p.analyses[0].type = "modal"
    dm = build(p, m, p.analyses[0], "structural", None, {**modal.SETTINGS, "modes": 2}, False)
    q = project([{"kind": "fixed", "selection": "F5"}], {})
    q.analyses[0].type = "modal"
    dq = build(q, m, q.analyses[0], "structural", None, {**modal.SETTINGS, "modes": 2}, False)
    assert np.allclose(modal.solve(dm).frequencies[:2], modal.solve(dq).frequencies[:2], rtol=1e-9)


def test_two_rotated_in_plane_components_equal_a_plain_support():
    """Holding x' and y' of a system turned 30 deg about z holds x and y: the equations give the plain solution."""
    m = box_mesh((10.0, 12.0, 30.0), (2, 2, 3))
    loads = {"T": [{"kind": "pressure", "selection": "F6", "value": -5.0}, {"kind": "force", "selection": "F6", "F": [3, 4, 0]}]}
    a30 = np.radians(30)
    plain = [{"kind": "displacement", "selection": "F5", "ux": 0.0, "uy": 0.0, "uz": 0.0}]
    turned = [{"kind": "displacement", "selection": "F5", "uz": 0.0},
              {"kind": "displacement", "selection": "F5", "ux": 0.0, "uy": 0.0, "csys": "Turned"}]
    _, a = solve(project(plain, loads), m)
    p = project(turned, loads)
    p.coordinate_systems = [CoordinateSystem("Turned", x=(np.cos(a30), np.sin(a30), 0.0))]
    dm, b = solve(p, m)
    assert np.allclose(a.U, b.U, rtol=1e-9, atol=1e-13)
    assert np.allclose(a.reactions["T"]["F5"], b.reactions["T"]["F5"], rtol=1e-9, atol=1e-9)


def test_an_inclined_roller_lets_the_face_slide_along_it():
    """A block held in the direction n = (1, 1, 0)/sqrt 2 on its face x = 0 (an inclined roller) and pulled along z: the
    face nodes keep u . n = 0 and the solution stays in equilibrium."""
    m = box_mesh((10.0, 10.0, 20.0), (2, 2, 2))
    p = project([{"kind": "displacement", "selection": "F5", "uz": 0.0},
                 {"kind": "displacement", "selection": "F1", "ux": 0.0, "csys": "Incl"},
                 {"kind": "displacement", "selection": "F3", "uy": 0.0}],
                {"T": [{"kind": "force", "selection": "F6", "F": [0, 0, 100.0]}]})
    p.coordinate_systems = [CoordinateSystem("Incl", x=(1.0, 1.0, 0.0))]
    dm, r = solve(p, m)
    face = np.unique(m.tris[m.tri_face == 1])
    n = np.array([1.0, 1.0, 0.0]) / np.sqrt(2)
    keep = ~np.isclose(m.nodes[face, 1], 0.0)                 # the edge y = 0 is held by F3 as well
    assert np.abs(r.U[face[keep], :, 0] @ n).max() < 1e-12
    assert r.equilibrium["T"] < 1e-9 and dm.info["constraints"]["dependent_dofs"] > 0


def tube_sector(a=20.0, b=40.0, h=10.0, n=(3, 6, 1)):
    """A quarter of a thick tube a < r < b, 0 < theta < 90 deg, 0 < z < h: a box mesh mapped (x -> r, y -> theta) with the
    face numbers of the box: 1 inner, 2 outer, 3 theta = 0, 4 theta = 90 deg, 5 z = 0, 6 z = h."""
    m = box_mesh((1.0, 1.0, h), n)
    r = a + (b - a) * m.nodes[:, 0]
    t = 0.5 * np.pi * m.nodes[:, 1]
    m.nodes = np.column_stack([r * np.cos(t), r * np.sin(t), m.nodes[:, 2]])
    return m


def test_fitted_cylinder():
    m = tube_sector()
    tris = m.tris[m.tri_face == 2]
    idx, nrm = integrate.node_normals(m.nodes, tris)
    c, ax, R, res = fit_cylinder(m.nodes[idx], nrm)
    assert abs(abs(ax[2]) - 1) < 1e-9 and np.allclose(c[:2], 0, atol=1e-9) and R == pytest.approx(40.0, rel=1e-9) and res < 1e-9


@pytest.mark.parametrize("support", ["cylindrical", "csys"])
def test_thick_tube_held_outside_under_inner_pressure_is_lame(support):
    """Plane strain, inner pressure p, the outer surface held radially (u(b) = 0): u = A r + B / r with sigma_r(a) = -p,
    u(b) = 0. Quarter model: symmetry on theta = 0 and 90 deg (plain supports), uz = 0 on both ends."""
    a, b, p = 20.0, 40.0, 10.0
    m = tube_sector(a, b, n=(6, 12, 1))
    outer = ({"kind": "cylindrical_support", "selection": "F2"} if support == "cylindrical"
             else {"kind": "displacement", "selection": "F2", "ux": 0.0, "csys": "Axis"})
    sup = [{"kind": "displacement", "selection": "F3", "uy": 0.0}, {"kind": "displacement", "selection": "F4", "ux": 0.0},
           {"kind": "displacement", "selection": "F5", "uz": 0.0}, {"kind": "displacement", "selection": "F6", "uz": 0.0}, outer]
    pr = project(sup, {"P": [{"kind": "pressure", "selection": "F1", "value": p}]})
    pr.coordinate_systems = [CoordinateSystem("Axis", kind="cylindrical")]
    _, r = solve(pr, m)
    lam, mu = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))
    # sigma_r = 2 (lam + mu) A - 2 mu B / r^2, u(b) = A b + B / b = 0 -> B = -A b^2
    A = -p / (2 * (lam + mu) + 2 * mu * b * b / (a * a))
    B = -A * b * b
    X = m.nodes
    rr = np.hypot(X[:, 0], X[:, 1])
    ur = (r.U[:, 0, 0] * X[:, 0] + r.U[:, 1, 0] * X[:, 1]) / rr
    exact = A * rr + B / rr
    assert np.abs(ur - exact).max() < 2e-3 * np.abs(exact).max()
    outer_nodes = np.isclose(rr, b)
    assert np.abs(ur[outer_nodes]).max() < 1e-12
    assert r.equilibrium["P"] < 1e-9


def test_cylindrical_support_on_a_flat_face_is_refused():
    m = box_mesh((10.0, 10.0, 10.0), (1, 1, 1))
    p = project([{"kind": "cylindrical_support", "selection": "F5"}], {})
    with pytest.raises(DiscretizationError, match="cylindrical"):
        build(p, m, p.analyses[0])


def test_remote_force_needs_a_force_or_moment_and_rigid_needs_constraints():
    from feab.model import SchemaError, load_feature
    with pytest.raises(SchemaError, match="force or a moment"):
        load_feature({"kind": "remote_force", "selection": "A"})
    m = box_mesh((10.0, 10.0, 10.0), (1, 1, 1))
    p = project([{"kind": "fixed", "selection": "F5"}],
                {"T": [{"kind": "remote_force", "selection": "F6", "F": [1, 0, 0], "behavior": "rigid"}]})
    p.analyses[0].type = "fatigue"                          # a post-processing type: no constraint equations
    with pytest.raises(DiscretizationError, match="constraint equations"):
        build(p, m, p.analyses[0], require_support=False)


def test_the_viewer_marks_the_reference_point():
    from feab.ui.scene import setup_markers
    m = box_mesh((10.0, 10.0, 20.0), (1, 1, 2))
    p = project([{"kind": "remote_support", "selection": "F5", "point": [5, 5, -10]}],
                {"T": [{"kind": "remote_force", "selection": "F6", "F": [0, 0, 5]}]})
    mk = {x["kind"]: x for x in setup_markers(p, m, "S")}
    assert np.allclose(mk["remote_support"]["points"], [[5, 5, -10]]) and len(mk["remote_support"]["lines"]) == 1
    assert np.allclose(mk["remote_force"]["points"], [[5, 5, 20]]) and mk["remote_force"]["arrows"]
