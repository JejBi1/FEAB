"""Field loads: rotation (centrifugal, angular acceleration), linearly varying and hydrostatic pressure, bearing load
(no Gmsh)."""
import numpy as np
import pytest

from feab.analyses import static
from feab.discrete import DiscretizationError, build
from feab.kernel import integrate
from feab.model import load_feature
from feab.model.schema import SchemaError
from tests.helpers import box_mesh
from tests.test_masses import with_connections
from tests.test_static import SYM, project

E, NU, RHO = 210000.0, 0.3, 7.85e-9
RPM = 2 * np.pi / 60


def loads_of(p, mesh, case=0):
    dm = build(p, mesh, p.analyses[0])
    return dm.F[:, case].reshape(-1, 3)


def tube(a=20.0, b=30.0, h=10.0, n=(2, 16, 1)):
    """A full tube (the seam is not joined: for load integration only); faces 1 inner, 2 outer, 5 z = 0, 6 z = h."""
    m = box_mesh((1.0, 1.0, h), n)
    r = a + (b - a) * m.nodes[:, 0]
    t = 2 * np.pi * m.nodes[:, 1]
    m.nodes = np.column_stack([r * np.cos(t), r * np.sin(t), m.nodes[:, 2]])
    return m


def test_body_force_field_is_exact_for_a_linear_field():
    m = box_mesh((10.0, 20.0, 30.0), (2, 2, 2))
    rho = np.full(len(m.tets), 2.0)
    F = integrate.body_force_field(m.nodes, m.tets, rho, lambda x: np.stack([x[..., 0], 2 * x[..., 1], 0 * x[..., 2]], -1))
    V = 6000.0
    assert np.allclose(F.reshape(-1, 3).sum(axis=0), [2 * V * 5.0, 2 * 2 * V * 10.0, 0.0], rtol=1e-12)


def test_rotation_resultant_is_m_omega2_r_cg_and_the_moment_is_minus_J_alpha():
    a, b, c, n, alpha = 10.0, 20.0, 40.0, 3000.0, 500.0
    m = box_mesh((a, b, c), (2, 2, 2))
    p = project([{"kind": "fixed", "selection": "F5"}],
                {"R": [{"kind": "rotation", "speed": n, "axis_point": [-15.0, 0, 0], "axis": [0, 0, 1],
                        "angular_acceleration": alpha}]})
    F = loads_of(p, m)
    mass = RHO * a * b * c
    w2 = (n * RPM) ** 2
    assert np.allclose(F.sum(axis=0)[:2], [mass * w2 * (a / 2 + 15.0) + mass * alpha * b / 2, mass * w2 * b / 2 - mass * alpha * (a / 2 + 15.0)],
                       rtol=1e-12)
    r = m.nodes - [-15.0, 0, 0]
    Mz = np.cross(r, F)[:, 2].sum()
    Jz = mass * ((a * a + b * b) / 12 + (a / 2 + 15.0) ** 2 + (b / 2) ** 2)
    assert Mz == pytest.approx(-alpha * Jz, rel=1e-12)


def test_rotating_bar_reaction_and_tip_displacement():
    """A radial bar turning about z at x = 0: reaction = m omega^2 x_cg; u(L) = rho omega^2 L^3 / (3 E) (1D)."""
    L, h, n = 200.0, 4.0, 6000.0
    m = box_mesh((L, h, h), (10, 1, 1))
    p = project(SYM, {"R": [{"kind": "rotation", "speed": n}]})
    r = static.solve(build(p, m, p.analyses[0]))
    w2 = (n * RPM) ** 2
    assert r.reactions["R"]["F1"][0] == pytest.approx(-RHO * L * h * h * w2 * L / 2, rel=1e-12)
    tip = np.isclose(m.nodes[:, 0], L)
    assert r.U[tip, 0, 0].mean() == pytest.approx(RHO * w2 * L ** 3 / (3 * E), rel=0.01)
    assert r.equilibrium["R"] < 1e-10


def test_rotation_loads_a_point_and_a_surface_mass():
    L, h, n, M, ms = 100.0, 10.0, 3000.0, 2e-4, 1e-4
    m = box_mesh((L, h, h), (4, 1, 1))
    p = project([{"kind": "fixed", "selection": "F1"}], {"R": [{"kind": "rotation", "speed": n}]})
    with_connections(p, [{"kind": "point_mass", "selection": "F2", "mass": M, "point": [L + 20.0, h / 2, h / 2]},
                         {"kind": "surface_mass", "selection": "F6", "mass": ms}])
    r = static.solve(build(p, m, p.analyses[0]))
    w2 = (n * RPM) ** 2
    expected = w2 * (RHO * L * h * h * L / 2 + M * (L + 20.0) + ms * L / 2)
    assert r.reactions["R"]["F1"][0] == pytest.approx(-expected, rel=1e-10)
    assert r.equilibrium["R"] < 1e-10


def test_linear_and_hydrostatic_pressure_resultants():
    a, b, c = 10.0, 20.0, 40.0
    m = box_mesh((a, b, c), (1, 2, 4))
    p = project([{"kind": "fixed", "selection": "F5"}],
                {"L": [{"kind": "pressure", "selection": "F1", "value": 1.0, "gradient": [0, 0, 0.05], "origin": [0, 0, 0]}],
                 "H": [{"kind": "hydrostatic_pressure", "selection": "F1", "fluid_density": 1e-9,
                        "surface_point": [0, 0, c / 2], "surface_pressure": 0.01}]})
    dm = build(p, m, p.analyses[0])
    FL, FH = dm.F[:, 0].reshape(-1, 3).sum(axis=0), dm.F[:, 1].reshape(-1, 3).sum(axis=0)
    # F1 is x = 0, normal -x: a pressure into the body pushes +x
    assert FL[0] == pytest.approx(b * (c + 0.05 * c * c / 2), rel=1e-12)
    rg = 1e-9 * 9810
    assert FH[0] == pytest.approx(0.01 * b * c + rg * b * (c / 2) ** 2 / 2, rel=1e-12)
    assert np.allclose(FH[1:], 0, atol=1e-12)


@pytest.mark.parametrize("face,sign", [(1, 1.0), (2, -1.0)])
def test_bearing_load_has_the_force_and_loads_one_half(face, sign):
    """Inner face (a hole): the pin pushes the wall on the side the force points to; outer face (a shaft): the seat
    pushes on the other side."""
    m = tube()
    F = np.array([300.0, -400.0, 0.0])
    p = project([{"kind": "fixed", "selection": "F5"}], {"B": [{"kind": "bearing_load", "selection": f"F{face}", "F": list(F)}]})
    f = loads_of(p, m)
    assert np.allclose(f.sum(axis=0), F, rtol=1e-12, atol=1e-9)
    loaded = np.linalg.norm(f, axis=1) > 1e-9
    side = sign * (m.nodes[loaded, :2] @ (F[:2] / 500.0))
    R = 20.0 if face == 1 else 30.0
    assert side.min() > -R * np.sin(2 * np.pi / 16) - 1e-9     # the loaded half and the faces that cross its edge


def test_bearing_load_takes_a_radial_force_although_the_fitted_axis_leans():
    """The axis fitted to a coarse mesh leans a little (0.08 deg measured on holes with straightened elements): a radial force is no
    mistake of the user, and its resultant stays the given force."""
    m = tube()
    lean = 1.5e-3
    m.nodes = m.nodes + np.outer(m.nodes[:, 2], [lean, 0.0, 0.0])
    F = np.array([500.0, 0.0, 0.0])
    p = project([{"kind": "fixed", "selection": "F5"}], {"B": [{"kind": "bearing_load", "selection": "F1", "F": list(F)}]})
    f = loads_of(p, m).sum(axis=0)
    assert f[0] == pytest.approx(500.0, rel=1e-9) and np.linalg.norm(f - F) < 2 * lean * 500.0


def test_bearing_load_refuses_an_axial_force_and_rotation_validates():
    m = tube()
    p = project([{"kind": "fixed", "selection": "F5"}], {"B": [{"kind": "bearing_load", "selection": "F1", "F": [0, 10.0, 5.0]}]})
    with pytest.raises(DiscretizationError, match="along the axis"):
        build(p, m, p.analyses[0])
    with pytest.raises(SchemaError):
        load_feature({"kind": "rotation", "speed": 0.0})
    with pytest.raises(SchemaError):
        load_feature({"kind": "rotation", "speed": 10.0, "axis": [0, 0, 0]})
