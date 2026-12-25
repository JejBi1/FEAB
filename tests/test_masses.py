"""Elastic support (surface springs), point mass (rigid RBE2 / distributing RBE3) and surface mass: the blocks outside the
mesh (`feab.kernel.blocks`) in statics, natural frequencies, the model checks and the lumped mass (no Gmsh)."""
import numpy as np
import pytest

from feab.analyses import model_check, modal, static
from feab.analyses._space import Space
from feab.backends.calculix.deck import DeckError, check_model as ccx_check
from feab.discrete import DiscretizationError, build
from feab.kernel import integrate
from feab.model import load_feature
from feab.model.schema import SchemaError
from tests.helpers import box_mesh
from tests.test_static import SYM, project

E, NU, RHO = 210000.0, 0.3, 7.85e-9
STIFF = 1.0e9                     # a nearly rigid body: the modes on the springs are the rigid-body ones


def with_connections(p, connections, kind="static", **settings):
    a = p.analyses[0]
    a.connections = [load_feature(c) for c in connections]
    a.type = kind
    a.settings = {k: float(v) for k, v in settings.items()}
    return p


def discrete(p, mesh, settings=None, require_support=True):
    return build(p, mesh, p.analyses[0], "structural", None, settings, require_support)


def frequencies(p, mesh, k):
    dm = discrete(p, mesh, {**modal.SETTINGS, "modes": k}, False)
    return modal.solve(dm).frequencies


def test_face_spring_and_face_mass_integrate_the_area():
    m = box_mesh((10.0, 20.0, 30.0), (2, 2, 3))
    tris = m.tris[m.tri_face == 5]                          # z = 0, normal -z
    A = 200.0
    K = integrate.face_spring(m.nodes, tris, 3.0, 0.5)
    Mm = integrate.face_mass(m.nodes, tris, 2.0)
    for c, k in ((0, 0.5), (1, 0.5), (2, 3.0)):
        r = np.zeros(18)
        r[c::3] = 1.0
        assert r @ K.sum(axis=0) @ r == pytest.approx(k * A, rel=1e-12)
        assert r @ Mm.sum(axis=0) @ r == pytest.approx(2.0 * A, rel=1e-12)
    assert np.allclose(K, K.transpose(0, 2, 1))


def test_block_on_springs_under_pressure_settles_by_p_over_k():
    a, L, k, p = 10.0, 20.0, 50.0, 3.0
    m = box_mesh((a, a, L), (2, 2, 2))
    sup = [SYM[0], SYM[1], {"kind": "elastic_support", "selection": "F5", "k_normal": k}]
    dm = discrete(project(sup, {"P": [{"kind": "pressure", "selection": "F6", "value": p}]}), m)
    r = static.solve(dm)
    z = m.nodes[:, 2]
    assert np.allclose(r.U[np.isclose(z, 0.0), 2, 0], -p / k, rtol=1e-9)
    assert np.allclose(r.U[np.isclose(z, L), 2, 0], -p / k - p * L / E, rtol=1e-9)
    assert r.reactions["P"]["F5"][2] == pytest.approx(p * a * a, rel=1e-9)
    assert r.equilibrium["P"] < 1e-10


def test_an_elastic_support_alone_is_a_support_and_bounces_at_sqrt_kA_over_m():
    a, L, k = 10.0, 20.0, 40.0
    m = box_mesh((a, a, L), (1, 1, 2))
    p = project([{"kind": "elastic_support", "selection": "F5", "k_normal": k, "k_tangential": k}], {}, E=STIFF)
    p.analyses[0].type = "modal"
    f = frequencies(p, m, 6)
    mass = RHO * a * a * L
    f_t = np.sqrt(k * a * a / mass) / (2 * np.pi)
    # z translation and the yaw (k Ip / Jz = k a^2 / m for a square base) are uncoupled; x and y couple with the rocking
    assert np.sum(np.isclose(f, f_t, rtol=1e-4)) == 2


@pytest.mark.parametrize("behavior", ["rigid", "deformable"])
def test_point_mass_adds_to_the_bounce_and_its_inertia_to_the_yaw(behavior):
    a, L, k, M, Jz = 10.0, 20.0, 40.0, 2e-5, 3e-3
    m = box_mesh((a, a, L), (2, 2, 2))
    p = project([{"kind": "elastic_support", "selection": "F5", "k_normal": k, "k_tangential": k}], {}, E=STIFF)
    with_connections(p, [{"kind": "point_mass", "selection": "F6", "mass": M, "inertia": [0, 0, Jz, 0, 0, 0],
                          "behavior": behavior}], "modal")
    f = frequencies(p, m, 6)
    body = RHO * a * a * L
    f_z = np.sqrt(k * a * a / (body + M)) / (2 * np.pi)
    Ip = a ** 4 / 6                                          # polar moment of the square face about its centre
    f_yaw = np.sqrt(k * Ip / (body * a * a / 6 + Jz)) / (2 * np.pi)
    assert np.any(np.isclose(f, f_z, rtol=1e-4))
    assert np.any(np.isclose(f, f_yaw, rtol=1e-4))


@pytest.mark.parametrize("behavior", ["rigid", "deformable"])
def test_gravity_on_a_point_mass_reaches_the_support(behavior):
    a, L, M = 10.0, 40.0, 3e-4
    m = box_mesh((a, a, L), (2, 2, 4))
    p = project([{"kind": "fixed", "selection": "F5"}], {"G": [{"kind": "acceleration", "a": [0, 0, -9810]}]})
    with_connections(p, [{"kind": "point_mass", "selection": "F6", "mass": M, "point": [a / 2, a / 2, L + 30.0],
                          "behavior": behavior}])
    r = static.solve(discrete(p, m))
    W = (RHO * a * a * L + M) * 9810
    assert r.reactions["G"]["F5"][2] == pytest.approx(W, rel=1e-10)
    assert r.equilibrium["G"] < 1e-10


def test_surface_mass_in_gravity_and_in_the_model_check():
    a, L, mu = 10.0, 40.0, 5e-9
    m = box_mesh((a, a, L), (2, 2, 4))
    p = project([{"kind": "fixed", "selection": "F5"}], {"G": [{"kind": "acceleration", "a": [0, -9810, 0]}]})
    with_connections(p, [{"kind": "surface_mass", "selection": "F6", "per_area": mu}])
    r = static.solve(discrete(p, m))
    body, extra = RHO * a * a * L, mu * a * a
    assert r.reactions["G"]["F5"][1] == pytest.approx((body + extra) * 9810, rel=1e-10)
    q = project([{"kind": "fixed", "selection": "F5"}], {})
    with_connections(q, [{"kind": "surface_mass", "selection": "F6", "mass": extra}], "model_check")
    q.analyses[0].cases = []
    res = model_check.solve(discrete(q, m, {**model_check.SETTINGS}, False))
    mp = res.mass_properties
    assert mp["mass_t"] == pytest.approx(body + extra, rel=1e-12)
    assert mp["cg_mm"][2] == pytest.approx((body * L / 2 + extra * L) / (body + extra), rel=1e-10)
    assert res.check("mass")["status"] == "pass" and res.check("gravity")["status"] == "pass"


def test_model_check_with_a_rigid_point_mass_and_springs():
    a, L, M = 10.0, 40.0, 3e-4
    m = box_mesh((a, a, L), (1, 1, 2))
    p = project([{"kind": "elastic_support", "selection": "F5", "k_normal": 100.0, "k_tangential": 100.0}], {})
    with_connections(p, [{"kind": "point_mass", "selection": "F6", "mass": M, "point": [a / 2, a / 2, L + 10.0]}], "model_check")
    p.analyses[0].cases = []
    res = model_check.solve(discrete(p, m, {**model_check.SETTINGS}, False))
    body = RHO * a * a * L
    assert res.mass_properties["mass_t"] == pytest.approx(body + M, rel=1e-12)
    assert res.mass_properties["cg_mm"][2] == pytest.approx((body * L / 2 + M * (L + 10)) / (body + M), rel=1e-10)
    assert res.check("mass")["status"] == "pass"
    assert res.check("free_free")["status"] in ("pass", "warning")     # the springs are left out of the free-free check
    assert res.check("gravity")["status"] == "pass"


def test_lumped_mass_keeps_the_point_and_surface_masses():
    a, L, M, ms = 10.0, 40.0, 3e-4, 1e-4
    m = box_mesh((a, a, L), (1, 1, 2))
    p = project([{"kind": "fixed", "selection": "F5"}], {})
    with_connections(p, [{"kind": "surface_mass", "selection": "F6", "mass": ms}])
    sp_ = Space(discrete(p, m))
    body = RHO * a * a * L
    free_z = sp_.translation((0, 0, 1.0))
    assert free_z @ (sp_.lumped_mass() * free_z) == pytest.approx(body + ms - _held_mass(sp_, m), rel=1e-12)
    with_connections(p, [{"kind": "point_mass", "selection": "F6", "mass": M}])
    sp2 = Space(discrete(p, m))
    ML, _, _ = sp2.lumped_mass()
    r = sp2.translation((0, 0, 1.0))
    assert r @ (ML @ r) == pytest.approx(body + M - _held_mass(sp2, m), rel=1e-12)


def _held_mass(space, mesh):
    """The lumped mass on the held DOFs (z components of the fixed nodes), which the unknowns do not see."""
    from feab.kernel import mass as mk
    lm = mk.lumped(mesh.nodes, mesh.tets, space.dm.density)
    return float(lm[space.dm.fixed[2::3]].sum())


def test_calculix_refuses_blocks_and_the_features_validate():
    m = box_mesh((10.0, 10.0, 20.0), (1, 1, 1))
    dm = discrete(project([{"kind": "elastic_support", "selection": "F5", "k_normal": 1.0}], {"L": []}), m)
    with pytest.raises(DeckError, match="surface springs"):
        ccx_check(dm)
    for bad in ({"kind": "elastic_support", "selection": "F5", "k_normal": 0.0},
                {"kind": "point_mass", "selection": "F5", "mass": 0.0},
                {"kind": "point_mass", "selection": "F5", "mass": 1.0, "inertia": [1, 1, 1, 5, 0, 0]},
                {"kind": "surface_mass", "selection": "F5"},
                {"kind": "surface_mass", "selection": "F5", "mass": 1.0, "per_area": 1.0}):
        with pytest.raises(SchemaError):
            load_feature(bad)


def test_an_analysis_without_constraints_capability_refuses_the_blocks():
    m = box_mesh((10.0, 10.0, 20.0), (1, 1, 1))
    p = project([{"kind": "fixed", "selection": "F5"}], {"L": []})
    with_connections(p, [{"kind": "surface_mass", "selection": "F6", "mass": 1e-4}])
    with pytest.raises(DiscretizationError, match="cannot take surface springs"):
        build(p, m, p.analyses[0], "structural", None, None, True, frozenset())


@pytest.mark.parametrize("kind", ["nonlinear_static", "nonlinear_dynamic"])
def test_the_nonlinear_analyses_refuse_springs_and_masses_when_the_model_is_built(kind):
    """Not first when the CalculiX deck is written, after the mesh and the other features."""
    m = box_mesh((10.0, 10.0, 20.0), (1, 1, 1))
    fixed = {"kind": "fixed", "selection": "F5"}
    for supports, connections in (([{"kind": "elastic_support", "selection": "F5", "k_normal": 1.0}], []),
                                  ([fixed], [{"kind": "point_mass", "selection": "F6", "mass": 1e-3}]),
                                  ([fixed], [{"kind": "surface_mass", "selection": "F6", "mass": 1e-3}])):
        p = project(supports, {"L": []})
        with_connections(p, connections)
        p.analyses[0].type = kind
        with pytest.raises(DiscretizationError, match="cannot take surface springs"):
            build(p, m, p.analyses[0], "structural")


def test_springs_and_a_support_on_one_selection_add_their_reactions():
    """A roller (uz = 0) and tangential springs on the same faces: the reported reaction of the selection is their sum."""
    a, L = 10.0, 20.0
    m = box_mesh((a, a, L), (2, 2, 2))
    sup = [{"kind": "displacement", "selection": "F5", "uz": 0.0},
           {"kind": "elastic_support", "selection": "F5", "k_normal": 0.0, "k_tangential": 30.0}]
    r = static.solve(discrete(project(sup, {"T": [{"kind": "force", "selection": "F6", "F": [40.0, 0, -100.0]}]}), m))
    assert np.allclose(r.reactions["T"]["F5"], [-40.0, 0.0, 100.0], rtol=1e-9, atol=1e-9)


def test_rigid_point_mass_joins_the_rigid_body_of_a_remote_support_at_another_point():
    """A head held by a remote support at Q (rz only) carries a point mass with its centre of gravity at P: the mass joins
    that rigid body at its own point (offset P - Q), so the frequencies equal those of the support placed at P (a held
    rotation of a rigid body does not depend on its reference point). Before, the two points were two rigid bodies."""
    mesh = box_mesh((10.0, 10.0, 40.0), (2, 2, 6))
    P, Q = [5.0, 5.0, 60.0], [5.0, 5.0, 40.0]                          # the CG 20 mm above the face, the support on it
    mass = {"kind": "point_mass", "selection": "F6", "mass": 5e-4, "point": P, "inertia": [2e-3, 2e-3, 1e-3, 0, 0, 0]}
    f = {}
    for name, at in (("off", Q), ("same", P)):
        sup = [{"kind": "fixed", "selection": "F5"}, {"kind": "remote_support", "selection": "F6", "point": at,
                                                       "ux": None, "uy": None, "uz": None, "rz": 0.0}]
        p = with_connections(project(sup, {}), [mass], kind="modal")
        f[name] = frequencies(p, mesh, 4)
    assert f["off"] == pytest.approx(f["same"], rel=1e-9)
    assert f["off"][0] < 0.5 * frequencies(with_connections(project(sup, {}), [], kind="modal"), mesh, 1)[0]
