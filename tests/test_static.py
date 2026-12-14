"""Static analysis on structured meshes (no Gmsh): exact patch tests, gravity, cantilever, determinism."""
import numpy as np
import pytest

from feab.analyses import static
from feab.discrete import build
from feab.kernel.assembly import assemble
from feab.model import Project, load_feature
from tests.helpers import box_mesh


def project(supports, loads, E=210000.0, nu=0.3, rho=7.85e-9, faces=range(1, 7)):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r, "rho": %r}]}' % (E, nu, rho))
    from feab.model import Analysis, LoadCase, Selection
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in faces]
    p.analyses = [Analysis(name="S", supports=[load_feature(s) for s in supports],
                           cases=[LoadCase(name=n, loads=[load_feature(x) for x in ls]) for n, ls in loads.items()])]
    return p


SYM = [{"kind": "displacement", "selection": "F1", "ux": 0}, {"kind": "displacement", "selection": "F3", "uy": 0},
       {"kind": "displacement", "selection": "F5", "uz": 0}]


def run(p, mesh):
    dm = build(p, mesh, p.analyses[0])
    return dm, static.solve(dm)


def test_uniform_tension_is_exact():
    L = (10.0, 20.0, 50.0)
    m = box_mesh(L, (2, 2, 4))
    sigma, E, nu = 100.0, 210000.0, 0.3
    _, r = run(project(SYM, {"T": [{"kind": "pressure", "selection": "F6", "value": -sigma}]}), m)
    U = r.U[:, :, 0]
    x = m.nodes
    assert np.allclose(U[:, 2], sigma / E * x[:, 2], atol=1e-12, rtol=1e-9)
    assert np.allclose(U[:, 0], -nu * sigma / E * x[:, 0], atol=1e-12, rtol=1e-9)
    assert np.allclose(r.S[:, 2, 0], sigma, rtol=1e-9)
    assert np.abs(r.S[:, [0, 1, 3, 4, 5], 0]).max() < 1e-8
    Fz = sum(v[2] for v in r.reactions["T"].values())
    assert Fz == pytest.approx(-sigma * L[0] * L[1], rel=1e-10)


def test_prescribed_displacement_and_two_cases():
    m = box_mesh((10, 10, 40), (2, 2, 4))
    sup = SYM[:2] + [{"kind": "displacement", "selection": "F5", "uz": 0}, {"kind": "displacement", "selection": "F6", "uz": 0.02}]
    _, r = run(project(sup, {"A": [], "B": [{"kind": "force", "selection": "F2", "F": [0, 0, 0]}]}), m)
    for k in range(2):
        assert np.allclose(r.S[:, 2, k], 210000.0 * 0.02 / 40, rtol=1e-9)


def test_gravity_reaction_is_the_weight():
    L = (20.0, 30.0, 40.0)
    m = box_mesh(L, (2, 3, 4))
    rho = 7.85e-9
    _, r = run(project([{"kind": "fixed", "selection": "F5"}], {"G": [{"kind": "acceleration", "a": [0, 0, -9810]}]}, rho=rho), m)
    W = rho * 9810 * np.prod(L)
    assert r.reactions["G"]["F5"][2] == pytest.approx(W, rel=1e-12)
    assert r.equilibrium["G"] < 1e-10


def test_cantilever_tip_deflection():
    L, b, h = 200.0, 20.0, 20.0
    m = box_mesh((b, h, L), (2, 2, 20))
    F, E, nu = 100.0, 210000.0, 0.3
    _, r = run(project([{"kind": "fixed", "selection": "F5"}], {"F": [{"kind": "force", "selection": "F6", "F": [0, -F, 0]}]}), m)
    I = b * h ** 3 / 12
    G = E / (2 * (1 + nu))
    exact = F * L ** 3 / (3 * E * I) + F * L / (5 / 6 * G * b * h)
    tip = m.nodes[:, 2] == L
    uy = -r.U[tip, 1, 0].mean()
    assert uy == pytest.approx(exact, rel=0.02)             # tet10, two elements over the depth; clamped end stiffens slightly
    assert r.reactions["F"]["F5"][1] == pytest.approx(F, rel=1e-10)


def test_assembly_is_deterministic():
    m = box_mesh((1, 2, 3), (2, 2, 3))
    p = project([{"kind": "fixed", "selection": "F5"}], {"x": []})
    dm = build(p, m, p.analyses[0])
    a = assemble(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, dm.fixed, dm.g)
    b = assemble(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, dm.fixed, dm.g)
    assert np.array_equal(a[3], b[3]) and np.array_equal(a[2], b[2])


def test_free_body_is_refused():
    m = box_mesh((1, 1, 1), (1, 1, 1))
    p = project([{"kind": "displacement", "selection": "F5", "uz": 0}], {"x": [{"kind": "force", "selection": "F6", "F": [0, 0, 1]}]})
    with pytest.raises(Exception, match="positive definite|rigid|singular|accurate"):
        run(p, m)


def test_equilibrium_limit_is_a_setting_and_the_error_says_where():
    """`equilibrium_tol` of the analysis replaces the fixed 1e-6; a failed check names the nodes with the largest residual."""
    from types import SimpleNamespace

    from feab.post import EQUILIBRIUM_TOL, EquilibriumError, equilibrium_tol, imbalance_where
    m = box_mesh((10.0, 20.0, 50.0), (1, 1, 2))
    p = project(SYM, {"T": [{"kind": "pressure", "selection": "F6", "value": -100.0}]})
    dm = build(p, m, p.analyses[0])
    assert equilibrium_tol(dm) == EQUILIBRIUM_TOL
    dm.info["settings"]["equilibrium_tol"] = 1e-300                 # nothing passes this
    with pytest.raises(EquilibriumError, match=r"limit 1e-300, setting equilibrium_tol\).*largest residuals: node \d+"):
        static.solve(dm)
    assert "equilibrium_tol" in static.SETTINGS
    # the residual of one node dominates: it is named first, with its share
    fake = SimpleNamespace(nodes=np.array([[0.0, 0, 0], [1, 2, 3], [4, 5, 6]]), info={}, arrays={}, tets=None)
    R = np.array([0, 0, 1e-9, 3.0, 4.0, 0, 0, 0, 0])
    text = imbalance_where(fake, R, np.array([0, 1, 2, 3, 4, 5, 6, 7, 8]))
    assert text.startswith("; largest residuals: node 2 at (1, 2, 3) 5 N")
    assert imbalance_where(fake, R, -np.ones(9, int)) == ""            # fixed DOFs: reactions, not residuals
