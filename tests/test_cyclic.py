"""Cyclic symmetry: the projection onto tri6 faces, the constraint u_high = R u_low, a rotating ring sector."""
import numpy as np
import pytest

from feab.analyses import static
from feab.discrete import DiscretizationError, build
from feab.kernel.surface import project as project_points
from feab.model import CoordinateSystem
from feab_plugins.cyclic import rotation
from tests.helpers import box_mesh
from tests.test_remote import tube_sector
from tests.test_static import project

E, NU, RHO = 210000.0, 0.3, 7.85e-9


def test_projection_onto_curved_faces_reproduces_the_points():
    m = tube_sector(20.0, 40.0, n=(3, 6, 1))
    tris = m.tris[m.tri_face == 2]                               # the outer cylinder r = 40
    rng = np.random.default_rng(1)
    t = rng.uniform(0.05, np.pi / 2 - 0.05, 30)
    z = rng.uniform(0.5, 9.5, 30)
    P = np.column_stack([40 * np.cos(t), 40 * np.sin(t), z])
    face, N, dist = project_points(m.nodes, tris, P)
    assert np.allclose(N.sum(axis=1), 1.0) and dist.max() < 0.05          # tri6 faces approximate the cylinder
    X = np.einsum("pi,pic->pc", N, m.nodes[tris[face]])
    assert np.allclose(np.linalg.norm(X - P, axis=1), dist, rtol=1e-9, atol=1e-12)
    assert np.allclose(rotation((0, 0, 1), np.pi / 2) @ [1.0, 0, 0], [0, 1.0, 0], atol=1e-15)


def ring(kind):
    """A quarter of a ring rotating about z, plane strain (uz = 0 on both ends): rollers on the cuts, or cyclic symmetry
    with 4 sectors and the rigid turn held by a tangential support of the inner face."""
    m = tube_sector(20.0, 40.0, n=(4, 6, 1))
    sup = [{"kind": "displacement", "selection": "F5", "uz": 0.0}, {"kind": "displacement", "selection": "F6", "uz": 0.0}]
    if kind == "rollers":
        sup += [{"kind": "displacement", "selection": "F3", "uy": 0.0}, {"kind": "displacement", "selection": "F4", "ux": 0.0}]
    else:
        sup += [{"kind": "cyclic_symmetry", "low": "F3", "high": "F4", "sectors": 4},
                {"kind": "displacement", "selection": "F1", "uy": 0.0, "csys": "Axis"}]
    p = project(sup, {"R": [{"kind": "rotation", "speed": 5000.0}]})
    p.coordinate_systems = [CoordinateSystem("Axis", kind="cylindrical")]
    return m, p


def test_a_rotating_ring_sector_with_cyclic_symmetry_equals_the_symmetric_one():
    m, p = ring("cyclic")
    dm = build(p, m, p.analyses[0])
    r = static.solve(dm)
    mr, pr = ring("rollers")
    rr = static.solve(build(pr, mr, pr.analyses[0]))
    X = m.nodes
    rad = np.hypot(X[:, 0], X[:, 1])
    ur = (r.U[:, 0, 0] * X[:, 0] + r.U[:, 1, 0] * X[:, 1]) / rad
    urr = (rr.U[:, 0, 0] * X[:, 0] + rr.U[:, 1, 0] * X[:, 1]) / rad
    assert np.abs(ur - urr).max() < 2e-2 * np.abs(urr).max()
    # plane strain rotating ring, free surfaces: u = C1 r + C2 / r - K r^3, K = rho w^2 / (8 (lam + 2 mu))
    w, a, b = 5000.0 * 2 * np.pi / 60, 20.0, 40.0
    lam, mu = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))
    K = RHO * w * w / (8 * (lam + 2 * mu))

    def sigma_r(C1, C2, r, k=K):
        return (lam + 2 * mu) * (C1 - C2 / r ** 2 - 3 * k * r ** 2) + lam * (C1 + C2 / r ** 2 - k * r ** 2)
    C1, C2 = np.linalg.solve([[sigma_r(1, 0, a, 0), sigma_r(0, 1, a, 0)], [sigma_r(1, 0, b, 0), sigma_r(0, 1, b, 0)]],
                             [-sigma_r(0, 0, a), -sigma_r(0, 0, b)])
    exact = C1 * rad + C2 / rad - K * rad ** 3
    assert np.abs(ur - exact).max() < 1e-2 * np.abs(exact).max()
    # the high face follows the low face turned by 90 degrees
    lo = np.unique(m.tris[m.tri_face == 3])
    hi = np.unique(m.tris[m.tri_face == 4])
    R = rotation((0, 0, 1), np.pi / 2)
    for h in hi:
        lpos = R.T @ X[h]
        lnode = lo[np.argmin(np.linalg.norm(X[lo] - lpos, axis=1))]
        assert np.allclose(r.U[h, :, 0], R @ r.U[lnode, :, 0], atol=1e-12 * np.abs(r.U).max())
    assert r.equilibrium["R"] < 1e-9


def test_a_wrong_sector_count_is_refused():
    m = tube_sector(20.0, 40.0, n=(2, 3, 1))
    p = project([{"kind": "cyclic_symmetry", "low": "F3", "high": "F4", "sectors": 6},
                 {"kind": "fixed", "selection": "F5"}], {"L": []})
    with pytest.raises(DiscretizationError, match="do not lie on the low face"):
        build(p, m, p.analyses[0])
    q = project([{"kind": "cyclic_symmetry", "low": "F3", "high": "F3", "sectors": 4}, {"kind": "fixed", "selection": "F5"}],
                {"L": []})
    with pytest.raises(DiscretizationError):
        build(q, box_mesh((1.0, 1.0, 1.0), (1, 1, 1)), q.analyses[0])
