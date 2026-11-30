"""Element mass / heat capacity of tet10: the shortcut of a straight element (det J = 6 V, one reference matrix) equals the
64-point rule, the curved elements keep the 64-point rule."""
import numpy as np

from feab.kernel import assembly as asm
from feab.kernel import heat as hk
from feab.kernel import mass as mk
from feab.kernel.elements import TET_DN64, TET_HRZ, TET_MREF, TET_N64, TET_W64, TET_WSUM
from tests.helpers import box_mesh


def _reference(X):
    """Mass matrix and volume by the 64-point rule only (what a curved element gets)."""
    me = np.zeros((10, 10))
    V = 0.0
    for q in range(len(TET_W64)):
        f = asm.det_jacobian(X, TET_DN64[q]) * TET_W64[q]
        V += f
        me += np.outer(TET_N64[q], TET_N64[q]) * f
    return me, V


def test_straight_element_shortcut_equals_the_64_point_rule_and_curved_ones_do_not_use_it():
    m = box_mesh((3.0, 2.0, 1.0), (1, 1, 1))
    X = m.nodes[m.tets[0]].copy()
    ok, d = asm.straight_det(X)
    me, V = _reference(X)
    assert ok and abs(d * TET_WSUM - V) <= 1e-14 * V
    assert np.abs(d * TET_MREF - me).max() <= 1e-14 * np.abs(me).max()
    assert abs(TET_HRZ.sum() - 1.0) < 1e-15 and (TET_HRZ > 0).all()
    X[4] += 1e-9 * np.array([1.0, 0.0, 0.0])               # a mid-side node off its edge by 1e-9 of the size: curved
    assert not asm.straight_det(X)[0]
    X[4] -= 1e-9 * np.array([1.0, 0.0, 0.0])
    X[4] += 1e-15 * np.array([1.0, 0.0, 0.0])              # rounding only: still straight
    assert asm.straight_det(X)[0]


def test_consistent_lumped_and_capacity_of_a_mixed_mesh_equal_the_64_point_rule():
    m = box_mesh((6.0, 5.0, 4.0), (2, 2, 2))
    nodes = m.nodes.copy()
    mids = np.unique(m.tets[:3, 4:])                         # the elements around these mid-side nodes become curved
    nodes[mids] += np.random.default_rng(3).normal(scale=0.02, size=(len(mids), 3))
    tets, nn = m.tets, len(nodes)
    rho = 1.0 + 0.5 * np.sin(np.arange(len(tets)))
    straight = np.array([asm.straight_det(nodes[t])[0] for t in tets])
    assert straight.any() and not straight.all()
    ref = np.zeros((nn, nn))
    lump = np.zeros(nn)
    for e, t in enumerate(tets):
        me, V = _reference(nodes[t])
        ref[np.ix_(t, t)] += rho[e] * me
        lump[t] += rho[e] * V * np.diag(me) / np.trace(me)
    free = asm.free_numbering(np.zeros(nn, bool))
    nptr, ncol = asm.node_pattern(nn, tets)
    ip, ix = asm.dof_pattern(nn, nptr, ncol, free, 1)
    M = mk.full_csr(nn, ip, ix, mk.consistent(nodes, tets, rho, 1, free, ip, ix)).toarray()
    assert np.abs(M - ref).max() <= 1e-13 * np.abs(ref).max()
    assert np.abs(mk.lumped(nodes, tets, rho) - lump).max() <= 1e-13 * lump.max()
    dK, dM = hk.assemble(nodes, tets, np.zeros(len(tets), int), np.stack([np.eye(3)]), rho, np.zeros(nn, bool), np.zeros(nn))[3:5]
    Mh = mk.full_csr(nn, ip, ix, dM).toarray()
    assert np.abs(Mh - ref).max() <= 1e-13 * np.abs(ref).max()
