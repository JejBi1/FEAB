"""Kernel assembly helpers against straightforward numpy references."""
import numpy as np

from feab.kernel import assembly as asm
from tests.helpers import box_mesh


def _node_pattern_reference(nn, tets, extra=None):
    """The pattern the way it was made before the compiled version: all pairs of an element, np.unique of the keys."""
    a, b = np.triu_indices(10)
    i, j = tets[:, a].ravel().astype(np.int64), tets[:, b].ravel().astype(np.int64)
    if extra is not None:
        i, j = np.concatenate([i, np.asarray(extra[0], np.int64)]), np.concatenate([j, np.asarray(extra[1], np.int64)])
    key = np.unique(np.minimum(i, j) * nn + np.maximum(i, j))
    ptr = np.zeros(nn + 1, np.int64)
    np.add.at(ptr, key // nn + 1, 1)
    return np.cumsum(ptr), (key % nn).astype(np.int64)


def test_node_pattern_equals_the_unique_of_all_pairs():
    m = box_mesh((4.0, 3.0, 2.0), (3, 2, 2))
    tets = m.tets[np.random.default_rng(0).permutation(len(m.tets))]          # the order of the elements does not matter
    for extra, nn in ((None, len(m.nodes)), ((np.array([0, 5, 7, 7]), np.array([30, 2, 7, 40])), len(m.nodes) + 3),
                      ((np.array([len(m.nodes) + 1]), np.array([4])), len(m.nodes) + 3)):    # extra nodes outside the mesh
        ptr, col = asm.node_pattern(nn, tets, extra)
        rp, rc = _node_pattern_reference(nn, tets, extra)
        assert ptr.dtype == np.int64 and col.dtype == np.int64
        assert np.array_equal(ptr, rp) and np.array_equal(col, rc)


def _reference_K(X, C):
    """Ke of one tet10 with the full B (6, 30) at the 4 Gauss points, plain numpy."""
    from feab.kernel.elements import TET_DN4, TET_W4
    Ke = np.zeros((30, 30))
    for q in range(4):
        J = TET_DN4[q] @ X
        G = np.linalg.solve(J, TET_DN4[q])                                   # (3, 10) = J^-1 DN
        B = np.zeros((6, 30))
        for i in range(10):
            gx, gy, gz = G[:, i]
            B[:, 3 * i:3 * i + 3] = [[gx, 0, 0], [0, gy, 0], [0, 0, gz], [gy, gx, 0], [gz, 0, gx], [0, gz, gy]]
        Ke += B.T @ C @ B * np.linalg.det(J) * TET_W4
    return Ke


def test_stiffness_assembly_equals_the_full_B_with_constraints_and_prescribed_values():
    from feab.kernel.elements import iso_C
    m = box_mesh((4.0, 3.0, 2.0), (2, 1, 1))
    nodes = m.nodes.copy()
    nodes[4:] += np.random.default_rng(5).normal(scale=0.03, size=nodes[4:].shape)          # curved elements
    tets, nn = m.tets, len(nodes)
    Ctab = np.stack([iso_C(210000.0, 0.3), iso_C(70000.0, 0.33)])
    mat_of = np.arange(len(tets)) % 2
    fixed = np.zeros(3 * nn, bool)
    fixed[[0, 1, 5, 20, 21, 22, 40]] = True                                  # holes in the free DOFs of some nodes
    g = np.zeros(3 * nn)
    g[[1, 20, 40]] = [0.01, -0.02, 0.005]
    free, indptr, indices, data, rhs = asm._assemble(nodes, tets, mat_of, Ctab, fixed, g)
    K = np.zeros((3 * nn, 3 * nn))
    for e, t in enumerate(tets):
        dof = (3 * t[:, None] + np.arange(3)).ravel()
        K[np.ix_(dof, dof)] += _reference_K(nodes[t], Ctab[mat_of[e]])
    f = free >= 0
    Kff = K[np.ix_(f, f)]
    import scipy.sparse as sp
    U = sp.csr_matrix((data, indices, indptr), shape=Kff.shape).toarray()
    assert np.abs(np.triu(Kff) - U).max() <= 1e-12 * np.abs(Kff).max()
    assert np.abs(rhs - (-K[np.ix_(f, ~f)] @ g[~f])).max() <= 1e-12 * np.abs(rhs).max()


def test_extreme_principal_stresses_are_exact_also_for_double_values():
    from feab.kernel.geometric import _extreme_principal
    rng = np.random.default_rng(0)
    Q = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    for S in (np.diag([120.0, 0, 0]), Q @ np.diag([120.0, 0, 0]) @ Q.T, np.diag([50.0, 50.0, 0]), np.eye(3) * 7.0, np.zeros((3, 3)),
              Q @ np.diag([100.0, 1e-6, 0.0]) @ Q.T, (lambda A: A + A.T)(rng.normal(size=(3, 3)) * 1e3)):
        ev = np.linalg.eigvalsh(S)
        lo, hi = _extreme_principal(S[0, 0], S[1, 1], S[2, 2], S[0, 1], S[0, 2], S[1, 2])
        assert max(abs(lo - ev[0]), abs(hi - ev[2])) <= 1e-14 * max(np.abs(ev).max(), 1e-300)


def test_parallel_batch_assembly_matches_sequential_bit_for_bit():
    from feab.kernel.elements import TET_DN4, TET_W4, iso_C
    m = box_mesh((10.0, 10.0, 10.0), (10, 10, 10))          # 6000 tet10 elements (> chunk 4096)
    Ctab = np.stack([iso_C(210000.0, 0.3)])
    mat_of = np.zeros(len(m.tets), np.int64)
    fixed = np.zeros(3 * len(m.nodes), bool)
    fixed[:6] = True
    g = np.zeros(3 * len(m.nodes))
    g[0] = 0.05
    free, indptr, indices, data_par, rhs_par = asm._assemble(m.nodes, m.tets, mat_of, Ctab, fixed, g)
    data_seq = np.zeros_like(data_par)
    rhs_seq = np.zeros_like(rhs_par)
    asm.assemble_K(m.nodes, m.tets.astype(np.int64), mat_of, Ctab, free, g, indptr, indices, data_seq, rhs_seq, TET_DN4, TET_W4)
    assert np.array_equal(data_par, data_seq)
    assert np.array_equal(rhs_par, rhs_seq)
