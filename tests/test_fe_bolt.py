"""FE bolt with preload (feab_plugins/bolt.py) and the elimination of constraint equations (feab/kernel/constraints.py).

No Gmsh: structured tet10 boxes. Dense references (ported from FEA Studio tests/test_bolts_own.py):
- the beam element against the closed Timoshenko formulas;
- the reduced matrix T^T K T and the solution against the explicit dense elimination;
- the preload by unit states against the dense gap formulation (a gap DOF g with the force -F_V on it, as CalculiX);
- two plates clamped by one bolt: N = F_V, clamp force = F_V, the load factor Phi and the clamp force under F_A.
"""
import dataclasses as dc

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.analyses import static
from feab.analytic.frame import beam_k
from feab.discrete import DiscretizationError, build
from feab.kernel.assembly import assemble as assemble_plain
from feab.kernel.constraints import (Builder, ConstraintError, assemble, axes, preload_gaps, to_global)
from feab.kernel.elements import iso_C
from feab.kernel.recovery import recover
from feab.mesh import Mesh
from feab.mesh.worker import orient
from feab.model import Analysis, Box, LoadCase, Project, Selection, load_feature
from tests.helpers import box_mesh

E, NU = 210000.0, 0.3


# ------------------------------------------------------------------------------------------------ helpers
def dense_K(nodes, tets, Ctab, mat_of):
    """The full stiffness of the mesh (3n, 3n) from the plain assembly without supports."""
    n3 = 3 * len(nodes)
    free, indptr, indices, data, _ = assemble_plain(nodes, tets, mat_of, Ctab, np.zeros(n3, bool), np.zeros(n3))
    K = np.zeros((n3, n3))
    for r in range(n3):
        K[r, indices[indptr[r]:indptr[r + 1]]] = data[indptr[r]:indptr[r + 1]]
    return K + np.triu(K, 1).T


def bolt_element(L=20.0, e=(0.0, 0.0, 1.0), A=50.0, I=400.0):
    R = axes(e)
    K = to_global(beam_k(L, E, E / (2 * (1 + NU)), A, I, I, 2 * I, 0.9 * A, 0.9 * A)[0], R)
    return K, R


def block_with_bolt(preload=1500.0):
    """Block 2 x 2 x 4 cells (one mesh); rigid faces z = 0 and z = top joined by a beam along z; the face x = 0 is clamped
    between them (not on the rigid faces), the face x = Lx is loaded."""
    m = box_mesh((2.0, 2.0, 4.0), (2, 2, 4))
    x = m.nodes
    Ctab, mat_of = iso_C(E, NU)[None], np.zeros(len(m.tets), np.int64)
    a, b = np.nonzero(x[:, 2] < 1e-9)[0], np.nonzero(x[:, 2] > 4.0 - 1e-9)[0]
    bld = Builder(x)
    pa, pb = np.array([1.0, 1.0, 0.0]), np.array([1.0, 1.0, 4.0])
    ia, ib = bld.rigid_body(a, pa, "a"), bld.rigid_body(b, pb, "b")
    K, R = bolt_element(4.0)
    bld.beam(ia, ib, K, R, E * 50.0 / 4.0, preload)
    mid = (x[:, 2] > 0.4) & (x[:, 2] < 3.6)
    fixed = np.zeros(3 * len(x), bool)
    for n in np.nonzero((x[:, 0] < 1e-9) & mid)[0]:
        fixed[3 * n:3 * n + 3] = True
    loaded = np.nonzero((x[:, 0] > 2.0 - 1e-9) & mid)[0]
    return m, Ctab, mat_of, bld.finish(fixed), fixed, loaded


def dense_T(con, fixed):
    """Explicit T (n_dof, nr) and offsets of the elimination, with the same reduced numbering as `assemble`."""
    n = con.n_dof
    fx = np.concatenate([fixed, np.zeros(n - len(fixed), bool)])
    dep = np.zeros(n, bool)
    dep[con.dep] = True
    keep = np.nonzero(~fx & ~dep)[0]
    T = np.zeros((n, len(keep)))
    T[keep, np.arange(len(keep))] = 1.0
    pos = {d: i for i, d in enumerate(keep)}
    for r, d in enumerate(con.dep):
        for p in range(con.ptr[r], con.ptr[r + 1]):
            if con.col[p] in pos:
                T[d, pos[con.col[p]]] += con.val[p]
    return T, keep


def upper_to_dense(n, indptr, indices, data):
    A = np.zeros((n, n))
    for r in range(n):
        A[r, indices[indptr[r]:indptr[r + 1]]] = data[indptr[r]:indptr[r + 1]]
    return A + np.triu(A, 1).T


# ------------------------------------------------------------------------------------------------ the element
def test_the_bolt_element_is_the_exact_timoshenko_beam():
    axis = np.array([0.3, -0.5, 0.8])
    L, A, I = 20.0, 50.0, 400.0
    K, _ = bolt_element(L, axis, A, I)
    G = E / (2 * (1 + NU))
    e = axis / np.linalg.norm(axis)
    tol = 1e-9 * np.abs(K).max()
    assert np.abs(K - K.T).max() < tol
    xb = e * L
    for d in np.eye(3):
        assert np.abs(K @ np.concatenate([d, [0, 0, 0], d, [0, 0, 0]])).max() < tol
        assert np.abs(K @ np.concatenate([[0, 0, 0], d, np.cross(d, xb), d])).max() < tol
    u = np.concatenate([np.zeros(6), e, np.zeros(3)])
    assert u @ K @ u == pytest.approx(E * A / L, rel=1e-12)
    u = np.concatenate([np.zeros(9), e])
    assert u @ K @ u == pytest.approx(G * 2 * I / L, rel=1e-12)
    t = axes(e)[1]
    f = np.concatenate([t, np.zeros(3)])
    w = np.linalg.solve(K[6:, 6:], f)
    assert w[:3] @ t == pytest.approx(L ** 3 / (3 * E * I) + L / (0.9 * G * A), rel=1e-12)


# ------------------------------------------------------------------------------------------------ elimination
def test_the_reduced_matrix_and_solution_equal_the_explicit_dense_elimination():
    m, Ctab, mat_of, con, fixed, loaded = block_with_bolt()
    g = np.zeros(3 * len(m.nodes))
    g[fixed] = 1e-3                                                       # a prescribed displacement of the support
    s = assemble(m.nodes, m.tets, mat_of, Ctab, fixed, g, con)
    n3, n = 3 * len(m.nodes), con.n_dof
    Kx = np.zeros((n, n))
    Kx[:n3, :n3] = dense_K(m.nodes, m.tets, Ctab, mat_of)
    for d, k in zip(con.beam_dofs, con.beam_k):
        Kx[np.ix_(d, d)] += k
    T, keep = dense_T(con, fixed)
    Kr = T.T @ Kx @ T
    assert np.abs(upper_to_dense(s.nr, s.indptr, s.indices, s.data) - Kr).max() < 1e-12 * np.abs(Kr).max()
    # right-hand side: loads (tension, shear, bending of the block) and the prescribed values
    F = np.zeros((n3, 2))
    for a in loaded:
        F[3 * a:3 * a + 3, 0] = [30.0, -20.0, 400.0]
        F[3 * a:3 * a + 3, 1] = [0.0, 0.0, -250.0]
    c = np.zeros(n)
    c[:n3][fixed] = g[fixed]
    for r, d in enumerate(con.dep):                                       # fixed masters move into the offset
        c[d] = sum(con.val[p] * (g[con.col[p]] if con.col[p] < n3 and fixed[con.col[p]] else 0.0)
                   for p in range(con.ptr[r], con.ptr[r + 1]))
    Fx = np.zeros((n, 2))
    Fx[:n3] = F
    br = T.T @ (Fx - Kx @ c[:, None])
    assert np.abs(s.rhs(F) - br).max() < 1e-12 * np.abs(br).max()
    w = np.linalg.solve(Kr, br)
    U = s.extended(w)
    ref = T @ w + c[:, None]
    assert np.abs(U - ref).max() < 1e-13 * np.abs(ref).max()
    # the residual of the reduced equations is zero and the bolt carries a part of the load
    _, Fint = recover(m.nodes, m.tets, mat_of, Ctab, np.ascontiguousarray(U[:n3]))
    fg, fl = s.beam_forces(U, np.zeros((1, 2)))
    assert np.abs(s.residual(Fint - F, fg)).max() < 1e-9 * np.abs(F).sum()
    assert abs(fl[0, 6, 0]) > 1.0


def test_the_preload_by_unit_states_equals_the_dense_gap_formulation():
    F_V = 1500.0
    m, Ctab, mat_of, con, fixed, _ = block_with_bolt(F_V)
    s = assemble(m.nodes, m.tets, mat_of, Ctab, fixed, np.zeros(3 * len(m.nodes)), con)
    Bu = s.elongation_loads([0])
    xu = np.linalg.solve(upper_to_dense(s.nr, s.indptr, s.indices, s.data), Bu)
    _, fu = s.beam_forces(s.extended(xu, [True]), np.ones((1, 1)))
    C = fu[:, 6, :]
    assert C.shape == (1, 1) and C[0, 0] < 0
    gap = preload_gaps(C, [F_V])
    U = s.extended(xu @ gap[:, None], [True])
    # dense reference: the gap DOF g in series with the axial stiffness, N = k (B u - g), the force -F_V on g
    n3, n = 3 * len(m.nodes), con.n_dof
    Kx = np.zeros((n + 1, n + 1))
    Kx[:n3, :n3] = dense_K(m.nodes, m.tets, Ctab, mat_of)
    d = con.beam_dofs[0]
    Kx[np.ix_(d, d)] += con.beam_k[0]
    k, e = con.beam_axial[0], con.beam_R[0, 0]
    Bv = np.zeros(n + 1)
    Bv[d[0:3]], Bv[d[6:9]] = -e, e
    Kx[:n, :n] -= k * np.outer(Bv[:n], Bv[:n])
    Bg = Bv.copy()
    Bg[-1] = -1.0
    Kx += k * np.outer(Bg, Bg)
    T, keep = dense_T(con, fixed)
    T = np.block([[T, np.zeros((n, 1))], [np.zeros((1, T.shape[1])), np.ones((1, 1))]])
    f = np.zeros(n + 1)
    f[-1] = -F_V
    ref = T @ np.linalg.solve(T.T @ Kx @ T, T.T @ f)
    assert np.abs(U[:, 0] - ref[:n]).max() < 1e-10 * np.abs(ref).max()
    _, fl = s.beam_forces(U, gap[:, None])
    assert fl[0, 6, 0] == pytest.approx(F_V, rel=1e-10)


def test_the_unit_states_are_homogeneous():
    m, Ctab, mat_of, con, fixed, _ = block_with_bolt()
    g = np.where(fixed, 0.05, 0.0)
    s = assemble(m.nodes, m.tets, mat_of, Ctab, fixed, g, con)
    s0 = assemble(m.nodes, m.tets, mat_of, Ctab, fixed, np.zeros_like(g), con)
    assert np.array_equal(s.elongation_loads([0]), s0.elongation_loads([0]))     # prescribed values do not enter them
    assert np.abs(s.rhs(np.zeros((len(g), 1)))).max() > 0                         # ... the load cases keep them
    U = s.extended(np.zeros((s.nr, 1)), [True])
    assert not U.any()


def test_a_preload_matrix_of_an_unstable_structure_is_refused():
    with pytest.raises(ConstraintError, match="not symmetric"):
        preload_gaps(np.array([[-1.0, 0.5], [0.0, -1.0]]), [1.0, 1.0])
    with pytest.raises(ConstraintError, match="does not resist"):
        preload_gaps(np.array([[0.1]]), [1.0])
    C = np.array([[-2.0, 0.5], [0.5, -1.0]])
    assert C @ preload_gaps(C, [3.0, 4.0]) == pytest.approx([3.0, 4.0])
    assert preload_gaps(np.zeros((0, 0)), np.zeros(0)).shape == (0,)


def test_conflicts_of_the_constraint_equations_are_refused():
    m = box_mesh((2.0, 2.0, 2.0), (1, 1, 1))
    top = np.nonzero(m.nodes[:, 2] > 2 - 1e-9)[0]
    b = Builder(m.nodes)
    b.rigid_body(top, [1, 1, 2], "a")
    with pytest.raises(ConstraintError, match="two rigid bodies"):
        b.rigid_body(top[:2], [1, 1, 2], "b")
    fixed = np.zeros(3 * len(m.nodes), bool)
    fixed[3 * top[0]] = True
    with pytest.raises(ConstraintError, match="held by a support"):
        b.finish(fixed)


# ------------------------------------------------------------------------------------------------ two plates, one bolt
def two_plates(L=40.0, t=10.0, n=(8, 8, 4)):
    """Two plates 40 x 40 x 10 on top of each other (one conforming mesh = bonded interface at z = t): P2 below, P1 above."""
    m = box_mesh((L, L, 2 * t), n)
    zc = m.nodes[m.tets[:, :4]].mean(axis=1)[:, 2]
    tet_part = (zc < t).astype(np.int32)                                  # 0 = P1 (top), 1 = P2 (bottom)
    tris, tri_parts = orient(m.nodes, m.tets, tet_part, m.tris)          # same order of the faces, owner part per face
    return dc.replace(m, tet_part=tet_part, part_names=["P1", "P2"], tris=tris, tri_parts=tri_parts, key="two_plates")


def bolted_project(F_A=0.0, F_V=10000.0, F_Q=0.0):
    lo, hi = 10.0, 30.0                                                   # head and nut bearing faces 20 x 20 at the centre
    p = Project.from_json('{"materials": [{"name": "Steel", "E": 210000.0, "nu": 0.3}]}')
    p.selections = [Selection("Head", faces=[6], box=Box((lo, lo, 19.9), (hi, hi, 20.1))),
                    Selection("Nut", faces=[5], box=Box((lo, lo, -0.1), (hi, hi, 0.1))),
                    Selection("Base1", faces=[5], box=Box((-0.1, -0.1, -0.1), (5.1, 40.1, 0.1))),
                    Selection("Base2", faces=[5], box=Box((34.9, -0.1, -0.1), (40.1, 40.1, 0.1))),
                    Selection("Top", faces=[6])]
    sup = [{"kind": "fixed", "selection": "Base1"}, {"kind": "fixed", "selection": "Base2"}]
    bolt = {"kind": "bolt", "head": "Head", "nut": "Nut", "d": 10.0, "bolt_class": "8.8", "preload": F_V, "name": "M10"}
    loads = {"Tension": [{"kind": "force", "selection": "Top", "F": [F_Q, 0.0, F_A]}]}
    p.analyses = [Analysis("S", supports=[load_feature(s) for s in sup], connections=[load_feature(bolt)],
                           cases=[LoadCase(k, [load_feature(x) for x in v]) for k, v in loads.items()])]
    return p


def interface_force(m: Mesh, dm, r, k):
    """Force of P2 on P1 through the bonded interface z = 10 (positive = compression): internal forces of the P1 elements."""
    P1 = m.tet_part == 0
    U = r.U[:, :, k].reshape(-1, 1)
    _, Fint = recover(m.nodes, m.tets[P1], dm.mat_of[P1], dm.Ctab, np.ascontiguousarray(U))
    iface = np.isclose(m.nodes[:, 2], 10.0)
    return Fint[3 * np.nonzero(iface)[0] + 2, 0].sum()


def test_two_plates_preload_and_external_tension():
    F_V, F_A = 10000.0, 4000.0
    m = two_plates()
    p = bolted_project(F_A, F_V)
    dm = build(p, m, p.analyses[0])
    r = static.solve(dm)
    assert r.case_names == ["Tension", "Bolt preload"]
    bf = r.info["bolts"]["forces"]["M10"]
    # preload state: N = F_V exactly, the clamped plates carry F_V in compression, no reaction at the supports
    assert bf["Bolt preload"]["F_axial"] == pytest.approx(F_V, rel=1e-9)
    assert interface_force(m, dm, r, 1) == pytest.approx(F_V, rel=1e-9)
    Rz = sum(v[2] for v in r.reactions["Bolt preload"].values())
    assert abs(Rz) < 1e-6 * F_V
    # external tension: bolt force F_V + Phi F_A with 0 < Phi < 1, clamp force F_V - (1 - Phi) F_A
    phi = bf["Tension"]["F_axial"] / F_A
    assert 0.0 < phi < 1.0
    clamp = F_V + interface_force(m, dm, r, 0)                            # superposition preload + load case
    assert clamp == pytest.approx(F_V - (1 - phi) * F_A, rel=1e-9)
    assert clamp > 0                                                      # the joint stays closed at this F_A
    assert max(r.equilibrium.values()) < 1e-9
    assert sum(v[2] for v in r.reactions["Tension"].values()) == pytest.approx(-F_A, rel=1e-9)   # reaction = -load
    assert r.info["bolts"]["gaps_mm"]["M10"] < 0                          # shortened by g: the preload pulls the faces together


def test_transverse_load_gives_bolt_shear_and_bending():
    m = two_plates(n=(8, 8, 2))
    p = bolted_project(F_A=0.0, F_V=5000.0, F_Q=1000.0)
    r = static.solve(build(p, m, p.analyses[0]))
    f = r.info["bolts"]["forces"]["M10"]["Tension"]
    assert 0 < f["F_shear"] < 1000.0 and f["M_bending"] > 0
    assert max(r.equilibrium.values()) < 1e-9


def test_bolt_without_preload_adds_no_case_and_other_analyses_refuse_it():
    m = two_plates(n=(8, 8, 2))
    p = bolted_project(F_A=1000.0)
    p.analyses[0].connections[0].preload = None
    r = static.solve(build(p, m, p.analyses[0]))
    assert r.case_names == ["Tension"] and r.info["bolts"]["preload_case"] is None
    a = dc.replace(p.analyses[0], type="arc_length")       # a type without the constraint elimination
    with pytest.raises(DiscretizationError, match="cannot take constraint equations"):
        build(p, m, a, require_support=False)


def test_bolt_faces_that_touch_a_support_are_refused():
    m = two_plates(n=(8, 8, 2))
    p = bolted_project()
    p.analyses[0].supports[0] = load_feature({"kind": "fixed", "selection": "Nut"})
    with pytest.raises(DiscretizationError, match="held by a support"):
        build(p, m, p.analyses[0])


def test_the_worker_files_keep_the_constraints(tmp_path):
    m = two_plates(n=(8, 8, 2))
    p = bolted_project(F_A=1000.0)
    dm = build(p, m, p.analyses[0])
    dm.save(tmp_path / "dm.npz")
    from feab.discrete import DiscreteModel
    r1, r2 = static.solve(dm), static.solve(DiscreteModel.load(tmp_path / "dm.npz"))
    assert np.array_equal(r1.U, r2.U) and r1.info["bolts"] == r2.info["bolts"]
