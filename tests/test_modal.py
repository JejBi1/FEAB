"""Natural frequencies: dense reference, Sturm-proved completeness, beam theory, free body, effective mass."""
import numpy as np
import pytest

from feab.analyses import modal
from feab.discrete import build
from feab.model import Analysis, Project, Selection, load_feature
from tests.helpers import box_mesh

E, NU, RHO = 210000.0, 0.3, 7.85e-9


def project(supports, modes=10):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r, "rho": %r}]}' % (E, NU, RHO))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    p.analyses = [Analysis(name="M", type="modal", supports=[load_feature(s) for s in supports], settings={"modes": float(modes)})]
    return p


def run(p, mesh):
    dm = build(p, mesh, p.analyses[0], "structural", None, {**modal.SETTINGS, **p.analyses[0].settings}, False)
    return modal.solve(dm)


def test_sparse_path_equals_the_dense_solution(monkeypatch):
    m = box_mesh((10, 10, 120), (2, 2, 12))                         # ~2 300 free DOFs: sparse path
    p = project([{"kind": "fixed", "selection": "F5"}], modes=8)
    r = run(p, m)
    assert "Lanczos" in r.info["method"] and r.info["sturm"]["complete"]
    monkeypatch.setattr(modal, "DENSE_LIMIT", 10 ** 6)
    d = run(p, m)
    assert d.info["method"].startswith("dense")
    assert np.allclose(r.eigenvalues, d.eigenvalues, rtol=1e-8)            # ARPACK vs LAPACK: 6e-10
    # a near pair (582.47 / 582.81 Hz) may mix its two shapes; the sums of the effective masses do not depend on that
    assert np.allclose(r.effective_mass.sum(axis=0), d.effective_mass.sum(axis=0), rtol=1e-7)


def test_cantilever_against_beam_theory_and_the_repeated_pair():
    L, b = 200.0, 10.0
    m = box_mesh((b, b, L), (2, 2, 20))
    r = run(project([{"kind": "fixed", "selection": "F5"}], modes=6), m)
    A, I = b * b, b ** 4 / 12
    f1 = 1.8751 ** 2 / (2 * np.pi) * np.sqrt(E * I / (RHO * A * L ** 4))
    f = r.frequencies
    assert f[0] == pytest.approx(f1, rel=0.02)                      # Euler-Bernoulli; shear and tet10 within 2 %
    assert f[1] == pytest.approx(f[0], rel=2e-3)                    # square section: a repeated bending pair, both found
    assert r.info["sturm"]["negative_pivots"] >= 6
    # the bending pair carries ~61 % of the moving mass in x (the pair may mix x and y; their sum per direction does not)
    em = r.effective_mass[:2, 0].sum() / r.total_mass[0]
    assert em == pytest.approx(0.613, abs=0.03)


def test_free_body_has_six_rigid_modes():
    m = box_mesh((20, 20, 60), (2, 2, 6))
    r = run(project([], modes=4), m)
    assert r.rigid.sum() == 6 and np.all(r.frequencies[:6] == 0)
    assert np.all(r.frequencies[6:] > 1000)
    assert len(r.frequencies) == 10
    # rigid modes carry the whole mass
    assert r.effective_mass[:6, 0].sum() == pytest.approx(RHO * 20 * 20 * 60, rel=1e-6)


def test_all_modes_sum_to_the_total_mass():
    m = box_mesh((10, 10, 30), (1, 1, 2))
    p = project([{"kind": "fixed", "selection": "F5"}], modes=10 ** 4)
    r = run(p, m)
    assert r.info["method"].startswith("dense")
    assert np.allclose(r.effective_mass.sum(axis=0)[:3], r.total_mass[:3], rtol=1e-9)
    s = r.summary()
    assert s["cumulative_effective_mass"]["z"] == pytest.approx(1.0, rel=1e-9)


def test_axial_mode_of_a_fixed_free_bar():
    L = 100.0
    m = box_mesh((2, 2, L), (1, 1, 20))
    sym = [{"kind": "displacement", "selection": "F1", "ux": 0}, {"kind": "displacement", "selection": "F3", "uy": 0},
           {"kind": "displacement", "selection": "F5", "uz": 0}]
    r = run(project(sym, modes=3), m)
    f_ax = np.sqrt(E / RHO) / (4 * L)
    z_share = r.effective_mass[:, 2] / r.total_mass[2]
    j = int(np.argmax(z_share))
    assert r.frequencies[j] == pytest.approx(f_ax, rel=0.01)
    assert z_share[j] == pytest.approx(8 / np.pi ** 2, rel=0.02)


@pytest.mark.parametrize("dz", [0.0, -5.0, 4000.0])
def test_supported_body_with_rigid_motions_passes_on_any_placement(dz):
    """uz = 0 on every face leaves x, y and rz free (3 zero modes of a supported body, NAFEMS FV52): the small shift of a
    positive definite K made the elastic residuals eps lam / s (1.6e-8, rejected depending on the placement); the
    free-body shift is used once zero modes appear, and the zero modes are measured by the backward error."""
    m = box_mesh((100, 100, 10), (6, 6, 1))
    m.nodes = m.nodes + [0.0, 0.0, dz]
    r = run(project([{"kind": "displacement", "selection": f"F{i}", "uz": 0.0} for i in range(1, 7)], modes=6), m)
    assert "Lanczos" in r.info["method"] and r.info.get("zero_modes_shift")
    assert np.all(r.frequencies[:3] < 1e-3 * r.frequencies[3]) and r.info["max_residual"] < 1e-9


def test_residual_check_rejects_a_wrong_pair():
    """The scale-aware check still refuses a wrong pair: an elastic vector off by 1e-3 of another mode, a wrong
    eigenvalue, and a 'zero' mode that is no rigid motion."""
    from feab.analyses import _eigen
    from feab.analyses._space import Space
    from feab.kernel.solver import Upper
    m = box_mesh((20, 20, 60), (2, 2, 6))
    p = project([], modes=4)
    dm = build(p, m, p.analyses[0], "structural", None, {**modal.SETTINGS, **p.analyses[0].settings}, False)
    st = Space.homogeneous(dm)
    K, M = Upper(st.n, st.indptr, st.indices, st.dK), Upper(st.n, st.indptr, st.indices, st.consistent_mass())
    md = _eigen.modal_modes(K, M, st.n, st.indptr, st.indices, st.dK, st.consistent_mass(), 4, free_body=True)
    lam, V, zero = md.lam, md.vecs, md.rigid
    assert _eigen.check_residuals(_eigen.residuals(K, M, lam, V), zero=zero) < 1e-8
    bad = V.copy()
    bad[:, 6] += 1e-3 * V[:, 7] / np.linalg.norm(V[:, 7]) * np.linalg.norm(V[:, 6])
    with pytest.raises(_eigen.EigenError):
        _eigen.check_residuals(_eigen.residuals(K, M, lam, bad), zero=zero)
    with pytest.raises(_eigen.EigenError):
        _eigen.check_residuals(_eigen.residuals(K, M, lam * np.where(zero, 1.0, 1 + 1e-3), V), zero=zero)
    with pytest.raises(_eigen.EigenError, match="rigid-body"):
        _eigen.check_residuals(_eigen.residuals(K, M, lam, np.column_stack([V[:, 6], V[:, 1:]])), zero=zero)


def test_the_slow_bending_modes_of_a_slender_free_strip_are_not_rigid():
    """1 x 10 x 300 mm: the first bending mode lies at 1e-9 of the largest K_ii / M_ii, below any bound of the size alone."""
    L, t = 300.0, 1.0
    r = run(project([], modes=3), box_mesh((t, 10.0, L), (1, 5, 150)))
    f = 1.02827 * t / L ** 2 * np.sqrt(E / RHO) * np.array([1.0, 2.7566, 5.404])       # Euler-Bernoulli, free - free
    assert r.rigid.sum() == 6 and not r.rigid[6:].any()
    assert np.allclose(r.frequencies[6:9], f, rtol=5e-3)


def test_two_separate_free_bodies_have_twelve_zero_modes():
    from tests.helpers import two_blocks
    m = two_blocks((1, 1, 1), (1, 1, 1))
    m.nodes[len(m.nodes) // 2:, 2] += 5.0                            # apart
    r = run(project([], modes=8), m)
    assert r.rigid.sum() == 12 and (r.frequencies[12:] > 1000).all()
