"""Direct solver rules: refactor on the same pattern, the float32 -> float64 retry, the accepted backward error warning."""
import numpy as np
import pytest
import scipy.sparse as sp

from feab.kernel.solver import GB, Factorization, SolverError

rslab = pytest.importorskip("rslab")


def laplacian(n: int, shift: float = 1.0):
    """Upper CSR of the 1D Laplacian + shift * I (SPD): (indptr, indices, data, full matrix)."""
    A = sp.diags([-np.ones(n - 1), (2.0 + shift) * np.ones(n), -np.ones(n - 1)], [-1, 0, 1]).tocsr()
    U = sp.triu(A).tocsr()
    U.sort_indices()
    return U.indptr, U.indices, U.data.copy(), A.toarray()


def nearly_singular():
    """[[1, a], [a, 1]] with a = 1 - 1e-10: positive definite in float64, rank deficient once rounded to float32."""
    return np.array([0, 2, 3]), np.array([0, 1, 1]), np.array([1.0, 1.0 - 1e-10, 1.0])


def test_refactor_reuses_the_analysis_and_solves_the_new_values():
    n = 40
    indptr, indices, data, A = laplacian(n)
    fac = Factorization(n, indptr, indices, data)
    sym = fac._sym
    b = np.linspace(1.0, 2.0, n)[:, None]
    x1, _ = fac.solve(b)
    assert np.allclose(A @ x1, b, rtol=0, atol=1e-12)
    data2 = data.copy()
    data2[indices == np.repeat(np.arange(n), np.diff(indptr))] += 3.0          # diagonal + 3
    fac.refactor(data2)
    assert fac._sym is sym and fac.factorizations == 2 and fac.plan.precision == "float64"
    x2, info = fac.solve(b)
    A2 = A + 3.0 * np.eye(n)
    assert np.abs(A2 @ x2 - b).max() < 1e-12 and info["backward_error"] <= 1e-12
    with pytest.raises(SolverError, match="pattern"):
        fac.refactor(data2[:-1])


def test_refactor_keeps_the_inertia_check():
    n = 10
    indptr, indices, data, _ = laplacian(n)
    fac = Factorization(n, indptr, indices, data)
    neg = data.copy()
    neg[indices == np.repeat(np.arange(n), np.diff(indptr))] -= 10.0           # indefinite
    with pytest.raises(SolverError, match="free body or a mechanism"):
        fac.refactor(neg)


def test_a_refused_float32_factor_is_repeated_in_float64():
    indptr, indices, data = nearly_singular()
    fac = Factorization(2, indptr, indices, data, precision="float32")
    assert fac.plan.precision == "float64" and fac.plan.retried_float64
    assert any("repeated in float64" in w for w in fac.warnings)
    x, info = fac.solve(np.array([[1.0], [1.0]]))
    assert info["backward_error"] <= 1e-12
    assert x[0, 0] == pytest.approx(1.0 / (2.0 - 1e-10), rel=1e-5)


def test_the_retry_also_applies_to_refactor_and_to_auto_precision():
    indptr, indices, data = nearly_singular()
    ok = np.array([2.0, 0.5, 2.0])
    fac = Factorization(2, indptr, indices, ok, precision="float32")
    assert fac.plan.precision == "float32" and not fac.warnings
    fac.refactor(data)
    assert fac.plan.precision == "float64" and fac.plan.retried_float64
    # auto chooses float32 when only that fits the budget; the retry needs the float64 plan inside the budget
    sym = rslab.analyze(sp.csc_matrix((np.ones(3, np.float32), indices, indptr), shape=(2, 2)), path="ldlt")
    plan32, plan64 = (sym.memory_plan(p, nrhs=1)["peak_bytes"] / GB for p in ("float32", "float64"))
    assert plan32 < plan64
    budget = 0.5 * (plan32 + plan64)
    f32 = Factorization(2, indptr, indices, ok, precision="auto", budget_gb=budget)
    assert f32.plan.precision == "float32"
    with pytest.raises(SolverError, match="does not fit the budget"):
        Factorization(2, indptr, indices, data, precision="auto", budget_gb=budget)


def test_a_backward_error_above_the_tolerance_but_accepted_gives_a_warning():
    n = 30
    indptr, indices, data, _ = laplacian(n, shift=1e-3)
    fac = Factorization(n, indptr, indices, data)
    b = np.ones((n, 1))
    _, info = fac.solve(b, tol=1e-30, max_refine=1)
    assert "warning" in info and "ill-conditioned" in info["warning"] and info["backward_error"] <= 1e-8
    assert fac.warnings == [info["warning"]]
    _, info = fac.solve(b)
    assert "warning" not in info
