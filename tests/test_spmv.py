"""Parallel symmetric product of the upper CSR triangle (feab.kernel.spmv) and the factor helpers of the eigen driver."""
import numba
import numpy as np
import scipy.sparse as sp

from feab.kernel.solver import Factorization, Upper
from feab.kernel.spmv import sym_matvec


def _upper(n, density, seed):
    rng = np.random.default_rng(seed)
    A = sp.random(n, n, density=density, random_state=rng, format="csr")
    A = A + A.T + sp.diags(np.full(n, 10.0))
    U = sp.triu(A).tocsr()
    U.sort_indices()
    return U


def test_parallel_product_equals_scipy_bit_for_bit_for_any_thread_count():
    U = _upper(3000, 2e-3, 1)
    Ut = U.T.tocsr()
    Ut.sort_indices()
    d = U.diagonal()
    rng = np.random.default_rng(2)
    for x in (rng.standard_normal(3000), rng.standard_normal((3000, 3))):
        ref = U @ x + U.T @ x - (d[:, None] * x if x.ndim == 2 else d * x)
        before = numba.get_num_threads()
        try:
            out = []
            for t in (1, min(4, numba.config.NUMBA_NUM_THREADS)):
                numba.set_num_threads(t)
                out.append(sym_matvec(U, Ut, d, x))
        finally:
            numba.set_num_threads(before)
        assert np.array_equal(out[0], out[1])
        assert np.array_equal(out[0], ref)


def test_upper_uses_the_parallel_product_above_the_row_limit():
    n = Upper.PARALLEL_MIN + 5
    U = _upper(n, 1e-4, 3)
    A = Upper(n, U.indptr, U.indices, U.data)
    x = np.random.default_rng(4).standard_normal(n)
    y = A @ x
    assert A._Ut is not None                                # the parallel path ran
    assert np.array_equal(y, U @ x + U.T @ x - U.diagonal() * x)


def test_free_numeric_and_refactor_give_the_same_solution():
    U = _upper(400, 1e-2, 5)
    f = Factorization(400, U.indptr, U.indices, U.data)
    b = np.random.default_rng(6).standard_normal(400)
    x1 = f.solve_plain(b)
    f.free_numeric()
    assert f.released
    f.refactor(f.data)
    assert not f.released
    assert np.array_equal(f.solve_plain(b), x1)
    A = (U + U.T - sp.diags(U.diagonal())).toarray()
    assert np.linalg.norm(A @ x1 - b) <= 1e-10 * np.linalg.norm(b)


def test_the_default_budget_is_80_percent_of_the_free_memory(monkeypatch):
    """No budget given = 80 % of the free RAM: float32 when only that fits, refused when nothing fits."""
    import pytest

    from feab.kernel import solver as sv
    U = _upper(3000, 2e-3, 7)
    need = Factorization(3000, U.indptr, U.indices, U.data).plan.plan_gb
    monkeypatch.setattr(sv, "free_ram_gb", lambda: (need["float32"] + need["float64"]) / 2 / 0.8)
    f = Factorization(3000, U.indptr, U.indices, U.data)
    assert f.plan.precision == "float32" and f.plan.budget_gb == pytest.approx((need["float32"] + need["float64"]) / 2)
    monkeypatch.setattr(sv, "free_ram_gb", lambda: need["float32"] / 2 / 0.8)
    with pytest.raises(sv.MemoryPlanError):
        Factorization(3000, U.indptr, U.indices, U.data)
