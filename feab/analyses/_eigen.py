"""Eigen driver shared by the natural frequencies (`modal`, `frame_modal`) and the linear buckling (`frame_buckling`).

The pencil K phi = lam B phi (symmetric, upper CSR on one pattern) is solved as B phi = nu A phi with A = K + s B positive
definite and lam = 1 / nu - s, so the largest nu are the lowest lam:
- natural frequencies: B = M (positive definite), s > 0 below the spectrum (a free body has lam = 0);
- buckling: B = -K_G, s = 0, K positive definite; only nu > 0 (lam > 0: the load factors of compression) are kept.
No own eigensolver: dense LAPACK for small problems (complete by construction), else Lanczos of ARPACK
(scipy.sparse.linalg.eigsh, regular mode with the A inner product) over ONE rslab factor of A.

Completeness is proved by the Sturm count: K - sigma B = A - (s + sigma) B and, A being positive definite, its number of
negative pivots (Sylvester's law of inertia) is the number of eigenvalues lam below sigma (buckling: of the positive ones).
The count at a bound just above the last mode found must equal the number of modes found; a missed (repeated or
clustered) eigenvalue makes it larger and the iteration is repeated with more vectors.
"""
from __future__ import annotations

from typing import NamedTuple

import numpy as np

from feab.kernel.solver import Factorization, SolverError, Upper, add_warnings

RES_TOL = 1e-8
BACKWARD_TOL = 1e-12
SHIFT_REL = 1e-9         # natural frequencies: s = SHIFT_REL * min(K_ii / M_ii); a free body or a prestressed one SHIFT_REL_FREE
SHIFT_REL_FREE = 1e-6
RIGID_REL = 1e-8          # lambda below RIGID_REL * max(K_ii / M_ii) may be a zero mode: the larger shift, no relative residual
ZERO_REL = 1e-13          # a free body: a mode this small is zero to round-off whatever its shape (separate bodies, mechanisms)
SHIFT_STEP = 100.0        # a free body whose modes fail the residual check is solved again with the shift x SHIFT_STEP


class EigenError(RuntimeError):
    pass


def lowest(n, indptr, indices, dK, dB, k, *, shift=0.0, positive_b=True, scale=None, dense_limit=600, budget_gb=None,
           threads=0) -> tuple[np.ndarray, np.ndarray, dict, dict]:
    """The k lowest eigenpairs (lam ascending, vectors (n, k')) of K phi = lam B phi; k' < k only when B is indefinite and
    fewer positive eigenvalues exist. Returns (lam, vectors, info, plan). `scale` = size of K_ii / B_ii (bound floor)."""
    K, B = Upper(n, indptr, indices, dK), Upper(n, indptr, indices, dB)
    if n <= dense_limit:
        lam, vecs = _dense(K, B, n, k, shift, positive_b)
        return lam, vecs, {"method": "dense LAPACK (complete)", "sturm": "not needed"}, {"engine": "dense", "n": n}
    return _sparse(K, B, dK, dB, indptr, indices, n, min(k, n - 1), shift, scale, budget_gb, threads, positive_b)


class Modes(NamedTuple):
    lam: np.ndarray        # eigenvalues, the rigid-body ones set to 0
    vecs: np.ndarray       # (n, k) mass-normalized
    rigid: np.ndarray      # (k,) bool: rigid-body modes of a free body
    info: dict             # shift_retries, max_residual and the driver's info
    plan: dict


def modal_modes(K: Upper, M: Upper, n, indptr, indices, dK, dM, want, *, free_body: bool, rigid_motions: np.ndarray | None = None,
                rigid_scale: float | None = None, stressed: bool = False, retries: int = 0, dense_limit: int = 600,
                budget_gb=None, threads: int = 0) -> Modes:
    """The lowest `want` natural modes of K phi = lam M phi (a free body: and its 6 rigid-body modes) on one pattern, shared by
    `modal`, `frame_modal` and the shells: the shift below the spectrum, the driver `lowest`, the mass normalization, the
    rigid-body flags and the residual check of every elastic pair. A mode of a free body is rigid by its shape: more than half
    of its kinetic energy is in the motions `rigid_motions` (n, 6) (`rigid_share`), or it is zero to round-off (ZERO_REL x
    `rigid_scale`, default the largest K_ii / M_ii). The size of lam alone does not tell: K_ii / M_ii grows with 1 / h^2, so
    the bending modes of a slender, finely meshed part lie below any fixed fraction of it. info["rigid_max_Hz"] = the
    largest frequency of the rigid modes, 0 to round-off for an element that carries rigid motions without strain.
    K, M are the `Upper` of dK, dM (the caller checked the mass diagonal). `stressed` (K includes K_G): the larger shift, and
    a compression above the critical load (K + K_G not positive definite) is an EigenError. A free body whose elastic modes
    fail the residual check is solved again with the shift x SHIFT_STEP, up to `retries` times (the factor of K + s M is near
    singular on the rigid motions; heavy masses on rigid faces need a larger shift)."""
    ratio = K.d / M.d
    k = want + (6 if free_body else 0)
    s_free = SHIFT_REL_FREE * float(ratio.min())
    s = s_free if free_body or stressed else SHIFT_REL * float(ratio.min())
    info: dict = {}
    attempt = 0
    while True:
        try:
            vals, vecs, einfo, plan = lowest(n, indptr, indices, dK, dM, k, shift=s, scale=float(ratio.max()),
                                             dense_limit=dense_limit, budget_gb=budget_gb, threads=threads)
        except SolverError as e:
            if not stressed:
                raise
            raise EigenError(f"K + K_G is not positive definite: the compression of the base state is above the critical load ({e})") from None
        if stressed and not free_body and vals[0] < 0:
            raise EigenError("K + K_G is not positive definite: the compression of the base state is above the critical load")
        vecs = vecs / np.sqrt(np.einsum("ij,ij->j", vecs, M @ vecs))
        scale = float(ratio.max() if rigid_scale is None else rigid_scale)
        zero = vals < RIGID_REL * scale
        rigid = np.zeros(len(vals), bool)
        if free_body:
            rigid = vals < ZERO_REL * scale
            if rigid_motions is not None:
                rigid |= rigid_share(M, vecs, rigid_motions) > 0.5
            zero = zero | rigid
        if zero.any() and s < s_free:
            # a supported body with rigid motions left (a mechanism, e.g. only uz held): the small shift assumed K
            # positive definite; near its zero modes the factor of K + s M is so near singular that the Lanczos vectors
            # of the elastic modes keep residuals of eps lam / s (measured 1.6e-8 at 1e-9, 5e-11 at the free-body shift)
            s = s_free
            info["zero_modes_shift"] = True
            continue
        try:
            info["max_residual"] = check_residuals(residuals(K, M, vals, vecs), zero=zero)
            break
        except EigenError:
            if not zero.any() or attempt == retries:
                raise
            attempt += 1
            s *= SHIFT_STEP
            info["shift_retries"] = attempt
    info.update(einfo)
    if rigid.any():
        info["rigid_max_Hz"] = float(np.sqrt(max(vals[rigid].max(), 0.0)) / (2 * np.pi))
    return Modes(np.where(rigid, 0.0, vals), vecs, rigid, info, plan)


def rigid_share(M, vecs: np.ndarray, R: np.ndarray) -> np.ndarray:
    """(k,) the part of the kinetic energy of the mass-normalized modes `vecs` (n, k) in the span of the motions R (n, 6)."""
    MR = M @ R
    d = np.sqrt(np.maximum(np.einsum("ij,ij->j", R, MR), 1e-300))
    val, Q = np.linalg.eigh((R / d).T @ (MR / d))
    ok = val > 1e-12 * val.max()                          # e.g. a straight line of points: no rotation about itself
    return (((vecs.T @ (MR / d)) @ Q[:, ok]) ** 2 / val[ok]).sum(axis=1)


def buckling_modes(n, indptr, indices, dK, dB, k, **kw) -> tuple[np.ndarray, np.ndarray, dict, dict, float]:
    """The lowest k positive load factors of K phi = lam B phi (B = -K_G; `lowest` with positive_b=False, keywords
    passed on), checked by their residuals: (lam, vectors, info, plan, largest relative residual); lam is empty when the
    compression gives no positive load factor."""
    try:
        lam, vecs, info, plan = lowest(n, indptr, indices, dK, dB, k, positive_b=False, **kw)
    except EigenError as e:
        if "no positive" not in str(e):
            raise
        return np.zeros(0), np.zeros((n, 0)), {}, {}, 0.0
    worst = check_residuals(residuals(Upper(n, indptr, indices, dK), Upper(n, indptr, indices, dB), lam, vecs))
    return lam, vecs, info, plan, worst


def _positive(nu: np.ndarray) -> np.ndarray:
    """Indices of the nu > 0 (with a rounding margin), largest first."""
    idx = np.flatnonzero(nu > 1e-14 * max(float(np.abs(nu).max(initial=0.0)), 1e-300))
    return idx[np.argsort(-nu[idx])]


def _dense(K, B, n, k, s, positive_b):
    import scipy.linalg as la
    I = np.eye(n)
    Kd, Bd = K @ I, B @ I
    if positive_b:
        return la.eigh(Kd, Bd, subset_by_index=[0, min(k, n) - 1])
    nu, V = la.eigh(Bd, Kd + s * Bd)
    idx = _positive(nu)[:k]
    return 1.0 / nu[idx] - s, V[:, idx]


def _sparse(K, B, dK, dB, indptr, indices, n, k, s, scale, budget_gb, threads, positive_b=True):
    import scipy.sparse.linalg as sla
    fac = Factorization(n, indptr, indices, dK + s * dB, budget_gb=budget_gb, precision="float64", threads=threads, nrhs=1)
    solves = [0]

    def ainv(x):
        solves[0] += 1
        # one solve without refinement: the float64 factor of A is accurate, and every returned pair is checked by
        # its own residual afterwards (the refinement loop cost a product with A per solve)
        return fac.solve_plain(np.asarray(x, float))

    op = lambda f: sla.LinearOperator((n, n), matvec=f, dtype=float)  # noqa: E731
    Aop, Bop, Ainv = op(lambda x: K @ x + s * (B @ x)), op(lambda x: B @ x), op(ainv)
    Kop = op(lambda x: K @ x)
    v0 = np.random.default_rng(1).standard_normal(n)
    kk, attempts = k, []
    for _ in range(4):
        ncv = min(n - 1, max(2 * kk + 1, kk + 20))
        if fac.released:
            fac.refactor(fac.data)                     # a repeated run after the Sturm count freed the factor
        if positive_b:
            # B positive definite: ARPACK shift-invert mode, OP = (K - sigma B)^-1 B with sigma = -s, B inner product.
            # It needs only products with B (the regular mode with the A inner product also needed K and B each step).
            lam, vecs = sla.eigsh(Kop, k=kk, M=Bop, sigma=-s, OPinv=Ainv, which="LM", v0=v0, ncv=ncv, tol=0)
            order = np.argsort(lam)
            lam, vecs = lam[order], vecs[:, order]
        else:
            nu, vecs = sla.eigsh(Bop, k=kk, M=Aop, Minv=Ainv, which="LA", v0=v0, ncv=ncv, tol=0)
            idx = _positive(nu)
            if not len(idx):
                raise EigenError("no positive eigenvalue exists")
            lam, vecs = 1.0 / nu[idx] - s, vecs[:, idx]
        lam_k = float(lam[min(k, len(lam)) - 1])
        floor = 64 * np.finfo(float).eps * float(scale if scale is not None else abs(lam_k))
        fac.free_numeric()                             # the count factors K - sigma B: never two factors in memory
        bound, count = count_below(fac, dK, dB, lam_k, floor)
        found = int(np.sum(lam <= bound))
        attempts.append({"vectors": kk, "found_below_bound": found, "sturm_count": count})
        if count == found:
            break
        if count < found:
            raise EigenError(f"the Sturm count ({count}) is below the number of modes found ({found}): spurious eigenvalues")
        kk = min(n - 1, count + 2)                         # missed (repeated / clustered) eigenvalues: more vectors
    else:
        raise EigenError(f"the modes stay incomplete after {len(attempts)} attempts: {attempts}")
    plan = fac.plan.as_dict()
    fac.release()
    info = {"method": "shift-invert Lanczos (ARPACK) over an rslab factor", "shift": -s, "solves": solves[0],
            "sturm": {"bound_lambda": bound, "negative_pivots": count, "complete": True}, "attempts": attempts}
    add_warnings(info, "shift factor", fac)
    keep = min(k, len(lam))
    return lam[:keep], vecs[:, :keep], info, plan


def count_below(fac: Factorization, dK, dB, lam, floor) -> tuple[float, int]:
    """(bound, number of eigenvalues below it): negative pivots of K - sigma B at a bound just above
    lam; the bound moves up a little when the engine refuses the matrix or perturbs a pivot (sigma near an eigenvalue)."""
    sigma = max(lam * (1 + 1e-7), lam + floor)
    for _ in range(8):
        try:
            (_, neg, zero), pert = fac.inertia_of(dK - sigma * dB)
            if not zero and not pert:
                return sigma, neg
        except SolverError:
            pass
        sigma = sigma + max(abs(sigma) * 1e-6, floor)
    raise EigenError("the Sturm count could not be made: every bound near the last mode was refused")


def residuals(K, B, lam, vecs) -> np.ndarray:
    """(2, k): the relative residual ||K phi - lam B phi|| / max(||K phi||, |lam| ||B phi||) and the backward error
    ||K phi - lam B phi|| / ((||K||_1 + |lam| ||B||_1) ||phi||) of every pair (K, B are `Upper`)."""
    KV, BV = K @ vecs, B @ vecs
    r = np.linalg.norm(KV - BV * lam, axis=0)
    rel = r / np.maximum(np.maximum(np.linalg.norm(KV, axis=0), np.abs(lam) * np.linalg.norm(BV, axis=0)), 1e-300)
    back = r / np.maximum((K.norm1() + np.abs(lam) * B.norm1()) * np.linalg.norm(vecs, axis=0), 1e-300)
    return np.array([rel, back])


def check_residuals(res: np.ndarray, which: np.ndarray | None = None, zero: np.ndarray | None = None) -> float:
    """Largest relative residual of the selected pairs (`which`, default all). A pair passes with a relative residual up to
    RES_TOL, or - when that is limited by the rounding of K (low modes of a stiff, finely divided model) - with a backward
    error up to BACKWARD_TOL. A near-zero pair (`zero`: a rigid motion) has no scale of its own (K phi and lam M phi both
    vanish, the relative residual is about 1 for any accuracy): it is measured against the norms, by the backward error
    ||K phi - lam M phi|| / ((||K|| + lam ||M||) ||phi||) alone, and left out of the returned largest residual. Otherwise
    EigenError."""
    k = res.shape[1]
    sel = np.ones(k, bool) if which is None else np.asarray(which, bool).copy()
    z = np.zeros(k, bool) if zero is None else np.asarray(zero, bool) & sel
    bad = sel & np.where(z, res[1] > BACKWARD_TOL, (res[0] > RES_TOL) & (res[1] > BACKWARD_TOL))
    if bad.any():
        j = int(np.flatnonzero(bad)[0])
        kind = "a rigid-body mode" if z[j] else "a mode"
        raise EigenError(f"{kind} does not satisfy K phi = lam B phi (relative residual {res[0, j]:.2e}, limit {RES_TOL:.0e}; "
                         f"backward error {res[1, j]:.2e}, limit {BACKWARD_TOL:.0e})")
    e = sel & ~z
    return float(res[0, e].max()) if e.any() else 0.0
