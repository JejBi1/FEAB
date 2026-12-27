"""Direct solver engines behind one interface, with the memory plan made BEFORE the factorization.

rslab (pure Rust, MIT) is the engine; SciPy's SuperLU is only a fallback when rslab is not installed (slow, more
memory, no plan). Precision rule: float64 when it fits the budget; float32 + refinement in float64 when only that fits
or when the caller asks for it above a size (`mixed_above_gb`: a large static solve); otherwise `MemoryPlanError` with the
numbers - a solve that would page is never started. A float32 solve is accepted only when the refinement converges (the
estimated relative error of X at most `FORWARD_TOL`), else the factor is repeated in float64 (or SolverError when float64
does not fit): a small backward error alone does not bound the error of an ill-conditioned system.

A float32 factor that the engine refuses (inertia not positive definite, perturbed pivots, rank deficiency) is repeated
in float64 when the float64 plan fits the budget; only a float64 failure is reported as "a free body or a mechanism".
`Factorization.refactor(data)` factors new values on the same pattern with the same symbolic analysis and the same
rules (Newton iterations). A solve whose backward error stays between the tolerance and `ACCEPT_BE` after the
refinement limit is accepted with a warning in its info; above `ACCEPT_BE` it is an error.
"""
from __future__ import annotations

import dataclasses as dc
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from feab.kernel import cache, usable_cpus
from feab.kernel.cache import memo

GB = 1024 ** 3
ACCEPT_BE = 1e-8                 # largest backward error that is accepted (with a warning) after the refinement limit
MIXED_GB = 2.0                   # float64 plan from which a static solve takes float32 + refinement (`mixed_above_gb`)
FORWARD_TOL = 1e-8               # float32 factor: largest estimated relative error of X that is accepted (_refine32)


class SolverError(RuntimeError):
    pass


_RS_LOCK = threading.Lock()
_RS: ThreadPoolExecutor | None = None


def rs(fn, *args, **kw):
    """Call rslab on ONE long-lived thread. rslab 1.14 crashes (access violation) once threads that called it have ended
    and new threads call it (a QThread per window job, the idle threads of anyio); one thread that stays is safe."""
    global _RS
    if threading.current_thread().name.startswith("rslab"):
        return fn(*args, **kw)
    with _RS_LOCK:
        if _RS is None:
            _RS = ThreadPoolExecutor(1, thread_name_prefix="rslab")
    return _RS.submit(fn, *args, **kw).result()


MEMORY_ADVICE = ("; raise the budget (set_memory_budget, at most what the computer has free: a solve that pages is never "
                 "started), or make the problem smaller: a coarser mesh (a larger element size, refinement only where the "
                 "result is read), symmetry, or the parts that do not matter as rigid or removed. FEAB has no out-of-core "
                 "solver: the factor must fit in memory")
FLOAT32_NOTE = (" (float32 rounds the pivots of a matrix that is positive definite in float64 to zero or below: thin or "
                "flat elements, a much stiffer part next to a soft one; this is not a mechanism)")


class MemoryPlanError(SolverError):
    pass


@dc.dataclass
class Plan:
    engine: str
    precision: str
    n: int
    nnz: int
    factor_nnz: int = 0
    plan_gb: dict = dc.field(default_factory=dict)
    budget_gb: float | None = None
    retried_float64: bool = False    # the float32 factor was refused (or did not converge) and repeated in float64

    def as_dict(self) -> dict:
        return dc.asdict(self)


def free_ram_gb() -> float | None:
    try:
        import psutil
        return psutil.virtual_memory().available / GB
    except Exception:
        return None


def default_budget_gb() -> float | None:
    f = free_ram_gb()
    return None if f is None else 0.8 * f


def _budget_after_release(budget_gb: float | None, own: bool, need_gb: float) -> float | None:
    """`own` = the budget is the default one (80 % of the free RAM). When the plan does not fit it and the cache of the
    worker holds matrices (`feab.kernel.cache`: they stay between the jobs), they are given back (the symbolic analysis stays)
    and the budget is taken again, before the plan is refused or lowered to a smaller precision."""
    if own and budget_gb is not None and need_gb > budget_gb and cache.size():
        cache.release(keep=("analysis",))
        return default_budget_gb()
    return budget_gb


class Upper:
    """Symmetric matrix from its upper CSR: y = A x."""

    PARALLEL_MIN = 20000            # rows from which the parallel numba product is used (below: SciPy, no numba import)

    def __init__(self, n, indptr, indices, data):
        import scipy.sparse as sp
        self.U = sp.csr_matrix((data, indices, indptr), shape=(n, n))
        self.d = self.U.diagonal()
        self._Ut = None

    def __matmul__(self, x):
        if (self.U.shape[0] >= self.PARALLEL_MIN and self.U.dtype == np.float64 and np.isrealobj(x)):
            from feab.kernel.spmv import sym_matvec
            if self._Ut is None:                       # U^T as CSR, made once (12 bytes per entry)
                self._Ut = self.U.T.tocsr()
                self._Ut.sort_indices()
            return sym_matvec(self.U, self._Ut, np.asarray(self.d, np.float64), np.asarray(x, np.float64))
        return self.U @ x + self.U.T @ x - self.d[:, None] * x if x.ndim == 2 else self.U @ x + self.U.T @ x - self.d * x

    def norm1(self) -> float:
        """1-norm of the symmetric matrix (largest column sum of |A|)."""
        U = abs(self.U)
        return float((np.asarray(U.sum(axis=0)).ravel() + np.asarray(U.sum(axis=1)).ravel() - np.abs(self.d)).max(initial=0.0))


def merge_info(info: dict, base: dict) -> dict:
    """`info.update(base)` that keeps the "warnings" of both (those of `base`, e.g. of the discretization, first; no
    duplicates): a plain update would replace the warnings an analysis made before. Returns `info`."""
    texts = [*(base.get("warnings") or []), *(info.get("warnings") or [])]
    info.update(base)
    if texts:
        info["warnings"] = list(dict.fromkeys(texts))
    return info


def add_warnings(info: dict, label: str, source, limit: int = 5) -> dict:
    """Copy the warnings of a `Factorization` / `SymmetricSweep` (or a list of texts; None = nothing) into
    info["warnings"] as "label: text": the existing warnings are kept, no duplicates, at most `limit` texts per call plus
    a count of the rest. Returns `info`."""
    texts = list(source) if isinstance(source, (list, tuple)) else list(getattr(source, "warnings", None) or [])
    if not texts:
        return info
    new = [f"{label}: {w}" for w in texts]
    if len(new) > limit:
        new = new[:limit] + [f"{label}: {len(new) - limit} more similar warning(s)"]
    out = list(info.get("warnings") or [])
    out += [w for w in dict.fromkeys(new) if w not in out]
    info["warnings"] = out
    return info


class Factorization:
    """Analyse + factor once, then solve any number of right-hand sides; `refactor` = new values on the same pattern."""

    def __init__(self, n, indptr, indices, data, *, budget_gb: float | None = None, precision: str = "auto", threads: int = 0,
                 nrhs: int = 1, indefinite: bool = False, mixed_above_gb: float | None = None):
        """`mixed_above_gb` (precision "auto" only): float32 + refinement also when the float64 plan fits but needs at least
        this much (a large model solved a few times, e.g. `MIXED_GB` for a static solve): the factor takes about half the
        memory and 0.6 of the time; a refinement that does not converge repeats it in float64 (`_refine32`)."""
        self.n, self.indptr, self.indices, self.data = n, indptr, indices, data
        self.indefinite = indefinite                       # accept negative pivots (a tangent past a limit point), float64
        self.negative = 0                                  # number of negative pivots of the last factor (rslab)
        if indefinite and precision == "auto":
            precision = "float64"
        own_budget = budget_gb is None
        budget_gb = default_budget_gb() if budget_gb is None else budget_gb   # 80 % of the free RAM
        self.times: dict[str, float] = {}
        self.warnings: list[str] = []
        self.factorizations = 0
        self._A = None
        try:
            import rslab
        except ImportError:
            rslab = None
        if rslab is None:
            self.plan = Plan("scipy-splu", "float64", n, len(data), budget_gb=budget_gb)
            self._factor_scipy()
            return
        import scipy.sparse as sp
        t0 = time.perf_counter()

        nth = threads if threads > 0 else (min(usable_cpus(), 8) if n >= 20_000 else 0)

        def analyze():                                     # the pattern only (shared in the worker: feab.kernel.cache)
            A = sp.csc_matrix((np.asarray(data, np.float64), indices, indptr), shape=(n, n))
            A.has_canonical_format = True
            return rs(rslab.analyze, A, path="ldlt", **({"threads": nth} if nth else {}))
        sym = memo("analysis", (indptr, indices, nth), analyze)
        self.times["analysis"] = time.perf_counter() - t0
        plan = {p: rs(sym.memory_plan, p, nrhs=max(nrhs, 1))["peak_bytes"] / GB for p in ("float64", "float32")}
        budget_gb = _budget_after_release(budget_gb, own_budget, plan["float64"] if precision in ("auto", "float64") else plan[precision])
        if precision == "auto":
            large = mixed_above_gb is not None and plan["float64"] >= mixed_above_gb
            if large and (budget_gb is None or plan["float32"] <= budget_gb):
                precision = "float32"
            elif budget_gb is None or plan["float64"] <= budget_gb:
                precision = "float64"
            elif plan["float32"] <= budget_gb:
                precision = "float32"
            else:
                raise MemoryPlanError(f"the factorization needs {plan['float32']:.2f} GB even in float32, the budget is {budget_gb:.2f} GB"
                                      + MEMORY_ADVICE)
        elif budget_gb is not None and plan[precision] > budget_gb:
            raise MemoryPlanError(f"the factorization needs {plan[precision]:.2f} GB in {precision}, the budget is {budget_gb:.2f} GB"
                                  + MEMORY_ADVICE)
        self.plan = Plan("rslab", precision, n, len(data), int(sym.factor_nnz), {k: round(v, 3) for k, v in plan.items()}, budget_gb)
        self._plan_gb = plan
        self._sym = sym
        self._numeric(data)

    def _numeric(self, data) -> None:
        """Numeric factor of `data` in the precision of the plan; a refused float32 factor is repeated in float64 when that fits."""
        dtype = np.dtype(self.plan.precision)
        t0 = time.perf_counter()
        f, failure, singular, inertia = None, "", False, (0, 0, 0)
        try:
            if dtype == np.float32:
                f = rs(self._sym.factor, np.ascontiguousarray(data, dtype=np.float64), factor_dtype="float32")
            else:
                f = rs(self._sym.factor, np.ascontiguousarray(data, dtype=np.float64))
        except RuntimeError as e:
            failure, singular = f"the factorization failed ({e})", True
        if f is not None:
            inertia = tuple(int(x) for x in f.inertia)
            self.negative = inertia[1]
            if (inertia[1] and not self.indefinite) or inertia[2] or int(f.n_perturbed):
                failure = f"the matrix is not positive definite (inertia {inertia}, perturbed pivots {int(f.n_perturbed)})"
        self.times["factor"] = self.times.get("factor", 0.0) + time.perf_counter() - t0
        self.factorizations += 1
        if failure and dtype == np.float32:
            note = "" if singular else FLOAT32_NOTE
            del f
            self._to_float64(f"the float32 factor was refused ({failure}){note}", data)
            return
        if failure:
            if singular:
                raise SolverError(f"{failure}: is the body held against every rigid motion?")
            raise SolverError(f"the stiffness matrix is not positive definite (inertia {inertia}): a free body or a mechanism?")
        self._f = f
        self._dtype = dtype

    def refactor(self, data: np.ndarray) -> None:
        """Factor new values `data` on the SAME pattern: the symbolic analysis, the memory plan and the precision are kept
        (a float32 plan can change to float64 by the retry rule); the same inertia check as the first factor."""
        data = np.asarray(data)
        if data.shape != (len(self.indices),):
            raise SolverError(f"refactor: {data.shape} values for a pattern of {len(self.indices)} entries")
        self.data = data
        self._A = None                                     # the residual operator follows the new values
        if self.plan.engine == "scipy-splu":
            self._lu = None
            self._factor_scipy()
            return
        self._f = None                                     # free the old factor before the new one is made
        self._numeric(data)

    def _add_warning(self, text: str) -> None:
        if text not in self.warnings:
            self.warnings.append(text)

    def _factor_scipy(self):
        import scipy.sparse as sp
        import scipy.sparse.linalg as sla
        t0 = time.perf_counter()
        U = sp.csr_matrix((self.data, self.indices, self.indptr), shape=(self.n, self.n))
        A = (U + U.T - sp.diags(U.diagonal())).tocsc()
        try:
            self._lu = sla.splu(A)
        except RuntimeError as e:
            raise SolverError(f"the factorization failed ({e}): is the body held against every rigid motion?") from None
        self.times["factor"] = self.times.get("factor", 0.0) + time.perf_counter() - t0
        self.factorizations += 1

    def solve(self, B: np.ndarray, tol: float = 1e-12, max_refine: int = 50) -> tuple[np.ndarray, dict]:
        """X for K X = B (B (n, nc)); refinement until the backward error is below `tol`. A backward error between `tol`
        and ACCEPT_BE after `max_refine` refinements is accepted with info["warning"]; above ACCEPT_BE it is an error.
        A float32 factor must also make the refinement converge (`_refine32`); when it does not, the factor is repeated in
        float64 (when that fits the budget, else SolverError) and the solve starts again."""
        t0 = time.perf_counter()
        B = np.ascontiguousarray(B, np.float64)
        if self.plan.engine == "scipy-splu":
            X = self._lu.solve(B)
            info = {"refinements": 0}
        elif self._dtype == np.float32:
            out = self._refine32(B, tol, max_refine)
            if out is None:                                # refactored in float64: the float64 path below
                self.times["solve"] = self.times.get("solve", 0.0) + time.perf_counter() - t0
                return self.solve(B, tol, max_refine)
            X, info = out
        else:
            X = np.asarray(rs(self._f.solve_many, B), np.float64).reshape(B.shape)
            A, nA = self._operator()
            it = 0
            while True:
                R = B - A @ X
                be = float(np.max(np.abs(R).max(axis=0) / (nA * np.abs(X).max(axis=0) + np.abs(B).max(axis=0) + 1e-300)))
                if be <= tol or it >= max_refine:
                    break
                X += np.asarray(rs(self._f.solve_many, np.ascontiguousarray(R, np.float64)), np.float64).reshape(B.shape)
                it += 1
            info = {"refinements": it, "backward_error": be}
            if not be <= ACCEPT_BE:                        # also NaN (a diverged refinement)
                raise SolverError(f"the solution is not accurate (backward error {be:.2e}): the system is nearly singular")
            if be > tol:
                info["warning"] = (f"the backward error {be:.1e} is above {tol:.0e} after {it} refinements (accepted up to "
                                   f"{ACCEPT_BE:.0e}): the system is ill-conditioned")
                self._add_warning(info["warning"])
        self.times["solve"] = self.times.get("solve", 0.0) + time.perf_counter() - t0
        return X, info

    def _refine32(self, B: np.ndarray, tol: float, max_refine: int) -> tuple[np.ndarray, dict] | None:
        """Refinement in float64 with a float32 factor. Accepted only when the backward error is <= tol AND the refinement
        has converged: the corrections shrink (rate q = |dX_k| / |dX_k-1| < 1) and the error left after the last one,
        estimated as max|dX| / max|X| (per column) times max(1, q / (1 - q)) (geometric tail), is <= FORWARD_TOL.
        A small backward error alone does not bound the error of X (thin plate: backward error 4e-10, displacement 10 %
        off; E ratio 1e6: backward error 4e-14 at once, X off 2.5e-5). On stagnation (the
        predicted number of steps exceeds `max_refine`, the corrections stop shrinking, or the limit is reached) the factor
        is repeated in float64 (`_to_float64`) and None is returned."""
        f = self._f
        X = np.asarray(rs(f.solve_many, B), np.float64).reshape(B.shape)
        A, nA = self._operator()
        it, corr, rate, why = 0, np.inf, np.inf, ""
        while True:
            R = B - A @ X
            xn = np.abs(X).max(axis=0)
            be = float(np.max(np.abs(R).max(axis=0) / (nA * xn + np.abs(B).max(axis=0) + 1e-300)))
            if be <= tol and (corr == 0.0 or (rate < 1.0 and corr * max(1.0, rate / (1.0 - rate)) <= FORWARD_TOL)):
                return X, {"refinements": it, "backward_error": be, "correction": float(corr)}
            if it >= max_refine:
                why = f"after {it} refinements the backward error is {be:.1e} and the last correction {corr:.1e}"
                break
            if it >= 2 and not corr <= FORWARD_TOL and (not rate < 1.0 or it + np.log(FORWARD_TOL / corr) / np.log(rate) > max_refine):
                why = f"the refinement stagnates (correction {corr:.1e}, shrinking by {rate:.2f} per step)"
                break
            D = np.asarray(rs(f.solve_many, np.ascontiguousarray(R, np.float64)), np.float64).reshape(B.shape)
            c = float(np.max(np.abs(D).max(axis=0) / (xn + 1e-300)))
            rate = c / corr if 0.0 < corr < np.inf else np.inf   # inf: no rate yet (first step) or after an exact solution
            corr = c
            X += D
            it += 1
        self._to_float64(f"the refinement of the float32 factor did not converge ({why})", self.data)
        return None

    def _to_float64(self, reason: str, data) -> None:
        """Repeat the factor in float64 (the plan becomes float64) when it fits the budget, else SolverError."""
        need, budget = self._plan_gb["float64"], self.plan.budget_gb
        if budget is not None and need > budget:
            raise MemoryPlanError(f"{reason} and the float64 factor does not fit the budget ({need:.2f} GB > {budget:.2f} GB)"
                                  + MEMORY_ADVICE)
        self._f = None
        self.plan.precision, self.plan.retried_float64 = "float64", True
        self._add_warning(f"{reason}; it was repeated in float64")
        self._numeric(data)

    def solve_plain(self, b: np.ndarray) -> np.ndarray:
        """One solve with the factor, no refinement and no residual (an inner step of an iteration that checks its own
        result); b (n,) or (n, k)."""
        t0 = time.perf_counter()
        B = np.ascontiguousarray(b, np.float64)
        one = B.ndim == 1
        B2 = B.reshape(-1, 1) if one else B
        if self.plan.engine == "scipy-splu":
            X = self._lu.solve(B2)
        else:
            X = np.asarray(rs(self._f.solve_many, B2), np.float64).reshape(B2.shape)
        self.times["solve"] = self.times.get("solve", 0.0) + time.perf_counter() - t0
        return X[:, 0] if one else X

    def free_numeric(self) -> None:
        """Free the numeric factor and keep the symbolic analysis (`refactor(self.data)` makes it again)."""
        self._f = None
        self._lu = None

    @property
    def released(self) -> bool:
        return getattr(self, "_f", None) is None and getattr(self, "_lu", None) is None

    def _operator(self):
        """The matrix (for residuals) and its 1-norm, made once and kept for every later solve (time stepping)."""
        if self._A is None:
            A = Upper(self.n, self.indptr, self.indices, self.data)
            self._A, self._nA = A, A.norm1()
        return self._A, self._nA

    def inertia_of(self, data: np.ndarray) -> tuple[tuple[int, int, int], int]:
        """Factor another matrix with the SAME pattern (reusing the analysis) only to read its inertia
        (positive, negative, zero pivots) and the number of perturbed pivots - the Sturm count of an eigenvalue bound.
        Raises SolverError when the engine refuses the matrix (a singular or nearly singular one)."""
        if self.plan.engine != "rslab":
            raise SolverError("an inertia count needs the rslab engine (LDL^T)")
        try:
            f = rs(self._sym.factor, np.ascontiguousarray(data, dtype=np.float64))
        except RuntimeError as e:
            raise SolverError(f"the shifted matrix was refused ({e})") from None
        out = tuple(int(x) for x in f.inertia), int(f.n_perturbed)
        del f
        return out

    def release(self) -> None:
        self._A = None
        self._f = None
        self._sym = None
        self._lu = None


class SymmetricSweep:
    """Many matrices with ONE pattern (a frequency sweep): one symbolic analysis, then a numeric factor per value set.

    For complex symmetric (A = A^T, not Hermitian) matrices such as K (1 + i eta) + i w C - w^2 M: rslab LDL^T in
    complex128 on the lower CSC = our upper CSR. The memory plan is made once, before the first factor.
    """

    def __init__(self, n, indptr, indices, *, dtype=np.complex128, budget_gb: float | None = None, threads: int = 0, nrhs: int = 1):
        import scipy.sparse as sp
        self.n, self.indptr, self.indices, self.dtype = n, indptr, indices, np.dtype(dtype)
        own_budget = budget_gb is None
        budget_gb = default_budget_gb() if budget_gb is None else budget_gb
        try:
            import rslab
        except ImportError:
            rslab = None
        self.rslab = rslab is not None
        self.plan = None
        self.warnings: list[str] = []
        self._weak = (0, 0.0)                              # solves accepted above tol: count, worst backward error
        if self.rslab:
            A = sp.csc_matrix((np.ones(len(indices), self.dtype), indices, indptr), shape=(n, n))
            A.has_canonical_format = True
            nth = threads if threads > 0 else (min(usable_cpus(), 8) if n >= 20_000 else 0)
            self._sym = rs(rslab.analyze, A, path="ldlt", **({"threads": nth} if nth else {}))
            need = rs(self._sym.memory_plan, self.dtype.name, nrhs=max(nrhs, 1))["peak_bytes"] / GB
            budget_gb = _budget_after_release(budget_gb, own_budget, need)
            if budget_gb is not None and need > budget_gb:
                raise MemoryPlanError(f"each factorization of the sweep needs {need:.2f} GB, the budget is {budget_gb:.2f} GB"
                                      + MEMORY_ADVICE)
            self.plan = Plan("rslab", self.dtype.name, n, len(indices), int(self._sym.factor_nnz), {self.dtype.name: round(need, 3)},
                             budget_gb)

    def solve(self, data: np.ndarray, B: np.ndarray, tol: float = 1e-12, max_refine: int = 20) -> np.ndarray:
        data = np.asarray(data, self.dtype)
        A = Upper(self.n, self.indptr, self.indices, data)
        B = np.asarray(B, self.dtype)
        if not self.rslab:
            import scipy.sparse as sp
            import scipy.sparse.linalg as sla
            Af = (A.U + A.U.T - sp.diags(A.d)).tocsc()
            return sla.splu(Af).solve(B)
        f = rs(self._sym.factor, data)
        X = np.asarray(rs(f.solve_many, np.ascontiguousarray(B)), self.dtype).reshape(B.shape)
        nA = float(abs(A.U).sum(axis=1).max()) * 2 + 1e-300
        for _ in range(max_refine):
            R = B - A @ X
            be = float(np.max(np.abs(R).max(axis=0) / (nA * np.abs(X).max(axis=0) + np.abs(B).max(axis=0) + 1e-300)))
            if be <= tol:
                break
            X += np.asarray(rs(f.solve_many, np.ascontiguousarray(R)), self.dtype).reshape(B.shape)
        else:
            if be > ACCEPT_BE:
                raise SolverError(f"the solution is not accurate (backward error {be:.2e})")
            cnt, worst = self._weak[0] + 1, max(self._weak[1], be)
            self._weak = (cnt, worst)
            self.warnings[:] = [w for w in self.warnings if not w.startswith("the backward error reached")] + [
                f"the backward error reached {worst:.1e} (above {tol:.0e}) after {max_refine} refinements in {cnt} "
                f"factorization(s) of the sweep (accepted up to {ACCEPT_BE:.0e}): the system is ill-conditioned"]
        return X
