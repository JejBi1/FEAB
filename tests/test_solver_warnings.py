"""Warnings of the linear solver (Factorization, SymmetricSweep) reach the results' info["warnings"] of every analysis
and the checks of its project_graph card."""
import numpy as np

from feab.kernel import solver
from feab.kernel.solver import add_warnings
from tests.test_response import add, session

FORCED = "forced test warning"


def _force_warnings(monkeypatch):
    """Every solve of a Factorization / SymmetricSweep reports FORCED (the numbers are unchanged)."""
    fsolve, ssolve = solver.Factorization.solve, solver.SymmetricSweep.solve
    fplain = solver.Factorization.solve_plain

    def fac_solve(self, *a, **k):
        out = fsolve(self, *a, **k)
        self._add_warning(FORCED)
        return out

    def fac_plain(self, *a, **k):                       # the Lanczos solves (no refinement of their own)
        out = fplain(self, *a, **k)
        self._add_warning(FORCED)
        return out

    def sweep_solve(self, *a, **k):
        out = ssolve(self, *a, **k)
        if FORCED not in self.warnings:
            self.warnings.append(FORCED)
        return out

    monkeypatch.setattr(solver.Factorization, "solve", fac_solve)
    monkeypatch.setattr(solver.Factorization, "solve_plain", fac_plain)
    monkeypatch.setattr(solver.SymmetricSweep, "solve", sweep_solve)


def _checks(s, name):
    cards = {c["name"]: c for c in s.run("project_graph")["analyses"]}
    return cards[name].get("checks", {}).get("warnings", [])


def test_add_warnings_prefixes_keeps_and_deduplicates():
    info = {"warnings": ["older"]}
    add_warnings(info, "stiffness factor", ["a", "a", "b"])
    add_warnings(info, "stiffness factor", ["a"])
    add_warnings(info, "nothing", None)
    assert info["warnings"] == ["older", "stiffness factor: a", "stiffness factor: b"]
    info = add_warnings({}, "x", [str(i) for i in range(8)], limit=3)
    assert info["warnings"] == ["x: 0", "x: 1", "x: 2", "x: 5 more similar warning(s)"]
    assert add_warnings({}, "x", []) == {}


def test_sweep_reports_an_accepted_backward_error_above_the_tolerance():
    """SymmetricSweep: a solve that ends above `tol` (but below ACCEPT_BE) after the refinement limit is a warning."""
    import scipy.sparse as sp
    n = 30
    A = sp.diags([np.full(n - 1, -1.0), np.full(n, 4.0)], [1, 0]).tocsr()          # upper CSR
    sw = solver.SymmetricSweep(n, A.indptr, A.indices)
    X = sw.solve(A.data, np.ones((n, 1)), tol=1e-30, max_refine=1)
    assert np.isfinite(X).all()
    assert len(sw.warnings) == 1 and sw.warnings[0].startswith("the backward error reached")
    sw.solve(A.data, np.ones((n, 1)), tol=1e-30, max_refine=1)
    assert len(sw.warnings) == 1 and "in 2 factorization(s)" in sw.warnings[0]


def _project(path):
    s = session(path, modes=6)
    s.run("add_analysis", name="Static", type="static")
    s.run("add_support", analysis="Static", kind="fixed", selection="F5")
    s.run("add_load", analysis="Static", case="P", kind="pressure", selection="F6", value=1.0)
    for m in ("modal", "direct"):
        add(s, m, "harmonic", "sine", f_min=20.0, f_max=2000.0, points=10, method=m, damping=0.0, eta=0.02)
        s.run("add_load", analysis=m, case="Sine", kind="sine_base", direction=[0, 1, 0], g=1.0)
    for name in ("Static", "Modal", "modal", "direct"):
        s.run("solve", analysis=name)
    return s


def test_solver_warnings_reach_static_modal_and_harmonic_results(tmp_path, monkeypatch):
    base = _project(tmp_path / "base")
    for name in ("Static", "Modal", "modal", "direct"):
        assert not any(FORCED in w for w in base.results(name).info.get("warnings", [])), name
    _force_warnings(monkeypatch)
    s = _project(tmp_path / "forced")
    expect = {"Static": "stiffness factor: " + FORCED, "Modal": "shift factor: " + FORCED,
              "modal": "static correction factor: " + FORCED, "direct": "sweep factor: " + FORCED}
    for name, text in expect.items():
        res = s.results(name)
        assert res.info.get("warnings", []).count(text) == 1, (name, res.info.get("warnings"))
        assert text in _checks(s, name), name
    assert np.array_equal(base.results("Static").U, s.results("Static").U)          # the numbers are unchanged
    assert np.array_equal(base.results("Modal").frequencies, s.results("Modal").frequencies)
    assert np.array_equal(base.results("direct").curves["max_u_mm"], s.results("direct").curves["max_u_mm"])
