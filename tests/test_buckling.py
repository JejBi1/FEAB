"""Linear buckling of solids: the geometric stiffness of tet10, Euler columns, the repeated pair (Sturm), thermal
prestress, tension without a critical load, the base_state link through the session."""
import numpy as np
import pytest

from feab.analyses import buckling, modal, static
from feab.app import CommandError, Session
from feab.discrete import build
from feab.kernel.assembly import assemble
from feab.kernel.elements import iso_C
from feab.kernel.geometric import geometric
from feab.kernel.solver import Upper
from feab.model import Analysis, LoadCase, Project, Selection, load_feature
from tests.helpers import box_mesh

E, NU, RHO, ALPHA = 210000.0, 0.3, 7.85e-9, 12e-6
B_ = 10.0                                      # square section b x b
I_ = B_ ** 4 / 12
A_ = B_ * B_
KGA = 5 / 6 * E / (2 * (1 + NU)) * A_         # shear stiffness of the rectangle (Engesser)

PIN = [{"kind": "displacement", "selection": "F5", "ux": 0, "uy": 0},      # end z = 0: held sideways, free to rotate
       {"kind": "displacement", "selection": "F6", "uz": 0}]               # z = L/2: symmetry plane of a pinned column


def project(supports, cases):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r, "rho": %r, "alpha": %r}]}' % (E, NU, RHO, ALPHA))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    p.analyses = [Analysis(name="S", type="static", supports=[load_feature(s) for s in supports],
                           cases=[LoadCase(n, [load_feature(x) for x in lds]) for n, lds in cases.items()])]
    return p


def static_of(p, mesh):
    st = p.analyses[0]
    return static.solve(build(p, mesh, st, "structural", None, {}))


def run(p, mesh, type_="buckling", base=None, **settings):
    """Static state of the project, then `type_` with the same supports and the base_state attached (base False: none)."""
    st = p.analyses[0]
    mod = {"buckling": buckling, "modal": modal}[type_]
    a = Analysis(name="B", type=type_, supports=list(st.supports), settings={k: (v if isinstance(v, str) else float(v))
                                                                             for k, v in settings.items()})
    dm = build(p, mesh, a, "structural", None, {**mod.SETTINGS, **a.settings}, type_ == "buckling")
    mod.attach(dm, {} if base is False else {"base_state": base if base is not None else static_of(p, mesh)})
    return mod.solve(dm)


def engesser(P):
    return P / (1 + P / KGA)


def test_geometric_stiffness_energy_of_a_uniform_stress():
    """u^T K_G u = int sum_k grad(u_k)^T S grad(u_k) dV; uniaxial S = s0 e_z e_z and a linear u = A x give s0 V sum_k A_kz^2."""
    m = box_mesh((3.0, 4.0, 5.0), (2, 2, 2))
    n = len(m.nodes)
    eps = 1e-4
    X = m.nodes
    U = np.column_stack([-NU * eps * X[:, 0], -NU * eps * X[:, 1], eps * X[:, 2]]).ravel()
    Ctab = iso_C(E, NU)[None]
    mat = np.zeros(len(m.tets), np.int32)
    fixed = np.zeros(3 * n, bool)
    free, indptr, indices, _, _ = assemble(X, m.tets, mat, Ctab, fixed, np.zeros(3 * n))
    dG, info = geometric(X, m.tets, mat, Ctab, U, free, indptr, indices)
    s0 = E * eps
    assert info["min_principal_MPa"] == pytest.approx(0.0, abs=1e-9 * s0)
    assert info["max_principal_MPa"] == pytest.approx(s0, rel=1e-12)
    A = np.random.default_rng(3).standard_normal((3, 3))
    v = (X @ A.T).ravel()
    KG = Upper(3 * n, indptr, indices, dG)
    assert v @ (KG @ v) == pytest.approx(s0 * 60.0 * (A[:, 2] ** 2).sum(), rel=1e-12)
    # a rigid translation carries no geometric energy
    t = np.tile([1.0, -2.0, 0.5], n)
    assert abs(t @ (KG @ t)) < 1e-12 * s0 * 60


def test_pinned_column_against_euler_and_the_repeated_pair():
    """Half of a pinned-pinned column L = 400 (symmetry plane at mid-length), 10 x 10, slenderness 139."""
    L = 400.0
    m = box_mesh((B_, B_, L / 2), (2, 2, 20))
    p = project(PIN, {"P": [{"kind": "pressure", "selection": "F5", "value": 1.0}]})
    r = run(p, m, modes=4)
    Pcr = engesser(np.pi ** 2 * E * I_ / L ** 2)
    assert "Lanczos" in r.info["method"] and r.info["sturm"]["complete"]
    lam = r.load_factors
    assert lam[0] * A_ == pytest.approx(Pcr, rel=0.02)                 # measured -0.8 %
    assert lam[1] == pytest.approx(lam[0], rel=1e-3)                   # the bending pair x / y, both found
    assert r.info["sturm"]["negative_pivots"] >= 4
    # the symmetry plane keeps only the odd half-waves: the next pair is n = 3 (9 P_E, shear-corrected)
    assert lam[2] * A_ == pytest.approx(engesser(9 * np.pi ** 2 * E * I_ / L ** 2), rel=0.02)
    assert np.allclose(np.linalg.norm(r.shapes, axis=1).max(axis=0), 1.0)
    s = r.summary()
    assert s["modes"][0]["load_factor"] == pytest.approx(lam[0]) and s["base_case"] == "P"


def test_fixed_free_column_against_euler():
    L = 200.0
    m = box_mesh((B_, B_, L), (2, 2, 20))
    p = project([{"kind": "fixed", "selection": "F5"}], {"P": [{"kind": "pressure", "selection": "F6", "value": 1.0}]})
    r = run(p, m, modes=2)
    Pcr = engesser(np.pi ** 2 * E * I_ / (2 * L) ** 2)
    assert r.load_factors[0] * A_ == pytest.approx(Pcr, rel=0.02)     # measured +0.4 %
    assert r.load_factors[1] == pytest.approx(r.load_factors[0], rel=1e-3)


def test_sparse_path_equals_the_dense_solution(monkeypatch):
    m = box_mesh((B_, B_, 100.0), (1, 1, 10))
    p = project(PIN, {"P": [{"kind": "pressure", "selection": "F5", "value": 2.0}]})
    base = static_of(p, m)
    monkeypatch.setattr(buckling, "DENSE_LIMIT", 10)
    sp = run(p, m, base=base, modes=3)
    monkeypatch.setattr(buckling, "DENSE_LIMIT", 10 ** 6)
    d = run(p, m, base=base, modes=3)
    assert "Lanczos" in sp.info["method"] and d.info["method"].startswith("dense")
    assert np.allclose(sp.load_factors, d.load_factors, rtol=1e-8)


def test_thermal_prestress_of_a_fixed_fixed_column():
    """Heated column clamped at both ends: N = E alpha dT A away from the ends; critical at 4 pi^2 E I / L^2."""
    L = 400.0
    m = box_mesh((B_, B_, L), (2, 2, 40))
    p = project([{"kind": "fixed", "selection": "F5"}, {"kind": "fixed", "selection": "F6"}],
                {"Heat": [{"kind": "uniform_temperature", "T": 120.0}]})
    base = static_of(p, m)
    assert base.dT is not None and base.info["alpha"] == [ALPHA]
    r = run(p, m, base=base, modes=2)
    assert r.info["base_state"]["thermal_strain"]
    N = E * ALPHA * 100.0 * A_
    assert r.load_factors[0] * N == pytest.approx(engesser(4 * np.pi ** 2 * E * I_ / L ** 2), rel=0.03)


def test_free_thermal_expansion_and_tension_have_no_critical_load():
    m = box_mesh((B_, B_, 100.0), (1, 1, 5))
    sym = [{"kind": "displacement", "selection": "F1", "ux": 0}, {"kind": "displacement", "selection": "F3", "uy": 0},
           {"kind": "displacement", "selection": "F5", "uz": 0}]
    free = project(sym, {"Heat": [{"kind": "uniform_temperature", "T": 120.0}]})
    with pytest.raises(buckling.BucklingError, match="no compression"):
        run(free, m)                                        # stress-free: C eps - C alpha dT = 0 to round-off
    tension = project(sym, {"T": [{"kind": "pressure", "selection": "F6", "value": -5.0}]})       # uniform tension
    with pytest.raises(buckling.BucklingError, match="no compression"):
        run(tension, m)


def test_base_case_is_chosen_by_name():
    m = box_mesh((B_, B_, 100.0), (1, 1, 10))
    p = project(PIN, {"P1": [{"kind": "pressure", "selection": "F5", "value": 1.0}],
                      "P2": [{"kind": "pressure", "selection": "F5", "value": 2.0}]})
    base = static_of(p, m)
    with pytest.raises(buckling.BucklingError, match="choose one with the setting base_case"):
        run(p, m, base=base)
    with pytest.raises(buckling.BucklingError, match="no load case 'P3'"):
        run(p, m, base=base, base_case="P3")
    r1, r2 = run(p, m, base=base, base_case="P1"), run(p, m, base=base, base_case="P2")
    assert r1.load_factors[0] == pytest.approx(2 * r2.load_factors[0], rel=1e-9)     # linear in the reference load
    with pytest.raises(buckling.BucklingError, match="needs a link base_state"):
        run(p, m, base=False)


def session(tmp_path, L=(B_, B_, 200.0), n=(2, 2, 20)) -> Session:
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, *L]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=RHO, alpha=ALPHA)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh(L, n)
    mesh.key = s._mesh_key()
    s._mesh = mesh
    s.run("add_analysis", name="Static", type="static")
    for sup in PIN:
        s.run("add_support", analysis="Static", **sup)
    s.run("add_load", analysis="Static", case="P", kind="pressure", selection="F5", value=1.0)
    return s


def test_session_links_static_to_buckling_and_prestressed_modal(tmp_path):
    s = session(tmp_path)
    s.run("add_analysis", name="Buckling", type="buckling", modes=2)
    with pytest.raises(CommandError, match="needs a link base_state"):
        s.run("solve", analysis="Buckling")
    s.run("link_analysis", analysis="Buckling", role="base_state", source="Static")
    bk = s.run("solve", analysis="Buckling")                 # supports inherited from the static analysis
    Pcr = engesser(np.pi ** 2 * E * I_ / 400.0 ** 2)
    lam = bk["modes"][0]["load_factor"]
    assert lam * A_ == pytest.approx(Pcr, rel=0.02)
    assert bk["base_case"] == "P"
    # the modal analysis without a link is the plain one; with it the stress-stiffened one (half the critical load)
    s.run("add_analysis", name="Plain", type="modal", modes=2)
    for sup in PIN:
        s.run("add_support", analysis="Plain", **sup)
    s.run("add_analysis", name="Half", type="static")
    for sup in PIN:
        s.run("add_support", analysis="Half", **sup)
    s.run("add_load", analysis="Half", case="C", kind="pressure", selection="F5", value=0.5 * lam)
    s.run("add_analysis", name="Pre", type="modal", modes=2, base_case="C")
    s.run("link_analysis", analysis="Pre", role="base_state", source="Half")
    f0 = s.run("solve", analysis="Plain")["modes"][0]["frequency_Hz"]
    f = s.run("solve", analysis="Pre")
    assert "prestress" in f["info"] and "prestress" not in s.results("Plain").info
    assert (f["modes"][0]["frequency_Hz"] / f0) ** 2 == pytest.approx(0.5, rel=2e-3)     # f^2 = f0^2 (1 - N / N_cr)
    # a change of the static load makes the linked analyses out of date
    s.run("add_load", analysis="Half", case="C", kind="pressure", selection="F5", value=0.01)
    assert s.state("Pre") == "needs_update" and s.state("Buckling") == "up_to_date"
    with pytest.raises(CommandError, match="a text is required"):
        s.run("set_settings", analysis="Pre", base_case=3)
    with pytest.raises(CommandError, match="no input"):
        s.run("link_analysis", analysis="Plain", role="basis", source="Static")
