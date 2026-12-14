"""Arc-length analysis (feab/analyses/arc_length.py) and the total Lagrangian tet10 kernel (feab/kernel/nonlinear.py):
the tangent = the linear stiffness at U = 0 and = the derivative of the internal forces; the exact path of a St.
Venant-Kirchhoff bar in compression through its limit point; a cantilever with large deflection against CalculiX NLGEOM."""
import numpy as np
import pytest
pytestmark = pytest.mark.slow
import scipy.sparse as sp

from feab.analyses.arc_length import ArcLengthError
from feab.app import CommandError, Session
from feab.backends import calculix
from feab.kernel.assembly import assemble
from feab.kernel.elements import iso_C
from feab.kernel.nonlinear import tangent
from tests.helpers import box_mesh

needs_ccx = pytest.mark.skipif(calculix.find_ccx() is None, reason="CalculiX (ccx) not found: set FEAB_CCX")


def test_tangent_is_the_derivative_of_the_internal_forces():
    m = box_mesh((10.0, 10.0, 30.0), (1, 1, 2))
    nd = 3 * len(m.nodes)
    fixed = np.zeros(nd, bool)
    fixed[[0, 1, 2, 4, 5, 11]] = True
    C = iso_C(210000.0, 0.3)[None]
    mat = np.zeros(len(m.tets), np.int64)
    free, ip, ix, dK, _ = assemble(m.nodes, m.tets, mat, C, fixed, np.zeros(nd))
    d0, f0, _, _ = tangent(m.nodes, m.tets, mat, C, np.zeros(nd), free, ip, ix)
    assert np.array_equal(d0, dK) and not f0.any()                     # U = 0: the linear stiffness, bit for bit
    U = np.random.default_rng(0).normal(size=nd) * 0.5                 # rotations and strains of order 0.1
    d, _, _, _ = tangent(m.nodes, m.tets, mat, C, U, free, ip, ix)
    nf = int((free >= 0).sum())
    A = sp.csr_matrix((d, ix, ip), shape=(nf, nf))
    K = (A + sp.triu(A, 1).T).toarray()
    fr = np.nonzero(free >= 0)[0]
    h = 1e-6
    D = np.empty((nf, nf))
    for k, dof in enumerate(fr):
        up, um = U.copy(), U.copy()
        up[dof] += h
        um[dof] -= h
        D[:, k] = (tangent(m.nodes, m.tets, mat, C, up, free, ip, ix)[1][fr]
                   - tangent(m.nodes, m.tets, mat, C, um, free, ip, ix)[1][fr]) / (2 * h)
    assert np.abs(D - K).max() < 1e-8 * np.abs(K).max()


def bar(tmp_path, **settings):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 40]])
    s.run("add_material", name="M", E=1000.0, nu=0.0, rho=1e-9)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh((10.0, 10.0, 40.0), (1, 1, 2))
    mesh.key = s._mesh_key()
    s._mesh = mesh
    s.run("add_analysis", name="R", type="arc_length", **settings)
    s.run("add_support", analysis="R", kind="displacement", selection="F5", uz=0.0)
    s.run("add_support", analysis="R", kind="displacement", selection="F1", ux=0.0)
    s.run("add_support", analysis="R", kind="displacement", selection="F3", uy=0.0)
    s.run("add_load", analysis="R", case="P", kind="force", selection="F6", F=[0, 0, -20000.0])
    return s


def test_bar_in_compression_passes_its_limit_point(tmp_path):
    """nu = 0, uniform stretch l: the nominal stress E l (l^2 - 1) / 2 has its minimum -E / (3 sqrt 3) at l = 1 / sqrt 3
    (a material limit point of the St. Venant-Kirchhoff law); the path continues on the falling branch."""
    s = bar(tmp_path, max_displacement=30.0)
    s.run("solve", analysis="R")
    r = s.results("R")
    p = r.path
    st = 1 + p["monitor_mm"][:, 2] / 40.0
    assert np.abs(p["load_factor"] - (-1000.0 * 100.0 * st * (st ** 2 - 1) / 2 / 20000.0)).max() < 1e-10
    lim = r.info["arc_length"]["limit_points"]
    assert len(lim) == 1 and lim[0]["kind"] == "maximum"
    assert lim[0]["load_factor"] == pytest.approx(1000.0 * 100.0 / (3 * np.sqrt(3)) / 20000.0, rel=0.01)
    assert p["load_factor"][-1] < lim[0]["load_factor"] and p["negative_pivots"][-1] > 0    # past it: indefinite tangent
    assert st.min() < 1 / np.sqrt(3) and r.info["arc_length"]["stopped_by"] == "max_displacement"
    assert max(r.equilibrium.values()) < 1e-8
    # the states are one load path: a table row per case (window: the Load path tab) and the sequence animation
    rows = s.run("result_overview", analysis="R")["path"]
    keep = r.info["arc_length"]["saved_steps"]
    assert [x["case"] for x in rows] == list(r.case_names) and [x["step"] for x in rows] == keep
    assert [x["load_factor"] for x in rows] == pytest.approx(p["load_factor"][keep])
    assert [x["limit"] for x in rows if x["limit"]] == ["maximum"] and rows[-1]["negative_pivots"] > 0
    from feab.app.results_api import describe
    assert describe(r).animation == "sequence"
    # the saved results load back without pickle (the path was an object array: np.load refused it)
    from feab.analyses.arc_length import ArcLengthResults
    r.save(tmp_path / "r.npz")
    back = ArcLengthResults.load(tmp_path / "r.npz")
    assert set(back.path) == set(p) and all(np.array_equal(back.path[k], p[k]) for k in p)
    assert back.case_names == r.case_names and np.array_equal(back.U, r.U)


def test_refusals(tmp_path):
    s = bar(tmp_path)
    s.run("add_load", analysis="R", case="Q", kind="force", selection="F6", F=[0, 0, 1.0])
    with pytest.raises((CommandError, ArcLengthError), match="exactly one load case"):
        s.run("solve", analysis="R")


@needs_ccx
def test_cantilever_large_deflection_against_calculix(tmp_path):
    L, b, h = 200.0, 10.0, 4.0
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, b, h, L]])
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=7.85e-9)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh((b, h, L), (2, 1, 20))
    mesh.key = s._mesh_key()
    s._mesh = mesh
    for name, typ, st in (("R", "arc_length", {}), ("N", "nonlinear_static", {"nlgeom": 1.0, "plasticity": 0.0})):
        s.run("add_analysis", name=name, type=typ, **st)
        s.run("add_support", analysis=name, kind="fixed", selection="F5")
        s.run("add_load", analysis=name, case="Tip", kind="force", selection="F6", F=[0, -60.0, 0])
        s.run("solve", analysis=name)
    r, n = s.results("R"), s.results("N")
    assert r.path["load_factor"][-1] == 1.0 and r.info["arc_length"]["stopped_by"] == "load_factor_max"
    tip = np.nonzero(np.isclose(mesh.nodes[:, 2], L))[0]
    ua, un = r.U[tip, :, -1], n.U[tip, :, -1]
    assert np.abs(ua - un).max() < 1e-5 * np.abs(un).max()           # ccx .dat: 7 digits
    assert ua[:, 2].mean() < -0.5                                      # the tip moves back: large rotation
