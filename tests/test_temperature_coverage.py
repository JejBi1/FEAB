"""Temperature-dependent materials beyond statics and heat (`feab.analyses._temperature`): modal and buckling from a heated
base state, the response analyses over a heated modal basis, the setting material_temperature (modal, shells, 2D modal),
2D statics with twod_temperature, transient / explicit dynamics at T_ref, margins, welds and fatigue with Re(T), Rm(T),
the ZZ estimate with the C of the solution, explicit transient heat with k(T), cp(T), kinematic hardening per temperature
in the CalculiX deck, the warnings (result and check_setup) and an empty table = the former model."""
import json
import subprocess
import sys

import numpy as np
import pytest

from feab.analyses import buckling, explicit_dynamics, modal, static, transient_heat
from feab.app import Session
from feab.backends import calculix
from feab.discrete import build
from feab.kernel import temperature as kt
from feab.model import Analysis, LoadCase, Project, Selection, load_feature
from tests.helpers import box_mesh

needs_ccx = pytest.mark.skipif(calculix.find_ccx() is None, reason="CalculiX (ccx) not found: set FEAB_CCX")
STEEL = {"name": "S", "E": 210000.0, "nu": 0.3, "rho": 7.85e-9, "alpha": 1.2e-5, "k": 50.0, "cp": 460.0, "Re": 300.0, "Rm": 500.0}
TAB = [{"T": 20, "E": 210000.0, "Re": 300.0, "Rm": 500.0}, {"T": 620, "E": 150000.0, "Re": 100.0, "Rm": 200.0}]
E320 = 180000.0                                                      # E(320) of TAB
SYM = [{"kind": "displacement", "selection": "F1", "ux": 0}, {"kind": "displacement", "selection": "F3", "uy": 0},
       {"kind": "displacement", "selection": "F5", "uz": 0}]


def project(mat: dict, supports, cases=None, kind="static", settings=None) -> Project:
    p = Project.from_json(json.dumps({"materials": [mat]}))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)] + [Selection(name="All", faces=[1, 2, 3, 4, 5, 6])]
    a = Analysis(name="A", type=kind, supports=[load_feature(s) for s in supports],
                 cases=[LoadCase(name=n, loads=[load_feature(x) for x in ls]) for n, ls in (cases or {}).items()])
    a.settings = dict(settings or {})
    p.analyses = [a]
    return p


def heated(T: float, T_ref: float = 20.0) -> list[dict]:
    return [{"kind": "uniform_temperature", "T": T, "T_ref": T_ref}]


def solve(mod, p, mesh, inputs=None, physics="structural"):
    a = p.analyses[0]
    dm = build(p, mesh, a, physics, inputs, {**mod.SETTINGS, **a.settings}, getattr(mod, "REQUIRES_SUPPORT", True))
    if hasattr(mod, "attach"):
        mod.attach(dm, inputs or {})
    return mod.solve(dm), dm


# ------------------------------------------------------------------------------------------------ eigen analyses
def test_modal_of_a_heated_base_state_scales_with_sqrt_E():
    """Bar on three symmetry planes (free expansion, no thermal stress): the modes at 320 degC are those of a constant
    E(320); the same with the setting material_temperature; without a state the constants and a warning."""
    m = box_mesh((10, 10, 100), (1, 1, 6))
    mat = {**STEEL, "temperature_table": TAB}
    base, _ = solve(static, project(mat, SYM, {"Hot": heated(320.0)}), m)
    hot, dm = solve(modal, project(mat, SYM, kind="modal", settings={"modes": 4}), m, {"base_state": base})
    ref, _ = solve(modal, project({**STEEL, "E": E320}, SYM, kind="modal", settings={"modes": 4}), m)
    cold, dmc = solve(modal, project(mat, SYM, kind="modal", settings={"modes": 4}), m)
    assert np.allclose(hot.frequencies, ref.frequencies, rtol=1e-6)
    assert np.allclose(hot.frequencies / cold.frequencies, np.sqrt(E320 / 210000.0), rtol=1e-6)
    assert hot.T is not None and np.allclose(hot.T, 320.0) and "warnings" not in hot.info
    assert hot.info["temperature_dependent"]["element_T_range"] == pytest.approx([320.0, 320.0])
    assert any("have a temperature table" in w and "constant values" in w for w in cold.info["warnings"]) and cold.T is None
    st, _ = solve(modal, project(mat, SYM, kind="modal", settings={"modes": 4, "material_temperature": "320"}), m)
    assert np.allclose(st.frequencies, ref.frequencies, rtol=1e-9) and st.info["temperature_dependent"]["T_uniform"] == 320.0
    with pytest.raises(Exception, match="material_temperature"):
        solve(modal, project(mat, SYM, kind="modal", settings={"material_temperature": "hot"}), m)


def test_buckling_column_with_E_of_T():
    """Column fixed at the foot, an axial force and the heating in one case: the load factor of the heated base state is
    that of a constant E(320) (K, K_G and the thermal stress at the held foot all with E(T), alpha(T))."""
    m = box_mesh((10, 10, 100), (1, 1, 8))
    sup = [{"kind": "fixed", "selection": "F5"}]
    case = {"P": [{"kind": "force", "selection": "F6", "F": [0, 0, -1000.0]}, *heated(320.0)]}
    lam = {}
    for key, mat in (("hot", {**STEEL, "temperature_table": TAB}), ("ref", {**STEEL, "E": E320}), ("cold", STEEL)):
        base, _ = solve(static, project(mat, sup, case), m)
        r, _ = solve(buckling, project(mat, sup, kind="buckling", settings={"modes": 2}), m, {"base_state": base})
        lam[key] = r.load_factors
    assert np.allclose(lam["hot"], lam["ref"], rtol=1e-6)
    assert lam["hot"][0] < 0.87 * lam["cold"][0]                     # the constants would be 15 % too high


def test_response_over_a_heated_basis_uses_its_stiffness(tmp_path):
    """Harmonic over the modal basis of a heated base state = harmonic over a basis of the constant E(320)."""
    out = {}
    for key, mat in (("hot", {**STEEL, "temperature_table": TAB}), ("ref", {**STEEL, "E": E320})):
        s = Session(workdir=tmp_path / key, in_process=True)
        s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 100]])
        s.run("add_material", **{**mat, "name": "Steel"})
        for i in range(1, 7):
            s.run("add_selection", name=f"F{i}", faces=[i])
        mesh = box_mesh((10, 10, 100), (1, 1, 6))
        mesh.key = s._mesh_key()
        s._mesh = mesh
        s.run("add_analysis", name="St")
        s.run("add_support", analysis="St", kind="fixed", selection="F5")
        s.run("add_load", analysis="St", case="Hot", kind="uniform_temperature", T=320.0)
        s.run("add_analysis", name="Modal", type="modal", modes=6)
        s.run("add_support", analysis="Modal", kind="fixed", selection="F5")
        s.run("link_analysis", analysis="Modal", role="base_state", source="St")
        s.run("add_analysis", name="H", type="harmonic", f_min=50.0, f_max=2000.0, points=10)
        s.run("link_analysis", analysis="H", role="basis", source="Modal")
        s.run("add_load", analysis="H", case="Sine", kind="sine_base", direction=[0, 1, 0], g=1.0)
        if key == "hot":
            assert not any(r["code"] == "temperature_table" for r in s.run("check_setup", analysis="H"))
        s.run("solve", analysis="H")
        out[key] = s.results("H")
        s.close()
    a, b = out["hot"], out["ref"]
    # both base states are heated with a fixed foot: the same prestress and stiffness when E(T) is evaluated
    assert np.allclose(a.fields["von_mises_MPa"], b.fields["von_mises_MPa"], rtol=1e-5, atol=1e-9)


# ------------------------------------------------------------------------------------------------ dynamics at T_ref
def test_explicit_dynamics_takes_the_values_at_T_ref_and_says_so():
    mat = {**STEEL, "temperature_table": [{"T": 20, "E": 200000.0}, {"T": 620, "E": 150000.0}]}
    p = project(mat, SYM, {"Hot": heated(320.0)}, kind="explicit_dynamics", settings={"end_time": 1e-6, "dt": 1e-7})
    a = p.analyses[0]
    dm = build(p, box_mesh((10, 10, 100), (1, 1, 4)), a, "structural", None, {**explicit_dynamics.SETTINGS, **a.settings})
    E, _ = __import__("feab.backends", fromlist=["x"]).elastic_constants(dm.Ctab[0])
    assert E == pytest.approx(200000.0) and dm.info["temperature_dependent"]["T_uniform"] == 20.0
    assert any("values at T_ref = 20 degC" in w for w in dm.info["warnings"])


# ------------------------------------------------------------------------------------------------ shells and 2D
GEOMETRY = """
import sys, gmsh
gmsh.initialize(["-noenv"], readConfigFiles=False)
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
exec(sys.argv[2])
occ.synchronize()
gmsh.write(sys.argv[1])
gmsh.finalize()
"""


def planar(tmp_path, code, size, mat) -> Session:
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / "g.step"
    subprocess.run([sys.executable, "-c", GEOMETRY, str(path), code], check=True, capture_output=True)
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("set_geometry", kind="step", path=str(path))
    s.run("set_mesh", size=size)
    s.run("add_material", **{**mat, "name": "Steel"})
    return s


@pytest.mark.slow
@pytest.mark.parametrize("solver", ["feab", pytest.param("calculix", marks=needs_ccx)])
def test_heated_shell_plate(tmp_path, solver):
    """Cantilever strip (shell) at material_temperature 320: the tip deflection of E(320), Re(T) in the safety rows."""
    from feab.app.results_api import safety_rows
    tips = {}
    for key, mat, T in (("hot", {**STEEL, "temperature_table": TAB}, "320"), ("ref", {**STEEL, "E": E320}, "")):
        s = planar(tmp_path / key, "occ.addRectangle(0, 0, 0, 100, 10)", 5.0, mat)
        s.run("set_shell_thickness", part=s.run("mesh")["parts"][0], thickness=2.0)
        s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": [1, 0, 0], "tol": 1e-6})
        s.run("add_selection", name="Tip", plane={"point": [100, 0, 0], "normal": [1, 0, 0], "tol": 1e-6})
        s.run("add_analysis", name="A", type="shell_static", solver=solver, material_temperature=T)
        s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
        s.run("add_load", analysis="A", case="Bend", kind="shell_force", selection="Tip", F=[0, 0, 1.0])
        if key == "hot":
            assert not any(r["code"] == "temperature_table" for r in s.run("check_setup", analysis="A"))
        s.run("solve", analysis="A")
        r = s.results("A")
        tips[key] = np.abs(r.U[:, 2, 0]).max()
        if key == "hot":
            assert r.info["temperature_dependent"]["T_uniform"] == 320.0 and "warnings" not in r.info
            row = safety_rows(r, s._mesh_for(), s.project)[0]
            assert row["Re"] == pytest.approx(200.0) and row["T_degC"] == pytest.approx(320.0)
        s.close()
    assert tips["hot"] == pytest.approx(tips["ref"], rel=1e-6)


@pytest.mark.slow
@pytest.mark.parametrize("solver", ["feab", pytest.param("calculix", marks=needs_ccx)])
def test_2d_section_held_strip_with_E_and_alpha_of_T(tmp_path, solver):
    """Plane-stress strip held in x and y at both ends: sigma = -E(T) alpha(T) dT / (1 - nu) of the heated case, a case
    without dT at T_ref (a pull with E(T_ref)); twod_modal with material_temperature = the frequencies of E(T)."""
    tab = [{"T": 20, "E": 210000.0, "alpha": 1.2e-5}, {"T": 620, "E": 150000.0, "alpha": 1.5e-5}]
    s = planar(tmp_path, "occ.addRectangle(0, 0, 0, 40, 10)", 2.0, {**STEEL, "temperature_table": tab})
    for nm, ax, v in (("Left", 0, 0.0), ("Right", 0, 40.0), ("Bottom", 1, 0.0), ("Top", 1, 10.0)):
        n, pt = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
        n[ax], pt[ax] = 1.0, v
        s.run("add_selection", name=nm, plane={"point": pt, "normal": n, "tol": 1e-6})
    s.run("add_analysis", name="A", type="twod_static", kind="plane_stress", thickness=1.0, solver=solver, T_ref=20.0)
    for nm in ("Left", "Right", "Bottom", "Top"):
        s.run("add_support", analysis="A", kind="twod_support", selection=nm, type="fixed")
    s.run("add_load", analysis="A", case="Hot", kind="twod_temperature", dT=300.0)
    s.run("add_load", analysis="A", case="Warm", kind="twod_temperature", dT=100.0)
    s.run("solve", analysis="A")
    r = s.results("A")
    for k, (E_, a_, d) in enumerate(((180000.0, 1.35e-5, 300.0), (200000.0, 1.25e-5, 100.0))):
        assert np.abs(r.S[:, 0, k] / (-E_ * a_ * d / 0.7) - 1).max() < 1e-4, k
    assert r.info["temperature_dependent"]["T_ref"] == 20.0 and r.equilibrium["Hot"] < 1e-6
    s.run("add_analysis", name="F", type="twod_modal", kind="plane_stress", thickness=1.0, modes=2, solver=solver)
    s.run("solve", analysis="F")
    f0 = s.results("F").frequencies
    assert any("have a temperature table" in w for w in s.results("F").info["warnings"])
    s.run("set_settings", analysis="F", material_temperature="320")
    s.run("solve", analysis="F")
    f1 = s.results("F").frequencies
    assert f0[f0 > 0].size and np.allclose(f1[f0 > 0] / f0[f0 > 0], np.sqrt(180000.0 / 210000.0), rtol=1e-6)
    s.close()


# ------------------------------------------------------------------------------------------------ assessments
def held_bar_session(tmp_path, tab):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 100]])
    s.run("add_material", **{**STEEL, "temperature_table": tab})
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh((10, 10, 100), (2, 2, 6))
    mesh.key = s._mesh_key()
    s._mesh = mesh
    s.run("add_analysis", name="A")
    for sel, comp in (("F1", "ux"), ("F3", "uy"), ("F5", "uz"), ("F6", "uz")):
        s.run("add_support", analysis="A", kind="displacement", selection=sel, **{comp: 0.0})
    s.run("add_load", analysis="A", case="Hot", kind="uniform_temperature", T=120.0)
    s.run("solve", analysis="A")
    return s


def test_margins_with_Re_of_T_and_the_zz_estimate(tmp_path):
    s = held_bar_session(tmp_path, [{"T": 20, "Re": 300.0, "Rm": 500.0, "E": 210000.0}, {"T": 420, "Re": 100.0, "Rm": 200.0,
                                                                                         "E": 170000.0}])
    out = s.run("margins", analysis="A", FOSY=1.0, FOSU=1.0)
    row = out["cases"]["Hot"][0]
    vm = 200000 * 1.2e-5 * 100                                          # E(120) alpha dT
    assert row["Re"] == pytest.approx(250.0) and row["T_degC"] == pytest.approx(120.0)
    assert row["MoS_yield"] == pytest.approx(250.0 / vm - 1, rel=1e-6)
    assert row["MoS_ultimate"] == pytest.approx(425.0 / vm - 1, rel=1e-6)
    zz = s.run("error_estimate", analysis="A")                         # a uniform stress: no error with the C of the solution
    assert zz["cases"]["Hot"]["eta"] < 1e-6
    s.close()


def test_weld_strengths_at_the_weld_temperature():
    from feab.post.weld_assessment import strengths
    p = Project.from_json(json.dumps({"materials": [{**STEEL, "temperature_table": TAB}]}))

    class W:                                                       # the fields `strengths` reads of a weld feature
        parts, fu, fy, filler = ["A", "B"], None, None, None
    fu, fy, warn = strengths(p, W, "W", np.array([20.0, 320.0, 170.0]))
    assert (fu, fy) == pytest.approx((350.0, 200.0)) and "Re(T)" in warn[0]
    assert strengths(p, W, "W")[:2] == pytest.approx((500.0, 300.0))


def test_fatigue_estimate_from_Rm_of_T():
    from feab.analyses import _sn, fatigue
    from feab.discrete import DiscreteModel
    m = box_mesh((10, 10, 10), (1, 1, 1))
    n = len(m.nodes)
    data = {"S": {**STEEL, "temperature_table": TAB}}
    dm = DiscreteModel(m.nodes, m.tets, np.zeros(len(m.tets), np.int32), np.zeros((1, 6, 6)), np.zeros(len(m.tets)),
                       np.zeros(3 * n, bool), np.zeros(3 * n), np.zeros((3 * n, 1)), ["c"], {},
                       {"materials": ["S"], "material_data": data}, 3, {"src_T": np.full(n, 320.0)})
    node, mat, sn, curves = fatigue._pairs(dm, 1.0)
    warn = fatigue._at_temperature(dm, node, mat, sn, curves, 1.0, True)
    est = _sn.sn_of({**STEEL, "Rm": 350.0})                         # the estimate of Rm(320) = 350
    assert np.allclose(sn["Rm"], 350.0) and np.allclose(sn["SD"], est.SD) and np.allclose(sn["k"], est.k)
    assert any("Rm(T)" in w for w in warn)
    dm.arrays.pop("src_T")
    node, mat, sn, curves = fatigue._pairs(dm, 1.0)
    assert any("no node temperatures" in w for w in fatigue._at_temperature(dm, node, mat, sn, curves, 1.0, True))
    assert np.allclose(sn["Rm"], 500.0)


# ------------------------------------------------------------------------------------------------ explicit heat
def test_explicit_transient_heat_with_k_and_cp_of_T_agrees_with_implicit():
    """Bar held at 20 degC at one end, a heat input at the other: forward Euler (stable step of the largest k, smallest cp)
    and Crank-Nicolson with the same small step give the same temperatures."""
    tab = [{"T": 20.0, "k": 50.0, "cp": 400.0}, {"T": 220.0, "k": 25.0, "cp": 700.0}]
    mat = {**STEEL, "k": 50.0, "cp": 400.0, "temperature_table": tab}
    m = box_mesh((50, 5, 5), (10, 1, 1))
    T = {}
    for theta in (0.0, 0.5):
        p = project(mat, [{"kind": "temperature", "selection": "F1", "value": 20.0}],
                    {"C": [{"kind": "heat_flux", "selection": "F2", "q": 2e5}]}, kind="transient_heat",
                    settings={"end_time": 200.0, "dt": 2.0, "frames": 4.0, "theta": theta})
        r, _ = solve(transient_heat, p, m, physics="thermal")
        T[theta] = r.T[:, -1, 0]
        if theta == 0.0:
            assert "temperature_dependent" in r.info and r.info["substeps"] >= 1
    assert T[0.5].max() > 100.0                                         # well into the table
    assert np.abs(T[0.0] - T[0.5]).max() < 0.01 * (T[0.5].max() - 20.0)


# ------------------------------------------------------------------------------------------------ CalculiX hardening
def test_kinematic_hardening_per_temperature_in_the_deck(tmp_path):
    from feab.backends.calculix import nonlinear as ccxnl
    mat = {**STEEL, "plastic_Et": 2000.0, "plastic_hardening": "combined", "plastic_kinematic_share": 0.5,
           "temperature_table": [{"T": 20, "Re": 300.0}, {"T": 420, "Re": 150.0}]}
    p = project(mat, [{"kind": "fixed", "selection": "F5"}], {"Hot": heated(320.0)}, kind="nonlinear_static",
                settings={"nlgeom": 1.0})
    a = p.analyses[0]
    from feab.analyses import nonlinear_static as nl
    dm = build(p, box_mesh((10, 10, 40), (1, 1, 2)), a, "structural", None, {**nl.SETTINGS, **a.settings})
    from feab.model.project import material_data
    tab = ccxnl.plastic_table(material_data(p.materials[0]), 210000.0)
    rule = ccxnl.hardening_cards(material_data(p.materials[0]), tab)
    path = tmp_path / "nl.inp"
    ccxnl.write_nonlinear_deck(dm, path, [(0, 1.0)], [tab], rules=[rule], nlgeom=True)
    txt = path.read_text()
    assert "*PLASTIC, HARDENING=COMBINED\n" in txt and "*CYCLIC HARDENING\n" in txt
    block = txt.split("*PLASTIC, HARDENING=COMBINED\n")[1].split("*")[0].splitlines()
    assert len(block) == 4 and block[0].endswith("2.000000000000e+01") and block[2].startswith("1.500000000000e+02")


# ------------------------------------------------------------------------------------------------ warnings, empty table
def test_warnings_and_the_empty_table(tmp_path):
    m = box_mesh((10, 10, 100), (1, 1, 4))
    mat = {**STEEL, "temperature_table": TAB}
    r, _ = solve(static, project(mat, SYM, {"Pull": [{"kind": "force", "selection": "F6", "F": [0, 0, 100.0]}]}), m)
    assert any("have a temperature table" in w and "no temperature load" in w for w in r.info["warnings"])
    for kind, settings in (("static", {}), ("modal", {"modes": 2})):
        plain, _ = solve(static if kind == "static" else modal, project(STEEL, SYM, {"Hot": heated(320.0)} if kind == "static"
                                                                     else None, kind=kind, settings=settings), m)
        empty, dme = solve(static if kind == "static" else modal, project({**STEEL, "temperature_table": []}, SYM,
                                                                     {"Hot": heated(320.0)} if kind == "static" else None,
                                                                     kind=kind, settings=settings), m)
        assert "temperature_tables" not in dme.info and "warnings" not in empty.info
        if kind == "static":
            assert np.array_equal(plain.U, empty.U) and np.array_equal(plain.S, empty.S)
        else:
            assert np.array_equal(plain.frequencies, empty.frequencies) and empty.T is None
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 100]])
    s.run("add_material", **{**STEEL, "name": "Steel", "temperature_table": TAB})
    s.run("add_selection", name="F5", faces=[5])
    s.run("add_analysis", name="M", type="modal")
    s.run("add_support", analysis="M", kind="fixed", selection="F5")
    rows = [r for r in s.run("check_setup", analysis="M") if r["code"] == "temperature_table"]
    assert rows and rows[0]["level"] == "warning" and "material_temperature" in rows[0]["message"]
    s.run("set_settings", analysis="M", material_temperature="200")
    assert not [r for r in s.run("check_setup", analysis="M") if r["code"] == "temperature_table"]
    s.run("add_analysis", name="T", type="topology")
    assert [r for r in s.run("check_setup", analysis="T") if r["code"] == "temperature_table"]
    s.close()
    assert kt.table_warning(["a", "b"], [[1], []], "x", "y", 20.0) == \
        "material(s) 'a' have a temperature table; x uses their values at T_ref = 20 degC (y)"


@needs_ccx
@pytest.mark.slow
@pytest.mark.parametrize("rule, kin", [("kinematic", 1.0), ("combined", 0.5)])
def test_kinematic_and_combined_hardening_at_a_temperature_in_calculix(rule, kin):
    """The bar of tests/test_nonlinear_kinematic.py held at 220 degC (T = T_ref: no thermal strain) with Re(220) = 0.75 Re:
    tension, unload, compression follow the closed form of the hardening tables scaled to Re(T) (Re and H x 0.75)."""
    from feab.analyses import nonlinear_static as nls
    from tests.test_nonlinear_kinematic import ET, FACTORS, H, PEAK_S, RE_S, SEQ, E as E_, uniaxial
    from tests.test_nonlinear_static import BAR_SUPPORTS, model
    mat = {"Re": RE_S, "plastic_Et": ET, "plastic_hardening": rule, "plastic_kinematic_share": 0.5, "alpha": 1e-5,
           "temperature_table": [{"T": 20.0, "Re": RE_S}, {"T": 420.0, "Re": 0.5 * RE_S}]}
    _, dm = model(mat, BAR_SUPPORTS, {"Pull": [{"kind": "force", "selection": "F6", "F": [0, 0, PEAK_S * 100.0]},
                                               {"kind": "uniform_temperature", "T": 220.0, "T_ref": 220.0}]},
                  box_mesh((10, 10, 100), (1, 1, 4)), sequence=SEQ, initial_increment=0.05, max_increment=0.05)
    r = nls.solve(dm)
    top = np.isclose(dm.nodes[:, 2], 100.0)
    eps = np.array([r.U[top, 2, j].mean() / 100.0 for j in range(len(FACTORS))])
    eref = np.array([e for e, _ in uniaxial([f * PEAK_S for f in FACTORS], 0.75 * RE_S, 0.75 * kin * H, 0.75 * (1 - kin) * H)])
    assert eref[0] > 1.5 * PEAK_S / E_                                    # well into the plastic range at 0.75 Re
    assert np.abs(eps - eref).max() / np.abs(eref).max() < 1e-5
