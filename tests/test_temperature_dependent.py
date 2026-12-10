"""Temperature-dependent material properties (`Material.temperature_table`, `feab.kernel.temperature`): the interpolation, the
schema, an empty table = the former model, nonlinear conduction against the Kirchhoff solution, the enthalpy balance of a
transient with cp(T), E(T), nu(T) and the secant alpha(T) in statics (own kernel and CalculiX), Re(T) in the assessments."""
import json

import numpy as np
import pytest

_trapz = getattr(np, "trapezoid", None) or np.trapz          # numpy 2 renamed trapz

from feab.analyses import heat, static, transient_heat
from feab.app import Session
from feab.discrete import DiscretizationError, build
from feab.kernel import temperature as kt
from feab.model import Analysis, LoadCase, Material, Project, SchemaError, Selection, load, load_feature
from feab.model.project import material_data
from tests.helpers import box_mesh

STEEL = {"name": "S", "E": 210000.0, "nu": 0.3, "rho": 7.85e-9, "alpha": 1.2e-5, "k": 50.0, "cp": 460.0, "Re": 300.0, "Rm": 500.0}
TAB = [{"T": 20, "E": 210000.0, "alpha": 1.2e-5}, {"T": 320, "nu": 0.32}, {"T": 620, "E": 150000.0, "alpha": 1.5e-5}]
SYM = [{"kind": "displacement", "selection": "F1", "ux": 0}, {"kind": "displacement", "selection": "F3", "uy": 0},
       {"kind": "displacement", "selection": "F5", "uz": 0}]                  # x = 0, y = 0, z = 0: free expansion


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


# ------------------------------------------------------------------------------------------------ interpolation and schema
def test_interpolation_per_column_constant_beyond_the_ends():
    tab = [{"T": 0.0, "E": 200.0, "k": 10.0}, {"T": 100.0, "k": 20.0}, {"T": 200.0, "E": 100.0, "k": None}]
    T = np.array([-50.0, 0.0, 50.0, 100.0, 150.0, 300.0])
    assert np.allclose(kt.property_at(tab, "E", 1.0, T), [200, 200, 175, 150, 125, 100])      # points 0 and 200 only
    assert np.allclose(kt.property_at(tab, "k", 1.0, T), [10, 10, 15, 20, 20, 20])           # empty cell at 200: last point 100
    assert np.allclose(kt.property_at(tab, "nu", 0.3, T), 0.3)                               # no column: the constant
    assert kt.property_at(tab, "E", 1.0, 50.0) == pytest.approx(175.0)                       # scalar in, float out
    assert kt.property_at(tab, "E", 1.0, T.reshape(2, 3)).shape == (2, 3)
    assert kt.given(tab, "k") and not kt.given(tab, "cp") and not kt.given([], "E")


def test_enthalpy_secant_and_element_mean_are_exact():
    tab = [{"T": 0.0, "cp": 400.0}, {"T": 100.0, "cp": 600.0}]
    H = lambda t: np.where(t < 0, 400 * t, np.where(t > 100, 50000 + 600 * (t - 100), 400 * t + t * t))   # noqa: E731
    T = np.array([-20.0, 10.0, 60.0, 150.0])
    assert np.allclose(kt.enthalpy(tab, 1.0, T) - kt.enthalpy(tab, 1.0, 10.0), H(T) - H(10.0))
    assert np.allclose(kt.secant_cp(tab, 1.0, 10.0, 60.0), (H(60.0) - H(10.0)) / 50.0)
    assert kt.secant_cp(tab, 1.0, 50.0, 50.0) == pytest.approx(500.0)                      # no change: cp(T)
    m = box_mesh((1, 2, 3), (1, 1, 1))
    lin = m.nodes @ np.array([1.0, 2.0, 3.0]) + 4.0
    vol = np.abs(np.einsum("ij,ij->i", np.cross(*(m.nodes[m.tets[:, i]] - m.nodes[m.tets[:, 0]] for i in (1, 2))),
                           m.nodes[m.tets[:, 3]] - m.nodes[m.tets[:, 0]])) / 6
    centroid = m.nodes[m.tets[:, :4]].mean(axis=1) @ np.array([1.0, 2.0, 3.0]) + 4.0
    assert np.allclose(kt.element_mean(m.tets, lin), centroid) and vol.min() > 0


def test_schema_checks_the_table():
    good = {**STEEL, "temperature_table": TAB}
    m = load(Material, good)
    assert m.temperature_table[1].nu == 0.32 and m.temperature_table[1].E is None
    for rows, msg in (([{"T": 100, "E": 1.0}, {"T": 50, "E": 2.0}], "rise"), ([{"T": 0, "E": 0.0}], "positive"),
                      ([{"T": 0}], "no row"), ([{"T": 0, "nu": 0.6}], "maximum")):
        with pytest.raises(SchemaError, match=msg):
            load(Material, {**STEEL, "temperature_table": rows})
    with pytest.raises(SchemaError, match="orthotropic"):
        load(Material, {**STEEL, "model": "orthotropic", "E2": 1.0, "E3": 1.0, "G12": 1.0, "G13": 1.0, "G23": 1.0,
                        "temperature_table": [{"T": 0, "E": 1.0}]})
    with pytest.raises(SchemaError, match="constant k"):
        load(Material, {**STEEL, "k": 0.0, "temperature_table": [{"T": 0, "k": 1.0}]})


def test_empty_table_is_the_former_model_file_key_and_path():
    p = project(STEEL, SYM, {"Hot": heated(220.0)})
    data = json.loads(p.to_json())
    assert "temperature_table" not in data["materials"][0]                  # the same project file as before
    assert "temperature_table" not in material_data(p.materials[0])         # the same cache key (session._result_key)
    dm = build(p, box_mesh((10, 10, 40), (1, 1, 4)), p.analyses[0])
    assert "temperature_tables" not in dm.info and "T_ref" not in dm.arrays   # the constant path, nothing interpolated
    p2 = project({**STEEL, "temperature_table": [{"T": 20, "Re": 300.0}, {"T": 400, "Rm": 400.0}]}, SYM, {"Hot": heated(220.0)})
    saved = json.loads(p2.to_json())["materials"][0]["temperature_table"]
    assert saved == [{"T": 20.0, "Re": 300.0}, {"T": 400.0, "Rm": 400.0}]   # no empty cells in the file
    assert Project.from_json(p2.to_json()).materials[0].temperature_table == p2.materials[0].temperature_table
    # a table that repeats the constants gives the constant results (other path, same numbers)
    flat = project({**STEEL, "temperature_table": [{"T": 0, "E": 210000.0, "nu": 0.3, "alpha": 1.2e-5}]},
                   [{"kind": "fixed", "selection": "F5"}], {"Hot": heated(220.0)})
    const = project(STEEL, [{"kind": "fixed", "selection": "F5"}], {"Hot": heated(220.0)})
    m = box_mesh((10, 10, 40), (1, 1, 4))
    r1, r0 = static.solve(build(flat, m, flat.analyses[0])), static.solve(build(const, m, const.analyses[0]))
    assert np.allclose(r1.U, r0.U, rtol=1e-12, atol=1e-14) and np.allclose(r1.vm, r0.vm, rtol=1e-10, atol=1e-8)
    assert "temperature_dependent" in r1.info and "temperature_dependent" not in r0.info


# ------------------------------------------------------------------------------------------------ heat
def test_steady_conduction_with_k_of_T_against_the_kirchhoff_solution():
    """Slab 0 .. L, T(0) = 0, T(L) = 400 degC, k = k0 (1 + beta T): the Kirchhoff transform U = T + beta T^2 / 2 is linear
    in x, so T(x) = (sqrt(1 + 2 beta U(x)) - 1) / beta and the flux k0 U(L) / L is constant."""
    k0, beta, L, T2 = 50.0, 2.5e-3, 100.0, 400.0
    mat = {**STEEL, "k": k0, "temperature_table": [{"T": 0.0, "k": k0}, {"T": T2, "k": k0 * (1 + beta * T2)}]}
    p = project(mat, [{"kind": "temperature", "selection": "F5", "value": 0.0}, {"kind": "temperature", "selection": "F6", "value": T2}],
                kind="heat")
    m = box_mesh((10, 10, L), (1, 1, 10))
    r = heat.solve(build(p, m, p.analyses[0], "thermal"))
    U2 = T2 + beta * T2 ** 2 / 2
    exact = (np.sqrt(1 + 2 * beta * U2 * m.nodes[:, 2] / L) - 1) / beta
    err = float(np.abs(r.T[:, 0, 0] - exact).max() / T2)
    assert err < 0.005, err                                            # 0.16 % with 10 elements along the slab
    nl = r.info["nonlinear"]
    assert nl["method"].startswith("Picard") and 3 <= nl["iterations"]["(no load)"] <= heat.NEWTON_MAX
    assert max(r.balance.values()) < heat.BALANCE_TOL
    q = -k0 * U2 / L * 1e3                                             # mW/mm^2 -> W/m^2
    assert np.median(r.q[:, 2, 0]) == pytest.approx(q, rel=0.01)


def test_transient_with_cp_of_T_stores_the_enthalpy():
    """Uniform heating (k large: Biot ~ 1e-4) with convection: the mean temperature follows the backward-Euler enthalpy
    balance rho V (H(T_n+1) - H(T_n)) = dt (P - h A (T_n+1 - T_a)) of cp(T)."""
    from scipy.optimize import brentq
    tab = [{"T": 20.0, "cp": 400.0}, {"T": 220.0, "cp": 800.0}]
    rho, h, Ta, P, dt, n = 7.85e-9, 10.0, 20.0, 50.0, 20.0, 30
    mat = {**STEEL, "k": 1000.0, "cp": 400.0, "temperature_table": tab}
    p = project(mat, [{"kind": "convection", "selection": "All", "h": h, "ambient": Ta}], {"C": [{"kind": "heat_generation", "P": P}]},
                kind="transient_heat", settings={"end_time": dt * n, "dt": dt, "frames": float(n)})
    a = p.analyses[0]
    r = transient_heat.solve(build(p, box_mesh((20, 20, 20), (2, 2, 2)), a, "thermal", None, {**transient_heat.SETTINGS, **a.settings}))
    mass, A = rho * 1e12 * 20 ** 3 * 1e-9, 6 * 400 * 1e-6
    T = [20.0]
    for _ in range(n):
        T.append(brentq(lambda x: mass * (kt.enthalpy(tab, 1.0, x) - kt.enthalpy(tab, 1.0, T[-1])) - dt * (P - h * A * (x - Ta)),
                        T[-1] - 1, T[-1] + 500))
    mean = r.T[:, :, 0].mean(axis=0)
    assert np.allclose(mean, T, rtol=1e-4), np.abs(mean / T - 1).max()
    assert r.info["nonlinear"]["method"].startswith("Picard")
    const = project({**mat, "temperature_table": []}, [{"kind": "convection", "selection": "All", "h": h, "ambient": Ta}],
                    {"C": [{"kind": "heat_generation", "P": P}]}, kind="transient_heat", settings=a.settings)
    rc = transient_heat.solve(build(const, box_mesh((20, 20, 20), (2, 2, 2)), const.analyses[0], "thermal", None,
                                    {**transient_heat.SETTINGS, **a.settings}))
    assert rc.T[:, -1, 0].mean() > mean[-1] + 50                       # cp rises with T: slower heating than cp = 400


# ------------------------------------------------------------------------------------------------ statics
def test_heated_bar_secant_alpha_and_E_of_T():
    """Bar 10 x 10 x 100: free expansion alpha_sec(T) (T - T_ref) L; held axially sigma = -E(T) alpha_sec(T) (T - T_ref);
    a case without a temperature load is at T_ref (E(T_ref)); every temperature field has its own stiffness."""
    mat = {**STEEL, "temperature_table": TAB}
    m = box_mesh((10, 10, 100), (2, 2, 6))
    free = project(mat, SYM, {"Hot": heated(320.0), "Warm": heated(120.0)})
    r = static.solve(build(free, m, free.analyses[0]))
    assert r.U[:, 2, :].max(axis=0) == pytest.approx([1.35e-5 * 300 * 100, 1.25e-5 * 100 * 100], rel=1e-10)
    assert np.abs(r.vm).max() < 1e-6
    held = project(mat, SYM + [{"kind": "displacement", "selection": "F6", "uz": 0}],
                   {"Hot": heated(320.0), "Pull": [{"kind": "force", "selection": "F2", "F": [10.0, 0, 0]}], "Warm": heated(120.0)})
    r = static.solve(build(held, m, held.analyses[0]))
    assert r.S[:, 2, 0].mean() == pytest.approx(-180000 * 1.35e-5 * 300, rel=1e-9)
    assert r.S[:, 2, 2].mean() == pytest.approx(-200000 * 1.25e-5 * 100, rel=1e-9)
    assert r.info["temperature_dependent"]["temperature_fields"] == 3 and r.case_names == ["Hot", "Pull", "Warm"]
    pull = project(mat, SYM, {"Pull": [{"kind": "force", "selection": "F6", "F": [0, 0, 1000.0]}], "Hot": heated(320.0)})
    r = static.solve(build(pull, m, pull.analyses[0]))
    assert r.U[:, 2, 0].max() == pytest.approx(1000.0 * 100 / (210000 * 100), rel=1e-9)     # at T_ref: E(20)
    two = project(mat, SYM, {"A": heated(320.0, 20.0), "B": heated(120.0, 0.0)})
    with pytest.raises(DiscretizationError, match="one reference temperature"):
        build(two, m, two.analyses[0])


def test_gradient_bar_against_the_hand_value():
    """Axially held bar with a linear temperature in x (from a heat result) and E(T), alpha(T) linear in T: the axial stress
    of every element is -E(T_e) alpha(T_e) (T - T_ref) with the element mean T_e (checked at the element points)."""
    s = Session(in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 40, 10, 10]])
    s.run("add_material", **{**STEEL, "temperature_table": [{"T": 0, "E": 210000.0, "alpha": 1.0e-5},
                                                            {"T": 400, "E": 170000.0, "alpha": 1.4e-5}]})
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh((40, 10, 10), (4, 1, 1))
    mesh.key = s._mesh_key()
    s._mesh = mesh
    s.run("add_analysis", name="Heat", type="heat")
    s.run("add_support", analysis="Heat", kind="temperature", selection="F1", value=20)
    s.run("add_support", analysis="Heat", kind="temperature", selection="F2", value=420)
    s.run("add_analysis", name="Static")
    for sel, comp in (("F1", "ux"), ("F2", "ux"), ("F3", "uy"), ("F5", "uz")):
        s.run("add_support", analysis="Static", kind="displacement", selection=sel, **{comp: 0.0})
    s.run("add_load", analysis="Static", case="Thermal", kind="temperature_field", source="Heat", T_ref=20.0)
    s.run("solve", analysis="Static")
    res = s.results("Static")
    lo, hi = res.info["temperature_dependent"]["element_T_range"]
    assert 20.0 < lo < hi < 420.0 and res.dT[:, 0].max() == pytest.approx(400.0)
    # 1D bar held at both ends: N = E(T) A (u' - alpha(T) (T - T_ref)) is constant and int u' dx = 0, so
    # N / A = -int alpha(T) (T - 20) dx / int dx / E(T) with T(x) = 20 + 10 x
    x = np.linspace(0, 40, 4001)
    T = 20 + 10 * x
    N_A = -_trapz((1.0e-5 + 1e-8 * T) * (T - 20), x) / _trapz(1 / (210000 - 100 * T), x)
    R = res.reactions["Thermal"]
    assert abs(R["F1"][0]) / 100 == pytest.approx(abs(N_A), rel=0.01) and R["F1"][0] == pytest.approx(-R["F2"][0], rel=1e-6)
    s.close()


def test_re_of_T_in_safety_rows_and_plasticity():
    from feab.app.results_api import safety_rows
    s = Session(in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 100]])
    s.run("add_material", **{**STEEL, "temperature_table": [{"T": 20, "Re": 300.0, "Rm": 500.0}, {"T": 420, "Re": 100.0, "Rm": 200.0}]})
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
    res = s.results("A")
    rows = safety_rows(res, mesh, s.project)
    vm = 210000 * 1.2e-5 * 100                                         # held bar: |sigma| = E alpha dT
    assert rows[0]["T_degC"] == pytest.approx(120.0)
    assert rows[0]["Re"] == pytest.approx(250.0) and rows[0]["Rm"] == pytest.approx(425.0)
    assert rows[0]["safety_Re"] == pytest.approx(250.0 / vm, rel=1e-6)
    out = s.run("plasticity_assessment", analysis="A", n=1)
    row = out["cases"]["Hot"][0]
    assert row["yield_MPa"] == pytest.approx(250.0) and row["T_degC"] == pytest.approx(120.0)   # 302 MPa > Re(120) = 250
    s.close()


@pytest.mark.slow
def test_heated_bar_calculix_agrees_with_the_own_kernel(tmp_path):
    from feab.backends import calculix
    if calculix.find_ccx() is None:
        pytest.skip("CalculiX (ccx) not found: set FEAB_CCX")
    mat = {**STEEL, "temperature_table": TAB}
    p = project(mat, [{"kind": "fixed", "selection": "F5"}], {"Hot": heated(320.0), "Warm": heated(120.0)})
    dm = build(p, box_mesh((10, 10, 100), (2, 2, 6)), p.analyses[0])
    own = static.solve(dm)
    r = calculix.cross_check(dm, own, "static", tmp_path / "ccx", threads=2)
    assert r["agrees"], r["worst"]
    assert all(c["U"] < 1e-5 and c["von_mises"] < 1e-4 for c in r["cases"].values()), r["cases"]
    from feab.backends.calculix import deck
    deck.write_deck(dm, tmp_path / "d.inp")
    txt = (tmp_path / "d.inp").read_text()
    assert "*EXPANSION, ZERO=2.000000000000e+01\n1.200000000000e-05, 2.000000000000e+01\n" in txt
    assert "1.800000000000e+05, 3.200000000000e-01, 3.200000000000e+02" in txt                  # E(320), nu, T
    assert "NALL, 2.000000000000e+01" in txt and "1, 3.200000000000e+02" in txt                  # absolute temperatures
