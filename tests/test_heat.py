"""Heat analyses and the link heat -> static, on structured meshes (no Gmsh): exact 1D solutions, Fourier series, balance."""
import numpy as np
import pytest

from feab.analyses import heat, static, transient_heat
from feab.app import Session
from feab.discrete import DiscretizationError, build
from feab.model import Analysis, LoadCase, Project, Selection, load_feature
from tests.helpers import box_mesh

K, RHO, CP, ALPHA, E = 50.0, 7.85e-9, 460.0, 12e-6, 210000.0


def project(type_, supports, cases, settings=None):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "rho": %r, "k": %r, "cp": %r, "alpha": %r}]}'
                          % (E, RHO, K, CP, ALPHA))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    p.analyses = [Analysis(name="A", type=type_, supports=[load_feature(s) for s in supports],
                           cases=[LoadCase(name=n, loads=[load_feature(x) for x in ls]) for n, ls in cases.items()],
                           settings=settings or {})]
    return p


def run(mod, p, mesh, inputs=None):
    dm = build(p, mesh, p.analyses[0], mod.PHYSICS, inputs, {**mod.SETTINGS, **p.analyses[0].settings})
    return mod.solve(dm)


def test_linear_conduction_is_exact():
    L = 40.0
    m = box_mesh((10, 10, L), (2, 2, 8))
    p = project("heat", [{"kind": "temperature", "selection": "F5", "value": 20}, {"kind": "temperature", "selection": "F6", "value": 120}],
                {"C": []})
    r = run(heat, p, m)
    T = r.temperature("C")
    assert np.allclose(T, 20 + 100 * m.nodes[:, 2] / L, rtol=0, atol=1e-9)
    q = 50.0 * 100 / (L * 1e-3)                                      # W/m^2 along -z
    assert np.allclose(r.q[:, 2, 0], -q, rtol=1e-9)
    A = 10e-3 * 10e-3
    assert r.heat["C"]["F6"] == pytest.approx(q * A, rel=1e-9)
    assert r.heat["C"]["F5"] == pytest.approx(-q * A, rel=1e-9)
    assert r.balance["C"] < 1e-10


def test_heat_generation_gives_the_parabola():
    L, P = 40.0, 2.0
    m = box_mesh((10, 10, L), (2, 2, 8))
    p = project("heat", [{"kind": "temperature", "selection": "F5", "value": 0}, {"kind": "temperature", "selection": "F6", "value": 0}],
                {"Q": [{"kind": "heat_generation", "P": P}]})
    r = run(heat, p, m)
    qv = P / (10e-3 * 10e-3 * L * 1e-3)                              # W/m^3
    z = m.nodes[:, 2] * 1e-3
    assert np.allclose(r.temperature(), qv / (2 * K) * z * (L * 1e-3 - z), rtol=1e-9, atol=1e-9)
    assert r.heat["Q"]["F5"] + r.heat["Q"]["F6"] == pytest.approx(-P, rel=1e-9)


def test_convection_in_series():
    L, h = 40.0, 500.0
    m = box_mesh((10, 10, L), (2, 2, 8))
    p = project("heat", [{"kind": "temperature", "selection": "F5", "value": 100},
                         {"kind": "convection", "selection": "F6", "h": h, "ambient": 20}], {"C": []})
    r = run(heat, p, m)
    q = 80 / (L * 1e-3 / K + 1 / h)
    T = r.temperature()
    assert T[m.nodes[:, 2] == L] == pytest.approx(20 + q / h, rel=1e-9)
    assert r.heat["C"]["F6"] == pytest.approx(-q * 1e-4, rel=1e-9)
    assert r.heat["C"]["F5"] == pytest.approx(q * 1e-4, rel=1e-9)


def _slab(z, t, L, a):
    """Slab 0..L, T = 1 at z = 0 from t = 0, insulated at z = L, start 0."""
    s = np.zeros_like(z)
    for n in range(200):
        lam = (2 * n + 1) * np.pi / (2 * L)
        s += 4 / ((2 * n + 1) * np.pi) * np.sin(lam * z) * np.exp(-lam ** 2 * a * t)
    return 1 - s


@pytest.mark.parametrize("theta, dt, tol", [(1.0, 0.01, 4e-3), (0.5, 0.01, 4e-3)])
def test_transient_slab_against_the_fourier_series(theta, dt, tol):
    L = 20.0
    m = box_mesh((2, 2, L), (1, 1, 40))
    p = project("transient_heat", [{"kind": "temperature", "selection": "F5", "value": 120}], {"Jump": []},
                {"end_time": 5.0, "dt": dt, "theta": theta, "frames": 5, "initial_temperature": 20})
    r = run(transient_heat, p, m)
    a = K / (RHO * CP * 1e6)                                         # mm^2/s
    assert list(r.times) == pytest.approx([0, 1, 2, 3, 4, 5])
    for j, t in enumerate(r.times[1:], 1):
        exact = 20 + 100 * _slab(m.nodes[:, 2], t, L, a)
        assert np.abs(r.T[:, j, 0] - exact).max() < tol * 100, t
    mid = r.temperature("Jump", 2.5)
    assert np.allclose(mid, 0.5 * (r.T[:, 2, 0] + r.T[:, 3, 0]))


def test_uniform_temperature_free_and_restrained():
    L = (10.0, 10.0, 40.0)
    m = box_mesh(L, (2, 2, 4))
    sym = [{"kind": "displacement", "selection": "F1", "ux": 0}, {"kind": "displacement", "selection": "F3", "uy": 0},
           {"kind": "displacement", "selection": "F5", "uz": 0}]
    dT = 100.0
    free = project("static", sym, {"Hot": [{"kind": "uniform_temperature", "T": 20 + dT}]})
    r = run(static, free, m)
    assert np.allclose(r.U[:, :, 0], ALPHA * dT * m.nodes, atol=1e-12)
    assert np.abs(r.S).max() < 1e-6
    held = project("static", sym + [{"kind": "displacement", "selection": "F6", "uz": 0}], {"Hot": [{"kind": "uniform_temperature", "T": 20 + dT}]})
    r = run(static, held, m)
    assert np.allclose(r.S[:, 2, 0], -E * ALPHA * dT, rtol=1e-9)
    assert np.abs(r.S[:, [0, 1, 3, 4, 5], 0]).max() < 1e-6
    assert r.reactions["Hot"]["F6"][2] == pytest.approx(-E * ALPHA * dT * 100, rel=1e-9)
    assert r.equilibrium["Hot"] < 1e-10


def test_a_thermal_feature_in_a_static_analysis_is_refused():
    m = box_mesh((1, 1, 1), (1, 1, 1))
    p = project("static", [{"kind": "temperature", "selection": "F5", "value": 20}], {"x": []})
    with pytest.raises(DiscretizationError, match="thermal feature"):
        run(static, p, m)


def _session(tmp_path) -> Session:
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 40]])
    s.run("add_material", name="Steel", E=E, rho=RHO, k=K, cp=CP, alpha=ALPHA)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh((10, 10, 40), (2, 2, 8))
    mesh.key = s._mesh_key()
    s._mesh = mesh                                                   # structured mesh instead of Gmsh
    s.run("add_analysis", name="Heat", type="heat")
    s.run("add_support", analysis="Heat", kind="temperature", selection="F5", value=20)
    s.run("add_support", analysis="Heat", kind="temperature", selection="F6", value=120)
    s.run("add_analysis", name="Static")
    for sel, c in (("F1", "ux"), ("F3", "uy"), ("F5", "uz")):
        s.run("add_support", analysis="Static", kind="displacement", selection=sel, **{c: 0})
    s.run("add_load", analysis="Static", case="Thermal", kind="temperature_field", source="Heat")
    return s


def test_heat_to_static_link_through_the_session(tmp_path):
    s = _session(tmp_path)
    assert s.run("status")["analyses"]["Static"]["inputs"] == ["Heat"]
    out = s.run("solve", analysis="Static")                          # solves Heat first
    assert s.run("state", analysis="Heat") == "up_to_date"
    r = s.results("Static")
    T = s.results("Heat").temperature()
    assert np.allclose(T, 20 + 100 * s._mesh.nodes[:, 2] / 40)
    # the same temperature change given directly gives the same answer bit for bit
    p = s.project
    dm = build(p, s._mesh, p.analyses[1], "structural", {"Heat": s.results("Heat")})
    assert np.array_equal(dm.arrays["dT"][:, 0], T - 20)
    assert out["cases"]["Thermal"]["equilibrium"] < 1e-9
    assert r.U[s._mesh.nodes[:, 2] == 40, 2, 0].mean() > 0
    # both faces at 120 degC: uniform field, free expansion is exact and stress free
    s.project.analyses[0].supports[1].value = 120
    s.project.analyses[0].supports[0].value = 120
    s.run("solve", analysis="Static")
    r = s.results("Static")
    assert np.allclose(r.U[:, :, 0], ALPHA * 100 * s._mesh.nodes, atol=1e-12)
    assert np.abs(r.S).max() < 1e-6
    # a change of the heat analysis makes the static one out of date
    s.run("add_support", analysis="Heat", kind="temperature", selection="F6", value=200)
    assert s.run("state", analysis="Static") == "needs_update"


def test_transient_link_takes_the_temperature_at_a_time(tmp_path):
    s = _session(tmp_path)
    s.project.analyses[0].type = "transient_heat"
    s.run("set_settings", analysis="Heat", end_time=10.0, dt=0.5, frames=4)
    s.project.analyses[1].cases[0].loads[0].time = 5.0
    s.run("solve", analysis="Static")
    th = s.results("Heat")
    assert list(th.times) == pytest.approx([0, 2.5, 5, 7.5, 10])
    T5 = th.temperature("", 5.0)
    r = s.results("Static")
    top = s._mesh.nodes[:, 2] == 40
    assert r.U[top, 2, 0].mean() > 0
    assert np.allclose(T5, th.T[:, 2, 0])


def test_circular_links_are_refused(tmp_path):
    s = _session(tmp_path)
    s.project.analyses[0].links["x"] = "Static"
    with pytest.raises(Exception, match="circle"):
        s.run("solve", analysis="Static")


def test_missing_settings_are_reported(tmp_path):
    s = _session(tmp_path)
    s.project.analyses[0].type = "transient_heat"
    with pytest.raises(Exception, match="end_time"):
        s.run("solve", analysis="Heat")


# ------------------------------------------------------------------------------------------------ contact conductance
def _two_block_project(type_, h, settings=None):
    p = project(type_, [{"kind": "temperature", "selection": "F5", "value": 0.0},
                        {"kind": "temperature", "selection": "F12", "value": 100.0},
                        {"kind": "contact_conductance", "slave": "F11", "master": "F6", "h": h, "name": "Joint"}],
                {"C": []}, settings)
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 13)]
    return p


def test_contact_conductance_in_series_on_non_matching_meshes():
    """Two cubes 10 mm meshed apart (2 x 2 against 3 x 3 faces at z = 10), 0 and 100 degC on the far faces, conductance h
    at the interface: q = dT / (2 L / k + 1 / h), linear in each block, the jump q / h at the interface (exact: the
    temperature is linear, the projection of the flat coinciding faces exact)."""
    from tests.helpers import two_blocks
    h = 5000.0
    m = two_blocks()
    r = run(heat, _two_block_project("heat", h), m)
    q = 100.0 / (2 * 0.01 / K + 1 / h)                              # W/m^2
    T = r.temperature("C")
    lower = np.arange(len(m.nodes)) < len(box_mesh((10, 10, 10), (2, 2, 2)).nodes)
    z = m.nodes[:, 2] * 1e-3
    expect = np.where(lower, q * z / K, 100.0 - q * (0.02 - z) / K)
    assert np.allclose(T, expect, rtol=0, atol=1e-8)
    assert r.info["contact_conductance_W"]["C"]["Joint"] == pytest.approx(-q * 1e-4, rel=1e-9)   # into the slave (upper)
    assert r.heat["C"]["F12"] == pytest.approx(q * 1e-4, rel=1e-9)
    assert r.balance["C"] < 1e-10


def test_contact_conductance_in_a_transient_reaches_the_steady_state():
    from tests.helpers import two_blocks
    h = 5000.0
    m = two_blocks((1, 1, 2), (1, 1, 2))
    r = run(transient_heat, _two_block_project("transient_heat", h, {"end_time": 2000.0, "dt": 50.0,
                                                                      "initial_temperature": 0.0}), m)
    q = 100.0 / (2 * 0.01 / K + 1 / h)
    top_of_lower = (m.nodes[:, 2] == 10.0) & (np.arange(len(m.nodes)) < len(m.nodes) // 2)
    assert r.T[top_of_lower, -1, 0] == pytest.approx(q * 0.01 / K, rel=1e-3)
    assert r.info["contact_conductance_W"]["C"]["Joint"] == pytest.approx(-q * 1e-4, rel=1e-3)


def test_contact_conductance_refusals():
    with pytest.raises(Exception, match="must differ"):
        load_feature({"kind": "contact_conductance", "slave": "F1", "master": "F1", "h": 10.0})
    p = project("heat", [{"kind": "temperature", "selection": "F5", "value": 0.0},
                         {"kind": "contact_conductance", "slave": "F1", "master": "F3", "h": 10.0}], {"C": []})
    with pytest.raises(DiscretizationError, match="share mesh nodes"):
        run(heat, p, box_mesh((10, 10, 10), (1, 1, 1)))


@pytest.mark.parametrize("slave_is_large", [False, True])
def test_contact_conductance_only_where_the_faces_lie_over_each_other(slave_is_large):
    """A foot 10 x 10 on a panel 20 x 20: h x 100 mm^2, whichever side is the slave (the panel beside the foot is not coupled)."""
    from feab.kernel.heat import gap_conductance
    from tests.test_cavity_radiation import Surf, rect
    s = Surf()
    s.add(rect([0, 0, 0], [20, 0, 0], [0, 20, 0], 4, 4), 0)
    s.add(rect([5, 5, 0.1], [10, 0, 0], [0, 10, 0], 2, 2, flip=True), 1)
    nodes, tris, grp = s.arrays()
    slave, master = tris[grp == (0 if slave_is_large else 1)], tris[grp == (1 if slave_is_large else 0)]
    conn, v, w, (coupled, area) = gap_conductance(nodes, slave, master, 2.0)
    assert w.sum() == pytest.approx(200.0, rel=1e-9) and coupled == pytest.approx(100.0, rel=1e-9)
    assert area == pytest.approx(400.0 if slave_is_large else 100.0, rel=1e-9)


def test_contact_conductance_of_faces_apart_is_an_error_and_a_partial_one_a_warning():
    from tests.helpers import two_blocks
    p, m = _two_block_project("heat", 5000.0), two_blocks((1, 1, 1), (1, 1, 1))
    upper = np.arange(len(m.nodes)) >= len(m.nodes) // 2
    m.nodes[upper, 0] += 5.0
    info = run(heat, p, m).info
    assert any("50 % of the slave area" in w for w in info["warnings"])
    m.nodes[upper, 0] += 10.0
    with pytest.raises(DiscretizationError, match="no master face"):
        run(heat, p, m)
