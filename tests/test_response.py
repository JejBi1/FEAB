"""Response analyses over a modal basis: modal superposition = direct complex solution, quasi-static limit, Miles, SRS."""
import numpy as np
import pytest

from feab.app import CommandError, Session
from tests.helpers import box_mesh

E, NU, RHO = 210000.0, 0.3, 7.85e-9
G = 9810.0


def session(tmp_path, L=(8.0, 16.0, 200.0), n=(2, 2, 20), modes=10) -> Session:
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, *L]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=RHO)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh(L, n)
    mesh.key = s._mesh_key()
    s._mesh = mesh
    s.run("add_analysis", name="Modal", type="modal", modes=modes)
    s.run("add_support", analysis="Modal", kind="fixed", selection="F5")
    return s


def add(s, name, type_, kind, **settings):
    s.run("add_analysis", name=name, type=type_, **settings)
    s.run("link_analysis", analysis=name, role="basis", source="Modal")
    return name


def tip(s):
    return np.nonzero(np.isclose(s._mesh.nodes[:, 2], s._mesh.nodes[:, 2].max()))[0]


def test_modal_superposition_equals_the_direct_solution(tmp_path):
    s = session(tmp_path, L=(10.0, 10.0, 60.0), n=(1, 1, 3), modes=10 ** 4)     # every mode (dense): both exact
    for m in ("modal", "direct"):
        add(s, m, "harmonic", "sine", f_min=50.0, f_max=20000.0, points=60, method=m, damping=0.0, eta=0.03)
        s.run("add_load", analysis=m, case="Sine", kind="sine_base", direction=[0, 1, 0], g=1.0)
        s.run("solve", analysis=m)
    a, b = s.results("modal"), s.results("direct")
    assert np.allclose(a.frequencies, b.frequencies)
    for k in ("max_u_mm", "max_vm_MPa", "max_acc_g"):
        assert np.allclose(a.curves[k], b.curves[k], rtol=1e-7), k
    assert np.allclose(a.fields["von_mises_MPa"], b.fields["von_mises_MPa"], rtol=1e-7, atol=1e-9)


def test_truncated_basis_with_static_correction_matches_direct(tmp_path):
    s = session(tmp_path, modes=8)
    for m in ("modal", "direct"):
        add(s, m, "harmonic", "sine", f_min=20.0, f_max=3000.0, points=40, method=m, damping=0.0, eta=0.02)
        s.run("add_load", analysis=m, case="Sine", kind="sine_base", direction=[0, 1, 0], g=1.0)
        s.run("solve", analysis=m)
    a, b = s.results("modal"), s.results("direct")
    assert np.allclose(a.curves["max_u_mm"], b.curves["max_u_mm"], rtol=2e-3)
    assert np.allclose(a.curves["max_acc_g"], b.curves["max_acc_g"], rtol=1e-2)


def test_low_frequency_sine_is_the_static_inertia_load(tmp_path):
    s = session(tmp_path)
    add(s, "H", "harmonic", "sine", f_min=0.1, f_max=1.0, points=3)
    s.run("add_load", analysis="H", case="Sine", kind="sine_base", direction=[0, 1, 0], g=1.0)
    s.run("solve", analysis="H")
    s.run("add_analysis", name="S")
    s.run("add_support", analysis="S", kind="fixed", selection="F5")
    s.run("add_load", analysis="S", case="1g", kind="acceleration", a=[0, -G, 0])   # relative frame: inertia -m a_base
    s.run("solve", analysis="S")
    u_st = np.linalg.norm(s.results("S").U[:, :, 0], axis=1).max()
    assert s.results("H").curves["max_u_mm"][0, 0] == pytest.approx(u_st, rel=1e-5)


def test_random_tip_rms_against_the_single_mode_formula(tmp_path):
    s = session(tmp_path)
    s.run("solve", analysis="Modal")
    mr = s.results("Modal")
    zeta, W = 0.02, 0.01                                                     # flat 0.01 g^2/Hz
    add(s, "R", "random_vibration", "psd", damping=zeta, points=150)
    s.run("add_load", analysis="R", case="Random", kind="random_base", direction=[0, 1, 0], psd=[[20, W], [5000, W]])
    out = s.run("solve", analysis="R")
    r = s.results("R")
    j = int(np.argmax(np.abs(mr.gamma[:, 1])))                              # the first bending mode in y
    w = 2 * np.pi * mr.frequencies[j]
    t = tip(s)
    sig = np.abs(mr.gamma[j, 1] * mr.shapes[t, 1, j]).mean() * np.sqrt(W * G * G / (8 * zeta * w ** 3))
    assert r.fields["u_rms_mm"][t, 0].mean() == pytest.approx(sig, rel=0.03)
    c = out["cases"]["Random"]["u_rms_mm"]
    assert c["max_3sigma"] == pytest.approx(3 * c["max"])
    assert out["info"]["input_grms"]["Random"] == pytest.approx(np.sqrt(W * (5000 - 20)), rel=1e-3)


def test_shock_tip_against_the_dominant_mode(tmp_path):
    s = session(tmp_path)
    s.run("solve", analysis="Modal")
    mr = s.results("Modal")
    A = 100.0                                                               # flat SRS, 100 g
    for comb in ("srss", "cqc"):
        add(s, comb, "response_spectrum", "srs", combination=comb, damping=0.05)
        s.run("add_load", analysis=comb, case="Shock", kind="shock_base", direction=[0, 1, 0], srs=[[10, A], [10000, A]])
        s.run("solve", analysis=comb)
    j = int(np.argmax(np.abs(mr.gamma[:, 1])))
    w = 2 * np.pi * mr.frequencies[j]
    t = tip(s)
    one = np.abs(mr.gamma[j, 1] * mr.shapes[t, 1, j]).mean() * A * G / w ** 2
    u = s.results("srss").fields["u_mm"][t, 0].mean()
    assert u == pytest.approx(one, rel=0.03)                                # higher modes and missing mass add little at the tip
    assert s.results("cqc").fields["u_mm"][t, 0].mean() == pytest.approx(u, rel=0.01)   # well separated modes


def test_links_are_checked(tmp_path):
    s = session(tmp_path)
    s.run("add_analysis", name="H", type="harmonic", f_min=1.0, f_max=10.0)
    s.run("add_load", analysis="H", case="Sine", kind="sine_base", direction=[0, 1, 0], g=1.0)
    with pytest.raises(CommandError, match="needs a link basis"):
        s.run("solve", analysis="H")
    with pytest.raises(CommandError, match="no input"):
        s.run("link_analysis", analysis="H", role="temperature", source="Modal")
    with pytest.raises(CommandError, match="not one of"):
        s.run("set_settings", analysis="H", method="magic")


def test_project_graph_for_the_window(tmp_path):
    s = session(tmp_path, L=(10.0, 10.0, 60.0), n=(1, 1, 3), modes=6)
    add(s, "H", "harmonic", "sine", f_min=50.0, f_max=5000.0, points=20)
    s.run("add_load", analysis="H", case="Sine", kind="sine_base", direction=[0, 1, 0], g=1.0)
    g = s.run("project_graph")
    cards = {c["name"]: c for c in g["analyses"]}
    assert cards["H"]["state"] == "needs_update" and cards["H"]["group"] == "dynamics"
    assert cards["H"]["settings"]["f_min"] == {"value": 50.0, "source": "entered"}
    assert cards["H"]["settings"]["damping"]["source"] == "default"
    assert {"from": "Modal", "to": "H", "role": "basis"} in g["links"]
    s.run("solve", analysis="H")
    g = s.run("project_graph")
    cards = {c["name"]: c for c in g["analyses"]}
    assert cards["Modal"]["state"] == "up_to_date" and cards["Modal"]["checks"].get("modes_complete", True)
    t = s.run("analysis_types")
    assert "harmonic" in t["groups"]["dynamics"]["types"] and t["types"]["harmonic"]["inputs"] == {"basis": "modal | shell_modal", "base_state": "static"}
    assert t["types"]["frame_static"]["needs_mesh"] is False


def test_random_acceleration_below_the_first_mode_equals_the_input(tmp_path):
    """Far below the first mode the structure moves with the base: tip acceleration RMS = input g RMS."""
    s = session(tmp_path)
    add(s, "R", "random_vibration", "psd", damping=0.02, points=60)
    s.run("add_load", analysis="R", case="Low", kind="random_base", direction=[0, 1, 0], psd=[[5, 0.04], [20, 0.04]])
    out = s.run("solve", analysis="R")
    r = s.results("R")
    grms = out["info"]["input_grms"]["Low"]
    assert grms == pytest.approx(np.sqrt(0.04 * 15), rel=1e-3)
    assert r.fields["acc_rms_g"][tip(s), 0].mean() == pytest.approx(grms, rel=0.01)
    psd = r.curves["max_acc_psd_g2Hz"][:, 0]
    assert psd[psd > 0].max() == pytest.approx(0.04, rel=0.02)    # first mode ~330 Hz: (20/330)^2 * Gamma phi ~ 0.6 % amplitude


def test_a_basis_of_another_model_is_refused(tmp_path):
    """Own supports of the response analysis replace the features of the modal one: a point mass left out was lost silently."""
    s = session(tmp_path, n=(1, 2, 10), modes=4)
    mass = dict(kind="point_mass", selection="F6", mass=4e-4, behavior="deformable")
    s.run("add_connection", analysis="Modal", **mass)
    peak = []
    for name, support, own in (("inherits", False, False), ("same", True, True), ("lost", True, False)):
        add(s, name, "harmonic", "sine", f_min=5.0, f_max=400.0, points=5)
        if support:
            s.run("add_support", analysis=name, kind="fixed", selection="F5")
        if own:
            s.run("add_connection", analysis=name, **mass)
        s.run("add_load", analysis=name, case="Sine", kind="sine_base", direction=[0, 1, 0], g=1.0)
        if name == "lost":
            with pytest.raises(Exception, match="not of this model"):
                s.run("solve", analysis=name)
        else:
            s.run("solve", analysis=name)
            peak.append(s.results(name).curves["max_u_mm"].max())
    assert peak[0] == pytest.approx(peak[1], rel=1e-9)


def test_the_response_on_a_prestressed_basis_has_its_stiffness(tmp_path):
    """A thin strip under tension: the quasi-static tip deflection under 1 g equals the sum of its (prestressed) modes, whatever
    their number (the static correction with K alone gave the deflection of the strip without the tension)."""
    s = session(tmp_path, L=(2.0, 16.0, 200.0), n=(1, 2, 20), modes=6)
    s.run("add_analysis", name="S", type="static")
    s.run("add_support", analysis="S", kind="fixed", selection="F5")
    s.run("add_load", analysis="S", case="Pull", kind="force", selection="F6", F=[0, 0, 500.0])
    s.run("link_analysis", analysis="Modal", role="base_state", source="S")
    add(s, "H", "harmonic", "sine", f_min=0.05, f_max=0.5, points=3, damping=0.02)
    s.run("add_load", analysis="H", case="Sine", kind="sine_base", direction=[1, 0, 0], g=1.0)
    s.run("solve", analysis="H")
    mr, t = s.results("Modal"), tip(s)
    modes = np.abs(mr.shapes[t, 0] @ (mr.gamma[:, 0] * G / mr.eigenvalues)).mean()
    assert s.results("H").fields["u_mm"][t, 0].mean() == pytest.approx(modes, rel=2e-3)
    from feab.post import ModalResults
    mr.save(tmp_path / "m.npz")
    assert np.array_equal(ModalResults.load(tmp_path / "m.npz").prestress["base_U"], mr.prestress["base_U"])


def test_a_shock_spectrum_above_the_first_mode_still_loads_it(tmp_path):
    from feab.analyses.response_spectrum import spectrum_at
    rising, flat = np.array([[100.0, 10.0], [1000.0, 100.0]]), np.array([[100.0, 10.0], [200.0, 5.0]])
    v, low = spectrum_at(rising, np.array([10.0, 100.0, 5000.0]))
    assert np.allclose(v, [1.0, 10.0, 100.0]) and low.tolist() == [True, False, False]
    assert np.allclose(spectrum_at(flat, np.array([10.0]))[0], 10.0)                    # a falling table is not extended up
    s = session(tmp_path)
    u = {}
    for name, f0 in (("full", 10), ("short", 500)):                                     # the first mode in y: 330 Hz
        add(s, name, "response_spectrum", "srs", damping=0.05)
        s.run("add_load", analysis=name, case="Shock", kind="shock_base", direction=[0, 1, 0], srs=[[f0, 100.0], [10000, 100.0]])
        s.run("solve", analysis=name)
        u[name] = s.results(name).fields["u_mm"].max()
    assert u["short"] == pytest.approx(u["full"], rel=1e-9)
    assert any("the SRS starts at 500 Hz" in w for w in s.results("short").info["warnings"])


@pytest.mark.parametrize("damping", [{"rayleigh_a": 40.0}, {"rayleigh_b": 1e-5}, {"eta": 0.02}])
def test_the_random_response_does_not_depend_on_the_grid(tmp_path, damping):
    """The points around the modes follow all the damping settings: 150 base points give the rms of 3000."""
    s = session(tmp_path)
    rms = []
    for points in (150, 3000):
        add(s, f"R{points}", "random_vibration", "psd", f_min=20.0, f_max=2000.0, points=points, **{"damping": 0.0, **damping})
        s.run("add_load", analysis=f"R{points}", case="Rand", kind="random_base", direction=[0, 1, 0], psd=[[20, 0.01], [2000, 0.01]])
        s.run("solve", analysis=f"R{points}")
        rms.append(s.results(f"R{points}").fields["u_rms_mm"].max())
    assert rms[0] == pytest.approx(rms[1], rel=5e-3)


@pytest.mark.parametrize("kind, load, fields", [("random_vibration", "random_base", {"psd": [[20, 0.01], [2000, 0.01]]}),
                                                ("response_spectrum", "shock_base", {"srs": [[10, 100.0], [10000, 100.0]]})])
def test_a_prescribed_displacement_is_refused_not_ignored(tmp_path, kind, load, fields):
    s = session(tmp_path)
    add(s, "R", kind, load)
    s.run("add_load", analysis="R", case="L", kind=load, direction=[0, 1, 0], **fields)
    s.run("add_support", analysis="R", kind="displacement", selection="F5", ux=0.0, uy=1.0, uz=0.0)
    with pytest.raises(Exception, match="prescribed displacements are not used"):
        s.run("solve", analysis="R")
