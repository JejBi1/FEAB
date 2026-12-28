"""Layered shells (PCOMP): classical lamination theory (feab/kernel/laminate.py) and the CalculiX composite shell.

References: closed forms of CLT (an isotropic ply gives A = E t / (1 - nu^2), D = E t^3 / (12 (1 - nu^2)); a symmetric
layup has B = 0; Qbar of a ply at 90 deg swaps the axes), the narrow-beam stiffness of a laminated strip
(w = F L^3 d11 / (3 b), d = D^-1), the ply stresses of a strip under N_x (eps0, kappa from the inverse of ABD: the
bending-extension coupling of the unsymmetric [0/90] fixes the order of the plies), and the failure criteria by hand.
"""
import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.app.results_api import _field_name, view_and_mesh
from feab.backends import calculix
from feab.kernel import laminate as lm
from tests.test_shell import near, plane, session

needs_ccx = pytest.mark.skipif(calculix.find_ccx() is None, reason="CalculiX (ccx) not found: set FEAB_CCX")
CFRP = {"E": 140000.0, "E2": 10000.0, "E3": 10000.0, "nu": 0.3, "nu13": 0.3, "nu23": 0.4, "G12": 5000.0, "G13": 5000.0,
        "G23": 3500.0, "rho": 1.6e-9, "ply_Xt": 2000.0, "ply_Xc": 1200.0, "ply_Yt": 50.0, "ply_Yc": 200.0, "ply_S": 80.0}
STRENGTHS = (2000.0, 1200.0, 50.0, 200.0, 80.0)


def cfrp_Q():
    return lm.reduced_stiffness(CFRP["E"], CFRP["E2"], CFRP["nu"], CFRP["G12"])


def test_clt_closed_forms():
    E, nu, t = 70000.0, 0.33, 2.0
    Q = lm.reduced_stiffness(E, E, nu, E / (2 * (1 + nu)))
    M = lm.abd([Q, Q, Q], [t / 3] * 3, [0.0, 45.0, -30.0])                 # an isotropic ply: the angle does not matter
    assert M[:3, :3] == pytest.approx(Q * t, rel=1e-12, abs=1e-9 * E)
    assert np.abs(M[:3, 3:]).max() < 1e-9 * E
    assert M[3:, 3:] == pytest.approx(Q * t ** 3 / 12, rel=1e-12, abs=1e-9 * E)
    Qc = cfrp_Q()
    Q90 = lm.q_bar(Qc, 90.0)
    assert Q90[0, 0] == pytest.approx(Qc[1, 1]) and Q90[1, 1] == pytest.approx(Qc[0, 0]) and Q90[2, 2] == pytest.approx(Qc[2, 2])
    sym = lm.abd([Qc] * 4, [0.25] * 4, [0, 90, 90, 0])
    assert np.abs(sym[:3, 3:]).max() < 1e-9 * Qc.max()                    # symmetric: no coupling
    un = lm.abd([Qc] * 2, [0.5] * 2, [0, 90])
    assert un[0, 3] == pytest.approx((Qc[1, 1] - Qc[0, 0]) * 0.25 / 2, rel=1e-12)    # B11 = sum Qbar (z1^2 - z0^2) / 2
    # the strain rotation turns a pure strain along the fibre into the ply axes
    e = np.array([1e-3, 0.0, 0.0]) @ lm.strain_rotation(30.0).T
    c, s = np.cos(np.radians(30)), np.sin(np.radians(30))
    assert e == pytest.approx([c * c * 1e-3, s * s * 1e-3, -2 * c * s * 1e-3])


def test_failure_criteria_by_hand():
    s = np.array([[1000.0, 0.0, 0.0], [0.0, 25.0, 0.0], [0.0, -100.0, 40.0], [600.0, 20.0, 30.0]])
    R = lm.reserve_factor(s, STRENGTHS, "max_stress")
    assert R == pytest.approx([2.0, 2.0, 2.0, min(2000 / 600, 50 / 20, 80 / 30)])
    th = lm.reserve_factor(s[3], STRENGTHS, "tsai_hill")
    assert th == pytest.approx(1 / np.sqrt(600 ** 2 / 2000 ** 2 - 600 * 20 / 2000 ** 2 + 20 ** 2 / 50 ** 2 + 30 ** 2 / 80 ** 2))
    tw = lm.reserve_factor(s[3], STRENGTHS, "tsai_wu")
    F1, F2, F11, F22, F66 = 1 / 2000 - 1 / 1200, 1 / 50 - 1 / 200, 1 / (2000 * 1200), 1 / (50 * 200), 1 / 80 ** 2
    F12 = -0.5 * np.sqrt(F11 * F22)
    a = F11 * 600 ** 2 + F22 * 20 ** 2 + F66 * 30 ** 2 + 2 * F12 * 600 * 20
    b = F1 * 600 + F2 * 20
    assert a * tw ** 2 + b * tw == pytest.approx(1.0, rel=1e-12)
    assert lm.reserve_factor(np.zeros(3), STRENGTHS) == np.inf
    with pytest.raises(lm.LaminateError):
        lm.reserve_factor(s, STRENGTHS, "hashin")


def test_surface_strain_of_a_linear_field():
    rng = np.random.default_rng(1)
    X = np.zeros((1, 6, 3))
    X[0, :3] = [[0, 0, 0], [3, 0.5, 0], [0.7, 2, 0]]
    X[0, 3:] = (X[0, [0, 1, 2]] + X[0, [1, 2, 0]]) / 2
    G = rng.normal(size=(3, 3)) * 1e-3
    u = X @ G.T
    e = lm.tri6_surface_strain(X, u, np.array([1.0, 0, 0]), np.array([0, 1.0, 0]))
    assert e[0] == pytest.approx([G[0, 0], G[1, 1], G[0, 1] + G[1, 0]], rel=1e-10)


def strip(tmp_path, layup, t_ply, clamped=True):
    """A strip 200 x 10 mm of the layup: clamped at x = 0, or held statically determinate (ux along the root edge, the
    corners (0, 0) and (0, b) and (L, 0) in z, (0, 0) in y: no reaction to a free curvature or a free strain)."""
    L, b = 200.0, 10.0
    s = session(tmp_path, [(0, 0, 0, L, b)], 1.0, 2.5)
    s.run("add_material", name="CFRP", model="orthotropic", **CFRP)
    part = s.run("mesh")["parts"][0]
    s.run("set_shell_thickness", part=part, thickness=0)
    s.run("set_shell_layup", part=part, plies=[{"material": "CFRP", "thickness": t_ply, "angle": a} for a in layup])
    plane("Root", s, 0, 0.0)
    plane("Tip", s, 0, L)
    s.run("add_analysis", name="A", type="shell_static", solver="calculix")   # reads the CalculiX files
    if clamped:
        s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
        return s, L, b
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="roller", direction=[1, 0, 0])
    for name, (x, y), held in (("A", (0, 0), {"uy": 0.0, "uz": 0.0}), ("B", (0, b), {"uz": 0.0}), ("C", (L, 0), {"uz": 0.0})):
        s.run("add_selection", name=name, box={"lo": [x - 1e-3, y - 1e-3, -1e-3], "hi": [x + 1e-3, y + 1e-3, 1e-3]})
        s.run("add_support", analysis="A", kind="shell_displacement", selection=name, **held)
    return s, L, b


@needs_ccx
def test_cross_ply_strip_bends_with_the_laminate_stiffness(tmp_path):
    F, t = 2.0, 0.25
    s, L, b = strip(tmp_path, [0, 90, 90, 0], t)
    s.run("add_load", analysis="A", case="Tip", kind="shell_force", selection="Tip", F=[0, 0, -F])
    s.run("solve", analysis="A")
    r = s.results("A")
    d = np.linalg.inv(lm.abd([cfrp_Q()] * 4, [t] * 4, [0, 90, 90, 0]))
    w = F * L ** 3 * d[3, 3] / (3 * b)                                     # narrow beam: M_x only
    tip = near(s, r, (L, b / 2, 0))
    assert -r.U[tip, 2, 0] == pytest.approx(w, rel=0.03)
    lam = r.info["laminate"]["cases"]["Tip"]["parts"]
    rec = next(iter(lam.values()))
    assert [p["ply"] for p in rec["plies"]] == [1, 2, 3, 4] and rec["min_reserve_factor"] > 0
    # at the root the outer 0 deg plies carry sigma1 = M (z) Qbar11 d11, M = F L / b per width
    s1 = F * L / b * 0.5 * cfrp_Q()[0, 0] * d[3, 3]
    assert rec["plies"][3]["max_abs_stress_MPa"][0] == pytest.approx(s1, rel=0.1)


@needs_ccx
def test_unsymmetric_strip_in_tension_follows_the_abd_inverse(tmp_path):
    """[0/90] (bottom 0) held statically determinate under the tip force N: at the mid-length the strains of the bottom
    and top faces equal eps0 -+ t/2 kappa of ABD^-1 [N, 0] (eps_x 1e-4, eps_y 2e-3; the coupling fixes the order of the plies: [90/0]
    gives the curvature of the other sign), the mid deflection kappa L^2 / 8; the smallest reserve factor of the part is
    not above the one of the CLT ply stresses at the mid-length."""
    from feab.analyses._shell import BOT_, TOP_
    from feab.backends.calculix import shell as ccs
    from feab.backends.calculix.run import run_ccx
    F, t = 500.0, 0.5
    s, L, b = strip(tmp_path, [0, 90], t, clamped=False)
    s.run("add_load", analysis="A", case="Pull", kind="shell_force", selection="Tip", F=[F, 0, 0])
    s.run("solve", analysis="A")
    r = s.results("A")
    Q = cfrp_Q()
    ek = np.linalg.inv(lm.abd([Q, Q], [t, t], [0, 90])) @ np.array([F / b, 0, 0, 0, 0, 0])
    eb, et = ek[:3] - t * ek[3:], ek[:3] + t * ek[3:]
    nodes = s._mesh_for().nodes
    mid = np.abs(nodes[:, 0] - L / 2) < 1.0
    assert r.U[mid, 2, 0].mean() == pytest.approx(ek[3] * L ** 2 / 8, rel=1e-3)
    dm = s._discrete(s.project.analysis("A"))
    ccs.write_deck(dm, tmp_path / f"{ccs.JOB}.inp", "static")
    run_ccx(tmp_path, ccs.JOB)
    tris = dm.arrays["shell_tris"]
    layers, got, _ = ccs.read_expanded(tmp_path / f"{ccs.JOB}.frd", len(tris), ("DISP",))
    assert layers.shape == (len(tris), 2, 15)                         # one expanded C3D15 per ply
    conn = ccs.faces(layers)
    X = dm.nodes[tris]
    sel = np.nonzero(np.abs(X.mean(axis=1)[:, 0] - L / 2) < 5.0)[0]
    lay = dm.info["layups"][0]
    e1, e2 = np.array(lay["e1"]), np.array(lay["e2"])
    gb = lm.tri6_surface_strain(X[sel], ccs.gather(got["DISP"][0], conn[sel][:, BOT_], 3), e1, e2).mean(axis=0)
    gt = lm.tri6_surface_strain(X[sel], ccs.gather(got["DISP"][0], conn[sel][:, TOP_], 3), e1, e2).mean(axis=0)
    assert gb == pytest.approx(eb, rel=3e-3, abs=1e-7) and gt == pytest.approx(et, rel=3e-3, abs=1e-7)
    ref = lm.ply_stresses(eb, et, [Q, Q], [t, t], [0, 90])
    R_mid = min(float(lm.reserve_factor(ref[j, f], STRENGTHS)) for j in range(2) for f in range(2))
    rec = next(iter(r.info["laminate"]["cases"]["Pull"]["parts"].values()))
    assert rec["min_reserve_factor"] <= R_mid * (1 + 1e-6)
    assert r.info["balance"]["Pull"]["moment_imbalance"] is None          # composite: no expanded-node forces in ccx


@pytest.mark.parametrize("solver", ["feab", pytest.param("calculix", marks=needs_ccx)])
def test_layup_of_equal_isotropic_plies_equals_the_plain_shell(tmp_path, solver):
    """Two steel plies of t/2 give the deflection and the natural frequencies of the plain steel shell of t."""
    L, b, t = 200.0, 10.0, 2.0
    out = {}
    for name in ("plain", "layup"):
        s = session(tmp_path / name, [(0, 0, 0, L, b)], t, 2.5)
        part = s.run("mesh")["parts"][0]
        if name == "layup":
            s.run("set_shell_layup", part=part, plies=[{"material": "Steel", "thickness": t / 2}] * 2)
        plane("Root", s, 0, 0.0)
        plane("Tip", s, 0, L)
        s.run("add_analysis", name="A", type="shell_static", solver=solver)
        s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
        s.run("add_load", analysis="A", case="T", kind="shell_force", selection="Tip", F=[0, 0, -10.0])
        s.run("add_analysis", name="M", type="shell_modal", modes=3, solver=solver)
        s.run("add_support", analysis="M", kind="shell_support", selection="Root", type="fixed")
        s.run("solve", analysis="A")
        s.run("solve", analysis="M")
        out[name] = (s.results("A").U[:, 2, 0].min(), s.results("M").frequencies[:3])
    assert out["layup"][0] == pytest.approx(out["plain"][0], rel=1e-5)          # measured 3e-6 (two layers of integration)
    assert out["layup"][1] == pytest.approx(out["plain"][1], rel=1e-5)


def test_the_faces_and_the_plies_of_a_bent_laminate_are_in_the_result_overview(tmp_path):
    """Pure bending: the stress in the middle of the thickness is zero, so the fields of the faces and the table of the plies
    show what the laminate carries."""
    s, L, b = strip(tmp_path, [0, 90, 90, 0], 0.25)
    s.run("set_settings", analysis="A", solver="feab")
    s.run("add_load", analysis="A", case="Tip", kind="shell_force", selection="Tip", F=[0, 0, -2.0])
    s.run("solve", analysis="A")
    res = s.results("A")
    view, _mesh, _res = view_and_mesh(s, "A")
    top, bottom = view.fields["Sxx top [MPa]"](0, 0), view.fields["Sxx bottom [MPa]"](0, 0)
    assert np.abs(view.fields["Sxx [MPa]"](0, 0)).max() < 1e-6 * np.abs(top).max()
    assert top == pytest.approx(res.S_top[:, 0, 0]) and top == pytest.approx(-bottom, abs=1e-6 * np.abs(top).max())
    assert view.fields["S1 top [MPa]"](0, 0).max() == pytest.approx(top.max(), rel=0.02)          # tension along the strip
    assert _field_name(view, "Sxx") == "Sxx [MPa]" and _field_name(view, "von Mises") == "von Mises [MPa]"    # not ambiguous
    assert _field_name(view, "sxx top") == "Sxx top [MPa]"
    rows = s.run("result_overview", analysis="A")["plies"]
    rec = res.info["laminate"]["cases"]["Tip"]["parts"]
    assert [(r["ply"], r["angle"], r["criterion"]) for r in rows] == [(1, 0.0, "tsai_wu"), (2, 90.0, "tsai_wu"), (3, 90.0, "tsai_wu"), (4, 0.0, "tsai_wu")]
    assert min(r["reserve"] for r in rows) == pytest.approx(next(iter(rec.values()))["min_reserve_factor"])
    assert rows[0]["sigma_1_MPa"] > 10 * rows[1]["sigma_1_MPa"]                                 # the outer plies along the strip carry it
    s.close()
