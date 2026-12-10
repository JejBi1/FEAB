"""Nonlinear dynamics in CalculiX (`nonlinear_dynamic`): implicit *DYNAMIC (HHT alpha) with plasticity, contact, load
curves, initial velocity and Rayleigh damping.

Independent references: the own implicit `transient` analysis (a linear elastic bar under a step load), the closed form of
a mass on a spring (undamped and with mass-proportional Rayleigh damping), the energy balance of an elastic-plastic bar
under a force pulse (kinetic + internal energy of ccx, the internal one holding the plastic dissipation, against the work
of the load computed by FEAB) and the momentum balance of a block dropped on a fixed block through a contact pair (the
impulse of the contact force against the change of the momentum). The ccx tests are skipped when no ccx is found.
"""
import json

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.analyses import nonlinear_dynamic as nld
from feab.analyses import transient
from feab.app import Session
from feab.app.results_api import describe
from feab.backends import calculix
from feab.backends.calculix import dynamic as ccxdyn
from feab.backends.calculix.deck import DeckError
from feab.discrete import build
from feab.mesh import Mesh
from feab.model import Analysis, LoadCase, Project, Selection, load_feature
from feab.model.schema import dump
from tests.helpers import box_mesh, two_blocks

E, NU, RHO, RE, ET = 210000.0, 0.3, 7.85e-9, 250.0, 2100.0
CCX = calculix.find_ccx()
needs_ccx = pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not found: set FEAB_CCX")
ROLLERS = [{"kind": "displacement", "selection": "F5", "uz": 0.0}, {"kind": "displacement", "selection": "F1", "ux": 0.0},
           {"kind": "displacement", "selection": "F3", "uy": 0.0}]


def model(kind, mesh, supports, cases, materials=None, connections=(), assignment=None, **settings):
    mats = materials or [{"name": "Steel", "E": E, "nu": NU, "rho": RHO}]
    p = Project.from_json(json.dumps({"materials": mats}))
    if assignment:
        p.assignment = dict(assignment)
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 13)]
    a = Analysis(name="A", type=kind, supports=[load_feature(s) for s in supports],
                 cases=[LoadCase(name=n, loads=[load_feature(x) for x in ls]) for n, ls in cases.items()])
    a.connections = [load_feature(x, "A", "connection") for x in connections]
    a.settings = dict(settings)
    p.analyses = [a]
    mod = nld if kind == "nonlinear_dynamic" else transient
    dm = build(p, mesh, a, "structural", None, {**mod.SETTINGS, **a.settings})
    dm.info["material_data"] = {m.name: dump(m) for m in p.materials}
    return dm


def spring_and_mass(L=100.0, n=5) -> Mesh:
    """A column 10 x 10 x L of n element layers (part 'Spring') with a block 10 x 10 x L / n on top (part 'Mass', one
    more layer), one mesh."""
    m = box_mesh((10.0, 10.0, L * (n + 1) / n), (1, 1, n + 1))
    top = m.nodes[m.tets[:, :4]].mean(axis=1)[:, 2] > L
    tri_top = m.nodes[m.tris[:, :3]].mean(axis=1)[:, 2] > L
    tri_parts = np.where(m.tri_parts >= 0, np.where(tri_top[:, None], 1, 0), -1)
    out = Mesh(m.nodes, m.tets, top.astype(np.int32), ["Spring", "Mass"], m.tris, m.tri_face, tri_parts, key="spring and mass")
    out.check()
    return out


# ------------------------------------------------------------------------------------------------ without ccx
def test_amplitude_tables_of_the_curve_shapes():
    T = 1.0
    tab = nld.amplitude_table({"shape": "table", "points": [[0.2, 0.0], [0.4, 2.0]]}, T)
    assert tab.tolist() == [[0.0, 0.0], [0.2, 0.0], [0.4, 2.0], [1.0, 2.0]]        # the end values hold
    ramp = nld.amplitude_table({"shape": "ramp", "start": 0.1, "duration": 0.3}, T)
    assert ramp.tolist() == [[0.0, 0.0], [0.1, 0.0], [0.4, 1.0], [1.0, 1.0]]
    hs = nld.amplitude_table({"shape": "half_sine", "start": 0.0, "duration": 0.5}, T)
    assert len(hs) == nld.CURVE_POINTS + 2 and hs[:, 1].max() == pytest.approx(1.0) and hs[-1].tolist() == [1.0, 0.0]
    sn = nld.amplitude_table({"shape": "sine", "frequency": 4.0, "duration": 0.5}, T)
    assert len(sn) >= 2 * nld.CURVE_POINTS and abs(sn[:, 1]).max() == pytest.approx(1.0, abs=1e-3)
    after = sn[sn[:, 0] > 0.5]
    assert np.all(after[:, 1] == 0.0) and after[0, 0] == pytest.approx(0.5)      # the jump to 0 at the end of the sine


def test_one_cload_per_dof_and_mixed_amplitudes():
    n3 = 9
    f_step, f1, f2 = np.zeros(n3), np.zeros(n3), np.zeros(n3)
    f_step[[0, 3]] = [10.0, 20.0]                         # DOF 0: step only; DOF 3: step + curve 1
    f1[[3, 4, 5]] = [5.0, 7.0, 7.0]                       # DOF 4, 5: curve 1 only
    f2[[5, 8]] = [7.0, 1.0]                               # DOF 5: curve 1 + curve 2 (same share); DOF 8: curve 2 only
    t1 = np.array([[0.0, 0.0], [1.0, 1.0]])
    t2 = np.array([[0.0, 1.0], [0.5, 0.0], [1.0, 0.0]])
    amps, cl, k = ccxdyn.load_cards([(f_step, None), (f1, t1), (f2, t2)], ", OP=NEW")
    rows = [ln for ln in cl.splitlines() if not ln.startswith("*")]
    dofs = [(int(r.split(",")[0]), int(r.split(",")[1])) for r in rows]
    assert len(dofs) == len(set(dofs)) == 5                # ONE line per loaded DOF
    assert cl.startswith("*CLOAD, OP=NEW\n1, 1, 1.0") and k == 4 and amps.count("*AMPLITUDE") == 4
    tabs, lines = _parse(amps, cl)
    # DOF 3 (node 2, x): 20 + 5 a1(t) = 20 (1 + 0.25 t): an amplitude of its own with the value 20
    v, name = lines[(2, 1)]
    assert v == pytest.approx(20.0) and np.allclose(tabs[name], [[0.0, 1.0], [1.0, 1.25]])
    # DOF 5 (node 2, z): 7 a1 + 7 a2 on the union of the times; DOF 4 (node 2, y): curve 1 itself; DOF 0: no amplitude
    v, name = lines[(2, 3)]
    assert v == pytest.approx(7.0) and np.allclose(tabs[name], [[0.0, 1.0], [0.5, 0.5], [1.0, 1.0]])
    v, name = lines[(2, 2)]
    assert v == pytest.approx(7.0) and np.allclose(tabs[name], t1)
    assert lines[(1, 1)] == (10.0, None) and lines[(3, 3)][0] == 1.0 and np.allclose(tabs[lines[(3, 3)][1]], t2)
    assert ccxdyn.load_cards([], "")[1] == "*CLOAD\n1, 1, 0.000000000000e+00\n"


def _parse(amps: str, cl: str) -> tuple[dict, dict]:
    """({amplitude: table}, {(node, dof): (value, amplitude or None)}) of the *AMPLITUDE and *CLOAD cards."""
    tabs, name = {}, None
    for ln in amps.splitlines():
        if ln.startswith("*AMPLITUDE"):
            name = ln.split("NAME=")[1].strip()
            tabs[name] = []
        else:
            tabs[name].append([float(x) for x in ln.split(",")])
    lines, amp = {}, None
    for ln in cl.splitlines():
        if ln.startswith("*CLOAD"):
            amp = ln.split("AMPLITUDE=")[1].strip() if "AMPLITUDE=" in ln else None
        else:
            a, b, v = ln.split(",")
            lines[(int(a), int(b))] = (float(v), amp)
    return {k: np.array(v) for k, v in tabs.items()}, lines


def test_deck_of_the_dynamic_step(tmp_path):
    dm = model("nonlinear_dynamic", box_mesh((10, 10, 100), (1, 1, 2)), ROLLERS,
               {"Hit\n*STEP": [{"kind": "force", "selection": "F6", "F": [0, 0, 1000.0], "curve": {"shape": "ramp", "duration": 1e-5}},
                               {"kind": "acceleration", "a": [0, 0, -9810.0]},
                               {"kind": "initial_velocity", "v": [0, 0, -500.0]}]},
               materials=[{"name": "Steel", "E": E, "nu": NU, "rho": RHO, "Re": RE, "plastic_Et": ET}],
               end_time=1e-4, time_step=1e-6, output_interval=2.5e-5, rayleigh_a=10.0, rayleigh_b=1e-7)
    s = nld.settings(dm)
    assert s["output_times"].tolist() == pytest.approx([2.5e-5, 5e-5, 7.5e-5, 1e-4]) and not s["direct"]
    v0 = nld.initial_velocity(dm, dm.case_names[0])
    free = ~dm.fixed.reshape(-1, 3)[:, 2]
    assert np.all(v0[:, 2] == -500.0) and np.all(v0[:, :2] == 0.0) and free.any()
    tables = [[(RE, 0.0), (RE + E * ET / (E - ET), 1.0)]]
    s.pop("_raw")
    info = ccxdyn.write_dynamic_deck(dm, tmp_path / "d.inp", 0, nld.case_loads(dm, 0, 1e-4), tables, velocity=v0, **s)
    txt = (tmp_path / "d.inp").read_text(encoding="ascii")
    assert "*DYNAMIC, ALPHA=-5.000000000000e-02\n1.000000000000e-06, 1.000000000000e-04, 1.000000000000e-09" in txt
    assert txt.count("*DAMPING, ALPHA=1.000000000000e+01, BETA=1.000000000000e-07") == 1 and "*PLASTIC" in txt
    assert "*INITIAL CONDITIONS, TYPE=VELOCITY" in txt and txt.count(", 3, -5.000000000000e+02") == len(dm.nodes)
    assert "*TIME POINTS, NAME=TOUT" in txt and "*NODE FILE, TIME POINTS=TOUT\nU, V" in txt and "S, PEEQ" in txt
    assert "*EL PRINT, ELSET=EALL, TIME POINTS=TOUT, TOTALS=ONLY\nELSE, ELKE" in txt and "*NODE PRINT, NSET=NSUP" in txt
    assert "*AMPLITUDE, NAME=A" in txt and "*CLOAD, AMPLITUDE=A" in txt
    assert "Hit *STEP" in txt and "\n*STEP\n" not in txt.replace("*STEP, INC", "")       # the case name only in a comment
    assert info["amplitudes"] >= 1 and info["initial_velocity"] and not info["preload_step"]
    # fixed increments: FREQUENCY, a whole number of steps per output; TIME POINTS with DIRECT are refused by ccx
    dm.info["settings"].update(fixed_increments=1.0)
    s = nld.settings(dm)
    assert s["output_every"] == 25 and s["output_times"] is None and s["direct"]
    for bad, msg in (({"output_interval": 2.5e-6}, "whole number"), ({"time_step": 3e-6, "output_interval": 0.0}, "whole number"),
                     ({"end_time": 0.0}, "positive"), ({"rayleigh_a": -1.0}, "negative")):
        st = dict(dm.info["settings"])
        dm.info["settings"].update(bad)
        with pytest.raises(nld.SettingsError, match=msg):
            nld.settings(dm)
        dm.info["settings"] = st
    with pytest.raises(DeckError, match="alpha"):
        s.pop("_raw")
        ccxdyn.write_dynamic_deck(dm, tmp_path / "e.inp", 0, [], [None], **{**s, "alpha": -0.5})


def test_initial_velocity_belongs_to_nonlinear_dynamic_only(tmp_path):
    from feab.app.session import CommandError
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 10]])
    s.run("add_analysis", name="T", type="transient", end_time=1e-3, dt=1e-5)
    with pytest.raises(CommandError, match="nonlinear_dynamic"):
        s.run("add_load", analysis="T", case="C", kind="initial_velocity", v=[0, 0, -1000.0])
    s.run("add_analysis", name="D", type="nonlinear_dynamic", end_time=1e-3, time_step=1e-5)
    s.run("add_load", analysis="D", case="C", kind="initial_velocity", v=[0, 0, -1000.0])
    assert "nonlinear_dynamic" in s.run("analysis_types")["groups"]["dynamics"]["types"]
    s.close()


# ------------------------------------------------------------------------------------------------ with ccx
def _bar(kind, n=4, **settings):
    return model(kind, box_mesh((10, 10, 100), (1, 1, n)), ROLLERS,
                 {"Pull": [{"kind": "force", "selection": "F6", "F": [0, 0, 1000.0]}]}, **settings)


@needs_ccx
def test_elastic_bar_under_a_step_load_agrees_with_the_own_transient():
    """A bar 10 x 10 x 100 (rollers, a step force on the free end): the tip moves between 0 and twice the static value
    with the period 4 L / c of the axial wave. Both integrators use the trapezoidal rule (alpha 0) and the same step."""
    T, dt = 8e-5, 5e-7
    rt = transient.solve(_bar("transient", end_time=T, dt=dt, frames=int(T / dt)))
    rc = nld.solve(_bar("nonlinear_dynamic", end_time=T, time_step=dt, fixed_increments=1.0, alpha=0.0))
    ut, uc = rt.umax[:, 0], rc.umax[:, 0]
    assert len(rc.times) == len(rt.step_times) and np.allclose(rc.times, rt.step_times)
    static = 1000.0 * 100.0 / (E * 100.0)
    assert uc.max() == pytest.approx(ut.max(), rel=0.01) and uc.max() == pytest.approx(2 * static, rel=0.03)
    period_t, period_c = 2 * rt.step_times[np.argmax(ut)], 2 * rc.times[np.argmax(uc)]
    assert period_c == pytest.approx(period_t, rel=0.02)
    assert period_c == pytest.approx(4 * 100.0 / np.sqrt(E / RHO), rel=0.03)
    assert np.abs(uc - ut).max() < 0.05 * ut.max()            # the whole history (the wave front of the step: 2 - 4 %)
    bal = rc.info["energy"]["Pull"]["balance_error"]
    assert bal < 1e-3                                                       # no damping: kinetic + strain = work
    assert rc.peeq is None and rc.V is not None and rc.S.shape == (len(rc.U), 6, len(rc.times), 1)


@needs_ccx
def test_mass_on_a_spring_against_the_closed_form():
    """A heavy stiff block 10 x 10 x 20 (1000 x the density, 100 x E of steel) on a light steel column 10 x 10 x 100 (nu = 0: the
    axial stiffness k = E A / L exactly): a step force F gives u = F / k (1 - cos w t), w = sqrt(k / m), so the peak 2 F / k
    at T / 2; with Rayleigh damping C = a M (zeta = a / (2 w) = 5 %) the first peak is F / k (1 + exp(-pi zeta / sqrt(1 -
    zeta^2)))."""
    mats = [{"name": "Column", "E": E, "nu": 0.0, "rho": 1e-12}, {"name": "Block", "E": 100 * E, "nu": 0.0, "rho": 1000 * RHO}]
    k, m = E * 100.0 / 100.0, 1000 * RHO * 2000.0              # the block 10 x 10 x 20
    w = np.sqrt(k / m)
    Tn = 2 * np.pi / w
    F = 1000.0

    def run(**extra):
        dm = model("nonlinear_dynamic", spring_and_mass(), ROLLERS,
                   {"Step": [{"kind": "force", "selection": "F6", "F": [0, 0, F]}]}, materials=mats,
                   assignment={"Spring": "Column", "Mass": "Block"}, end_time=0.75 * Tn, time_step=Tn / 200,
                   fixed_increments=1.0, alpha=0.0, **extra)
        r = nld.solve(dm)
        top = dm.nodes[:, 2] > 119.0
        return r.times, r.U[top, 2, :, 0].mean(axis=0)
    t, u = run()
    assert u.max() == pytest.approx(2 * F / k, rel=0.01)
    assert 2 * t[np.argmax(u)] == pytest.approx(Tn, rel=0.015)
    assert np.allclose(u, F / k * (1 - np.cos(w * t)), atol=0.02 * F / k)
    zeta = 0.05
    t, u = run(rayleigh_a=2 * zeta * w)
    assert u.max() == pytest.approx(F / k * (1 + np.exp(-np.pi * zeta / np.sqrt(1 - zeta ** 2))), rel=0.01)


@needs_ccx
def test_elastic_plastic_bar_under_a_pulse_keeps_plastic_strain_and_balances_the_energy():
    """A half-sine force pulse of 1.6 x the yield force on the free end of a bar (bilinear steel, Re 250 MPa): the wave
    yields the bar, PEEQ stays after the pulse, and the kinetic + internal energy of ccx (internal = elastic energy +
    plastic dissipation) equals the work of the force computed by FEAB from the displacements; the plastic dissipation
    estimated from the final PEEQ (sum of V (Re + H ep / 2) ep) is most of the internal energy at the end."""
    F0 = 1.6 * RE * 100.0
    dm = model("nonlinear_dynamic", box_mesh((10, 10, 100), (1, 1, 10)), ROLLERS,
               {"Hit": [{"kind": "force", "selection": "F6", "F": [0, 0, F0], "curve": {"shape": "half_sine", "duration": 2e-5}}]},
               materials=[{"name": "Steel", "E": E, "nu": NU, "rho": RHO, "Re": RE, "plastic_Et": ET}],
               end_time=5e-5, time_step=2.5e-7, fixed_increments=1.0, alpha=0.0)
    r = nld.solve(dm)
    en = r.info["energy"]["Hit"]
    W = en["external_work"][-1]
    assert W > 1000.0 and en["balance_error"] < 0.01
    assert en["kinetic"][-1] + en["internal"][-1] == pytest.approx(W, rel=0.01)
    ep = r.peeq[:, -1, 0]
    assert ep.max() > 0.01 and np.all(r.peeq[:, 0, 0] == 0.0)
    H = E * ET / (E - ET)
    vol = nld.nodal_mass(dm) / RHO
    Dp = float(vol @ ((RE + 0.5 * H * ep) * ep))
    assert 0.5 * en["internal"][-1] < Dp < 1.2 * en["internal"][-1]
    s = r.summary()["cases"]["Hit"]
    assert s["final_max_peeq"] == pytest.approx(ep.max()) and s["energy_balance_error"] == en["balance_error"]


@needs_ccx
def test_block_dropped_on_a_fixed_block_rebounds_with_the_impulse_of_the_contact_force():
    """The upper cube (10 mm, steel) moves down at 1 m/s onto the lower cube (fixed at its base) through a frictionless
    contact pair: the impulse of the contact force on the upper cube equals the change of its momentum (5 %), the cube
    rebounds (coefficient of restitution between 0.5 and 1: elastic waves stay in the cubes), the peak contact force is of
    the order of the rod-impact value rho c v A."""
    V0 = 1000.0
    mesh = two_blocks((1, 1, 1), (2, 2, 1))
    dm = model("nonlinear_dynamic", mesh, [{"kind": "fixed", "selection": "F5"}],
               {"Drop": [{"kind": "initial_velocity", "v": [0, 0, -V0], "parts": ["Upper"]}]},
               connections=[{"kind": "contact", "slave": "F11", "master": "F6"}],
               end_time=1e-5, time_step=2e-7, alpha=-0.05)
    r = nld.solve(dm)
    upper = np.arange(len(dm.nodes)) >= len(box_mesh((10.0, 10.0, 10.0), (1, 1, 1)).nodes)
    mass = nld.nodal_mass(dm)
    assert mass[upper].sum() == pytest.approx(1000 * RHO)
    p = np.array([mass[upper] @ r.V[upper, :, j, 0] for j in range(len(r.times))])
    assert p[0, 2] == pytest.approx(-1000 * RHO * V0)
    pair = r.info["contacts"][0]["forces"]["Drop"]
    J = np.array(pair["impulse_Ns"])
    dp = p[-1] - p[0]
    assert J[2] == pytest.approx(dp[2], rel=0.05)
    assert 0.5 < -p[-1, 2] / p[0, 2] < 1.0
    fn = np.array(pair["normal_N"])
    assert fn[-1] == 0.0 and 0.3 < fn.max() / (RHO * np.sqrt(E / RHO) * V0 * 100.0) < 2.0
    assert r.contact["contact_pressure"].max() > 0 and r.contact["contact_pressure"].shape[1] == len(r.times)


@needs_ccx
def test_session_result_animates_and_has_probe_curves(tmp_path):
    """Through the session: the result is a time result (ResultView kind transient, animation 'time') with the fields of
    the frames, a probe curve over the output times, a probed history of a point, and it survives save / load."""
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 100]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=RHO, Re=RE, Rm=400.0)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    m = box_mesh((10, 10, 100), (1, 1, 4))
    m.key = s._mesh_key("default")
    s._meshes["default"] = m
    s.run("add_analysis", name="D", type="nonlinear_dynamic", end_time=4e-5, time_step=1e-6, output_interval=2e-6)
    for sup in ROLLERS:
        s.run("add_support", analysis="D", **sup)
    s.run("add_load", analysis="D", case="Pulse", kind="force", selection="F6", F=[0, 0, 2000.0],
          curve={"shape": "half_sine", "duration": 1e-5})
    s.run("add_probe", analysis="D", name="Tip", point=[5.0, 5.0, 100.0], quantities=["displacement", "von_mises"])
    s.run("solve", analysis="D")
    res = s.results("D")
    view = describe(res, len(m.nodes))
    assert view.kind == "transient" and view.animation == "time" and view.n_steps == 21
    assert {"von Mises [MPa]", "|U| [mm]", "|V| [mm/s]", "Szz [MPa]", "S1 [MPa]"} <= set(view.fields)
    fields = s.run("result_fields", analysis="D")
    assert fields["kind"] == "transient" and len(fields["times"]) == 21
    cur = s.run("probe_curves", analysis="D", probe="Tip", quantity="displacement")
    assert cur["axis"] == "time_s" and len(cur["values"]) == 21
    u = np.array(cur["curves"]["u_mm"]["cases"]["Pulse"], float)[:, 2]
    assert len(u) == 21 and np.abs(u).max() == pytest.approx(np.abs(res.U[:, 2, :, 0]).max(), rel=0.05)
    pp = s.run("probe_point", analysis="D", point=[5.0, 5.0, 100.0], field="|U| [mm]", history=True)
    assert len(pp["history"]["Pulse"]["|U| [mm]"]) == 21
    summ = s.run("summary", analysis="D")
    json.dumps(summ, allow_nan=False)
    res.save(tmp_path / "r.npz")
    back = nld.NonlinearDynamicResults.load(tmp_path / "r.npz")
    assert np.array_equal(back.S, res.S) and np.array_equal(back.V, res.V) and back.case_names == res.case_names
    assert back.probes["Tip"]["u_mm"].shape == res.probes["Tip"]["u_mm"].shape
    s.close()


@needs_ccx
def test_preloaded_bolt_keeps_the_preload_and_ends_at_the_static_bolt_force():
    """Bolted plates (`test_nonlinear_static._bolted`): a preload step, then a slow ramp of the separating force (the
    bolt beams are springs without mass, the plates nearly quasi-static): the axial bolt force starts at the preload F_V
    and ends at the bolt force of the linear statics with the preload."""
    from feab.analyses import static
    from tests.test_nonlinear_static import _bolted
    p, m, F_V, F_A = _bolted(False, "")
    p.materials[0].rho = 7.85e-9
    ref = static.solve(build(p, m, p.analyses[0])).info["bolts"]["forces"]["M10"]["Tension"]["F_axial"]
    a = p.analyses[0]
    a.type = "nonlinear_dynamic"
    a.cases[0].loads = [load_feature({"kind": "force", "selection": "Top", "F": [0, 0, F_A],
                                      "curve": {"shape": "ramp", "duration": 2e-3}})]
    a.settings = {"end_time": 3e-3, "time_step": 5e-5, "fixed_increments": 1.0, "alpha": -0.1, "output_interval": 5e-4}
    dm = build(p, m, a, "structural", None, {**nld.SETTINGS, **a.settings})
    dm.info["material_data"] = {mm.name: dump(mm) for mm in p.materials}
    b = nld.solve(dm).info["bolts"]["Tension"]["M10"]
    assert b["time_s"][0] == 0.0 and b["F_axial"][0] == pytest.approx(F_V, rel=1e-4)
    assert b["F_axial"][-1] == pytest.approx(F_V + ref, rel=1e-4)
    assert np.all(np.diff(b["F_axial"][:5]) > 0)
