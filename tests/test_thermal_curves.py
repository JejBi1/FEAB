"""Time curves of thermal loads: transient_heat (heat flux, prescribed / convection / radiation ambient temperatures) and the
temperature loads of the structural time integrations (curve, follow_source_time). Structured meshes, no Gmsh.

References: the ramp flux into an insulated slab = Duhamel integral of the constant-flux Fourier series; the periodic
surface temperature of a semi-infinite solid (Carslaw & Jaeger 2.6): amplitude A exp(-x sqrt(omega / (2 a)));
a slow temperature ramp = the static thermal solution; a free bar follows u_tip(t) = alpha int (T(z, t) - T_ref) dz.
"""
import dataclasses as dc

import numpy as np
import pytest

_trapz = getattr(np, "trapezoid", None) or np.trapz          # numpy 2 renamed trapz

from feab.analyses import explicit_dynamics, static, transient, transient_heat
from feab.discrete import build
from feab.model import Analysis, LoadCase, Project, SchemaError, Selection, load_feature
from tests.helpers import box_mesh

K, RHO, CP, ALPHA, E = 50.0, 7.85e-9, 460.0, 12e-6, 210000.0
A_DIFF = K / (RHO * CP * 1e6)                                        # mm^2/s, ~13.85
SYM = [{"kind": "displacement", "selection": "F1", "ux": 0}, {"kind": "displacement", "selection": "F3", "uy": 0},
       {"kind": "displacement", "selection": "F5", "uz": 0}]


def project(type_, supports, cases, settings=None):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": 0.3, "rho": %r, "k": %r, "cp": %r, "alpha": %r}]}'
                          % (E, RHO, K, CP, ALPHA))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    p.analyses = [Analysis(name="A", type=type_, supports=[load_feature(s) for s in supports],
                           cases=[LoadCase(name=n, loads=[load_feature(x) for x in ls]) for n, ls in cases.items()],
                           settings=settings or {})]
    return p


def run(mod, p, mesh, inputs=None):
    dm = build(p, mesh, p.analyses[0], mod.PHYSICS, inputs, {**mod.SETTINGS, **p.analyses[0].settings})
    return mod.solve(dm)


# ---------------------------------------------------------------- heat flux ramp into a slab (Duhamel, Fourier series)

def ramp_slab(z, t, L, q0, t1, a=A_DIFF, k=K, modes=200):
    """Slab 0..L insulated at z = L, flux q0 t / t1 [W/m^2] into z = 0 from t = 0, start 0: the time integral of the unit
    flux response U = (1/k)[a t / L + (L - z)^2 / (2 L) - L / 6 - (2 L / pi^2) sum cos(n pi z / L) exp(-a n^2 pi^2 t / L^2) / n^2]."""
    qk = q0 * 1e-3 / t1                                              # mW/mm^2 per s
    s = a * t * t / (2 * L) + ((L - z) ** 2 / (2 * L) - L / 6) * t
    for n in range(1, modes + 1):
        lam = a * n * n * np.pi ** 2 / L ** 2
        s -= 2 * L / (np.pi ** 2 * n * n) * np.cos(n * np.pi * z / L) * (1 - np.exp(-lam * t)) / lam
    return qk / k * s


@pytest.fixture(scope="module")
def slab():
    return box_mesh((2, 2, 20.0), (1, 1, 40))


@pytest.mark.parametrize("theta, tol", [(1.0, 1e-3), (0.5, 3e-5), (0.0, 1e-2)])
def test_heat_flux_ramp_into_a_slab_against_the_duhamel_series(slab, theta, tol):
    """Backward Euler 0.8e-3, Crank-Nicolson 1.2e-5 of the surface temperature; explicit 0.85e-2: the lumped (HRZ)
    capacity of tet10 under a surface flux (the same 0.7e-2 with a constant flux and on a mesh twice as fine)."""
    L, q0, t1 = 20.0, 1e5, 5.0
    flux = {"kind": "heat_flux", "selection": "F5", "q": q0, "curve": {"shape": "ramp", "duration": t1}}
    # the level of the slab: a negligible convection on the insulated face (h 1e-9 W/(m^2 K) at the start temperature)
    p = project("transient_heat", [{"kind": "convection", "selection": "F6", "h": 1e-9, "ambient": 0.0}], {"Ramp": [flux]},
                {"end_time": t1, "dt": 0.01, "theta": theta, "frames": 5, "initial_temperature": 0.0})
    r = run(transient_heat, p, slab)
    z = slab.nodes[:, 2]
    assert np.abs(ramp_slab(z, 0.0, L, q0, t1)).max() < 1e-12
    peak = ramp_slab(np.zeros(1), t1, L, q0, t1)[0]
    assert r.info["time_curves"]["loads"] == 1
    for j, t in enumerate(r.times[1:], 1):
        assert np.abs(r.T[:, j, 0] - ramp_slab(z, t, L, q0, t1)).max() < tol * peak, (theta, t)
    assert r.heat["Ramp"]["F5"] == pytest.approx(q0 * 4e-6, rel=1e-9)            # the flux of the end time: q0 x 2 x 2 mm^2


def ramp_wall(z, t, L, b, a=A_DIFF, modes=200):
    """Slab 0..L insulated at z = L, start 0, surface temperature b t at z = 0: b t + (b / a)(z^2 / 2 - L z) +
    sum_n (2 b / (a L lam_n^3)) sin(lam_n z) exp(-a lam_n^2 t), lam_n = (2 n + 1) pi / (2 L)."""
    s = b * t + b / a * (z * z / 2 - L * z)
    for n in range(modes):
        lam = (2 * n + 1) * np.pi / (2 * L)
        s += 2 * b / (a * L * lam ** 3) * np.sin(lam * z) * np.exp(-a * lam * lam * t)
    return s


@pytest.mark.parametrize("theta, tol", [(1.0, 1e-3), (0.5, 2e-5), (0.0, 1e-2)])
def test_ramped_surface_temperature_against_the_series(slab, theta, tol):
    """The prescribed temperature b t (ramp, value 50 degC at 5 s). Largest error / 50 degC: backward Euler 3.2e-4,
    Crank-Nicolson 4.7e-6 (9.2e-5 without the capacity coupling M_fc dg/dt), explicit 4.3e-3 (lumped capacity)."""
    L, b = 20.0, 10.0
    sup = [{"kind": "temperature", "selection": "F5", "value": 50.0, "curve": {"shape": "ramp", "duration": 5.0}}]
    p = project("transient_heat", sup, {"R": []}, {"end_time": 5.0, "dt": 0.01, "theta": theta, "frames": 5, "initial_temperature": 0.0})
    r = run(transient_heat, p, slab)
    z = slab.nodes[:, 2]
    assert np.abs(ramp_wall(z, 0.0, L, b)).max() < 1e-4
    for j, t in enumerate(r.times[1:], 1):
        assert np.abs(r.T[:, j, 0] - ramp_wall(z, t, L, b)).max() < tol * 50.0, (theta, t)


def test_the_coupling_to_a_prescribed_temperature_curve_is_the_full_assembly_restricted_to_its_elements(slab):
    """-K_fc G of every temperature curve (conduction and the convection film on a face that shares an edge with the
    prescribed face) is what the whole-mesh assembly gives, bit for bit, from the elements that touch the curve only."""
    from feab.kernel import heat as hk
    sup = [{"kind": "temperature", "selection": "F5", "value": 50.0, "curve": {"shape": "ramp", "duration": 5.0}},
           {"kind": "temperature", "selection": "F1", "value": -20.0, "curve": {"shape": "sine", "frequency": 0.2}},
           {"kind": "convection", "selection": "F3", "h": 30.0, "ambient": 20.0},
           {"kind": "convection", "selection": "F6", "h": 10.0, "ambient": 0.0}]
    p = project("transient_heat", sup, {"R": []}, {"end_time": 5.0, "dt": 0.5, "theta": 1.0, "frames": 2})
    mod = transient_heat
    dm = build(p, slab, p.analyses[0], mod.PHYSICS, None, {**mod.SETTINGS, **p.analyses[0].settings})
    a = dm.arrays
    assert len(dm.info["g_curves"]) == 2 and len(a["film_tris"])
    for i in range(2):
        G = np.where(a["g_curve"] == i, dm.g, 0.0)
        full = hk.assemble(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, a["capacity"], dm.fixed, G, a.get("film_tris"), a.get("film_h"),
                           capacity=False)[5]
        assert np.abs(full).max() > 0
        assert np.array_equal(transient_heat._conduction_coupling(dm, G), full)


def test_a_constant_curve_reproduces_the_load_bit_for_bit(slab):
    st = {"end_time": 1.0, "dt": 0.05, "theta": 1.0, "frames": 4, "initial_temperature": 20.0}
    sup = [{"kind": "temperature", "selection": "F6", "value": 20.0}]
    flux = {"kind": "heat_flux", "selection": "F5", "q": 1e5}
    for theta in (1.0, 0.5, 0.0):
        s = {**st, "theta": theta}
        r0 = run(transient_heat, project("transient_heat", sup, {"Q": [flux]}, s), slab)
        r1 = run(transient_heat, project("transient_heat", sup, {"Q": [{**flux, "curve": {"points": [[0, 1]]}}]}, s), slab)
        assert "time_curves" not in r0.info and r1.info["time_curves"]["loads"] == 1
        assert np.array_equal(r0.T, r1.T), theta


def test_curves_are_ignored_by_the_steady_heat_analysis(slab):
    from feab.analyses import heat
    sup = [{"kind": "temperature", "selection": "F6", "value": 20.0}]
    flux = {"kind": "heat_flux", "selection": "F5", "q": 1e5}
    r0 = run(heat, project("heat", sup, {"Q": [flux]}), slab)
    r1 = run(heat, project("heat", sup + [], {"Q": [{**flux, "curve": {"shape": "ramp", "duration": 9.0}}]}), slab)
    assert np.array_equal(r0.T, r1.T)
    t0 = run(heat, project("heat", [{**sup[0], "curve": {"shape": "sine", "frequency": 1.0}}], {"Q": [flux]}), slab)
    assert np.array_equal(r0.T, t0.T)                                              # factor 1 = the value


# ---------------------------------------------------------------- periodic surface temperature (Carslaw & Jaeger 2.6)

PERIOD, AMP = 10.0, 10.0
OMEGA = 2 * np.pi / PERIOD
DELTA = np.sqrt(2 * A_DIFF / OMEGA)                                  # penetration depth, ~6.6 mm


@pytest.fixture(scope="module")
def deep():
    return box_mesh((2, 2, 40.0), (1, 1, 80))                        # 6 penetration depths, insulated back


def sine_wall(theta, n_per=100, periods=5):
    return {"end_time": periods * PERIOD, "dt": PERIOD / n_per, "theta": theta, "frames": periods * n_per, "initial_temperature": 0.0}


def amplitudes(r, mesh, depths):
    """(max - min) / 2 over the last period at the nodes of the depths."""
    last = r.times >= r.times[-1] - PERIOD - 1e-9
    z = mesh.nodes[:, 2]
    out = []
    for x in depths:
        j = np.nonzero(np.isclose(z, x))[0]
        T = r.T[j][:, last, 0].mean(axis=0)
        out.append(0.5 * (T.max() - T.min()))
    return np.array(out)


@pytest.fixture(scope="module")
def sine_runs(deep):
    sup = [{"kind": "temperature", "selection": "F5", "value": AMP, "curve": {"shape": "sine", "frequency": 1 / PERIOD}}]
    return {th: run(transient_heat, project("transient_heat", sup, {"Wave": []}, sine_wall(th)), deep) for th in (0.5, 0.0)}


def test_sine_surface_temperature_decays_like_the_semi_infinite_solid(deep, sine_runs):
    r = sine_runs[0.5]
    assert r.info["time_curves"]["prescribed_temperatures"] == 1
    z0 = np.isclose(deep.nodes[:, 2], 0.0)
    t = r.times
    assert np.allclose(r.T[z0, :, 0], AMP * np.sin(OMEGA * t)[None, :], atol=1e-9)    # the face follows value * a(t)
    depths = np.array([0.0, 0.5, 1.0, 2.0]) * DELTA
    depths = np.round(depths / 0.25) * 0.25                                            # on the nodes (spacing 0.25 mm)
    amp = amplitudes(r, deep, depths)
    exact = AMP * np.exp(-depths / DELTA)
    assert np.abs(amp - exact).max() < 0.03 * AMP, (amp, exact)
    assert np.abs(amp[1:] / exact[1:] - 1).max() < 0.05


def test_implicit_and_explicit_agree_on_the_sine_wall(deep, sine_runs):
    """Explicit: forward Euler on sub-steps, the boundary temperature at each sub-step start; the lumped capacity next to
    the prescribed face gives the largest difference (1.2 % of the amplitude)."""
    ri, re = sine_runs[0.5], sine_runs[0.0]
    assert re.info["substeps"] > 1
    assert np.abs(re.T - ri.T).max() < 0.02 * AMP
    depths = np.round(np.array([0.5, 1.0, 2.0]) * DELTA / 0.25) * 0.25
    assert np.abs(amplitudes(re, deep, depths) / (AMP * np.exp(-depths / DELTA)) - 1).max() < 0.05


def test_stiff_convection_with_an_ambient_curve_is_the_prescribed_temperature(deep, sine_runs):
    curve = {"shape": "sine", "frequency": 1 / PERIOD}
    sup = [{"kind": "convection", "selection": "F5", "h": 1e8, "ambient": AMP, "curve": curve}]
    st = sine_wall(1.0, periods=2)
    st["frames"] = 20
    r = run(transient_heat, project("transient_heat", sup, {"Wave": []}, st), deep)
    ref = run(transient_heat, project("transient_heat", [{"kind": "temperature", "selection": "F5", "value": AMP, "curve": curve}],
                                      {"Wave": []}, st), deep)
    assert r.info["time_curves"]["convection_ambients"] == 1
    assert np.abs(r.T - ref.T).max() < 0.01 * AMP


def test_an_ambient_curve_that_reaches_its_value_after_one_step_equals_the_constant_ambient(slab):
    """Backward Euler takes the ambient of t_{n+1} only (convection: the load; radiation: f_r(T_{n+1})): a table 0 -> 1
    over the first step gives the constant result. Not so a prescribed temperature: its jump 0 -> value over the first
    step loads the free nodes by the capacity coupling M_fc (g_1 - g_0) / dt (here 80 -> the prescribed start)."""
    dt = 0.05
    st = {"end_time": 1.0, "dt": dt, "theta": 1.0, "frames": 4, "initial_temperature": 20.0}
    jump = {"points": [[0, 0.0], [dt, 1.0]]}
    conv = {"kind": "convection", "selection": "F5", "h": 500.0, "ambient": 300.0}
    radi = {"kind": "radiation", "selection": "F5", "emissivity": 0.8, "ambient": 600.0}
    temp = {"kind": "temperature", "selection": "F6", "value": 80.0}
    r0 = run(transient_heat, project("transient_heat", [conv, radi, temp], {"C": []}, st), slab)
    r1 = run(transient_heat, project("transient_heat", [{**conv, "curve": jump}, {**radi, "curve": jump}, temp], {"C": []}, st), slab)
    assert r1.info["time_curves"]["radiation_ambients"] == 1
    assert np.abs(r1.T - r0.T).max() < 1e-9 * 600
    assert r1.heat["C"]["F5"] == pytest.approx(r0.heat["C"]["F5"], rel=1e-9)
    r2 = run(transient_heat, project("transient_heat", [conv, radi, {**temp, "curve": jump}], {"C": []}, st), slab)
    top = np.isclose(slab.nodes[:, 2], 20.0)
    assert r2.T[top, 0, 0].max() == 0.0 and np.allclose(r2.T[top, 1:, 0], 80.0)   # the prescribed face starts at factor 0
    assert 0 < np.abs(r2.T[:, -1] - r0.T[:, -1]).max() < 5.0


def test_radiation_ambient_below_absolute_zero_is_refused(slab):
    st = {"end_time": 0.2, "dt": 0.1, "theta": 1.0, "frames": 2, "initial_temperature": 20.0}
    radi = {"kind": "radiation", "selection": "F5", "emissivity": 0.8, "ambient": 100.0, "curve": {"points": [[0, 1], [0.2, -5]]}}
    with pytest.raises(ValueError, match="absolute zero"):
        run(transient_heat, project("transient_heat", [radi], {"C": []}, st), slab)


# ---------------------------------------------------------------- structural: temperature loads over time

L_BAR = 100.0
T1 = 4 * L_BAR / np.sqrt(E / RHO)                                    # first axial period of the free rod, ~77 us


@pytest.fixture(scope="module")
def bar():
    return box_mesh((2, 2, L_BAR), (1, 1, 20))


@pytest.mark.parametrize("mod", [transient, explicit_dynamics])
def test_a_slow_temperature_ramp_gives_the_static_thermal_solution(bar, mod):
    dT = 100.0
    hot = {"kind": "uniform_temperature", "T": 20 + dT}
    st = {"end_time": 25 * T1, "dt": T1 / 20, "frames": 5}
    ref = run(static, project("static", SYM, {"Hot": [hot]}), bar).U[:, :, 0]
    name = mod.__name__.split(".")[-1]
    r = run(mod, project(name, SYM, {"Hot": [{**hot, "curve": {"shape": "ramp", "duration": 20 * T1}}]}, st), bar)
    peak = ALPHA * dT * L_BAR
    assert np.abs(r.U[:, :, -1, 0] - ref).max() < 0.01 * peak
    assert r.umax[:, 0].max() < 1.01 * peak                                      # no dynamic overshoot
    assert np.abs(r.U[:, :, 0, 0]).max() == 0.0


def test_stresses_take_the_thermal_strain_of_each_frame(bar):
    dT = 100.0
    held = SYM + [{"kind": "displacement", "selection": "F6", "uz": 0}]
    st = {"end_time": 25 * T1, "dt": T1 / 20, "frames": 5}
    r = run(transient, project("transient", held, {"Hot": [{"kind": "uniform_temperature", "T": 20 + dT,
                                                            "curve": {"shape": "ramp", "duration": 20 * T1}}]}, st), bar)
    s = E * ALPHA * dT
    assert np.abs(r.vm[:, 0, 0]).max() < 1e-9 * s                                 # factor 0 at t = 0: no strain, no stress
    assert np.abs(r.vm[:, -1, 0] - s).max() < 0.01 * s


@pytest.mark.parametrize("mod", [transient, explicit_dynamics])
def test_frame_and_probe_stresses_take_the_temperature_of_the_same_time(bar, mod):
    from feab.kernel.recovery import recover, von_mises
    dT = 100.0
    held = SYM + [{"kind": "displacement", "selection": "F6", "uz": 0}]
    st = {"end_time": 4 * T1, "dt": T1 / 20, "frames": 4}
    name = mod.__name__.split(".")[-1]
    p = project(name, held, {"Hot": [{"kind": "uniform_temperature", "T": 20 + dT,
                                       "curve": {"shape": "ramp", "duration": 4 * T1}}]}, st)
    node = int(np.argmin(np.linalg.norm(bar.nodes - [2.0, 2.0, 50.0], axis=1)))
    p.analyses[0].probes = [load_feature({"kind": "probe", "name": "P", "point": list(bar.nodes[node]), "location": "node",
                                          "quantities": ["von_mises"]}, "A.probes", "tool")]
    r = run(mod, p, bar)
    steps = np.rint(r.times / st["dt"]).astype(int)
    pv = r.probes["P"]["von_mises_MPa"][steps, 0]
    assert np.abs(pv - r.vm[node, :, 0]).max() < 1e-9 * E * ALPHA * dT          # one temperature per frame time
    n = len(bar.nodes)
    f = np.clip(r.times / (4 * T1), 0.0, 1.0)                                     # the ramp factor at the frame times
    alpha = np.full(1, ALPHA)
    dm = build(p, bar, p.analyses[0], mod.PHYSICS, None, {**mod.SETTINGS, **st})
    S, _ = recover(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, np.ascontiguousarray(r.U[:, :, :, 0].reshape(3 * n, -1)),
                   dm.arrays.get("alpha", alpha), np.full((n, len(f)), dT) * f[None, :])
    assert np.abs(von_mises(S) - r.vm[:, :, 0]).max() < 1e-9 * E * ALPHA * dT


def test_without_a_temperature_curve_the_result_is_unchanged(bar):
    st = {"end_time": T1, "dt": T1 / 50, "frames": 4}
    hot = {"kind": "uniform_temperature", "T": 120.0}
    r0 = run(transient, project("transient", SYM, {"Hot": [hot]}, st), bar)
    r1 = run(transient, project("transient", SYM, {"Hot": [{**hot, "curve": {"points": [[0, 1]]}}]}, st), bar)
    assert r0.info["load_curves"] == 0 and r1.info["load_curves"] == 1
    assert np.array_equal(r0.U, r1.U) and np.array_equal(r0.vm, r1.vm)


@pytest.fixture(scope="module")
def heated(bar):
    """Transient heat of the bar: 20 degC at z = 0, a heat flux into z = L, 20 s, frames every 2.5 s."""
    p = project("transient_heat", [{"kind": "temperature", "selection": "F5", "value": 20.0}],
                {"Heat": [{"kind": "heat_flux", "selection": "F6", "q": 2e5}]},
                {"end_time": 20.0, "dt": 0.5, "frames": 8, "initial_temperature": 20.0})
    return run(transient_heat, p, bar)


def tip_expected(heat_res, bar, t):
    """alpha int (T(z, t) - 20) dz along an edge line of the bar (T linear between the heat frames)."""
    T = heat_res.temperature("Heat", t)
    line = np.nonzero(np.isclose(bar.nodes[:, 0], 0) & np.isclose(bar.nodes[:, 1], 0))[0]
    line = line[np.argsort(bar.nodes[line, 2])]
    return ALPHA * _trapz(T[line] - 20.0, bar.nodes[line, 2])


def test_follow_source_time_tracks_the_heat_history(bar, heated):
    """Implicit only: seconds of heat history against an explicit critical step of about 0.1 us."""
    field = {"kind": "temperature_field", "source": "Heat", "follow_source_time": True}
    st = {"end_time": 20.0, "dt": 0.25, "frames": 16}
    r = run(transient, project("transient", SYM, {"Hot": [field]}, st), bar, {"Heat": heated})
    assert r.info["temperature_histories"] == 1
    tip = np.nonzero(np.isclose(bar.nodes[:, 2], L_BAR))[0]
    end = tip_expected(heated, bar, 20.0)
    for k, t in enumerate(r.times):
        assert np.mean(r.U[tip, 2, k, 0]) == pytest.approx(tip_expected(heated, bar, t), abs=0.01 * end), t
    assert r.times[1] == pytest.approx(1.25)                                       # between two heat frames
    # the static analysis takes the end of the source
    rs = run(static, project("static", SYM, {"Hot": [field]}), bar, {"Heat": heated})
    assert np.array_equal(rs.U[:, :, 0], run(static, project("static", SYM, {"Hot": [{**field, "follow_source_time": False}]}),
                                             bar, {"Heat": heated}).U[:, :, 0])


def test_follow_source_time_excludes_a_curve_and_needs_a_history(bar):
    with pytest.raises(SchemaError):
        load_feature({"kind": "temperature_field", "source": "H", "follow_source_time": True, "curve": {"points": [[0, 1]]}})
    with pytest.raises(SchemaError):
        load_feature({"kind": "temperature_field", "source": "H", "follow_source_time": True, "time": 1.0})
    from feab.analyses import heat
    steady = run(heat, project("heat", [{"kind": "temperature", "selection": "F5", "value": 50.0}], {"S": []}), bar)
    with pytest.raises(ValueError, match="transient heat"):
        run(transient, project("transient", SYM, {"Hot": [{"kind": "temperature_field", "source": "Heat", "follow_source_time": True}]},
                               {"end_time": T1, "dt": T1 / 10}), bar, {"Heat": steady})


# ---------------------------------------------------------------- heat -> structure on a model with an opened weld root

def _welded(heat_type, top_T, struct_type, field, settings=None, heat_settings=None):
    """The wide T-joint of test_fe_weld_root with open roots; the heat analysis runs on the unsplit mesh."""
    from tests import test_fe_weld_root as wr
    p = wr.project(True, cases=())
    p.materials[0] = dc.replace(p.materials[0], rho=RHO, k=K, cp=CP, alpha=ALPHA)
    s = p.analyses[0]
    s.type, s.settings = struct_type, settings or {}
    s.cases = [LoadCase("Hot", [load_feature(field)])]
    h = Analysis(name="Heat", type=heat_type, settings=heat_settings or {},
                 supports=[load_feature({"kind": "temperature", "selection": "Base", "value": 20.0}),
                           load_feature({"kind": "temperature", "selection": "Top", "value": top_T})],
                 cases=[LoadCase("H", [])])
    p.analyses = [h, s]
    return p, wr.wide_t_joint()


def test_a_heat_result_maps_onto_the_nodes_of_an_opened_weld_root():
    from feab.analyses import heat
    p, m = _welded("heat", 120.0, "static", {"kind": "temperature_field", "source": "Heat"})
    hdm = build(p, m, p.analyses[0], "thermal")
    th = heat.solve(hdm)
    assert len(th.T) == len(m.nodes)
    dm = build(p, m, p.analyses[1], "structural", {"Heat": th})
    alias = dm.arrays["split_alias"]
    n = len(m.nodes)
    assert len(dm.nodes) == n + len(alias) and len(alias) > 0
    dT = dm.arrays["dT"][:, 0]
    assert np.array_equal(dT[n:], dT[alias]) and np.array_equal(dT[:n], th.temperature() - 20.0)
    r = static.solve(dm)
    assert np.isfinite(r.U).all() and r.equilibrium["Hot"] < 1e-9
    # uniform 120 degC through the link = uniform_temperature 120 degC on the split model
    p2, _ = _welded("heat", 120.0, "static", {"kind": "uniform_temperature", "T": 120.0})
    p2.analyses[0].supports[0] = load_feature({"kind": "temperature", "selection": "Base", "value": 120.0})
    p.analyses[0].supports[0] = load_feature({"kind": "temperature", "selection": "Base", "value": 120.0})
    th = heat.solve(build(p, m, p.analyses[0], "thermal"))
    U_link = static.solve(build(p, m, p.analyses[1], "structural", {"Heat": th})).U
    U_uni = static.solve(build(p2, m, p2.analyses[1], "structural")).U
    assert np.abs(U_link - U_uni).max() < 1e-9 * np.abs(U_uni).max()


def test_follow_source_time_maps_every_frame_onto_an_opened_weld_root():
    p, m = _welded("transient_heat", 120.0, "transient",
                   {"kind": "temperature_field", "source": "Heat", "follow_source_time": True},
                   {"end_time": 1e-5, "dt": 1e-6, "frames": 2}, {"end_time": 2.0, "dt": 0.5, "frames": 4, "initial_temperature": 20.0})
    th = transient_heat.solve(build(p, m, p.analyses[0], "thermal", None, {**transient_heat.SETTINGS, **p.analyses[0].settings}))
    dm = build(p, m, p.analyses[1], "structural", {"Heat": th}, {**transient.SETTINGS, **p.analyses[1].settings})
    fr, alias, n = dm.arrays["dT_follow0"], dm.arrays["split_alias"], len(m.nodes)
    assert fr.shape == (len(dm.nodes), len(th.times))
    assert np.array_equal(fr[n:], fr[alias]) and np.array_equal(fr[:n], th.T[:, :, 0] - 20.0)
    r = transient.solve(dm)
    assert np.isfinite(r.U).all() and r.info["temperature_histories"] == 1
