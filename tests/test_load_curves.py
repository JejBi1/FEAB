"""Load-time curves and the base acceleration history of the structural time integrations (transient, explicit_dynamics).

The bar of test_dynamics (2 x 2 x 100 mm, symmetry supports at the root = a free 1D rod, axial period T1 = 4 L / c):
a slow ramp gives the static solution, a step without a curve is the former behaviour bit for bit, a half-sine pulse
follows the closed-form modal series of the continuum rod, a ramped constant base acceleration gives the static
inertia solution, and the implicit and explicit schemes agree on a pulse.
"""
import numpy as np
import pytest

from feab.analyses import explicit_dynamics, static, transient
from feab.analyses._dynamics import SettingsError, curve_factor
from feab.model import SchemaError, load_feature
from feab.post import TransientResults
from tests.helpers import box_mesh
from tests.test_dynamics import E, PULL, RHO, SYM, project, run

L, AREA, F0 = 100.0, 4.0, 400.0
C = np.sqrt(E / RHO)
T1 = 4 * L / C                                                     # first axial period of the fixed-free rod, ~77 us
U_ST = F0 * L / (E * AREA)


def pull(curve=None):
    f = {"kind": "force", "selection": "F6", "F": [0, 0, F0]}
    return {"Pull": [{**f, "curve": curve}] if curve is not None else [f]}


@pytest.fixture(scope="module")
def bar():
    return box_mesh((2, 2, L), (1, 1, 20))


@pytest.fixture(scope="module")
def u_static(bar):
    return run(static, project("static", SYM, PULL), bar).U[:, :, 0]


def tip(bar):
    return np.nonzero(np.isclose(bar.nodes[:, 2], L))[0]


def half_sine_series(t, td, modes=200):
    """Tip displacement of the continuum rod under a tip force F0 sin(pi t / td), 0 <= t <= td (undamped, from rest):
    sum over the modes of the static share 8 / ((2j - 1)^2 pi^2) times the unit half-sine response D_j(t)."""
    out = np.zeros_like(t)
    wp = np.pi / td
    for j in range(1, modes + 1):
        w = (2 * j - 1) * np.pi * C / (2 * L)
        r = wp / w
        share = 8 / ((2 * j - 1) ** 2 * np.pi ** 2)
        tf = np.minimum(t, td)
        D = (np.sin(wp * tf) - r * np.sin(w * tf)) / (1 - r * r)               # forced phase
        Dd = (wp * np.cos(wp * td) - r * w * np.cos(w * td)) / (1 - r * r)
        Dtd = (np.sin(wp * td) - r * np.sin(w * td)) / (1 - r * r)
        s = t - td
        D = np.where(t <= td, D, Dtd * np.cos(w * s) + Dd / w * np.sin(w * s))   # free vibration after the pulse
        out += share * D
    return U_ST * out


def test_curve_shapes():
    assert curve_factor({"shape": "table", "points": [[0, 0], [1, 2], [3, 0]]}, 0.5) == pytest.approx(1.0)
    assert curve_factor({"shape": "table", "points": [[1, 2], [3, 0]]}, 0.0) == 2.0           # end values hold
    assert curve_factor({"shape": "table", "points": [[1, 2], [3, 0]]}, 9.0) == 0.0
    ramp = {"shape": "ramp", "start": 1.0, "duration": 2.0}
    assert [curve_factor(ramp, t) for t in (0.0, 2.0, 5.0)] == [0.0, 0.5, 1.0]
    hs = {"shape": "half_sine", "start": 0.0, "duration": 2.0}
    assert [curve_factor(hs, t) for t in (-1.0, 1.0, 2.5)] == pytest.approx([0.0, 1.0, 0.0])
    sine = {"shape": "sine", "start": 0.0, "duration": 0.0, "frequency": 2.0}
    assert curve_factor(sine, 0.125) == pytest.approx(1.0) and curve_factor(sine, 100.125) == pytest.approx(1.0)
    assert curve_factor({**sine, "duration": 1.0}, 1.125) == 0.0


def test_curve_schema_is_checked():
    base = {"kind": "force", "selection": "F6", "F": [0, 0, 1]}
    for bad in ({"points": []}, {"points": [[0, 0], [0, 1]]}, {"shape": "ramp"}, {"shape": "sine", "duration": 1.0},
                {"shape": "ramp", "duration": 1.0, "points": [[0, 1]]}, {"shape": "steps", "points": [[0, 1]]}):
        with pytest.raises(SchemaError):
            load_feature({**base, "curve": bad})
    with pytest.raises(SchemaError):
        load_feature({"kind": "base_acceleration_history", "direction": [0, 0, 1]})
    with pytest.raises(SchemaError):
        load_feature({"kind": "base_acceleration_history", "direction": [0, 0, 0], "table": [[0, 1]]})


def test_without_a_curve_the_step_is_unchanged_and_a_constant_curve_is_the_same(bar, tmp_path):
    st = {"end_time": T1, "dt": T1 / 100, "frames": 5}
    for mod in (transient, explicit_dynamics):
        name = mod.__name__.split(".")[-1]
        r0 = run(mod, project(name, SYM, pull(), st), bar)
        r1 = run(mod, project(name, SYM, pull({"points": [[0, 1]]}), st), bar)
        assert r0.info["load_curves"] == 0 and r1.info["load_curves"] == 1
        assert np.array_equal(r0.U, r1.U), name                                     # the curve path reproduces the step
        assert np.array_equal(r0.umax, r1.umax), name
        scale = F0 * 2 * U_ST
        assert np.abs(r0.energy - r1.energy).max() < 1e-9 * scale, name            # work integrated instead of F u
        assert r0.accel_g is not None and r0.accel_g.shape == r0.U.shape
        r0.save(tmp_path / f"{name}.npz")
        back = TransientResults.load(tmp_path / f"{name}.npz")
        assert np.array_equal(back.accel_g, r0.accel_g)
        assert r0.summary()["cases"]["Pull"]["max_acceleration_g"] > 0


def test_static_analyses_use_the_load_at_factor_one(bar, u_static):
    r = run(static, project("static", SYM, pull({"shape": "ramp", "duration": 1.0})), bar)
    assert np.array_equal(r.U[:, :, 0], u_static)


def test_slow_ramp_gives_the_static_solution_without_overshoot(bar, u_static):
    st = {"end_time": 25 * T1, "dt": T1 / 20, "frames": 5}
    r = run(transient, project("transient", SYM, pull({"shape": "ramp", "duration": 20 * T1}), st), bar)
    peak = np.abs(u_static).max()
    assert r.umax[:, 0].max() < 1.01 * peak                                            # no dynamic overshoot
    assert np.abs(r.U[:, :, -1, 0] - u_static).max() < 0.01 * peak


@pytest.fixture(scope="module")
def pulse(bar):
    """Half-sine tip force of length T1 (the rod's first period), implicit and explicit, 1.5 T1 of history."""
    st = {"end_time": 1.5 * T1, "dt": T1 / 200, "frames": 6}
    curve = {"shape": "half_sine", "duration": T1}
    return {mod: run(mod, project(mod.__name__.split(".")[-1], SYM, pull(curve), st), bar) for mod in (transient, explicit_dynamics)}


def test_half_sine_pulse_against_the_closed_form_modal_series(bar, pulse):
    r = pulse[transient]
    t = np.linspace(0, 1.5 * T1, 6001)
    ref = half_sine_series(t, T1)
    first = np.abs(half_sine_series(t, T1, modes=1)).max()
    assert r.umax[:, 0].max() == pytest.approx(np.abs(ref).max(), rel=0.02)
    assert 0.85 < first / np.abs(ref).max() < 0.95                                    # the first mode carries ~89 % of the peak
    j = tip(bar)
    for k, tk in enumerate(r.times):                                                  # the tip history at the frames
        assert np.mean(r.U[j, 2, k, 0]) == pytest.approx(half_sine_series(np.array([tk]), T1)[0], abs=0.02 * np.abs(ref).max())


def test_implicit_and_explicit_agree_on_a_pulse(pulse):
    # displacements only: the tip acceleration of a rod under a tip force has equal shares from every mode (share_j
    # omega_j^2 = const), so it is set by the mesh modes, where the consistent and the lumped mass differ (~20 %)
    ri, re = pulse[transient], pulse[explicit_dynamics]
    peak = ri.umax[:, 0].max()
    assert np.abs(re.umax[:, 0] - ri.umax[:, 0]).max() < 0.03 * peak


@pytest.mark.parametrize("mod", [transient, explicit_dynamics])
def test_ramped_constant_base_acceleration_gives_the_static_inertia_solution(bar, mod):
    a0 = 100.0                                                                         # g, base accelerating in +z
    name = mod.__name__.split(".")[-1]
    base = {"kind": "base_acceleration_history", "direction": [0, 0, 1], "g": a0,
            "curve": {"shape": "ramp", "duration": 20 * T1}}
    st = {"end_time": 25 * T1, "dt": T1 / 20, "frames": 5}
    r = run(mod, project(name, SYM, {"Base": [base]}, st), bar)
    ref = run(static, project("static", SYM, {"Inertia": [{"kind": "acceleration", "a": [0, 0, -a0 * 9810]}]}), bar).U[:, 2, 0]
    j = tip(bar)
    exact = -RHO * a0 * 9810 * L ** 2 / (2 * E)                                       # rod under its own inertia
    assert np.mean(r.U[j, 2, -1, 0]) == pytest.approx(exact, rel=0.01)
    assert np.abs(r.U[:, 2, -1, 0] - ref).max() < 0.01 * abs(exact)
    assert r.umax[:, 0].max() < 1.01 * abs(exact)                                     # no dynamic overshoot
    acc = r.accel_g[:, :, -1, 0]                                                       # absolute = base once settled
    assert np.abs(acc[:, 2] - a0).max() < 0.02 * a0
    assert np.abs(r.accel_g[:, 2, 0, 0]).max() == 0.0                                  # the ramp starts at zero


def test_a_response_excitation_is_refused_by_the_time_integration(bar):
    sine = {"kind": "sine_base", "direction": [0, 0, 1], "g": 1.0}
    with pytest.raises(SettingsError, match="response analysis"):
        run(transient, project("transient", SYM, {"S": [sine]}, {"end_time": T1, "dt": T1 / 10}), bar)
