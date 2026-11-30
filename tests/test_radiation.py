"""Radiation to the ambient in heat analyses (structured meshes, no Gmsh): 1D conduction + radiation balance, radiation +
convection, energy balance, lumped radiative cooling against the closed form, explicit = implicit."""
import math

import numpy as np
import pytest
from scipy.optimize import brentq

from feab.analyses import heat, transient_heat
from feab.discrete import ABS_ZERO, DiscretizationError, build
from feab.model import Analysis, LoadCase, Project, SchemaError, Selection, load_feature
from tests.helpers import box_mesh

SIGMA = 5.670374419e-8          # W/(m^2 K^4), CODATA 2018
RHO, CP = 7.85e-9, 460.0


def project(type_, supports, cases, settings=None, k=50.0):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": 210000.0, "rho": %r, "k": %r, "cp": %r, "alpha": 1.2e-05}]}'
                          % (RHO, k, CP))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    p.analyses = [Analysis(name="A", type=type_, supports=[load_feature(s) for s in supports],
                           cases=[LoadCase(name=n, loads=[load_feature(x) for x in ls]) for n, ls in cases.items()],
                           settings=settings or {})]
    return p


def run(mod, p, mesh):
    dm = build(p, mesh, p.analyses[0], mod.PHYSICS, None, {**mod.SETTINGS, **p.analyses[0].settings})
    return mod.solve(dm)


def rad(sel, eps, amb):
    return {"kind": "radiation", "selection": sel, "emissivity": eps, "ambient": amb}


def test_plate_radiating_from_one_face_matches_the_1d_balance():
    L, k, T1, eps, Ta = 40.0, 50.0, 500.0, 0.8, 20.0
    m = box_mesh((10, 10, L), (2, 2, 8))
    p = project("heat", [{"kind": "temperature", "selection": "F5", "value": T1}, rad("F6", eps, Ta)], {"C": []}, k=k)
    r = run(heat, p, m)
    K = ABS_ZERO
    Ts = brentq(lambda x: k * (T1 - x) / (L * 1e-3) - eps * SIGMA * ((x + K) ** 4 - (Ta + K) ** 4), Ta, T1, xtol=1e-14)
    q = k * (T1 - Ts) / (L * 1e-3)
    T = r.temperature("C")
    assert np.abs(T - (T1 + (Ts - T1) * m.nodes[:, 2] / L)).max() < 1e-6 * (T1 - Ts)
    A = 1e-4
    assert r.heat["C"]["F6"] == pytest.approx(-q * A, rel=1e-6)
    assert r.heat["C"]["F5"] == pytest.approx(q * A, rel=1e-6)
    assert r.balance["C"] < 1e-9
    nl = r.info["nonlinear"]
    assert 2 <= nl["iterations"]["C"] <= 12 and nl["relative_residual"]["C"] <= heat.NEWTON_TOL


def test_radiation_and_convection_on_one_face():
    L, k, T1, eps, Ta_r, h, Ta_c = 20.0, 15.0, 400.0, 0.6, 100.0, 25.0, 30.0
    m = box_mesh((10, 10, L), (2, 2, 6))
    p = project("heat", [{"kind": "temperature", "selection": "F5", "value": T1}, rad("F6", eps, Ta_r),
                         {"kind": "convection", "selection": "F6", "h": h, "ambient": Ta_c}], {"C": []}, k=k)
    r = run(heat, p, m)
    K = ABS_ZERO

    def bal(x):
        return k * (T1 - x) / (L * 1e-3) - h * (x - Ta_c) - eps * SIGMA * ((x + K) ** 4 - (Ta_r + K) ** 4)
    Ts = brentq(bal, Ta_c, T1, xtol=1e-14)
    top = m.nodes[:, 2] == L
    assert r.temperature()[top] == pytest.approx(Ts, rel=1e-6)
    # the face heat splits into the convection and the radiation part (both labelled by the selection F6)
    q = k * (T1 - Ts) / (L * 1e-3)
    assert r.heat["C"]["F6"] == pytest.approx(-q * 1e-4, rel=1e-6)
    assert r.balance["C"] < 1e-9


def test_energy_balance_with_radiation_only_level():
    """Heat generation, radiation on two faces, no prescribed temperature and no convection: radiation alone gives the level."""
    P = 3.0
    m = box_mesh((10, 20, 30), (2, 2, 3))
    p = project("heat", [rad("F5", 0.9, 20.0), rad("F2", 0.4, 200.0)], {"Q": [{"kind": "heat_generation", "P": P}],
                                                                             "Q2": [{"kind": "heat_generation", "P": 2 * P}]})
    r = run(heat, p, m)
    for case, PP in (("Q", P), ("Q2", 2 * P)):
        hh = r.heat[case]
        assert hh["F5"] + hh["F2"] == pytest.approx(-PP, rel=1e-9)
        assert r.balance[case] < 1e-9
    # nonlinear: the cases do not superpose (twice the power is less than twice the rise)
    assert r.temperature("Q2").mean() - 20 < 2 * (r.temperature("Q").mean() - 20)


def test_emissivity_out_of_range_is_refused():
    with pytest.raises(SchemaError, match="emissivity"):
        project("heat", [{"kind": "temperature", "selection": "F5", "value": 20}, rad("F6", 1.5, 20.0)], {"C": []})
    m = box_mesh((1, 1, 1), (1, 1, 1))
    p = project("heat", [rad("F6", 0.0, 20.0)], {"C": []})                  # eps 0 = no condition: the level is undefined
    with pytest.raises(DiscretizationError, match="radiation"):
        run(heat, p, m)


def _lumped_time(T, T0, c, a):
    """Time to cool from T0 to T [K] for dT/dt = -c (T^4 - a^4): (1/c) (G(T0) - G(T))."""
    def G(x):
        return math.log((x - a) / (x + a)) / (4 * a ** 3) - math.atan(x / a) / (2 * a ** 3)
    return (G(T0) - G(T)) / c


def _cooling(theta, end, dt, frames):
    eps, T0, Ta, th = 0.9, 800.0, 20.0, 1.0
    m = box_mesh((10, 10, th), (2, 2, 1))
    p = project("transient_heat", [rad("F6", eps, Ta)], {"Cool": []},
                {"end_time": end, "dt": dt, "theta": theta, "frames": frames, "initial_temperature": T0}, k=400.0)
    r = run(transient_heat, p, m)
    c = eps * SIGMA * (1.0 / (th * 1e-3)) / (RHO * 1e12 * CP)               # A/V = 1/thickness; rho t/mm^3 -> kg/m^3
    return r, c, T0 + ABS_ZERO, Ta + ABS_ZERO


@pytest.mark.parametrize("theta, dt", [(1.0, 0.1), (0.5, 0.25)])
def test_lumped_radiative_cooling_against_the_closed_form(theta, dt):
    r, c, T0, a = _cooling(theta, 60.0, dt, 6)
    for j, t in enumerate(r.times[1:], 1):
        Tm = r.T[:, j, 0].mean() + ABS_ZERO
        exact = brentq(lambda x: _lumped_time(x, T0, c, a) - t, a + 1e-6, T0)
        assert abs((T0 - Tm) / (T0 - exact) - 1) < 1e-2, (t, Tm, exact)
        assert np.ptp(r.T[:, j, 0]) < 0.5                                     # high conductivity: uniform (lumped) plate
    assert r.info["nonlinear"]["max_iterations_per_step"] <= 6


def test_explicit_radiative_cooling_agrees_with_implicit():
    ri, _, T0, _ = _cooling(0.5, 4.0, 0.02, 4)
    re, _, _, _ = _cooling(0.0, 4.0, 0.02, 4)
    assert "explicit" in re.info["method"] and re.info["substeps"] >= 1 and re.info["radiation_bound_per_K3"] > 0
    drop = T0 - (ri.T[:, -1, 0].mean() + ABS_ZERO)
    assert drop > 30
    # mean temperature (the stored heat) to 0.1 % of the drop; nodes to 1 % (the lumped capacity spreads the face cooling)
    assert np.abs(re.T[:, 1:, 0].mean(axis=0) - ri.T[:, 1:, 0].mean(axis=0)).max() < 1e-3 * drop
    assert np.abs(re.T[:, 1:, 0] - ri.T[:, 1:, 0]).max() < 1e-2 * drop
