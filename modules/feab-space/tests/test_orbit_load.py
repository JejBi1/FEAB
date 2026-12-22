"""Orbital heating (`orbit_load`, feab_space/orbit_heat.py) against closed forms: the view factor of a sphere, albedo under the
Sun, the time mean of a steady analysis, the periodic table in transient_heat. Synthetic meshes, no Gmsh."""
import numpy as np
import pytest

from feab.analyses import heat, transient_heat
from feab.analyses._dynamics import curve_factor
from feab.discrete import build
from feab.model import SchemaError, load_feature
from feab_plugins.common import Curve, curve_json
from feab_space import orbit_heat as orbit
from tests.helpers import box_mesh
from tests.test_shell_heat import plates, project

R, S = 6378.137, 1361.0
AREA = 200e-6                                                    # m^2 of the plate 20 x 10 mm
SPACE = {"kind": "radiation", "selection": "F1", "emissivity": 0.8, "ambient": -270.15, "side": "both"}


def point(t=0.0, sun=(0, 0, -1), planet=(0, 0, 1), d=2 * R, lit=1.0):
    return {"time": t, "to_sun": list(sun), "to_planet": list(planet), "distance": d, "sunlit": lit}


def load(points, **kw):
    return {"kind": "orbit_load", "selections": ["F1"], "absorptivity": [0.5], "emissivity": [0.8], "points": points, **kw}


def discrete(points, type_="heat", mod=heat, settings=None, supports=(SPACE,), mesh=None, **kw):
    p = project(type_, list(supports), [load(points, **kw)], settings=settings or {})
    return build(p, mesh or plates((20.0, 10.0, 4, 2, (0, 0, 0))), p.analyses[0], mod.PHYSICS, None, {**mod.SETTINGS, **(settings or {})})


@pytest.mark.parametrize("tilt", [0.0, 25.0, 50.0])
def test_view_factor_of_the_planet(tilt):
    """A plate that sees the whole planet: F = (R/d)^2 cos(tilt); eps F q A."""
    a = np.radians(tilt)
    dm = discrete([point(planet=(np.sin(a), 0, np.cos(a)), lit=0.0)], albedo=0.0)
    row = dm.info["orbit"][0]
    assert row["planet_infrared_W"][0] == pytest.approx(0.8 * 237.0 * AREA * 0.25 * np.cos(a), rel=1e-9)
    assert row["sun_W"] == [0.0] and dm.F.sum() == pytest.approx(row["planet_infrared_W"][0] * 1000, rel=1e-12)


def test_a_plate_on_the_edge_sees_half_the_disc():
    """Plate parallel to the line to the planet: F = (2/pi)(asin(k) - k sqrt(1 - k^2)) / 2, k = R/d (Howell, sphere below a plate)."""
    k = 0.5
    F = (np.arcsin(k) - k * np.sqrt(1 - k * k)) / np.pi
    dm = discrete([point(planet=(1, 0, 0), lit=0.0)], albedo=0.0, rings=8)
    assert dm.info["orbit"][0]["planet_infrared_W"][0] == pytest.approx(0.8 * 237.0 * AREA * F, rel=0.02)


def test_albedo_and_the_day_side():
    """Far above the subsolar point the planet reflects a S F mean(mu), mean(mu) = 2/3 (Lambert sphere at full phase); at the
    opposite side nothing; the emission of a body without heat storage has the same shape."""
    far = 200 * R
    p = [point(sun=(0, 0, -1), d=far), point(1.0, sun=(0, 0, 1), d=far)]
    row = discrete(p, planet_infrared=0.0, planet_infrared_day=1000.0, rings=8).info["orbit"][0]
    F = 200.0 ** -2
    assert row["albedo_W"][0] == pytest.approx(0.5 * 0.3 * S * AREA * F * 2 / 3, rel=0.01) and row["albedo_W"][1] == 0.0
    assert row["planet_infrared_W"][0] == pytest.approx(0.8 * 1000.0 * AREA * F * 2 / 3, rel=0.01)
    assert row["sun_W"] == [0.0, pytest.approx(0.5 * S * AREA)]             # the back of the plate; its front


def test_shadow_of_the_model():
    """A second plate above hides the planet and the Sun."""
    mesh = plates((20.0, 10.0, 4, 2, (0, 0, 0)), (400.0, 400.0, 2, 2, (-190, -195, 1.0)))
    p = [point(sun=(0, 0, 1))]
    dark = discrete(p, mesh=mesh).info["orbit"][0]
    free = discrete(p, mesh=mesh, shadows=False).info["orbit"][0]
    assert dark["sun_W"] == [0.0] and dark["planet_infrared_W"][0] < 0.01 * free["planet_infrared_W"][0]
    assert free["sun_W"][0] == pytest.approx(0.5 * S * AREA)


def test_the_steady_analysis_takes_the_time_mean():
    """Sunlit from 100 s to 400 s of 600 s with linear edges of 100 s: mean = 400 / 600; eps sigma T^4 on both sides."""
    t = [(0.0, 0.0), (100.0, 0.0), (200.0, 1.0), (500.0, 1.0), (600.0, 0.0)]
    dm = discrete([point(a, sun=(0, 0, 1), lit=b) for a, b in t], albedo=0.0, planet_infrared=0.0, period=600.0)
    assert dm.F.sum() == pytest.approx(0.5 * S * AREA * 400 / 600 * 1000, rel=1e-12)
    assert dm.info["orbit"][0]["mean_W"]["sun"] == pytest.approx(0.5 * S * AREA * 400 / 600)
    T = (0.5 * S * 400 / 600 / (2 * 0.8 * 5.670374419e-8)) ** 0.25 - 273.15
    assert np.allclose(heat.solve(dm).T, T, atol=1e-6)


def test_hat_tables_repeat():
    w, tables = orbit.hat_tables(np.array([0.0, 1.0, 4.0]))
    c = [curve_json(Curve(points=p, period=4.0)) for p in tables]
    f = np.array([2.0, 5.0, 2.0])
    at = lambda t: sum(w[j] * f[j] * curve_factor(c[j], t) for j in range(3))      # noqa: E731
    assert at(0.5) == pytest.approx(3.5) and at(8.5) == pytest.approx(3.5) and at(6.5) == pytest.approx(3.5)
    assert w @ f == pytest.approx((3.5 * 1 + 3.5 * 3) / 4)


def test_a_repeated_table_of_a_curve():
    """The period is a field of every load-time curve; the CalculiX amplitude holds all its periods and the jump between them."""
    from feab.analyses.nonlinear_dynamic import amplitude_table
    c = {"shape": "table", "points": [[0.0, 0.0], [2.0, 1.0]], "period": 2.0}
    t = amplitude_table(c, 5.0)
    for x in (0.7, 1.9, 2.5, 3.9, 4.5):
        assert np.interp(x, t[:, 0], t[:, 1]) == pytest.approx(curve_factor(c, x), abs=1e-6)
    flux = {"kind": "heat_flux", "selection": "F1", "q": 1.0}
    assert load_feature({**flux, "curve": c}).curve.period == 2.0
    for bad, text in (({**c, "period": 1.0}, "between 0 and the period"), ({"shape": "ramp", "duration": 1.0, "period": 2.0}, "period belongs")):
        with pytest.raises(SchemaError, match=text):
            load_feature({**flux, "curve": bad})


def test_transient_heat_follows_two_revolutions():
    """A thin plate on an orbit against the ODE of one temperature: rho cp t dT/dt = q(t) - 2 eps sigma T^4."""
    from scipy.integrate import solve_ivp
    period = 600.0
    t = [(0.0, 1.0), (290.0, 1.0), (310.0, 0.0), (590.0, 0.0), (600.0, 1.0)]
    settings = {"end_time": 1200.0, "dt": 5.0, "theta": 0.5, "frames": 24.0, "initial_temperature": 0.0}
    dm = discrete([point(a, sun=(0, 0, 1), lit=b) for a, b in t], "transient_heat", transient_heat, settings, period=period)
    r = transient_heat.solve(dm)
    q0 = 0.8 * 237.0 * 0.25
    q = lambda s: q0 + 0.5 * S * np.interp(s % period, [a for a, _ in t], [b for _, b in t])      # noqa: E731
    C = 7850.0 * 460.0 * 0.002
    ode = solve_ivp(lambda s, y: (q(s) - 2 * 0.8 * 5.670374419e-8 * (y + 273.15) ** 4) / C, (0, 1200), [0.0], max_step=1.0, rtol=1e-9)
    ref = np.interp(r.times, ode.t, ode.y[0])
    assert np.ptp(ref) > 10 and np.abs(r.T[:, :, 0] - ref).max() < 0.05


def test_refusals():
    mesh = box_mesh()
    assert len(mesh.tris)
    for kw, text in (({"points": []}, "at least one"), ({"points": [point(d=R / 2)]}, "inside the planet"),
                     ({"points": [point(1.0), point(1.0)]}, "increase"), ({"points": [point(), point(5.0)], "period": 6.0}, "period"),
                     ({"points": [point(sun=(0, 0, 0))]}, "zero"), ({"points": [point()], "emissivity": [0.1, 0.2]}, "emissivity")):
        with pytest.raises(SchemaError, match=text):
            load_feature({**load([point()]), **kw})
