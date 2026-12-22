"""The GMAT module on made-up reports of a circular orbit: both text formats, the attitude convention, Sun, eclipse, the table
of the orbit load and the session commands. The reports imitate the format of a ReportFile; GMAT itself does not run here."""
from datetime import datetime, timedelta

import numpy as np
import pytest
from scipy.integrate import trapezoid
from scipy.spatial.transform import Rotation

from feab_space import gmat_orbit as O
from feab_space.gmat_reader import GmatError, read_report

RE, MU = 6378.137, 398600.4418
EPOCH = datetime(2026, 3, 20, 14, 46)                                      # the March equinox: the Sun on the +x axis of date
A = RE + 500.0
PERIOD = 2 * np.pi * np.sqrt(A ** 3 / MU)


def states(t, inclination=0.0):
    w, i = 2 * np.pi / PERIOD, np.radians(inclination)
    u = w * t
    P = np.column_stack([np.cos(u), np.sin(u) * np.cos(i), np.sin(u) * np.sin(i)])
    V = np.column_stack([-np.sin(u), np.cos(u) * np.cos(i), np.cos(u) * np.sin(i)])
    return A * P, A * w * V


def quaternions(x, v):
    """GMAT quaternions of a satellite with -z to the Earth and +x along the velocity: C(q) = rows of the body axes."""
    z = x / np.linalg.norm(x, axis=1, keepdims=True)
    y = np.cross(z, v / np.linalg.norm(v, axis=1, keepdims=True))
    C = np.stack([np.cross(y, z), y, z], axis=1)
    return Rotation.from_matrix(np.swapaxes(C, 1, 2)).as_quat()              # body -> inertial, active = the same four numbers


def report(path, end=1.2 * PERIOD, step=60.0, inclination=0.0, attitude=True, delimiter="", sat="Sat", extra=()):
    t = np.arange(0.0, end + step, step)
    x, v = states(t, inclination)
    q = quaternions(x, v)
    head = [f"{sat}.UTCGregorian", f"{sat}.ElapsedSecs", *(f"{sat}.EarthMJ2000Eq.{c}" for c in ("X", "Y", "Z", "VX", "VY", "VZ")),
            *((f"{sat}.Q{i}" for i in (1, 2, 3, 4)) if attitude else ())]
    rows = []
    for k in range(len(t)):
        date = (EPOCH + timedelta(seconds=float(t[k]))).strftime("%d %b %Y %H:%M:%S.%f")[:-3]
        rows.append([date, *(f"{c:.13g}" for c in (t[k], *x[k], *v[k], *(q[k] if attitude else ())))])
    rows[1:1] = list(extra)
    line = (lambda r: delimiter.join(r)) if delimiter else (lambda r: "".join(f"{c:<26s}" for c in r))
    path.write_text("\n".join(line(r) for r in [head, *rows]) + "\n")
    return path


@pytest.mark.parametrize("delimiter", ["", ",", ";", "\t"])
def test_formats(tmp_path, delimiter):
    r = read_report(report(tmp_path / "r.txt", delimiter=delimiter))
    assert r.spacecraft == "Sat" and list(r.states) == ["EarthMJ2000Eq"] and r.quaternion.shape == (len(r.time), 4)
    assert r.jd == pytest.approx(2461120.0 + (14 + 46 / 60 - 12) / 24, abs=1e-6)
    assert np.allclose(r.states["EarthMJ2000Eq"][:, :3], states(r.time)[0], rtol=1e-11)


def test_dates_do_not_depend_on_the_language_of_the_system(tmp_path):
    import locale
    before = locale.setlocale(locale.LC_TIME)
    f = report(tmp_path / "r.txt")
    try:
        for name in ("cs_CZ.UTF-8", "cs_CZ", "Czech_Czechia.1250"):
            try:
                locale.setlocale(locale.LC_TIME, name)
                break
            except locale.Error:
                continue
        assert read_report(f).jd == pytest.approx(2461120.1153, abs=1e-3)
    finally:
        locale.setlocale(locale.LC_TIME, before)


def test_modified_julian_dates_and_repeated_times(tmp_path):
    x, _ = states(np.array([0.0, 60.0, 60.0, 120.0, 180.0]))
    mjd = 21545.0 + np.array([0.0, 60.0, 60.0, 120.0, 180.0]) / 86400
    rows = [f"{m:.12f} " + " ".join(f"{c:.12g}" for c in p) for m, p in zip(mjd, x)]
    (tmp_path / "r.txt").write_text("Sat.A1ModJulian Sat.X Sat.Y Sat.Z\n" + "\n".join(rows))
    r = read_report(tmp_path / "r.txt")
    assert r.jd == pytest.approx(2451545.0) and np.allclose(r.time, [0, 60, 120, 180], atol=1e-3) and r.quaternion is None


def test_attitude_convention():
    """A body turned by +90 deg about z: the inertial x axis lies along its -y axis (Q4 = the scalar part)."""
    h = np.sqrt(0.5)
    C = O.inertial_to_body(np.array([[0, 0, h, h], [0, 0, 0, 2.0]]))
    assert np.allclose(C[0] @ [1, 0, 0], [0, -1, 0]) and np.allclose(C[1], np.eye(3))


def test_sun_direction():
    """The March equinox 2026: longitude 0 of date, -0.366 deg in J2000; the June solstice: +23.43 deg of declination."""
    jd = 2461120.0 + (14 + 46 / 60 - 12) / 24
    s = O.sun_vector(jd)[0]
    assert np.degrees(np.arctan2(s[1], s[0])) == pytest.approx(-0.366 * np.cos(np.radians(23.44)), abs=0.02)
    s = O.sun_vector(2461212.8)[0]                                            # 21 June 2026
    assert np.degrees(np.arcsin(s[2] / np.linalg.norm(s))) == pytest.approx(23.43, abs=0.02)


def test_visible_part_of_the_sun():
    d, r = O.AU, 100000.0
    b = np.arcsin(RE / r)
    a = np.arcsin(O.SUN_RADIUS / d)
    at = lambda c: O.sunlit(np.array([[d, 0, 0]]), np.array([[r * np.cos(c), r * np.sin(c), 0]]), RE)[0]      # noqa: E731
    assert at(0.0) == 0.0 and at(b + 2 * a) == 1.0 and at(b) == pytest.approx(0.5, abs=0.05) and at(np.pi) == 1.0
    far = O.sunlit(np.array([[d, 0, 0]]), np.array([[3e6, 0, 0]]), RE)[0]    # annular
    assert far == pytest.approx(1 - (np.arcsin(RE / 3e6) / a) ** 2)


def test_period_eclipse_and_attitude(tmp_path):
    o = O.Orbit(read_report(report(tmp_path / "r.txt")))
    assert o.revolution(0.0) == pytest.approx(PERIOD, rel=1e-6)
    s = o.summary(0.0, PERIOD)
    assert s["eclipse_fraction"] == pytest.approx(2 * np.arcsin(RE / A) / (2 * np.pi), rel=0.01)     # the shadow cylinder, beta = 0
    assert abs(s["beta_deg"]) < 0.5 and s["altitude_km"] == pytest.approx([500, 500], abs=0.01)
    assert s["sun_flux_W_m2"] == pytest.approx(1361 / 0.9961 ** 2, rel=2e-3)
    t = np.linspace(0, PERIOD, 50)
    assert np.allclose(o.model_axes(t, "file", None, None), o.model_axes(t, "nadir", [0, 0, -1], [1, 0, 0]), atol=1e-4)
    p = o.points(0.0, PERIOD, 24, "file", None, None)
    assert np.allclose([q["to_planet"] for q in p], [0, 0, -1], atol=1e-4) and p[0]["time"] == 0.0
    assert len(p) == 25 + 4 and trapezoid([1 - q["sunlit"] for q in p], [q["time"] for q in p]) / PERIOD == pytest.approx(s["eclipse_fraction"], rel=1e-3)
    p = o.points(0.0, PERIOD, 24, "sun", [0, 0, 1], [1, 0, 0])
    assert np.allclose([q["to_sun"] for q in p], [0, 0, 1], atol=1e-8)


def test_refusals(tmp_path):
    f = tmp_path / "r.txt"
    r = read_report(report(f, attitude=False))
    with pytest.raises(GmatError, match="Q1 ... Q4"):
        O.Orbit(r).points(0.0, PERIOD, 24, "file", None, None)
    with pytest.raises(GmatError, match="relative to the Moon"):
        O.Orbit(r, "Moon")
    with pytest.raises(GmatError, match="shorter step"):
        O.Orbit(read_report(report(f, step=600.0)))
    with pytest.raises(GmatError, match="no columns of 'X'"):
        read_report(f, "X")
    f.write_text("1 2 3\n4 5 6\n")
    with pytest.raises(GmatError, match="WriteHeaders"):
        read_report(f)
    f.write_text("Sat.ElapsedSecs Sat.X\n1 2\n3\n")
    with pytest.raises(GmatError, match="row 3"):
        read_report(f)


def test_session_commands(tmp_path):
    from feab.app import CommandError, Session
    s = Session(workdir=tmp_path, in_process=True)
    if "import_gmat" not in s.commands():
        pytest.skip("feab-space is not installed in this environment")
    f = str(report(tmp_path / "r.txt"))
    info = s.run("gmat_orbit", path=f)
    assert info["attitude"] and info["period_s"] == pytest.approx(PERIOD, rel=1e-6) and info["sun"] == "formula"
    s.run("add_selection", name="Out", faces=[1])
    s.run("add_analysis", name="H", type="transient_heat", end_time=2 * PERIOD, dt=30.0)
    args = {"analysis": "H", "case": "Hot", "path": f, "selections": ["Out"], "absorptivity": [0.3], "emissivity": [0.8]}
    out = s.run("import_gmat", **args, samples=12)
    ld = s.project_data().analysis("H").cases[0].loads
    assert out["points"] == len(ld[0].points) == 17 and ld[0].period == pytest.approx(PERIOD, rel=1e-6) and not out["warnings"]
    with pytest.raises(CommandError, match="already"):
        s.run("import_gmat", **args)
    out = s.run("import_gmat", **args, duration=1000.0, replace=True, attitude="nadir", planet_infrared=220.0)
    ld = s.project_data().analysis("H").cases[0].loads
    assert out["replaced"] == 1 and len(ld) == 1 and ld[0].period == 0.0 and ld[0].planet_infrared == 220.0
    with pytest.raises(CommandError, match="ends at"):
        s.run("import_gmat", **args, start=1e6, replace=True)
    s.run("add_analysis", name="S", type="static")
    with pytest.raises(CommandError, match="transient_heat"):
        s.run("import_gmat", **{**args, "analysis": "S"})


def test_the_axes_of_the_sun_and_of_the_position_are_checked(tmp_path):
    """A report of the Sun in other axes than MJ2000Eq (ecliptic: 23.4 deg off) would turn the heating silently."""
    import dataclasses as dc
    r = read_report(report(tmp_path / "r.txt"))
    t = r.jd + r.time / 86400.0
    sun = O.sun_vector(t)
    c, s = np.cos(np.radians(23.44)), np.sin(np.radians(23.44))

    def with_sun(x, name="SunMJ2000Eq", **kw):
        return dc.replace(r, states={**r.states, name: np.hstack([-x, 0 * x])}, **kw)
    O.Orbit(with_sun(sun))
    turned = Rotation.from_euler("z", 90, degrees=True).apply(sun) @ np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    with pytest.raises(GmatError, match="must have the axes MJ2000Eq"):
        O.Orbit(with_sun(turned))
    with pytest.raises(GmatError, match="are not known"):
        O.Orbit(with_sun(sun, "SunView", jd=None))
    O.Orbit(with_sun(sun, jd=None))
    fixed = dc.replace(r, states={"EarthFixed": r.states["EarthMJ2000Eq"]})
    with pytest.raises(GmatError, match="does not have the axes MJ2000Eq"):
        O.Orbit(fixed, "Earth", "EarthFixed")
