"""Calculator natural_frequency against Blevins / Leissa values and one FEAB frame_modal run."""
import math

import pytest

from feab.analytic import frequencies as fr
from feab.analytic import profiles
from feab.analytic.registry import calculate
from tests.helpers import FRAME_E, FRAME_RHO, frame_project, frame_solve

E, RHO = 70000.0, 2.7e-9


def run(**f):
    out = calculate("natural_frequency", f)
    assert out["ok"], [c for c in out["self_check"] if not c["ok"]]
    return out


# Blevins, Formulas for Natural Frequency and Mode Shape, table 8-1: lambda_1..3
TABLE = {("fixed", "free"): (1.87510407, 4.69409113, 7.85475744), ("pinned", "pinned"): (math.pi, 2 * math.pi, 3 * math.pi),
         ("fixed", "fixed"): (4.73004074, 7.85320462, 10.9956078), ("free", "free"): (4.73004074, 7.85320462, 10.9956078),
         ("fixed", "pinned"): (3.92660231, 7.06858275, 10.2101761), ("pinned", "free"): (3.92660231, 7.06858275, 10.2101761),
         ("fixed", "guided"): (2.36502037, 5.49780392, 8.63937983), ("guided", "guided"): (math.pi, 2 * math.pi, 3 * math.pi)}


@pytest.mark.parametrize("ends", list(TABLE))
def test_beam_lambdas(ends):
    d = fr.beam_bending(3, *ends)
    assert d["lam"] == pytest.approx(TABLE[ends], rel=1e-8)


def test_cantilever_frequency_and_effective_mass():
    """f1 = 1.8751^2 / (2 pi L^2) sqrt(EI/m); effective mass of mode 1 = 0.6131 m L, mode 2 = 0.1883 (Blevins table 8-1)."""
    L, I, A = 1000.0, 1e5, 300.0
    o = run(model="beam", E=E, I=I, A=A, density=RHO, L=L, left="fixed", right="free", modes=4)
    r = o["results"]
    f1 = 1.87510407 ** 2 / (2 * math.pi * L ** 2) * math.sqrt(E * I / (RHO * A))
    assert r["f"][0] == pytest.approx(f1, rel=1e-8)
    assert r["effective_mass_fraction"][:2] == pytest.approx([0.6131, 0.1883], abs=2e-4)
    assert sum(r["effective_mass_fraction"]) < 1


def test_cantilever_with_tip_mass_between_dunkerley_and_rayleigh():
    """M / (m L) = 1: lambda_1 = 1.24792 (Blevins table 8-8); Dunkerley < f1 < Rayleigh."""
    L, I, A = 1000.0, 1e5, 300.0
    M = RHO * A * L
    r = run(model="beam", E=E, I=I, A=A, density=RHO, L=L, tip_mass=M, f_required=1.0)["results"]
    assert r["lambda"][0] == pytest.approx(1.24792, abs=2e-5)
    assert r["f_dunkerley"] < r["f"][0] < r["f_rayleigh"]
    assert r["f_rayleigh"] / r["f"][0] - 1 < 0.01
    assert r["MS"] == pytest.approx(r["f"][0] - 1, rel=1e-12)


def test_tip_inertia_lowers_the_frequency():
    base = dict(model="beam", E=E, I=1e5, A=300.0, density=RHO, L=1000.0, tip_mass=1e-4)
    f0 = run(**base)["results"]["f"]
    f1 = run(**base, tip_inertia=10.0)["results"]["f"]
    assert f1[0] < f0[0] and f1[1] < f0[1]


def test_bar_axial_with_tip_mass():
    """beta tan beta = m L / M; for M = m L, beta_1 = 0.86033 (Blevins table 8-16); without mass beta = pi/2."""
    L, A = 1000.0, 100.0
    r = run(model="bar", E=E, A=A, density=RHO, L=L, tip_mass=RHO * A * L)["results"]
    assert r["lambda"][0] == pytest.approx(0.86033, abs=1e-5)
    r = run(model="bar", E=E, A=A, density=RHO, L=L)["results"]
    assert r["f"][0] == pytest.approx(1 / (4 * L) * math.sqrt(E / RHO), rel=1e-10)
    assert r["effective_mass_fraction"][0] == pytest.approx(8 / math.pi ** 2, rel=1e-6)


def test_circular_plates():
    """Leissa (NASA SP-160) table 2.1: clamped lambda^2 = 10.2158, 21.260, 34.877, 39.771; simply supported (nu = 0.3)
    4.935, 13.898."""
    o = run(model="circular_plate", E=E, density=RHO, radius=200.0, t=2.0, edge="clamped", modes=4)["results"]
    assert o["lambda"] == pytest.approx([10.2158, 21.260, 34.877, 39.771], abs=2e-3)
    assert o["nodal_diameters"] == [0, 1, 2, 0]
    D = E * 8 / (12 * 0.91)
    assert o["f"][0] == pytest.approx(10.2158 / (2 * math.pi * 200 ** 2) * math.sqrt(D / (RHO * 2)), rel=1e-5)
    # Ritz shape (1 - r^2)^2 gives (1/3)^2 / (1/5) = 0.556; the exact mode 0.531; all axisymmetric modes together -> 1
    assert o["effective_mass_fraction"][0] == pytest.approx(0.5556, rel=0.06)
    axi = fr.circular_plate(150, "clamped", 0.3, max_n=0)
    eff = [fr.circular_plate_mass(m["lam"], 0.3)[1] for m in axi]
    assert 0.99 < sum(eff) <= 1.0 and all(x > 0 for x in eff)
    s = run(model="circular_plate", E=E, density=RHO, radius=200.0, t=2.0, edge="simply_supported", modes=2)["results"]
    assert s["lambda"] == pytest.approx([4.935, 13.898], abs=2e-3)


def test_rectangular_plate_and_spring_and_dunkerley():
    o = run(model="rect_plate", E=E, density=RHO, a=400.0, b=300.0, t=2.0, modes=3)["results"]
    D = E * 8 / (12 * 0.91)
    assert o["f"][0] == pytest.approx(math.pi / 2 * (1 / 400 ** 2 + 1 / 300 ** 2) * math.sqrt(D / (RHO * 2)), rel=1e-14)
    assert o["effective_mass_fraction"][0] == pytest.approx(64 / math.pi ** 4, rel=1e-14)
    assert (o["m"][1], o["n"][1]) == (2, 1) and o["effective_mass"][1] == 0.0
    assert run(model="spring_mass", k=1000.0, mass=1e-3)["results"]["f"][0] == pytest.approx(math.sqrt(1e6) / (2 * math.pi))
    d = run(model="dunkerley", frequencies=[100.0, 100.0], f_required=80.0)
    assert d["results"]["f"][0] == pytest.approx(100 / math.sqrt(2)) and d["checks"][0]["utilization"] == pytest.approx(80 / 70.71, rel=1e-4)


def test_cantilever_against_feab_frame_modal():
    """FEAB frame_modal of an IPE 200 cantilever (Euler-Bernoulli, weak axis) against the closed form."""
    L, sec = 4000.0, profiles.get("IPE 200")
    p = frame_project({"A": [0, 0, 0], "B": [L, 0, 0]}, {"S": {"profile": "IPE 200"}},
                      [{"name": "m", "start": "A", "end": "B", "section": "S"}], shear=False)
    fe = frame_solve(p, "frame_modal", [{"node": "A"}], modes=2).values[0]
    an = run(model="beam", E=FRAME_E, I=sec.Iz, A=sec.A, density=FRAME_RHO, L=L)["results"]["f"][0]
    assert fe == pytest.approx(an, rel=1e-3)


def test_cantilever_with_a_very_heavy_tip_mass_keeps_mode_1():
    """Steel cantilever A = 400 mm^2 (20 x 20), L = 1000 mm, tip mass 1e4 t: r = M / (m L) ~ 3.2e6, so lambda_1 ~ 0.031
    is below the old scan start 0.05. Reference: the root of the tip-mass characteristic equation
    1 + cos l cosh l + r l (cos l sinh l - sin l cosh l) = 0 near the Rayleigh estimate l^4 = 3 / (r + 0.2357)."""
    from scipy.optimize import brentq
    E, rho, A, L, M = 210000.0, 7.85e-9, 400.0, 1000.0, 1e4
    EI, m = E * 20.0 ** 4 / 12, rho * A
    r = M / (m * L)
    ch = lambda x: 1 + math.cos(x) * math.cosh(x) + r * x * (math.cos(x) * math.sinh(x) - math.sin(x) * math.cosh(x))  # noqa: E731
    lam_R = (3 / (r + 0.2357)) ** 0.25
    lam_ref = brentq(ch, 0.5 * lam_R, 2 * lam_R, xtol=1e-16)
    d = fr.beam_bending(2, "fixed", "free", r=r)
    assert d["lam"][0] == pytest.approx(lam_ref, rel=1e-8)
    f1 = d["lam"][0] ** 2 / (2 * math.pi * L ** 2) * math.sqrt(EI / m)
    f_R = math.sqrt(3 * EI / (L ** 3 * (M + 0.2357 * m * L))) / (2 * math.pi)
    assert f1 == pytest.approx(f_R, rel=1e-6) and 0.004 < f1 < 0.005
    assert d["lam"][1] > 3.0                                           # mode 2 is the next one, not mode 1 again


def test_circular_plate_lists_the_lowest_modes():
    """The listed modes must be the lowest ones: against an independent brute-force root count over 40 families of
    nodal diameters (clamped edge, Leissa eq. 2.8), up to the last listed mode."""
    import numpy as np
    from scipy.special import iv, jv
    got = [d["lam"] for d in fr.circular_plate(40, "clamped", 0.3)]
    top = got[-1] + 1e-6
    ref = []
    for n in range(40):
        x = np.arange(0.5, top + 0.01, 0.005)
        f = jv(n, x) * iv(n + 1, x) / iv(n, x) + jv(n + 1, x)
        ref += [0.5 * (x[i] + x[i + 1]) for i in np.nonzero(f[:-1] * f[1:] < 0)[0] if x[i] < top]
    ref = sorted(ref)[:40]
    assert len(ref) == 40 and got == pytest.approx(ref, abs=0.005)
