"""thermal_mismatch: restrained bar (with an FE cross-check), held element, bimetal (Timoshenko 1925), plate with a
linear temperature gradient."""
import numpy as np
import pytest

from feab.analytic import registry, thermal_stress
from feab.model import SchemaError

E, NU, ALPHA = 210000.0, 0.3, 1.2e-5


def calc(**f):
    r = registry.calculate("thermal_mismatch", f)
    assert r["ok"], [c for c in r["self_check"] if not c["ok"]]
    return r


def seg(**k):
    return {"L": 1000.0, "A": 100.0, "E": E, "alpha": ALPHA, "dT": 50.0, **k}


def test_restrained_bar_rigid_walls_gap_and_stiffness():
    """Rigid walls: sigma = -E alpha dT = -126 MPa. A gap g and walls of stiffness k: N = -(alpha dT L - g) /
    (L / (E A) + 1 / k). A gap larger than the free elongation: no force."""
    r = calc(case="restrained_bar", segments=[seg()])["results"]
    assert r["sigma_max"] == pytest.approx(-E * ALPHA * 50, rel=1e-12)
    g, k = 0.2, 1e5
    r = calc(case="restrained_bar", segments=[seg()], gap=g, k_wall=k)["results"]
    assert r["N"] == pytest.approx(-(ALPHA * 50 * 1000 - g) / (1000 / (E * 100) + 1 / k), rel=1e-12)
    assert calc(case="restrained_bar", segments=[seg()], gap=1.0)["results"]["N"] == 0.0
    # two materials in series (steel + aluminium): the same force in both, sigma_i = N / A_i
    two = calc(case="restrained_bar", segments=[seg(), seg(L=500.0, A=200.0, E=70000.0, alpha=2.3e-5)])["results"]
    free = ALPHA * 50 * 1000 + 2.3e-5 * 50 * 500
    N = -free / (1000 / (E * 100) + 500 / (70000 * 200))
    assert two["N"] == pytest.approx(N, rel=1e-12) and two["segments"][1]["sigma"] == pytest.approx(N / 200, rel=1e-12)
    assert two["segments"][1]["x_end_displacement"] == pytest.approx(0.0, abs=1e-12)
    with pytest.raises(SchemaError):
        registry.calculate("thermal_mismatch", {"case": "restrained_bar"})


def test_held_element():
    """-E alpha dT x 1, 1 / (1 - nu), 1 / (1 - 2 nu) for one, two and three held directions."""
    for held, f in ((1, 1.0), (2, 1 / (1 - NU)), (3, 1 / (1 - 2 * NU))):
        r = calc(case="restrained_element", E=E, alpha=ALPHA, dT=100.0, held=held)["results"]
        assert r["sigma"] == pytest.approx(-E * ALPHA * 100 * f, rel=1e-12)


def test_bimetal_timoshenko():
    """Equal thickness and modulus (m = n = 1): 1 / rho = 3 (alpha2 - alpha1) dT / (2 h) (Timoshenko 1925); the outer
    fibre stress of each layer is then E da dT / 4 (beam theory by hand)."""
    h, da, dT = 2.0, 10e-6, 100.0
    lay = [{"t": 1.0, "E": E, "alpha": 2e-6}, {"t": 1.0, "E": E, "alpha": 12e-6}]
    r = calc(case="layered_strip", dT=dT, layers=lay, length=50.0)["results"]
    assert r["kappa"] == pytest.approx(3 * da * dT / (2 * h), rel=1e-12)
    assert r["deflection_cantilever"] == pytest.approx(r["kappa"] * 50 ** 2 / 2, rel=1e-12)
    L1, L2 = r["layers"]
    # strain at the interface: eps0 + kappa z; layer 1 interface stress = +E da dT / 4, the bottom -E da dT / 4 (by hand)
    assert L1["sigma_bottom"] == pytest.approx(-E * da * dT / 4, rel=1e-12)
    assert L1["sigma_top"] == pytest.approx(E * da * dT / 2, rel=1e-12)
    assert L2["sigma_bottom"] == pytest.approx(-E * da * dT / 2, rel=1e-12)
    # general m, n against the closed formula; equal alpha: no stress
    k = thermal_stress.timoshenko_bimetal(0.4, 0.6, 145000.0, 200000.0, 16e-6 * 80)
    r2 = calc(case="layered_strip", dT=80.0, layers=[{"t": 0.4, "E": 145000.0, "alpha": 2e-6}, {"t": 0.6, "E": 200000.0, "alpha": 18e-6}])
    assert r2["results"]["kappa"] == pytest.approx(k, rel=1e-12)
    same = calc(case="layered_strip", dT=80.0, layers=[{"t": 0.4, "E": 145000.0, "alpha": 5e-6}, {"t": 0.6, "E": 2e5, "alpha": 5e-6}])
    assert abs(same["results"]["sigma_max"]) < 1e-9 and abs(same["results"]["kappa"]) < 1e-18


def test_plate_gradient():
    """Free plate: kappa = alpha dT / t, no stress; clamped: sigma = -/+ E alpha dT / (2 (1 - nu)) (Timoshenko & Goodier)."""
    f = calc(case="plate_gradient", E=E, alpha=ALPHA, t=2.0, dT_gradient=10.0, edges="free", length=300.0)["results"]
    assert f["kappa"] == pytest.approx(ALPHA * 10 / 2, rel=1e-12) and f["sigma_max"] == 0.0
    assert f["bow_over_span"] == pytest.approx(f["kappa"] * 300 ** 2 / 8, rel=1e-12)
    c = calc(case="plate_gradient", E=E, alpha=ALPHA, t=2.0, dT_gradient=10.0, edges="clamped")["results"]
    assert c["sigma_top"] == pytest.approx(-E * ALPHA * 10 / (2 * (1 - NU)), rel=1e-12) and c["sigma_bottom"] == -c["sigma_top"]
    h = calc(case="plate_gradient", E=E, alpha=ALPHA, t=2.0, dT_gradient=10.0, dT=30.0, edges="held")["results"]
    assert h["sigma_top"] == pytest.approx(c["sigma_top"] - E * ALPHA * 30 / (1 - NU), rel=1e-12)


def test_fe_restrained_bar():
    """FEAB static: a bar 10 x 10 x 100 between rigid walls (u_z = 0 at both ends, free sideways), heated by 50 K:
    sigma_zz = -E alpha dT everywhere (a patch test, exact)."""
    from feab.analyses import static
    from feab.discrete import build
    from feab.model import Analysis, LoadCase, Project, Selection, load_feature
    from tests.helpers import box_mesh
    m = box_mesh((10.0, 10.0, 100.0), (2, 2, 6))
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r, "alpha": %r}]}' % (E, NU, ALPHA))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    sup = [{"kind": "displacement", "selection": "F1", "ux": 0}, {"kind": "displacement", "selection": "F3", "uy": 0},
           {"kind": "displacement", "selection": "F5", "uz": 0}, {"kind": "displacement", "selection": "F6", "uz": 0}]
    p.analyses = [Analysis(name="S", supports=[load_feature(s) for s in sup],
                           cases=[LoadCase("Hot", [load_feature({"kind": "uniform_temperature", "T": 70.0})])])]
    res = static.solve(build(p, m, p.analyses[0]))
    ref = calc(case="restrained_bar", segments=[seg(L=100.0)])["results"]["sigma_max"]
    assert np.allclose(res.S[:, 2, 0], ref, rtol=1e-9)
    assert np.abs(res.S[:, [0, 1, 3, 4, 5], 0]).max() < 1e-8


def test_restrained_bar_segments_take_the_top_level_dT():
    """Segments without their own dT take the top-level dT: free = 1e-5*100*100 + 2e-5*100*100 = 0.3 mm,
    flexibility 100/2e6 + 100/2e6 = 1e-4 mm/N, so N = -3000 N."""
    s1 = {"L": 100.0, "A": 10.0, "E": 2e5, "alpha": 1e-5}
    s2 = {"L": 100.0, "A": 20.0, "E": 1e5, "alpha": 2e-5}
    r = calc(case="restrained_bar", dT=100.0, segments=[s1, s2])["results"]
    assert r["N"] == pytest.approx(-3000.0, rel=1e-12)
    # an own dT of a segment still wins over the top-level value
    r = calc(case="restrained_bar", dT=100.0, segments=[{**s1, "dT": 0.0}, {**s2, "dT": 0.0}])["results"]
    assert r["N"] == 0.0
