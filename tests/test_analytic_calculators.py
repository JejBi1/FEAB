"""Calculator registry and the session commands calculator_kinds / calculate; the curved-tube factors (bug C1 of the
FEA Studio port review: the hole of a hollow section was ignored)."""
import json
import math

import pytest

from feab.analytic import curved, registry, shapes
from feab.app import CommandError, Session


def test_curved_tube_counts_the_hole():
    """Tube 60x3 at R = 100: K_i = 1.2046, K_o = 0.8575 (the solid circle gives 1.2885 / 0.8092)."""
    r = curved.curved_beam(shapes.tube(60, 3), M=1.0, R=100)
    assert r.K_i == pytest.approx(1.2046, abs=1e-4) and r.K_o == pytest.approx(0.8575, abs=1e-4)
    solid = curved.curved_beam(shapes.circle(60), M=1.0, R=100)
    assert solid.K_i == pytest.approx(1.2885, abs=1e-4) and solid.K_o == pytest.approx(0.8092, abs=1e-4)
    assert all(c["ok"] for c in r.check + solid.check)
    # a hollow rectangle (polygon hole) against the difference of two rectangles by hand: r_n = A / int dA/r
    box = curved.curved_beam(shapes.rhs(60, 5, 40, ro=0.0, ri=0.0), r_inner=50.0)
    S = 40 * math.log(110 / 50) - 30 * math.log(105 / 55)
    assert box.r_n == pytest.approx((40 * 60 - 30 * 50) / S, rel=1e-12)


def test_calculator_kinds_describe_their_fields():
    s = Session()
    k = s.run("calculator_kinds")
    assert set(k) == {"section", "beam", "continuous_beam", "curved_beam", "column", "arc", "ring", "bolt_joint", "bolt_group",
                      "weld", "plate", "pressure_cylinder", "press_fit", "rotating_disc", "thermal_mismatch",
                      "plate_buckling", "shell_buckling", "natural_frequency", "torsion_section",
                      "stress_concentration", "hertz_contact", "helical_spring", "impact", "bonded_lap", "snap_fit", "friction",
                      "damping", "drop", "convection", "fdm_print"}
    assert k["beam"]["properties"]["E"]["unit"] == "MPa"
    assert k["beam"]["required"] == ["length", "E"]
    assert k["column"]["properties"]["curve"]["enum"] == ["a0", "a", "b", "c", "d"]
    assert k["section"]["title"] == "Section properties"
    json.dumps(k)


def test_calculate_section_and_beam():
    s = Session()
    out = s.run("calculate", kind="section", profile="IPE 200")
    assert out["ok"] and out["results"]["A"] == pytest.approx(2848.4, rel=1e-4)
    assert out["units"]["mass_per_length"] == "kg/m" and out["results"]["mass_per_length"] == pytest.approx(22.36, rel=1e-3)
    q, L, EI = 2.0, 3000.0, 210000.0 * 8e6
    out = s.run("calculate", kind="beam", length=L, E=210000.0, I=8e6, points=[L / 2],
                loads=[{"kind": "distributed", "value": q}])
    assert out["ok"] and out["results"]["at"][0]["w"] == pytest.approx(5 * q * L ** 4 / (384 * EI), rel=1e-12)
    assert out["results"]["reactions"] == pytest.approx({"R_A": q * L / 2, "R_B": q * L / 2}, rel=1e-12)
    names = [c["name"] for c in out["self_check"]]
    assert any("moment balance" in n for n in names)
    json.dumps(out)


def test_calculate_continuous_beam_with_overhang_and_clamp():
    out = registry.calculate("continuous_beam", {
        "spans": [2000, 3000], "E": 210000, "I": [8e6, 5e6], "right": "fixed", "overhang": [500, 0],
        "settlement": [0, 1.0, 0], "loads": [{"kind": "distributed", "value": 2, "end": 4000, "value_end": 1},
                                             {"kind": "force", "value": 1000, "x": 2500}, {"kind": "moment", "value": 3e5, "x": 4500}]})
    assert out["ok"], [c for c in out["self_check"] if not c["ok"]]


def test_calculate_curved_beam_and_column():
    out = registry.calculate("curved_beam", {"section": {"shape": "tube", "dims": {"D": 60, "t": 3}}, "R": 100, "M": 1e6})
    assert out["ok"] and out["results"]["K_i"] == pytest.approx(1.2046, abs=1e-4)
    out = registry.calculate("column", {"length": 3000, "E": 210000, "section": {"profile": "HEB 200"}, "fy": 355,
                                        "curve": "b", "N_Ed": 1.0e6})
    assert out["ok"] and out["results"]["axis"] == "z"
    assert 0 < out["results"]["chi"] < 1 and out["validity"]["chi"].endswith("steel members only")
    row = out["checks"][0]
    assert row["key"] == "buckling" and row["counts"] and row["utilization"] == pytest.approx(1e6 / out["results"]["N_b_Rd"])
    out = registry.calculate("column", {"length": 500, "E": 210000, "I": 1e4, "A": 100, "fy": 235, "N_Ed": 1e3})
    assert out["warnings"] and not out["checks"][0]["counts"]          # sigma_cr > fy; F_cr alone is informative


def test_calculate_refuses_bad_input():
    s = Session()
    with pytest.raises(CommandError, match="unknown calculator"):
        s.run("calculate", kind="nope")
    with pytest.raises(CommandError, match="unknown key"):
        s.run("calculate", kind="beam", length=1000, E=1, I=1, young=2)
    with pytest.raises(CommandError, match="exactly one"):
        s.run("calculate", kind="beam", length=1000, E=210000)
    with pytest.raises(CommandError, match="not in the IPE table"):
        s.run("calculate", kind="section", profile="IPE 210")
    with pytest.raises(CommandError, match="mechanism"):
        s.run("calculate", kind="beam", length=1000, E=210000, I=1e6, left="free", right="free",
              loads=[{"kind": "force", "value": 1, "x": 10}])


def test_calculate_arc_and_ring():
    E, I, R, F = 210000.0, 1e4, 200.0, 100.0
    EI = E * I
    out = registry.calculate("arc", {"R": R, "theta": 90, "Fr": F, "E": E, "I": I})
    assert out["ok"] and out["results"]["u_r"] == pytest.approx(math.pi * F * R ** 3 / (4 * EI), rel=1e-12)
    assert out["units"]["rot"] == "rad"
    out = registry.calculate("ring", {"R": R, "F": F, "E": E, "I": I})
    assert out["ok"] and out["results"]["dD_perp"] == pytest.approx((2 / math.pi - 0.5) * F * R ** 3 / EI, rel=1e-12)
    out = registry.calculate("ring", {"R": R, "F": F, "E": E, "section": {"profile": "CHS 60.3x4"}, "axial": True, "shear": True})
    assert out["ok"] and out["results"]["N_side"] == pytest.approx(-F / 2)
    json.dumps(out)


def test_column_tetmajer_regimes():
    """Strojnicke tabulky 6, p. 37: steel 11 373 sigma_k = 289 - 0.82 lambda for 60 <= lambda < 100, fy below 60, Euler
    above 100; cast iron 776 - 12 lambda + 0.053 lambda^2. Round bar d 40 (i = 10 mm), pinned-pinned: lambda = L / 10."""
    base = {"E": 210000, "section": {"shape": "circle", "dims": {"d": 40}}, "fy": 235, "N_Ed": 1e5}
    A = math.pi * 400

    def col(L, **kw):
        return registry.calculate("column", {**base, "length": L, **kw})
    for L, regime, sk in ((800, "tetmajer", 289 - 0.82 * 80), (500, "short", 235.0),
                          (1200, "euler", math.pi ** 2 * 210000 / 120 ** 2)):
        out = col(L, tetmajer="steel_11373")
        res = out["results"]
        assert res["slenderness"] == pytest.approx(L / 10, rel=1e-12) and res["regime"] == regime
        assert res["sigma_k"] == pytest.approx(sk, rel=1e-12) and res["F_k"] == pytest.approx(sk * A, rel=1e-12)
        assert res["safety"] == pytest.approx(res["F_k"] / 1e5, rel=1e-15)
        plain = col(L)["results"]
        assert all(res[k] == plain[k] for k in plain)                      # Euler / EN 1993 results unchanged, bit for bit
        if regime == "euler":
            assert res["F_k"] == plain["F_cr"]
    res = col(1200, tetmajer="steel_11373")["results"]                     # 289 - 82 = 207 against pi^2 E / 100^2 = 207.26
    assert res["jump_lambda_p"] == pytest.approx(207 / (math.pi ** 2 * 21) - 1, rel=1e-12)
    out = col(800, tetmajer="steel_11500")                                 # 335 - 62 = 273 against 207.26: +31.7 %
    assert out["results"]["jump_lambda_p"] == pytest.approx(0.3172, abs=1e-4) and any("lambda_p" in w for w in out["warnings"])
    assert out["results"]["regime"] == "short"                             # 335 - 49.6 = 285.4 > fy = 235
    ci = col(400, E=100000, fy=None, tetmajer="grey_cast_iron")["results"]
    assert ci["regime"] == "tetmajer" and ci["sigma_k"] == pytest.approx(776 - 480 + 0.053 * 1600, rel=1e-12)
    cu = col(800, fy=None, tetmajer="custom", tet_a=289, tet_b=0.82, sigma_p=207)["results"]
    assert cu["lambda_p"] == pytest.approx(math.pi * math.sqrt(210000 / 207), rel=1e-12) and cu["regime"] == "tetmajer"
    for kw, msg in (({"tetmajer": "custom", "tet_a": 289}, "tet_a and tet_b"),
                    ({"tetmajer": "custom", "tet_a": 289, "tet_b": 0.82}, "exactly one of lambda_p"),
                    ({"tetmajer": "custom", "tet_a": 289, "tet_b": 0.82, "lambda_p": 100, "lambda_0": 120}, "lambda_0 < lambda_p"),
                    ({"tetmajer": "custom", "tet_a": 50, "tet_b": 0.82, "lambda_p": 100}, "positive and decreasing"),
                    ({"tetmajer": "steel_11373", "tet_a": 1}, "book material"), ({"tet_b": 1}, "need tetmajer")):
        with pytest.raises(Exception, match=msg):
            col(800, **kw)
    with pytest.raises(Exception, match="needs fy"):
        col(800, fy=None, tetmajer="custom", tet_a=289, tet_b=0.82, lambda_p=100, lambda_0=60)
