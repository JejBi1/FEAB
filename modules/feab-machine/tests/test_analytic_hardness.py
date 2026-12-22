"""Hardness conversion of steels (modules/feab-machine/feab_machine/hardness.py).

Source: ISO 18265:2013, annex A, table A.1 (unalloyed and low-alloy steels, = the former DIN 50150): the rows
HV 200 = 640 MPa = 190 HBW = 91.5 HRB, HV 300 = 965 MPa = 285 HBW = 29.8 HRC, HV 400 = 1290 MPa = 380 HBW = 40.8 HRC,
HV 600 = 1995 MPa = 570 HBW = 55.2 HRC, HV 940 = 68.0 HRC; FKM guideline 7th ed. 2020, f_W = 0.45 for steel.
"""
import pytest

import feab_machine.hardness as hd  # noqa: F401  (registers the calculator)
from feab.analytic.registry import calculate
from feab.model.schema import SchemaError


def res(scale, value):
    out = calculate("hardness", {"scale": scale, "value": value})
    assert out["ok"], out["self_check"]
    return out


@pytest.mark.parametrize("hv, row", [(200, {"Rm": 640, "HB": 190, "HRB": 91.5}), (300, {"Rm": 965, "HB": 285, "HRC": 29.8}),
                                     (400, {"Rm": 1290, "HB": 380, "HRC": 40.8}), (600, {"Rm": 1995, "HB": 570, "HRC": 55.2})])
def test_table_rows_both_ways(hv, row):
    r = res("HV", hv)["results"]
    for s, v in row.items():
        assert r[s] == pytest.approx(v)
        assert res(s, v)["results"]["HV"] == pytest.approx(hv)       # back from every scale


def test_interpolation_ranges_and_estimates():
    r = res("HRC", 40.0)["results"]                     # between 390 HV (39.8) and 400 HV (40.8)
    assert r["HV"] == pytest.approx(392.0) and r["Rm"] == pytest.approx(1255 + 0.2 * 35)
    assert r["HRB"] is None and r["sigma_W_estimate"] == pytest.approx(0.45 * r["Rm"])
    out = res("HV", 800.0)
    assert out["results"]["HRC"] == pytest.approx(64.0) and out["results"]["Rm"] is None
    assert any(w.startswith("Rm: outside") for w in out["warnings"]) and any("approximate" in w for w in out["warnings"])
    assert res("HB", 190.0)["results"]["Rm_estimate_HB"] == pytest.approx(646.0)


@pytest.mark.parametrize("f, msg", [({"scale": "HRC", "value": 15.0}, "outside"), ({"scale": "HV", "value": 1000.0}, "outside"),
                                    ({"scale": "HK", "value": 200.0}, "not one of"), ({"scale": "HV"}, "value")])
def test_refusals(f, msg):
    with pytest.raises(SchemaError, match=msg):
        calculate("hardness", f)
