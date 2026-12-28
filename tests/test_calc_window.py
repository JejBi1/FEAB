"""The calculator window without a screen: the worked examples, the ribbon groups and the result for people
(`feab.ui.calc_result`)."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest

pytest.importorskip("PySide6.QtWidgets")

from feab.analytic import registry
from feab.ui.calc_result import curves, flatten, symbol, unit_of, worst
from feab.ui.calc_window import GROUPS, ribbon_groups


@pytest.mark.parametrize("kind", sorted(registry.kinds()))
def test_every_calculator_has_a_worked_example_that_calculates(kind):
    ex = registry.kinds()[kind].get("x-example")
    assert ex, f"no example for {kind} in feab/analytic/data/examples.json"
    out = registry.calculate(kind, ex)
    assert out["ok"] and out["results"]
    assert all(c.get("utilization") is None or c["utilization"] <= 1.0 + 1e-9 for c in out["checks"]), kind


def test_ribbon_groups_hold_every_calculator_once():
    kinds = registry.kinds()
    listed = [k for _c, items in ribbon_groups(kinds) for k, _l, _i in items]
    assert sorted(listed) == sorted(kinds)
    assert ribbon_groups({**kinds, "zz_new": {"title": "New"}})[-1] == ("Other", [("zz_new", "New", "calc")])
    assert all(k in kinds for _c, items in GROUPS for k, _l, _i in items)                # no stale entry


def test_result_helpers():
    assert symbol("F_M_zul") == "F_M,zul"
    assert symbol("w") == "w" and symbol("tau") == "τ"
    res = {"reactions": {"R_A": 1.0, "R_B": 2.0}, "n": 3, "flags": [1, 2], "rows": [{"a": 1}], "diagram": {
        "x": list(range(10)), "V": list(np.ones(10)), "short": [1, 2]}}
    rows = {p: v for p, v, _at in flatten(res)}
    assert rows == {"reactions / R_A": 1.0, "reactions / R_B": 2.0, "n": 3, "flags": [1, 2], "rows [1] / a": 1,
                    "diagram / short": [1, 2]}
    assert flatten({"M": {"max": {"value": 5.0, "x": 2.0}}}) == [("M / max", 5.0, 2.0)]
    assert unit_of("reactions / R_A", {"R_*": "N"}) == "N" and unit_of("rows [1] / a", {"a": "mm"}) == "mm"
    assert unit_of("n", {}) == "" and unit_of("weld / a", {"weld": {"a": "mm"}}) == "mm"
    assert unit_of("weld / b", {"weld": {"a": "mm"}}) == ""
    (title, ax, x, ys), = curves(res)
    assert title == "diagram" and ax == "x" and list(ys) == ["V"] and len(x) == 10
    assert worst([{"utilization": 0.3}, {"utilization": None}, {"utilization": 0.8}]) == 0.8 and worst([]) is None


def test_the_same_key_has_the_name_of_its_calculator():
    """r is a radius of a plate and a fillet of a section; the strips of an open section have a name and a unit."""
    from feab.ui.calc_labels import result_title
    from feab.ui.calc_result import unit_of
    assert result_title("plate", "r") == "Radius r" and result_title("section", "r") == "Root radius r"
    assert result_title("plate", "M_t") == "Tangential bending moment M_t"
    out = registry.calculate("torsion_section", {"shape": "open", "T": 5e5, "G": 81000.0, "strips": [{"length": 175.9, "t": 4.0}]})
    for key in ("J_strips", "tau_strips"):
        assert key in out["results"] and "strip" in result_title("torsion_section", key) and unit_of(key, out["units"]), key


def test_the_results_of_a_clamped_beam_and_of_bolts_read_right():
    """The moment in the clamp is no tightening torque, the round-off at the free end is 0 and the number of a bolt has no unit."""
    from feab.ui.calc_labels import result_title
    v = {"length": 500.0, "E": 210000.0, "section": {"shape": "rect", "dims": {"h": 40.0, "b": 30.0}}, "left": "fixed", "right": "free",
         "loads": [{"kind": "force", "value": 1000.0, "x": 500.0}]}
    out = registry.calculate("beam", v)["results"]
    assert "M_A" in out["reactions"] and result_title("beam", "M_A") == "Moment in the clamp M_A"
    assert result_title("bolt_joint", "M_A") == "Tightening torque M_A"
    assert out["extremes"]["M"]["max"]["value"] == 0.0 and out["extremes"]["V"]["abs"]["value"] == pytest.approx(1000.0)
    bolts = registry.calculate("bolt_group", registry.kinds()["bolt_group"]["x-example"])
    assert unit_of("Q_max_bolt", bolts["units"]) == "-" and unit_of("Q_max", bolts["units"]) == "N"


def test_every_example_goes_through_the_form_and_calculates():
    """The form gives back what the calculator takes (enum values in tables keep their type, an empty optional list is
    not sent, a factory default is the form's default)."""
    from PySide6.QtWidgets import QApplication
    from feab.app import Session
    from feab.ui.calc_window import CalculatorDialog
    QApplication.instance() or QApplication([])
    s = Session(in_process=True)
    d = CalculatorDialog(s, s.run("calculator_kinds"))
    bad = {}
    for k in sorted(d.kinds):
        d.select(k)
        assert d.fill_example()
        if d.calculate() is None:
            bad[k] = d.result.txt_notes.toPlainText()
    assert not bad, bad
    d.close()
    s.close()


def test_symbols_are_written_with_subscripts():
    from feab.ui.richtext import symbol_html
    assert symbol_html("F_M,max <= F_M,zul (R7)") == "F<sub>M,max</sub> ≤ F<sub>M,zul</sub> (R7)"
    assert symbol_html("sigma_red,B <= Rp0.2") == "σ<sub>red,B</sub> ≤ R<sub>p0,2</sub>"
    assert symbol_html("S_G F_Q, mu_T") == "S<sub>G</sub> F<sub>Q</sub>, μ<sub>T</sub>"
    assert symbol_html("Rm of the bolt; Reaction R_A [1]") == "R<sub>m</sub> of the bolt; Reaction R<sub>A</sub> [1]"
    assert symbol_html("a < b & c") == "a &lt; b &amp; c" and symbol_html("Result") == "Result"
    assert symbol("sigma_theta_max") == "σ_θ,max"
