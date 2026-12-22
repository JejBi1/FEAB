"""Findings of the review of 2026-12-21 in the calculators of the machine parts: every test fails on the code before the fix."""
import pytest

from feab.analytic.registry import calculate
from feab.model.schema import SchemaError


def row(r: dict, key: str) -> dict:
    return next(c for c in r["checks"] if c["key"] == key)


def test_the_resonance_with_the_second_critical_speed_is_found():
    n2 = calculate("critical_speed", {"model": "uniform", "L": 1000.0, "d": 50.0})["results"]["n_cr2"]
    r = calculate("critical_speed", {"model": "uniform", "L": 1000.0, "d": 50.0, "n": n2})
    assert row(r, "resonance")["utilization"] > 1 and any("mode 2" in w for w in r["warnings"])
    r = calculate("critical_speed", {"model": "uniform", "L": 1000.0, "d": 50.0, "n": 0.5 * n2})
    assert row(r, "resonance")["utilization"] < 1


def test_springs_past_their_travel():
    disc = {"type": "disc", "De": 50.0, "Di": 25.4, "t": 2.0}
    with pytest.raises(SchemaError, match="h0 > 0"):
        calculate("helical_spring", {**disc, "h0": 0.0, "s": 0.5})
    assert any("beyond the flat position" in w for w in calculate("helical_spring", {**disc, "h0": 1.4, "s": 3.0})["warnings"])
    r = calculate("helical_spring", {"type": "compression", "d": 3.0, "D": 24.0, "n": 8.0, "L0": 60.0, "s": 50.0})
    assert any("solid length" in w for w in r["warnings"])
