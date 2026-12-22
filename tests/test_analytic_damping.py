"""Damping calculator (feab/analytic/damping.py): the conversions and the Rayleigh coefficients by hand."""
import math

import pytest

from feab.analytic.registry import calculate
from feab.model.schema import SchemaError


def res(kind, **f):
    out = calculate(kind, f)
    assert out["ok"], out["self_check"]
    return out["results"]


def test_damping_conversions_and_rayleigh():
    for f in ({"zeta": 0.02}, {"eta": 0.04}, {"Q": 25.0}, {"f_n": 100.0, "f1": 98.0, "f2": 102.0},
              {"log_decrement": 2 * math.pi * 0.02 / math.sqrt(1 - 0.02 ** 2)}):
        r = res("damping", **f)
        assert r["zeta"] == pytest.approx(0.02, rel=1e-9) and r["Q"] == pytest.approx(25.0, rel=1e-9)
    r = res("damping", f1=10.0, f2=100.0, zeta1=0.02, zeta2=0.03)
    for f, z in ((10.0, 0.02), (100.0, 0.03)):
        w = 2 * math.pi * f
        assert r["rayleigh_alpha"] / (2 * w) + r["rayleigh_beta"] * w / 2 == pytest.approx(z, rel=1e-12)
    with pytest.raises(SchemaError, match="exactly one"):
        calculate("damping", {"zeta": 0.02, "Q": 10.0})
