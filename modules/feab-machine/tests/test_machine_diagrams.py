"""The schematics of the machine parts follow the values of the form (the other tests of the schematics, tests/test_calc_diagrams*.py
of FEAB, run over the calculators of the installed modules too)."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

pytest.importorskip("PySide6")

from tests.test_calc_diagrams_live import test_proportions_follow_the_form as proportions  # noqa: E402


@pytest.mark.parametrize("kind, a, b", [
    ("helical_spring", {"n": 4}, {"n": 12}),
    ("rivet", {"n": 2, "rows": 1}, {"n": 6, "rows": 2}),
    ("shaft", {"d": 50, "D": 60, "r": 3}, {"d": 30, "D": 60, "r": 3}),
])
def test_the_picture_follows_the_form(kind, a, b):
    proportions(kind, a, b)
