"""Live schematics of the analytic calculators: the input written at its symbols, the proportions following the form, the
result coloured by the worst utilization; odd input never breaks the picture; the window redraws after a change."""
from __future__ import annotations

import os
import re

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest
from PySide6.QtCore import QByteArray
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import QApplication

from feab.analytic import registry
from feab.ui import calc_diagrams as cd, calc_draw as draw

app = QApplication.instance() or QApplication([])
KINDS = registry.kinds()
GARBAGE = [
    {"length": "abc", "loads": "x", "spans": [-1, "a", None, float("nan")], "points": [[1], "q", [float("nan"), 2]],
     "n": float("inf"), "case": 5, "section": 3, "R": -4, "d": None, "D": "x", "rows": 1e9, "inner": [None, "a"]},
    {"loads": [{"kind": "force", "value": 1e300, "x": -5}, {"kind": "moment"}, 7], "left": "free", "right": "free",
     "spans": [1e-30, 1e30], "points": [[0, 0]], "n": -3, "case": "fixed-free", "d": 50, "D": 10, "r": 1e9},
]


@pytest.fixture(scope="module")
def results():
    return {k: registry.calculate(k, KINDS[k]["x-example"]) for k in KINDS}


def _valid(svg: str) -> bool:
    r = QSvgRenderer(QByteArray(svg.encode("utf-8")))
    return r.isValid() and r.animated() and "{" not in svg


def _texts(svg: str) -> str:
    return " ".join(re.sub(r"<[^>]+>", "", t) for t in re.findall(r"<text[^>]*>(.*?)</text>", svg))


@pytest.mark.parametrize("kind", sorted(KINDS))
def test_every_kind_draws_its_example_and_its_result(kind, results):
    ex, out = KINDS[kind]["x-example"], results[kind]
    plain = cd.diagram_svg(kind, "light")
    live = cd._svg(kind, "light", ex, None, KINDS[kind])          # the live drawing itself, no fallback
    assert _valid(live) and live != plain
    assert cd.diagram_svg(kind, "light", ex) == live                # the schema is looked up when not given
    # the labels carry the entered numbers
    wrote = [draw.quantity(draw.value_at(ex, e[1]), (e[2] if len(e) > 2 and e[2] and not e[2].startswith("@") else "")
                          or draw.schema_unit(KINDS[kind], e[1])) for e in cd.labels(kind)]
    assert any(q and q.split(" ")[0] in _texts(live) for q in wrote), kind
    full = cd._svg(kind, "dark", ex, out, KINDS[kind])
    gov = cd._governing(kind, out)
    assert _valid(full) and gov and f"{gov[1]}" in _texts(full)      # the governing result is written
    assert ("u = " in _texts(full)) == bool(out["checks"])


@pytest.mark.parametrize("kind", sorted(KINDS))
def test_garbage_never_raises_and_gives_a_picture(kind):
    for values in GARBAGE:
        assert _valid(cd.diagram_svg(kind, "dark", values))
    for result in ({"checks": "x", "results": 5}, {"checks": [{"utilization": "bad"}, None], "units": 3}, {}):
        assert _valid(cd.diagram_svg(kind, "light", {"bogus": 1}, result))
    assert cd.diagram_svg(kind, "light", {}, None) == cd.diagram_svg(kind, "light")


def test_quantities_have_three_digits_and_a_readable_unit():
    q = draw.quantity
    assert q(12000, "N") == "12 kN" and q(2000, "mm") == "2 m" and q(20, "mm") == "20 mm"
    assert q(2e7, "N mm") == "20 kN m" and q(0.0251, "mm") == "0.0251 mm" and q(123456, "mm^4") == "123000 mm⁴"
    assert q(30, "deg") == "30°" and q(0.05, "t") == "50 kg" and q(1.94e7, "mm^4") == "1.94e7 mm⁴"
    assert q(float("nan"), "N") is None and q(True, "") is None and q("IPE 200", "") == "IPE 200"


def test_beam_labels_and_load_positions_follow_the_form():
    base = {"length": 4000, "loads": [{"kind": "force", "value": 12000, "x": 1000}]}
    svg = cd.diagram_svg("beam", "light", base)
    assert "F = 12 kN" in _texts(svg) and "L = 4 m" in _texts(svg)
    moved = cd.diagram_svg("beam", "light", {**base, "loads": [{"kind": "force", "value": 12000, "x": 3000}]})
    cantilever = cd.diagram_svg("beam", "light", {**base, "left": "fixed", "right": "free"})
    assert len({svg, moved, cantilever}) == 3
    spans = [cd.diagram_svg("continuous_beam", "light", {"spans": [3000] * n}) for n in (2, 4)]
    assert [_texts(s).count("= 3 m") for s in spans] == [2, 4]


@pytest.mark.parametrize(("ends", "loads"), [
    (("pinned", "pinned"), [{"kind": "distributed", "value": 5.0}, {"kind": "force", "value": 10000.0, "x": 2000.0}]),
    (("fixed", "free"), [{"kind": "distributed", "value": 0.0, "value_end": 6.0, "x": 1000.0, "end": 3000.0},
                         {"kind": "force", "value": -3000.0, "x": 4000.0}]),
    (("fixed", "pinned"), [{"kind": "moment", "value": 8.0e6, "x": 1000.0}, {"kind": "distributed", "value": 4.0}]),
])
def test_the_moment_line_of_the_picture_is_that_of_the_calculator(ends, loads):
    """Loads of different kinds together: the shape of the drawn line follows from their sizes (N, N mm, N/mm)."""
    v = {"length": 4000.0, "E": 210000.0, "I": 1.943e7, "left": ends[0], "right": ends[1], "loads": loads, "diagram": True}
    drawn = cd._beam_fe(cd._beam_loads(cd._C("light", v), 4000.0), *ends, [])[1]
    dia = registry.calculate("beam", v)["results"]["diagram"]
    M = np.interp(np.linspace(0, 4000, 121), dia["x"], dia["M"])
    away = np.ones(121, bool)
    away[29:32] = not any(ld["kind"] == "moment" for ld in loads)                 # the jump of a moment is drawn over one element
    assert np.asarray(drawn)[away] / np.abs(drawn).max() == pytest.approx(M[away] / np.abs(M).max(), abs=0.03)


@pytest.mark.parametrize("kind, a, b", [
    ("column", {"case": "pinned-pinned"}, {"case": "fixed-free"}),
    ("bolt_group", {"points": [[0, 0], [80, 0]]}, {"points": [[0, 0], [80, 0], [0, 80], [80, 80], [40, 40]]}),
    ("ring", {"R": 100, "section": {"shape": "rect", "dims": {"h": 10}}},
     {"R": 100, "section": {"shape": "rect", "dims": {"h": 30}}}),
    ("curved_beam", {"R": 60, "section": {"dims": {"h": 20}}}, {"R": 60, "section": {"dims": {"h": 80}}}),
])
def test_proportions_follow_the_form(kind, a, b):
    sa, sb = cd.diagram_svg(kind, "light", a), cd.diagram_svg(kind, "light", b)
    assert _valid(sa) and _valid(sb)
    strip = lambda s: re.sub(r"<text.*?</text>", "", s)             # the drawing, not its labels
    assert strip(sa) != strip(sb)
    if kind == "bolt_group":
        assert strip(sb).count("<circle") - strip(sa).count("<circle") == 3


def test_the_colour_follows_the_worst_utilization(results):
    ex, out = KINDS["column"]["x-example"], results["column"]
    for u, col in ((0.5, draw.OK), (0.9, draw.OK), (0.95, draw.WARN), (1.0, draw.WARN), (1.2, draw.BAD)):
        res = {**out, "checks": [{**out["checks"][0], "utilization": u}]}
        svg = cd.diagram_svg("column", "light", ex, res)
        assert col in svg and f"u = {draw.num3(u)}" in _texts(svg)
    assert draw.BAD not in cd.diagram_svg("column", "light", ex)


def test_dialog_redraws_after_a_change_of_the_form(monkeypatch):
    from feab.app import Session
    from feab.ui.calc_window import CalculatorDialog
    s = Session(in_process=True)
    d = CalculatorDialog(s, s.run("calculator_kinds"), "beam")
    drawn = []
    real = cd.diagram_svg
    monkeypatch.setattr(cd, "diagram_svg", lambda *a, **k: drawn.append((a, k)) or real(*a, **k))
    assert d.fill_example() and d._redraw_timer.isActive()           # debounced: drawn when the timer fires
    d.redraw_diagram()                                               # the slot of the timer
    (args, _kw), = drawn
    assert args[2]["length"] == 4000 and args[3] is None
    d.redraw_diagram()
    assert len(drawn) == 1                                           # the same input is not drawn again
    out = d.calculate()
    assert out and drawn[-1][0][3] is out and len(drawn) == 2        # the result goes into the picture at once
    d.form.set_values({"length": 5000})                              # a change clears the result and waits
    assert d._result is None and d._redraw_timer.isActive()
    d.redraw_diagram()
    assert drawn[-1][0][2]["length"] == 5000 and drawn[-1][0][3] is None
    d.close()
    s.close()


@pytest.mark.parametrize("kind", sorted(KINDS))
def test_value_labels_do_not_overlap_and_sit_on_a_halo(kind, results):
    """The value labels of the example (and the result badge) are placed clear of each other inside the frame, each on a
    halo of the background; the picture without values has no placeholders and no halos (unchanged)."""
    ex = KINDS[kind]["x-example"]
    for out in (None, results[kind]):
        svg = cd._svg(kind, "light", ex, out, KINDS[kind])
        boxes = list(cd.LAST_LABEL_BOXES)
        assert "\x00" not in svg and boxes
        for i, a in enumerate(boxes):
            assert a[0] >= 0 and a[1] >= 0 and a[2] <= cd.W and a[3] <= cd.H, (kind, a)
            for b in boxes[i + 1:]:
                assert not draw.overlap(a, b, 0.0), (kind, a, b)
        assert svg.count('fill-opacity="0.82"') >= len(boxes) - (1 if out else 0)
    plain = cd.diagram_svg(kind, "dark")
    assert 'fill-opacity="0.82"' not in plain and "\x00" not in plain
