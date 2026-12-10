"""Schematics of the analytic calculators: every one is a valid, animated SVG in both themes and renders a still."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402
from PySide6.QtCore import QByteArray, QRectF  # noqa: E402
from PySide6.QtGui import QColor, QImage, QPainter  # noqa: E402
from PySide6.QtSvg import QSvgRenderer  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402

from feab.analytic import registry  # noqa: E402
from feab.ui import calc_diagrams as cd  # noqa: E402

app = QApplication.instance() or QApplication([])


def _frame(renderer: QSvgRenderer, t: float) -> QImage:
    renderer.setCurrentFrame(round(t * renderer.framesPerSecond()))
    img = QImage(400, 170, QImage.Format.Format_ARGB32)
    img.fill(QColor("#808080"))
    p = QPainter(img)
    renderer.render(p, QRectF(0, 0, 400, 170))
    p.end()
    return img


def test_every_calculator_has_its_own_diagram():
    assert set(registry.kinds()) <= set(cd.KINDS)


@pytest.mark.parametrize("theme", ["light", "dark"])
@pytest.mark.parametrize("kind", cd.KINDS)
def test_diagram_is_valid_animated_svg(kind, theme):
    svg = cd.diagram_svg(kind, theme)
    assert svg.startswith("<svg") and svg.count("<svg") == 1 and svg.rstrip().endswith("</svg>")
    assert 'viewBox="0 0 400 170"' in svg
    assert "{" not in svg and "}" not in svg                    # every colour filled in
    for unsupported in ("<animate ", "<set ", "marker", "clip-path", "<filter", "<mask", "foreignObject"):
        assert unsupported not in svg
    renderer = QSvgRenderer(QByteArray(svg.encode("utf-8")))
    assert renderer.isValid() and renderer.animated()
    # the picture moves: two moments of the loop differ
    assert _frame(renderer, 0.2) != _frame(renderer, cd.still_time(kind))


def test_unknown_kind_gets_a_generic_picture():
    renderer = QSvgRenderer(QByteArray(cd.diagram_svg("no_such_calculator", "light").encode("utf-8")))
    assert renderer.isValid()


@pytest.mark.parametrize("theme", ["light", "dark"])
def test_render_diagram_still_fits_the_requested_size(theme):
    for kind in (*cd.KINDS, "no_such_calculator"):
        pm = cd.render_diagram(kind, theme)
        assert (pm.width(), pm.height()) == (440, 120) and not pm.isNull()
        img = pm.toImage()
        # letterboxed: the middle is drawn (the background of the theme), the side margins stay transparent
        assert img.pixelColor(220, 60).alpha() == 255
        assert img.pixelColor(2, 60).alpha() == 0
    big = cd.render_diagram("beam", theme, 800, 340)
    assert (big.width(), big.height()) == (800, 340)


MACHINE_ELEMENTS = ("key_spline", "pin", "rivet", "flange", "fatigue_life", "hardness", "shaft", "critical_speed",
                    "rolling_bearing")


@pytest.mark.parametrize("theme", ["light", "dark"])
@pytest.mark.parametrize("kind", MACHINE_ELEMENTS)
def test_machine_element_diagrams_are_their_own_and_move_through_the_loop(kind, theme):
    svg = cd.diagram_svg(kind, theme)
    assert kind in cd.KINDS and svg != cd.diagram_svg("no_such_calculator", theme)
    renderer = QSvgRenderer(QByteArray(svg.encode("utf-8")))
    assert renderer.isValid() and renderer.animated()
    # unloaded, loaded and released moments all differ from the still
    still = _frame(renderer, cd.still_time(kind))
    assert _frame(renderer, 0.0) != still and _frame(renderer, 2.6) != still
