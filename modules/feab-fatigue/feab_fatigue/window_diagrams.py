"""The schematics of the calculators of this module, drawn with the primitives of `feab.ui.calc_draw` (the rules of the pictures and of
their animation: `feab.ui.calc_diagrams`)."""
from __future__ import annotations

import math

from feab.ui.calc_draw import (
    axes as _axes, circle as _circle, dim_v as _dim_v, line as _line, move as _move, path as _path, Pen as _C,
    points as _poly, rect as _rect, scale_from as _scale, smooth as _smooth, spaced as _linspace, text as _t)


def fatigue_life(c: _C) -> str:
    # S-N curve on log axes: slope k down to the knee N_D, then the fatigue limit (Haibach dashed)
    gx, gy = 40.0, 140.0
    x3, xD, xe = 46.0, 148.0, 222.0                    # N = 10³, N_D, the end of the axis
    y3, yD = 34.0, 104.0
    out = [_axes(gx, gy, 236, 16, c, "N", "σ_a")]
    out.append(_path(_poly([(x3, y3), (xD, yD), (xe - 6, yD)]), c.acc, 2.2))
    out.append(_path(_poly([(xD, yD), (xe - 6, yD + 10)]), c.acc, 1.2, dash="4,3"))
    out.append(_line(xD, yD, xD, gy, c.mut, 0.8, "3,3") + _t(xD, gy + 15, "N_D", c.mut, 12))
    out.append(_line(gx, yD, xD, yD, c.mut, 0.8, "3,3") + _t(gx - 5, yD + 4, "σ_D", c.mut, 12, "end"))
    out.append(_t((x3 + xD) / 2 + 8, (y3 + yD) / 2 - 8, "k", c.acc, 13, "start"))
    # the working amplitude: the counted cycles run along its level until they meet the curve (D = 1)
    ya = 84.0
    xi = x3 + (ya - y3) / (yD - y3) * (xD - x3)
    out.append(_line(gx, ya, xi, ya, c.mut, 0.9, "3,3") + _circle(xi, ya, 3.0, c.acc, c.bg, 1.4))
    life = lambda t: min(1.0, max(0.0, (t - 0.3) / 2.3)) if t <= 2.6 else 1.0 - _smooth((t - 2.6) / 0.35)  # noqa: E731
    out.append(_move(lambda t: ((xi - gx) * life(t), 0.0), _circle(gx, ya, 4.0, c.load, c.load)))
    # the stress history: a constant amplitude σ_a about the mean σ_m, drawn as the cycles count
    tx0, tx1, tm, ta = 262.0, 344.0, 76.0, 24.0
    out.append(_axes(tx0, 124, 352, 34, c, "t", "σ"))
    ts = _linspace(0.0, 1.0, 200)
    out.append(_path(_poly([(tx0 + (tx1 - tx0) * u, tm - ta * math.sin(2 * math.pi * 6 * u)) for u in ts]), c.load, 1.8))
    cover = _rect(tx0 + 1, tm - ta - 3, tx1 - tx0 + 3, 2 * ta + 6, "none", c.bg, 0)
    out.append(_scale(lambda t: (max(0.0, 1.0 - life(t)), 1.0), tx1 + 4, 0.0, cover))
    out.append(_line(tx0, tm, tx1, tm, c.mut, 0.9, "4,3") + _t(tx0 - 5, tm + 4, "σ_m", c.mut, 11, "end"))
    out.append(_dim_v(352, tm - ta, tm, "σ_a", c, size=11, side=1))
    # the damage sum fills up
    bx, bt, bb = 380.0, 30.0, 130.0
    out.append(_rect(bx, bt, 12, bb - bt, c.mut, sw=1.2))
    out.append(_scale(lambda t: (1.0, max(0.01, life(t))), 0.0, bb, _rect(bx, bt, 12, bb - bt, c.acc, c.acc, 1.0, fop=0.55)))
    out.append(_t(bx + 6, bt - 6, "D", c.acc, 13) + _t(bx + 6, bb + 14, "0", c.mut, 10, italic=False))
    out.append(_line(bx - 4, bt, bx, bt, c.mut, 1.0))
    return "".join(out)
