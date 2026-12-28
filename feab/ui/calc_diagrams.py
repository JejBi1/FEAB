"""Engineering SVG schematics with a small looping animation for the analytic calculators (`CalculatorDialog`).

`diagram_svg(kind, theme)` gives the whole SVG document (viewBox 0 0 400 170, the colours of the theme filled in);
`render_diagram(kind, theme, w, h)` a still QPixmap of it (the loaded moment of the animation).

Qt SVG (Tiny 1.2 subset) animates only `<animateTransform>` (translate / rotate / scale, `values` evenly spaced in time:
keyTimes are ignored, one animation per element) and `<animateColor>`; `<animate>`, `<set>`, clip paths, masks, filters
and markers are not drawn. So every motion here is a transform of a group sampled from a function of time
(`calc_draw.TIMES`, every 0.05 s of a 3 s loop): load arrows push in, structures deflect by a scale of their deflected shape with
`vector-effect="non-scaling-stroke"` (the line width stays), springs scale along their axis, masses translate.
Labels are symbols only, so the pictures serve every language. A calculator of an optional module brings its picture with it
(`feab.modules.Calculator`), drawn with the same primitives (`feab.ui.calc_draw`).
"""
from __future__ import annotations

import math
import re
from collections.abc import Callable, Iterable

from PySide6.QtCore import QByteArray, QRectF, QSize, Qt
from PySide6.QtGui import QPainter, QPixmap
from PySide6.QtSvg import QSvgRenderer

from feab import modules
from feab.ui import calc_draw
from feab.ui.calc_draw import (
    H, NSS, Pen as _C, W, arc_arrow as _arc_arrow, arrow as _arrow, arrow_head as _head,
    circle as _circle, defl_from_moment as _defl_from_moment, dim_h as _dim_h,
    dim_v as _dim_v, env, fmt as _n, ground_line as _ground, grow as _grow,
    hatch_rect as _hatch_rect, line as _line, load_row as _q_row, move as _move, normalized as _normalized, num3 as _num3,
    path as _path, pin_support as _pin, place_labels as _place_labels, points as _poly, polygon as _polygon,
    quantity as _quantity, rect as _rect, roller_support as _roller, scale_from as _scale,
    schema_unit as _schema_unit, spaced as _linspace, text as _t, turn as _turn,
    ucolor as _ucolor, value_at as _pick, wall_line as _wall)

STILL_T = 1.5                    # s: the moment drawn by `render_diagram` (loads fully applied)
_STILL = {"damping": 2.95, "natural_frequency": 0.25}


def _beam_fe(loads: list[tuple[str, float, float, float, float]], left: str, right: str, inner: Iterable[float],
             n: int = 120) -> tuple[list[float], list[float]] | None:
    """Deflection (down positive) and moment (sagging positive) at n + 1 points of a beam of length 1 and EI = 1:
    Hermite beam elements, loads (kind, value, from, to, value at the end) at fractions of the length, the end conditions free / pinned /
    fixed / guided, inner supports at fractions. None when the beam is a mechanism."""
    import numpy as np
    h, size = 1.0 / n, 2 * (n + 1)
    ke = np.array([[12, 6 * h, -12, 6 * h], [6 * h, 4 * h * h, -6 * h, 2 * h * h], [-12, -6 * h, 12, -6 * h],
                   [6 * h, 2 * h * h, -6 * h, 4 * h * h]]) / h ** 3
    k, f = np.zeros((size, size)), np.zeros(size)
    for e in range(n):
        k[2 * e:2 * e + 4, 2 * e:2 * e + 4] += ke
    node = lambda s: min(n, max(0, round(s * n)))
    for kind, v, a, b, v_end in loads:
        if kind == "force":
            f[2 * node(a)] += v
        elif kind == "moment":
            f[2 * node(a) + 1] += v
        else:
            for e in range(n):
                if a <= (e + 0.5) * h <= b:
                    q = v + (v_end - v) * ((e + 0.5) * h - a) / (b - a)
                    f[2 * e:2 * e + 4] += q * h * np.array([0.5, h / 12, 0.5, -h / 12])
    held = {2 * node(s) for s in inner}
    for i, bc in ((0, left), (n, right)):
        held |= {2 * i} if bc in ("pinned", "fixed") else set()
        held |= {2 * i + 1} if bc in ("fixed", "guided") else set()
    free = [i for i in range(size) if i not in held]
    kf = k[np.ix_(free, free)]
    if np.linalg.cond(kf) > 1e13 or not f.any():
        return None
    u = np.zeros(size)
    u[free] = np.linalg.solve(kf, f[free])
    curv, cnt = np.zeros(n + 1), np.zeros(n + 1)
    for e in range(n):
        w1, t1, w2, t2 = u[2 * e:2 * e + 4]
        curv[e] += (-6 * w1 - 4 * h * t1 + 6 * w2 - 2 * h * t2) / h ** 2
        curv[e + 1] += (6 * w1 + 2 * h * t1 - 6 * w2 + 4 * h * t2) / h ** 2
        cnt[e:e + 2] += 1
    return [float(x) for x in u[0::2]], [float(x) for x in -curv / cnt]


def _support(bc: str, x: float, y: float, side: int, c: _C) -> str:
    """The symbol of an end condition at the end (x, y) of a beam (side -1 left end, +1 right end)."""
    if bc == "fixed":
        return _wall(x, y - 20, y + 20, c, side)
    if bc == "guided":
        return (_wall(x - side * 9, y - 20, y + 20, c, side) + _circle(x - side * 4.5, y - 7, 3.6, c.acc, w=1.3)
                + _circle(x - side * 4.5, y + 7, 3.6, c.acc, w=1.3))
    if bc == "pinned":
        return _pin(x, y + 3, c) if side < 0 else _roller(x, y + 3, c)
    return ""


def _beam_loads(c: _C, length: float) -> list[tuple[str, float, float, float, float]]:
    """The loads of the form as (kind, value, from, to, value at the end) in fractions of the length (at most eight); the values are those
    of a beam of length 1 with the same shape of the moment line: a moment M / L, a distributed load q L."""
    out = []
    for ld in (c.v.get("loads") if isinstance(c.v.get("loads"), list) else [])[:8]:
        v = _pick(ld, "value") if isinstance(ld, dict) else None
        kind = ld.get("kind", "force") if isinstance(ld, dict) else ""
        v_end = _pick(ld, "value_end") if kind == "distributed" else None
        real = lambda q: isinstance(q, (int, float)) and not isinstance(q, bool) and math.isfinite(q)
        v_end = v_end if real(v_end) else v
        if kind not in ("force", "moment", "distributed") or not real(v) or (v == 0 and v_end == 0):
            continue
        x = ld.get("x", 0.0)
        a = min(1.0, max(0.0, x / length)) if isinstance(x, (int, float)) and math.isfinite(x) else 0.0
        e = ld.get("end")
        b = min(1.0, max(a, e / length)) if isinstance(e, (int, float)) and math.isfinite(e) else 1.0
        unit = {"force": 1.0, "moment": 1.0 / length, "distributed": length}[kind]
        out.append((kind, unit * v, a, b, unit * v_end))
    return out


def _intensity(x0: float, x1: float, v: float, v_end: float):
    """The intensity of a distributed load between the places x0 and x1 of the picture, -1..1 of its largest value (`load_row`)."""
    top = max(abs(v), abs(v_end))
    return lambda x: (v + (v_end - v) * (x - x0) / (x1 - x0)) / top


def _bent(pts: list[tuple[float, float]], y0: float, width: float, c: _C) -> str:
    """A beam along y0 bent by the offsets `pts` (x, w), scaled by the load envelope `env` (it bends as the load comes on)."""
    line = _path(_poly(pts), c.fg, width, extra=NSS)
    return f'<g transform="translate(0,{_n(y0)})">{_scale(lambda t: (1.0, env(t)), 0.0, 0.0, line)}</g>'


def _moment_line(xs: list[float], m: list[float], x0: float, x1: float, yb: float, c: _C) -> str:
    """The moment line (offsets m from its base line at yb, filled) that grows with the load."""
    dia = _path(_poly([(x0, yb)] + [(x, yb + v) for x, v in zip(xs, m)] + [(x1, yb)], closed=True), c.acc, 1.4, c.acc,
                fop=c.soft, extra=NSS)
    return _line(x0, yb, x1, yb, c.mut, 1.0) + _scale(lambda t: (1.0, env(t)), 0.0, yb, dia)


def _beam_live(c: _C, length: float, left: str, right: str, inner: list[float], spans: list[float] | None = None) -> str:
    """A beam drawn from the form: its supports, loads at their places along the length, the deflected shape and the
    moment line of the loads (`_beam_fe`); `spans` (fractions) draw a continuous beam with its span dimensions."""
    x0, x1, y0, yb = 46.0, 354.0, 60.0, 106.0
    loads = _beam_loads(c, length) or [("distributed", 1.0, 0.0, 1.0, 1.0)]
    res = _beam_fe(loads, left, right, inner)
    if res is None:
        raise ValueError("a mechanism")
    n = len(res[0]) - 1
    xs = _linspace(x0, x1, n + 1)
    w, m = _normalized(res[0], 15.0), _normalized(res[1], 26.0)
    wd = lambda x: w[min(n, max(0, round((x - x0) / (x1 - x0) * n)))]
    out = [_line(x0, y0, x1, y0, c.mut, 1.0, "4,3")]
    out.append(_bent(list(zip(xs, w)), y0, 4.5, c))
    out.append(_support(left, x0, y0, -1, c) + _support(right, x1, y0, 1, c))
    out.append("".join(_roller(x0 + (x1 - x0) * s, y0 + 3, c) for s in inner))
    X = lambda s: x0 + (x1 - x0) * s
    for kind, v, a, b, v_end in loads:
        if kind == "force":
            tip, tail = (y0 - 4, y0 - 42) if v > 0 else (y0 - 42, y0 - 4)
            out.append(_move(lambda t, x=X(a): (0.0, wd(x) * env(t) - 10 * (1 - env(t))),
                             _arrow(X(a), tail, X(a), tip, c.load, 2.2) + _t(X(a) + 8, y0 - 30, "F", c.load, 13, "start")))
        elif kind == "moment":
            out.append(_turn(lambda t: 10 * env(t), X(a), y0, _arc_arrow(X(a), y0, 16, 200, -20, c.load, 2.0)))
        elif b - a > 1e-3:
            out.append(_q_row(_linspace(X(a), X(b), max(2, round(1 + 12 * (b - a)))), y0 - 26, y0 - 4, wd, c,
                              size=_intensity(X(a), X(b), v, v_end)))
            right = not any(ld[0] == "force" and a + 0.55 * (b - a) < ld[2] <= b + 0.2 for ld in loads)      # beside the label of F
            out.append(_t(X(b) if right else X(a), y0 - 32, "q", c.load, 13, "end" if right else "start"))
    imax = max(range(len(w)), key=lambda k: abs(w[k]))
    out.append(_move(lambda t: (0.0, w[imax] * env(t)), _t(xs[imax] + 9, y0 + 16 if w[imax] >= 0 else y0 - 8, "w", c.acc, 12,
                                                              "start")))
    out.append(_moment_line(xs, m, x0, x1, yb, c))
    out.append(_t(x0 - 8, yb + 12, "M", c.acc, 12, "end"))
    if spans:
        cuts = [0.0] + [sum(spans[:i + 1]) for i in range(len(spans))]
        for i in range(len(spans)):
            out.append(_dim_h(X(cuts[i]), X(cuts[i + 1]), 154, f"L_{i + 1}", c, size=11, ext=(140, 158)))
    else:
        out.append(_dim_h(x0, x1, 154, "L", c, ext=(140, 158)))
    return "".join(out)


# ---------------------------------------------------------------------------------------------------------- drawings
def _beam(c: _C) -> str:
    if c.v:
        ln = c.num("length", 1.0, 1e-9)
        bcs = ("free", "pinned", "fixed", "guided")
        inner = [min(0.97, max(0.03, x / ln)) for x in (c.v.get("inner") or [])[:6] if isinstance(x, (int, float))] \
            if isinstance(c.v.get("inner"), list) else []
        return _beam_live(c, ln, c.word("left", bcs, "pinned"), c.word("right", bcs, "pinned"), inner)
    x0, x1, y0 = 50.0, 340.0, 60.0
    xf, qa, qb, F, q = 160.0, 240.0, 325.0, 1.0, 0.012
    xs = _linspace(x0, x1, 120)
    L = x1 - x0
    # statics: reactions and the moment line
    rq = q * (qb - qa)
    xq = (qa + qb) / 2
    rb = (F * (xf - x0) + rq * (xq - x0)) / L
    ra = F + rq - rb

    def moment(x: float) -> float:
        m = ra * (x - x0) - F * max(0.0, x - xf)
        if x > qa:
            m -= q * (min(x, qb) - qa) * (x - (qa + min(x, qb)) / 2)
        return m
    m = [moment(x) for x in xs]
    w = _normalized(_defl_from_moment(xs, m), 15.0)
    wd = lambda x: w[min(range(len(xs)), key=lambda k: abs(xs[k] - x))]
    out = [_line(x0, y0, x1, y0, c.mut, 1.0, "4,3"), _bent(list(zip(xs, w)), y0, 4.5, c)]
    out.append(_pin(x0, y0 + 3, c) + _roller(x1, y0 + 3, c))
    out.append(_move(lambda t: (0.0, wd(xf) * env(t) - 10 * (1 - env(t))),
                     _arrow(xf, y0 - 42, xf, y0 - 4, c.load, 2.2) + _t(xf + 8, y0 - 30, "F", c.load, 13, "start")))
    out.append(_q_row(_linspace(qa, qb, 6), y0 - 26, y0 - 4, wd, c))
    out.append(_t(qb + 8, y0 - 27, "q", c.load, 13, "start"))
    imax = max(range(len(w)), key=lambda k: w[k])
    out.append(_move(lambda t: (0.0, w[imax] * env(t)), _t(xs[imax] + 9, y0 + 16, "w", c.acc, 12, "start")))
    # moment diagram (sagging drawn below its base line)
    yb = 106.0
    out.append(_moment_line(xs, _normalized(m, 26.0), x0, x1, yb, c))
    out.append(_t(x0 - 8, yb + 12, "M", c.acc, 12, "end"))
    out.append(_dim_h(x0, x1, 154, "L", c, ext=(140, 158)))
    return "".join(out)


def _torque_marks(xt: float, y0: float, v: float, c: _C) -> str:
    """A torque on a shaft at xt: an arrow round the axis (its sense by the sign) and T."""
    s = 1 if v >= 0 else -1
    arc = (f'<path d="M{_n(xt + 3)},{_n(y0 - 15 * s)} A5,15 0 0 1 {_n(xt + 3)},{_n(y0 + 15 * s)}" fill="none" '
           f'stroke="{c.load}" stroke-width="2.0"/>' + _head(xt + 1, y0 + 16 * s, -0.55, 0.85 * s, c.load, 7, 3.2))
    return _grow(lambda t: 0.7 + 0.3 * env(t), xt + 5, y0, arc) + _t(xt + 10, y0 - 17, "T", c.load, 12, "start")


def _beam_torsion(c: _C) -> str:
    """A shaft on its supports with the forces and the torques of the form; under it the moment line M and the torque T."""
    x0, x1, y0, ym, yt = 46.0, 354.0, 50.0, 100.0, 140.0
    ln = c.num("length", 1.0, 1e-9)
    bcs = ("free", "pinned", "fixed", "guided")
    left, right = c.word("left", bcs, "pinned"), c.word("right", bcs, "pinned")
    held = c.word("twist_held", ("left", "right", "both"), "left")
    loads = _beam_loads(c, ln) if c.v else [("force", 1.0, 0.35, 0.35, 1.0)]
    torques = []
    for tq in (c.v.get("torques") if isinstance(c.v.get("torques"), list) else [])[:6]:
        v, x = (tq.get("value"), tq.get("x", 0.0)) if isinstance(tq, dict) else (None, None)
        if isinstance(v, (int, float)) and not isinstance(v, bool) and v and isinstance(x, (int, float)) and math.isfinite(x):
            torques.append((float(v), min(1.0, max(0.0, x / ln))))
    if not c.v:
        torques = [(1.0, 0.35), (-1.0, 0.8)]
    X = lambda s: x0 + (x1 - x0) * s
    res = _beam_fe(loads, left, right, []) if loads else None
    n = 120
    xs = _linspace(x0, x1, n + 1)
    w, m = (_normalized(res[0], 10.0), _normalized(res[1], 18.0)) if res else ([0.0] * (n + 1), [0.0] * (n + 1))
    wd = lambda x: w[min(n, max(0, round((x - x0) / (x1 - x0) * n)))]
    out = [_line(x0 - 8, y0, x1 + 14, y0, c.mut, 0.9, "8,3,2,3")]
    out.append(_bent(list(zip(xs, w)), y0, 9.0, c))
    out.append(_support(left, x0, y0 + 2, -1, c) + _support(right, x1, y0 + 2, 1, c))
    for kind, v, a, _b, v_end in loads:
        if kind == "force":
            tip, tail = (y0 - 6, y0 - 40) if v > 0 else (y0 - 40, y0 - 6)
            out.append(_move(lambda t, x=X(a): (0.0, wd(x) * env(t) - 8 * (1 - env(t))),
                             _arrow(X(a), tail, X(a), tip, c.load, 2.2) + _t(X(a) - 6, y0 - 30, "F", c.load, 13, "end")))
        elif kind == "moment":
            out.append(_turn(lambda t: 10 * env(t), X(a), y0, _arc_arrow(X(a), y0, 16, 200, -20, c.load, 2.0)))
        elif _b - a > 1e-3:
            out.append(_q_row(_linspace(X(a), X(_b), max(2, round(1 + 12 * (_b - a)))), y0 - 26, y0 - 6, wd, c,
                              size=_intensity(X(a), X(_b), v, v_end)))
    for v, a in torques:
        out.append(_torque_marks(X(a), y0, v, c))
    for side, x in (("left", x0), ("right", x1)):                      # the end that holds the twist
        if held in (side, "both"):
            out.append(_rect(x - 4, y0 - 9, 8, 18, c.acc, c.acc, 1.2, fop=c.soft))
    # the moment line and the torque line
    out.append(_moment_line(xs, m, x0, x1, ym, c))
    out.append(_t(x0 - 8, ym + 5, "M", c.acc, 12, "end"))
    total = sum(v for v, _a in torques)
    ra = -total if held == "left" else 0.0 if held == "right" else -sum(v * (1 - a) for v, a in torques)
    pts, tval = [], -ra
    cuts = sorted(torques, key=lambda t: t[1])
    xa = 0.0
    for v, a in cuts:
        pts += [(X(xa), tval), (X(a), tval)]
        tval -= v
        xa = a
    pts += [(X(xa), tval), (X(1.0), tval)]
    peak = max([abs(p[1]) for p in pts] + [1e-12])
    tdia = _path(_poly([(x0, yt)] + [(x, yt - 14 * v / peak) for x, v in pts] + [(x1, yt)], closed=True),
                 c.load, 1.3, c.load, fop=c.soft * 0.8, extra=NSS)
    out.append(_line(x0, yt, x1, yt, c.mut, 1.0) + _scale(lambda t: (1.0, env(t)), 0.0, yt, tdia))
    out.append(_t(x0 - 8, yt + 5, "T", c.load, 12, "end"))
    out.append(_dim_h(x0, x1, 164, "L", c, size=11, ext=(150, 166)))
    return "".join(out)


def _continuous_beam(c: _C) -> str:
    spans = [float(x) for x in (c.v.get("spans") or [])[:6] if isinstance(x, (int, float)) and not isinstance(x, bool)
             and 0 < x < math.inf] if isinstance(c.v.get("spans"), list) else []
    if spans:
        big = max(spans)
        spans = [max(x, 0.12 * big) for x in spans]                 # a short span stays visible
        fr = [x / sum(spans) for x in spans]
        return _beam_live(c, sum(spans), c.word("left", ("pinned", "fixed"), "pinned"),
                          c.word("right", ("pinned", "fixed"), "pinned"), [sum(fr[:i + 1]) for i in range(len(fr) - 1)], fr)
    y0 = 56.0
    sup = [40.0, 149.0, 258.0, 367.0]
    Ls = sup[1] - sup[0]
    mom = [(0.0, -0.1), (-0.1, -0.1), (-0.1, 0.0)]        # support moments / (q L²), three equal spans
    xs_all, w_all, m_all = [], [], []
    for (ma, mb), xa in zip(mom, sup):
        for u in _linspace(0.0, 1.0, 40):
            w = (u * (1 - 2 * u * u + u ** 3) / 24.0 + u * (1 - u) / 6.0 * (ma * (2 - u) + mb * (1 + u)))
            xs_all.append(xa + u * Ls)
            w_all.append(w)
            m_all.append(ma * (1 - u) + mb * u + 0.5 * u * (1 - u))
    w_px = _normalized(w_all, 13.0)
    m_px = _normalized(m_all, 18.0)

    wd = lambda x: w_px[min(range(len(xs_all)), key=lambda k: abs(xs_all[k] - x))]
    out = [_line(sup[0], y0, sup[-1], y0, c.mut, 1.0, "4,3"), _bent(list(zip(xs_all, w_px)), y0, 4.5, c)]
    out.append(_pin(sup[0], y0 + 3, c) + "".join(_roller(x, y0 + 3, c) for x in sup[1:]))
    out.append(_q_row(_linspace(sup[0] + 6, sup[-1] - 6, 20), y0 - 24, y0 - 4, wd, c))
    out.append(_t(sup[-1] + 2, y0 - 31, "q", c.load, 13, "end"))
    yb = 104.0
    out.append(_moment_line(xs_all, m_px, sup[0], sup[-1], yb, c))
    out.append(_t(sup[0] - 6, yb + 12, "M", c.acc, 12, "end"))
    for i, lab in enumerate(("L_1", "L_2", "L_3")):
        out.append(_dim_h(sup[i], sup[i + 1], 152, lab, c))
    out.append(_line(sup[0], 130, sup[0], 156, c.mut, 0.8) + "".join(_line(x, 130, x, 156, c.mut, 0.8) for x in sup[1:]))
    return "".join(out)


def _depth(c: _C) -> float:
    """The depth of the section of the form (dims h, D or d, else the first number of the profile name); 0 if unknown."""
    for k in ("h", "D", "d", "a"):
        v = c.num(f"section.dims.{k}", 0.0, 0.0)
        if v > 0:
            return v
    m = re.search(r"\d+(\.\d+)?", str(_pick(c.v, "section.profile") or ""))
    return float(m[0]) if m else 0.0


def _curved_beam(c: _C) -> str:
    ox, oy, ri, ro = 104.0, 136.0, 44.0, 80.0
    big_r, h = c.num("R", 0.0, 0.0), _depth(c)
    if big_r > 0 and h > 0:                                          # the radius ratio of the bar
        ri = ro * min(0.85, max(0.2, (big_r - h / 2) / (big_r + h / 2)))
    rn = (ro - ri) / math.log(ro / ri)           # neutral radius of a rectangle
    rc = (ri + ro) / 2
    out = []
    band = (f"M{_n(ox - ro)},{_n(oy)} A{_n(ro)},{_n(ro)} 0 0 1 {_n(ox + ro)},{_n(oy)} L{_n(ox + ri)},{_n(oy)} "
            f"A{_n(ri)},{_n(ri)} 0 0 0 {_n(ox - ri)},{_n(oy)} Z")
    out.append(_path(band, c.fg, 1.8, c.fg, fop=0.08))
    out.append(_path(f"M{_n(ox - rc)},{_n(oy)} A{_n(rc)},{_n(rc)} 0 0 1 {_n(ox + rc)},{_n(oy)}", c.mut, 1.0,
                     dash="8,3,2,3"))
    # fixed left end
    out.append(_line(ox - ro - 6, oy + 1, ox - ri + 6, oy + 1, c.acc, 2.2))
    x = ox - ro - 3
    while x <= ox - ri + 6:
        out.append(_line(x, oy + 1, x - 5, oy + 7, c.mut, 1.0))
        x += 6
    # centre, radius
    out.append(_line(ox - 4, oy, ox + 4, oy, c.mut, 1.2) + _line(ox, oy - 4, ox, oy + 4, c.mut, 1.2))
    a = math.radians(128)
    out.append(_line(ox, oy, ox + rc * math.cos(a), oy - rc * math.sin(a), c.mut, 1.0)
               + _head(ox + rc * math.cos(a), oy - rc * math.sin(a), math.cos(a), -math.sin(a), c.mut, 6, 2.6))
    out.append(_t(ox - 20, oy - 34, "R", c.mut, 12))
    out.append(_t(ox + 10, oy + 14, "O", c.mut, 11, italic=False))
    # loads on the right end
    xe = ox + rc
    out.append(_move(lambda t: (0.0, 5 * env(t)), _arrow(xe, oy + 2, xe, oy + 24, c.load, 2.2)
                     + _t(xe - 7, oy + 24, "N", c.load, 13, "end")))
    out.append(_turn(lambda t: 8 * env(t), xe, oy, _arc_arrow(xe, oy, 25, -45, 32, c.load, 2.0)))
    out.append(_t(xe + 30, oy - 12, "M", c.load, 13, "start"))
    # stress across the section: hyperbolic (Winkler-Bach) against the linear (straight bar), inner fibre peak
    gx0, gx1, gy = 248.0, 372.0, 92.0
    out.append(_arrow(236, gy, 388, gy, c.mut, 1.0, 6, 2.6) + _arrow(gx0 - 12, 158, gx0 - 12, 18, c.mut, 1.0, 6, 2.6))
    out.append(_t(386, gy + 14, "r", c.mut, 12, "end") + _t(gx0 - 18, 24, "σ", c.mut, 13, "end"))
    sig = []
    for i in range(41):
        r = ri + (ro - ri) * i / 40
        sig.append((gx0 + (gx1 - gx0) * i / 40, (r - rn) / r))
    peak = max(abs(s) for _, s in sig)
    curve = [(x, gy + 60 * s / peak) for x, s in sig]          # the inner fibre carries the peak (drawn up)
    # a straight bar of the same section: linear, zero at the centroid, the same resultant moment (about 0.8 of the peak)
    lin = [(gx0, gy - 46), (gx1, gy + 46)]
    dia = (_path(_poly([(gx0, gy)] + curve + [(gx1, gy)], closed=True), c.acc, 1.6, c.acc, fop=c.soft, extra=NSS)
           + _path(_poly(lin), c.mut, 1.1, dash="4,3", extra=NSS))
    out.append(_scale(lambda t: (1.0, env(t)), 0.0, gy, dia))
    out.append(_line(gx0, gy - 3, gx0, gy + 3, c.mut, 1) + _line(gx1, gy - 3, gx1, gy + 3, c.mut, 1))
    out.append(_t(gx0 - 4, gy + 15, "r_i", c.mut, 11, "end") + _t(gx1 + 2, gy - 7, "r_o", c.mut, 11, "start"))
    out.append(_t(gx0 + 20, gy - 50, "σ_i", c.acc, 12, "start"))
    return "".join(out)


def _ring(c: _C) -> str:
    cx, cy, r = 200.0, 85.0, 52.0
    sx, sy = 0.075, 0.095                     # ovalisation at the full load
    out = [_circle(cx, cy, r, c.mut, w=1.0, dash="4,3")]
    big_r, h = c.num("R", 0.0, 0.0), _depth(c)
    wall = min(20.0, max(3.0, r * h / big_r)) if big_r > 0 and h > 0 else 6.0
    ring = _circle(cx, cy, r, c.fg, w=wall, extra=NSS)
    out.append(_scale(lambda t: (1 + sx * env(t), 1 - sy * env(t)), cx, cy, ring))
    out.append(_line(cx - 4, cy, cx + 4, cy, c.mut, 1.2) + _line(cx, cy - 4, cx, cy + 4, c.mut, 1.2))
    a = math.radians(-35)
    out.append(_line(cx, cy, cx + (r - 4) * math.cos(a), cy - (r - 4) * math.sin(a), c.mut, 1.0)
               + _head(cx + (r - 4) * math.cos(a), cy - (r - 4) * math.sin(a), math.cos(a), -math.sin(a), c.mut, 6, 2.6))
    out.append(_t(cx + 24, cy + 9, "R", c.mut, 12))
    top, bot = cy - r - 4, cy + r + 4
    out.append(_move(lambda t: (0.0, r * sy * env(t) - 6 * (1 - env(t))),
                     _arrow(cx, top - 24, cx, top, c.load, 2.4) + _t(cx + 9, top - 10, "F", c.load, 13, "start")))
    out.append(_move(lambda t: (0.0, -r * sy * env(t) + 6 * (1 - env(t))),
                     _arrow(cx, bot + 24, cx, bot, c.load, 2.4) + _t(cx + 9, bot + 18, "F", c.load, 13, "start")))
    # change of the horizontal diameter
    for s in (-1, 1):
        xe = cx + s * (r + 6)
        out.append(_move(lambda t, s=s: (s * r * sx * env(t), 0.0),
                         _arrow(xe, cy, xe + s * 14, cy, c.acc, 1.6, 6, 2.8)))
    out.append(_t(cx + r + 26, cy - 8, "δ", c.acc, 12))
    return "".join(out)


TORSION_SHAPES = ("circle", "tube", "ellipse", "rectangle", "open", "closed")


def _torsion_cut(shape: str, sx: float, sy: float, c: _C) -> tuple[str, list[tuple[float, float, float, float]]]:
    """The cross-section of the torsion calculator drawn for its shape, and where the largest shear stress acts:
    [(x, y, direction x, direction y)] (tangential arrows)."""
    fill = dict(stroke=c.fg, fill=c.fg, w=1.8, fop=0.08)
    if shape in ("circle", "tube"):
        r = 30.0
        out = _circle(sx, sy, r, **fill)
        if shape == "tube":
            D, t = c.num("D", 0.0, 0.0), c.num("wall", 0.0, 0.0)
            ri = r * min(0.9, max(0.3, 1 - 2 * t / D)) if D > 0 and t > 0 else r * 0.62
            out += _circle(sx, sy, ri, c.fg, c.bg, 1.6)
        pts = []
        for ang in (90, 0, 270, 180):
            a = math.radians(ang)
            pts.append((sx + r * math.cos(a), sy - r * math.sin(a), -math.sin(a), -math.cos(a)))
        return out, pts
    a_, b_ = c.num("a", 0.0, 0.0), c.num("b", 0.0, 0.0)
    ratio = min(3.0, max(1 / 3, a_ / b_)) if a_ > 0 and b_ > 0 else 1.6
    if shape == "ellipse":
        rx, ry = (34.0, 34.0 / ratio) if ratio >= 1 else (34.0 * ratio, 34.0)
        out = (f'<ellipse cx="{_n(sx)}" cy="{_n(sy)}" rx="{_n(rx)}" ry="{_n(ry)}" fill="{c.fg}" fill-opacity="0.08" '
               f'stroke="{c.fg}" stroke-width="1.8"/>')
        if rx >= ry:                                   # the peak at the ends of the minor axis
            return out, [(sx, sy - ry, -1.0, 0.0), (sx, sy + ry, 1.0, 0.0)]
        return out, [(sx - rx, sy, 0.0, -1.0), (sx + rx, sy, 0.0, 1.0)]
    if shape == "rectangle":
        w, h = (64.0, 64.0 / ratio) if ratio >= 1 else (64.0 * ratio, 64.0)
        out = _rect(sx - w / 2, sy - h / 2, w, h, c.fg, c.fg, 1.8, fop=0.08)
        if w >= h:                                     # the peak in the middle of the long sides
            return out, [(sx, sy - h / 2, -1.0, 0.0), (sx, sy + h / 2, 1.0, 0.0)]
        return out, [(sx - w / 2, sy, 0.0, -1.0), (sx + w / 2, sy, 0.0, 1.0)]
    if shape == "open":                                 # thin strips: an I of three plates, the stress along each face
        b, h, tf, tw = 52.0, 60.0, 6.0, 5.0
        yt, yb = sy - h / 2, sy + h / 2
        prof = [(sx - b / 2, yt), (sx + b / 2, yt), (sx + b / 2, yt + tf), (sx + tw / 2, yt + tf), (sx + tw / 2, yb - tf),
                (sx + b / 2, yb - tf), (sx + b / 2, yb), (sx - b / 2, yb), (sx - b / 2, yb - tf), (sx - tw / 2, yb - tf),
                (sx - tw / 2, yt + tf), (sx - b / 2, yt + tf)]
        return _polygon(prof, c.fg, c.fg, 1.8, fop=0.08), [(sx - 8, yt, 1.0, 0.0), (sx + 8, yt + tf, -1.0, 0.0),
                                                            (sx - 8, yb - tf, 1.0, 0.0), (sx + 8, yb, -1.0, 0.0)]
    # closed thin-walled: a box, the shear flow round the mid-line
    w, h, t = 62.0, 46.0, 5.0
    out = (_rect(sx - w / 2, sy - h / 2, w, h, c.fg, c.fg, 1.8, fop=0.08)
           + _rect(sx - w / 2 + t, sy - h / 2 + t, w - 2 * t, h - 2 * t, c.fg, c.bg, 1.6))
    m = t / 2
    return out, [(sx, sy - h / 2 + m, -1.0, 0.0), (sx - w / 2 + m, sy, 0.0, 1.0), (sx, sy + h / 2 - m, 1.0, 0.0),
                 (sx + w / 2 - m, sy, 0.0, -1.0)]


def _torsion_section(c: _C) -> str:
    shape = c.word("shape", TORSION_SHAPES, "tube")
    round_ = shape in ("circle", "tube", "ellipse")
    x0, x1, yc, rr = 52.0, 232.0, 82.0, 24.0
    out = [_wall(x0, yc - 40, yc + 40, c)]
    out.append(_line(x0, yc - rr, x1, yc - rr, c.fg, 1.8) + _line(x0, yc + rr, x1, yc + rr, c.fg, 1.8))
    if round_:
        out.append(f'<ellipse cx="{_n(x1)}" cy="{_n(yc)}" rx="8" ry="{_n(rr)}" fill="{c.fg}" fill-opacity="0.08" '
                   f'stroke="{c.fg}" stroke-width="1.8"/>')
        if shape == "tube":
            out.append(f'<ellipse cx="{_n(x1)}" cy="{_n(yc)}" rx="5" ry="{_n(rr * 0.62)}" fill="{c.bg}" '
                       f'stroke="{c.fg}" stroke-width="1.4"/>')
    else:                                              # a prismatic bar: the end face seen obliquely
        face = [(x1 - 6, yc - rr), (x1 + 6, yc - rr + 6), (x1 + 6, yc + rr + 6), (x1 - 6, yc + rr)]
        out.append(_polygon(face, c.fg, c.fg, 1.8, fop=0.08))
        out.append(_line(x0, yc - rr, x0 + 12, yc - rr + 6, c.fg, 1.0) + _line(x0 + 12, yc - rr + 6, x1 + 6, yc - rr + 6, c.fg, 1.0, "3,3"))
    out.append(_line(x0 - 6, yc, x1 + 22, yc, c.mut, 0.9, "8,3,2,3"))
    # a surface line twisting into a helix (shear angle γ, twist φ)
    out.append(_line(x0, yc + rr * 0.55, x1, yc + rr * 0.55, c.mut, 1.0, "4,3"))
    gen = _line(x0, yc + rr * 0.55, x1, yc + rr * 0.55, c.acc, 2.0)
    out.append(_turn(lambda t: -4.5 * env(t), x0, yc + rr * 0.55, gen))
    out.append(_t(x0 + 46, yc + rr * 0.55 - 5, "γ", c.acc, 12))
    out.append(_turn(lambda t: -35 * env(t), x1, yc, _line(x1, yc, x1, yc + rr - 2, c.acc, 1.8)))
    out.append(_t(x1 - 12, yc + 14, "φ", c.acc, 12))
    # torque
    tq = (f'<path d="M{_n(x1 + 20)},{_n(yc - 30)} A10,30 0 0 1 {_n(x1 + 20)},{_n(yc + 30)}" fill="none" '
          f'stroke="{c.load}" stroke-width="2.2"/>' + _head(x1 + 18, yc + 31, -0.55, 0.85, c.load, 8, 3.6))
    out.append(_grow(lambda t: 0.7 + 0.3 * env(t), x1 + 25, yc, tq))
    out.append(_t(x1 + 40, yc - 22, "T", c.load, 13, "start"))
    out.append(_dim_h(x0, x1, 136, "L", c, ext=(yc + rr + 4, 140)))
    # the cross-section of the chosen shape with the largest shear stresses
    sx, sy = 335.0, 66.0
    cut, pts = _torsion_cut(shape, sx, sy, c)
    out.append(cut)
    out.append(_line(sx - 4, sy, sx + 4, sy, c.mut, 1.0) + _line(sx, sy - 4, sx, sy + 4, c.mut, 1.0))
    taus = ""
    for px, py, tx, ty in pts:
        taus += _grow(lambda t: 0.05 + 0.95 * env(t), px, py, _arrow(px - 7 * tx, py - 7 * ty, px + 7 * tx, py + 7 * ty,
                                                                     c.acc, 1.6, 6, 2.8))
    out.append(taus)
    out.append(_t(sx + 44, sy - 22, "τ" if shape != "closed" else "q", c.acc, 13, "start"))
    # the shapes the calculator knows; the chosen one stands out
    yb, x = 132.0, 284.0
    for k in TORSION_SHAPES:
        col, w = (c.acc, 2.0) if k == shape else (c.mut, 1.2)
        if k == "circle":
            out.append(_circle(x + 7, yb, 7, col, w=w))
        elif k == "tube":
            out.append(_circle(x + 7, yb, 7, col, w=w) + _circle(x + 7, yb, 4, col, w=w * 0.8))
        elif k == "ellipse":
            out.append(f'<ellipse cx="{_n(x + 8)}" cy="{_n(yb)}" rx="9" ry="5.5" fill="none" stroke="{col}" stroke-width="{_n(w)}"/>')
        elif k == "rectangle":
            out.append(_rect(x, yb - 6, 16, 12, col, sw=w))
        elif k == "open":
            out.append(_path(f"M{_n(x)},{_n(yb - 7)} H{_n(x + 14)} M{_n(x + 7)},{_n(yb - 7)} V{_n(yb + 7)} M{_n(x)},{_n(yb + 7)} "
                             f"H{_n(x + 14)}", col, w + 0.3))
        else:
            out.append(_rect(x, yb - 7, 16, 14, col, sw=w) + _rect(x + 3, yb - 4, 10, 8, col, sw=w * 0.8))
        x += 19 if k != "ellipse" else 21
    return "".join(out)


_MODES = {                     # buckling modes of the column cases, s = 0 at the head, 1 at the foot (first word)
    "pinned-pinned": lambda s: math.sin(math.pi * s),
    "fixed-free": lambda s: 1 - math.sin(math.pi / 2 * s),
    "fixed-pinned": lambda s: (math.sin(4.4934 * s) - s * math.sin(4.4934)) / 1.6,
    "fixed-fixed": lambda s: (1 - math.cos(2 * math.pi * s)) / 2,
}


def _column(c: _C) -> str:
    xc, yt, yb = 140.0, 30.0, 140.0
    n = 40
    case = c.word("case", _MODES, "pinned-pinned")
    foot, head = case.split("-")
    pts = [(_MODES[case](i / n) * 13.0, yt + (yb - yt) * i / n) for i in range(n + 1)]
    out = [_line(xc, yt, xc, yb, c.mut, 1.0, "4,3")]
    col = _path(_poly(pts), c.fg, 5.0, extra=NSS)
    out.append(f'<g transform="translate({_n(xc)},0)">{_scale(lambda t: (env(t), 1.0), 0.0, 0.0, col)}</g>')
    if foot == "fixed":
        out.append(_line(xc - 16, yb, xc + 16, yb, c.acc, 2.4) + _ground(xc - 16, xc + 16, yb + 1.5, c))
    else:
        out.append(_polygon([(xc, yb + 3), (xc - 10, yb + 17), (xc + 10, yb + 17)], c.acc, c.acc, 1.6, fop=c.soft)
                   + _circle(xc, yb + 3, 2.6, c.acc, c.bg, 1.5) + _ground(xc - 15, xc + 15, yb + 18.5, c))
    # top: guided sideways (pinned, free to move along the axis); fixed also holds the slope; free has nothing
    for s in ((-1, 1) if head != "free" else ()):
        gx = xc + s * 8
        out.append(_line(gx, yt - 4, gx, yt + 12, c.acc, 2.0))
        y = yt - 2
        while y <= yt + 12:
            out.append(_line(gx, y, gx + s * 5, y - 5, c.mut, 1.0))
            y += 5
    if head == "fixed":
        out.append(_line(xc - 6, yt + 6, xc + 6, yt + 6, c.acc, 2.4))
    out.append(_move(lambda t: (0.0, -8 * (1 - env(t))), _arrow(xc, 4, xc, yt - 2, c.load, 2.4)
                     + _t(xc + 16, 18, "N_Ed", c.load, 13, "start")))
    out.append(_dim_v(96, yt, yb, "L", c, ext=(xc - 12, 92)))
    sw = max(range(n + 1), key=lambda i: abs(pts[i][0]))
    out.append(_move(lambda t: (pts[sw][0] * env(t), 0.0), _t(xc + 10, pts[sw][1] + 4, "w", c.acc, 12, "start")))
    # buckling curve χ(λ̄) against the Euler hyperbola
    gx, gy, gw, gh = 238.0, 140.0, 140.0, 110.0
    out.append(_arrow(gx, gy, gx + gw + 8, gy, c.mut, 1.0, 6, 2.6) + _arrow(gx, gy, gx, gy - gh - 10, c.mut, 1.0, 6, 2.6))
    out.append(_t(gx - 6, gy - gh - 2, "χ", c.mut, 13, "end") + _t(gx + gw + 6, gy + 15, "λ̄", c.mut, 13, "end"))

    def chi(lam: float, alpha=0.34) -> float:
        phi = 0.5 * (1 + alpha * (lam - 0.2) + lam * lam)
        return min(1.0, 1.0 / (phi + math.sqrt(max(phi * phi - lam * lam, 0.0))))
    lx = lambda lam: gx + lam / 2.6 * gw
    ly = lambda ch: gy - ch * (gh - 12)
    eul = [(lx(lam), ly(min(1.0, 1 / lam ** 2))) for lam in _linspace(1.0, 2.6, 30)]
    out.append(_path(_poly([(lx(0), ly(1))] + eul), c.mut, 1.1, dash="4,3"))
    cur = [(lx(lam), ly(chi(lam))) for lam in _linspace(0.0, 2.6, 50)]
    out.append(_path(_poly(cur), c.acc, 2.0))
    out.append(_line(gx - 3, ly(1), gx + 3, ly(1), c.mut, 1.0) + _t(gx - 6, ly(1) + 4, "1", c.mut, 11, "end", False))
    # the working point travels along the curve as the slenderness grows with the load
    lam0 = 1.15
    out.append(_line(lx(lam0), gy, lx(lam0), ly(chi(lam0)), c.mut, 0.8, "3,3")
               + _line(gx, ly(chi(lam0)), lx(lam0), ly(chi(lam0)), c.mut, 0.8, "3,3"))
    out.append(_circle(lx(lam0), ly(chi(lam0)), 4.0, c.acc, c.acc, 1.2))
    return "".join(out)


def _bolt_joint(c: _C) -> str:
    xc = 112.0
    out = []
    # clamped plates with the hole
    for (y, h, flip) in ((60.0, 26.0, False), (86.0, 26.0, True)):
        for (x, w) in ((40.0, xc - 11 - 40), (xc + 11, 184 - xc - 11)):
            out.append(_rect(x, y, w, h, c.fg, c.fg, 1.5, fop=0.05) + _hatch_rect(x, y, w, h, c.mut, 7, 0.7, flip))
    # bolt: head, shank with thread, nut
    bolt = (_rect(xc - 19, 46, 38, 14, c.fg, c.acc, 1.5, fop=c.soft, rx=1.5)
            + _rect(xc - 8, 60, 16, 76, c.fg, c.acc, 1.5, fop=c.soft)
            + _rect(xc - 19, 112, 38, 15, c.fg, c.acc, 1.5, fop=c.soft, rx=1.5)
            + "".join(_line(xc - 8, y, xc + 8, y - 2, c.mut, 0.8) for y in (130, 133.5)))
    out.append(_scale(lambda t: (1.0, 1 + 0.025 * env(t)), xc, 86, bolt))
    out.append(_line(xc, 38, xc, 146, c.mut, 0.8, "8,3,2,3"))
    out.append(_t(xc + 22, 42, "F_M", c.acc, 12, "start"))
    # working load (axial) and transverse load
    for xa in (52.0, 172.0):
        out.append(_move(lambda t: (0.0, -6 * env(t)), _arrow(xa, 58, xa, 32, c.load, 2.0)))
        out.append(_move(lambda t: (0.0, 6 * env(t)), _arrow(xa, 114, xa, 140, c.load, 2.0)))
    out.append(_t(60, 38, "F_A", c.load, 12, "start") + _t(60, 140, "F_A", c.load, 12, "start"))
    out.append(_move(lambda t: (5 * env(t), 0.0), _arrow(186, 73, 210, 73, c.load, 2.0)
                     + _t(198, 66, "F_Q", c.load, 12)))
    out.append(_move(lambda t: (-5 * env(t), 0.0), _arrow(38, 99, 14, 99, c.load, 2.0)))
    # joint diagram: bolt line rising, plate line falling, preload F_M at the cross; F_A shares it
    ox, oy = 236.0, 148.0
    out.append(_arrow(ox, oy, ox + 152, oy, c.mut, 1.0, 6, 2.6) + _arrow(ox, oy, ox, 18, c.mut, 1.0, 6, 2.6))
    out.append(_t(ox + 150, oy + 15, "f", c.mut, 12, "end") + _t(ox - 5, 26, "F", c.mut, 12, "end"))
    px, py, pe = 324.0, 74.0, 372.0        # preload point, end of the plate line (the plates are stiffer)
    kb, kp = (oy - py) / (px - ox), (oy - py) / (pe - px)
    out.append(_line(ox, oy, px + 30, py - 30 * kb, c.fg, 1.8))                       # bolt
    out.append(_line(px - 6, py - 6 * kp, pe, oy, c.acc, 1.8))                         # clamped parts
    out.append(_line(ox, py, px, py, c.mut, 0.8, "3,3") + _t(ox + 4, py - 5, "F_M", c.mut, 11, "start"))
    du = 22.0
    p1 = (px + du, py - du * kb)
    p2 = (px + du, py + du * kp)
    work = (_line(p1[0], p1[1], p2[0], p2[1], c.load, 2.6) + _circle(p1[0], p1[1], 2.6, c.load, c.load)
            + _circle(p2[0], p2[1], 2.6, c.load, c.load))
    out.append(_grow(env, px, py, work))
    out.append(_circle(px, py, 3, c.fg, c.bg, 1.5))
    out.append(_t(p1[0] + 8, (p1[1] + p2[1]) / 2 + 4, "F_A", c.load, 12, "start"))
    return "".join(out)


def _bolt_group(c: _C) -> str:
    cx, cy = 190.0, 84.0
    bolts = [(130.0, 40.0), (250.0, 40.0), (130.0, 84.0), (250.0, 84.0), (130.0, 128.0), (250.0, 128.0)]
    rb, far = 7.0, 1
    pts = [(float(p[0]), float(p[1])) for p in (c.v.get("points") if isinstance(c.v.get("points"), list) else [])[:40]
           if isinstance(p, (list, tuple)) and len(p) >= 2 and all(isinstance(q, (int, float)) and math.isfinite(q)
                                                                   for q in p[:2])]
    if pts:                       # the points of the form (y right, z up) fitted into 130..250 x 40..128
        ys, zs = [p[0] for p in pts], [p[1] for p in pts]
        sc = min(120 / ((max(ys) - min(ys)) or 1e-9), 88 / ((max(zs) - min(zs)) or 1e-9), 1e9)
        my, mz = (max(ys) + min(ys)) / 2, (max(zs) + min(zs)) / 2
        bolts = [(190 + (y - my) * sc, 84 - (z - mz) * sc) for y, z in pts]
        cx, cy = sum(b[0] for b in bolts) / len(bolts), sum(b[1] for b in bolts) / len(bolts)
        gap = min((math.dist(a, b) for i, a in enumerate(bolts) for b in bolts[:i]), default=40.0)
        rb = min(7.0, max(2.5, gap / 2.6))
        far = max(range(len(bolts)), key=lambda i: math.dist(bolts[i], (cx, cy)))
    out = [_rect(104, 20, 172, 128, c.fg, c.fg, 1.8, fop=0.06, rx=6)]
    out.append(_line(cx - 7, cy, cx + 7, cy, c.acc, 1.6) + _line(cx, cy - 7, cx, cy + 7, c.acc, 1.6))
    rx, ry = (226, 58) if not pts else ((cx + bolts[far][0]) / 2 + 6, (cy + bolts[far][1]) / 2 - 4)
    out.append(_line(cx, cy, bolts[far][0], bolts[far][1], c.mut, 0.9, "3,3") + _t(rx, ry, "r", c.mut, 12))
    for bx, by in bolts:
        out.append(_circle(bx, by, rb, c.fg, c.bg, 1.6) + _line(bx - rb * 4 / 7, by, bx + rb * 4 / 7, by, c.mut, 0.9)
                   + _line(bx, by - rb * 4 / 7, bx, by + rb * 4 / 7, c.mut, 0.9))
    # loads at the centroid: shear V, moment M (counter-clockwise on screen), axial N out of the plane
    out.append(_move(lambda t: (0.0, -8 * (1 - env(t))), _arrow(cx, 102, cx, 138, c.load, 2.2)
                     + _t(cx + 8, 136, "V", c.load, 13, "start")))
    out.append(_turn(lambda t: 10 * env(t), cx, cy, _arc_arrow(cx, cy, 24, 200, 340, c.load, 2.0)))
    out.append(_t(cx - 30, cy - 20, "M", c.load, 13, "end"))
    out.append(_circle(cx + 16, cy + 6, 5, c.load, w=1.5) + _circle(cx + 16, cy + 6, 1.6, "none", c.load)
               + _t(cx + 24, cy + 10, "N", c.load, 12, "start"))
    # bolt reactions on the plate: V/n up plus M r / Σr² perpendicular to the radius
    sr2 = sum((bx - cx) ** 2 + (by - cy) ** 2 for bx, by in bolts) or 1.0
    for bx, by in bolts:
        dx, dy = bx - cx, by - cy
        # the plate turns counter-clockwise on screen under M: the bolts hold it clockwise
        vx, vy = -dy, dx
        k = 2600.0 / sr2
        fx, fy = vx * k, -6.0 + vy * k
        out.append(_grow(env, bx, by, _arrow(bx, by, bx + 3.4 * fx, by + 3.4 * fy, c.acc, 1.8, 6.5, 3.0)))
    out.append(_t(300, 140, "Q_i", c.acc, 12, "start"))
    out.append(_line(258, 132, 296, 136, c.mut, 0.6, "2,2"))
    return "".join(out)


def _weld(c: _C) -> str:
    out = []
    # the welded member (dashed) and its weld lines (thick), a C-shaped weld group
    xa, xb, ya, yb = 52.0, 150.0, 30.0, 140.0
    out.append(_path(_poly([(xb, ya), (214, ya), (214, yb), (xb, yb)]), c.mut, 1.0, dash="4,3"))
    welds = [((xa, ya), (xb, ya)), ((xa, yb), (xb, yb)), ((xa, ya), (xa, yb))]
    lens = [math.dist(p, q) for p, q in welds]
    cxw = sum(ln * (p[0] + q[0]) / 2 for (p, q), ln in zip(welds, lens)) / sum(lens)
    cyw = (ya + yb) / 2
    for p, q in welds:
        out.append(_line(p[0], p[1], q[0], q[1], c.fg, 5.0))
    out.append(_line(cxw - 6, cyw, cxw + 6, cyw, c.acc, 1.6) + _line(cxw, cyw - 6, cxw, cyw + 6, c.acc, 1.6))
    # eccentric shear: V at the free end, moment about the weld centroid
    xv = 200.0
    out.append(_line(cxw, cyw, xv, cyw, c.mut, 0.8, "3,3"))
    out.append(_move(lambda t: (0.0, -8 * (1 - env(t))), _arrow(xv, 58, xv, 100, c.load, 2.2)
                     + _t(xv - 8, 70, "V", c.load, 13, "end")))
    out.append(_turn(lambda t: 10 * env(t), cxw, cyw, _arc_arrow(cxw, cyw, 20, 200, -30, c.load, 1.8)))
    out.append(_t(cxw + 24, cyw - 18, "M", c.load, 13, "start"))
    out.append(_dim_h(cxw, xv, 156, "e", c, ext=(cyw + 4, 160)))
    # stresses in the welds (results): against V (up) plus against M (counter-clockwise on screen), ∝ the radius
    pts = [(xa + 14 + i * 22, ya) for i in range(5)] + [(xa + 14 + i * 22, yb) for i in range(5)] + \
          [(xa, ya + 22 + i * 22) for i in range(4)]
    rmax = max(math.hypot(x - cxw, y - cyw) for x, y in pts)
    for x, y in pts:
        dx, dy = x - cxw, y - cyw
        fx, fy = dy / rmax * 9.0, -dx / rmax * 9.0 - 4.0
        out.append(_grow(env, x, y, _arrow(x, y, x + 2.0 * fx, y + 2.0 * fy, c.acc, 1.5, 5.5, 2.6)))
    out.append(_t(xa - 8, ya - 4, "τ", c.acc, 12, "end"))
    # detail: fillet weld section with its throat a
    bx, by = 296.0, 142.0              # root
    leg = 46.0
    out.append(_rect(284, 26, 12, by - 26, c.fg, c.fg, 1.5, fop=0.06) + _hatch_rect(284, 26, 12, by - 26, c.mut, 6, 0.7))
    out.append(_rect(250, by, 140, 14, c.fg, c.fg, 1.5, fop=0.06) + _hatch_rect(250, by, 140, 14, c.mut, 6, 0.7, True))
    out.append(_polygon([(bx, by), (bx, by - leg), (bx + leg, by)], c.fg, c.fg, 1.5, fop=0.32))
    mx, my = bx + leg / 2, by - leg / 2
    out.append(_line(bx + 2, by - 2, mx - 4, my + 4, c.acc, 1.4) + _head(mx, my, 0.707, -0.707, c.acc, 6, 2.6)
               + _head(bx, by, -0.707, 0.707, c.acc, 6, 2.6))
    out.append(_t(mx + 8, my - 4, "a", c.acc, 13, "start"))
    out.append(_move(lambda t: (0.0, -8 * (1 - env(t))), _arrow(290, 4, 290, 22, c.load, 2.0)))
    out.append(_t(299, 16, "F", c.load, 12, "start"))
    out.append(_t(312, 64, "σ⊥, τ⊥, τ∥", c.mut, 11, "start"))
    return "".join(out)


def _plate(c: _C) -> str:
    x0, x1, y0 = 50.0, 246.0, 76.0
    xm, a = (x0 + x1) / 2, (x1 - x0) / 2
    xs = _linspace(x0, x1, 60)
    w = [16.0 * (1 - ((x - xm) / a) ** 2) ** 2 for x in xs]
    out = [_line(x0, y0, x1, y0, c.mut, 1.0, "4,3")]
    out.append(_bent(list(zip(xs, w)), y0, 6.0, c))
    for x, s in ((x0, -1), (x1, 1)):
        out.append(_wall(x, y0 - 20, y0 + 20, c, side=s))
    wd = lambda x: 16.0 * max(0.0, 1 - ((x - xm) / a) ** 2) ** 2
    out.append(_q_row(_linspace(x0 + 8, x1 - 8, 12), y0 - 30, y0 - 5, wd, c))
    out.append(_t(x1 - 4, y0 - 37, "q", c.load, 13, "end"))
    out.append(_move(lambda t: (0.0, 16 * env(t)), _t(xm + 8, y0 + 20, "w", c.acc, 12, "start")))
    out.append(_dim_h(xm, x1, 130, "a", c, ext=(y0 + 24, 134)))
    out.append(_line(xm, y0 - 34, xm, 134, c.mut, 0.8, "8,3,2,3"))
    out.append(_t(x1 + 12, y0 + 4, "t", c.mut, 11, "start"))
    # top views: circular and rectangular plates; deflection contours
    cx, cy, r = 302.0, 74.0, 34.0
    out.append(_circle(cx, cy, r, c.fg, c.fg, 1.8, fop=0.06))
    rings = "".join(_circle(cx, cy, rr, c.acc, w=1.1, extra=NSS) for rr in (8, 16, 24))
    out.append(_grow(lambda t: 0.05 + 0.95 * env(t), cx, cy, rings))
    out.append(_line(cx, cy, cx + r * 0.71, cy - r * 0.71, c.mut, 0.9) + _t(cx + 8, cy - 18, "a", c.mut, 11))
    rx, ry, rw, rh = 344.0, 52.0, 44.0, 64.0
    out.append(_rect(rx, ry, rw, rh, c.fg, c.fg, 1.8, fop=0.06))
    out.append(_grow(lambda t: 0.05 + 0.95 * env(t), rx + rw / 2, ry + rh / 2,
                     f'<ellipse cx="{_n(rx + rw / 2)}" cy="{_n(ry + rh / 2)}" rx="12" ry="18" fill="none" '
                     f'stroke="{c.acc}" stroke-width="1.1"{NSS}/>'))
    out.append(_t(rx + rw / 2, ry + rh + 15, "a", c.mut, 11) + _t(rx + rw + 3, ry + rh / 2 + 4, "b", c.mut, 11, "start"))
    return "".join(out)


def _section(c: _C) -> str:
    xc, yc = 118.0, 80.0
    h, b, tf, tw = 112.0, 84.0, 13.0, 9.0
    yt, ybm = yc - h / 2, yc + h / 2
    xl, xr = xc - b / 2, xc + b / 2
    prof = [(xl, yt), (xr, yt), (xr, yt + tf), (xc + tw / 2, yt + tf), (xc + tw / 2, ybm - tf), (xr, ybm - tf), (xr, ybm),
            (xl, ybm), (xl, ybm - tf), (xc - tw / 2, ybm - tf), (xc - tw / 2, yt + tf), (xl, yt + tf)]
    out = [_polygon(prof, c.acc, c.fg, 1.8, fop=c.soft + 0.06)]
    out.append(_line(xl - 22, yc, xr + 14, yc, c.mut, 1.0, "8,3,2,3") + _t(xr + 18, yc + 4, "y", c.mut, 12, "start"))
    out.append(_line(xc, yt - 14, xc, ybm + 12, c.mut, 1.0, "8,3,2,3") + _t(xc + 6, yt - 6, "z", c.mut, 12, "start"))
    out.append(_circle(xc, yc, 2.6, c.acc, c.acc))
    out.append(_dim_v(44, yt, ybm, "h", c, ext=(xl - 4, 40)))
    out.append(_dim_h(xl, xr, ybm + 12, "b", c, size=11, above=False, ext=(ybm + 3, ybm + 15)))
    out.append(_t(xr + 5, yt + tf - 2, "t_f", c.mut, 11, "start"))
    out.append(_t(xc + tw / 2 + 4, yc + 30, "t_w", c.mut, 11, "start"))
    # bending stress over the height: σ = M z / I, extreme fibres σ = M / W
    gx = 252.0
    out.append(_line(xr + 4, yt, gx + 46, yt, c.mut, 0.7, "2,3") + _line(xr + 4, ybm, gx - 4, ybm, c.mut, 0.7, "2,3"))
    out.append(_line(gx, yt - 4, gx, ybm + 4, c.mut, 1.2))
    tri = _polygon([(gx, yt), (gx + 40, yt), (gx, yc), (gx - 40, ybm), (gx, ybm)], c.acc, c.acc, 1.4, fop=c.soft)
    out.append(_scale(lambda t: (env(t), 1.0), gx, yc, tri))
    out.append(_t(gx + 44, yt + 14, "σ", c.acc, 13, "start"))
    out.append(_turn(lambda t: -12 * env(t), 216, yc, _arc_arrow(216, yc, 18, 130, 230, c.load, 2.0)))
    out.append(_t(208, yc - 22, "M", c.load, 13, "end"))
    # other shapes of the calculator
    ix = 338.0
    out.append(_circle(ix + 26, 40, 12, c.mut, w=1.4) + _circle(ix + 26, 40, 8, c.mut, w=1.1))
    out.append(_rect(ix + 14, 66, 24, 24, c.mut, sw=1.4) + _rect(ix + 18, 70, 16, 16, c.mut, sw=1.0))
    out.append(_path("M{0},{1} H{2} V{3} H{0}".format(_n(ix + 36), _n(102), _n(ix + 16), _n(126)), c.mut, 1.6))
    out.append(_path("M{0},{1} V{2} H{3}".format(_n(ix + 16), _n(134), _n(156), _n(ix + 38)), c.mut, 1.6))
    return "".join(out)


def _natural_frequency(c: _C) -> str:
    out = [_ground(34, 112, 22, c, below=False)]
    xs, yc0, ym = 73.0, 22.0, 96.0           # spring axis, its top, the top of the mass at rest
    f1 = 1.0                                   # Hz (3 periods in the loop)
    amp = 9.0
    u = lambda t: amp * math.sin(2 * math.pi * f1 * t)
    sp = (_line(xs, yc0, xs, yc0 + 10, c.fg, 1.8, extra=NSS)
          + _path(_poly([(xs, yc0 + 10)] + [(xs + (9 if i % 2 else -9), yc0 + 10 + i * 6) for i in range(1, 10)]
                        + [(xs, yc0 + 64), (xs, ym)]), c.fg, 1.8, extra=NSS))
    out.append(_scale(lambda t: (1.0, (ym - yc0 + u(t)) / (ym - yc0)), xs, yc0, sp))
    mass = _rect(xs - 22, ym, 44, 30, c.fg, c.acc, 1.8, fop=c.soft + 0.08, rx=2) + _t(xs, ym + 20, "m", c.fg, 13)
    out.append(_move(lambda t: (0.0, u(t)), mass))
    out.append(_t(xs + 14, yc0 + 40, "k", c.mut, 13, "start"))
    out.append(_line(xs + 26, ym + 15, xs + 44, ym + 15, c.mut, 0.9, "3,3"))
    out.append(_move(lambda t: (0.0, u(t)), _arrow(xs + 34, ym + 15, xs + 34, ym + 3, c.acc, 1.4, 5, 2.4)))
    # cantilever in its first bending mode
    x0, x1, y0 = 168.0, 372.0, 84.0
    lam = 1.8751
    sg = (math.cosh(lam) + math.cos(lam)) / (math.sinh(lam) + math.sin(lam))

    def phi(xi: float) -> float:
        z = lam * xi
        return math.cosh(z) - math.cos(z) - sg * (math.sinh(z) - math.sin(z))
    xs_ = _linspace(x0, x1, 50)
    ph = _normalized([phi((x - x0) / (x1 - x0)) for x in xs_], 24.0)
    out.append(_wall(x0, y0 - 34, y0 + 34, c))
    out.append(_path(_poly(list(zip(xs_, [y0 + v for v in ph]))), c.mut, 0.9, dash="3,3"))
    out.append(_path(_poly(list(zip(xs_, [y0 - v for v in ph]))), c.mut, 0.9, dash="3,3"))
    beam = _path(_poly(list(zip(xs_, ph))), c.fg, 4.5, extra=NSS)
    f2 = 4.0 / 3.0
    out.append(f'<g transform="translate(0,{_n(y0)})">'
               f'{_scale(lambda t: (1.0, math.sin(2 * math.pi * f2 * t)), 0.0, 0.0, beam)}</g>')
    out.append(_dim_h(x0, x1, 140, "L", c, ext=(y0 + 30, 144)))
    out.append(_t(x0 + 50, y0 + 24, "EI, μ", c.mut, 12))
    out.append(_t(x1 - 40, y0 - 40, "f_1", c.acc, 13, "end"))
    return "".join(out)


def _damping(c: _C) -> str:
    zeta, fn, t_end = 0.07, 1.6, 2.6
    wn = 2 * math.pi * fn
    wd = wn * math.sqrt(1 - zeta * zeta)

    def x(t: float) -> float:          # released from its largest displacement, at rest after t_end
        t = min(t, t_end)
        return math.exp(-zeta * wn * t) * math.cos(wd * t)
    amp = 9.0
    out = [_ground(26, 122, 20, c, below=False)]
    xs_, xd, ym = 52.0, 98.0, 96.0
    sp = (_line(xs_, 20, xs_, 28, c.fg, 1.8, extra=NSS)
          + _path(_poly([(xs_, 28)] + [(xs_ + (8 if i % 2 else -8), 28 + i * 6) for i in range(1, 9)]
                        + [(xs_, 82), (xs_, ym)]), c.fg, 1.8, extra=NSS))
    out.append(_scale(lambda t: (1.0, (ym - 20 + amp * x(t)) / (ym - 20)), xs_, 20, sp))
    # dashpot: cylinder on the ceiling, piston on the mass
    out.append(_line(xd, 20, xd, 40, c.fg, 1.8) + _path(f"M{_n(xd - 10)},40 V72 M{_n(xd + 10)},40 V72 "
                                                      f"M{_n(xd - 10)},40 H{_n(xd + 10)}", c.fg, 1.8))
    piston = _line(xd - 7, 62, xd + 7, 62, c.fg, 2.4) + _line(xd, 62, xd, ym, c.fg, 1.8)
    out.append(_move(lambda t: (0.0, amp * x(t)), piston))
    mass = _rect(xs_ - 16, ym, xd - xs_ + 32, 28, c.fg, c.acc, 1.8, fop=c.soft + 0.08, rx=2) + _t((xs_ + xd) / 2, ym + 19,
                                                                                               "m", c.fg, 13)
    out.append(_move(lambda t: (0.0, amp * x(t)), mass))
    out.append(_t(xs_ - 12, 52, "k", c.mut, 12, "end") + _t(xd + 14, 58, "c", c.mut, 12, "start"))
    # recorded trace, revealed by a cover (in the background colour) that shrinks toward its right end
    gx0, gx1, gy, ga = 146.0, 290.0, 82.0, 46.0
    tx = lambda t: gx0 + (gx1 - gx0) * t / t_end
    ts = _linspace(0.0, t_end, 260)
    out.append(_path(_poly([(tx(t), gy - ga * x(t)) for t in ts]), c.acc, 1.8))
    cover = _rect(gx0 + 1, gy - ga - 4, gx1 - gx0 + 4, 2 * ga + 8, "none", c.bg, 0)
    out.append(_scale(lambda t: (1.0 - min(t, t_end) / t_end, 1.0), gx1 + 5, 0.0, cover))
    out.append(_path(_poly([(tx(t), gy - ga * math.exp(-zeta * wn * t)) for t in ts[::10]]), c.mut, 1.0, dash="4,3"))
    out.append(_path(_poly([(tx(t), gy + ga * math.exp(-zeta * wn * t)) for t in ts[::10]]), c.mut, 1.0, dash="4,3"))
    out.append(_arrow(gx0, gy, gx1 + 12, gy, c.mut, 1.0, 6, 2.6) + _arrow(gx0, gy + ga + 8, gx0, gy - ga - 10, c.mut, 1.0,
                                                                          6, 2.6))
    out.append(_t(gx1 + 10, gy + 15, "t", c.mut, 12, "end") + _t(gx0 - 5, gy - ga - 2, "x", c.mut, 12, "end"))
    out.append(_move(lambda t: (tx(min(t, t_end)) - gx0, -ga * x(t)), _circle(gx0, gy, 3.2, c.acc, c.acc)))
    tp1, tp2 = 2 * math.pi / wd, 4 * math.pi / wd
    out.append(_t(tx(tp1) + 2, gy - ga * x(tp1) - 6, "x_1", c.mut, 11) + _t(tx(tp2) + 2, gy - ga * x(tp2) - 6, "x_2", c.mut,
                                                                         11))
    out.append(_t(gx0 + 70, gy + ga + 2, "ζ, δ", c.mut, 12))
    # half-power bandwidth of the resonance peak
    rx0, rx1, ry = 306.0, 390.0, 136.0
    fr = _linspace(0.4, 1.6, 80)
    amp_r = [1 / math.sqrt((1 - r * r) ** 2 + (2 * 0.12 * r) ** 2) for r in fr]
    rmax = max(amp_r)
    px = lambda r: rx0 + (r - 0.4) / 1.2 * (rx1 - rx0 - 6)
    py = lambda a: ry - a / rmax * 92
    out.append(_arrow(rx0, ry, rx1, ry, c.mut, 1.0, 6, 2.6) + _arrow(rx0, ry, rx0, ry - 104, c.mut, 1.0, 6, 2.6))
    out.append(_path(_poly([(px(r), py(a)) for r, a in zip(fr, amp_r)]), c.acc, 1.8))
    hp = py(rmax / math.sqrt(2))
    r1, r2 = 1 - 0.12, 1 + 0.12
    out.append(_line(px(r1) - 4, hp, px(r2) + 4, hp, c.mut, 1.0, "3,2"))
    out.append(_line(px(r1), hp, px(r1), ry, c.mut, 0.8, "2,2") + _line(px(r2), hp, px(r2), ry, c.mut, 0.8, "2,2"))
    out.append(_t((px(r1) + px(r2)) / 2, ry + 14, "Δf", c.mut, 11))
    out.append(_t(rx1 - 2, ry + 14, "f", c.mut, 11, "end"))
    return "".join(out)


def _generic(c: _C) -> str:
    out = [_rect(120, 50, 160, 56, c.fg, c.fg, 1.8, fop=0.06, rx=6), _circle(200, 78, 12, c.fg, c.bg, 1.6)]
    out.append(_wall(120, 40, 116, c))
    out.append(_move(lambda t: (0.0, -8 * (1 - env(t))), _arrow(250, 16, 250, 46, c.load, 2.2)
                     + _t(258, 30, "F", c.load, 13, "start")))
    out.append(_dim_h(120, 280, 140, "L", c, ext=(110, 144)))
    return "".join(out)


_DRAW: dict[str, Callable[[_C], str]] = {
    "section": _section,
    "beam": _beam,
    "beam_torsion": _beam_torsion,
    "continuous_beam": _continuous_beam,
    "curved_beam": _curved_beam,
    "ring": _ring,
    "torsion_section": _torsion_section,
    "column": _column,
    "bolt_joint": _bolt_joint,
    "bolt_group": _bolt_group,
    "weld": _weld,
    "plate": _plate,
    "natural_frequency": _natural_frequency,
    "damping": _damping,
}


def kinds() -> tuple[str, ...]:
    """The calculators that have a schematic."""
    return (*_DRAW, *(k for k, v in modules.calculators().items() if v.draw))


def _drawing(kind: str) -> Callable[[_C], str]:
    view = modules.calculators().get(kind)
    return _DRAW.get(kind) or (view.drawing() if view and view.draw else _generic)


def labels(kind: str) -> tuple[tuple, ...]:
    """The live labels of a schematic (`_LABELS`)."""
    view = modules.calculators().get(kind)
    return _LABELS.get(kind) or (view.labels if view else ())


# The live labels: (drawn symbol, field path[, unit, (x, y, anchor) for a label of its own, shown symbol]). A drawn symbol
# gets the value of its field ("F" -> "F = 12 kN", the unit of the schema unless one is given, "@field" = the unit is the
# value of that field); a label with a place is added there. The governing result of a calculator: (path, symbol) tried in
# order.
_LABELS: dict[str, tuple[tuple, ...]] = {
    "section": (("h", "dims.h"), ("b", "dims.b"), ("", "profile", "", (8, 160, "start"))),
    "beam": (("F", "loads[kind=force].value", "N"), ("q", "loads[kind=distributed].value", "N/mm"), ("L", "length")),
    "beam_torsion": (("F", "loads[kind=force].value", "N"), ("L", "length")),
    "continuous_beam": (("q", "loads[kind=distributed].value", "N/mm"),
                        *((f"L_{i + 1}", f"spans[{i}]") for i in range(6))),
    "curved_beam": (("R", "R"), ("M", "M"), ("N", "N")),
    "ring": (("R", "R", "", (392, 160, "end")), ("F", "F")),
    "torsion_section": (("T", "T", "", (240, 22, "start")), ("L", "length"), ("D", "D", "", (296, 160, "start"))),
    "column": (("N_Ed", "N_Ed"), ("L", "length"), ("", "section.profile", "", (8, 160, "start"))),
    "bolt_joint": (("F_A", "F_A"), ("F_Q", "F_Q"), ("d", "d", "", (112, 162, "middle"))),
    "bolt_group": (("V", "V_y"), ("M", "M_x"), ("N", "N"), ("d", "d", "", (110, 162, "start"))),
    "weld": (("V", "V_y"), ("M", "M_x", "", (104, 52, "start")), ("a", "lines[0].a")),
    "plate": (("q", "q"), ("t", "t"), ("a", "a")),
    "natural_frequency": (("L", "L"), ("m", "mass"), ("k", "k")),
    "damping": (("ζ, δ", "zeta", "", None, "ζ"),),
}
_GOV: dict[str, tuple[tuple[str, str], ...]] = {
    "section": (("Iy", "I_y"),), "beam": (("extremes.M.abs.value", "M_max"),),
    "beam_torsion": (("sigma_eq_max", "σ_eq"),),
    "continuous_beam": (("extremes.M.abs.value", "M_max"),), "curved_beam": (("sigma_i", "σ_i"),),
    "ring": (("dD_load", "δ"),), "torsion_section": (("tau_max", "τ_max"),), "column": (("N_b_Rd", "N_b,Rd"),),
    "bolt_joint": (("sigma_red", "σ_red"),), "bolt_group": (("Q_max", "Q_max"),), "weld": (("governing.sigma_eq", "σ_eq"),),
    "plate": (("sigma_vm_max", "σ_vM"), ("w_max", "w_max")), "natural_frequency": (("f[0]", "f_1"),),
    "damping": (("Q", "Q"),),
}
_MOVED = {"ring": ("R",), "torsion_section": ("T",), "weld": ("M",)}     # drawn symbols whose label is elsewhere
LAST_LABEL_BOXES: list = []        # the boxes of the result badge and the value labels of the last live picture (tests)


def _live_labels(kind: str, values: dict, schema: dict) -> tuple[dict, list]:
    """{drawn symbol: (symbol, " = value")} for `_t` and [((x, y, anchor), symbol, text)] of the labels of their own."""
    live, extra = {}, []
    for drawn, path, unit, at, shown in (e + ("", None, None)[len(e) - 2:] for e in labels(kind)):
        if (kind, path) == ("torsion_section", "D") and values.get("shape") != "tube":        # left in the form from the tube
            continue
        if unit.startswith("@"):
            unit = str(_pick(values, unit[1:]) or "")
        v = _pick(values, path)
        q = None if v == 0 else _quantity(v, unit or _schema_unit(schema, path))     # 0: not entered (an empty form)
        if q is None:
            continue
        sym = drawn if shown is None else shown
        tail = f" = {q}" if sym else q
        if at is None:
            live[drawn] = (sym, tail)
        else:
            extra.append((at, sym, tail))
            if drawn and drawn in _MOVED.get(kind, ()):
                live[drawn] = ("", "")          # the drawn symbol gives way to its label
    return live, extra


def _governing(kind: str, out: dict) -> tuple[str, str] | None:
    """(symbol, value with its unit) of the governing result: the quantity of the worst check when the results have it,
    else the first of `_GOV` that is there."""
    from feab.ui.calc_result import symbol, unit_of
    res, checks = out.get("results"), [c for c in out.get("checks") or [] if isinstance(c, dict)]
    view = modules.calculators().get(kind)
    cands = list(_GOV.get(kind) or (view.governing if view else ()))
    us = [c for c in checks if isinstance(c.get("utilization"), (int, float))]
    if us:
        key = str(max(us, key=lambda c: c["utilization"]).get("key") or "")
        if re.fullmatch(r"(sigma|tau|p|F|M)(_\w+)?", key):
            cands.insert(0, (key, symbol(key)))
    units = out.get("units") if isinstance(out.get("units"), dict) else {}
    units = {k: v for d in (units, *(x for x in units.values() if isinstance(x, dict))) for k, v in d.items()
             if isinstance(v, str)}                     # nested units (a state of the flange) flattened one level
    for path, sym in cands:
        q = _quantity(_pick(res, path), unit_of(re.sub(r"\[\d+\]", "", path).replace(".", " / "), units))
        if q is not None and not isinstance(_pick(res, path), str):
            return sym, q
    return None


def _result_badge(kind: str, out: dict, u: float | None, c: _C) -> str:
    """The governing result and the worst utilization in the corner, in the colour of the utilization."""
    lines = []
    g = _governing(kind, out)
    if g:
        lines.append(g)
    if u is not None:
        lines.append(("u", _num3(u)))
    if not lines:
        return ""
    view = modules.calculators().get(kind)
    x, y, anchor = (392.0, 16.0, "end") if view and view.badge_right else (8.0, 16.0, "start")
    col = _ucolor(u) if u is not None else c.acc
    wid = max(6.6 * (len(sym.replace("_", "")) + len(q) + 3) for sym, q in lines)
    bx = x - 3 if anchor == "start" else x - wid + 3
    out_ = [_rect(bx, y - 12, wid, 15 * len(lines) + 2, "none", c.bg, 0, fop=0.85, rx=3)]
    for i, (sym, q) in enumerate(lines):
        out_.append(_t(x, y + 15 * i, sym, col, 12, anchor, bold=True, tail=f" = {q}"))
    return "".join(out_)


def _svg(kind: str, theme_name: str, values: dict | None = None, result: dict | None = None,
         schema: dict | None = None) -> str:
    global LAST_LABEL_BOXES
    c = _C(theme_name, values)
    tail = ""
    if result:
        us = [x["utilization"] for x in result.get("checks") or [] if isinstance(x, dict)
              and isinstance(x.get("utilization"), (int, float)) and math.isfinite(x["utilization"])]
        u = max(us) if us else None
        if u is not None:
            c.fg = _ucolor(u)                    # the structure is the critical part
        tail = _result_badge(kind, result, u, c)
    extra, places = [], None
    if values:
        if schema is None:
            from feab.analytic import registry
            schema = registry.kinds().get(kind) or {}
        calc_draw.live, extra = _live_labels(kind, values, schema)
        places = calc_draw.places = []
    try:
        body = _drawing(kind)(c)
        body += "".join(_t(x, y, sym, c.mut, 11, anchor, tail=t) for (x, y, anchor), sym, t in extra)
        if places:
            badge = [(float(a), float(b), float(a) + float(w), float(b) + float(h)) for a, b, w, h in
                     re.findall(r'<rect x="([-\d.]+)" y="([-\d.]+)" width="([\d.]+)" height="([\d.]+)"', tail)]
            body, LAST_LABEL_BOXES = _place_labels(body, places, badge, c.bg)
            LAST_LABEL_BOXES = badge + LAST_LABEL_BOXES
    finally:
        calc_draw.live = calc_draw.places = None
    body += tail
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
            f'font-family="Segoe UI, Helvetica, Arial, sans-serif">'
            f'<rect x="1" y="1" width="{W - 2}" height="{H - 2}" rx="6" fill="{c.bg}" stroke="{c.border}" '
            f'stroke-width="1"/>{body}</svg>')


def diagram_svg(kind: str, theme_name: str = "dark", values: dict | None = None, result: dict | None = None,
                schema: dict | None = None) -> str:
    """The SVG document (viewBox 0 0 400 170) of the schematic of `kind` in the colours of `theme_name`, with its looping
    animation; an unknown kind gets a neutral picture of a part under a load.

    `values` (the form) write the main inputs at their symbols ("F = 12 kN", units from `schema`, the calculator's, looked
    up when not given) and set the proportions where that is clear (loads and supports of a beam, spans, column ends,
    fasteners, coils, radius ratios, the shaft step); `result` (of `calculate`) writes the governing result and colours
    the critical part by the worst utilization (`ucolor`). Input that does not fit gives the default
    picture, never an error."""
    if (isinstance(values, dict) and values) or isinstance(result, dict):
        try:
            return _svg(kind, theme_name, values if isinstance(values, dict) and values else None,
                        result if isinstance(result, dict) else None, schema)
        except Exception:                # odd input never breaks the window, the plain picture stays
            pass
    return _svg(kind, theme_name)


def still_time(kind: str) -> float:
    """The moment (s) of the animation that `render_diagram` draws: the loads applied."""
    view = modules.calculators().get(kind)
    return _STILL.get(kind) or (view.still if view else 0.0) or STILL_T


def render_diagram(kind: str, theme_name: str = "dark", width: int = 440, height: int = 120) -> QPixmap:
    """A still of the schematic of `kind` (the loaded moment of its animation), fitted into width x height with its
    aspect kept; the margin is transparent."""
    renderer = QSvgRenderer(QByteArray(diagram_svg(kind, theme_name).encode("utf-8")))
    renderer.setCurrentFrame(round(still_time(kind) * renderer.framesPerSecond()))
    pm = QPixmap(QSize(width, height))
    pm.fill(Qt.GlobalColor.transparent)
    scale = min(width / W, height / H)
    w, h = W * scale, H * scale
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    renderer.render(p, QRectF((width - w) / 2, (height - h) / 2, w, h))
    p.end()
    return pm
