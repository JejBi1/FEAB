"""Engineering SVG schematics with a small looping animation for the analytic calculators (`CalculatorDialog`).

`diagram_svg(kind, theme)` gives the whole SVG document (viewBox 0 0 400 170, the colours of the theme filled in);
`render_diagram(kind, theme, w, h)` a still QPixmap of it (the loaded moment of the animation).

Qt SVG (Tiny 1.2 subset) animates only `<animateTransform>` (translate / rotate / scale, `values` evenly spaced in time:
keyTimes are ignored, one animation per element) and `<animateColor>`; `<animate>`, `<set>`, clip paths, masks, filters
and markers are not drawn. So every motion here is a transform of a group sampled from a function of time
(`_TS`, every 0.05 s of a 3 s loop): load arrows push in, structures deflect by a scale of their deflected shape with
`vector-effect="non-scaling-stroke"` (the line width stays), springs scale along their axis, masses translate.
Labels are symbols only, so the pictures serve every language.
"""
from __future__ import annotations

import math
import re
from collections.abc import Callable, Iterable
from html import escape

from PySide6.QtCore import QByteArray, QRectF, QSize, Qt
from PySide6.QtGui import QPainter, QPixmap
from PySide6.QtSvg import QSvgRenderer

from feab.ui.theme import palette

W, H = 400, 170                  # the viewBox
DUR = 3.0                        # s, one loop of every animation
_STEP = 0.05                     # s between the sampled values of an animation
_TS = [i * _STEP for i in range(round(DUR / _STEP) + 1)]
STILL_T = 1.5                    # s: the moment drawn by `render_diagram` (loads fully applied)
_STILL = {"snap_fit": 0.95, "damping": 2.95, "natural_frequency": 0.25}

Pt = tuple[float, float]


# ---------------------------------------------------------------------------------------------------------- colours
class _C:
    """The colours of one theme: structure, muted (dimensions, hatching), accent (supports, results), load, background;
    and the values of the form (`v`, empty for the default picture) that set the proportions."""

    def __init__(self, theme_name: str, values: dict | None = None):
        self.v = values if isinstance(values, dict) else {}
        pal = palette(theme_name)
        dark = _luma(pal["input"]) < 0.4
        self.bg = pal["input"]
        self.border = pal["border"]
        self.fg = pal["text"]
        self.mut = pal["muted"]
        self.acc = _mix(pal["sel_bg"], "#ffffff", 0.3) if dark else pal["sel_bg"]
        self.load = "#f05252" if dark else "#dc2626"
        self.soft = 0.22 if dark else 0.14         # fill-opacity of the soft fills

    def num(self, path: str, default: float, lo: float = -math.inf, hi: float = math.inf) -> float:
        """The size or count at `path` of the values clamped to lo..hi; `default` when it is missing, 0 (an empty form)
        or not a number."""
        v = _pick(self.v, path)
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or v == 0:
            return default
        return min(hi, max(lo, float(v)))

    def word(self, path: str, choices: Iterable[str], default: str) -> str:
        v = _pick(self.v, path)
        return v if isinstance(v, str) and v in choices else default


def _rgb(h: str) -> tuple[int, int, int]:
    h = h.lstrip("#")
    return int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)


def _luma(h: str) -> float:
    r, g, b = _rgb(h)
    return (0.2126 * r + 0.7152 * g + 0.0722 * b) / 255.0


def _mix(a: str, b: str, f: float) -> str:
    """Colour `a` moved by the fraction `f` toward `b`."""
    ra, ga, ba = _rgb(a)
    rb, gb, bb = _rgb(b)
    return "#{:02x}{:02x}{:02x}".format(*(round(x + (y - x) * f) for x, y in ((ra, rb), (ga, gb), (ba, bb))))


# ------------------------------------------------------------------------------------------------- time functions
def _smooth(u: float) -> float:
    u = min(1.0, max(0.0, u))
    return u * u * (3.0 - 2.0 * u)


def _ramp(t: float, a: float = 0.3, b: float = 1.1, c: float = 2.1, d: float = 2.9) -> float:
    """0 before a, rises smoothly to 1 at b, holds, falls back to 0 between c and d."""
    if t <= b:
        return _smooth((t - a) / (b - a))
    return 1.0 - _smooth((t - c) / (d - c))


def env(t: float) -> float:
    """The load envelope shared by the static calculators: off, applied (1.1 ... 2.1 s), released."""
    return _ramp(t)


def _n(v: float) -> str:
    s = f"{v:.2f}".rstrip("0").rstrip(".")
    return "0" if s in ("-0", "") else s


def _values(fn: Callable[[float], Iterable[float] | float]) -> str:
    out = []
    for t in _TS:
        v = fn(t)
        out.append(_n(v) if isinstance(v, (int, float)) else ",".join(_n(x) for x in v))
    return ";".join(out)


def _anim(kind: str, fn) -> str:
    return (f'<animateTransform attributeName="transform" type="{kind}" values="{_values(fn)}" '
            f'dur="{_n(DUR)}s" repeatCount="indefinite"/>')


def _move(fn: Callable[[float], Pt], body: str) -> str:
    """`body` translated by fn(t) = (dx, dy)."""
    return f"<g>{_anim('translate', fn)}{body}</g>"


def _turn(fn: Callable[[float], float], cx: float, cy: float, body: str) -> str:
    """`body` rotated by fn(t) degrees (clockwise on screen) about (cx, cy)."""
    rot = (f'<animateTransform attributeName="transform" type="rotate" '
           f'values="{";".join(f"{_n(fn(t))} {_n(cx)} {_n(cy)}" for t in _TS)}" dur="{_n(DUR)}s" repeatCount="indefinite"/>')
    return f"<g>{rot}{body}</g>"


def _scale(fn: Callable[[float], Pt], px: float, py: float, body: str) -> str:
    """`body` scaled by fn(t) = (sx, sy) about the point (px, py); a zero factor is kept just above zero."""
    def safe(t: float) -> Pt:
        sx, sy = fn(t)
        return (sx if abs(sx) > 0.002 else 0.002), (sy if abs(sy) > 0.002 else 0.002)
    return (f'<g transform="translate({_n(px)},{_n(py)})"><g>{_anim("scale", safe)}'
            f'<g transform="translate({_n(-px)},{_n(-py)})">{body}</g></g></g>')


def _grow(fn: Callable[[float], float], px: float, py: float, body: str) -> str:
    """`body` scaled uniformly by fn(t) about (px, py): an arrow or a diagram growing out of its base."""
    return _scale(lambda t: (fn(t), fn(t)), px, py, body)


# ------------------------------------------------------------------------------------------------------ primitives
NSS = ' vector-effect="non-scaling-stroke"'


def _line(x1, y1, x2, y2, col, w=1.5, dash="", extra="") -> str:
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<line x1="{_n(x1)}" y1="{_n(y1)}" x2="{_n(x2)}" y2="{_n(y2)}" stroke="{col}" stroke-width="{_n(w)}"'
            f' stroke-linecap="round"{d}{extra}/>')


def _path(d: str, col, w=1.5, fill="none", fop: float | None = None, dash="", extra="") -> str:
    f = f' fill-opacity="{_n(fop)}"' if fop is not None else ""
    ds = f' stroke-dasharray="{dash}"' if dash else ""
    sw = f' stroke="{col}" stroke-width="{_n(w)}"' if col != "none" else ' stroke="none"'
    return f'<path d="{d}" fill="{fill}"{f}{sw}{ds} stroke-linejoin="round" stroke-linecap="round"{extra}/>'


def _poly(pts: Iterable[Pt], closed: bool = False) -> str:
    pts = list(pts)
    d = "M" + " L".join(f"{_n(x)},{_n(y)}" for x, y in pts)
    return d + (" Z" if closed else "")


def _polygon(pts: Iterable[Pt], fill, stroke="none", w=1.0, fop: float | None = None) -> str:
    f = f' fill-opacity="{_n(fop)}"' if fop is not None else ""
    s = f' stroke="{stroke}" stroke-width="{_n(w)}" stroke-linejoin="round"' if stroke != "none" else ""
    return f'<polygon points="{" ".join(f"{_n(x)},{_n(y)}" for x, y in pts)}" fill="{fill}"{f}{s}/>'


def _circle(cx, cy, r, stroke="none", fill="none", w=1.5, fop: float | None = None, dash="", extra="") -> str:
    f = f' fill-opacity="{_n(fop)}"' if fop is not None else ""
    ds = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<circle cx="{_n(cx)}" cy="{_n(cy)}" r="{_n(r)}" fill="{fill}"{f} stroke="{stroke}" '
            f'stroke-width="{_n(w)}"{ds}{extra}/>')


def _rect(x, y, w, h, stroke, fill="none", sw=1.6, fop: float | None = None, rx=0.0) -> str:
    f = f' fill-opacity="{_n(fop)}"' if fop is not None else ""
    r = f' rx="{_n(rx)}"' if rx else ""
    return (f'<rect x="{_n(x)}" y="{_n(y)}" width="{_n(w)}" height="{_n(h)}"{r} fill="{fill}"{f} '
            f'stroke="{stroke}" stroke-width="{_n(sw)}" stroke-linejoin="round"/>')


def _head(x2, y2, ux, uy, col, hl=8.0, hw=3.6) -> str:
    bx, by = x2 - ux * hl, y2 - uy * hl
    return _polygon([(x2, y2), (bx - uy * hw, by + ux * hw), (bx + uy * hw, by - ux * hw)], col)


def _arrow(x1, y1, x2, y2, col, w=2.0, hl=8.0, hw=3.6) -> str:
    """A straight arrow with its tip at (x2, y2), the head a polygon (Qt draws no markers)."""
    dx, dy = x2 - x1, y2 - y1
    ln = math.hypot(dx, dy) or 1.0
    ux, uy = dx / ln, dy / ln
    return _line(x1, y1, x2 - ux * (hl - 1.0), y2 - uy * (hl - 1.0), col, w) + _head(x2, y2, ux, uy, col, hl, hw)


def _arc_arrow(cx, cy, r, a1, a2, col, w=2.0, hl=8.0, hw=3.6) -> str:
    """A circular arc arrow from angle a1 to a2 (degrees, mathematical sense: counter-clockwise on screen when a2 > a1);
    the head at a2."""
    pts = []
    n = max(8, int(abs(a2 - a1) / 6))
    for i in range(n + 1):
        a = math.radians(a1 + (a2 - a1) * i / n)
        pts.append((cx + r * math.cos(a), cy - r * math.sin(a)))
    # shorten the arc under the head
    sgn = 1.0 if a2 > a1 else -1.0
    a_end = math.radians(a2)
    tx, ty = -math.sin(a_end) * sgn, -math.cos(a_end) * sgn        # tangent of motion on screen
    cut = math.degrees((hl - 1.0) / r)
    pts_s = []
    for i in range(n + 1):
        a = a1 + (a2 - cut * sgn - a1) * i / n
        pts_s.append((cx + r * math.cos(math.radians(a)), cy - r * math.sin(math.radians(a))))
    return _path(_poly(pts_s), col, w) + _head(pts[-1][0], pts[-1][1], tx, ty, col, hl, hw)


def _t(x, y, s: str, col, size=12.0, anchor="middle", italic=True, bold=False, tail: str = "") -> str:
    """A label; "F_M" puts M as a subscript, `tail` (" = 12 kN") follows upright. While a live picture is drawn the first
    label of a symbol in `_LIVE` gets its value as the tail and stays inside the picture."""
    if _LIVE is not None and s in _LIVE:
        s, tail = _LIVE.pop(s)
        if not s and not tail:                  # its value is written at a place of its own
            return ""
    if tail:
        half = 0.3 * size * (len(s.replace("_", "")) + len(tail))          # about half the width of the text
        lo, hi = 4 + half * {"start": 0, "middle": 1, "end": 2}[anchor], W - 4 - half * {"start": 2, "middle": 1, "end": 0}[anchor]
        x = min(max(x, lo), max(lo, hi))
        if _PLACE is not None and not bold:      # a live value: placed clear of the other values at the end, on a halo
            _PLACE.append(dict(x=x, y=y, s=s, col=col, size=size, anchor=anchor, italic=italic, tail=tail))
            return f"\x00{len(_PLACE) - 1}\x00"
    return _text(x, y, s, col, size, anchor, italic, bold, tail)


def _text(x, y, s: str, col, size=12.0, anchor="middle", italic=True, bold=False, tail: str = "") -> str:
    main, _, sub = s.partition("_")
    st = ' font-style="italic"' if italic else ""
    bw = ' font-weight="bold"' if bold else ""
    body = escape(main)
    if sub:
        body += f'<tspan font-size="{_n(size * 0.72)}" dy="{_n(size * 0.28)}">{escape(sub)}</tspan>'
    if tail:
        body += f'<tspan font-style="normal" dy="{_n(-size * 0.28 if sub else 0)}">{escape(tail)}</tspan>'
    return (f'<text x="{_n(x)}" y="{_n(y)}" fill="{col}" font-size="{_n(size)}" text-anchor="{anchor}"{st}{bw}>'
            f'{body}</text>')


def _hatch_rect(x, y, w, h, col, step=6.0, sw=0.9, flip=False) -> str:
    """45° hatching inside a rectangle (computed: Qt does not clip)."""
    out = []
    s = step
    while s < w + h:
        if not flip:            # lines going up to the right: x + (y+h - py) = x + s
            xa, ya = x + max(0.0, s - h), y + h - min(s, h)
            xb, yb = x + min(s, w), y + h - max(0.0, s - w)
        else:                   # lines going down to the right
            xa, ya = x + max(0.0, s - h), y + min(s, h)
            xb, yb = x + min(s, w), y + max(0.0, s - w)
        out.append(_line(xa, ya, xb, yb, col, sw))
        s += step
    return "".join(out)


def _ground(x1, x2, y, c: _C, below=True) -> str:
    """A ground line with short hatching under it (above when `below` is False)."""
    out = [_line(x1, y, x2, y, c.mut, 1.4)]
    x = x1 + 4.0
    d = 5.0 if below else -5.0
    while x <= x2 + 0.1:
        out.append(_line(x, y, x - 5.0, y + d, c.mut, 1.0))
        x += 6.0
    return "".join(out)


def _wall(x, y1, y2, c: _C, side=-1) -> str:
    """A fixed clamp: a vertical support line with hatching on `side` (-1 left, +1 right)."""
    out = [_line(x, y1, x, y2, c.acc, 2.2)]
    y = y1 + 3.0
    while y <= y2:
        out.append(_line(x, y, x + side * 6.0, y + 6.0, c.mut, 1.0))
        y += 6.0
    return "".join(out)


def _pin(x, y, c: _C) -> str:
    """A pinned support with its hinge at (x, y)."""
    return (_polygon([(x, y), (x - 10, y + 15), (x + 10, y + 15)], c.acc, c.acc, 1.6, fop=c.soft)
            + _circle(x, y, 2.6, c.acc, c.bg, 1.5) + _ground(x - 15, x + 15, y + 16.5, c))


def _roller(x, y, c: _C) -> str:
    """A roller support with its hinge at (x, y)."""
    return (_polygon([(x, y), (x - 9, y + 11), (x + 9, y + 11)], c.acc, c.acc, 1.6, fop=c.soft)
            + _circle(x, y, 2.4, c.acc, c.bg, 1.4)
            + _circle(x - 5, y + 14, 2.3, c.acc, "none", 1.3) + _circle(x + 5, y + 14, 2.3, c.acc, "none", 1.3)
            + _ground(x - 14, x + 14, y + 17.5, c))


def _dim_h(x1, x2, y, label, c: _C, size=12.0, ext: tuple[float, float] | None = None, above=True) -> str:
    """A horizontal dimension with arrow heads and the label above (or below) its middle; `ext` = (y_from, y_to) draws
    the extension lines."""
    out = []
    if ext:
        out += [_line(x1, ext[0], x1, ext[1], c.mut, 0.8), _line(x2, ext[0], x2, ext[1], c.mut, 0.8)]
    out.append(_line(x1 + 5, y, x2 - 5, y, c.mut, 1.0))
    out.append(_head(x1, y, -1, 0, c.mut, 6, 2.6) + _head(x2, y, 1, 0, c.mut, 6, 2.6))
    out.append(_t((x1 + x2) / 2, y - 4 if above else y + size, label, c.mut, size))
    return "".join(out)


def _dim_v(x, y1, y2, label, c: _C, size=12.0, ext: tuple[float, float] | None = None, side=-1) -> str:
    out = []
    if ext:
        out += [_line(ext[0], y1, ext[1], y1, c.mut, 0.8), _line(ext[0], y2, ext[1], y2, c.mut, 0.8)]
    out.append(_line(x, y1 + 5, x, y2 - 5, c.mut, 1.0))
    out.append(_head(x, y1, 0, -1, c.mut, 6, 2.6) + _head(x, y2, 0, 1, c.mut, 6, 2.6))
    out.append(_t(x + side * 5, (y1 + y2) / 2 + size * 0.35, label, c.mut, size, "end" if side < 0 else "start"))
    return "".join(out)


def _q_row(xs: list[float], y_top: float, y_tip: float, defl: Callable[[float], float], c: _C, lift=9.0) -> str:
    """A distributed load: arrows at `xs` from y_top to y_tip with a line over them; they push in with `env` and follow
    the deflection defl(x) (px at the full load) of the structure under them."""
    out = []
    for x in xs:
        out.append(_move(lambda t, x=x: (0.0, defl(x) * env(t) - lift * (1 - env(t))),
                         _arrow(x, y_top, x, y_tip, c.load, 1.5, 6.5, 3.0)))
    top = _path(_poly([(x, y_top + defl(x)) for x in _linspace(xs[0], xs[-1], 40)]), c.load, 1.6, extra=NSS)
    out.append(_move(lambda t: (0.0, -lift * (1 - env(t))), _scale(lambda t: (1.0, env(t)), 0.0, y_top, top)))
    return "".join(out)


def _linspace(a: float, b: float, n: int) -> list[float]:
    return [a + (b - a) * i / (n - 1) for i in range(n)]


def _defl_from_moment(xs: list[float], m: list[float]) -> list[float]:
    """Deflection (down positive) of a beam simply supported at xs[0] and xs[-1] with the moment line m (sagging
    positive): w'' = -m, integrated twice, w(0) = w(L) = 0."""
    th, w = [0.0], [0.0]
    for i in range(1, len(xs)):
        h = xs[i] - xs[i - 1]
        th.append(th[-1] - 0.5 * (m[i] + m[i - 1]) * h)
    for i in range(1, len(xs)):
        h = xs[i] - xs[i - 1]
        w.append(w[-1] + 0.5 * (th[i] + th[i - 1]) * h)
    span = xs[-1] - xs[0]
    return [wi - w[-1] * (x - xs[0]) / span for x, wi in zip(xs, w)]


def _normalized(v: list[float], amp: float) -> list[float]:
    big = max(abs(x) for x in v) or 1.0
    return [amp * x / big for x in v]


# ----------------------------------------------------------------------------- live pictures: the input and the result
_LIVE: dict[str, tuple[str, str]] | None = None     # while a live picture is drawn: {drawn symbol: (symbol, " = value")}
_PLACE: list[dict] | None = None    # while a live picture is drawn: the value labels, placed at the end (`_place_labels`)
_GLYPH = {**dict.fromkeys("il.,:;!|' ", 0.3), **dict.fromkeys("fjrtI()[]-/", 0.38), **dict.fromkeys("mwMW", 0.86),
          **dict.fromkeys("ABCDEFGHKNOPQRSTUVXYZ", 0.66)}    # width / font size of a glyph (the rest about 0.56)


def _label_box(x: float, y: float, s: str, size: float, anchor: str, tail: str) -> tuple[float, float, float, float]:
    """(x0, y0, x1, y1) of a label of `_t`, estimated from the glyph widths of Segoe UI / Helvetica."""
    main, _, sub = s.partition("_")
    w = size * (sum(_GLYPH.get(ch, 0.56) for ch in main + tail) + 0.72 * sum(_GLYPH.get(ch, 0.56) for ch in sub))
    x0 = x - w * {"start": 0.0, "middle": 0.5, "end": 1.0}[anchor]
    return x0, y - 0.78 * size, x0 + w, y + (0.5 if sub else 0.24) * size


def _overlap(a, b, gap: float = 1.0) -> bool:
    return a[0] < b[2] + gap and b[0] < a[2] + gap and a[1] < b[3] + gap and b[1] < a[3] + gap


def _place_labels(svg: str, labels: list[dict], fixed: list, bg: str) -> tuple[str, list]:
    """The value labels of a live picture written where their placeholders are, each moved by the smallest step (up or
    down first, then sideways) that keeps it clear of the labels placed before it, of `fixed` (the result badge) and of
    the frame, on a halo of the background so the lines under it stay readable. Returns the SVG and the boxes."""
    steps = sorted({(dx, dy) for dx in range(-48, 49, 4) for dy in range(-24, 25, 3)},
                   key=lambda d: (abs(d[1]) / 3 + abs(d[0]) / 2, abs(d[0]), d[1]))
    boxes, placed = [], list(fixed)
    for lb in labels:
        x, y = lb["x"], lb["y"]
        for dx, dy in steps:
            b = _label_box(x + dx, y + dy, lb["s"], lb["size"], lb["anchor"], lb["tail"])
            if b[0] >= 2 and b[1] >= 2 and b[2] <= W - 2 and b[3] <= H - 2 and not any(_overlap(b, o) for o in placed):
                x, y = x + dx, y + dy
                break
        b = _label_box(x, y, lb["s"], lb["size"], lb["anchor"], lb["tail"])
        placed.append(b)
        boxes.append(b)
        lb["svg"] = (_rect(b[0] - 1.5, b[1], b[2] - b[0] + 3, b[3] - b[1], "none", bg, 0, fop=0.82, rx=2.5)
                     + _text(x, y, lb["s"], lb["col"], lb["size"], lb["anchor"], lb["italic"], False, lb["tail"]))
    return re.sub(r"\x00(\d+)\x00", lambda m: labels[int(m.group(1))]["svg"], svg), boxes
_SCALE = {"N": ((1e6, "MN"), (1e3, "kN")), "N mm": ((1e9, "MN m"), (1e6, "kN m"), (1e3, "N m")), "mm": ((1e3, "m"),),
          "N/mm": ((1e3, "kN/mm"),), "Hz": ((1e3, "kHz"),)}
_UNIT = {"mm^2": "mm²", "mm^3": "mm³", "mm^4": "mm⁴", "t/mm^3": "t/mm³", "1/min": "min⁻¹", "deg": "°", "-": ""}
_OK, _WARN, _BAD = "#2ea05a", "#d69614", "#d23c32"     # utilization < 0.8, < 1, >= 1 (as `calc_result`)


def _pick(d, path: str):
    """The value at 'a.b[0].c' or 'loads[kind=force].value' (the first item whose key has that value); None if absent."""
    for part in path.split("."):
        m = re.fullmatch(r"(\w+)(?:\[(\w+)(?:=([\w-]+))?\])?", part)
        if not m or not isinstance(d, dict):
            return None
        d = d.get(m[1])
        if m[2] is not None:
            if not isinstance(d, list):
                return None
            if m[3] is None:
                d = d[int(m[2])] if m[2].isdigit() and int(m[2]) < len(d) else None
            else:
                d = next((x for x in d if isinstance(x, dict) and str(x.get(m[2])) == m[3]), None)
    return d


def _schema_unit(schema: dict, path: str) -> str:
    """The unit of the field at `path` in the schema of a calculator (an item of a list without its own: the list's)."""
    s, unit = schema if isinstance(schema, dict) else {}, ""
    for part in path.split("."):
        s = (s.get("properties") or {}).get(part.split("[")[0]) or {}
        unit = str(s.get("unit") or "")
        if "[" in part:
            s = s.get("items") or {}
            unit = str(s.get("unit") or unit)
    return unit


def _num3(v: float) -> str:
    """Three significant digits, no exponent between 1e-4 and 1e6."""
    if v == 0 or not math.isfinite(v):
        return "0" if v == 0 else str(v)
    e = math.floor(math.log10(abs(v)))
    if e >= 6 or e < -4:
        m, _, x = f"{v:.2e}".partition("e")
        return f"{m.rstrip('0').rstrip('.')}e{int(x)}"
    out = f"{round(v, 2 - e):.{max(0, 2 - e)}f}"
    out = out.rstrip("0").rstrip(".") if "." in out else out
    return "0" if out == "-0" else out


def _quantity(v, unit: str) -> str | None:
    """'12 kN' of 12000 N (3 significant digits, a readable multiple); a short text as it is; None for anything else."""
    if isinstance(v, str):
        return v[:16] if v.strip() else None
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        return None
    v = float(v)
    if unit == "t" and abs(v) < 1:
        v, unit = v * 1e3, "kg"
    for f, u in _SCALE.get(unit, ()):
        if abs(v) >= f:
            v, unit = v / f, u
            break
    unit = _UNIT.get(unit, unit)
    return f"{_num3(v)}{'' if unit in ('', '°') else ' '}{unit}"


def _ucolor(u: float) -> str:
    return _OK if u < 0.8 else _WARN if u < 1.0 else _BAD


def _beam_fe(loads: list[tuple[str, float, float, float]], left: str, right: str, inner: Iterable[float],
             n: int = 120) -> tuple[list[float], list[float]] | None:
    """Deflection (down positive) and moment (sagging positive) at n + 1 points of a beam of length 1 and EI = 1:
    Hermite beam elements, loads (kind, value, from, to) at fractions of the length, the end conditions free / pinned /
    fixed / guided, inner supports at fractions. None when the beam is a mechanism."""
    import numpy as np
    h, size = 1.0 / n, 2 * (n + 1)
    ke = np.array([[12, 6 * h, -12, 6 * h], [6 * h, 4 * h * h, -6 * h, 2 * h * h], [-12, -6 * h, 12, -6 * h],
                   [6 * h, 2 * h * h, -6 * h, 4 * h * h]]) / h ** 3
    k, f = np.zeros((size, size)), np.zeros(size)
    for e in range(n):
        k[2 * e:2 * e + 4, 2 * e:2 * e + 4] += ke
    node = lambda s: min(n, max(0, round(s * n)))              # noqa: E731
    for kind, v, a, b in loads:
        if kind == "force":
            f[2 * node(a)] += v
        elif kind == "moment":
            f[2 * node(a) + 1] += v
        else:
            for e in range(n):
                if a <= (e + 0.5) * h <= b:
                    f[2 * e:2 * e + 4] += v * h * np.array([0.5, h / 12, 0.5, -h / 12])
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


def _beam_loads(c: _C, length: float) -> list[tuple[str, float, float, float]]:
    """The loads of the form as (kind, value, from, to) in fractions of the length (at most eight)."""
    out = []
    for ld in (c.v.get("loads") if isinstance(c.v.get("loads"), list) else [])[:8]:
        v = _pick(ld, "value") if isinstance(ld, dict) else None
        kind = ld.get("kind", "force") if isinstance(ld, dict) else ""
        if kind not in ("force", "moment", "distributed") or isinstance(v, bool) or not isinstance(v, (int, float)) \
                or not math.isfinite(v) or v == 0:
            continue
        x = ld.get("x", 0.0)
        a = min(1.0, max(0.0, x / length)) if isinstance(x, (int, float)) and math.isfinite(x) else 0.0
        e = ld.get("end")
        b = min(1.0, max(a, e / length)) if isinstance(e, (int, float)) and math.isfinite(e) else 1.0
        out.append((kind, float(v), a, b))
    return out


def _beam_live(c: _C, length: float, left: str, right: str, inner: list[float], spans: list[float] | None = None) -> str:
    """A beam drawn from the form: its supports, loads at their places along the length, the deflected shape and the
    moment line of the loads (`_beam_fe`); `spans` (fractions) draw a continuous beam with its span dimensions."""
    x0, x1, y0, yb = 46.0, 354.0, 60.0, 106.0
    loads = _beam_loads(c, length) or [("distributed", 1.0, 0.0, 1.0)]
    res = _beam_fe(loads, left, right, inner)
    if res is None:
        raise ValueError("a mechanism")
    n = len(res[0]) - 1
    xs = _linspace(x0, x1, n + 1)
    w, m = _normalized(res[0], 15.0), _normalized(res[1], 26.0)
    wd = lambda x: w[min(n, max(0, round((x - x0) / (x1 - x0) * n)))]       # noqa: E731
    out = [_line(x0, y0, x1, y0, c.mut, 1.0, "4,3")]
    beam = _path(_poly(list(zip(xs, w))), c.fg, 4.5, extra=NSS)
    out.append(f'<g transform="translate(0,{_n(y0)})">{_scale(lambda t: (1.0, env(t)), 0.0, 0.0, beam)}</g>')
    out.append(_support(left, x0, y0, -1, c) + _support(right, x1, y0, 1, c))
    out.append("".join(_roller(x0 + (x1 - x0) * s, y0 + 3, c) for s in inner))
    X = lambda s: x0 + (x1 - x0) * s                                          # noqa: E731
    for kind, v, a, b in loads:
        if kind == "force":
            tip, tail = (y0 - 4, y0 - 42) if v > 0 else (y0 - 42, y0 - 4)
            out.append(_move(lambda t, x=X(a): (0.0, wd(x) * env(t) - 10 * (1 - env(t))),
                             _arrow(X(a), tail, X(a), tip, c.load, 2.2) + _t(X(a) + 8, y0 - 30, "F", c.load, 13, "start")))
        elif kind == "moment":
            out.append(_turn(lambda t: 10 * env(t), X(a), y0, _arc_arrow(X(a), y0, 16, 200, -20, c.load, 2.0)))
        elif b - a > 1e-3:
            out.append(_q_row(_linspace(X(a), X(b), max(2, round(1 + 12 * (b - a)))), y0 - 26, y0 - 4, wd, c))
            out.append(_t(X(b) + 6, y0 - 27, "q", c.load, 13, "start"))
    imax = max(range(len(w)), key=lambda k: abs(w[k]))
    out.append(_move(lambda t: (0.0, w[imax] * env(t)), _t(xs[imax] + 9, y0 + 16 if w[imax] >= 0 else y0 - 8, "w", c.acc, 12,
                                                              "start")))
    mdia = _path(_poly([(x0, yb)] + [(x, yb + v) for x, v in zip(xs, m)] + [(x1, yb)], closed=True),
                 c.acc, 1.4, c.acc, fop=c.soft, extra=NSS)
    out.append(_line(x0, yb, x1, yb, c.mut, 1.0) + _scale(lambda t: (1.0, env(t)), 0.0, yb, mdia))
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
    wf = dict(zip(xs, w))

    def wd(x: float) -> float:
        i = min(range(len(xs)), key=lambda k: abs(xs[k] - x))
        return wf[xs[i]]
    out = [_line(x0, y0, x1, y0, c.mut, 1.0, "4,3")]
    beam = _path(_poly([(x, wi) for x, wi in zip(xs, w)]), c.fg, 4.5, extra=NSS)
    out.append(f'<g transform="translate(0,{_n(y0)})">{_scale(lambda t: (1.0, env(t)), 0.0, 0.0, beam)}</g>')
    out.append(_pin(x0, y0 + 3, c) + _roller(x1, y0 + 3, c))
    out.append(_move(lambda t: (0.0, wd(xf) * env(t) - 10 * (1 - env(t))),
                     _arrow(xf, y0 - 42, xf, y0 - 4, c.load, 2.2) + _t(xf + 8, y0 - 30, "F", c.load, 13, "start")))
    out.append(_q_row(_linspace(qa, qb, 6), y0 - 26, y0 - 4, wd, c))
    out.append(_t(qb + 8, y0 - 27, "q", c.load, 13, "start"))
    imax = max(range(len(w)), key=lambda k: w[k])
    out.append(_move(lambda t: (0.0, w[imax] * env(t)), _t(xs[imax] + 9, y0 + 16, "w", c.acc, 12, "start")))
    # moment diagram (sagging drawn below its base line)
    yb = 106.0
    mm = _normalized(m, 26.0)
    mdia = (_path(_poly([(x0, yb)] + [(x, yb + v) for x, v in zip(xs, mm)] + [(x1, yb)], closed=True),
                  c.acc, 1.4, c.acc, fop=c.soft, extra=NSS))
    out.append(_line(x0, yb, x1, yb, c.mut, 1.0))
    out.append(_scale(lambda t: (1.0, env(t)), 0.0, yb, mdia))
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
    loads = _beam_loads(c, ln) if c.v else [("force", 1.0, 0.35, 0.35)]
    torques = []
    for tq in (c.v.get("torques") if isinstance(c.v.get("torques"), list) else [])[:6]:
        v, x = (tq.get("value"), tq.get("x", 0.0)) if isinstance(tq, dict) else (None, None)
        if isinstance(v, (int, float)) and not isinstance(v, bool) and v and isinstance(x, (int, float)) and math.isfinite(x):
            torques.append((float(v), min(1.0, max(0.0, x / ln))))
    if not c.v:
        torques = [(1.0, 0.35), (-1.0, 0.8)]
    X = lambda s: x0 + (x1 - x0) * s                                          # noqa: E731
    res = _beam_fe(loads, left, right, []) if loads else None
    n = 120
    xs = _linspace(x0, x1, n + 1)
    w, m = (_normalized(res[0], 10.0), _normalized(res[1], 18.0)) if res else ([0.0] * (n + 1), [0.0] * (n + 1))
    wd = lambda x: w[min(n, max(0, round((x - x0) / (x1 - x0) * n)))]       # noqa: E731
    out = [_line(x0 - 8, y0, x1 + 14, y0, c.mut, 0.9, "8,3,2,3")]
    shaft = _path(_poly(list(zip(xs, w))), c.fg, 9.0, extra=NSS)
    out.append(f'<g transform="translate(0,{_n(y0)})">{_scale(lambda t: (1.0, env(t)), 0.0, 0.0, shaft)}</g>')
    out.append(_support(left, x0, y0 + 2, -1, c) + _support(right, x1, y0 + 2, 1, c))
    for kind, v, a, _b in loads:
        if kind == "force":
            tip, tail = (y0 - 6, y0 - 40) if v > 0 else (y0 - 40, y0 - 6)
            out.append(_move(lambda t, x=X(a): (0.0, wd(x) * env(t) - 8 * (1 - env(t))),
                             _arrow(X(a), tail, X(a), tip, c.load, 2.2) + _t(X(a) - 6, y0 - 30, "F", c.load, 13, "end")))
        elif kind == "moment":
            out.append(_turn(lambda t: 10 * env(t), X(a), y0, _arc_arrow(X(a), y0, 16, 200, -20, c.load, 2.0)))
        elif _b - a > 1e-3:
            out.append(_q_row(_linspace(X(a), X(_b), max(2, round(1 + 12 * (_b - a)))), y0 - 26, y0 - 6, wd, c))
    for v, a in torques:
        out.append(_torque_marks(X(a), y0, v, c))
    for side, x in (("left", x0), ("right", x1)):                      # the end that holds the twist
        if held in (side, "both"):
            out.append(_rect(x - 4, y0 - 9, 8, 18, c.acc, c.acc, 1.2, fop=c.soft))
    # the moment line and the torque line
    mdia = _path(_poly([(x0, ym)] + [(x, ym + v) for x, v in zip(xs, m)] + [(x1, ym)], closed=True),
                 c.acc, 1.4, c.acc, fop=c.soft, extra=NSS)
    out.append(_line(x0, ym, x1, ym, c.mut, 1.0) + _scale(lambda t: (1.0, env(t)), 0.0, ym, mdia))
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

    def wd(x: float) -> float:
        i = min(range(len(xs_all)), key=lambda k: abs(xs_all[k] - x))
        return w_px[i]
    out = [_line(sup[0], y0, sup[-1], y0, c.mut, 1.0, "4,3")]
    beam = _path(_poly(list(zip(xs_all, w_px))), c.fg, 4.5, extra=NSS)
    out.append(f'<g transform="translate(0,{_n(y0)})">{_scale(lambda t: (1.0, env(t)), 0.0, 0.0, beam)}</g>')
    out.append(_pin(sup[0], y0 + 3, c) + "".join(_roller(x, y0 + 3, c) for x in sup[1:]))
    out.append(_q_row(_linspace(sup[0] + 6, sup[-1] - 6, 20), y0 - 24, y0 - 4, wd, c))
    out.append(_t(sup[-1] + 2, y0 - 31, "q", c.load, 13, "end"))
    yb = 104.0
    mdia = _path(_poly([(sup[0], yb)] + [(x, yb + v) for x, v in zip(xs_all, m_px)] + [(sup[-1], yb)], closed=True),
                 c.acc, 1.4, c.acc, fop=c.soft, extra=NSS)
    out.append(_line(sup[0], yb, sup[-1], yb, c.mut, 1.0))
    out.append(_scale(lambda t: (1.0, env(t)), 0.0, yb, mdia))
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
    lx = lambda lam: gx + lam / 2.6 * gw                      # noqa: E731
    ly = lambda ch: gy - ch * (gh - 12)                       # noqa: E731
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


def _bonded_lap(c: _C) -> str:
    xa, xb, xc, xd = 28.0, 250.0, 150.0, 372.0    # upper adherend xa..xb, lower xc..xd, overlap xc..xb
    yu, t, ta = 44.0, 12.0, 5.0
    yl = yu + t + ta
    upper = _rect(xa, yu, xb - xa, t, c.fg, c.fg, 1.5, fop=0.08)
    lower = _rect(xc, yl, xd - xc, t, c.fg, c.fg, 1.5, fop=0.08)
    out = [_move(lambda t_: (-2.0 * env(t_), 0.0), upper), _move(lambda t_: (2.0 * env(t_), 0.0), lower)]
    out.append(_rect(xc, yu + t, xb - xc, ta, c.acc, c.acc, 0.8, fop=0.55))
    out.append(_move(lambda t_: (-2.0 - 5.0 * env(t_), 0.0), _arrow(xa - 2, yu + t / 2, 6, yu + t / 2, c.load, 2.2)))
    out.append(_move(lambda t_: (2.0 + 5.0 * env(t_), 0.0), _arrow(xd + 2, yl + t / 2, 394, yl + t / 2, c.load, 2.2)))
    out.append(_t(16, yu - 5, "F", c.load, 13) + _t(384, yl + t + 15, "F", c.load, 13))
    out.append(_dim_h(xc, xb, 24, "L", c, ext=(yu - 2, 20)))
    out.append(_t(xa + 6, yu + t + 14, "t_1", c.mut, 11, "start") + _t(xd - 6, yl - 5, "t_2", c.mut, 11, "end"))
    out.append(_t(xb + 8, yu + t - 1, "t_a", c.acc, 11, "start"))
    # Volkersen: the shear stress peaks at both ends of the overlap
    gy, amp = 150.0, 62.0
    lam = 5.5
    xs = _linspace(xc, xb, 60)
    tau = [math.cosh(lam * ((x - xc) / (xb - xc) - 0.5)) for x in xs]
    mean = sum(tau) / len(tau)
    peak = max(tau)
    curve = [(x, gy - amp * v / peak) for x, v in zip(xs, tau)]
    out.append(_line(xc - 16, gy, xb + 16, gy, c.mut, 1.0))
    out.append(_line(xc, yl + t + 3, xc, gy, c.mut, 0.7, "2,3") + _line(xb, yu + t + ta + 3, xb, gy, c.mut, 0.7, "2,3"))
    dia = (_path(_poly([(xc, gy)] + curve + [(xb, gy)], closed=True), c.acc, 1.6, c.acc, fop=c.soft, extra=NSS)
           + _path(_poly([(xc, gy - amp * mean / peak), (xb, gy - amp * mean / peak)]), c.mut, 1.1, dash="4,3",
                   extra=NSS))
    out.append(_scale(lambda t_: (1.0, env(t_)), 0.0, gy, dia))
    out.append(_t(xc - 6, gy - amp + 4, "τ_max", c.acc, 12, "end") + _t(xb + 8, gy - amp * mean / peak + 4, "τ_m", c.mut,
                                                                         12, "start"))
    return "".join(out)


def _press_fit(c: _C) -> str:
    out = []
    # longitudinal section: the shaft is pressed into the hub
    hx, hw, yc, rh, rb = 132.0, 88.0, 82.0, 46.0, 20.0
    for (y, h, flip) in ((yc - rh, rh - rb, False), (yc + rb, rh - rb, True)):
        out.append(_rect(hx, y, hw, h, c.fg, c.fg, 1.6, fop=0.05) + _hatch_rect(hx, y, hw, h, c.mut, 7, 0.7, flip))
    sl = 98.0
    sx = hx - 4
    shaft = (_path(_poly([(sx, yc - rb - 1), (sx + sl - 5, yc - rb - 1), (sx + sl, yc - rb + 4), (sx + sl, yc + rb - 4),
                          (sx + sl - 5, yc + rb + 1), (sx, yc + rb + 1)], closed=True), c.fg, 1.6, c.acc, fop=c.soft)
             + _arrow(sx - 26, yc, sx - 2, yc, c.load, 2.4) + _t(sx - 22, yc - 8, "F", c.load, 13, "start"))
    ins = lambda t: _ramp(t, 0.2, 1.0, 2.3, 2.9)               # noqa: E731
    out.append(_move(lambda t: (-(sl - 2) * (1 - ins(t)), 0.0), shaft))
    out.append(_line(hx - 64, yc, hx + hw + 18, yc, c.mut, 0.8, "8,3,2,3"))
    out.append(_dim_v(hx + hw + 16, yc - rb, yc + rb, "d", c, ext=(hx + hw + 4, hx + hw + 20), side=1))
    out.append(_dim_h(hx, hx + hw, 150, "L", c, ext=(yc + rh + 2, 154)))
    # cross-section: contact pressure p, the hub widens, the shaft is squeezed
    px_, py_, ro, rf = 318.0, 84.0, 58.0, 30.0
    pp = lambda t: _ramp(t, 0.95, 1.3, 2.15, 2.45)            # noqa: E731
    hub = _circle(px_, py_, ro, c.fg, w=1.6, extra=NSS) + _circle(px_, py_, rf, c.fg, w=1.6, extra=NSS)
    out.append(_circle(px_, py_, (ro + rf) / 2, c.fg, w=ro - rf, extra=' stroke-opacity="0.07"'))
    out.append(_scale(lambda t: (1 + 0.025 * pp(t),) * 2, px_, py_, hub))
    shaft_x = _circle(px_, py_, rf, c.fg, c.acc, 1.6, fop=c.soft, extra=NSS)
    out.append(_scale(lambda t: (1 - 0.02 * pp(t),) * 2, px_, py_, shaft_x))
    out.append(_circle(px_, py_, rf - 3.5, c.mut, w=0.9, dash="3,3"))
    arr = ""
    for k in range(8):
        a = math.radians(22.5 + 45 * k)
        x1, y1 = px_ + (rf + 1) * math.cos(a), py_ - (rf + 1) * math.sin(a)
        x2, y2 = px_ + (rf + 16) * math.cos(a), py_ - (rf + 16) * math.sin(a)
        arr += _grow(lambda t: 0.02 + 0.98 * pp(t), x1, y1, _arrow(x1, y1, x2, y2, c.load, 1.6, 6, 2.8))
    out.append(arr)
    out.append(_t(px_ + 30, py_ - 34, "p", c.load, 13, "start"))
    out.append(_t(px_ - 7, py_ + 5, "U", c.mut, 12))
    out.append(_t(px_ + ro - 2, py_ + ro + 2, "D", c.mut, 12, "start"))
    return "".join(out)


def _snap_fit(c: _C) -> str:
    xr, yt, h = 60.0, 84.0, 12.0
    yb = yt + h
    # hook outline: beam, retention face (slightly angled), tip, entry ramp
    xs_ret, xs_tip0, xs_tip1, xs_end, yd = 222.0, 226.0, 240.0, 264.0, yb + 17.0
    outline = [(xr, yt), (xs_end, yt), (xs_end, yb), (xs_tip1, yd), (xs_tip0, yd), (xs_ret, yb), (xr, yb)]

    def yh(x: float) -> float:
        if x <= xs_ret:
            return yb
        if x <= xs_tip0:
            return yb + (yd - yb) * (x - xs_ret) / (xs_tip0 - xs_ret)
        if x <= xs_tip1:
            return yd
        if x <= xs_end:
            return yd - (yd - yb) * (x - xs_tip1) / (xs_end - xs_tip1)
        return -1e9
    ytop, wm, hm = yb + 1.0, 40.0, 24.0             # top of the mating part, its width and height

    def pos(t: float) -> float:                     # left edge of the mating part: in, latched, out again
        return 302.0 - 122.0 * _ramp(t, 0.2, 1.3, 1.9, 2.9)

    def lift(t: float) -> float:                    # the hook rides on the mating part
        xl = pos(t)
        return max(0.0, max(yh(xl + wm * i / 40) for i in range(41)) - ytop)
    lever = xs_tip0 + 6 - xr
    out = [_wall(xr, yt - 30, yb + 30, c)]
    out.append(_path(_poly(outline, closed=True), c.mut, 0.9, dash="3,3"))
    hook = _path(_poly(outline, closed=True), c.fg, 1.8, c.acc, fop=c.soft)
    out.append(_turn(lambda t: -math.degrees(math.atan(lift(t) / lever)), xr, yt + h / 2, hook))
    ya = ytop + hm + 10
    mate = (_rect(0, ytop, wm, hm, c.fg, c.fg, 1.5, fop=0.08) + _hatch_rect(0, ytop, wm, hm, c.mut, 6, 0.7)
            + _arrow(wm - 4, ya, wm - 30, ya, c.load, 2.2) + _t(wm + 2, ya + 4, "F", c.load, 13, "start"))
    out.append(_move(lambda t: (pos(t), 0.0), mate))
    out.append(_dim_h(xr, xs_tip0 + 6, 62, "L", c, ext=(yt - 3, 58)))
    out.append(_dim_v(372, yb, yd, "y", c, ext=(xs_tip1 + 4, 376), side=-1))
    out.append(_dim_v(42, yt, yb, "h", c, size=11))
    out.append(_t(xs_end + 4, yb + 12, "α", c.mut, 12, "start"))
    out.append(_t(xr + 8, yt - 6, "ε", c.acc, 12, "start"))
    return "".join(out)


def _plate(c: _C) -> str:
    x0, x1, y0 = 50.0, 246.0, 76.0
    xm, a = (x0 + x1) / 2, (x1 - x0) / 2
    xs = _linspace(x0, x1, 60)
    w = [16.0 * (1 - ((x - xm) / a) ** 2) ** 2 for x in xs]
    out = [_line(x0, y0, x1, y0, c.mut, 1.0, "4,3")]
    plate = _path(_poly(list(zip(xs, w))), c.fg, 6.0, extra=NSS)
    out.append(f'<g transform="translate(0,{_n(y0)})">{_scale(lambda t: (1.0, env(t)), 0.0, 0.0, plate)}</g>')
    for x, s in ((x0, -1), (x1, 1)):
        out.append(_wall(x, y0 - 20, y0 + 20, c, side=s))
    wd = lambda x: 16.0 * max(0.0, 1 - ((x - xm) / a) ** 2) ** 2   # noqa: E731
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


def _spring_path(x0: float, x1: float, ytop: float, ybot: float, n: int, front: bool) -> str:
    """A helical spring seen from the side between ytop and ybot: the front halves of the coils (or the back ones)."""
    pitch = (ybot - ytop) / (n + 1)
    segs = []
    y = ybot - pitch / 2
    for _ in range(n):
        if front:       # right -> left, going up
            segs.append(f"M{_n(x1)},{_n(y)} L{_n(x0)},{_n(y - pitch / 2)}")
        else:           # left -> right
            segs.append(f"M{_n(x0)},{_n(y - pitch / 2)} L{_n(x1)},{_n(y - pitch)}")
        y -= pitch
    if front:
        segs.append(f"M{_n(x0)},{_n(ybot)} L{_n(x1)},{_n(ybot - pitch / 2)}")
        segs.append(f"M{_n(x0)},{_n(ytop + pitch / 2)} L{_n(x1)},{_n(ytop)}")
    return " ".join(segs)


def _helical_spring(c: _C) -> str:
    x0, x1, yb, yt = 82.0, 142.0, 142.0, 36.0
    s_max = 30.0
    sp = lambda t: s_max * env(t)       # noqa: E731
    out = [_ground(56, 168, yb + 2, c)]
    out.append(_rect(60, yb - 4, 104, 6, c.fg, c.fg, 1.2, fop=0.15))
    nc = round(c.num("n", 6, 2, 14))
    coils = (_path(_spring_path(x0, x1, yt, yb - 4, nc, False), c.mut, 2.2, extra=NSS)
             + _path(_spring_path(x0, x1, yt, yb - 4, nc, True), c.fg, 3.4, extra=NSS))
    out.append(_scale(lambda t: (1.0, (yb - 4 - yt - sp(t)) / (yb - 4 - yt)), 0.0, yb - 4, coils))
    top = (_rect(60, yt - 6, 104, 6, c.fg, c.fg, 1.2, fop=0.15)
           + _arrow(112, yt - 34, 112, yt - 8, c.load, 2.4) + _t(121, yt - 20, "F", c.load, 13, "start"))
    out.append(_move(lambda t: (0.0, sp(t)), top))
    out.append(_line(164, yt - 6, 196, yt - 6, c.mut, 0.9, "3,3"))
    bar = _line(186, yt - 6, 186, yt - 5.9 + s_max, c.acc, 1.6, extra=NSS)
    out.append(_scale(lambda t: (1.0, sp(t) / s_max), 0.0, yt - 6, bar))
    out.append(_move(lambda t: (0.0, sp(t)), _line(180, yt - 6, 192, yt - 6, c.acc, 1.4)))
    out.append(_t(194, yt + 16, "s", c.acc, 12, "start"))
    out.append(_dim_v(44, yt - 6, yb - 4, "L_0", c, size=12))
    out.append(_dim_h(x0, x1, 160, "", c) + _t(x1 + 8, 164, "D", c.mut, 11, "start"))
    out.append(_t(x0 - 6, yb - 30, "d", c.mut, 11, "end"))
    # the characteristic F(s) with the working point
    gx, gy, gw, gh = 236.0, 146.0, 140.0, 118.0
    out.append(_arrow(gx, gy, gx + gw + 8, gy, c.mut, 1.0, 6, 2.6) + _arrow(gx, gy, gx, gy - gh - 6, c.mut, 1.0, 6, 2.6))
    out.append(_t(gx + gw + 6, gy + 15, "s", c.mut, 12, "end") + _t(gx - 6, gy - gh + 2, "F", c.mut, 12, "end"))
    ex, ey = gx + gw - 10, gy - gh + 14
    out.append(_line(gx, gy, ex, ey, c.acc, 2.0) + _t(gx + gw - 40, gy - gh + 18, "k", c.acc, 12, "end"))
    u = 0.78
    proj = (_line(gx, gy - (gy - ey) * u, gx + (ex - gx) * u, gy - (gy - ey) * u, c.mut, 0.9, "3,3", NSS)
            + _line(gx + (ex - gx) * u, gy, gx + (ex - gx) * u, gy - (gy - ey) * u, c.mut, 0.9, "3,3", NSS))
    out.append(_scale(lambda t: (env(t), env(t)), gx, gy, proj))
    dot = _circle(gx, gy, 4.0, c.load, c.load, 1.0)
    out.append(_move(lambda t: ((ex - gx) * u * env(t), -(gy - ey) * u * env(t)), dot))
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
    u = lambda t: amp * math.sin(2 * math.pi * f1 * t)     # noqa: E731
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
    tx = lambda t: gx0 + (gx1 - gx0) * t / t_end              # noqa: E731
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
    px = lambda r: rx0 + (r - 0.4) / 1.2 * (rx1 - rx0 - 6)    # noqa: E731
    py = lambda a: ry - a / rmax * 92                         # noqa: E731
    out.append(_arrow(rx0, ry, rx1, ry, c.mut, 1.0, 6, 2.6) + _arrow(rx0, ry, rx0, ry - 104, c.mut, 1.0, 6, 2.6))
    out.append(_path(_poly([(px(r), py(a)) for r, a in zip(fr, amp_r)]), c.acc, 1.8))
    hp = py(rmax / math.sqrt(2))
    r1, r2 = 1 - 0.12, 1 + 0.12
    out.append(_line(px(r1) - 4, hp, px(r2) + 4, hp, c.mut, 1.0, "3,2"))
    out.append(_line(px(r1), hp, px(r1), ry, c.mut, 0.8, "2,2") + _line(px(r2), hp, px(r2), ry, c.mut, 0.8, "2,2"))
    out.append(_t((px(r1) + px(r2)) / 2, ry + 14, "Δf", c.mut, 11))
    out.append(_t(rx1 - 2, ry + 14, "f", c.mut, 11, "end"))
    return "".join(out)


def _friction(c: _C) -> str:
    out = []
    ax, ay, bx = 18.0, 146.0, 214.0
    alpha = math.radians(24)
    top = ay - (bx - ax) * math.tan(alpha)
    out.append(_polygon([(ax, ay), (bx, ay), (bx, top)], c.mut, c.fg, 1.6, fop=0.07))
    out.append(_ground(ax - 4, bx + 6, ay + 1, c))
    out.append(_path(f"M{_n(ax + 40)},{_n(ay)} A40,40 0 0 0 {_n(ax + 40 * math.cos(alpha))},{_n(ay - 40 * math.sin(alpha))}",
                     c.mut, 1.0) + _t(ax + 50, ay - 6, "α", c.mut, 12, "start"))
    ux, uy = math.cos(alpha), -math.sin(alpha)         # up the slope (screen)
    nx, ny = -math.sin(alpha), -math.cos(alpha)        # outward normal

    def pos(t: float) -> float:                        # distance of the block along the slope from the foot
        tt = t % DUR
        if tt < 2.5:
            return 150.0 - 70.0 * _smooth((tt - 0.2) / 2.3)
        return 80.0 + 70.0 * _smooth((tt - 2.5) / 0.45)
    bw, bh = 40.0, 24.0
    s0 = 150.0
    bxc, byc = ax + s0 * ux, ay + s0 * uy            # middle of the block's base at s0
    deg = -math.degrees(alpha)
    block = (f'<g transform="rotate({_n(deg)} {_n(bxc)} {_n(byc)})">'
             + _rect(bxc - bw / 2, byc - bh, bw, bh, c.fg, c.acc, 1.6, fop=c.soft + 0.06) + "</g>")
    gx_, gy_ = bxc + nx * bh / 2, byc + ny * bh / 2  # centre of the block
    forces = (_arrow(gx_, gy_, gx_, gy_ + 40, c.load, 2.2) + _t(gx_ + 6, gy_ + 40, "G", c.load, 13, "start")
              + _arrow(bxc, byc, bxc + nx * 34, byc + ny * 34, c.acc, 1.7, 6.5, 3.0)
              + _t(bxc + nx * 34 - 4, byc + ny * 34 - 3, "N", c.acc, 12, "end")
              + _arrow(bxc + ux * (bw / 2 + 1), byc + uy * (bw / 2 + 1), bxc + ux * (bw / 2 + 30), byc + uy * (bw / 2 + 30),
                       c.acc, 1.7, 6.5, 3.0)
              + _t(bxc + ux * (bw / 2 + 32) + 2, byc + uy * (bw / 2 + 32) + 12, "μN", c.acc, 12, "start"))
    out.append(_move(lambda t: ((pos(t) - s0) * ux, (pos(t) - s0) * uy), block + forces))
    # belt over a drum (Euler-Eytelwein)
    dx, dy, r = 314.0, 62.0, 30.0
    drum = (_circle(dx, dy, r, c.fg, c.fg, 1.8, fop=0.06) + _circle(dx, dy, 5, c.fg, c.bg, 1.4)
            + "".join(_line(dx + 7 * math.cos(math.radians(a)), dy + 7 * math.sin(math.radians(a)),
                            dx + (r - 5) * math.cos(math.radians(a)), dy + (r - 5) * math.sin(math.radians(a)), c.mut, 1.2)
                      for a in (0, 120, 240)))
    out.append(_turn(lambda t: 120.0 * t / DUR, dx, dy, drum))
    rb = r + 2.5
    out.append(_path(f"M{_n(dx - rb)},{_n(dy)} A{_n(rb)},{_n(rb)} 0 0 1 {_n(dx + rb)},{_n(dy)} "
                     f"M{_n(dx - rb)},{_n(dy)} V128 M{_n(dx + rb)},{_n(dy)} V128", c.fg, 4.0))
    out.append(_arrow(dx + rb, 128, dx + rb, 156, c.load, 2.8) + _t(dx + rb + 8, 152, "T_1", c.load, 13, "start"))
    out.append(_arrow(dx - rb, 128, dx - rb, 150, c.load, 1.8) + _t(dx - rb - 8, 150, "T_2", c.load, 13, "end"))
    out.append(_path(f"M{_n(dx - 14)},{_n(dy)} A14,14 0 0 1 {_n(dx + 14)},{_n(dy)}", c.mut, 1.0, dash="2,2"))
    out.append(_t(dx, dy - 15 + 30, "β", c.mut, 12))
    out.append(_t(dx + r + 8, dy - r + 2, "μ", c.mut, 12, "start"))
    return "".join(out)


def _circle_d(cx: float, cy: float, r: float) -> str:
    """Path data of a full circle (two arcs), for compound paths."""
    return (f"M{_n(cx - r)},{_n(cy)} A{_n(r)},{_n(r)} 0 1 0 {_n(cx + r)},{_n(cy)} "
            f"A{_n(r)},{_n(r)} 0 1 0 {_n(cx - r)},{_n(cy)} Z")


def _annulus(cx: float, cy: float, r1: float, r2: float, col, fill, w=1.5, fop: float | None = None) -> str:
    return _path(_circle_d(cx, cy, r2) + " " + _circle_d(cx, cy, r1), col, w, fill, fop, extra=' fill-rule="evenodd"')


def _dbl_arrow(x1, y1, x2, y2, col, w=1.5, hl=5.5, hw=2.6) -> str:
    """A line with a head at both ends (a stress along it)."""
    dx, dy = x2 - x1, y2 - y1
    ln = math.hypot(dx, dy) or 1.0
    ux, uy = dx / ln, dy / ln
    return (_line(x1 + ux * (hl - 1), y1 + uy * (hl - 1), x2 - ux * (hl - 1), y2 - uy * (hl - 1), col, w)
            + _head(x2, y2, ux, uy, col, hl, hw) + _head(x1, y1, -ux, -uy, col, hl, hw))


def _dim_v_out(x, y1, y2, label, c: _C, size=11.0, ext: tuple[float, float] | None = None) -> str:
    """A small vertical dimension with the arrows outside (too short for inside arrows), the label to the right."""
    out = []
    if ext:
        out += [_line(ext[0], y1, ext[1], y1, c.mut, 0.8), _line(ext[0], y2, ext[1], y2, c.mut, 0.8)]
    out.append(_line(x, y1 - 10, x, y1 - 5, c.mut, 1.0) + _head(x, y1, 0, 1, c.mut, 6, 2.6))
    out.append(_line(x, y2 + 10, x, y2 + 5, c.mut, 1.0) + _head(x, y2, 0, -1, c.mut, 6, 2.6))
    out.append(_t(x + 5, (y1 + y2) / 2 + size * 0.35, label, c.mut, size, "start"))
    return "".join(out)


def _axes(x0, y0, x1, y1, c: _C, xlab: str, ylab: str, size=12.0) -> str:
    """Graph axes from the origin (x0, y0) to x1 (right) and y1 (up) with their labels."""
    return (_arrow(x0, y0, x1, y0, c.mut, 1.0, 6, 2.6) + _arrow(x0, y0, x0, y1, c.mut, 1.0, 6, 2.6)
            + _t(x1 - 2, y0 + 15, xlab, c.mut, size, "end") + _t(x0 - 5, y1 + 8, ylab, c.mut, size, "end"))


def _key_spline(c: _C) -> str:
    # cross-section: shaft with the key groove, hub bore with the keyway, the parallel key
    cx, cy, R, Ro, kb, t1, t2 = 92.0, 88.0, 40.0, 66.0, 12.0, 12.0, 12.0
    ys = math.sqrt(R * R - kb * kb)
    yk0, yk1 = cy - R - t2, cy - R + t1                      # top and bottom of the key
    arc = f"A{_n(R)},{_n(R)} 0 1 1 {_n(cx - kb)},{_n(cy - ys)} Z"
    bore = (f"M{_n(cx - kb)},{_n(cy - ys)} L{_n(cx - kb)},{_n(yk0)} L{_n(cx + kb)},{_n(yk0)} "
            f"L{_n(cx + kb)},{_n(cy - ys)} {arc}")
    shaft = (f"M{_n(cx - kb)},{_n(cy - ys)} L{_n(cx - kb)},{_n(yk1)} L{_n(cx + kb)},{_n(yk1)} "
             f"L{_n(cx + kb)},{_n(cy - ys)} {arc}")
    out = [_path(_circle_d(cx, cy, Ro) + " " + bore, c.fg, 1.6, c.fg, fop=0.08, extra=' fill-rule="evenodd"')]
    out.append(_path(shaft, c.fg, 1.6, c.acc, fop=c.soft))
    out.append(_rect(cx - kb, yk0, 2 * kb, t1 + t2, c.fg, c.fg, 1.6, fop=0.3))
    out.append(_line(cx - 5, cy, cx + 5, cy, c.mut, 1.0) + _line(cx, cy - 5, cx, cy + 5, c.mut, 1.0))
    # torque on the shaft (counter-clockwise): the shaft pushes the key at its lower right flank, the hub holds it at
    # the upper left one
    out.append(_turn(lambda t: -10 * env(t), cx, cy, _arc_arrow(cx, cy, 24, 200, 340, c.load, 2.0)))
    out.append(_t(cx + 26, cy + 26, "T", c.load, 13, "start"))
    g = lambda t: 0.03 + 0.97 * env(t)                       # noqa: E731
    for xf, ya, yb, s in ((cx - kb, yk0 + 1, cy - ys - 1, -1), (cx + kb, cy - ys + 1, yk1 - 1, 1)):
        ym = (ya + yb) / 2
        blk = (_rect(min(xf, xf + s * 11), ya, 11, yb - ya, "none", c.load, 0, fop=0.3)
               + _arrow(xf + s * 15, ym, xf + s * 0.5, ym, c.load, 1.5, 5, 2.4))
        out.append(_scale(lambda t: (g(t), 1.0), xf, ym, blk))
    out.append(_t(cx - kb - 18, yk0 + 10, "p", c.load, 13, "end"))
    out.append(_t(cx + kb + 18, yk1 + 1, "p", c.load, 13, "start"))
    # longitudinal section: shaft, hub, key; the pressure along the key is highest at the side the torque comes in
    yc, rs, rh = 88.0, 22.0, 42.0
    xs0, xs1, xh0, xh1, xk0, xk1 = 212.0, 386.0, 262.0, 360.0, 272.0, 350.0
    yt, ykb = yc - rs - 10, yc - rs + 7
    out.append(_rect(xs0, yc - rs, xs1 - xs0, 2 * rs, c.fg, c.acc, 1.6, fop=c.soft))
    out.append(_rect(xh0, yc - rh, xh1 - xh0, yt - (yc - rh), c.fg, c.fg, 1.5, fop=0.05)
               + _hatch_rect(xh0, yc - rh, xh1 - xh0, yt - (yc - rh), c.mut, 7, 0.7))
    out.append(_rect(xh0, yc + rs, xh1 - xh0, rh - rs, c.fg, c.fg, 1.5, fop=0.05)
               + _hatch_rect(xh0, yc + rs, xh1 - xh0, rh - rs, c.mut, 7, 0.7, True))
    out.append(_rect(xk0, yt, xk1 - xk0, ykb - yt, c.fg, c.fg, 1.6, fop=0.3))
    out.append(_line(xs0 - 6, yc, xs1 + 6, yc, c.mut, 0.8, "8,3,2,3"))
    tq = (f'<path d="M{_n(236)},{_n(yc - 30)} A8,30 0 0 1 {_n(236)},{_n(yc + 30)}" fill="none" '
          f'stroke="{c.load}" stroke-width="2.2"/>' + _head(234.5, yc + 31, -0.55, 0.85, c.load, 8, 3.6))
    out.append(_grow(lambda t: 0.7 + 0.3 * env(t), 240, yc, tq))
    out.append(_t(246, yc - 26, "T", c.load, 13, "start"))
    out.append(_dim_v(204, yc - rs, yc + rs, "d", c, ext=(214, 200)))
    out.append(_dim_h(xk0, xk1, 34, "l_tr", c, ext=(yt - 3, 30)))
    out.append(_dim_v_out(372, yt, yc - rs, "h′", c, ext=(xk1 + 2, 376)))
    gy, amp = 158.0, 22.0
    xs = _linspace(xk0, xk1, 40)
    pv = [0.45 + math.exp(-2.6 * (x - xk0) / (xk1 - xk0)) for x in xs]
    pk = max(pv)
    dia = _path(_poly([(xk0, gy)] + [(x, gy - amp * v / pk) for x, v in zip(xs, pv)] + [(xk1, gy)], closed=True),
                c.load, 1.4, c.load, fop=c.soft, extra=NSS)
    out.append(_line(xk0 - 8, gy, xk1 + 8, gy, c.mut, 1.0))
    out.append(_line(xk0, yc + rh + 3, xk0, gy, c.mut, 0.7, "2,3") + _line(xk1, yc + rh + 3, xk1, gy, c.mut, 0.7, "2,3"))
    out.append(_scale(lambda t: (1.0, env(t)), 0.0, gy, dia))
    out.append(_t(xk0 - 6, gy - 8, "p", c.load, 12, "end"))
    return "".join(out)


def _clevis_pin(c: _C) -> str:
    yc, rp = 62.0, 10.0
    wmax = 6.0
    xm, half = 140.0, 57.0                                      # middle of the pin, half the span between the cheeks

    def wpin(x: float) -> float:                                # the bent pin: a parabola between the cheeks
        u = abs(x - xm) / half
        return wmax * (1 - u * u) if u <= 1 else -2 * wmax * (u - 1)
    out = [_ground(60, 220, 17, c, below=False)]
    # fork: base and two cheeks
    fork = [(64, 18), (216, 18), (216, 88), (190, 88), (190, 30), (90, 30), (90, 88), (64, 88)]
    out.append(_polygon(fork, c.fg, fop=0.05))
    for x, y, w, h in ((64, 18, 152, 12), (64, 30, 26, 58), (190, 30, 26, 58)):
        out.append(_hatch_rect(x, y, w, h, c.mut, 7, 0.7))
    out.append(_path(_poly(fork, closed=True), c.fg, 1.5))
    # the eye (rod end) hangs on the pin and is pulled down by F
    eye = (_rect(98, 40, 84, 102, c.fg, c.fg, 1.5, fop=0.05) + _hatch_rect(98, 40, 84, 102, c.mut, 7, 0.7, True)
           + _arrow(140, 145, 140, 166, c.load, 2.4) + _t(150, 162, "F", c.load, 13, "start"))
    out.append(_move(lambda t: (0.0, wmax * env(t)), eye))
    # the pin (a thick stroke along its deflected axis: outline, opaque core, soft fill)
    xs = _linspace(62, 218, 60)
    axis = _poly([(x, wpin(x)) for x in xs])
    pin = (_path(axis, c.fg, 2 * rp + 2.6, extra=NSS) + _path(axis, c.bg, 2 * rp - 0.6, extra=NSS)
           + _path(axis, c.acc, 2 * rp - 0.6, extra=NSS + f' stroke-opacity="{_n(c.soft + 0.06)}"'))
    out.append(f'<g transform="translate(0,{_n(yc)})">{_scale(lambda t: (1.0, env(t)), 0.0, 0.0, pin)}</g>')
    out.append(_line(46, yc, 234, yc, c.mut, 0.8, "8,3,2,3"))
    # bearing pressure: the eye presses the pin down, the cheeks hold it up
    top = (_rect(104, yc - rp - 7, 72, 6, "none", c.load, 0, fop=0.3)
           + "".join(_arrow(x, yc - rp - 9, x, yc - rp - 0.5, c.load, 1.3, 4.5, 2.2) for x in (116, 140, 164)))
    out.append(_move(lambda t: (0.0, wmax * env(t)), _scale(lambda t: (1.0, 0.03 + 0.97 * env(t)), 0.0, yc - rp, top)))
    for x0 in (66.0, 192.0):
        bot = (_rect(x0, yc + rp + 1, 22, 6, "none", c.load, 0, fop=0.3)
               + _arrow(x0 + 11, yc + rp + 9, x0 + 11, yc + rp + 0.5, c.load, 1.3, 4.5, 2.2))
        out.append(_move(lambda t, x0=x0: (0.0, wpin(x0 + 11) * env(t)),
                         _scale(lambda t: (1.0, 0.03 + 0.97 * env(t)), 0.0, yc + rp, bot)))
    out.append(_t(77, 104, "p", c.load, 13))
    # the two shear planes
    for xs_ in (94.0, 186.0):
        out.append(_line(xs_, yc - 18, xs_, yc + 18, c.acc, 1.4, "3,2"))
        out.append(_t(xs_, 104, "τ", c.acc, 13))
    out.append(_dim_v(44, yc - rp, yc + rp, "d", c, ext=(50, 40)))
    # front view of the eye: the bearing pressure on the upper half of the pin
    ex, ey, re, rw = 318.0, 62.0, 38.0, 26.0
    yj = ey + math.sqrt(re * re - rw * rw)
    eye_f = _path(f"M{_n(ex - rw)},142 L{_n(ex - rw)},{_n(yj)} A{_n(re)},{_n(re)} 0 1 1 {_n(ex + rw)},{_n(yj)} "
                  f"L{_n(ex + rw)},142 Z " + _circle_d(ex, ey, 14.5), c.fg, 1.6, c.fg, fop=0.07, extra=' fill-rule="evenodd"')
    eye_f += _arrow(ex, 145, ex, 166, c.load, 2.4) + _t(ex + 10, 162, "F", c.load, 13, "start")
    out.append(_move(lambda t: (0.0, 2.0 * env(t)), eye_f))
    out.append(_circle(ex, ey, 13.5, c.fg, c.acc, 1.6, fop=c.soft + 0.06))
    out.append(_line(ex - 4, ey, ex + 4, ey, c.mut, 1.0) + _line(ex, ey - 4, ex, ey + 4, c.mut, 1.0))
    arr = ""
    for a in (30, 55, 90, 125, 150):
        ar = math.radians(a)
        ln = 13.0 * math.sin(ar) ** 1.5
        x2, y2 = ex + 14 * math.cos(ar), ey - 14 * math.sin(ar)
        x1, y1 = ex + (14 + ln) * math.cos(ar), ey - (14 + ln) * math.sin(ar)
        arr += _grow(lambda t: 0.03 + 0.97 * env(t), x2, y2, _arrow(x1, y1, x2, y2, c.load, 1.4, 5, 2.4))
    out.append(arr)
    out.append(_t(ex + re + 4, ey - 26, "p", c.load, 13, "start"))
    return "".join(out)


def _rivet(c: _C) -> str:
    yu, t = 44.0, 14.0
    ym, yl = yu + t, yu + 2 * t
    rows = round(c.num("rows", 1, 1, 4))
    n = c.num("n", 0.0, 1, 20)
    cols = min(5, math.ceil(n / rows)) if n else 2       # along the load; rows across
    xa, xd, wov = 30.0, 370.0, max(120.0, 60.0 * cols)
    xb, xc = 200 + wov / 2, 200 - wov / 2               # upper plate xa..xb, lower plate xc..xd
    rv = _linspace(xc + 30, xb - 30, cols) if cols > 1 else [200.0]
    r0, rh, hh = 7.0, 12.0, 9.0                          # hole radius, head radius and height
    pyu, pyl = 104.0, 156.0                              # plan view: the strip between these
    rp = min(rh, (pyl - pyu) / rows / 2 - 1.5)
    du = lambda t: (-2.5 * env(t), 0.0)                  # noqa: E731
    dl = lambda t: (2.5 * env(t), 0.0)                   # noqa: E731
    g = lambda t: 0.03 + 0.97 * env(t)                   # noqa: E731
    upper, lower = [], []
    upper.append(_rect(xa, yu, xb - xa, t, c.fg, c.fg, 1.5, fop=0.08))
    lower.append(_rect(xc, ym, xd - xc, t, c.fg, c.fg, 1.5, fop=0.08))
    for x in rv:
        upper.append(_path(f"M{_n(x - rh)},{_n(yu)} A{_n(rh)},{_n(hh)} 0 0 1 {_n(x + rh)},{_n(yu)} Z", c.fg, 1.5, c.acc,
                           fop=c.soft + 0.06) + _rect(x - r0, yu, 2 * r0, t, c.fg, c.acc, 1.5, fop=c.soft + 0.06))
        lower.append(_path(f"M{_n(x - rh)},{_n(yl)} A{_n(rh)},{_n(hh)} 0 0 0 {_n(x + rh)},{_n(yl)} Z", c.fg, 1.5, c.acc,
                           fop=c.soft + 0.06) + _rect(x - r0, ym, 2 * r0, t, c.fg, c.acc, 1.5, fop=c.soft + 0.06))
        # bearing: the upper plate (pulled left) presses the rivet at the right of its hole, the lower one at the left
        upper.append(_scale(lambda t_: (g(t_), 1.0), x + r0, yu + t / 2,
                            _rect(x + r0, yu + 2, 10, t - 4, "none", c.load, 0, fop=0.3)
                            + _arrow(x + r0 + 13, yu + t / 2, x + r0 + 0.5, yu + t / 2, c.load, 1.4, 4.5, 2.2)))
        lower.append(_scale(lambda t_: (g(t_), 1.0), x - r0, ym + t / 2,
                            _rect(x - r0 - 10, ym + 2, 10, t - 4, "none", c.load, 0, fop=0.3)
                            + _arrow(x - r0 - 13, ym + t / 2, x - r0 - 0.5, ym + t / 2, c.load, 1.4, 4.5, 2.2)))
    upper.append(_arrow(xa - 2, yu + t / 2, 8, yu + t / 2, c.load, 2.2))
    lower.append(_arrow(xd + 2, ym + t / 2, 392, ym + t / 2, c.load, 2.2))
    # plan view: the lower plate shows right of the upper one, its hidden end dashed; heads over the holes d0
    lower.append(_rect(xb, pyu, xd - xb, pyl - pyu, c.fg, c.fg, 1.5, fop=0.08)
                 + _line(xc, pyu, xc, pyl, c.mut, 1.1, "4,3"))
    upper.append(_rect(xa, pyu, xb - xa, pyl - pyu, c.fg, c.fg, 1.5, fop=0.08))
    for x in rv:
        for j in range(rows):
            yr = pyu + (pyl - pyu) * (j + 0.5) / rows
            upper.append(_circle(x, yr, rp, c.fg, c.acc, 1.5, fop=c.soft + 0.06)
                         + _circle(x, yr, rp * r0 / rh, c.mut, w=1.0, dash="3,2"))
    out = [_move(dl, "".join(lower)), _move(du, "".join(upper))]
    out.append(_line(xc - 10, ym, xb + 10, ym, c.acc, 1.2, "3,2"))
    out.append(_t(200, ym + 12, "τ", c.acc, 13))
    out.append(_t(16, yu - 6, "F", c.load, 13) + _t(384, yl + 14, "F", c.load, 13))
    out.append(_t(rv[1] + 26, yu - 4, "p", c.load, 13, "start"))
    out.append(_t(xa + 6, yu - 5, "t", c.mut, 12, "start"))
    out.append(_dim_h(xc, rv[0], 94, "e_1", c, size=11, ext=(yl + 12, 98)))
    if len(rv) > 1:
        out.append(_dim_h(rv[0], rv[1], 94, "p_1", c, size=11, ext=(yl + 12, 98)))
    out.append(_dim_h(rv[-1], xb, 94, "e_1", c, size=11, ext=(yl + 12, 98)))
    out.append(_t(rv[0] - rh - 3, (pyu + pyl) / 2 + 16, "d_0", c.mut, 11, "end"))
    return "".join(out)


def _flange(c: _C) -> str:
    ax = 124.0                                         # pipe axis
    rB, r0, r1, rG0, rG1, rC, rA = 28.0, 35.0, 46.0, 31.0, 47.0, 70.0, 92.0
    yp, yh, yr, yg = 4.0, 16.0, 40.0, 62.0             # pipe top, hub start, ring top, gasket top (upper flange)
    yg1 = yg + 5.0                                     # gasket bottom = top of the lower ring
    my = yg + yg1                                      # mirror: y -> my - y

    def half(s: float, mir: bool) -> str:
        """The section of one flange on one side of the axis (s = +1 right, -1 left), mirrored for the lower one."""
        def p(r: float, y: float) -> Pt:
            return ax + s * r, (my - y if mir else y)
        inner = [p(rB, yp), p(r0, yp), p(r0, yh), p(r1, yr), p(rC - 7, yr), p(rC - 7, yg), p(rB, yg)]
        ring = [p(rC + 7, yr), p(rA, yr), p(rA, yg), p(rC + 7, yg)]
        return (_polygon(inner, c.fg, c.fg, 1.5, fop=0.08) + _polygon(ring, c.fg, c.fg, 1.5, fop=0.08))

    def bolt_end(s: float, mir: bool) -> str:
        x, y = ax + s * rC, (my - yr if mir else yr)
        return _rect(x - 11, y if mir else y - 12, 22, 12, c.fg, c.acc, 1.4, fop=c.soft, rx=1.5)
    up = lambda t: (0.0, -1.5 * env(t))                # noqa: E731
    dn = lambda t: (0.0, 1.5 * env(t))                 # noqa: E731
    out = []
    for s in (-1, 1):
        x = ax + s * rC
        shank = _rect(x - 6, yr - 14, 12, my - 2 * yr + 36, c.fg, c.acc, 1.4, fop=c.soft)
        out.append(_scale(lambda t: (1.0, 1 + 3.0 * env(t) / (my - 2 * yr + 28)), 0.0, my / 2, shank))
    out.append(_move(up, half(-1, False) + half(1, False) + bolt_end(-1, False) + bolt_end(1, False)))
    out.append(_move(dn, half(-1, True) + half(1, True) + bolt_end(-1, True) + bolt_end(1, True)))
    for s in (-1, 1):
        out.append(_rect(min(ax + s * rG0, ax + s * rG1), yg, rG1 - rG0, yg1 - yg, c.acc, c.acc, 0.8, fop=0.55))
    out.append(_line(ax, 0, ax, 134, c.mut, 0.8, "8,3,2,3"))
    # internal pressure on the bore
    arr = ""
    for y in (14.0, 34.0, my - 34.0, my - 14.0):
        for s in (-1, 1):
            xw = ax + s * rB
            arr += _grow(lambda t: 0.03 + 0.97 * env(t), xw, y, _arrow(xw - s * 15, y, xw - s * 0.5, y, c.load, 1.6, 5.5, 2.6))
    out.append(arr)
    out.append(_t(ax, my / 2 + 5, "P", c.load, 13))
    # hub stress (longitudinal) at the large end of the hub
    out.append(_dbl_arrow(ax - r1 - 8, yh + 2, ax - r1 - 8, yr - 2, c.acc, 1.5))
    out.append(_t(ax - r1 - 8, yh - 4, "S_H", c.acc, 12))
    out.append(_t(ax + rC + 15, yr - 4, "W", c.acc, 13, "start"))
    out.append(_line(ax + rG0 + 2, yg1 + 1, ax + 18, 84, c.mut, 0.8) + _t(ax + 16, 92, "b", c.mut, 12, "end"))
    out.append(_dim_h(ax - rC, ax + rC, 154, "C", c, ext=(my - yr + 16, 158)))
    # flange stresses against the allowable
    bx0, by0 = 258.0, 140.0
    out.append(_arrow(bx0, by0, 392, by0, c.mut, 1.0, 6, 2.6) + _arrow(bx0, by0, bx0, 16, c.mut, 1.0, 6, 2.6))
    out.append(_t(bx0 - 5, 24, "S", c.mut, 12, "end"))
    lim = by0 - 92
    out.append(_line(bx0, lim, 384, lim, c.load, 1.1, "5,3") + _t(384, lim - 5, "S_f", c.load, 12, "end"))
    bars = ""
    for i, (lab, h) in enumerate((("S_H", 80.0), ("S_R", 56.0), ("S_T", 40.0))):
        x = 276 + 38 * i
        bars += _scale(lambda t: (1.0, 0.01 + 0.99 * env(t)), 0.0, by0,
                       _rect(x, by0 - h, 22, h, c.acc, c.acc, 1.4, fop=c.soft + 0.1))
        out.append(_t(x + 11, by0 + 16, lab, c.acc, 12))
    out.append(bars)
    return "".join(out)


def _fatigue_life(c: _C) -> str:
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


def _hardness(c: _C) -> str:
    cx, ys = 120.0, 100.0                              # axis of the indenter, surface of the specimen
    depth, gap = 5.0, 22.0
    half = depth / math.tan(math.radians(22))          # half width of the dent (faces at 136°)
    out = [_rect(30, ys, 180, 50, c.fg, c.fg, 1.5, fop=0.05) + _hatch_rect(30, ys, 180, 50, c.mut, 7, 0.7)]

    def press(t: float) -> float:                      # 0 .. 1 of the depth of the dent made so far; gone at the end
        if t <= 1.1:
            return min(1.0, max(0.0, ((gap + depth) * env(t) - gap) / depth))
        return 1.0 if t < 2.92 else 0.0
    dent = (_polygon([(cx - half, ys), (cx, ys + depth), (cx + half, ys)], c.bg)
            + _path(_poly([(cx - half, ys), (cx, ys + depth), (cx + half, ys)]), c.fg, 1.5, extra=NSS))
    out.append(_scale(lambda t: (press(t),) * 2, cx, ys, dent))
    # the indenter: a diamond pyramid in a holder, pushed in by F, then lifted
    ya = ys - gap                                      # tip at rest
    hw = 26.0
    hd = hw * math.tan(math.radians(22))
    ind = (_polygon([(cx - hw, ya - hd), (cx + hw, ya - hd), (cx, ya)], c.acc, c.fg, 1.5, fop=c.soft + 0.1)
           + _polygon([(cx - hw, ya - hd), (cx + hw, ya - hd), (cx + 13, ya - hd - 18), (cx - 13, ya - hd - 18)], c.fg, c.fg,
                      1.5, fop=0.1)
           + _rect(cx - 13, ya - hd - 36, 26, 18, c.fg, c.fg, 1.5, fop=0.1)
           + _arrow(cx, ya - hd - 62, cx, ya - hd - 38, c.load, 2.4) + _t(cx + 9, ya - hd - 46, "F", c.load, 13, "start")
           + _t(cx + hw + 4, ya - hd - 6, "136°", c.mut, 11, "start", False))
    out.append(_move(lambda t: (0.0, (gap + depth) * env(t)), ind))
    # the imprint seen from above: a square with the diagonals d₁, d₂
    px, py, hdg = 250.0, 62.0, 30.0
    imp = (_polygon([(px - hdg, py), (px, py - hdg), (px + hdg, py), (px, py + hdg)], c.fg, c.fg, 1.6, fop=0.1)
           + _polygon([(px - hdg, py), (px, py - hdg), (px, py)], c.fg, fop=0.12)
           + _polygon([(px + hdg, py), (px, py + hdg), (px, py)], c.fg, fop=0.12)
           + _line(px - hdg, py, px + hdg, py, c.fg, 1.0, extra=NSS) + _line(px, py - hdg, px, py + hdg, c.fg, 1.0, extra=NSS))
    out.append(_scale(lambda t: (press(t),) * 2, px, py, imp))
    out.append(_dim_h(px - hdg, px + hdg, 110, "d_1", c, size=11, ext=(py + 4, 114)))
    out.append(_dim_v(292, py - hdg, py + hdg, "d_2", c, size=11, ext=(px + 4, 296), side=1))
    # conversion HV -> Rm
    gx, gy = 336.0, 140.0
    out.append(_axes(gx, gy, 394, 20, c, "HV", "R_m", 11))
    out.append(_line(gx + 2, gy - 6, 386, 34, c.acc, 2.0))
    u = 0.55
    hx, hy = gx + 2 + (386 - gx - 2) * u, gy - 6 + (34 - gy + 6) * u
    out.append(_line(hx, gy, hx, hy, c.mut, 0.9, "3,3") + _line(hx, hy, gx + 6, hy, c.mut, 0.9, "3,3")
               + _head(gx + 1, hy, -1, 0, c.mut, 6, 2.6))
    out.append(_grow(press, hx, hy, _circle(hx, hy, 4.0, c.load, c.load)))
    return "".join(out)


def _shaft(c: _C) -> str:
    yc, rD, rd, rf = 78.0, 34.0, 22.0, 10.0
    x0, xs, x1 = 44.0, 156.0, 292.0
    d = c.num("d", 0.0, 0.0)
    if d > 0:                                            # the step of the form (none for a plain shaft)
        big_d = c.num("D", d, d)
        rd = rD * max(0.45, d / big_d)
        rf = min(rD - rd, max(1.5, rD * 2 * c.num("r", 0.0, 0.0) / big_d)) if rD - rd > 0.5 else 0.0
        if rf == 0:
            rd = rD
    shape = (f"M{_n(x0)},{_n(yc - rD)} L{_n(xs)},{_n(yc - rD)} L{_n(xs)},{_n(yc - rd - rf)} "
             f"A{_n(rf)},{_n(rf)} 0 0 0 {_n(xs + rf)},{_n(yc - rd)} L{_n(x1)},{_n(yc - rd)} L{_n(x1)},{_n(yc + rd)} "
             f"L{_n(xs + rf)},{_n(yc + rd)} A{_n(rf)},{_n(rf)} 0 0 0 {_n(xs)},{_n(yc + rd + rf)} L{_n(xs)},{_n(yc + rD)} "
             f"L{_n(x0)},{_n(yc + rD)} Z")
    out = [_path(shape, c.fg, 1.8, c.acc, fop=c.soft)]
    out.append(_line(x0 - 8, yc, x1 + 8, yc, c.mut, 0.8, "8,3,2,3"))
    # rotating bending: the fibre at the notch goes from tension to compression twice per loop
    turn = lambda t: 720.0 * t / DUR                   # noqa: E731
    sig = lambda t: env(t) * math.cos(math.radians(turn(t)))   # noqa: E731
    out.append(_turn(lambda t: -8 * env(t), x0, yc, _arc_arrow(x0, yc, 24, 220, 140, c.load, 2.0)))
    out.append(_turn(lambda t: 8 * env(t), x1, yc, _arc_arrow(x1, yc, 24, -40, 40, c.load, 2.0)))
    out.append(_t(x0 - 22, yc - 26, "M_b", c.load, 12, "start") + _t(x1 + 12, yc - 26, "M_b", c.load, 12, "start"))
    tq = (f'<path d="M{_n(240)},{_n(yc - 30)} A8,30 0 0 1 {_n(240)},{_n(yc + 30)}" fill="none" '
          f'stroke="{c.load}" stroke-width="2.2"/>' + _head(238.5, yc + 31, -0.55, 0.85, c.load, 8, 3.6))
    out.append(_grow(lambda t: 0.7 + 0.3 * env(t), 244, yc, tq))
    out.append(_t(252, yc + 36, "T", c.load, 13, "start"))
    nx, ny = xs + rf + 12, yc - rd - 7
    out.append(_scale(lambda t: (sig(t), 1.0), nx, ny, _dbl_arrow(nx - 11, ny, nx + 11, ny, c.acc, 1.6)))
    out.append(_t(nx + 18, ny - 2, "σ", c.acc, 13, "start"))
    out.append(_circle(xs + 3, yc - rd - 3, 2.4, c.acc, c.acc))
    out.append(_t(xs - 6, yc - rD - 6, "r", c.mut, 12, "end"))
    out.append(_line(xs - 4, yc - rD - 4, xs + 2, yc - rd - 4, c.mut, 0.8))
    out.append(_dim_v(62, yc - rD, yc + rD, "D", c, side=1))
    out.append(_dim_v(210, yc - rd, yc + rd, "d", c, side=1))
    # end view turning (n), the notch point marked
    ex, ey, er = 352.0, 46.0, 20.0
    out.append(_circle(ex, ey, er, c.fg, c.acc, 1.6, fop=c.soft))
    out.append(_turn(turn, ex, ey, _line(ex, ey, ex, ey - er + 3, c.mut, 1.0) + _circle(ex, ey - er, 3.0, c.acc, c.acc)))
    out.append(_arc_arrow(ex, ey, er + 8, 150, 60, c.mut, 1.4, 6, 2.8) + _t(ex - er - 8, ey - er + 2, "n", c.mut, 12, "end"))
    # the stress at the notch over time: the amplitude σ_a while the moment is on
    tx0, tx1, ty, ta = 306.0, 388.0, 128.0, 16.0
    out.append(_arrow(tx0, ty, 394, ty, c.mut, 1.0, 6, 2.6) + _arrow(tx0, ty + ta + 6, tx0, ty - ta - 12, c.mut, 1.0, 6, 2.6))
    out.append(_t(tx0 + 6, ty - ta - 6, "σ_a", c.mut, 11, "start") + _t(392, ty + 15, "t", c.mut, 11, "end"))
    out.append(_path(_poly([(tx0 + (tx1 - tx0) * t / DUR, ty - ta * sig(t)) for t in _linspace(0, DUR, 241)]), c.acc, 1.6))
    out.append(_move(lambda t: ((tx1 - tx0) * t / DUR, -ta * sig(t)), _circle(tx0, ty, 3.2, c.load, c.load)))
    return "".join(out)


def _critical_speed(c: _C) -> str:
    xa, xb, yc, amax = 34.0, 226.0, 64.0, 15.0
    zeta = 0.12

    def amp(r: float) -> float:                        # unbalance response, 0 at rest, peak at n = n_cr
        return r * r / math.sqrt((1 - r * r) ** 2 + (2 * zeta * r) ** 2)
    peak = amp(1.0)
    a = lambda t: amp(env(t)) / peak                   # noqa: E731
    whirl = lambda t: a(t) * math.cos(2 * math.pi * 4 / DUR * t)   # noqa: E731
    xs = _linspace(xa, xb, 50)
    bow = [amax * math.sin(math.pi * (x - xa) / (xb - xa)) for x in xs]
    out = [_line(xa - 10, yc, xb + 34, yc, c.mut, 0.8, "8,3,2,3")]
    out.append(_path(_poly([(x, yc + w) for x, w in zip(xs, bow)]), c.mut, 0.9, dash="3,3"))
    out.append(_path(_poly([(x, yc - w) for x, w in zip(xs, bow)]), c.mut, 0.9, dash="3,3"))
    shaft = _path(_poly(list(zip(xs, bow))), c.fg, 4.5, extra=NSS)
    out.append(f'<g transform="translate(0,{_n(yc)})">{_scale(lambda t: (1.0, whirl(t)), 0.0, 0.0, shaft)}</g>')
    out.append(_line(xb, yc, xb + 14, yc, c.fg, 4.5))
    xm = (xa + xb) / 2
    disc = (_rect(xm - 6, yc - 34, 12, 68, c.fg, c.acc, 1.6, fop=c.soft + 0.08, rx=2) + _t(xm + 12, yc - 24, "m", c.fg, 13, "start"))
    out.append(_move(lambda t: (0.0, amax * whirl(t)), disc))
    out.append(_pin(xa, yc + 3, c) + _roller(xb, yc + 3, c))
    tq = (f'<path d="M{_n(xb + 12)},{_n(yc - 18)} A6,18 0 0 1 {_n(xb + 12)},{_n(yc + 18)}" fill="none" '
          f'stroke="{c.mut}" stroke-width="1.6"/>' + _head(xb + 11, yc + 19, -0.55, 0.85, c.mut, 7, 3.0))
    out.append(tq)
    out.append(_t(xb + 14, yc - 24, "n", c.mut, 13))
    out.append(_dim_h(xa, xb, 124, "L", c, ext=(yc + 26, 128)))
    # amplitude against speed: the peak at the critical speed
    gx, gy = 262.0, 146.0
    out.append(_axes(gx, gy, 392, 18, c, "n", "y"))
    px = lambda r: gx + r / 2.0 * 116                  # noqa: E731
    py = lambda v: gy - v / peak * 108                 # noqa: E731
    out.append(_path(_poly([(px(r), py(amp(r))) for r in _linspace(0.0, 2.0, 120)]), c.acc, 2.0))
    out.append(_line(px(1), py(peak), px(1), gy, c.mut, 0.8, "3,3") + _t(px(1), gy + 16, "n_cr", c.acc, 12))
    out.append(_move(lambda t: (px(env(t)) - gx, py(amp(env(t))) - gy), _circle(gx, gy, 4.0, c.load, c.load)))
    return "".join(out)


def _rolling_bearing(c: _C) -> str:
    cx, cy = 96.0, 80.0
    rpitch, rb, z = 42.0, 8.5, 10
    out = [_annulus(cx, cy, 52, 64, c.fg, c.fg, 1.6, fop=0.1)]
    out.append(_circle(cx, cy, rpitch, c.mut, w=0.8, dash="2,3"))
    inner = (_annulus(cx, cy, 24, 32, c.fg, c.fg, 1.6, fop=0.1) + _circle(cx, cy, 23.2, "none", c.acc, 0, fop=c.soft)
             + "".join(_line(cx + 25 * math.cos(math.radians(a)), cy + 25 * math.sin(math.radians(a)),
                             cx + 31 * math.cos(math.radians(a)), cy + 31 * math.sin(math.radians(a)), c.fg, 1.8)
                       for a in (90, 210, 330)))
    out.append(_turn(lambda t: 360.0 * t / DUR, cx, cy, inner))
    balls = "".join(_circle(cx + rpitch * math.cos(2 * math.pi * k / z), cy + rpitch * math.sin(2 * math.pi * k / z), rb,
                            c.fg, c.acc, 1.5, fop=c.soft + 0.12) for k in range(z))
    out.append(_turn(lambda t: 144.0 * t / DUR, cx, cy, balls))
    out.append(_arc_arrow(cx, cy, 72, 62, 22, c.mut, 1.4, 6, 2.8) + _t(cx + 50, cy - 60, "n", c.mut, 12, "start"))
    # radial load on the shaft, the load zone: the reaction of the housing spread over the lower balls
    out.append(_move(lambda t: (0.0, -8 * (1 - env(t))), _arrow(cx, cy - 20, cx, cy + 16, c.load, 2.4)))
    out.append(_t(cx + 6, cy - 6, "F_r", c.load, 12, "start"))
    arr = ""
    for a in (-60, -40, -20, 0, 20, 40, 60):
        ar = math.radians(90 + a)
        ln = 16 * math.cos(math.radians(a)) ** 1.5
        x2, y2 = cx + 65 * math.cos(ar), cy + 65 * math.sin(ar)
        x1, y1 = cx + (65 + ln) * math.cos(ar), cy + (65 + ln) * math.sin(ar)
        arr += _grow(lambda t: 0.03 + 0.97 * env(t), x2, y2, _arrow(x1, y1, x2, y2, c.acc, 1.4, 5, 2.4))
    out.append(arr)
    # section: rings with their grooves, the balls, the shaft; the axial load on the inner ring
    sx, w2 = 262.0, 13.0

    def ring(y_face: float, y_back: float) -> str:      # a ring with a groove of radius 9 in its face at y_face
        s = 1 if y_back > y_face else -1
        return _path(f"M{_n(sx - w2)},{_n(y_face)} L{_n(sx - 7.5)},{_n(y_face)} A9,9 0 0 {0 if s > 0 else 1} "
                     f"{_n(sx + 7.5)},{_n(y_face)} L{_n(sx + w2)},{_n(y_face)} L{_n(sx + w2)},{_n(y_back)} "
                     f"L{_n(sx - w2)},{_n(y_back)} Z", c.fg, 1.5, c.fg, fop=0.1)
    out.append(_rect(226, cy - 24, 72, 48, c.fg, c.acc, 1.4, fop=c.soft))
    for s in (-1, 1):
        out.append(ring(cy + s * 52, cy + s * 64) + ring(cy + s * 32, cy + s * 24)
                   + _circle(sx, cy + s * rpitch, rb, c.fg, c.acc, 1.5, fop=c.soft + 0.12))
    out.append(_line(220, cy, 304, cy, c.mut, 0.8, "8,3,2,3"))
    out.append(_move(lambda t: (-8 * (1 - env(t)), 0.0), _arrow(226, cy - 28, sx - w2 - 1, cy - 28, c.load, 2.2)))
    out.append(_t(230, cy - 36, "F_a", c.load, 12, "start"))
    # life against the equivalent load: L10 = (C/P)³
    gx, gy = 322.0, 146.0
    out.append(_axes(gx, gy, 394, 18, c, "P", "L_10", 11))
    lp = lambda p: gy - 110 * (0.36 / p) ** 3        # noqa: E731
    xp = lambda p: gx + (p - 0.3) / 0.75 * 66         # noqa: E731
    out.append(_path(_poly([(xp(p), lp(p)) for p in _linspace(0.36, 1.05, 60)]), c.acc, 2.0))
    out.append(_t(390, 74, "(C/P)³", c.acc, 11, "end", False))
    pl = lambda t: 0.5 + 0.3 * env(t)                 # noqa: E731
    out.append(_move(lambda t: (xp(pl(t)) - gx, lp(pl(t)) - gy), _circle(gx, gy, 4.0, c.load, c.load)))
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
    "bonded_lap": _bonded_lap,
    "press_fit": _press_fit,
    "snap_fit": _snap_fit,
    "plate": _plate,
    "natural_frequency": _natural_frequency,
    "damping": _damping,
    "friction": _friction,
    "helical_spring": _helical_spring,
    "key_spline": _key_spline,
    "pin": _clevis_pin,
    "rivet": _rivet,
    "flange": _flange,
    "fatigue_life": _fatigue_life,
    "hardness": _hardness,
    "shaft": _shaft,
    "critical_speed": _critical_speed,
    "rolling_bearing": _rolling_bearing,
}
KINDS = tuple(_DRAW)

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
    "bonded_lap": (("F", "F"), ("L", "L"), ("t_1", "t1"), ("t_a", "ta")),
    "press_fit": (("d", "D_F"), ("D", "D_a"), ("L", "L"), ("U", "U_max")),
    "snap_fit": (("L", "L"), ("y", "y"), ("h", "h"), ("α", "alpha")),
    "plate": (("q", "q"), ("t", "t"), ("a", "a")),
    "helical_spring": (("F", "F"), ("d", "d"), ("D", "D"), ("L_0", "L0")),
    "natural_frequency": (("L", "L"), ("m", "mass"), ("k", "k")),
    "damping": (("ζ, δ", "zeta", "", None, "ζ"),),
    "friction": (("μ", "mu"), ("G", "G"), ("α", "angle")),
    "key_spline": (("T", "T"), ("d", "d"), ("l_tr", "L", "", None, "L")),
    "pin": (("F", "F"), ("d", "d")),
    "rivet": (("F", "F"), ("d_0", "d0"), ("t", "t1"), ("p_1", "p1")),
    "flange": (("P", "P"), ("C", "C"), ("n", "n_bolts", "", (8, 160, "start"))),
    "fatigue_life": (("σ_a", "sigma_a"), ("σ_m", "sigma_m"), ("R_m", "Rm", "", (392, 160, "end"))),
    "hardness": (("", "value", "@scale", (8, 160, "start")),),
    "shaft": (("D", "D"), ("d", "d"), ("r", "r"), ("T", "T_m")),
    "critical_speed": (("L", "L"), ("n", "n"), ("m", "discs[0].m")),
    "rolling_bearing": (("F_r", "Fr"), ("F_a", "Fa"), ("n", "n"), ("C", "C", "", (8, 160, "start"))),
}
_GOV: dict[str, tuple[tuple[str, str], ...]] = {
    "section": (("Iy", "I_y"),), "beam": (("extremes.M.abs.value", "M_max"),),
    "beam_torsion": (("sigma_eq_max", "σ_eq"),),
    "continuous_beam": (("extremes.M.abs.value", "M_max"),), "curved_beam": (("sigma_i", "σ_i"),),
    "ring": (("dD_load", "δ"),), "torsion_section": (("tau_max", "τ_max"),), "column": (("N_b_Rd", "N_b,Rd"),),
    "bolt_joint": (("sigma_red", "σ_red"),), "bolt_group": (("Q_max", "Q_max"),), "weld": (("governing.sigma_eq", "σ_eq"),),
    "bonded_lap": (("tau_max", "τ_max"),), "press_fit": (("p_max", "p_max"),), "snap_fit": (("strain", "ε"),),
    "plate": (("sigma_vm_max", "σ_vM"), ("w_max", "w_max")), "natural_frequency": (("f[0]", "f_1"),),
    "damping": (("Q", "Q"),), "friction": (("efficiency", "η"), ("T_raise", "T")),
    "helical_spring": (("tau_k", "τ_k"), ("sigma", "σ")), "key_spline": (("p_hub", "p_hub"),),
    "pin": (("sigma_b", "σ_b"),), "rivet": (("F_v_Ed", "F_v,Ed"),), "flange": (("seating.S_H", "S_H"),),
    "fatigue_life": (("D", "D"),), "hardness": (("Rm", "R_m"),), "shaft": (("S_D", "S_D"),),
    "critical_speed": (("n_cr", "n_cr"),), "rolling_bearing": (("L_nmh", "L_nm,h"),),
}
_MOVED = {"ring": ("R",), "torsion_section": ("T",), "weld": ("M",)}     # drawn symbols whose label is elsewhere
LAST_LABEL_BOXES: list = []        # the boxes of the result badge and the value labels of the last live picture (tests)
_RPOS: dict[str, tuple[float, float, str]] = {k: (392.0, 16.0, "end") for k in ("rivet", "flange")}  # else top left


def _live_labels(kind: str, values: dict, schema: dict) -> tuple[dict, list]:
    """{drawn symbol: (symbol, " = value")} for `_t` and [((x, y, anchor), symbol, text)] of the labels of their own."""
    live, extra = {}, []
    for drawn, path, unit, at, shown in (e + ("", None, None)[len(e) - 2:] for e in _LABELS.get(kind, ())):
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
    cands = list(_GOV.get(kind, ()))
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
    x, y, anchor = _RPOS.get(kind, (8.0, 16.0, "start"))
    col = _ucolor(u) if u is not None else c.acc
    wid = max(6.6 * (len(sym.replace("_", "")) + len(q) + 3) for sym, q in lines)
    bx = x - 3 if anchor == "start" else x - wid + 3
    out_ = [_rect(bx, y - 12, wid, 15 * len(lines) + 2, "none", c.bg, 0, fop=0.85, rx=3)]
    for i, (sym, q) in enumerate(lines):
        out_.append(_t(x, y + 15 * i, sym, col, 12, anchor, bold=True, tail=f" = {q}"))
    return "".join(out_)


def _svg(kind: str, theme_name: str, values: dict | None = None, result: dict | None = None,
         schema: dict | None = None) -> str:
    global _LIVE, _PLACE, LAST_LABEL_BOXES
    c = _C(theme_name, values)
    tail = ""
    if result:
        us = [x["utilization"] for x in result.get("checks") or [] if isinstance(x, dict)
              and isinstance(x.get("utilization"), (int, float)) and math.isfinite(x["utilization"])]
        u = max(us) if us else None
        if u is not None:
            c.fg = _ucolor(u)                    # the structure is the critical part
        tail = _result_badge(kind, result, u, c)
    extra = []
    if values:
        if schema is None:
            from feab.analytic import registry
            schema = registry.kinds().get(kind) or {}
        _LIVE, extra = _live_labels(kind, values, schema)
        _PLACE = []
    try:
        body = _DRAW.get(kind, _generic)(c)
        body += "".join(_t(x, y, sym, c.mut, 11, anchor, tail=t) for (x, y, anchor), sym, t in extra)
        if _PLACE:
            badge = [(float(a), float(b), float(a) + float(w), float(b) + float(h)) for a, b, w, h in
                     re.findall(r'<rect x="([-\d.]+)" y="([-\d.]+)" width="([\d.]+)" height="([\d.]+)"', tail)]
            body, LAST_LABEL_BOXES = _place_labels(body, _PLACE, badge, c.bg)
            LAST_LABEL_BOXES = badge + LAST_LABEL_BOXES
    finally:
        _LIVE = _PLACE = None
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
    the critical part by the worst utilization (green < 0.8, amber < 1, red). Input that does not fit gives the default
    picture, never an error."""
    if (isinstance(values, dict) and values) or isinstance(result, dict):
        try:
            return _svg(kind, theme_name, values if isinstance(values, dict) and values else None,
                        result if isinstance(result, dict) else None, schema)
        except Exception:                # noqa: BLE001 - odd input never breaks the window, the plain picture stays
            pass
    return _svg(kind, theme_name)


def still_time(kind: str) -> float:
    """The moment (s) of the animation that `render_diagram` draws: the loads applied."""
    return _STILL.get(kind, STILL_T)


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
