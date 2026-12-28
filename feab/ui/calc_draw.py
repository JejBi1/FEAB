"""The drawing primitives of the calculator schematics (`feab.ui.calc_diagrams`, and the pictures that an optional module brings
for its calculators): lines, arrows, supports, dimensions, labels and the animation as pieces of SVG text.

Every function returns a piece of SVG; `Pen` holds the colours of the theme and the values of the form. The rules of the
animation are in the docstring of `calc_diagrams`. `live` and `places` are set by `calc_diagrams` while it draws a live
picture: `text` then writes the values of the form at their symbols."""
from __future__ import annotations

import math
import re
from collections.abc import Callable, Iterable
from html import escape

from feab.ui.theme import palette

W, H = 400, 170                  # the viewBox
DUR = 3.0                        # s, one loop of every animation
STEP = 0.05                      # s between the sampled values of an animation
TIMES = [i * STEP for i in range(round(DUR / STEP) + 1)]

OK, WARN, BAD = "#2ea05a", "#d69614", "#d23c32"     # the colours of a utilization (`ucolor`)
Pt = tuple[float, float]


# ---------------------------------------------------------------------------------------------------------- colours
class Pen:
    """The colours of one theme: structure, muted (dimensions, hatching), accent (supports, results), load, background;
    and the values of the form (`v`, empty for the default picture) that set the proportions."""

    def __init__(self, theme_name: str, values: dict | None = None):
        self.v = values if isinstance(values, dict) else {}
        pal = palette(theme_name)
        dark = luma(pal["input"]) < 0.4
        self.bg = pal["input"]
        self.border = pal["border"]
        self.fg = pal["text"]
        self.mut = pal["muted"]
        self.acc = mix(pal["sel_bg"], "#ffffff", 0.3) if dark else pal["sel_bg"]
        self.load = "#f05252" if dark else "#dc2626"
        self.soft = 0.22 if dark else 0.14         # fill-opacity of the soft fills

    def num(self, path: str, default: float, lo: float = -math.inf, hi: float = math.inf) -> float:
        """The size or count at `path` of the values clamped to lo..hi; `default` when it is missing, 0 (an empty form)
        or not a number."""
        v = value_at(self.v, path)
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or v == 0:
            return default
        return min(hi, max(lo, float(v)))

    def word(self, path: str, choices: Iterable[str], default: str) -> str:
        v = value_at(self.v, path)
        return v if isinstance(v, str) and v in choices else default


def rgb(h: str) -> tuple[int, int, int]:
    h = h.lstrip("#")
    return int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)


def luma(h: str) -> float:
    r, g, b = rgb(h)
    return (0.2126 * r + 0.7152 * g + 0.0722 * b) / 255.0


def mix(a: str, b: str, f: float) -> str:
    """Colour `a` moved by the fraction `f` toward `b`."""
    ra, ga, ba = rgb(a)
    rb, gb, bb = rgb(b)
    return "#{:02x}{:02x}{:02x}".format(*(round(x + (y - x) * f) for x, y in ((ra, rb), (ga, gb), (ba, bb))))


# ------------------------------------------------------------------------------------------------- time functions
def smooth(u: float) -> float:
    u = min(1.0, max(0.0, u))
    return u * u * (3.0 - 2.0 * u)


def ramp(t: float, a: float = 0.3, b: float = 1.1, c: float = 2.1, d: float = 2.9) -> float:
    """0 before a, rises smoothly to 1 at b, holds, falls back to 0 between c and d."""
    if t <= b:
        return smooth((t - a) / (b - a))
    return 1.0 - smooth((t - c) / (d - c))


def env(t: float) -> float:
    """The load envelope shared by the static calculators: off, applied (1.1 ... 2.1 s), released."""
    return ramp(t)


def fmt(v: float) -> str:
    s = f"{v:.2f}".rstrip("0").rstrip(".")
    return "0" if s in ("-0", "") else s


def samples(fn: Callable[[float], Iterable[float] | float]) -> str:
    out = []
    for t in TIMES:
        v = fn(t)
        out.append(fmt(v) if isinstance(v, (int, float)) else ",".join(fmt(x) for x in v))
    return ";".join(out)


def animated(kind: str, fn) -> str:
    return (f'<animateTransform attributeName="transform" type="{kind}" values="{samples(fn)}" '
            f'dur="{fmt(DUR)}s" repeatCount="indefinite"/>')


def move(fn: Callable[[float], Pt], body: str) -> str:
    """`body` translated by fn(t) = (dx, dy)."""
    return f"<g>{animated('translate', fn)}{body}</g>"


def turn(fn: Callable[[float], float], cx: float, cy: float, body: str) -> str:
    """`body` rotated by fn(t) degrees (clockwise on screen) about (cx, cy)."""
    rot = (f'<animateTransform attributeName="transform" type="rotate" '
           f'values="{";".join(f"{fmt(fn(t))} {fmt(cx)} {fmt(cy)}" for t in TIMES)}" dur="{fmt(DUR)}s" repeatCount="indefinite"/>')
    return f"<g>{rot}{body}</g>"


def scale_from(fn: Callable[[float], Pt], px: float, py: float, body: str) -> str:
    """`body` scaled by fn(t) = (sx, sy) about the point (px, py); a zero factor is kept just above zero."""
    def safe(t: float) -> Pt:
        sx, sy = fn(t)
        return (sx if abs(sx) > 0.002 else 0.002), (sy if abs(sy) > 0.002 else 0.002)
    return (f'<g transform="translate({fmt(px)},{fmt(py)})"><g>{animated("scale", safe)}'
            f'<g transform="translate({fmt(-px)},{fmt(-py)})">{body}</g></g></g>')


def grow(fn: Callable[[float], float], px: float, py: float, body: str) -> str:
    """`body` scaled uniformly by fn(t) about (px, py): an arrow or a diagram growing out of its base."""
    return scale_from(lambda t: (fn(t), fn(t)), px, py, body)


# ------------------------------------------------------------------------------------------------------ primitives
NSS = ' vector-effect="non-scaling-stroke"'


def line(x1, y1, x2, y2, col, w=1.5, dash="", extra="") -> str:
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<line x1="{fmt(x1)}" y1="{fmt(y1)}" x2="{fmt(x2)}" y2="{fmt(y2)}" stroke="{col}" stroke-width="{fmt(w)}"'
            f' stroke-linecap="round"{d}{extra}/>')


def path(d: str, col, w=1.5, fill="none", fop: float | None = None, dash="", extra="") -> str:
    f = f' fill-opacity="{fmt(fop)}"' if fop is not None else ""
    ds = f' stroke-dasharray="{dash}"' if dash else ""
    sw = f' stroke="{col}" stroke-width="{fmt(w)}"' if col != "none" else ' stroke="none"'
    return f'<path d="{d}" fill="{fill}"{f}{sw}{ds} stroke-linejoin="round" stroke-linecap="round"{extra}/>'


def points(pts: Iterable[Pt], closed: bool = False) -> str:
    pts = list(pts)
    d = "M" + " L".join(f"{fmt(x)},{fmt(y)}" for x, y in pts)
    return d + (" Z" if closed else "")


def polygon(pts: Iterable[Pt], fill, stroke="none", w=1.0, fop: float | None = None) -> str:
    f = f' fill-opacity="{fmt(fop)}"' if fop is not None else ""
    s = f' stroke="{stroke}" stroke-width="{fmt(w)}" stroke-linejoin="round"' if stroke != "none" else ""
    return f'<polygon points="{" ".join(f"{fmt(x)},{fmt(y)}" for x, y in pts)}" fill="{fill}"{f}{s}/>'


def circle(cx, cy, r, stroke="none", fill="none", w=1.5, fop: float | None = None, dash="", extra="") -> str:
    f = f' fill-opacity="{fmt(fop)}"' if fop is not None else ""
    ds = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<circle cx="{fmt(cx)}" cy="{fmt(cy)}" r="{fmt(r)}" fill="{fill}"{f} stroke="{stroke}" '
            f'stroke-width="{fmt(w)}"{ds}{extra}/>')


def rect(x, y, w, h, stroke, fill="none", sw=1.6, fop: float | None = None, rx=0.0) -> str:
    f = f' fill-opacity="{fmt(fop)}"' if fop is not None else ""
    r = f' rx="{fmt(rx)}"' if rx else ""
    return (f'<rect x="{fmt(x)}" y="{fmt(y)}" width="{fmt(w)}" height="{fmt(h)}"{r} fill="{fill}"{f} '
            f'stroke="{stroke}" stroke-width="{fmt(sw)}" stroke-linejoin="round"/>')


def arrow_head(x2, y2, ux, uy, col, hl=8.0, hw=3.6) -> str:
    bx, by = x2 - ux * hl, y2 - uy * hl
    return polygon([(x2, y2), (bx - uy * hw, by + ux * hw), (bx + uy * hw, by - ux * hw)], col)


def arrow(x1, y1, x2, y2, col, w=2.0, hl=8.0, hw=3.6) -> str:
    """A straight arrow with its tip at (x2, y2), the head a polygon (Qt draws no markers)."""
    dx, dy = x2 - x1, y2 - y1
    ln = math.hypot(dx, dy) or 1.0
    ux, uy = dx / ln, dy / ln
    return line(x1, y1, x2 - ux * (hl - 1.0), y2 - uy * (hl - 1.0), col, w) + arrow_head(x2, y2, ux, uy, col, hl, hw)


def arc_arrow(cx, cy, r, a1, a2, col, w=2.0, hl=8.0, hw=3.6) -> str:
    """A circular arc arrow from angle a1 to a2 (degrees, mathematical sense: counter-clockwise on screen when a2 > a1);
    the head at a2."""
    n = max(8, int(abs(a2 - a1) / 6))
    sgn = 1.0 if a2 > a1 else -1.0
    a_end = math.radians(a2)
    tx, ty = -math.sin(a_end) * sgn, -math.cos(a_end) * sgn        # tangent of motion on screen
    cut = math.degrees((hl - 1.0) / r)                              # the arc is shortened under the head
    arc = [a1 + (a2 - cut * sgn - a1) * i / n for i in range(n + 1)]
    pts = [(cx + r * math.cos(math.radians(a)), cy - r * math.sin(math.radians(a))) for a in arc]
    return path(points(pts), col, w) + arrow_head(cx + r * math.cos(a_end), cy - r * math.sin(a_end), tx, ty, col, hl, hw)


def text(x, y, s: str, col, size=12.0, anchor="middle", italic=True, bold=False, tail: str = "") -> str:
    """A label; "F_M" puts M as a subscript, `tail` (" = 12 kN") follows upright. While a live picture is drawn the first
    label of a symbol in `live` gets its value as the tail and stays inside the picture."""
    if live is not None and s in live:
        s, tail = live.pop(s)
        if not s and not tail:                  # its value is written at a place of its own
            return ""
    if tail:
        half = 0.3 * size * (len(s.replace("_", "")) + len(tail))          # about half the width of the text
        lo, hi = 4 + half * {"start": 0, "middle": 1, "end": 2}[anchor], W - 4 - half * {"start": 2, "middle": 1, "end": 0}[anchor]
        x = min(max(x, lo), max(lo, hi))
        if places is not None and not bold:      # a live value: placed clear of the other values at the end, on a halo
            places.append(dict(x=x, y=y, s=s, col=col, size=size, anchor=anchor, italic=italic, tail=tail))
            return f"\x00{len(places) - 1}\x00"
    return plain_text(x, y, s, col, size, anchor, italic, bold, tail)


def plain_text(x, y, s: str, col, size=12.0, anchor="middle", italic=True, bold=False, tail: str = "") -> str:
    main, _, sub = s.partition("_")
    st = ' font-style="italic"' if italic else ""
    bw = ' font-weight="bold"' if bold else ""
    body = escape(main)
    if sub:
        body += f'<tspan font-size="{fmt(size * 0.72)}" dy="{fmt(size * 0.28)}">{escape(sub)}</tspan>'
    if tail:
        body += f'<tspan font-style="normal" dy="{fmt(-size * 0.28 if sub else 0)}">{escape(tail)}</tspan>'
    return (f'<text x="{fmt(x)}" y="{fmt(y)}" fill="{col}" font-size="{fmt(size)}" text-anchor="{anchor}"{st}{bw}>'
            f'{body}</text>')


def hatch_rect(x, y, w, h, col, step=6.0, sw=0.9, flip=False) -> str:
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
        out.append(line(xa, ya, xb, yb, col, sw))
        s += step
    return "".join(out)


def ground_line(x1, x2, y, c: Pen, below=True) -> str:
    """A ground line with short hatching under it (above when `below` is False)."""
    out = [line(x1, y, x2, y, c.mut, 1.4)]
    x = x1 + 4.0
    d = 5.0 if below else -5.0
    while x <= x2 + 0.1:
        out.append(line(x, y, x - 5.0, y + d, c.mut, 1.0))
        x += 6.0
    return "".join(out)


def wall_line(x, y1, y2, c: Pen, side=-1) -> str:
    """A fixed clamp: a vertical support line with hatching on `side` (-1 left, +1 right)."""
    out = [line(x, y1, x, y2, c.acc, 2.2)]
    y = y1 + 3.0
    while y <= y2:
        out.append(line(x, y, x + side * 6.0, y + 6.0, c.mut, 1.0))
        y += 6.0
    return "".join(out)


def pin_support(x, y, c: Pen) -> str:
    """A pinned support with its hinge at (x, y)."""
    return (polygon([(x, y), (x - 10, y + 15), (x + 10, y + 15)], c.acc, c.acc, 1.6, fop=c.soft)
            + circle(x, y, 2.6, c.acc, c.bg, 1.5) + ground_line(x - 15, x + 15, y + 16.5, c))


def roller_support(x, y, c: Pen) -> str:
    """A roller support with its hinge at (x, y)."""
    return (polygon([(x, y), (x - 9, y + 11), (x + 9, y + 11)], c.acc, c.acc, 1.6, fop=c.soft)
            + circle(x, y, 2.4, c.acc, c.bg, 1.4)
            + circle(x - 5, y + 14, 2.3, c.acc, "none", 1.3) + circle(x + 5, y + 14, 2.3, c.acc, "none", 1.3)
            + ground_line(x - 14, x + 14, y + 17.5, c))


def dim_h(x1, x2, y, label, c: Pen, size=12.0, ext: tuple[float, float] | None = None, above=True) -> str:
    """A horizontal dimension with arrow heads and the label above (or below) its middle; `ext` = (y_from, y_to) draws
    the extension lines."""
    out = []
    if ext:
        out += [line(x1, ext[0], x1, ext[1], c.mut, 0.8), line(x2, ext[0], x2, ext[1], c.mut, 0.8)]
    out.append(line(x1 + 5, y, x2 - 5, y, c.mut, 1.0))
    out.append(arrow_head(x1, y, -1, 0, c.mut, 6, 2.6) + arrow_head(x2, y, 1, 0, c.mut, 6, 2.6))
    out.append(text((x1 + x2) / 2, y - 4 if above else y + size, label, c.mut, size))
    return "".join(out)


def dim_v(x, y1, y2, label, c: Pen, size=12.0, ext: tuple[float, float] | None = None, side=-1) -> str:
    out = []
    if ext:
        out += [line(ext[0], y1, ext[1], y1, c.mut, 0.8), line(ext[0], y2, ext[1], y2, c.mut, 0.8)]
    out.append(line(x, y1 + 5, x, y2 - 5, c.mut, 1.0))
    out.append(arrow_head(x, y1, 0, -1, c.mut, 6, 2.6) + arrow_head(x, y2, 0, 1, c.mut, 6, 2.6))
    out.append(text(x + side * 5, (y1 + y2) / 2 + size * 0.35, label, c.mut, size, "end" if side < 0 else "start"))
    return "".join(out)


def load_row(xs: list[float], y_top: float, y_tip: float, defl: Callable[[float], float], c: Pen, lift=9.0,
             size: Callable[[float], float] = lambda x: 1.0) -> str:
    """A distributed load: arrows at `xs` from y_top to y_tip with a line over them; they push in with `env` and follow
    the deflection defl(x) (px at the full load) of the structure under them. `size` (-1..1) = the intensity at x: the length
    of the arrow, a negative one points up."""
    out = []
    y = lambda x: y_tip - abs(size(x)) * (y_tip - y_top)
    for x in xs:
        if abs(size(x)) > 0.3:                                     # a shorter one would be only a head
            ends = (y(x), y_tip) if size(x) > 0 else (y_tip, y(x))
            out.append(move(lambda t, x=x: (0.0, defl(x) * env(t) - lift * (1 - env(t))),
                             arrow(x, ends[0], x, ends[1], c.load, 1.5, 6.5, 3.0)))
    top = path(points([(x, y(x) + defl(x)) for x in spaced(xs[0], xs[-1], 40)]), c.load, 1.6, extra=NSS)
    out.append(move(lambda t: (0.0, -lift * (1 - env(t))), scale_from(lambda t: (1.0, env(t)), 0.0, y_top, top)))
    return "".join(out)


def spaced(a: float, b: float, n: int) -> list[float]:
    return [a + (b - a) * i / (n - 1) for i in range(n)]


def defl_from_moment(xs: list[float], m: list[float]) -> list[float]:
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


def normalized(v: list[float], amp: float) -> list[float]:
    big = max(abs(x) for x in v) or 1.0
    return [amp * x / big for x in v]


# ----------------------------------------------------------------------------- live pictures: the input and the result
live: dict[str, tuple[str, str]] | None = None     # while a live picture is drawn: {drawn symbol: (symbol, " = value")}
places: list[dict] | None = None    # while a live picture is drawn: the value labels, placed at the end (`place_labels`)
GLYPH = {**dict.fromkeys("il.,:;!|' ", 0.3), **dict.fromkeys("fjrtI()[]-/", 0.38), **dict.fromkeys("mwMW", 0.86),
          **dict.fromkeys("ABCDEFGHKNOPQRSTUVXYZ", 0.66)}    # width / font size of a glyph (the rest about 0.56)


def label_box(x: float, y: float, s: str, size: float, anchor: str, tail: str) -> tuple[float, float, float, float]:
    """(x0, y0, x1, y1) of a label of `text`, estimated from the glyph widths of Segoe UI / Helvetica."""
    main, _, sub = s.partition("_")
    w = size * (sum(GLYPH.get(ch, 0.56) for ch in main + tail) + 0.72 * sum(GLYPH.get(ch, 0.56) for ch in sub))
    x0 = x - w * {"start": 0.0, "middle": 0.5, "end": 1.0}[anchor]
    return x0, y - 0.78 * size, x0 + w, y + (0.5 if sub else 0.24) * size


def overlap(a, b, gap: float = 1.0) -> bool:
    return a[0] < b[2] + gap and b[0] < a[2] + gap and a[1] < b[3] + gap and b[1] < a[3] + gap


def place_labels(svg: str, labels: list[dict], fixed: list, bg: str) -> tuple[str, list]:
    """The value labels of a live picture written where their placeholders are, each moved by the smallest step (up or
    down first, then sideways) that keeps it clear of the labels placed before it, of `fixed` (the result badge) and of
    the frame, on a halo of the background so the lines under it stay readable. Returns the SVG and the boxes."""
    steps = sorted({(dx, dy) for dx in range(-48, 49, 4) for dy in range(-24, 25, 3)},
                   key=lambda d: (abs(d[1]) / 3 + abs(d[0]) / 2, abs(d[0]), d[1]))
    boxes, placed = [], list(fixed)
    for lb in labels:
        x, y = lb["x"], lb["y"]
        for dx, dy in steps:
            b = label_box(x + dx, y + dy, lb["s"], lb["size"], lb["anchor"], lb["tail"])
            if b[0] >= 2 and b[1] >= 2 and b[2] <= W - 2 and b[3] <= H - 2 and not any(overlap(b, o) for o in placed):
                x, y = x + dx, y + dy
                break
        b = label_box(x, y, lb["s"], lb["size"], lb["anchor"], lb["tail"])
        placed.append(b)
        boxes.append(b)
        lb["svg"] = (rect(b[0] - 1.5, b[1], b[2] - b[0] + 3, b[3] - b[1], "none", bg, 0, fop=0.82, rx=2.5)
                     + plain_text(x, y, lb["s"], lb["col"], lb["size"], lb["anchor"], lb["italic"], False, lb["tail"]))
    return re.sub(r"\x00(\d+)\x00", lambda m: labels[int(m.group(1))]["svg"], svg), boxes


SCALE = {"N": ((1e6, "MN"), (1e3, "kN")), "N mm": ((1e9, "MN m"), (1e6, "kN m"), (1e3, "N m")), "mm": ((1e3, "m"),),
          "N/mm": ((1e3, "kN/mm"),), "Hz": ((1e3, "kHz"),)}
UNIT = {"mm^2": "mm²", "mm^3": "mm³", "mm^4": "mm⁴", "t/mm^3": "t/mm³", "1/min": "min⁻¹", "deg": "°", "-": ""}


def value_at(d, path: str):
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


def schema_unit(schema: dict, path: str) -> str:
    """The unit of the field at `path` in the schema of a calculator (an item of a list without its own: the list's)."""
    s, unit = schema if isinstance(schema, dict) else {}, ""
    for part in path.split("."):
        s = (s.get("properties") or {}).get(part.split("[")[0]) or {}
        unit = str(s.get("unit") or "")
        if "[" in part:
            s = s.get("items") or {}
            unit = str(s.get("unit") or unit)
    return unit


def num3(v: float) -> str:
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


def quantity(v, unit: str) -> str | None:
    """'12 kN' of 12000 N (3 significant digits, a readable multiple); a short text as it is; None for anything else."""
    if isinstance(v, str):
        return v[:16] if v.strip() else None
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        return None
    v = float(v)
    if unit == "t" and abs(v) < 1:
        v, unit = v * 1e3, "kg"
    for f, u in SCALE.get(unit, ()):
        if abs(v) >= f:
            v, unit = v / f, u
            break
    unit = UNIT.get(unit, unit)
    return f"{num3(v)}{'' if unit in ('', '°') else ' '}{unit}"


def ucolor(u: float) -> str:
    """Green up to 0.9, amber up to 1, red above: the picture and the table of the checks alike."""
    return OK if u <= 0.9 else WARN if u <= 1.0 else BAD


def spring_path(x0: float, x1: float, ytop: float, ybot: float, n: int, front: bool) -> str:
    """A helical spring seen from the side between ytop and ybot: the front halves of the coils (or the back ones)."""
    pitch = (ybot - ytop) / (n + 1)
    segs = []
    y = ybot - pitch / 2
    for _ in range(n):
        if front:       # right -> left, going up
            segs.append(f"M{fmt(x1)},{fmt(y)} L{fmt(x0)},{fmt(y - pitch / 2)}")
        else:           # left -> right
            segs.append(f"M{fmt(x0)},{fmt(y - pitch / 2)} L{fmt(x1)},{fmt(y - pitch)}")
        y -= pitch
    if front:
        segs.append(f"M{fmt(x0)},{fmt(ybot)} L{fmt(x1)},{fmt(ybot - pitch / 2)}")
        segs.append(f"M{fmt(x0)},{fmt(ytop + pitch / 2)} L{fmt(x1)},{fmt(ytop)}")
    return " ".join(segs)


def circle_path(cx: float, cy: float, r: float) -> str:
    """Path data of a full circle (two arcs), for compound paths."""
    return (f"M{fmt(cx - r)},{fmt(cy)} A{fmt(r)},{fmt(r)} 0 1 0 {fmt(cx + r)},{fmt(cy)} "
            f"A{fmt(r)},{fmt(r)} 0 1 0 {fmt(cx - r)},{fmt(cy)} Z")


def annulus(cx: float, cy: float, r1: float, r2: float, col, fill, w=1.5, fop: float | None = None) -> str:
    return path(circle_path(cx, cy, r2) + " " + circle_path(cx, cy, r1), col, w, fill, fop, extra=' fill-rule="evenodd"')


def double_arrow(x1, y1, x2, y2, col, w=1.5, hl=5.5, hw=2.6) -> str:
    """A line with a head at both ends (a stress along it)."""
    dx, dy = x2 - x1, y2 - y1
    ln = math.hypot(dx, dy) or 1.0
    ux, uy = dx / ln, dy / ln
    return (line(x1 + ux * (hl - 1), y1 + uy * (hl - 1), x2 - ux * (hl - 1), y2 - uy * (hl - 1), col, w)
            + arrow_head(x2, y2, ux, uy, col, hl, hw) + arrow_head(x1, y1, -ux, -uy, col, hl, hw))


def dim_v_out(x, y1, y2, label, c: Pen, size=11.0, ext: tuple[float, float] | None = None) -> str:
    """A small vertical dimension with the arrows outside (too short for inside arrows), the label to the right."""
    out = []
    if ext:
        out += [line(ext[0], y1, ext[1], y1, c.mut, 0.8), line(ext[0], y2, ext[1], y2, c.mut, 0.8)]
    out.append(line(x, y1 - 10, x, y1 - 5, c.mut, 1.0) + arrow_head(x, y1, 0, 1, c.mut, 6, 2.6))
    out.append(line(x, y2 + 10, x, y2 + 5, c.mut, 1.0) + arrow_head(x, y2, 0, -1, c.mut, 6, 2.6))
    out.append(text(x + 5, (y1 + y2) / 2 + size * 0.35, label, c.mut, size, "start"))
    return "".join(out)


def axes(x0, y0, x1, y1, c: Pen, xlab: str, ylab: str, size=12.0) -> str:
    """Graph axes from the origin (x0, y0) to x1 (right) and y1 (up) with their labels."""
    return (arrow(x0, y0, x1, y0, c.mut, 1.0, 6, 2.6) + arrow(x0, y0, x0, y1, c.mut, 1.0, 6, 2.6)
            + text(x1 - 2, y0 + 15, xlab, c.mut, size, "end") + text(x0 - 5, y1 + 8, ylab, c.mut, size, "end"))
