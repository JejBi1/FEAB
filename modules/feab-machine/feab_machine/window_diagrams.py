"""The schematics of the calculators of this module, drawn with the primitives of `feab.ui.calc_draw` (the rules of the pictures and of
their animation: `feab.ui.calc_diagrams`)."""
from __future__ import annotations

import math

from feab.ui.calc_draw import (
    annulus as _annulus, arc_arrow as _arc_arrow, arrow as _arrow, arrow_head as _head, axes as _axes, circle as _circle,
    circle_path as _circle_d, dim_h as _dim_h, dim_v as _dim_v, dim_v_out as _dim_v_out, double_arrow as _dbl_arrow, DUR, env,
    fmt as _n, ground_line as _ground, grow as _grow, hatch_rect as _hatch_rect, line as _line, move as _move, NSS,
    path as _path, Pen as _C, pin_support as _pin, points as _poly, polygon as _polygon, Pt, ramp as _ramp, rect as _rect,
    roller_support as _roller, scale_from as _scale, smooth as _smooth, spaced as _linspace, spring_path as _spring_path,
    text as _t, turn as _turn, wall_line as _wall)


def _radial(cx, cy, r, a_deg, ln, grow, col, w, hl, hw, out=False) -> str:
    """An arrow along the radius at a_deg (counter-clockwise on screen) between r and r + ln, pointing in (out=True:
    out), growing from r."""
    ca, sa = math.cos(math.radians(a_deg)), -math.sin(math.radians(a_deg))
    x0, y0, x1, y1 = cx + r * ca, cy + r * sa, cx + (r + ln) * ca, cy + (r + ln) * sa
    return _grow(grow, x0, y0, _arrow(x0, y0, x1, y1, col, w, hl, hw) if out else _arrow(x1, y1, x0, y0, col, w, hl, hw))


def bonded_lap(c: _C) -> str:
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


def press_fit(c: _C) -> str:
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
    out.append("".join(_radial(px_, py_, rf + 1, 22.5 + 45 * k, 15, lambda t: 0.02 + 0.98 * pp(t), c.load, 1.6, 6, 2.8,
                               out=True) for k in range(8)))
    out.append(_t(px_ + 30, py_ - 34, "p", c.load, 13, "start"))
    out.append(_t(px_ - 7, py_ + 5, "U", c.mut, 12))
    out.append(_t(px_ + ro - 2, py_ + ro + 2, "D", c.mut, 12, "start"))
    return "".join(out)


def snap_fit(c: _C) -> str:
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


def helical_spring(c: _C) -> str:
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


def friction(c: _C) -> str:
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


def key_spline(c: _C) -> str:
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


def clevis_pin(c: _C) -> str:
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
    out.append("".join(_radial(ex, ey, 14, a, 13.0 * math.sin(math.radians(a)) ** 1.5, lambda t: 0.03 + 0.97 * env(t),
                               c.load, 1.4, 5, 2.4) for a in (30, 55, 90, 125, 150)))
    out.append(_t(ex + re + 4, ey - 26, "p", c.load, 13, "start"))
    return "".join(out)


def rivet(c: _C) -> str:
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


def flange(c: _C) -> str:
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


def hardness(c: _C) -> str:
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


def shaft(c: _C) -> str:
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


def critical_speed(c: _C) -> str:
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


def rolling_bearing(c: _C) -> str:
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
    # -90 - a: the lower half (screen y points down)
    out.append("".join(_radial(cx, cy, 65, -90 - a, 16 * math.cos(math.radians(a)) ** 1.5, lambda t: 0.03 + 0.97 * env(t),
                               c.acc, 1.4, 5, 2.4) for a in (-60, -40, -20, 0, 20, 40, 60)))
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
