"""STEP geometry of the FEAB-Abaqus comparison models (Gmsh / OpenCASCADE), mm.

    .venv\\Scripts\\python examples\\abaqus\\geometry.py [out folder]

One function per model; each writes `<name>.step`. The same STEP is meshed by FEAB (Gmsh tet10) and, for the
independent comparison, by Abaqus/CAE (its own C3D10 mesh). Every face that carries a support or a load is its own
geometry face (imprinted where needed), so both programs pick the same surface.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _start():
    import gmsh
    if not gmsh.isInitialized():
        gmsh.initialize(["-noenv"], readConfigFiles=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.clear()
    return gmsh, gmsh.model.occ


def _write(gmsh, path: Path) -> Path:
    gmsh.model.occ.synchronize()
    path.parent.mkdir(parents=True, exist_ok=True)
    gmsh.write(str(path))
    return path


# ------------------------------------------------------------------------------------------------ brackets
BRACKET_L = dict(wall_t=10.0, width=80.0, height=100.0, arm_len=130.0, arm_t=10.0, fillet=10.0, hole_d=13.0,
                 holes=((20.0, 35.0), (60.0, 35.0)))


def bracket_l(path: Path, p: dict = BRACKET_L) -> Path:
    """L-bracket: a wall flange (x 0..t, y 0..W, z 0..H) bolted by two holes along x, an arm on top (x 0..L,
    z H - t..H), the inner corner rounded by R `fillet`. Load on the arm end face x = L."""
    gmsh, occ = _start()
    t, W, H, L, ta, R = p["wall_t"], p["width"], p["height"], p["arm_len"], p["arm_t"], p["fillet"]
    wall = occ.addBox(0, 0, 0, t, W, H)
    arm = occ.addBox(0, 0, H - ta, L, W, ta)
    # the inner fillet: the square corner block minus the cylinder
    blk = occ.addBox(t, 0, H - ta - R, R, W, R)
    cyl = occ.addCylinder(t + R, 0, H - ta - R, 0, W, 0, R)
    fil, _ = occ.cut([(3, blk)], [(3, cyl)])
    body, _ = occ.fuse([(3, wall)], [(3, arm)] + fil)
    holes = [(3, occ.addCylinder(-1, y, z, t + 2, 0, 0, p["hole_d"] / 2)) for y, z in p["holes"]]
    body, _ = occ.cut(body, holes)
    occ.synchronize()
    _clean(gmsh, occ)
    return _write(gmsh, path)


BRACKET_RIB = dict(plate=(120.0, 80.0, 12.0), lug_t=12.0, lug_x=(30.0, 90.0), lug_top=72.0, lug_r=30.0, pin_d=24.0,
                   rib_t=8.0, rib_h=50.0, bolt_d=11.0, bolts=((15.0, 15.0), (105.0, 15.0), (15.0, 65.0), (105.0, 65.0)))


def bracket_rib(path: Path, p: dict = BRACKET_RIB) -> Path:
    """Base plate (x 0..A, y 0..B, z 0..T) with four bolt holes, a lug in the middle (y = B/2 +- t/2) with a round top and a
    pin hole along y, two triangular ribs (thickness rib_t, in the plane x = A/2) from the lug to the plate edges."""
    gmsh, occ = _start()
    A, B, T = p["plate"]
    tl, (x0, x1), zc, R = p["lug_t"], p["lug_x"], p["lug_top"], p["lug_r"]
    y0 = B / 2 - tl / 2
    plate = occ.addBox(0, 0, 0, A, B, T)
    lug = occ.addBox(x0, y0, T, x1 - x0, tl, zc - T)
    top = occ.addCylinder((x0 + x1) / 2, y0, zc, 0, tl, 0, R)
    parts = [(3, lug), (3, top)]
    tr, h = p["rib_t"], p["rib_h"]
    xr = A / 2 - tr / 2
    for ya, yb in ((0.0, y0), (B, y0 + tl)):             # rib: right triangle, h high at the lug, 0 at the plate edge
        pts = [occ.addPoint(xr, ya, T), occ.addPoint(xr, yb, T), occ.addPoint(xr, yb, T + h)]
        lines = [occ.addLine(pts[i], pts[(i + 1) % 3]) for i in range(3)]
        s = occ.addPlaneSurface([occ.addCurveLoop(lines)])
        ext = occ.extrude([(2, s)], tr, 0, 0)
        parts += [e for e in ext if e[0] == 3]
    body, _ = occ.fuse([(3, plate)], parts)
    cut = [(3, occ.addCylinder((x0 + x1) / 2, y0 - 1, zc, 0, tl + 2, 0, p["pin_d"] / 2))]
    cut += [(3, occ.addCylinder(x, y, -1, 0, 0, T + 2, p["bolt_d"] / 2)) for x, y in p["bolts"]]
    body, _ = occ.cut(body, cut)
    occ.synchronize()
    _clean(gmsh, occ)
    return _write(gmsh, path)


# ------------------------------------------------------------------------------------------------ shafts
SHAFT = dict(D=40.0, d=30.0, L1=120.0, L2=100.0, r=3.0)


def shaft_stepped(path: Path, p: dict = SHAFT) -> Path:
    """Stepped shaft along z: D over 0..L1, d over L1..L1 + L2, the shoulder fillet r (a revolved profile, so the
    fillet is one toroidal face)."""
    gmsh, occ = _start()
    D, d, L1, L2, r = p["D"], p["d"], p["L1"], p["L2"], p["r"]
    R, rr = D / 2, d / 2
    # profile in the xz plane (x = radius), revolved about z
    pts = [(0, 0), (R, 0), (R, L1), (rr + r, L1), None, (rr, L1 + r), (rr, L1 + L2), (0, L1 + L2)]
    tag = {}
    for i, q in enumerate(pts):
        if q is not None:
            tag[i] = occ.addPoint(q[0], 0, q[1])
    cen = occ.addPoint(rr + r, 0, L1 + r)
    lines = [occ.addLine(tag[0], tag[1]), occ.addLine(tag[1], tag[2]), occ.addLine(tag[2], tag[3]),
             occ.addCircleArc(tag[3], cen, tag[5]), occ.addLine(tag[5], tag[6]), occ.addLine(tag[6], tag[7]),
             occ.addLine(tag[7], tag[0])]
    s = occ.addPlaneSurface([occ.addCurveLoop(lines)])
    occ.revolve([(2, s)], 0, 0, 0, 0, 0, 1, 2 * math.pi)
    occ.remove([(2, s)], recursive=True)
    occ.synchronize()
    _clean(gmsh, occ)
    return _write(gmsh, path)


CRACKED_BAR = dict(D=40.0, L=200.0)


def bar(path: Path, p: dict = CRACKED_BAR) -> Path:
    """Plain round bar along z (D, L) split at mid-length (the crack plane z = L/2 is a geometry face, so the FEAB
    path across it and the Abaqus crack plane coincide)."""
    gmsh, occ = _start()
    D, L = p["D"], p["L"]
    a = occ.addCylinder(0, 0, 0, 0, 0, L / 2, D / 2)
    b = occ.addCylinder(0, 0, L / 2, 0, 0, L / 2, D / 2)
    occ.fragment([(3, a)], [(3, b)])
    occ.synchronize()
    return _write(gmsh, path)


# ------------------------------------------------------------------------------------------------ CPU heat sink
HEATSINK = dict(base=(80.0, 80.0, 8.0), fins=13, fin_t=1.6, fin_h=40.0, ihs=(40.0, 40.0, 3.0), die=(14.0, 12.0))


def heatsink(path: Path, p: dict = HEATSINK) -> Path:
    """CPU cooler: a copper heat spreader (IHS, z -t..0, centred) under an aluminium base (z 0..T) with `fins` straight
    fins along y. Two parts (Copper, Aluminium) with a shared interface face; the die footprint is imprinted on the
    bottom of the spreader (the heated face)."""
    gmsh, occ = _start()
    A, B, T = p["base"]
    a, b, t = p["ihs"]
    n, tf, hf = p["fins"], p["fin_t"], p["fin_h"]
    base = occ.addBox(-A / 2, -B / 2, 0, A, B, T)
    pitch = (A - tf) / (n - 1)
    fins = [(3, occ.addBox(-A / 2 + i * pitch, -B / 2, T, tf, B, hf)) for i in range(n)]
    alu, _ = occ.fuse([(3, base)], fins)
    ihs = occ.addBox(-a / 2, -b / 2, -t, a, b, t)
    dx, dy = p["die"]
    die = occ.addRectangle(-dx / 2, -dy / 2, -t, dx, dy)
    occ.fragment(alu + [(3, ihs)], [(2, die)])
    occ.synchronize()
    _clean(gmsh, occ)
    return _write(gmsh, path)


def _clean(gmsh, occ) -> None:
    """Merge coplanar splinters left by the booleans (one face per flat side)."""
    try:
        occ.removeAllDuplicates()
    except Exception:
        pass
    occ.synchronize()


MODELS = {"bracket_l": bracket_l, "bracket_rib": bracket_rib, "shaft_stepped": shaft_stepped, "bar": bar,
          "heatsink": heatsink}


def main(out: Path = HERE / "geometry") -> None:
    for name, fn in MODELS.items():
        f = fn(out / f"{name}.step")
        print(name, f)


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "geometry")
