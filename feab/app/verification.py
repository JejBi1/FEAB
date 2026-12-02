"""Verification gate: benchmark cases with a known reference (a closed form of elasticity, heat conduction or beam
theory, or a NAFEMS benchmark), solved by FEAB end to end (geometry, Gmsh mesh, discretization, solver, results), and
one table for the report: the reference, the FEAB value, the deviation and the tolerance (the command `verification`).

Every case builds its own model in a separate session (the open project is not touched). The geometry of a NAFEMS case is
made by Gmsh in a child process; its faces are picked from the face table of the geometry (`geometry_preview`: normal,
centroid, surface type), so no face number is hard-wired. The tolerances are those of the mesh of the case (tet10 or the
CalculiX tri6 of a 2D case (T1, FV32), a
moderate size: the gate runs in about a minute); the closed forms of homogeneous fields are exact to rounding.
"""
from __future__ import annotations

import csv
import math
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Callable

from feab.app.session import CommandError, Session, command

E, NU, RHO, ALPHA, K = 210000.0, 0.3, 7.85e-9, 1.2e-5, 50.0
CASES: dict[str, tuple[str, Callable]] = {}


def case(name: str, title: str):
    def deco(fn):
        CASES[name] = (title, fn)
        return fn
    return deco


def _row(quantity: str, reference: float, value: float, tol: float, unit: str, source: str) -> dict:
    dev = abs(value - reference) / abs(reference) if reference else abs(value)
    return {"quantity": quantity, "unit": unit, "reference": reference, "feab": value, "deviation": dev, "tolerance": tol,
            "passed": bool(dev <= tol), "source": source}


def _box(wd: Path, L, size: float, mat: dict | None = None) -> Session:
    s = Session(workdir=wd, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, *L]])
    s.run("set_mesh", size=size)
    s.run("add_material", name="Steel", **(mat or {"E": E, "nu": NU, "rho": RHO, "alpha": ALPHA, "k": K}))
    return s


def _plane(s: Session, name: str, axis: int, value: float, extra: dict | None = None) -> None:
    n, p = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
    n[axis], p[axis] = 1.0, value
    s.run("add_selection", name=name, plane={"point": p, "normal": n, "tol": 1e-6}, **(extra or {}))


def _probe(s: Session, analysis: str, point, field: str, case_: str = "") -> float:
    v = s.run("probe_point", analysis=analysis, point=list(point), field=field)["values"]
    return float((v[case_] if case_ else next(iter(v.values())))[field])


# ------------------------------------------------------------------------------------------------ closed forms
@case("cantilever_bending", "Cantilever 200 x 10 x 20, tip force: Timoshenko beam")
def _cantilever(wd: Path) -> list[dict]:
    L, b, h, F = 200.0, 10.0, 20.0, 100.0
    s = _box(wd, (b, h, L), 4.0)
    _plane(s, "Root", 2, 0.0)
    _plane(s, "Tip", 2, L)
    s.run("add_analysis", name="A")
    s.run("add_support", analysis="A", kind="fixed", selection="Root")
    s.run("add_load", analysis="A", case="F", kind="force", selection="Tip", F=[0, -F, 0])
    s.run("solve", analysis="A")
    EI, GA = E * b * h ** 3 / 12, 5 / 6 * E / (2 * (1 + NU)) * b * h
    ref = F * L ** 3 / (3 * EI) + F * L / GA
    v = -_probe(s, "A", (b / 2, h / 2, L), "Uy [mm]")
    return [_row("tip deflection", ref, v, 0.02, "mm", "beam theory with shear (Timoshenko)")]


@case("thermal_expansion", "Free bar, uniform temperature change: elongation and zero stress")
def _expansion(wd: Path) -> list[dict]:
    L, dT = 100.0, 80.0
    s = _box(wd, (10.0, 10.0, L), 5.0)
    _plane(s, "Z0", 2, 0.0)
    _plane(s, "X0", 0, 0.0)
    _plane(s, "Y0", 1, 0.0)
    s.run("add_analysis", name="A")
    for sel, comp in (("Z0", "uz"), ("X0", "ux"), ("Y0", "uy")):
        s.run("add_support", analysis="A", kind="displacement", selection=sel, **{comp: 0.0})
    s.run("add_load", analysis="A", case="T", kind="uniform_temperature", T=20.0 + dT)
    s.run("solve", analysis="A")
    v = _probe(s, "A", (10.0, 10.0, L), "Uz [mm]")
    vm = s.run("summary", analysis="A")["cases"]["T"]["max_von_mises_MPa"]
    return [_row("elongation", ALPHA * dT * L, v, 1e-9, "mm", "alpha dT L"),
            _row("largest von Mises (0)", 1.0, 1.0 + vm, 1e-6, "MPa", "a free expansion is stress free")]


@case("thermal_restrained", "Bar held between two walls, laterally free: thermal stress")
def _restrained(wd: Path) -> list[dict]:
    L, dT = 100.0, 50.0
    s = _box(wd, (10.0, 10.0, L), 5.0)
    _plane(s, "Z0", 2, 0.0)
    _plane(s, "ZL", 2, L)
    _plane(s, "X0", 0, 0.0)
    _plane(s, "Y0", 1, 0.0)
    s.run("add_analysis", name="A")
    for sel, comp in (("Z0", "uz"), ("ZL", "uz"), ("X0", "ux"), ("Y0", "uy")):
        s.run("add_support", analysis="A", kind="displacement", selection=sel, **{comp: 0.0})
    s.run("add_load", analysis="A", case="T", kind="uniform_temperature", T=20.0 + dT)
    s.run("solve", analysis="A")
    v = _probe(s, "A", (5.0, 5.0, L / 2), "Szz [MPa]")
    return [_row("axial stress", -E * ALPHA * dT, v, 1e-6, "MPa", "-E alpha dT")]


@case("cantilever_frequency", "Slender cantilever 400 x 10 x 10: first natural frequency")
def _frequency(wd: Path) -> list[dict]:
    L, a = 400.0, 10.0
    s = _box(wd, (a, a, L), 5.0)
    _plane(s, "Root", 2, 0.0)
    s.run("add_analysis", name="M", type="modal", modes=2)
    s.run("add_support", analysis="M", kind="fixed", selection="Root")
    s.run("solve", analysis="M")
    f = s.run("summary", analysis="M")
    f1 = float(f["frequencies_Hz"][0]) if "frequencies_Hz" in f else float(s.results("M").frequencies[0])
    I, A = a ** 4 / 12, a * a
    ref = 1.875104 ** 2 / (2 * math.pi) * math.sqrt(E * I / (RHO * A * L ** 4))
    return [_row("first frequency", ref, f1, 0.01, "Hz", "Euler-Bernoulli beam (L / h = 40)")]


@case("column_buckling", "Cantilever column 300 x 10 x 10 under an axial force: Euler load")
def _buckling(wd: Path) -> list[dict]:
    L, a = 300.0, 10.0
    s = _box(wd, (a, a, L), 5.0)
    _plane(s, "Root", 2, 0.0)
    _plane(s, "Top", 2, L)
    s.run("add_analysis", name="S")
    s.run("add_support", analysis="S", kind="fixed", selection="Root")
    s.run("add_load", analysis="S", case="P", kind="force", selection="Top", F=[0, 0, -1000.0])
    s.run("add_analysis", name="B", type="buckling", modes=1)
    s.run("link_analysis", analysis="B", role="base_state", source="S")
    s.run("solve", analysis="B")
    lam = float(s.results("B").load_factors[0]) if hasattr(s.results("B"), "load_factors") else \
        float(s.run("summary", analysis="B")["load_factors"][0])
    ref = math.pi ** 2 * E * a ** 4 / 12 / (4 * L ** 2) / 1000.0
    return [_row("critical load factor", ref, lam, 0.01, "-", "Euler, cantilever column (L / h = 30)")]


@case("heat_slab", "Slab between two temperatures: linear temperature and heat flow")
def _slab(wd: Path) -> list[dict]:
    L, T0, T1 = 50.0, 100.0, 20.0
    s = _box(wd, (20.0, 20.0, L), 5.0)
    _plane(s, "Hot", 2, 0.0)
    _plane(s, "Cold", 2, L)
    s.run("add_analysis", name="H", type="heat")
    s.run("add_support", analysis="H", kind="temperature", selection="Hot", value=T0)
    s.run("add_support", analysis="H", kind="temperature", selection="Cold", value=T1)
    s.run("solve", analysis="H")
    T = _probe(s, "H", (10.0, 10.0, L * 0.3), "T [degC]")
    heat = s.results("H").heat
    q = abs(next(iter(heat.values()))["Hot"])
    ref_q = K * 1e-3 * (T0 - T1) / L * 400.0                          # W: k [W/(mm K)] dT / L * area [mm^2]
    return [_row("temperature at 0.3 L", T0 + (T1 - T0) * 0.3, T, 1e-9, "degC", "linear conduction"),
            _row("heat flow", ref_q, q, 1e-6, "W", "Fourier k A dT / L")]


# ------------------------------------------------------------------------------------------------ NAFEMS
LE10_SCRIPT = """
import sys, gmsh
gmsh.initialize(["-noenv"], readConfigFiles=False)
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
a = occ.addDisk(0, 0, 0, 3250, 2750)
b = occ.addDisk(0, 0, 0, 2000, 1000)
q = occ.addRectangle(0, 0, 0, 4000, 4000)
ring, _ = occ.cut([(2, a)], [(2, b)])
quarter, _ = occ.intersect(ring, [(2, q)])
occ.translate(quarter, 0, 0, float(sys.argv[2]))
upper = occ.copy(quarter)
occ.translate(upper, 0, 0, float(sys.argv[3]) / 2)
occ.extrude(quarter, 0, 0, float(sys.argv[3]) / 2)        # two layers: the mid-plane lines are geometry curves
occ.extrude(upper, 0, 0, float(sys.argv[3]) / 2)
occ.remove(quarter + upper, recursive=False)
occ.synchronize()
gmsh.write(sys.argv[1])
gmsh.finalize()
"""


def _ellipse_quarter(wd: Path, z0: float, t: float) -> Path:
    path = wd / "geometry.step"
    wd.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, "-c", LE10_SCRIPT, str(path), repr(z0), repr(t)], check=True, capture_output=True)
    return path


def _faces(s: Session) -> dict[str, list[int]]:
    """The outer faces of the two-layer elliptic quarter: x0 (normal -x), y0 (normal -y), top, bottom, inner and outer
    curved (each a list: one face per layer)."""
    out: dict[str, list[int]] = {k: [] for k in ("x0", "y0", "top", "bottom", "inner", "outer")}
    for f in s.run("geometry_preview")["faces"]:
        if not f["outer"]:
            continue
        if f["type"] == "Plane":
            key = {(-1, 0, 0): "x0", (0, -1, 0): "y0", (0, 0, 1): "top", (0, 0, -1): "bottom"}.get(
                tuple(int(round(c)) for c in f["normal"]))
            if key:
                out[key].append(f["id"])
        else:
            x, y = f["centroid"][:2]
            out["outer" if (x / 3250.0) ** 2 + (y / 2750.0) ** 2 > 0.7 else "inner"].append(f["id"])
    return out


def _curves(s: Session, on) -> list[int]:
    """The geometry curves of the mesh whose nodes all satisfy `on(x, y, z)` (the mid-plane lines)."""
    import numpy as np
    m = s._mesh_for()
    X = m.nodes[m.edges]                                       # (e, 3, 3)
    ok = on(X[..., 0], X[..., 1], X[..., 2]).all(axis=1)
    ids = np.unique(m.edge_id[ok])
    return [int(i) for i in ids if ok[m.edge_id == i].all()]


@case("nafems_le10", "NAFEMS LE10: thick plate under pressure, sigma_yy at D")
def _le10(wd: Path) -> list[dict]:
    s = Session(workdir=wd, in_process=True)
    s.run("set_geometry", kind="step", path=str(_ellipse_quarter(wd, -300.0, 600.0)))
    s.run("set_mesh", size=120.0)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=RHO)
    f = _faces(s)
    for k in ("x0", "y0", "top", "outer"):
        s.run("add_selection", name=k, faces=f[k])
    s.run("mesh")
    mid = _curves(s, lambda x, y, z: (abs(z) < 1e-6) & (abs((x / 3250.0) ** 2 + (y / 2750.0) ** 2 - 1) < 1e-3))
    s.run("add_selection", name="outer_mid", edges=mid)
    s.run("add_analysis", name="A")
    s.run("add_support", analysis="A", kind="displacement", selection="y0", uy=0.0)
    s.run("add_support", analysis="A", kind="displacement", selection="x0", ux=0.0)
    s.run("add_support", analysis="A", kind="displacement", selection="outer", ux=0.0, uy=0.0)
    s.run("add_support", analysis="A", kind="displacement", selection="outer_mid", uz=0.0)
    s.run("add_load", analysis="A", case="p", kind="pressure", selection="top", value=1.0)
    s.run("solve", analysis="A")
    v = _probe(s, "A", (2000.0, 0.0, 300.0), "Syy [MPa]")
    return [_row("sigma_yy at D (2000, 0, 300)", -5.38, v, 0.03, "MPa", "NAFEMS LE10 (Davies et al. 1990)")]


@case("nafems_le1", "NAFEMS LE1: elliptic membrane under outward pressure, sigma_yy at D")
def _le1(wd: Path) -> list[dict]:
    s = Session(workdir=wd, in_process=True)
    s.run("set_geometry", kind="step", path=str(_ellipse_quarter(wd, -50.0, 100.0)))
    s.run("set_mesh", size=80.0)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, rho=RHO)
    f = _faces(s)
    for k in ("x0", "y0", "outer"):
        s.run("add_selection", name=k, faces=f[k])
    s.run("mesh")
    mid = _curves(s, lambda x, y, z: (abs(z) < 1e-6) & (abs(x) < 1e-6))
    s.run("add_selection", name="x0_mid", edges=mid)
    s.run("add_analysis", name="A")
    s.run("add_support", analysis="A", kind="displacement", selection="y0", uy=0.0)
    s.run("add_support", analysis="A", kind="displacement", selection="x0", ux=0.0)
    s.run("add_support", analysis="A", kind="displacement", selection="x0_mid", uz=0.0)
    s.run("add_load", analysis="A", case="p", kind="pressure", selection="outer", value=-10.0)
    s.run("solve", analysis="A")
    v = _probe(s, "A", (2000.0, 0.0, 0.0), "Syy [MPa]")
    return [_row("sigma_yy at D (2000, 0)", 92.7, v, 0.03, "MPa", "NAFEMS LE1 (Davies et al. 1990)")]


PLANAR_SCRIPT = """
import sys, gmsh
gmsh.initialize(["-noenv"], readConfigFiles=False)
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
exec(sys.argv[2])
occ.synchronize()
gmsh.write(sys.argv[1])
gmsh.finalize()
"""


def _planar(wd: Path, code: str) -> Session:
    """A session of planar faces in the x-y plane written as STEP by Gmsh (`code` uses `occ`)."""
    wd.mkdir(parents=True, exist_ok=True)
    path = wd / "geometry.step"
    subprocess.run([sys.executable, "-c", PLANAR_SCRIPT, str(path), code], check=True, capture_output=True)
    s = Session(workdir=wd, in_process=True)
    s.run("set_geometry", kind="step", path=str(path))
    return s


def _stress_outside_2d(s: Session, analysis: str, point, E_: float, nu: float) -> float:
    """sigma_yy at a mesh node on an interface with the tangent y (x = const there), on its side without thermal strain,
    from the two quantities that are continuous across the interface and so are well given by averaging over all the
    elements at the node: the tangential strain eps_yy (= d uy / dy of the elements, mean) and the normal stress sigma_xx
    (the nodal stress). Plane stress: sigma_yy = E eps_yy + nu sigma_xx. The stresses of one element at its corner on a
    step of the thermal strain scatter by about +- 10 to 20 %, these two do not."""
    import numpy as np
    m = s._mesh_for()
    r = s.results(analysis)
    U = r.U[:, :2, 0]
    node = int(np.argmin(np.linalg.norm(m.nodes[:, :2] - np.asarray(point)[:2], axis=1)))
    # d N / d (xi, eta) of tri6 (corners 0 1 2, mid-sides 01 12 20) at its corners 0, 1, 2
    dNc = [np.array([[-3, -1, 0, 4, 0, 0], [-3, 0, -1, 0, 0, 4]]), np.array([[1, 3, 0, -4, 0, 0], [1, 0, -1, -4, 4, 0]]),
           np.array([[1, -1, 0, 0, 4, -4], [1, 0, 3, 0, 0, -4]])]
    eyy = []
    for e in np.nonzero((m.tris[:, :3] == node).any(axis=1))[0]:
        dN = dNc[int(np.nonzero(m.tris[e, :3] == node)[0][0])].astype(float)
        G = np.linalg.solve(dN @ m.nodes[m.tris[e], :2], dN)   # (2, 6): d/dx, d/dy
        eyy.append(G[1] @ U[m.tris[e], 1])
    return float(E_ * np.mean(eyy) + nu * r.S[node, 0, 0])


@case("nafems_t1", "NAFEMS T1: membrane with a hot spot, sigma_yy at D outside the spot")
def _t1(wd: Path) -> list[dict]:
    a, b = 1.0, 10.0                                           # quarter of a 20 x 20 mm plate, hot spot of radius 1 mm
    s = _planar(wd, f"q = occ.addRectangle(0, 0, 0, {b}, {b}); d, _ = occ.intersect([(2, occ.addDisk(0, 0, 0, {a}, {a}))], "
                    f"[(2, occ.addRectangle(0, 0, 0, {2 * a}, {2 * a}))]); occ.fragment([(2, q)], d)")
    s.run("set_mesh", size=1.0, spheres=[{"center": [a, 0, 0], "radius": 0.5, "size": 0.04, "transition": 0.4},
                                          {"center": [0, 0, 0], "radius": 1.5, "size": 0.12}])
    faces = sorted(s.run("geometry_preview")["faces"], key=lambda f: f["area"])
    spot = faces[0]["parts"][0]
    s.run("add_material", name="T1", E=100000.0, nu=0.3, alpha=1e-5)         # thermal strain 1e-3 at dT = 100
    _plane(s, "X0", 0, 0.0)
    _plane(s, "Y0", 1, 0.0)
    # CalculiX expands CPS6 into a slab of the thickness free through it: thin against the spot, or it is not plane
    # stress (thickness 1 mm = the spot radius: the radial displacement of the spot edge 7 % off, measured)
    s.run("add_analysis", name="A", type="twod_static", kind="plane_stress", thickness=0.01)
    s.run("add_support", analysis="A", kind="twod_support", selection="X0", type="symmetry")
    s.run("add_support", analysis="A", kind="twod_support", selection="Y0", type="symmetry")
    s.run("add_load", analysis="A", case="T", kind="twod_temperature", dT=100.0, parts=[spot])
    s.run("solve", analysis="A")
    v = _stress_outside_2d(s, "A", (a, 0.0), 100000.0, 0.3)
    return [_row("sigma_yy at D (1, 0), outside", 50.0, v, 0.03, "MPa", "NAFEMS T1 (TNSB Rev. 3, 1990)")]


FV32 = (44.623, 130.03, 162.70, 246.05, 379.90, 391.44)


@case("nafems_fv32", "NAFEMS FV32: cantilevered tapered membrane, six natural frequencies")
def _fv32(wd: Path) -> list[dict]:
    # length 10 m, 5 m wide at the clamped end, 1 m at the free end (symmetric taper), thickness 0.05 m
    s = _planar(wd, "pts = [occ.addPoint(x, y, 0) for x, y in ((0, 0), (10000, 2000), (10000, 3000), (0, 5000))]; "
                "occ.addPlaneSurface([occ.addCurveLoop([occ.addLine(pts[i], pts[(i + 1) % 4]) for i in range(4)])])")
    s.run("set_mesh", size=250.0)
    s.run("add_material", name="Steel", E=200000.0, nu=0.3, rho=8.0e-9)
    _plane(s, "Root", 0, 0.0)
    s.run("add_analysis", name="M", type="twod_modal", kind="plane_stress", thickness=50.0, modes=6)
    s.run("add_support", analysis="M", kind="twod_support", selection="Root", type="fixed")
    s.run("solve", analysis="M")
    f = [float(x) for x in s.results("M").frequencies]
    return [_row(f"frequency {i + 1}", ref, f[i], 0.01, "Hz", "NAFEMS FV32 (TNSB Rev. 3, 1990)") for i, ref in enumerate(FV32)]


@command
def verification(self: Session, cases: list[str] | None = None, csv_path: str = "") -> dict:
    """Run the verification benchmarks (all, or the named `cases`) end to end and tabulate them: per quantity the reference
    (a closed form or a NAFEMS benchmark), the FEAB value, the relative deviation, the tolerance and passed. Each case is a
    separate model in a temporary folder; the open project is not touched. `csv_path` writes the table as CSV."""
    names = list(cases or CASES)
    unknown = [n for n in names if n not in CASES]
    if unknown:
        raise CommandError(f"verification: unknown case(s) {unknown} (cases: {', '.join(CASES)})")
    rows = []
    base = Path(tempfile.mkdtemp(prefix="verify_", dir=self.workdir))
    for n in names:
        title, fn = CASES[n]
        try:
            for r in fn(base / n):
                rows.append({"case": n, "title": title, **r})
        except Exception as e:                                 # noqa: BLE001 - a failed case is a row, the gate goes on
            rows.append({"case": n, "title": title, "quantity": "", "passed": False, "error": f"{type(e).__name__}: {e}"})
    out = {"cases": len(names), "rows": rows, "passed": sum(bool(r["passed"]) for r in rows), "total": len(rows),
           "all_passed": all(r["passed"] for r in rows)}
    if csv_path:
        p = Path(csv_path)
        p = p if p.is_absolute() else self.base / p
        p.parent.mkdir(parents=True, exist_ok=True)
        cols = ["case", "quantity", "unit", "reference", "feab", "deviation", "tolerance", "passed", "source", "error"]
        with p.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, cols, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        out["csv"] = str(p)
    return out
