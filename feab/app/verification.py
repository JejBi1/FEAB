"""Verification gate: benchmark cases with a known reference (a closed form of elasticity, heat conduction or beam
theory, or a NAFEMS benchmark), solved by FEAB end to end (geometry, Gmsh mesh, discretization, solver, results), and
one table for the report: the reference, the FEAB value, the deviation and the tolerance (the command `verification`).

Every case builds its own model in a separate session (the open project is not touched). The geometry of a NAFEMS case is
made by Gmsh in a child process; its faces are picked from the face table of the geometry (`geometry_preview`: normal,
centroid, surface type), so no face number is hard-wired. The tolerances are those of the mesh of the case (tet10, the
tri6 of a 2D case (T1, FV32, FV41, NL2), the shell tri6 of Scordelis-Lo, a moderate size: the gate runs in about a
minute); the closed forms of homogeneous fields are exact to rounding.

The NAFEMS benchmark and classical problem models are functions with the mesh size (and the element or solver) as parameters
(`le10_model`, `le11_model`, `le1_2d_model`, `t1_model`, `t3_model`, `t4_model`, `fv32_model`, `fv41_model`,
`fv52_model`, `nl2_elastic_model`, `nl2_model`, `roof_model`, `plate_buckling_model`): the gate runs one mesh each, the
mesh refinement against the published targets is `tests/test_benchmarks_nafems.py`, the tables `docs/verification/en.md`.
"""
from __future__ import annotations

import csv
import math
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Callable

from feab.app.results_api import csv_cell
from feab.app.session import CommandError, Session, command
from feab.mesh import child_env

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
gmsh.initialize(["-noenv", "-skip_petscrc"], readConfigFiles=False)  # feab.mesh.GMSH_ARGV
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


def _gmsh_child(script: str, path: Path, *args: str) -> None:
    """Run a Gmsh `script` that writes `path` in a child process, in the folder of `path` (a folder of the program: Gmsh
    starts PETSc, which reads the option files `petscrc` and `.petscrc` of the current folder; the scripts also tell
    PETSc to skip them, `feab.mesh.GMSH_ARGV`)."""
    path = path.resolve()
    subprocess.run([sys.executable, "-P", "-c", script, str(path), *args], check=True, capture_output=True, env=child_env(),
                   cwd=path.parent)


def _ellipse_quarter(wd: Path, z0: float, t: float) -> Path:
    path = wd / "geometry.step"
    wd.mkdir(parents=True, exist_ok=True)
    _gmsh_child(LE10_SCRIPT, path, repr(z0), repr(t))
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


def _node(s: Session, point) -> int:
    """The mesh node nearest to a point (the benchmark points are geometry vertices, so mesh nodes)."""
    import numpy as np
    m = s._mesh_for()
    return int(np.argmin(np.linalg.norm(m.nodes - np.asarray(point, float), axis=1)))


def _ccx_static(s: Session, analysis: str, wd: Path):
    """The CalculiX solution (C3D10) of the SAME discrete model as the own static solution (`calculix.solve_static`)."""
    from feab.backends.calculix.check import solve_static
    return solve_static(s._discrete(s.project.analysis(analysis)), wd / f"ccx_{analysis}")


def _ccx_modal(s: Session, analysis: str, wd: Path, modes: int) -> list[float]:
    from feab.backends.calculix.check import solve_modal
    return [float(f) for f in solve_modal(s._discrete(s.project.analysis(analysis)), wd / f"ccx_{analysis}", modes).frequencies]


def _save(s: Session, save) -> None:
    if save:
        s.run("save", path=str(save))


def le10_model(wd: Path, size: float = 120.0, element: str = "tet10", ccx: bool = False, save=None) -> dict:
    """NAFEMS LE10: sigma_yy at D (2000, 0, 300) [MPa], own solution ('own'; a hex20 mesh: CalculiX C3D20R) and, with
    `ccx`, CalculiX C3D10 on the same discrete model ('ccx')."""
    s = Session(workdir=wd, in_process=True)
    s.run("set_geometry", kind="step", path=str(_ellipse_quarter(wd, -300.0, 600.0)))
    s.run("set_mesh", size=size, element=element)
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
    _save(s, save)
    s.run("solve", analysis="A")
    n = _node(s, (2000.0, 0.0, 300.0))
    out = {"nodes": len(s._mesh_for().nodes), "own": float(s.results("A").S[n, 1, 0])}
    if ccx and element == "tet10":
        out["ccx"] = float(_ccx_static(s, "A", wd).S[n, 1, 0])
    return out


@case("nafems_le10", "NAFEMS LE10: thick plate under pressure, sigma_yy at D")
def _le10(wd: Path) -> list[dict]:
    v = le10_model(wd)["own"]
    return [_row("sigma_yy at D (2000, 0, 300)", -5.38, v, 0.03, "MPa", "NAFEMS LE10 (Davies et al. 1990)")]


# LE11: the quarter of the axisymmetric body (x-z profile turned 90 degrees about z), split into three four-sided
# regions (sphere, taper, cylinder) so that a hex20 mesh can be structured; the corners as in NAFEMS (inner sphere R 1 m
# to 45 degrees, inner cylinder r = 1 / sqrt 2, outer sphere R 1.4 m to z = 0.7, taper to r = 1 at z = 1.39, top 1.79 m)
LE11_GEOMETRY = """
def P(x, z): return occ.addPoint(x, 0, z)
import math
o = occ.addPoint(0, 0, 0)
ri = 1000 / math.sqrt(2)
a, b, c, d = P(1000, 0), P(1400, 0), P(1400 * math.cos(math.pi / 6), 700), P(ri, ri)
e, f, g, h = P(1000, 1390), P(ri, 1390), P(1000, 1790), P(ri, 1790)
L = occ.addLine
r1 = occ.addPlaneSurface([occ.addCurveLoop([L(a, b), occ.addCircleArc(b, o, c), L(c, d), occ.addCircleArc(d, o, a)])])
r2 = occ.addPlaneSurface([occ.addCurveLoop([L(d, c), L(c, e), L(e, f), L(f, d)])])
r3 = occ.addPlaneSurface([occ.addCurveLoop([L(f, e), L(e, g), L(g, h), L(h, f)])])
vols = occ.revolve([(2, r1), (2, r2), (2, r3)], 0, 0, 0, 0, 0, 1, math.pi / 2)
occ.remove([(2, r1), (2, r2), (2, r3)])
occ.fragment([v for v in vols if v[0] == 3], [])
"""


def le11_model(wd: Path, size: float = 100.0, element: str = "tet10", ccx: bool = False, save=None) -> dict:
    """NAFEMS LE11: sigma_zz at A (1000, 0, 0) [MPa] under T = sqrt(x^2 + y^2) + z (x, y, z in m, T in degC): a
    `temperature_expression` "(r + z) / 1000" (the coordinates in mm). T = r + z is not a steady conduction field (its
    Laplacian is 1 / r), so a `temperature_field` of a heat analysis could not give it."""
    wd.mkdir(parents=True, exist_ok=True)
    path = wd / "geometry.step"
    _gmsh_child(PLANAR_SCRIPT, path, LE11_GEOMETRY)
    s = Session(workdir=wd, in_process=True)
    s.run("set_geometry", kind="step", path=str(path))
    s.run("set_mesh", size=size, element=element)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3, alpha=2.3e-4)
    for nm, ax, v in (("X0", 0, 0.0), ("Y0", 1, 0.0), ("Z0", 2, 0.0), ("ZH", 2, 1790.0)):
        _plane(s, nm, ax, v)
    s.run("add_analysis", name="A")
    for sel, c in (("X0", "ux"), ("Y0", "uy"), ("Z0", "uz"), ("ZH", "uz")):
        s.run("add_support", analysis="A", kind="displacement", selection=sel, **{c: 0.0})
    s.run("add_load", analysis="A", case="T", kind="temperature_expression", expression="(r + z) / 1000", T_ref=0.0)
    _save(s, save)
    s.run("solve", analysis="A")
    n = _node(s, (1000.0, 0.0, 0.0))
    out = {"nodes": len(s._mesh_for().nodes), "own": float(s.results("A").S[n, 2, 0])}
    if ccx and element == "tet10":
        out["ccx"] = float(_ccx_static(s, "A", wd).S[n, 2, 0])
    return out


@case("nafems_le11", "NAFEMS LE11: solid cylinder / taper / sphere, linear temperature, sigma_zz at A")
def _le11(wd: Path) -> list[dict]:
    v = le11_model(wd)["own"]
    return [_row("sigma_zz at A (1000, 0, 0)", -105.0, v, 0.03, "MPa", "NAFEMS LE11 (TNSB Rev. 3, 1990)")]


def plate_buckling_model(wd: Path, size: float = 0.05, save=None) -> dict:
    """Simply supported square plate 2 x 2 x 0.01 (quarter), E 1e8, nu 0.3, uniform edge load N = 1 per length in x
    (Timoshenko and Gere, k = 4): the critical load factor, own tet10 `buckling` (uz = 0 on the edge faces)."""
    t = 0.01
    s = Session(workdir=wd, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 1.0, 1.0, t]])
    s.run("set_mesh", size=size)
    s.run("add_material", name="Plate", E=1e8, nu=0.3, rho=1e-9)
    for nm, ax, v in (("X0", 0, 0.0), ("Y0", 1, 0.0), ("X1", 0, 1.0), ("Y1", 1, 1.0)):
        _plane(s, nm, ax, v)
    s.run("add_analysis", name="S")
    s.run("add_support", analysis="S", kind="displacement", selection="X0", ux=0.0)
    s.run("add_support", analysis="S", kind="displacement", selection="Y0", uy=0.0)
    s.run("add_support", analysis="S", kind="displacement", selection="X1", uz=0.0)
    s.run("add_support", analysis="S", kind="displacement", selection="Y1", uz=0.0)
    s.run("add_load", analysis="S", case="N", kind="pressure", selection="X1", value=1.0 / t)
    s.run("add_analysis", name="B", type="buckling", modes=1)
    s.run("link_analysis", analysis="B", role="base_state", source="S")
    _save(s, save)
    s.run("solve", analysis="B")
    return {"nodes": len(s._mesh_for().nodes), "own": float(s.results("B").load_factors[0])}


@case("plate_buckling", "Simply supported square plate under an edge load: critical load (Timoshenko k = 4)")
def _plate_buckling(wd: Path) -> list[dict]:
    D = 1e8 * 0.01 ** 3 / (12 * (1 - 0.3 ** 2))
    return [_row("critical edge load", 4 * math.pi ** 2 * D / 2.0 ** 2, plate_buckling_model(wd)["own"], 0.02, "-",
                 "Kirchhoff plate k = 4 (Timoshenko & Gere 1961)")]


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
gmsh.initialize(["-noenv", "-skip_petscrc"], readConfigFiles=False)  # feab.mesh.GMSH_ARGV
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
    _gmsh_child(PLANAR_SCRIPT, path, code)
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


def t1_model(wd: Path, size: float = 0.04, solver: str = "feab") -> dict:
    """NAFEMS T1: sigma_yy at D (1, 0) outside the hot spot: the own solver's stress of the plate part at D (averaged over
    the plate's elements only: `probe_point` with `part`), with CalculiX (which averages over all the elements at D)
    `_stress_outside_2d`; also both sides by `probe_point(part=...)` and the plain nodal sigma_yy at D (the average of the
    hot and the cold side: no meaning on a step of the thermal strain). `size` = the element size at D."""
    a, b = 1.0, 10.0                                           # quarter of a 20 x 20 mm plate, hot spot of radius 1 mm
    s = _planar(wd, f"q = occ.addRectangle(0, 0, 0, {b}, {b}); d, _ = occ.intersect([(2, occ.addDisk(0, 0, 0, {a}, {a}))], "
                    f"[(2, occ.addRectangle(0, 0, 0, {2 * a}, {2 * a}))]); occ.fragment([(2, q)], d)")
    s.run("set_mesh", size=1.0, spheres=[{"center": [a, 0, 0], "radius": 0.5, "size": size, "transition": 0.4},
                                          {"center": [0, 0, 0], "radius": 1.5, "size": 3 * size}])
    faces = sorted(s.run("geometry_preview")["faces"], key=lambda f: f["area"])
    spot = faces[0]["parts"][0]
    s.run("add_material", name="T1", E=100000.0, nu=0.3, alpha=1e-5)         # thermal strain 1e-3 at dT = 100
    _plane(s, "X0", 0, 0.0)
    _plane(s, "Y0", 1, 0.0)
    # CalculiX expands CPS6 into a slab of the thickness free through it: thin against the spot, or it is not plane
    # stress (thickness 1 mm = the spot radius: the radial displacement of the spot edge 7 % off, measured)
    s.run("add_analysis", name="A", type="twod_static", kind="plane_stress", thickness=0.01, solver=solver)
    s.run("add_support", analysis="A", kind="twod_support", selection="X0", type="symmetry")
    s.run("add_support", analysis="A", kind="twod_support", selection="Y0", type="symmetry")
    s.run("add_load", analysis="A", case="T", kind="twod_temperature", dT=100.0, parts=[spot])
    s.run("solve", analysis="A")
    plate = faces[-1]["parts"][0]
    side = {nm: s.run("probe_point", analysis="A", point=[a, 0.0, 0.0], part=nm, field="Syy [MPa]")["values"]["T"]["Syy [MPa]"]
            for nm in (plate, spot)}
    cont = _stress_outside_2d(s, "A", (a, 0.0), 100000.0, 0.3)
    # the own solver averages the stresses per part (the plate's side of D); CalculiX over all the elements at a node, so
    # its value at D is the continuity formula
    own = side[plate] if s.results("A").side_node is not None else cont
    return {"nodes": len(s._mesh_for().nodes), "own": own, "plate_side": side[plate], "spot_side": side[spot],
            "continuity": cont, "nodal": float(s.results("A").S[_node(s, (a, 0.0, 0.0)), 1, 0])}


@case("nafems_t1", "NAFEMS T1: membrane with a hot spot, sigma_yy at D outside the spot")
def _t1(wd: Path) -> list[dict]:
    v = t1_model(wd)["own"]
    return [_row("sigma_yy at D (1, 0), outside", 50.0, v, 0.03, "MPa", "NAFEMS T1 (TNSB Rev. 3, 1990)")]


FV32 = (44.623, 130.03, 162.70, 246.05, 379.90, 391.44)


def fv32_model(wd: Path, size: float = 250.0, solver: str = "feab", save=None) -> dict:
    """NAFEMS FV32: the six lowest natural frequencies [Hz] of the cantilevered tapered membrane (plane stress tri6)."""
    # length 10 m, 5 m wide at the clamped end, 1 m at the free end (symmetric taper), thickness 0.05 m
    s = _planar(wd, "pts = [occ.addPoint(x, y, 0) for x, y in ((0, 0), (10000, 2000), (10000, 3000), (0, 5000))]; "
                "occ.addPlaneSurface([occ.addCurveLoop([occ.addLine(pts[i], pts[(i + 1) % 4]) for i in range(4)])])")
    s.run("set_mesh", size=size)
    s.run("add_material", name="Steel", E=200000.0, nu=0.3, rho=8.0e-9)
    _plane(s, "Root", 0, 0.0)
    s.run("add_analysis", name="M", type="twod_modal", kind="plane_stress", thickness=50.0, modes=6, solver=solver)
    s.run("add_support", analysis="M", kind="twod_support", selection="Root", type="fixed")
    _save(s, save)
    s.run("solve", analysis="M")
    return {"nodes": len(s._mesh_for().nodes), "own": [float(x) for x in s.results("M").frequencies]}


@case("nafems_fv32", "NAFEMS FV32: cantilevered tapered membrane, six natural frequencies")
def _fv32(wd: Path) -> list[dict]:
    f = fv32_model(wd)["own"]
    return [_row(f"frequency {i + 1}", ref, f[i], 0.01, "Hz", "NAFEMS FV32 (TNSB Rev. 3, 1990)") for i, ref in enumerate(FV32)]


def _probe2d(s: Session, analysis: str, point, field: str, case_: int = 0) -> float:
    """A nodal field of a 2D result at a point (`probe_point`: the tri6 shape functions of the element that holds it)."""
    v = s.run("probe_point", analysis=analysis, point=[float(point[0]), float(point[1]), 0.0], case=str(case_),
              field=field)["values"]
    return float(next(iter(next(iter(v.values())).values())))


LE1_2D = ("a = occ.addDisk(0, 0, 0, 3250, 2750); b = occ.addDisk(0, 0, 0, 2000, 1000); "
          "r, _ = occ.cut([(2, a)], [(2, b)]); occ.intersect(r, [(2, occ.addRectangle(0, 0, 0, 4000, 4000))])")


def le1_2d_model(wd: Path, size: float = 100.0, solver: str = "feab", save=None) -> dict:
    """NAFEMS LE1 as a plane stress section (tri6): sigma_yy at D (2000, 0) [MPa], the outward 10 MPa on the outer
    ellipse: a selection of that geometry curve alone (an edge load of a 2D section takes the segments of its curves)."""
    s = _planar(wd, LE1_2D)
    s.run("set_mesh", size=size)
    s.run("add_material", name="Steel", E=210000.0, nu=0.3)
    _plane(s, "X0", 0, 0.0)
    _plane(s, "Y0", 1, 0.0)
    s.run("mesh")
    outer = _curves(s, lambda x, y, z: abs((x / 3250.0) ** 2 + (y / 2750.0) ** 2 - 1.0) < 1e-3)
    s.run("add_selection", name="Outer", edges=outer)
    s.run("add_analysis", name="A", type="twod_static", kind="plane_stress", thickness=1.0, solver=solver)
    s.run("add_support", analysis="A", kind="twod_support", selection="X0", type="symmetry")
    s.run("add_support", analysis="A", kind="twod_support", selection="Y0", type="symmetry")
    s.run("add_load", analysis="A", case="p", kind="twod_pressure", selection="Outer", value=-10.0)
    _save(s, save)
    s.run("solve", analysis="A")
    return {"nodes": len(s._mesh_for().nodes), "own": _probe2d(s, "A", (2000.0, 0.0), "Syy [MPa]")}


FV41 = (243.53, 377.41, 394.11, 397.72, 405.28)


def fv41_model(wd: Path, size: float = 200.0, solver: str = "feab", save=None) -> dict:
    """NAFEMS FV41: free thick cylinder (r 1.8 ... 2.2 m, length 10 m), axisymmetric modes 2 ... 6 [Hz] (mode 1 = the
    rigid axial motion)."""
    s = _planar(wd, "occ.addRectangle(1800, 0, 0, 400, 10000)")
    s.run("set_mesh", size=size)
    s.run("add_material", name="Steel", E=200000.0, nu=0.3, rho=8.0e-9)
    s.run("add_analysis", name="M", type="twod_modal", kind="axisymmetric", modes=6, solver=solver)
    _save(s, save)
    s.run("solve", analysis="M")
    return {"nodes": len(s._mesh_for().nodes), "own": [float(x) for x in s.results("M").frequencies]}


@case("nafems_fv41", "NAFEMS FV41: free thick cylinder, axisymmetric natural frequencies")
def _fv41(wd: Path) -> list[dict]:
    f = fv41_model(wd)["own"]
    return [_row(f"frequency {i + 2}", ref, f[i + 1], 0.005, "Hz", "NAFEMS FV41 (TNSB Rev. 3, 1990)") for i, ref in enumerate(FV41)]


NL2_R = (104.2, 115.8, 124.2, 135.8, 146.3, 163.7, 176.3, 193.7)
NL2_P = (80.0, 100.0, 120.0, 140.0, 160.0)
# NAFEMS NL2 (NNB Rev. 1, 1989): (sigma_r, sigma_theta) per radius and pressure
NL2 = {80.0: ((-71.55, 124.9), (-52.89, 106.2), (-42.46, 98.50), (-31.19, 84.52), (-23.16, 76.49), (-13.14, 66.48),
              (-7.643, 60.98), (-1.769, 55.10)),
       100.0: ((-89.74, 149.9), (-66.65, 133.7), (-53.47, 120.6), (-39.27, 106.4), (-29.16, 96.32), (-16.55, 83.71),
               (-9.624, 76.78), (-2.227, 69.38)),
       120.0: ((-110.1, 130.0), (-84.87, 154.7), (-68.32, 154.1), (-50.17, 136.0), (-37.26, 123.1), (-21.15, 107.0),
               (-12.30, 98.10), (-2.846, 88.65)),
       140.0: ((-130.1, 110.0), (-104.9, 135.2), (-87.92, 151.9), (-66.66, 172.3), (-49.51, 163.5), (-28.10, 142.1),
               (-16.34, 130.4), (-3.781, 117.8)),
       160.0: ((-150.1, 89.92), (-124.9, 115.2), (-107.9, 132.1), (-86.61, 153.3), (-68.61, 170.9), (-41.94, 195.9),
               (-24.55, 195.9), (-5.682, 177.0))}


def nl2_elastic_model(wd: Path, size: float = 5.0, solver: str = "feab", p: float = 80.0, save=None) -> dict:
    """NAFEMS NL2 at the elastic first load (p = 80 MPa): thick cylinder a 100, b 200 mm, axial displacement held
    (axisymmetric section 100 x 20 mm, both ends symmetry planes): {r: (sigma_r, sigma_theta)} at NL2_R [MPa]."""
    s = _planar(wd, "occ.addRectangle(100, 0, 0, 100, 20)")
    s.run("set_mesh", size=size)
    s.run("add_material", name="Steel", E=207000.0, nu=0.3)
    _plane(s, "Inner", 0, 100.0)
    _plane(s, "Bottom", 1, 0.0)
    _plane(s, "Top", 1, 20.0)
    s.run("add_analysis", name="A", type="twod_static", kind="axisymmetric", solver=solver)
    for sel in ("Bottom", "Top"):
        s.run("add_support", analysis="A", kind="twod_support", selection=sel, type="symmetry")
    s.run("add_load", analysis="A", case="p", kind="twod_pressure", selection="Inner", value=p)
    _save(s, save)
    s.run("solve", analysis="A")
    return {"nodes": len(s._mesh_for().nodes),
            "own": {r: (_probe2d(s, "A", (r, 10.0), "sigma_r [MPa]"), _probe2d(s, "A", (r, 10.0), "sigma_theta [MPa]"))
                    for r in NL2_R}}


@case("nafems_nl2_elastic", "NAFEMS NL2 at p = 80 MPa (elastic): axisymmetric thick cylinder, radial and hoop stress")
def _nl2_elastic(wd: Path) -> list[dict]:
    v = nl2_elastic_model(wd)["own"]
    rows = []
    for r in (104.2, 146.3, 193.7):
        ref = NL2[80.0][NL2_R.index(r)]
        rows += [_row(f"sigma_r at r = {r}", ref[0], v[r][0], 0.01, "MPa", "NAFEMS NL2 / Lame"),
                 _row(f"sigma_theta at r = {r}", ref[1], v[r][1], 0.01, "MPa", "NAFEMS NL2 / Lame")]
    return rows


def nl2_model(wd: Path, size: float = 10.0, t: float = 10.0, save=None) -> dict:
    """NAFEMS NL2 elastic-perfectly plastic (von Mises, Re 207.9 MPa): quarter of a ring slice of thickness t, uz = 0 on
    both faces (plane strain), CalculiX `nonlinear_static` with one step per pressure of NL2_P: {p: [(sigma_r,
    sigma_theta) at NL2_R]} [MPa] at the mid-plane of the face y = 0."""
    import numpy as np
    wd.mkdir(parents=True, exist_ok=True)
    path = wd / "geometry.step"
    code = (f"import math; o = occ.addCylinder(0, 0, 0, 0, 0, {t}, 200, angle=math.pi / 2); "
            f"i = occ.addCylinder(0, 0, 0, 0, 0, {t}, 100, angle=math.pi / 2); occ.cut([(3, o)], [(3, i)])")
    _gmsh_child(PLANAR_SCRIPT, path, code)
    s = Session(workdir=wd, in_process=True)
    s.run("set_geometry", kind="step", path=str(path))
    s.run("set_mesh", size=size)
    s.run("add_material", name="Steel", E=207000.0, nu=0.3, Re=207.9, plastic_Et=0.0)
    for nm, ax, v in (("X0", 0, 0.0), ("Y0", 1, 0.0), ("Z0", 2, 0.0), ("Zt", 2, t)):
        _plane(s, nm, ax, v)
    inner = [f["id"] for f in s.run("geometry_preview")["faces"] if f["type"] != "Plane" and np.hypot(*f["centroid"][:2]) < 150]
    s.run("add_selection", name="Inner", faces=inner)
    pmax = max(NL2_P)
    s.run("add_analysis", name="NL", type="nonlinear_static", sequence=", ".join(f"p*{q / pmax}" for q in NL2_P))
    for sel, c in (("X0", "ux"), ("Y0", "uy"), ("Z0", "uz"), ("Zt", "uz")):
        s.run("add_support", analysis="NL", kind="displacement", selection=sel, **{c: 0.0})
    s.run("add_load", analysis="NL", case="p", kind="pressure", selection="Inner", value=pmax)
    _save(s, save)
    s.run("solve", analysis="NL")
    out = {"nodes": len(s._mesh_for().nodes), "own": {}}
    for k, q in enumerate(NL2_P):
        row = []
        for r in NL2_R:
            d = next(iter(s.run("probe_point", analysis="NL", point=[r, 0.0, t / 2], case=k)["values"].values()))
            row.append((float(d["Sxx [MPa]"]), float(d["Syy [MPa]"])))
        out["own"][q] = row
    return out


# Scordelis-Lo (barrel vault) roof (Scordelis and Lo 1964; MacNeal and Harder 1985) in inch units (R 300, half length 300, 40 degrees, t 3,
# E 3e6 psi, nu 0, self-weight 90 lb / ft^2 = 0.625 psi) turned into mm and MPa
ROOF_R, ROOF_T = 300 * 25.4, 3 * 25.4
ROOF_E, ROOF_Q = 3e6 * 0.006894757, 0.625 * 0.006894757


def roof_model(wd: Path, size: float = 475.0, solver: str = "feab", save=None) -> dict:
    """Scordelis-Lo roof: the vertical displacement of the middle of the free edge [mm] (91.2 mm deep shell theory).
    Quarter: the cylinder axis z, vertical x (gravity -x), apex line y = 0 and mid-span z = R symmetry planes, end
    diaphragm z = 0 holds ux, uy."""
    s = _planar(wd, f"import math; o = occ.addPoint(0, 0, 0); a = occ.addPoint({ROOF_R}, 0, 0); b = occ.addPoint({ROOF_R} * "
                    f"math.cos(math.radians(40)), {ROOF_R} * math.sin(math.radians(40)), 0); "
                    f"occ.extrude([(1, occ.addCircleArc(a, o, b))], 0, 0, {ROOF_R})")
    s.run("set_mesh", size=size)
    s.run("add_material", name="Roof", E=ROOF_E, nu=0.0, rho=ROOF_Q / (ROOF_T * 9810.0))
    for part in s.run("mesh")["parts"]:
        s.run("set_shell_thickness", part=part, thickness=ROOF_T)
    for nm, ax, v in (("Wall", 2, 0.0), ("Mid", 2, ROOF_R), ("Apex", 1, 0.0)):
        _plane(s, nm, ax, v)
    s.run("add_analysis", name="A", type="shell_static", solver=solver)
    s.run("add_support", analysis="A", kind="shell_displacement", selection="Wall", ux=0.0, uy=0.0)
    s.run("add_support", analysis="A", kind="shell_support", selection="Mid", type="symmetry")
    s.run("add_support", analysis="A", kind="shell_support", selection="Apex", type="symmetry")
    s.run("add_load", analysis="A", case="g", kind="shell_acceleration", a=[-9810.0, 0, 0])
    _save(s, save)
    s.run("solve", analysis="A")
    c = math.radians(40)
    n = _node(s, (ROOF_R * math.cos(c), ROOF_R * math.sin(c), ROOF_R))
    return {"nodes": len(s._mesh_for().nodes), "own": -float(s.results("A").U[n, 0, 0])}


@case("scordelis_lo", "Scordelis-Lo roof (shell): vertical displacement of the free edge (Scordelis and Lo)")
def _roof(wd: Path) -> list[dict]:
    return [_row("vertical displacement at mid free edge", 91.2, roof_model(wd)["own"], 0.01, "mm",
                 "deep shell theory (Ashwell & Gallagher 1976)")]


def t3_model(wd: Path, size: float = 5.0, dt: float = 0.25, theta: float = 0.5, save=None) -> dict:
    """NAFEMS T3: bar 0.1 m, T(0) = 0, T(0.1 m) = 100 sin(pi t / 40) degC, k 35, cp 440.5, rho 7200, from 0 degC:
    the temperature at x = 0.08 m at t = 32 s [degC]."""
    s = _box(wd, (100.0, 10.0, 10.0), size, {"E": E, "nu": NU, "k": 35.0, "cp": 440.5, "rho": 7.2e-9})
    _plane(s, "A", 0, 0.0)
    _plane(s, "B", 0, 100.0)
    s.run("add_analysis", name="H", type="transient_heat", end_time=32.0, dt=dt, theta=theta, frames=32,
          initial_temperature=0.0)
    s.run("add_support", analysis="H", kind="temperature", selection="A", value=0.0)
    s.run("add_support", analysis="H", kind="temperature", selection="B", value=100.0,
          curve={"shape": "sine", "frequency": 1 / 80.0})
    _save(s, save)
    s.run("solve", analysis="H")
    r = s.run("probe_point", analysis="H", point=[80.0, 5.0, 5.0], field="T [degC]", step=-1)
    return {"nodes": len(s._mesh_for().nodes), "time": r["time_s"],
            "own": float(next(iter(r["values"].values()))["T [degC]"])}


@case("nafems_t3", "NAFEMS T3: one-dimensional transient heat transfer, temperature at 0.08 m and 32 s")
def _t3(wd: Path) -> list[dict]:
    return [_row("T at x = 0.08 m, t = 32 s", 36.60, t3_model(wd)["own"], 0.005, "degC", "NAFEMS T3 (TNSB Rev. 3, 1990)")]


def t4_model(wd: Path, size: float = 50.0, save=None) -> dict:
    """NAFEMS T4: 0.6 x 1.0 m section (slab 100 mm thick, faces z adiabatic), T = 100 degC on y = 0, convection
    h 750 W/m^2K to 0 degC on x = 0.6 and y = 1.0, k 52: the temperature at E (0.6, 0.2) [degC]."""
    s = _box(wd, (600.0, 1000.0, 100.0), size, {"E": E, "nu": NU, "k": 52.0})
    _plane(s, "AB", 1, 0.0)
    _plane(s, "BC", 0, 600.0)
    _plane(s, "CD", 1, 1000.0)
    s.run("add_analysis", name="H", type="heat")
    s.run("add_support", analysis="H", kind="temperature", selection="AB", value=100.0)
    for sel in ("BC", "CD"):
        s.run("add_support", analysis="H", kind="convection", selection=sel, h=750.0, ambient=0.0)
    _save(s, save)
    s.run("solve", analysis="H")
    return {"nodes": len(s._mesh_for().nodes), "own": _probe(s, "H", (600.0, 200.0, 50.0), "T [degC]")}


@case("nafems_t4", "NAFEMS T4: two-dimensional heat transfer with convection, temperature at E")
def _t4(wd: Path) -> list[dict]:
    return [_row("T at E (0.6, 0.2) m", 18.3, t4_model(wd)["own"], 0.01, "degC", "NAFEMS T4 (TNSB Rev. 3, 1990)")]


def fv52_model(wd: Path, size: float = 2000.0, element: str = "tet10", ccx: bool = False, support: str = "edges",
               save=None) -> dict:
    """NAFEMS FV52: plate 10 x 10 x 1 m, uz = 0 on the four bottom edges (support 'edges', as NAFEMS) or on
    the four side faces ('faces'): the ten lowest frequencies [Hz] (1 ... 3 = the in-plane rigid modes)."""
    s = Session(workdir=wd, in_process=True)                  # the NAFEMS axes: mid-plane z = 0, supports at z = -0.5 m
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, -500.0, 10000.0, 10000.0, 1000.0]])
    s.run("set_mesh", size=size, element=element)
    s.run("add_material", name="Steel", E=200000.0, nu=0.3, rho=8.0e-9)
    s.run("add_analysis", name="M", type="modal", modes=10)
    if support == "edges":
        s.run("mesh")
        on = lambda x, y, z: (abs(z + 500.0) < 1e-6) & ((abs(x) < 1e-6) | (abs(x - 1e4) < 1e-6) | (abs(y) < 1e-6) | (abs(y - 1e4) < 1e-6))
        s.run("add_selection", name="SS", edges=_curves(s, on))
        s.run("add_support", analysis="M", kind="displacement", selection="SS", uz=0.0)
    else:
        for i, (ax, v) in enumerate(((0, 0.0), (0, 1e4), (1, 0.0), (1, 1e4))):
            _plane(s, f"S{i}", ax, v)
            s.run("add_support", analysis="M", kind="displacement", selection=f"S{i}", uz=0.0)
    _save(s, save)
    s.run("solve", analysis="M")
    out = {"nodes": len(s._mesh_for().nodes), "own": [float(x) for x in s.results("M").frequencies]}
    if ccx and element == "tet10":
        out["ccx"] = _ccx_modal(s, "M", wd, 10)
    return out


@command
def verification(self: Session, cases: list[str] | None = None, csv_path: str = "") -> dict:
    """Run the verification benchmarks (all, or the named `cases`) end to end and tabulate them: per quantity the reference
    (a closed form or a NAFEMS benchmark), the FEAB value, the relative deviation, the tolerance and passed. Each case is a
    separate model in a temporary folder; the open project is not touched. `csv_path` writes the table as CSV."""
    names = list(cases or CASES)
    unknown = [n for n in names if n not in CASES]
    if unknown:
        raise CommandError(f"verification: unknown case(s) {unknown} (cases: {', '.join(CASES)})")
    p = self.output_path(csv_path, (".csv",), "verification") if csv_path else None   # before the benchmarks run
    rows = []
    base = Path(tempfile.mkdtemp(prefix="verify_", dir=self.workdir))
    for n in names:
        self.check_stop()
        title, fn = CASES[n]
        try:
            for r in fn(base / n):
                rows.append({"case": n, "title": title, **r})
        except Exception as e:                                 # noqa: BLE001 - a failed case is a row, the gate goes on
            rows.append({"case": n, "title": title, "quantity": "", "passed": False, "error": f"{type(e).__name__}: {e}"})
    out = {"cases": len(names), "rows": rows, "passed": sum(bool(r["passed"]) for r in rows), "total": len(rows),
           "all_passed": all(r["passed"] for r in rows)}
    if p is not None:
        p.parent.mkdir(parents=True, exist_ok=True)
        cols = ["case", "quantity", "unit", "reference", "feab", "deviation", "tolerance", "passed", "source", "error"]
        with p.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, cols, extrasaction="ignore")
            w.writeheader()
            w.writerows({k: csv_cell(v) for k, v in r.items()} for r in rows)
        out["csv"] = str(p)
    return out
