"""FEAB models of the FEAB-Abaqus comparison (solid parts): two brackets, a stepped shaft, a CPU heat sink.

Each builder takes a work folder, the STEP of `geometry.py` and the element size, makes a session with its analyses and
returns it together with the points where the values are compared. Faces are picked from the face table of the geometry
(type, centroid, normal), never by a hard-wired number. Units mm, N, MPa, t, s; heat W, degC.
"""
from __future__ import annotations

from pathlib import Path

from feab.app.session import Session

STEEL = dict(name="Steel", E=210000.0, nu=0.3, rho=7.85e-9, alpha=1.2e-5, k=50.0, cp=460.0)
ALUMINIUM = dict(name="Aluminium", E=69000.0, nu=0.33, rho=2.70e-9, alpha=2.3e-5, k=200.0, cp=900.0)
COPPER = dict(name="Copper", E=117000.0, nu=0.34, rho=8.96e-9, alpha=1.7e-5, k=390.0, cp=385.0)


def faces(s: Session, test) -> list[int]:
    """Ids of the faces f of the geometry for which test(f) holds (f: id, type, area, centroid, normal, parts)."""
    out = [f["id"] for f in s.run("geometry_preview")["faces"] if test(f)]
    if not out:
        raise ValueError("no face matches")
    return out


def near(a, b, tol=1e-3) -> bool:
    return all(abs(x - y) <= tol for x, y in zip(a, b))


def _session(wd: Path, step: Path, size: float) -> Session:
    s = Session(workdir=Path(wd), in_process=True)
    s.run("set_geometry", kind="step", path=str(Path(step).resolve()))
    s.run("set_mesh", size=float(size))
    return s


# ------------------------------------------------------------------------------------------------ K1 L-bracket
def bracket_l(wd: Path, step: Path, size: float) -> tuple[Session, dict]:
    """K1: L-bracket bolted to a wall by two holes (fixed hole faces), 3 kN down on the arm end. Static + 6 modes."""
    s = _session(wd, step, size)
    s.run("add_material", **STEEL)
    s.run("add_selection", name="Bolts", faces=faces(s, lambda f: f["type"] == "Cylinder" and abs(f["centroid"][0] - 5) < 1e-3))
    s.run("add_selection", name="End", faces=faces(s, lambda f: f["type"] == "Plane" and abs(f["centroid"][0] - 130) < 1e-3))
    s.run("add_selection", name="Fillet", faces=faces(s, lambda f: f["type"] == "Cylinder" and f["centroid"][2] > 80))
    s.run("add_analysis", name="Static", type="static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Bolts")
    s.run("add_load", analysis="Static", case="Down", kind="force", selection="End", F=[0.0, 0.0, -3000.0])
    s.run("add_load", analysis="Static", case="Side", kind="force", selection="End", F=[0.0, 1000.0, 0.0])
    s.run("add_analysis", name="Modes", type="modal", modes=6)
    s.run("add_support", analysis="Modes", kind="fixed", selection="Bolts")
    c45 = 10.0 * 2 ** -0.5
    return s, {"tip": (130.0, 40.0, 95.0), "fillet_mid": (20.0 - c45, 40.0, 80.0 + c45), "regions": {"Fillet": "Fillet"}}


# ------------------------------------------------------------------------------------------------ K2 ribbed bracket
def bracket_rib(wd: Path, step: Path, size: float) -> tuple[Session, dict]:
    """K2: base plate on four bolts (fixed hole faces, the bottom held in z), lug with a pin hole loaded by a bearing load
    5 kN along x and 8 kN down, two ribs. Static + 6 modes."""
    s = _session(wd, step, size)
    s.run("add_material", **STEEL)
    s.run("add_selection", name="Bolts", faces=faces(s, lambda f: f["type"] == "Cylinder" and f["centroid"][2] < 12.5))
    s.run("add_selection", name="Bottom", faces=faces(s, lambda f: f["type"] == "Plane" and abs(f["centroid"][2]) < 1e-6
                                                       and f["normal"][2] < -0.99))
    s.run("add_selection", name="Pin", faces=faces(s, lambda f: f["type"] == "Cylinder" and f["centroid"][2] > 30
                                                    and f["area"] < 1000))
    s.run("add_analysis", name="Static", type="static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Bolts")
    s.run("add_support", analysis="Static", kind="displacement", selection="Bottom", uz=0.0)
    s.run("add_load", analysis="Static", case="Pin", kind="bearing_load", selection="Pin", F=[5000.0, 0.0, -8000.0])
    s.run("add_analysis", name="Modes", type="modal", modes=6)
    s.run("add_support", analysis="Modes", kind="fixed", selection="Bolts")
    s.run("add_support", analysis="Modes", kind="displacement", selection="Bottom", uz=0.0)
    return s, {"lug_top": (60.0, 40.0, 102.0)}


# ------------------------------------------------------------------------------------------------ H1 stepped shaft
def shaft_stepped(wd: Path, step: Path, size: float) -> tuple[Session, dict]:
    """H1: stepped shaft D 40 / d 30, fillet r 3, clamped at z = 0; on the end face z = 220 a distributing remote force
    1.5 kN along x (bending) and a torque 150 N m about z, as two cases. Static + 6 modes."""
    s = _session(wd, step, size)
    s.run("add_material", **STEEL)
    s.run("add_selection", name="Root", faces=faces(s, lambda f: f["type"] == "Plane" and abs(f["centroid"][2]) < 1e-6))
    s.run("add_selection", name="End", faces=faces(s, lambda f: f["type"] == "Plane" and abs(f["centroid"][2] - 220) < 1e-6))
    s.run("add_selection", name="Fillet", faces=faces(s, lambda f: f["type"] == "Torus"))
    s.run("add_analysis", name="Static", type="static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Root")
    s.run("add_load", analysis="Static", case="Bending", kind="remote_force", selection="End", F=[1500.0, 0.0, 0.0],
          M=[0.0, 0.0, 0.0], point=[0.0, 0.0, 220.0], behavior="deformable")
    s.run("add_load", analysis="Static", case="Torsion", kind="remote_force", selection="End", F=[0.0, 0.0, 0.0],
          M=[0.0, 0.0, 150000.0], point=[0.0, 0.0, 220.0], behavior="deformable")
    s.run("add_analysis", name="Modes", type="modal", modes=6)
    s.run("add_support", analysis="Modes", kind="fixed", selection="Root")
    return s, {"tip": (0.0, 0.0, 220.0), "fillet_tension": (-(18.0 - 3.0 * 2 ** -0.5), 0.0, 123.0 - 3.0 * 2 ** -0.5),
               "regions": {"Fillet": "Fillet"}}


# ------------------------------------------------------------------------------------------------ T1 CPU heat sink
HEAT = dict(P=95.0, h=60.0, ambient=35.0, dt=2.0, end=300.0)


def heatsink(wd: Path, step: Path, size: float, p: dict = HEAT) -> tuple[Session, dict]:
    """T1: CPU cooler. 95 W from the die footprint (14 x 12 mm) into a copper spreader 40 x 40 x 3 under an aluminium
    base 80 x 80 x 8 with 13 fins 1.6 x 40; forced convection h = 60 W/(m^2 K) to air at 35 degC on the fins and the
    top of the base, everything else adiabatic. Steady state and the warm-up from 35 degC (backward Euler, dt 2 s, 300 s)."""
    s = _session(wd, step, size)
    pv = s.run("geometry_preview")
    parts = pv["parts"]
    alu, cu = parts[0], parts[1]
    s.run("add_material", **ALUMINIUM)
    s.run("add_material", **COPPER)
    s.run("assign_material", part=alu, material="Aluminium")
    s.run("assign_material", part=cu, material="Copper")
    s.run("add_selection", name="Die", faces=faces(s, lambda f: abs(f["centroid"][2] + 3) < 1e-6 and f["area"] < 200))
    s.run("add_selection", name="Cooled", faces=faces(s, lambda f: f["parts"] == [alu] and f["centroid"][2] > 1e-6))
    for name, typ in (("Steady", "heat"), ("Warmup", "transient_heat")):
        kw = {} if typ == "heat" else dict(end_time=p["end"], dt=p["dt"], theta=1.0, frames=p["end"] / p["dt"],
                                            initial_temperature=p["ambient"])
        s.run("add_analysis", name=name, type=typ, **kw)
        s.run("add_support", analysis=name, kind="convection", selection="Cooled", h=p["h"], ambient=p["ambient"])
        s.run("add_load", analysis=name, case="CPU", kind="heat_flow", selection="Die", P=p["P"])
    return s, {"die_centre": (0.0, 0.0, -3.0), "fin_tip": (0.0, 0.0, 48.0), "corner_fin_tip": (-39.2, 0.0, 48.0)}


MODELS = {"bracket_l": bracket_l, "bracket_rib": bracket_rib, "shaft_stepped": shaft_stepped, "heatsink": heatsink}
