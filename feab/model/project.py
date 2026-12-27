"""The project: one model (materials, geometry, parts, selections, mesh) and the analyses that use it.

Workbench-like layout without its names: the model is defined once (the solid model and, optionally, a frame model); every analysis has its own supports, load cases
and settings; `links` of an analysis name the results of other analyses it takes as inputs (for example the temperature
of a heat analysis). Data only - no computation here.
"""
from __future__ import annotations

import dataclasses as dc
import json
import re
from pathlib import Path

from feab import modules
from feab.model.frame import Frame
from feab.model.schema import (Feature, InactiveFeature, SchemaError, Vec3, check_name, dump, field, keep_unknown_features,
                               load)

FILE_VERSION = 2          # 2: Analysis.connections (bolts moved out of supports)
MATERIAL_MODELS = ("isotropic", "orthotropic")
CSYS_KINDS = ("rectangular", "cylindrical")
HYPERELASTIC = {"neo_hooke": ("C10", "D1"), "mooney_rivlin": ("C10", "C01", "D1"), "yeoh": ("C10", "C20", "C30", "D1"),
                "ogden": ("mu", "alpha", "D1")}          # the constants in the order of the CalculiX data line (*HYPERELASTIC)
HYPER_KEYS = ("hyperelastic", "hyper_C10", "hyper_C01", "hyper_C20", "hyper_C30", "hyper_mu", "hyper_alpha", "hyper_D1")
CREEP_KEYS = ("creep_A", "creep_n", "creep_m")      # saved only when used, as ORTHO_KEYS
ORTHO_KEYS = ("model", "E2", "E3", "nu13", "nu23", "G12", "G13", "G23", "k2", "k3", "orientation")   # saved only when orthotropic
MODULE_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}")                # values of Project.modules
CAD_FORMATS = (".step", ".stp", ".iges", ".igs", ".brep", ".brp")          # geometry kind 'step'
MESH_FORMATS = (".stl", ".msh", ".bdf", ".nas", ".unv", ".vtk", ".inp")     # geometry kind 'mesh'


def remote_path(path: str | Path) -> bool:
    """A UNC or device path (\\\\host\\share\\x, //host/share/x, \\\\?\\..., \\\\.\\..., and the NT form \\??\\UNC\\host\\...,
    which Windows passes on unchanged): opening it contacts another computer (on Windows with the user's credentials, a hash
    an attacker's server can capture) or a device. A path written in a file from elsewhere must not lead there; a mapped
    drive letter is the way to a share."""
    return str(path).replace("/", "\\").startswith(("\\\\", "\\??\\"))


@dc.dataclass
class TemperaturePoint:
    """One row of the temperature table of a material; an empty (None) property is not given at this temperature."""

    T: float = field(0.0, unit="degC", help="Temperature")
    E: float | None = field(None, unit="MPa", help="Young's modulus at T")
    nu: float | None = field(None, min=-0.99, max=0.4999, help="Poisson's ratio at T")
    alpha: float | None = field(None, unit="1/K", help="Secant thermal expansion coefficient from T_ref of the load to T")
    k: float | None = field(None, unit="W/(m K)", help="Thermal conductivity at T")
    cp: float | None = field(None, unit="J/(kg K)", help="Specific heat at T")
    Re: float | None = field(None, unit="MPa", min=0.0, help="Yield strength at T")
    Rm: float | None = field(None, unit="MPa", min=0.0, help="Tensile strength at T")


TABLE_PROPS = ("E", "nu", "alpha", "k", "cp", "Re", "Rm")


@dc.dataclass
class Material:
    name: str = field(help="The name shown in the model tree and used by the other parts of the project.")
    E: float = field(unit="MPa", min=0.0, help="Young's modulus")
    nu: float = field(0.3, min=-0.99, max=0.4999, help="Poisson's ratio")
    rho: float = field(7.85e-9, unit="t/mm^3", min=0.0, help="Density")
    alpha: float = field(0.0, unit="1/K", help="Thermal expansion coefficient")
    k: float = field(0.0, unit="W/(m K)", min=0.0, help="Thermal conductivity")
    cp: float = field(0.0, unit="J/(kg K)", min=0.0, help="Specific heat")
    Re: float = field(0.0, unit="MPa", min=0.0, help="Yield strength (0 = not given)")
    Rm: float = field(0.0, unit="MPa", min=0.0, help="Tensile strength (0 = not given)")
    # hardening of the nonlinear static analysis (CalculiX *PLASTIC); the yield stress is Re
    plastic_Et: float = field(0.0, unit="MPa", min=0.0, help="Plasticity: tangent modulus after yield (0 = perfectly plastic)")
    plastic_curve: list[tuple[float, float]] = field(
        default_factory=list, unit="MPa, -", help="Plasticity: (stress, plastic strain) table, first plastic strain 0; replaces Re and plastic_Et")
    plastic_hardening: str = field("isotropic", choices=("isotropic", "kinematic", "combined"),
                                   help="Plasticity: hardening rule (kinematic, combined: linear hardening only; they run with NLGEOM)")
    plastic_kinematic_share: float = field(0.5, min=0.0, max=1.0,
                                           help="Plasticity, combined hardening: kinematic part of the hardening modulus")
    # hyperelasticity (CalculiX *HYPERELASTIC, replaces E and nu there) and Norton creep (*CREEP) of the nonlinear static analysis
    hyperelastic: str = field("", choices=("", *HYPERELASTIC), help="Hyperelastic model of the nonlinear static analysis "
                              "('' = none; it runs with NLGEOM; the linear analyses use E and nu)")
    hyper_C10: float = field(0.0, unit="MPa", help="Hyperelastic: C10 (neo_hooke, mooney_rivlin, yeoh)")
    hyper_C01: float = field(0.0, unit="MPa", help="Hyperelastic: C01 (mooney_rivlin)")
    hyper_C20: float = field(0.0, unit="MPa", help="Hyperelastic: C20 (yeoh)")
    hyper_C30: float = field(0.0, unit="MPa", help="Hyperelastic: C30 (yeoh)")
    hyper_mu: float = field(0.0, unit="MPa", help="Hyperelastic: mu of the Ogden model (N = 1), the initial shear modulus")
    hyper_alpha: float = field(0.0, help="Hyperelastic: alpha of the Ogden model (N = 1)")
    hyper_D1: float = field(0.0, unit="1/MPa", min=0.0, help="Hyperelastic: compressibility D1 = 2 / K0 (> 0: no incompressible "
                                                             "tet10 in CalculiX; about 1e-3 / mu0 is almost incompressible)")
    creep_A: float = field(0.0, unit="1/(MPa^n s^(m+1))", min=0.0, help="Creep (Norton, eps_cr' = A sigma^n t^m, MPa, s): A "
                                                                          "(0 = no creep)")
    creep_n: float = field(1.0, min=0.0, help="Creep: stress exponent n")
    creep_m: float = field(0.0, help="Creep: time exponent m (> -1; 0 = steady creep)")
    # S-N curve of the fatigue analysis in stress amplitudes: N = ND (SD / s)^k above SD, ND (SD / s)^k2 below
    fatigue_SD: float = field(0.0, unit="MPa", min=0.0, help="S-N: amplitude at the knee (0 = estimate from Rm, steels only)")
    fatigue_ND: float = field(1e6, min=0.0, help="S-N: cycles at the knee")
    fatigue_k: float = field(0.0, min=0.0, help="S-N: slope above the knee (required with fatigue_SD)")
    fatigue_k2: float = field(0.0, min=0.0, help="S-N: slope below the knee (0 = fatigue limit, no damage below SD)")
    # strain-life (Coffin-Manson-Basquin) and the cyclic Ramberg-Osgood curve of the fatigue analysis (life_model strain_life)
    en_sigma_f: float = field(0.0, unit="MPa", min=0.0, help="eps-N: fatigue strength coefficient sigma'_f (0 = not given)")
    en_b: float = field(0.0, max=0.0, help="eps-N: fatigue strength exponent b (negative)")
    en_eps_f: float = field(0.0, min=0.0, help="eps-N: fatigue ductility coefficient eps'_f")
    en_c: float = field(0.0, max=0.0, help="eps-N: fatigue ductility exponent c (negative)")
    en_K: float = field(0.0, unit="MPa", min=0.0, help="Cyclic strength coefficient K' (0 = from compatibility)")
    en_n: float = field(0.0, min=0.0, help="Cyclic strain hardening exponent n' (0 = from compatibility)")
    # shear strain-life and the strain-based critical-plane criteria (cp_criterion fatemi_socie, brown_miller)
    en_tau_f: float = field(0.0, unit="MPa", min=0.0, help="gamma-N: shear fatigue strength coefficient tau'_f (0 = sigma'_f / sqrt(3), estimate)")
    en_b0: float = field(0.0, max=0.0, help="gamma-N: shear fatigue strength exponent b0 (0 = b, estimate)")
    en_gamma_f: float = field(0.0, min=0.0, help="gamma-N: shear fatigue ductility coefficient gamma'_f (0 = sqrt(3) eps'_f, estimate)")
    en_c0: float = field(0.0, max=0.0, help="gamma-N: shear fatigue ductility exponent c0 (0 = c, estimate)")
    en_k_fs: float = field(0.0, min=0.0, help="Fatemi-Socie normal stress factor k (0 = 1.0, assumed)")
    en_sigma_y: float = field(0.0, unit="MPa", min=0.0, help="Fatemi-Socie yield strength sigma_y (0 = Re, else the cyclic 0.2 % proof stress)")
    en_bm_s: float = field(0.5, min=0.0, help="Brown-Miller normal strain factor S in gamma_a + S d_eps_n (0.5 = the common form)")
    # orthotropic elasticity in the axes of a rectangular coordinate system (E = E1, nu = nu12); expansion stays isotropic
    model: str = field("isotropic", choices=MATERIAL_MODELS,
                       help="isotropic (E, nu) | orthotropic (E = E1, nu = nu12 and the fields below, in the axes of the material)")
    E2: float = field(0.0, unit="MPa", min=0.0, help="Orthotropic: Young's modulus along axis 2")
    E3: float = field(0.0, unit="MPa", min=0.0, help="Orthotropic: Young's modulus along axis 3")
    nu13: float = field(0.0, min=-0.99, max=0.99, help="Orthotropic: Poisson's ratio 13 (strain -nu13 sigma1 / E1 along 3)")
    nu23: float = field(0.0, min=-0.99, max=0.99, help="Orthotropic: Poisson's ratio 23")
    G12: float = field(0.0, unit="MPa", min=0.0, help="Orthotropic: shear modulus 12")
    G13: float = field(0.0, unit="MPa", min=0.0, help="Orthotropic: shear modulus 13")
    G23: float = field(0.0, unit="MPa", min=0.0, help="Orthotropic: shear modulus 23")
    k2: float = field(0.0, unit="W/(m K)", min=0.0, help="Orthotropic: conductivity along axis 2 (0 = k)")
    k3: float = field(0.0, unit="W/(m K)", min=0.0, help="Orthotropic: conductivity along axis 3 (0 = k)")
    orientation: str = field("", help="Orthotropic: rectangular coordinate system of the axes 1 2 3 = x y z ('' = global)")
    # strengths of a ply of a layered shell (first-ply failure, `feab.kernel.laminate`): 0 = not given
    ply_Xt: float = field(0.0, unit="MPa", min=0.0, help="Ply: tensile strength along the fibre (axis 1)")
    ply_Xc: float = field(0.0, unit="MPa", min=0.0, help="Ply: compressive strength along the fibre (positive)")
    ply_Yt: float = field(0.0, unit="MPa", min=0.0, help="Ply: tensile strength across the fibre (axis 2)")
    ply_Yc: float = field(0.0, unit="MPa", min=0.0, help="Ply: compressive strength across the fibre (positive)")
    ply_S: float = field(0.0, unit="MPa", min=0.0, help="Ply: in-plane shear strength S12")
    # temperature dependence (`feab.kernel.temperature`): empty = the constants above everywhere
    temperature_table: list[TemperaturePoint] = field(
        default_factory=list, help="Temperature dependence: rows of T and any of E, nu, alpha (secant from T_ref), k, cp, Re, Rm; "
                                   "an empty cell = not given there; each property linear between its rows, constant beyond "
                                   "the first and the last, the constant above when no row gives it")

    @property
    def ply_strengths(self) -> tuple[float, float, float, float, float] | None:
        """(Xt, Xc, Yt, Yc, S) when all are given, else None."""
        s = (self.ply_Xt, self.ply_Xc, self.ply_Yt, self.ply_Yc, self.ply_S)
        return s if all(v > 0 for v in s) else None

    def validate(self) -> None:
        self._check_table()
        if self.model == "orthotropic":
            missing = [k for k in ("E", "E2", "E3", "G12", "G13", "G23") if not getattr(self, k) > 0]
            if missing:
                raise SchemaError(f"material {self.name!r}: an orthotropic material needs {', '.join(missing)} > 0")
        elif self.orientation:
            raise SchemaError(f"material {self.name!r}: `orientation` belongs to an orthotropic material")
        if self.creep_A > 0 and not self.creep_m > -1:
            raise SchemaError(f"material {self.name!r}: the creep time exponent m must be > -1")
        if not self.hyperelastic:
            return
        need = [k for k in HYPERELASTIC[self.hyperelastic] if not getattr(self, f"hyper_{k}")]
        bad = (f"needs {', '.join('hyper_' + k for k in need)}" + (" (D1 > 0: CalculiX has no incompressible tet10; D1 about "
               "1e-3 / mu0 is almost incompressible)" if "D1" in need else "") if need else
               "needs an isotropic model" if self.model != "isotropic" else
               "and creep together are not possible in CalculiX" if self.creep_A > 0 else
               "needs a positive initial shear modulus (and mu alpha > 0 for Ogden)"
               if not (hyper_initial(vars(self))[0] > 0 and self.hyper_mu * self.hyper_alpha >= 0) else "")
        if bad:
            raise SchemaError(f"material {self.name!r}: a hyperelastic material {bad}")

    def _check_table(self) -> None:
        rows = self.temperature_table
        if not rows:
            return
        where = f"material {self.name!r}: temperature_table"
        T = [r.T for r in rows]
        if any(b <= a for a, b in zip(T, T[1:])):
            raise SchemaError(f"{where}: the temperatures must rise from row to row")
        for i, r in enumerate(rows, 1):
            for p in ("E", "k", "cp"):
                v = getattr(r, p)
                if v is not None and not v > 0:
                    raise SchemaError(f"{where}, row {i} (T = {r.T:g}): {p} must be positive")
        used = [p for p in TABLE_PROPS if any(getattr(r, p) is not None for r in rows)]
        if not used:
            raise SchemaError(f"{where}: no row gives a property (E, nu, alpha, k, cp, Re, Rm)")
        if self.model == "orthotropic" and {"E", "nu"} & set(used):
            raise SchemaError(f"{where}: an orthotropic material takes no E, nu in the table (alpha, k, cp, Re, Rm only)")
        for p in ("k", "cp"):
            if p in used and not getattr(self, p) > 0:
                raise SchemaError(f"{where}: a {p} column needs the constant {p} > 0 (used where the temperature is not known)")


def compact_material(m: dict) -> dict:
    """The saved layout of a material (in place): no temperature table when it is empty, no empty cells in its rows."""
    if isinstance(m, dict) and "temperature_table" in m:
        rows = m["temperature_table"]
        if not rows:
            m.pop("temperature_table")
        else:
            m["temperature_table"] = [{k: v for k, v in r.items() if v is not None} if isinstance(r, dict) else r for r in rows]
    return m


def material_data(m: "Material") -> dict:
    """JSON data of a material in the saved layout (`compact_material`): the same as before the table existed when it is empty."""
    return compact_material(dump(m))


def hyper_initial(m: dict) -> tuple[float, float, float, float]:
    """(mu0, K0, E0, nu0) of a hyperelastic material (its fields as a dict) at small strain: shear modulus mu0 = 2 (C10 +
    C01) (neo-Hooke, Yeoh: 2 C10; Ogden: mu), bulk modulus K0 = 2 / D1, E0 = 9 K0 mu0 / (3 K0 + mu0), nu0 = (3 K0 - 2 mu0) /
    (2 (3 K0 + mu0))."""
    g = {k: float(m.get(f"hyper_{k}") or 0.0) for k in ("C10", "C01", "mu", "D1")}
    mu = g["mu"] if m.get("hyperelastic") == "ogden" else 2 * (g["C10"] + (g["C01"] if m.get("hyperelastic") == "mooney_rivlin" else 0))
    K = 2 / g["D1"]
    return mu, K, 9 * K * mu / (3 * K + mu), (3 * K - 2 * mu) / (2 * (3 * K + mu))


@dc.dataclass
class CoordinateSystem:
    """A named coordinate system: `origin`, the `z` axis and the `x` axis (made normal to z; y = z x x). Rectangular = the
    axes x y z; cylindrical = radial, tangential and axial (r, theta, z) about the z axis through the origin."""

    name: str = field(help="The name shown in the model tree and used by the other parts of the project.")
    kind: str = field("rectangular", choices=CSYS_KINDS, help="Rectangular: the axes x, y, z. Cylindrical: radial, tangential and "
                                                                          "axial direction.")
    origin: Vec3 = field((0.0, 0.0, 0.0), unit="mm", help="Origin of the coordinate system in global coordinates.")
    z: Vec3 = field((0.0, 0.0, 1.0), help="Direction of the z axis (the axis of a cylindrical system)")
    x: Vec3 = field((1.0, 0.0, 0.0), help="Direction of the x axis (made normal to z; theta = 0 of a cylindrical system)")

    def validate(self) -> None:
        z, x = self.z, self.x
        nz = sum(c * c for c in z) ** 0.5
        if not nz > 0:
            raise SchemaError(f"coordinate system {self.name!r}: z must be a non-zero vector")
        cx = (z[1] * x[2] - z[2] * x[1], z[2] * x[0] - z[0] * x[2], z[0] * x[1] - z[1] * x[0])
        if not sum(c * c for c in cx) ** 0.5 > 1e-9 * nz * max(sum(c * c for c in x) ** 0.5, 1e-300):
            raise SchemaError(f"coordinate system {self.name!r}: x must not be parallel to z")


@dc.dataclass
class Geometry:
    """Where the shapes come from: a CAD file (STEP, IGES, BREP), a mesh file whose boundary becomes the solid (STL, Gmsh
    .msh, Nastran .bdf, .unv, .vtk, Abaqus / CalculiX .inp; it is meshed again) or boxes for tests and quick models."""

    kind: str = field("step", choices=("step", "mesh", "boxes"), help="Where the shape comes from: a CAD file, a mesh file, or boxes "
                                                                         "given by numbers.")
    path: str = field("", help="CAD file (STEP, IGES, BREP) or mesh file (STL, MSH, BDF, UNV, VTK, INP), relative to the "
                               "project file")
    feature_angle: float = field(40.0, unit="deg", min=1.0, max=90.0,
                                 help="mesh file: the boundary is split into faces where neighbouring triangles turn by more")
    boxes: list[tuple[float, float, float, float, float, float]] = field(
        default_factory=list, unit="mm", help="x, y, z, dx, dy, dz of each box; touching boxes are meshed conforming")
    display_quality: str = field("medium", choices=("coarse", "medium", "fine", "very_fine"),
                                 help="How smooth the model is drawn before meshing. It changes only the picture and the time of the import, not "
                                      "the mesh and the results. After meshing the view shows the mesh. The small roundings of a "
                                      "model with thousands of faces are drawn one step coarser.")
    min_feature: float = field(0.0, unit="mm", min=0.0,
                               help="CAD file: edges and faces smaller than this are removed when the file is read; they make the mesh "
                                    "needlessly fine or break the meshing (0 = the shape stays as it is in the file)")
    numbering: int = field(1, min=1, max=2, internal=True,
                           help="How the faces of touching parts are numbered (`feab.mesh.worker.join`): 1 = as in the projects made "
                                "before it existed, whose selections hold such numbers; 2 = they keep the numbers of the file")

    def validate(self) -> None:
        if self.kind in ("step", "mesh") and not self.path:
            raise SchemaError(f"geometry.path: a {'CAD' if self.kind == 'step' else 'mesh'} file is required")
        if self.kind in ("step", "mesh"):
            if remote_path(self.path):
                raise SchemaError(f"geometry.path {self.path!r}: a network (UNC) or device path is not read; copy the file "
                                  "beside the project file or use a mapped drive letter")
            ok = CAD_FORMATS if self.kind == "step" else MESH_FORMATS
            if Path(self.path).suffix.lower() not in ok:
                raise SchemaError(f"geometry.path: kind {self.kind!r} takes {', '.join(ok)} files, not "
                                  f"{Path(self.path).suffix!r}")
        if self.kind == "boxes" and not self.boxes:
            raise SchemaError("geometry.boxes: at least one box is required")


DEFAULT_MESH = "default"     # name of the mesh `Project.mesh`; the other named meshes are in `Project.meshes`


@dc.dataclass
class Ply:
    material: str = field(help="Material of the ply (isotropic, or orthotropic: E = E1 along the fibre, E2, nu = nu12, G12, G13, G23)")
    thickness: float = field(unit="mm", min=0.0, help="Ply thickness")
    angle: float = field(0.0, unit="deg", help="Fibre angle about the shell normal from the reference direction")


@dc.dataclass
class ShellLayup:
    """A layered shell section (PCOMP): plies from the bottom (the side opposite to the surface normal) to the top."""

    plies: list[Ply] = field(default_factory=list, help="Plies from the bottom to the top")
    reference: Vec3 = field((1.0, 0.0, 0.0), help="0 deg direction, projected onto the (flat) part")

    def validate(self) -> None:
        if not self.plies:
            raise SchemaError("a layup needs at least one ply")
        if any(not p.thickness > 0 for p in self.plies):
            raise SchemaError("every ply needs a thickness > 0")

    @property
    def thickness(self) -> float:
        return float(sum(p.thickness for p in self.plies))


@dc.dataclass
class RefineSphere:
    """Local refinement: element size `size` inside the sphere, growing to the global size over `transition` outside it."""

    center: Vec3 = field(unit="mm", help="Centre of the sphere.")
    radius: float = field(unit="mm", min=0.0, help="Radius of the sphere")
    size: float = field(unit="mm", min=1e-6, help="Element size inside the sphere")
    transition: float = field(0.0, unit="mm", min=0.0, help="Distance over which the size grows to the global size "
                                                              "(0 = (size - local size) / 0.4)")


@dc.dataclass
class RefineFaces:
    """Local refinement: element size `size` on the faces of a selection, growing to the global size over `transition`."""

    selection: str = field(help="Selection of faces (edges are not addressable by a selection)")
    size: float = field(unit="mm", min=1e-6, help="Element size on the faces")
    transition: float = field(0.0, unit="mm", min=0.0, help="Distance over which the size grows to the global size "
                                                              "(0 = (size - local size) / 0.4)")


@dc.dataclass
class Crack:
    """A crack in the mesh: the plane strip behind a straight front becomes a seam (its nodes are doubled, the front stays
    closed), and the mid-side nodes next to the front move to `midside` (0.25 = quarter points, the elastic singularity
    1 / sqrt(r)). The geometry must have faces on the strip: split the body along the crack."""

    start: Vec3 = field(unit="mm", help="One end of the crack front")
    end: Vec3 = field(unit="mm", help="The other end of the crack front")
    direction: Vec3 = field(help="Direction of crack growth (a vector)")
    length: float = field(unit="mm", min=1e-6, help="Length of the seam from the front back to the free surface")
    midside: float = field(0.25, min=0.25, max=0.5, help="Position of the mid-side nodes next to the front (0.25 = quarter "
                                                        "points, 0.5 = in the middle)")


@dc.dataclass
class Imprint:
    """A curve imprinted on a geometry face (the mesh follows it; the face keeps its number): a circle (center, radius) or
    a rectangle (opposite corners lo, hi on a face normal to a global axis). The patch inside is then selected by a
    `sphere` (circle) or `box` (rectangle) rule of a selection: a load or support patch without editing the CAD."""

    face: int = field(help="Geometry face number")
    shape: str = field("circle", choices=("circle", "rectangle"), help="Shape of the curve that divides the face.")
    center: Vec3 = field((0.0, 0.0, 0.0), unit="mm", help="circle: centre (on the face)")
    radius: float = field(0.0, unit="mm", min=0.0, help="circle: radius")
    lo: Vec3 = field((0.0, 0.0, 0.0), unit="mm", help="rectangle: one corner (on the face)")
    hi: Vec3 = field((0.0, 0.0, 0.0), unit="mm", help="rectangle: the opposite corner")

    def validate(self) -> None:
        if self.shape == "circle" and not self.radius > 0:
            raise SchemaError("imprint: a circle needs a radius > 0")
        if self.shape == "rectangle" and sum(abs(a - b) > 0 for a, b in zip(self.lo, self.hi)) != 2:
            raise SchemaError("imprint: the rectangle corners lo, hi must differ in exactly two coordinates (a face normal "
                              "to a global axis)")


@dc.dataclass
class MeshSettings:
    size: float = field(5.0, unit="mm", min=1e-6, help="Largest element size")
    min_size: float = field(0.0, unit="mm", min=0.0, help="Smallest element size (0 = no limit)")
    part_sizes: dict[str, float] = field(default_factory=dict, unit="mm", help="Element size per part")
    algorithm: int = field(10, choices=(1, 4, 10), help="Gmsh 3D algorithm: 1 Delaunay, 4 Frontal, 10 HXT")
    algorithm_2d: int = field(6, choices=(1, 5, 6, 8), help="Gmsh 2D algorithm: 1 MeshAdapt, 5 Delaunay, 6 Frontal, 8 Frontal-Quads")
    threads: int = field(1, min=1, max=1024, help="Gmsh threads (1 = deterministic mesh; >1 = faster 3D meshing)")
    curvature_elements: int = field(0, min=0, help="Curvature refinement: elements per 2 pi radians (0 = off)")
    high_order_optimize: int = field(0, choices=(0, 1, 2), help="High-order curved node optimizer: 0 off, 1 elastic, 2 fast elastic")
    second_order_linear: bool = field(False, help="Straight mid-side nodes (True) or curved on CAD geometry (False)")
    spheres: list[RefineSphere] = field(default_factory=list, help="Local refinement spheres {center, radius, size, transition}")
    face_sizes: list[RefineFaces] = field(default_factory=list, help="Element size on selections {selection, size, transition}")
    parts: list[str] = field(default_factory=list, help="Mesh only these parts (empty = all; a submodel of one part)")
    imprints: list[Imprint] = field(default_factory=list, help="Curves imprinted on faces {face, shape, center, radius | lo, hi}")
    cracks: list[Crack] = field(default_factory=list, help="Cracks: seam and quarter-point front {start, end, direction, length, midside}")
    geometry: Geometry | None = field(None, help="Own geometry of this mesh (a submodel of a detail; none = the project geometry)")
    element: str = field("tet10", choices=("tet10", "hex20"), help="Element type: tet10 (any solid), hex20 (structured "
                         "hexahedra and wedges of blocks with 5 or 6 faces; only analyses that run in CalculiX)")
    hex_full_integration: bool = field(False, help="hex20: full integration C3D20 (False = reduced integration C3D20R)")


# the fields of a geometry that are written only when they are used, with the value that changes nothing
OPTIONAL_GEOMETRY_KEYS = {"display_quality": "medium", "min_feature": 0.0, "numbering": 1}

# keys written only when they are used (a project without them is saved as before)
OPTIONAL_MESH_KEYS = ("algorithm_2d", "threads", "curvature_elements", "high_order_optimize", "second_order_linear",
                      "spheres", "face_sizes", "parts", "imprints", "cracks", "geometry", "hex_full_integration")


@dc.dataclass
class Plane:
    point: Vec3 = field(unit="mm", help="Any point of the plane.")
    normal: Vec3 = field(help="Direction perpendicular to the plane (any length).")
    tol: float = field(1e-3, unit="mm", min=0.0, help="Largest distance of a face from the plane.")


@dc.dataclass
class Sphere:
    center: Vec3 = field(unit="mm", help="Centre of the sphere.")
    radius: float = field(unit="mm", min=0.0, help="Radius of the sphere")


@dc.dataclass
class Box:
    lo: Vec3 = field(unit="mm", help="Corner of the box with the smallest x, y, z.")
    hi: Vec3 = field(unit="mm", help="Corner of the box with the largest x, y, z.")


@dc.dataclass
class Selection:
    """A set of surface faces of the mesh, or of geometry curves (`edges`) and points (`points`). Every given rule must
    hold (AND); no rule = all outer faces of the parts. With curves or points the selection takes faces only when `faces`
    are given too; `plane` and `box` filter the curves (all nodes of a line element) and the points as well."""

    name: str = field(help="The name shown in the model tree and used by the other parts of the project.")
    faces: list[int] = field(default_factory=list, help="Geometry face numbers (the numbers the viewer shows)")
    edges: list[int] = field(default_factory=list, help="Geometry curve numbers (edge selection)")
    points: list[int] = field(default_factory=list, help="Geometry point numbers (point selection)")
    parts: list[str] = field(default_factory=list, help="Only faces of these parts")
    plane: Plane | None = field(None, help="Only what lies in this plane.")
    box: Box | None = field(None, help="Only what lies inside this box.")
    sphere: Sphere | None = field(None, help="Only what lies inside this sphere.")

    @property
    def has_point_rules(self) -> bool:
        """A geometric rule that every node must satisfy (`feab.discrete.point_rules`): plane, box or sphere."""
        return self.plane is not None or self.box is not None or self.sphere is not None


ACTION_CATEGORIES = ("", "permanent", "variable", "accidental")


@dc.dataclass
class LoadCase:
    name: str
    loads: list[Feature] = dc.field(default_factory=list, metadata={"domain": "load"})
    category: str = field("", choices=ACTION_CATEGORIES,
                          help="EN 1990 action: permanent (G) | variable (Q) | accidental (A) | '' = not in generated combinations")
    psi_class: str = field("A", help="Variable action: the class of the psi factors (EN 1990 Table A1.1: A ... H, snow, "
                                     "snow_high, wind, temperature) or 'psi0,psi1,psi2'")
    exclusive: str = field("", help="Group of variable cases that never act together (wind directions); '' = none")


@dc.dataclass
class Combination:
    """A linear combination of the load cases of a linear analysis: the sum of factor x case (results superpose)."""
    name: str
    factors: dict[str, float] = field(default_factory=dict, help="load case -> factor")
    kind: str = field("", help="What it checks: ULS, ULS accidental, SLS characteristic, ... ('' = user)")


COMBINED_TYPES = ("static", "shell_static")            # linear statics: their cases superpose


def check_combinations(combinations: list, case_names: list[str]) -> None:
    """SchemaError for a combination whose name is a load case or another combination, that names an unknown case or
    has no factor."""
    names = set()
    for c in combinations:
        if c.name in case_names or c.name in names:
            raise SchemaError(f"combination name {c.name!r} is used twice or is the name of a load case")
        names.add(c.name)
        bad = [k for k in c.factors if k not in case_names]
        if bad:
            raise SchemaError(f"combination {c.name!r} names unknown load case(s) {bad}")
        if not c.factors:
            raise SchemaError(f"combination {c.name!r} has no factor")


@dc.dataclass
class Analysis:
    name: str
    type: str = field("static", help="Analysis type (feab.analyses.TYPES)")
    supports: list[Feature] = dc.field(default_factory=list, metadata={"domain": "support"})
    connections: list[Feature] = dc.field(default_factory=list, metadata={"domain": "connection"})
    probes: list[Feature] = dc.field(default_factory=list, metadata={"domain": "tool"})   # response at points (command add_probe)
    cases: list[LoadCase] = field(default_factory=list)
    combinations: list[Combination] = field(default_factory=list, help="Combinations of the load cases (static)")
    links: dict[str, str] = field(default_factory=dict, help="input name -> source analysis")
    settings: dict[str, float | str] = field(default_factory=dict, help="Settings of the analysis type")
    mesh: str = field(DEFAULT_MESH, help="Named mesh of the analysis (Project.mesh = 'default', the others Project.meshes)")

    def feature_slots(self):
        """(domain, load case name or "", the list that holds it, the feature) of everything the analysis holds: supports,
        connections, probes, then the loads of every case."""
        for domain, items in (("support", self.supports), ("connection", self.connections), ("probe", self.probes)):
            for f in items:
                yield domain, "", items, f
        for c in self.cases:
            for f in c.loads:
                yield "load", c.name, c.loads, f


@dc.dataclass
class Project:
    version: int = FILE_VERSION
    geometry: Geometry = field(default_factory=lambda: Geometry(kind="boxes", boxes=[(0, 0, 0, 10, 10, 10)]))
    mesh: MeshSettings = field(default_factory=MeshSettings)
    meshes: dict[str, MeshSettings] = field(default_factory=dict, help="Further named meshes (the default mesh is `mesh`)")
    materials: list[Material] = field(default_factory=list)
    assignment: dict[str, str] = field(default_factory=dict, help="part -> material")
    default_material: str = ""
    selections: list[Selection] = field(default_factory=list)
    coordinate_systems: list[CoordinateSystem] = field(default_factory=list, help="Named coordinate systems (supports, loads, "
                                                                                    "material axes)")
    analyses: list[Analysis] = field(default_factory=list)
    frame: Frame | None = field(None, help="Frame model (nodes, sections, members) of the frame analyses")
    hidden_parts: list[str] = field(default_factory=list, help="Parts not drawn in the viewer (still meshed and solved)")
    ignored_parts: list[str] = field(default_factory=list,
                                     help="Parts left out of every mesh and analysis, without editing the geometry file")
    shell_thickness: dict[str, float] = field(default_factory=dict, unit="mm",
                                              help="Shell analyses: part -> thickness of the surface part")
    shell_layups: dict[str, ShellLayup] = field(default_factory=dict,
                                                help="Shell analyses: part -> layered section (replaces shell_thickness)")
    shell_offset: dict[str, float] = field(default_factory=dict,
                                           help="Shell analyses: part -> CalculiX OFFSET of the mesh surface in units of the "
                                                "thickness (0 mid, 0.5 top, -0.5 bottom face; missing = 0)")

    faces_key: str = field("", help="Hash of the geometry whose face numbers the selections and imprints use ('' = none); a "
                                    "STEP file changed in place is recognized by it")
    faces_keys: dict[str, str] = field(default_factory=dict,
                                       help="Selections (by name) and meshes with imprints ('mesh:<name>') whose face numbers "
                                            "belong to another geometry than faces_key -> its hash")
    modules: dict[str, str] = field(default_factory=dict,
                                    help="Feature kinds and analysis types of optional modules that the project uses -> the module "
                                         "(written when saving)")

    def face_owners(self) -> dict[str, str]:
        """The selections and the meshes ('mesh:<name>') that hold face numbers -> the hash of the geometry these belong to."""
        owners = [s.name for s in self.selections if s.faces]
        owners += [f"mesh:{n}" for n in self.mesh_names() if self.mesh_settings(n).imprints]
        return {o: self.faces_keys.get(o, self.faces_key) for o in owners}

    def __post_init__(self):
        self.notes: list[str] = []          # what `from_json` changed in an older file (not saved)

    def validate(self) -> None:
        if self.version > FILE_VERSION:
            raise SchemaError(f"version: the file is version {self.version}, this program reads up to {FILE_VERSION}")
        for what, items in (("material", self.materials), ("selection", self.selections), ("analysis", self.analyses),
                            ("coordinate system", self.coordinate_systems)):
            names = [i.name for i in items]
            dup = {n for n in names if names.count(n) > 1}
            if dup:
                raise SchemaError(f"{what} name(s) used twice: {', '.join(sorted(dup))}")
        if DEFAULT_MESH in self.meshes:
            raise SchemaError(f"meshes: the name {DEFAULT_MESH!r} is the mesh `mesh` of the project")
        for n in self.meshes:
            check_name(n, f"meshes[{n!r}]")
        bad = sorted(v for v in self.modules.values() if v and not MODULE_NAME.fullmatch(v))
        if bad:                                            # the name goes into the advice how to install the module
            raise SchemaError(f"modules: {bad[0]!r} is not the name of a module")
        for m in self.materials:
            if m.orientation and self.csys(m.orientation).kind != "rectangular":
                raise SchemaError(f"material {m.name!r}: the orientation {m.orientation!r} must be a rectangular coordinate system")
        for a in self.analyses:
            if a.mesh != DEFAULT_MESH and a.mesh not in self.meshes:
                raise SchemaError(f"analysis {a.name!r}: unknown mesh {a.mesh!r} (meshes: {', '.join(self.mesh_names())})")

    # -------------------------------------------------------------------- lookups
    def material(self, name: str) -> Material:
        return _named(self.materials, name, "material")

    def selection(self, name: str) -> Selection:
        return _named(self.selections, name, "selection")

    def analysis(self, name: str) -> Analysis:
        return _named(self.analyses, name, "analysis")

    def csys(self, name: str) -> CoordinateSystem:
        return _named(self.coordinate_systems, name, "coordinate system")

    def mesh_names(self) -> list[str]:
        return [DEFAULT_MESH, *self.meshes]

    def mesh_settings(self, name: str = DEFAULT_MESH) -> MeshSettings:
        if name == DEFAULT_MESH:
            return self.mesh
        try:
            return self.meshes[name]
        except KeyError:
            raise SchemaError(f"unknown mesh {name!r} (meshes: {', '.join(self.mesh_names())})") from None

    def material_of(self, part: str) -> Material:
        name = self.assignment.get(part) or self.default_material
        if not name:
            if len(self.materials) == 1:
                return self.materials[0]
            raise SchemaError(f"part {part!r} has no material")
        return self.material(name)

    def put_material(self, m: Material) -> None:
        """Add a material, or replace the one of that name; the first material of a project becomes its default material."""
        self.materials = [x for x in self.materials if x.name != m.name] + [m]
        if not self.default_material:
            self.default_material = m.name

    # -------------------------------------------------------------------- files
    def used_modules(self) -> dict[str, str]:
        """The feature kinds and analysis types that belong to optional modules -> the module. What is inactive here keeps the
        module that the file names."""
        out = {}
        for a in self.analyses:
            out[a.type] = modules.analysis_owner(a.type) or self.modules.get(a.type, "")
            for _, _, _, f in a.feature_slots():
                out[f.KIND] = self.modules.get(f.KIND, "") if isinstance(f, InactiveFeature) else modules.owner(type(f).__module__)
        return {k: out[k] for k in sorted(out) if out[k]}

    def inactive(self, a: Analysis) -> list[str]:
        """Why an analysis cannot be solved here: its features whose kind is not registered (their optional module is missing
        or switched off), one text per kind; [] = all are active."""
        kinds = dict.fromkeys(f.KIND for _, _, _, f in a.feature_slots() if isinstance(f, InactiveFeature))
        return [modules.missing_text(f"the feature {k!r}", self.modules.get(k, "")) for k in kinds]

    def to_json(self) -> str:
        return json.dumps(compact({**dump(self), "modules": self.used_modules()}), indent=1, ensure_ascii=False)

    @classmethod
    def from_json(cls, text: str) -> "Project":
        data = json.loads(text)
        notes = migrate(data)
        with keep_unknown_features():                      # a part of a missing optional module stays in the project, inactive
            p = load(cls, data)
        for a in p.analyses:
            notes += [f"analysis {a.name!r}: inactive - {why}" for why in p.inactive(a)]
        if p.version < FILE_VERSION:                      # an older file: saved again in the current layout
            notes.append(f"file version {p.version} read; it is saved as version {FILE_VERSION}")
            p.version = FILE_VERSION
        p.notes = notes
        return p

    def save(self, path: str | Path) -> None:
        p = Path(path)
        tmp = p.with_suffix(p.suffix + ".tmp")
        tmp.write_text(self.to_json(), encoding="utf-8")
        modules.replace_file(tmp, p)

    @classmethod
    def open(cls, path: str | Path) -> "Project":
        return cls.from_json(Path(path).read_text(encoding="utf-8"))


def _named(items: list, name: str, what: str):
    """The item of a list with the name `name` (materials, selections, analyses)."""
    for x in items:
        if x.name == name:
            return x
    raise SchemaError(f"unknown {what} {name!r}")


def compact(data: dict) -> dict:
    """The saved layout: keys of the named meshes and of the local refinement only when they are used, so a project
    that does not use them is written exactly as before (and an older program reads it)."""
    for k in ("meshes", "hidden_parts", "ignored_parts", "shell_thickness", "shell_layups", "shell_offset", "coordinate_systems",
              "modules"):
        if not data.get(k):
            data.pop(k, None)
    for m in data.get("materials") or []:
        if isinstance(m, dict) and m.get("model", "isotropic") == "isotropic":
            for k in ORTHO_KEYS:
                m.pop(k, None)
        for used, keys in (("hyperelastic", HYPER_KEYS), ("creep_A", CREEP_KEYS)):
            if isinstance(m, dict) and not m.get(used):
                for k in keys:
                    m.pop(k, None)
        compact_material(m)
    meshes = [data.get("mesh"), *(data.get("meshes") or {}).values()]
    for g in [data.get("geometry"), *(ms.get("geometry") for ms in meshes if isinstance(ms, dict))]:
        for k, plain in OPTIONAL_GEOMETRY_KEYS.items():
            if isinstance(g, dict) and g.get(k) == plain:
                g.pop(k)
    for ms in meshes:
        if isinstance(ms, dict):
            for k in OPTIONAL_MESH_KEYS:
                if not ms.get(k):
                    ms.pop(k, None)
            if ms.get("element") == "tet10":
                ms.pop("element")
    for a in data.get("analyses") or []:
        if a.get("mesh") == DEFAULT_MESH:
            a.pop("mesh")
    return data


def migrate(data: dict) -> list[str]:
    """Bring the JSON data of an older project file to the current layout in place; returns notes on what moved.

    Connections (domain "connection", for example the FE bolt) were stored among the supports of an analysis before
    they got their own list `Analysis.connections`: such an entry is moved to `connections` (order kept)."""
    from feab.model.schema import features
    notes: list[str] = []
    if not isinstance(data, dict):
        return notes
    kinds = set(features("connection"))
    for a in data.get("analyses") or []:
        if not isinstance(a, dict) or not isinstance(a.get("supports"), list):
            continue
        moved = [f for f in a["supports"] if isinstance(f, dict) and f.get("kind") in kinds]
        if moved:
            a["supports"] = [f for f in a["supports"] if not (isinstance(f, dict) and f.get("kind") in kinds)]
            a["connections"] = list(a.get("connections") or []) + moved
            notes.append(f"analysis {a.get('name')!r}: {len(moved)} connection(s) ({', '.join(f['kind'] for f in moved)}) "
                         "moved from the supports to the connections")
    return notes
