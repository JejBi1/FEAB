"""The project: one model (materials, geometry, parts, selections, mesh) and the analyses that use it.

Workbench-like layout without its names: the model is defined once (the solid model and, optionally, a frame model); every analysis has its own supports, load cases
and settings; `links` of an analysis name the results of other analyses it takes as inputs (for example the temperature
of a heat analysis). Data only - no computation here.
"""
from __future__ import annotations

import dataclasses as dc
import json
from pathlib import Path

from feab.model.frame import Frame
from feab.model.schema import Feature, SchemaError, Vec3, dump, field, load

FILE_VERSION = 2          # 2: Analysis.connections (bolts moved out of supports)


@dc.dataclass
class Material:
    name: str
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


@dc.dataclass
class Geometry:
    """Where the shapes come from: a STEP file, or boxes for tests and quick models."""

    kind: str = field("step", choices=("step", "boxes"))
    path: str = field("", help="STEP file, relative to the project file")
    boxes: list[tuple[float, float, float, float, float, float]] = field(
        default_factory=list, unit="mm", help="x, y, z, dx, dy, dz of each box (kind 'boxes'); touching boxes are meshed conforming")

    def validate(self) -> None:
        if self.kind == "step" and not self.path:
            raise SchemaError("geometry.path: a STEP file is required")
        if self.kind == "boxes" and not self.boxes:
            raise SchemaError("geometry.boxes: at least one box is required")


DEFAULT_MESH = "default"     # name of the mesh `Project.mesh`; the other named meshes are in `Project.meshes`


@dc.dataclass
class RefineSphere:
    """Local refinement: element size `size` inside the sphere, growing to the global size over `transition` outside it."""

    center: Vec3 = field(unit="mm")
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
class MeshSettings:
    size: float = field(5.0, unit="mm", min=1e-6, help="Largest element size")
    min_size: float = field(0.0, unit="mm", min=0.0, help="Smallest element size (0 = no limit)")
    part_sizes: dict[str, float] = field(default_factory=dict, unit="mm", help="Element size per part")
    algorithm: int = field(10, choices=(1, 4, 10), help="Gmsh 3D algorithm: 1 Delaunay, 4 Frontal, 10 HXT")
    spheres: list[RefineSphere] = field(default_factory=list, help="Local refinement spheres {center, radius, size, transition}")
    face_sizes: list[RefineFaces] = field(default_factory=list, help="Element size on selections {selection, size, transition}")


# keys written only when they are used (a project without them is saved as before)
OPTIONAL_MESH_KEYS = ("spheres", "face_sizes")


@dc.dataclass
class Plane:
    point: Vec3 = field(unit="mm")
    normal: Vec3 = field()
    tol: float = field(1e-3, unit="mm", min=0.0)


@dc.dataclass
class Box:
    lo: Vec3 = field(unit="mm")
    hi: Vec3 = field(unit="mm")


@dc.dataclass
class Selection:
    """A set of surface faces of the mesh. Every given rule must hold (AND); no rule = all outer faces of the parts."""

    name: str
    faces: list[int] = field(default_factory=list, help="Geometry face numbers (the numbers the viewer shows)")
    parts: list[str] = field(default_factory=list, help="Only faces of these parts")
    plane: Plane | None = None
    box: Box | None = None


@dc.dataclass
class LoadCase:
    name: str
    loads: list[Feature] = dc.field(default_factory=list, metadata={"domain": "load"})


@dc.dataclass
class Analysis:
    name: str
    type: str = field("static", help="Analysis type (feab.analyses.TYPES)")
    supports: list[Feature] = dc.field(default_factory=list, metadata={"domain": "support"})
    connections: list[Feature] = dc.field(default_factory=list, metadata={"domain": "connection"})
    probes: list[Feature] = dc.field(default_factory=list, metadata={"domain": "tool"})   # response at points (command add_probe)
    cases: list[LoadCase] = field(default_factory=list)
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
    analyses: list[Analysis] = field(default_factory=list)
    frame: Frame | None = field(None, help="Frame model (nodes, sections, members) of the frame analyses")
    shell_thickness: dict[str, float] = field(default_factory=dict, unit="mm",
                                              help="Shell analyses: part -> thickness of the surface part")
    shell_offset: dict[str, float] = field(default_factory=dict,
                                           help="Shell analyses: part -> CalculiX OFFSET of the mesh surface in units of the "
                                                "thickness (0 mid, 0.5 top, -0.5 bottom face; missing = 0)")

    def __post_init__(self):
        self.notes: list[str] = []          # what `from_json` changed in an older file (not saved)

    def validate(self) -> None:
        if self.version > FILE_VERSION:
            raise SchemaError(f"version: the file is version {self.version}, this program reads up to {FILE_VERSION}")
        for what, items in (("material", self.materials), ("selection", self.selections), ("analysis", self.analyses)):
            names = [i.name for i in items]
            dup = {n for n in names if names.count(n) > 1}
            if dup:
                raise SchemaError(f"{what} name(s) used twice: {', '.join(sorted(dup))}")
        if DEFAULT_MESH in self.meshes:
            raise SchemaError(f"meshes: the name {DEFAULT_MESH!r} is the mesh `mesh` of the project")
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
    def to_json(self) -> str:
        return json.dumps(compact(dump(self)), indent=1, ensure_ascii=False)

    @classmethod
    def from_json(cls, text: str) -> "Project":
        data = json.loads(text)
        notes = migrate(data)
        p = load(cls, data)
        if p.version < FILE_VERSION:                      # an older file: saved again in the current layout
            notes.append(f"file version {p.version} read; it is saved as version {FILE_VERSION}")
            p.version = FILE_VERSION
        p.notes = notes
        return p

    def save(self, path: str | Path) -> None:
        p = Path(path)
        tmp = p.with_suffix(p.suffix + ".tmp")
        tmp.write_text(self.to_json(), encoding="utf-8")
        tmp.replace(p)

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
    for k in ("meshes", "shell_thickness", "shell_offset"):
        if not data.get(k):
            data.pop(k, None)
    for ms in [data.get("mesh"), *(data.get("meshes") or {}).values()]:
        if isinstance(ms, dict):
            for k in OPTIONAL_MESH_KEYS:
                if not ms.get(k):
                    ms.pop(k, None)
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
