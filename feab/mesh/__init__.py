"""Mesh: tet10 volume elements and the tri6 faces of the geometry surfaces.

Node order of the tet10 = CalculiX C3D10 (corners 0-3, mid-sides 01 12 20 03 13 23); tri6 = corners 0-2, mid-sides
01 12 20, oriented with the normal out of the element that owns the face; line3 on the geometry curves and the nodes of
the geometry points (edge and point selections). Meshing runs in a child process (`feab.mesh.worker`) - Gmsh never lives
in the session or in the window.

A structured mesh (setting element = "hex20") has no tets and no tris: `cells` = hex20 in the CalculiX C3D20 order, a
wedge15 (C3D15) row padded with -1 in columns 15-19; `quads` = its surface faces, quad8 (corners 0-3, mid-sides 01 12 23
30) outward, a tri6 (wedge end) padded with -1 in columns 6-7. Only analyses that run in CalculiX take it; whatever needs
tet10 calls `require_tet10`. `surface` gives the faces of either kind.
"""
from __future__ import annotations

import dataclasses as dc
import hashlib
import json
import os
import stat
import subprocess
import sys
import threading
from pathlib import Path

import numpy as np


MESH_FORMAT = 2               # part of the cache key: 2 = with the curves (line3) and the geometry points


class MeshError(RuntimeError):
    pass


# the optional arrays of a Mesh: name, shape when absent, dtype
_OPTIONAL = (("edges", (0, 3), np.int64), ("edge_id", (0,), np.int32), ("vertex_node", (0,), np.int64), ("vertex_id", (0,), np.int32),
             ("cells", (0, 20), np.int64), ("cell_part", (0,), np.int32), ("quads", (0, 8), np.int64), ("quad_face", (0,), np.int32),
             ("quad_parts", (0, 2), np.int32))


@dc.dataclass
class Mesh:
    nodes: np.ndarray            # (n, 3) float64
    tets: np.ndarray             # (m, 10) int64
    tet_part: np.ndarray         # (m,) int32 index into part_names
    part_names: list[str]
    tris: np.ndarray             # (k, 6) int64, outward
    tri_face: np.ndarray         # (k,) int32 geometry face number
    tri_parts: np.ndarray        # (k, 2) int32 part on each side (-1 = outside)
    key: str = ""
    info: dict = dc.field(default_factory=dict)    # report of the mesher (local refinement: surfaces found per selection)
    edges: np.ndarray = None     # (e, 3) int64 line3 on the geometry curves (end, end, middle); edge selections
    edge_id: np.ndarray = None   # (e,) int32 geometry curve number
    vertex_node: np.ndarray = None   # (p,) int64 node of every geometry point; point selections
    vertex_id: np.ndarray = None     # (p,) int32 geometry point number
    cells: np.ndarray = None     # (c, 20) int64 hex20 / wedge15 (padded) of a structured mesh
    cell_part: np.ndarray = None     # (c,) int32
    quads: np.ndarray = None     # (k, 8) int64 quad8 / tri6 (padded) faces of a structured mesh, outward
    quad_face: np.ndarray = None     # (k,) int32 geometry face number
    quad_parts: np.ndarray = None    # (k, 2) int32 part on each side (-1 = outside)

    def __post_init__(self):
        for k, shape, dt in _OPTIONAL:
            v = getattr(self, k)
            setattr(self, k, np.zeros(shape, dt) if v is None else np.asarray(v, dt).reshape((-1, *shape[1:])))

    @property
    def is_hex(self) -> bool:
        """A structured hex20 / wedge15 mesh (only analyses that run in CalculiX take it)."""
        return bool(len(self.cells))

    @property
    def elements(self) -> np.ndarray:
        """The volume elements: tets, or the cells of a hex mesh."""
        return self.cells if self.is_hex else self.tets

    @property
    def element_part(self) -> np.ndarray:
        return self.cell_part if self.is_hex else self.tet_part

    @property
    def surface(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(faces, geometry face numbers, parts on each side): the tri6 `tris`, or the padded quad8 / tri6 `quads` of a hex mesh."""
        return (self.quads, self.quad_face, self.quad_parts) if self.is_hex else (self.tris, self.tri_face, self.tri_parts)

    def require_tet10(self, what: str) -> None:
        """MeshError when this is a hex20 mesh: `what` works on tet10 elements only."""
        if self.is_hex:
            raise MeshError(f"{what} needs a tet10 mesh; this mesh is hex20 / wedge15 (used only by the analyses that run in "
                            "CalculiX: static, modal, nonlinear_static, nonlinear_dynamic). Mesh with element tet10 (set_mesh element=tet10, or "
                            "add_mesh and set_analysis_mesh)")

    @property
    def n_nodes(self) -> int:
        return len(self.nodes)

    def locator(self):
        """The point locator of the tet10 elements (`feab.mesh.transfer.Locator`, a KD-tree), made once per mesh object."""
        loc = self.__dict__.get("_locator")
        if loc is None:
            from feab.mesh.transfer import Locator
            loc = self.__dict__["_locator"] = Locator(self.nodes, self.tets)
        return loc

    def save(self, path: str | Path) -> None:
        hexes = {"cells": self.cells.astype(np.int32), "cell_part": self.cell_part, "quads": self.quads.astype(np.int32),
                 "quad_face": self.quad_face, "quad_parts": self.quad_parts} if self.is_hex else {}
        np.savez(path, nodes=self.nodes, tets=self.tets.astype(np.int32), tet_part=self.tet_part, tris=self.tris.astype(np.int32),
                 tri_face=self.tri_face, tri_parts=self.tri_parts, edges=self.edges.astype(np.int32), edge_id=self.edge_id,
                 vertex_node=self.vertex_node.astype(np.int32), vertex_id=self.vertex_id, **hexes,
                 meta=np.array(json.dumps({"parts": self.part_names, "key": self.key, **self.info})))

    @classmethod
    def load(cls, path: str | Path) -> "Mesh":
        with NpzArrays(path) as z:
            meta = json.loads(str(z["meta"]))
            m = cls(nodes=z["nodes"].astype(np.float64), tets=z["tets"].astype(np.int64), tet_part=z["tet_part"].astype(np.int32),
                    part_names=list(meta["parts"]), tris=z["tris"].astype(np.int64), tri_face=z["tri_face"].astype(np.int32),
                    tri_parts=z["tri_parts"].astype(np.int32), key=meta.get("key", ""),
                    info={k: v for k, v in meta.items() if k not in ("parts", "key")},
                    **{k: z[k] for k, _, _ in _OPTIONAL if k in z})
        m.check()
        return m

    def check(self) -> None:
        n = len(self.nodes)
        if self.nodes.ndim != 2 or self.nodes.shape[1] != 3 or not np.isfinite(self.nodes).all():
            raise MeshError("mesh: bad node coordinates")
        for name, a, w in (("tets", self.tets, 10), ("tris", self.tris, 6), ("edges", self.edges, 3)):
            if a.ndim != 2 or a.shape[1] != w or (a.size and (a.min() < 0 or a.max() >= n)):
                raise MeshError(f"mesh: bad {name}")
        if len(self.tet_part) != len(self.tets) or (len(self.tet_part) and self.tet_part.max() >= len(self.part_names)):
            raise MeshError("mesh: bad part numbers")
        for name, a, w in (("cells", self.cells, 15), ("quads", self.quads, 6)):
            if a.size and (a[:, :w].min() < 0 or a.max() >= n or a.min() < -1):
                raise MeshError(f"mesh: bad {name}")
        if len(self.cell_part) != len(self.cells) or len(self.quad_face) != len(self.quads):
            raise MeshError("mesh: bad part numbers")

    def part_index(self, name: str) -> int:
        try:
            return self.part_names.index(name)
        except ValueError:
            raise MeshError(f"unknown part {name!r} (parts: {', '.join(self.part_names)})") from None

    def summary(self) -> dict:
        face_id = self.surface[1]
        out = {"nodes": int(len(self.nodes)), "elements": int(len(self.elements)), "parts": list(self.part_names),
               "faces": int(len(np.unique(face_id))) if len(face_id) else 0}
        if self.is_hex:
            nw = int((self.cells[:, 15] < 0).sum())
            out.update(element="hex20", hex20=int(len(self.cells)) - nw, wedge15=nw)
        elif not len(self.tets):                           # surface parts: the tri6 faces are the shell elements
            out["shell_elements"] = int(len(self.tris))
        ref = self.info.get("refinement") or {}
        if ref.get("spheres") or ref.get("face_sizes") or ref.get("finer_faces"):
            out["refinement"] = ref
        if self.notes:
            out["warnings"] = self.notes
        return out

    @property
    def notes(self) -> list[str]:
        """What the mesher changed by itself to get a usable mesh: smaller elements than asked for on the faces where the
        surface mesh crossed itself (there was no volume mesh with the given size), and straight edges of the elements that
        their curved edges would fold (`feab.mesh.quality.straighten`)."""
        finer = (self.info.get("refinement") or {}).get("finer_faces") or {}
        faces = ", ".join(f"{f} ({h:g} mm)" for f, h in finer.items())
        out = [f"the elements were too large for some faces, the mesher made them smaller there: {faces}"] if faces else []
        if n := int(self.info.get("straightened") or 0):
            out.append(f"the edges of {n} elements on small roundings were made straight, curved they would fold")
        return out

    def interface_faces(self, ia: int, ib: int) -> np.ndarray:
        """(k, 6) tri6 faces shared by an element of part ia and an element of part ib, the normal out of ia. Found from the
        element faces, so the interface need not be among the geometry surfaces `tris` (`interface_tri_ids` is)."""
        from feab.mesh.transfer import FACES6, TET_FACES, TET_OPPOSITE, face_keys
        n = len(self.nodes)
        TA, TB = self.tets[self.tet_part == ia], self.tets[self.tet_part == ib]
        if not len(TA) or not len(TB):
            return np.zeros((0, 6), np.int64)
        on = np.zeros(n, bool)                                   # elements at the common nodes only: the faces are theirs
        on[TA] = True
        common = np.zeros(n, bool)
        common[TB[on[TB].any(axis=1)]] = True
        common &= on
        TA, TB = TA[common[TA].any(axis=1)], TB[common[TB].any(axis=1)]
        fa = TA[:, FACES6].reshape(-1, 6)
        hit = np.isin(face_keys(fa, n), face_keys(TB[:, TET_FACES].reshape(-1, 3), n))
        tris, opp = fa[hit], TA[:, TET_OPPOSITE].reshape(-1)[hit]
        x = self.nodes
        nrm = np.cross(x[tris[:, 1]] - x[tris[:, 0]], x[tris[:, 2]] - x[tris[:, 0]])
        flip = np.einsum("ij,ij->i", nrm, x[opp] - x[tris[:, 0]]) > 0
        tris[flip] = tris[flip][:, [0, 2, 1, 5, 4, 3]]
        return tris

    def interface_tri_ids(self, ia: int, ib: int) -> np.ndarray:
        """Indices into `tris` of the geometry surfaces between parts ia and ib (one tri per interface face)."""
        tp = self.tri_parts
        return np.nonzero(((tp[:, 0] == ia) & (tp[:, 1] == ib)) | ((tp[:, 0] == ib) & (tp[:, 1] == ia)))[0]


_STEP_DIGESTS: dict[str, tuple[int, int, bytes]] = {}      # path -> (mtime_ns, size, sha256 of the file)


def _step_digest(path: Path) -> bytes:
    """SHA-256 of a STEP file, read again only when its modification time or size changed. Only a regular file is read
    (OSError else: a device such as /dev/zero would never end), in blocks."""
    st = path.stat()
    if not stat.S_ISREG(st.st_mode):
        raise OSError(f"{path} is not a regular file")
    hit = _STEP_DIGESTS.get(str(path))
    if hit is not None and hit[:2] == (st.st_mtime_ns, st.st_size):
        return hit[2]
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    d = h.digest()
    _STEP_DIGESTS[str(path)] = (st.st_mtime_ns, st.st_size, d)
    return d


def _placeless(geometry: dict) -> dict:
    """A geometry without the place of its file (its content goes into the key separately); the file type stays. Without what does
    not change the shape: how smooth it is drawn, and the settings of the reading that are off (as before they existed)."""
    plain = {"min_feature": 0, "numbering": 1}
    g = {k: v for k, v in geometry.items() if k != "display_quality" and (k not in plain or v != plain[k])}
    if g.get("kind") in ("step", "mesh"):
        g["path"] = Path(g["path"]).suffix.lower()
    return g


def same_shape(a: dict, b: dict) -> bool:
    """Two geometries that differ at most in how they are drawn: the same mesh, the same results."""
    return {**_placeless(a), "path": a.get("path")} == {**_placeless(b), "path": b.get("path")}


def mesh_key(geometry: dict, settings: dict, base: Path) -> str:
    """Key of a mesh: the geometry, the mesh settings and, for a file, its content and file type - not where it lies, so a
    project moved with its STEP file (another folder or computer, `pack_project`) keeps the keys of its meshes and results."""
    g = _placeless(geometry)
    s = settings
    if isinstance(s.get("geometry"), dict):              # the own geometry of a named mesh, also in its settings
        s = {**s, "geometry": _placeless(s["geometry"])}
    h = hashlib.sha256(json.dumps({"g": g, "s": s, "format": MESH_FORMAT}, sort_keys=True).encode())
    if geometry.get("kind") in ("step", "mesh"):
        h.update(_step_digest(base / geometry["path"]))
    return h.hexdigest()[:20]


# The argv of gmsh.initialize in the children. GmshInitialize looks for "-noenv" in every entry, argv[0] too: without it
# Gmsh rewrites PATH (cut to about 256 characters) and PYTHONPATH of the process. Its option parser starts at argv[1] and
# would only warn about "-noenv" there, so it stays first. PETSc, which Gmsh starts, skips argv[0] and takes
# "-skip_petscrc" after it: it reads no option file (./petscrc, ./.petscrc, ~/.petscrc), which could name any file
# (-options_file) or write files (-info). Gmsh logs one warning for the option it does not know (SKIP_LOG).
GMSH_ARGV = ["-noenv", "-skip_petscrc"]
KILLED = -9             # exit code on Linux: ended by the system, which does it when the memory is full (or by `cancel_meshing`)
CRASHED = 70            # exit code of the mesher: Gmsh read outside its memory (nothing can be done in that process any more)
SKIP_LOG = "unknown option '-skip_petscrc'"

_RUNNING: dict[subprocess.Popen, Path] = {}             # mesher children now running -> their work folder
_RUNNING_LOCK = threading.Lock()
_KILLED: set[int] = set()                               # pids of children that `cancel_meshing` ended


def cancel_meshing(under: str | Path | None = None) -> int:
    """Kill the mesher children that run now (only those with a work folder inside `under`, when given): the `generate`
    call of each ends with MeshError "meshing cancelled". Returns how many were killed. Safe to call from any thread."""
    root = Path(under).resolve() if under is not None else None
    with _RUNNING_LOCK:
        hit = [p for p, wd in _RUNNING.items() if root is None or root == wd or root in wd.parents]
        _KILLED.update(p.pid for p in hit)
    for p in hit:
        try:
            p.kill()
        except OSError:
            pass
    return len(hit)


def child_env(**extra: str) -> dict[str, str]:
    """The environment of a Python child of the program (`python -P ...`; -P: the current folder is not put on its path):
    the folder of the package first on its path, then only the absolute entries of PYTHONPATH (an empty or relative entry
    such as '.' means the current folder, where a file of a project could lie and be imported in place of a module). A
    parent that ignores the PYTHON* variables (-E, -I) gives none of them to the child, and one without the user
    site-packages (-s, -I) starts the child without them as well (PYTHONNOUSERSITE). Its output is UTF-8 (the names of the
    parts in a message), not the code page of Windows."""
    root = str(Path(__file__).resolve().parents[2])
    env = dict(os.environ)
    inherited = env.get("PYTHONPATH", "")
    if sys.flags.ignore_environment:
        env = {k: v for k, v in env.items() if not k.upper().startswith("PYTHON")}
        inherited = ""
    env["PYTHONPATH"] = os.pathsep.join([root, *(x for x in inherited.split(os.pathsep) if x.strip() and os.path.isabs(x))])
    if sys.flags.no_user_site:
        env["PYTHONNOUSERSITE"] = "1"
    for k in PATH_VARIABLES:                            # the child works in another folder: relative paths as meant here
        if env.get(k, "").strip() and not os.path.isabs(env[k].strip()):
            env[k] = os.path.abspath(env[k].strip())
    env.update({"PYTHONIOENCODING": "utf-8", **extra})
    return env


# variables that name a file or folder: made absolute for a child (`child_env`), which works in the work folder
PATH_VARIABLES = ("FEAB_CCX", "FEAB_ABAQUS", "FEAB_MYSTRAN", "FEAB_CCX_WORKDIR", "NUMBA_CACHE_DIR")


class NpzArrays:
    """The arrays of an .npz file by name, read when asked (as np.load, without pickles). numpy 1.x looks every name up
    in lists, so a file of many arrays takes a time that grows with their square; here a dict."""

    def __init__(self, path: str | Path):
        import zipfile
        self._zip = zipfile.ZipFile(path)
        self._names: dict[str, str] = {}
        for n in self._zip.namelist():
            self._names.setdefault(n[:-4] if n.endswith(".npy") else n, n)
        self.files = list(self._names)

    def __contains__(self, key: object) -> bool:
        return key in self._names

    def __getitem__(self, key: str) -> np.ndarray:
        with self._zip.open(self._names[key]) as fh:
            return np.lib.format.read_array(fh, allow_pickle=False)

    def __iter__(self):
        return iter(self.files)

    def close(self) -> None:
        self._zip.close()

    def __enter__(self) -> "NpzArrays":
        return self

    def __exit__(self, *exc) -> None:
        self.close()


def run_child(module: str, job: Path, workdir: Path, log: Path, cancel=None, cancelled: str = "meshing cancelled") -> int:
    """Run `python -m module job` with its output in `log` and return the exit code. A `cancel` callable that returns True,
    or `cancel_meshing` from another thread, ends it with MeshError(`cancelled`). The child works in `workdir`, a folder of
    the program: Gmsh starts PETSc, and PETSc reads the option files `petscrc` and `.petscrc` of the current folder
    (`-options_file` could name any file, `-info` writes files), so the child must not start in the folder of a project
    or in the folder of a downloaded file (and it tells PETSc to skip them, GMSH_ARGV). The paths in the job are
    absolute."""
    if cancel is not None and cancel():                     # cancelled before the start: a fast child would finish before
        raise MeshError(cancelled)                          # the first check of the loop (0.2 s)
    flags = 0x08000000 if os.name == "nt" else 0            # CREATE_NO_WINDOW
    with open(log, "w", encoding="utf-8") as lf:
        wd = workdir.resolve()
        p = subprocess.Popen([sys.executable, "-P", "-m", module, str(Path(job).resolve())], stdout=lf,
                             stderr=subprocess.STDOUT, env=child_env(), cwd=wd, creationflags=flags)
        with _RUNNING_LOCK:
            _RUNNING[p] = wd
        try:
            while True:
                try:
                    rc = p.wait(timeout=0.2)
                    break
                except subprocess.TimeoutExpired:
                    if cancel is not None and cancel():
                        p.kill()
                        p.wait()
                        raise MeshError(cancelled) from None
        finally:
            with _RUNNING_LOCK:
                _RUNNING.pop(p, None)
                killed = p.pid in _KILLED
                _KILLED.discard(p.pid)
    if killed:
        raise MeshError(cancelled)
    return rc


def resolved_geometry(geometry: dict, base: Path) -> dict:
    """A copy of the geometry with the STEP path made absolute (MeshError when the file is missing)."""
    g = dict(geometry)
    if g.get("kind") in ("step", "mesh"):
        from feab.model.project import remote_path
        if remote_path(g["path"]):
            raise MeshError(f"a network (UNC) or device path is not read: {g['path']}")
        p = (base / g["path"]).resolve()
        if not p.is_file():
            raise MeshError(f"{'STEP' if g['kind'] == 'step' else 'mesh'} file not found: {p}")
        g["path"] = str(p)
    return g


def crashed(rc: int) -> bool:
    """The exit code of a child that Gmsh brought down: a signal (Linux), an exception code of Windows (0xC0000005) or the
    code of the mesher after an access violation."""
    return rc < 0 or rc > 255 or rc == CRASHED


def child_failed(log: Path, rc: int, what: str) -> MeshError:
    """The error of a failed child: the reason it gives for the user ("reason: ..."), else the message of its Python exception
    without the traceback, else the last lines of its log."""
    lines = log.read_text(encoding="utf-8", errors="replace").strip().splitlines() if log.is_file() else []
    lines = [x for x in lines if SKIP_LOG not in x and not x.startswith("stage: ")]
    reasons = [x.removeprefix("reason: ") for x in lines if x.startswith("reason: ")]
    trace = max((i for i, x in enumerate(lines) if x.startswith("Traceback ")), default=-1)
    if reasons:
        text = reasons[-1]
    elif rc == KILLED:
        text = "the computer ran out of memory and the system ended Gmsh; set a larger element size"
    elif crashed(rc):
        text = f"Gmsh crashed (exit code {rc if rc < 256 else hex(rc)}); set another element size or repair the geometry in the CAD program"
    elif trace >= 0:                                        # Gmsh may write its own lines after the exception
        text = next((x for x in lines[trace + 1:] if x.strip() and not x.startswith(" ")), f"exit code {rc}")
    else:
        text = " | ".join(lines[-5:]) or f"exit code {rc}"
    return MeshError(f"{what} failed: {text}")


def generate(geometry: dict, settings: dict, base: Path, workdir: Path) -> Mesh:
    """Mesh in a child process; `base` = folder of the project file (relative STEP paths).
    `cancel_meshing` stops it from another thread."""
    workdir = Path(workdir).resolve()                       # the child works there (`run_child`): its paths are absolute
    workdir.mkdir(parents=True, exist_ok=True)
    g = resolved_geometry(geometry, base)
    job = workdir / "mesh_job.json"
    out = workdir / "mesh.npz"
    log = workdir / "mesh.log"
    out.unlink(missing_ok=True)
    todo = {"geometry": g, "settings": settings, "out": str(out)}
    job.write_text(json.dumps(todo), encoding="utf-8")
    rc = run_child("feab.mesh.worker", job, workdir, log)
    if crashed(rc) and rc != KILLED and settings.get("algorithm", 10) != 1 and settings.get("element", "tet10") != "hex20":
        out.unlink(missing_ok=True)                         # HXT can bring the process down: Delaunay in a new one
        job.write_text(json.dumps({**todo, "settings": {**settings, "algorithm": 1}}), encoding="utf-8")
        rc = run_child("feab.mesh.worker", job, workdir, log)
    if rc != 0 or not out.is_file():
        raise child_failed(log, rc, "meshing")
    m = Mesh.load(out)
    if settings.get("cracks"):
        from feab.mesh.crack import open_cracks
        m = open_cracks(m, settings["cracks"])
    m.key = mesh_key(geometry, settings, base)
    return m
