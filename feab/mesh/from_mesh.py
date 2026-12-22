"""A solid made from a mesh file: STL (a closed triangulated surface) or a volume mesh (Gmsh .msh, Nastran .bdf / .nas,
I-DEAS .unv, VTK .vtk, Abaqus / CalculiX .inp with C3D4 / C3D10 elements).

The boundary of the mesh (the triangles that belong to one tetrahedron only, or the STL triangles) becomes a discrete
surface; Gmsh splits it into faces where the angle between neighbouring triangles exceeds the feature angle
(`classifySurfaces`), makes a geometry of those faces (`createGeometry`) and one volume inside them. From there the
geometry is meshed like a STEP model (tet10 at the mesh size, faces to pick, refinement), so an imported mesh is MESHED
AGAIN: the faces and the shape come from the file, the elements are new. One closed surface = one solid part.

Runs inside the Gmsh child process (`worker.import_geometry`, the preview the same).

A file from elsewhere is never handed to Gmsh as it is (`mergeable`): `gmsh.merge` picks its reader by the exact file
extension and, for .msh and every unknown extension, by the first line - and a file it does not recognise is parsed as a
.geo SCRIPT, whose `SystemCall` starts programs; `merge` also runs a script `<file>.opt` beside the file. So only the
known extensions, a .msh must begin with its header, and Gmsh reads a copy of the file, alone in a private temporary
folder and with its extension in lower case."""
from __future__ import annotations

import contextlib
import math
import os
import re
import shutil
import tempfile

import numpy as np

from feab.mesh.transfer import face_keys
from feab.model.project import MESH_FORMATS

FORMATS = MESH_FORMATS
MSH_HEADERS = (b"$MeshFormat", b"$NOD", b"$NOE")      # the first line of a Gmsh mesh file (MSH 2 / 4, MSH 1)
TET_FACES = np.array([[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]])     # outward faces of a tetrahedron (corner nodes)


def mesh_file_problem(path: str) -> str:
    """Why `path` is not a mesh file FEAB gives to Gmsh ('' = it is): an extension outside FORMATS, or a .msh that does not
    begin with the header of a Gmsh mesh (Gmsh would run it as a script)."""
    ext = os.path.splitext(path)[1].lower()
    if ext not in FORMATS:
        return f"{path}: a mesh file must be {', '.join(FORMATS)}, not {ext or 'without extension'!r}"
    if ext == ".msh":
        try:
            with open(path, "rb") as fh:
                head = fh.read(16)
        except OSError as e:
            return f"{path}: {e.strerror or e}"
        if not head.startswith(MSH_HEADERS):
            return (f"{path}: not a Gmsh mesh file (the first line must be $MeshFormat, or $NOD / $NOE of MSH 1); FEAB does "
                    "not run Gmsh scripts")
    return ""


@contextlib.contextmanager
def mergeable(path: str):
    """The path to give `gmsh.merge` for the mesh file `path` (ValueError when it is not one, see `mesh_file_problem`): a
    copy with the extension in lower case, alone in a private temporary folder. Never the file itself: `gmsh.merge(x)` also
    runs the Gmsh script `x.opt` when one lies beside x (readConfigFiles=False does not stop that). The copy is checked
    again: the file could change between the first check and the copy, and Gmsh reads the copy."""
    bad = mesh_file_problem(path)
    if bad:
        raise ValueError(bad)
    ext = os.path.splitext(path)[1]
    tmp = tempfile.mkdtemp(prefix="feab_mesh_")
    try:
        copy = os.path.join(tmp, "mesh" + ext.lower())
        shutil.copyfile(path, copy)
        bad = mesh_file_problem(copy)
        if bad:
            raise ValueError(bad.replace(copy, str(path)))
        yield copy
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def read_inp(path: str) -> tuple[np.ndarray, np.ndarray]:
    """Nodes (n, 3) and the corner nodes (m, 4) of the C3D4 / C3D10 elements of an Abaqus / CalculiX input file (node ids
    renumbered from 0; continuation lines of long element records are joined)."""
    ids, xyz, elems = [], [], []
    mode, numbers = "", []
    with open(path, encoding="utf-8", errors="replace") as fh:          # line by line: no copy of the whole file
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("**"):
                continue
            if line.startswith("*"):
                up = line.upper()
                mode = "node" if up.startswith("*NODE") and "OUTPUT" not in up and "PRINT" not in up else \
                    "elem" if up.startswith("*ELEMENT") and re.search(r"TYPE\s*=\s*C3D(4|10)", up) else ""
                numbers = []
                continue
            vals = [v for v in line.replace(",", " ").split()]
            if mode == "node":
                ids.append(int(vals[0]))
                xyz.append([float(v) for v in vals[1:4]])
            elif mode == "elem":
                numbers += [int(v) for v in vals]
                if len(numbers) >= 5 and (len(numbers) in (5, 11) or not raw.rstrip().endswith(",")):
                    elems.append(numbers[1:5])
                    numbers = []
    if not xyz or not elems:
        raise ValueError(f"{path}: no *NODE or no C3D4 / C3D10 *ELEMENT")
    ids_a, el = np.asarray(ids, np.int64), np.asarray(elems, np.int64)
    order = np.argsort(ids_a)
    pos = np.minimum(np.searchsorted(ids_a[order], el), len(ids_a) - 1)
    if not np.array_equal(ids_a[order][pos], el):
        raise ValueError(f"{path}: an element names a node that is not in *NODE")
    return np.asarray(xyz, float), order[pos]


def boundary(tets: np.ndarray) -> np.ndarray:
    """The faces (k, 3) of the tetrahedra (corner nodes) that belong to one element only: the boundary of the mesh."""
    f = tets[:, TET_FACES].reshape(-1, 3)
    if not len(f):
        return f
    n = int(f.max()) + 1
    if f.min() < 0 or n ** 3 >= 2 ** 63:                     # no int64 key: unique rows (slower)
        _, inv, cnt = np.unique(np.sort(f, axis=1), axis=0, return_inverse=True, return_counts=True)
        return f[cnt[inv.ravel()] == 1]
    key = face_keys(f, n)                                    # one int64 per face, corner order ignored
    order = np.argsort(key)
    ks = key[order]
    same = ks[1:] == ks[:-1]
    single = np.ones(len(ks), bool)
    single[1:] &= ~same
    single[:-1] &= ~same
    once = np.empty(len(ks), bool)
    once[order] = single
    return f[once]


def surface_of(gmsh, path: str) -> tuple[np.ndarray, np.ndarray]:
    """Nodes and the linear boundary triangles of a mesh file (the volume elements' boundary, else its triangles)."""
    if path.lower().endswith(".inp"):
        xyz, tets = read_inp(path)
        return xyz, boundary(tets)
    with mergeable(path) as p:
        gmsh.merge(p)
    tags, x, _ = gmsh.model.mesh.getNodes()
    lut = np.full(int(tags.max()) + 1, -1, np.int64)
    lut[tags.astype(np.int64)] = np.arange(len(tags))
    xyz = x.reshape(-1, 3)
    corners = {4: 4, 11: 4, 2: 3, 9: 3}                      # tet4, tet10, tri3, tri6 -> corner nodes
    tets, tris = [], []
    for dim, into in ((3, tets), (2, tris)):
        for ty, conn in zip(*gmsh.model.mesh.getElements(dim)[::2]):
            if ty in corners:
                n = gmsh.model.mesh.getElementProperties(ty)[3]
                into.append(lut[np.asarray(conn, np.int64).reshape(-1, n)[:, :corners[ty]]])
    gmsh.clear()
    if tets:
        return xyz, boundary(np.concatenate(tets))
    if tris:
        return xyz, np.concatenate(tris)
    raise ValueError(f"{path}: no tetrahedra and no triangles")


def solid_from_mesh(gmsh, path: str, feature_angle: float = 40.0) -> None:
    """The solid of a mesh file in the current Gmsh model (see the module text)."""
    xyz, tris = surface_of(gmsh, path)
    used = np.unique(tris)
    new = np.full(len(xyz), -1, np.int64)
    new[used] = np.arange(len(used))
    gmsh.model.add("feab")
    s = gmsh.model.addDiscreteEntity(2)
    gmsh.model.mesh.addNodes(2, s, list(range(1, len(used) + 1)), xyz[used].ravel().tolist())
    gmsh.model.mesh.addElementsByType(s, 2, [], (new[tris] + 1).ravel().tolist())
    gmsh.model.mesh.classifySurfaces(math.radians(feature_angle), True, False, math.pi)   # whole faces, not patches
    gmsh.model.mesh.createGeometry()
    surfs = [t for _, t in gmsh.model.getEntities(2)]
    gmsh.model.geo.addVolume([gmsh.model.geo.addSurfaceLoop(surfs)])
    gmsh.model.geo.synchronize()
