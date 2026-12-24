"""Structured tet10 meshes of a box without Gmsh (fast tests). Face numbers: 1 x=0, 2 x=Lx, 3 y=0, 4 y=Ly, 5 z=0, 6 z=Lz.
Curve numbers: 4 a + k + 1 for the edge along axis a (0 x, 1 y, 2 z) at the k-th corner (0, 0), (L, 0), (0, L), (L, L) of
the two other axes in their order; point numbers 1 + i + 2 j + 4 k for the corner (i Lx, j Ly, k Lz)."""
from __future__ import annotations

import subprocess
import sys

import numpy as np

from feab.mesh import Mesh
from feab.mesh.transfer import FACES6
from feab.mesh.worker import TET_FACES, orient

# 6 tetrahedra of a cube (Kuhn split along the diagonal 0-6), corners in the usual hex order
_HEX = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]])
_KUHN = np.array([[0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 7, 4, 6], [0, 4, 5, 6], [0, 5, 1, 6]])
_EDGES = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]


def box_mesh(L=(1.0, 1.0, 1.0), n=(2, 2, 2), part="Box") -> Mesh:
    L, n = np.asarray(L, float), np.asarray(n, int)
    g = 2 * n + 1                                            # grid of corner + mid-side points (every point of a doubled grid)
    idx = np.arange(np.prod(g)).reshape(g)
    pts = np.stack(np.meshgrid(*[np.linspace(0, L[i], g[i]) for i in range(3)], indexing="ij"), -1).reshape(-1, 3)
    tets = []
    for i in range(n[0]):
        for j in range(n[1]):
            for k in range(n[2]):
                c = np.array([2 * i, 2 * j, 2 * k])
                for t in _KUHN:
                    corners = c + 2 * _HEX[t]
                    nodes = [idx[tuple(p)] for p in corners]
                    for a, b in _EDGES:
                        nodes.append(idx[tuple((corners[a] + corners[b]) // 2)])
                    tets.append(nodes)
    tets = np.array(tets, np.int64)
    X = pts[tets]
    det = np.einsum("ij,ij->i", np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), X[:, 3] - X[:, 0])
    neg = det < 0                                            # make every tet positive: swap corners 1, 2 and their mid-sides
    tets[neg] = tets[neg][:, [0, 2, 1, 3, 6, 5, 4, 7, 9, 8]]
    used = np.unique(tets)
    new = np.full(len(pts), -1, np.int64)
    new[used] = np.arange(len(used))
    pts, tets = pts[used], new[tets]
    # outer faces: tet faces that occur once
    mids = {(0, 1): 4, (1, 2): 5, (0, 2): 6, (0, 3): 7, (1, 3): 8, (2, 3): 9}
    faces6 = []
    for f in TET_FACES:
        a, b, c = f
        faces6.append([a, b, c, mids[tuple(sorted((a, b)))], mids[tuple(sorted((b, c)))], mids[tuple(sorted((a, c)))]])
    tf = tets[:, np.array(faces6)].reshape(-1, 6)
    key = np.sort(tf[:, :3], axis=1)
    _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    tris = tf[cnt[inv.ravel()] == 1]
    tet_part = np.zeros(len(tets), np.int32)
    tris, tri_parts = orient(pts, tets, tet_part, tris)
    cen = pts[tris[:, :3]].mean(axis=1)
    face = np.zeros(len(tris), np.int32)
    for ax in range(3):
        face[np.isclose(cen[:, ax], 0)] = 2 * ax + 1
        face[np.isclose(cen[:, ax], L[ax])] = 2 * ax + 2
    edges, edge_id = [], []
    for a in range(3):
        b, c = [x for x in range(3) if x != a]
        for k, (vb, vc) in enumerate(((0, 0), (1, 0), (0, 1), (1, 1))):
            on = np.isclose(pts[:, b], vb * L[b]) & np.isclose(pts[:, c], vc * L[c])
            idx = np.nonzero(on)[0]
            idx = idx[np.argsort(pts[idx, a])]
            for e in range(0, len(idx) - 2, 2):
                edges.append([idx[e], idx[e + 2], idx[e + 1]])
                edge_id.append(4 * a + k + 1)
    vtx, vtx_id = [], []
    for k in range(2):
        for j in range(2):
            for i in range(2):
                corner = np.array([i, j, k]) * L
                vtx.append(int(np.argmin(np.linalg.norm(pts - corner, axis=1))))
                vtx_id.append(1 + i + 2 * j + 4 * k)
    m = Mesh(pts, tets, tet_part, [part], tris, face, tri_parts, key=f"box{tuple(L)}{tuple(n)}",
             edges=np.array(edges), edge_id=np.array(edge_id), vertex_node=np.array(vtx), vertex_id=np.array(vtx_id))
    m.check()
    return m


def carve(m: Mesh, keep, part_of, names, key) -> Mesh:
    """The tets `keep` of m as a mesh of their own: nodes renumbered, part_of(tet centres) -> part index (names), the
    outer faces found again (face number 1)."""
    tets = m.tets[keep]
    used = np.unique(tets)
    new = np.full(len(m.nodes), -1, np.int64)
    new[used] = np.arange(len(used))
    nodes, tets = m.nodes[used], new[tets]
    part = part_of(nodes[tets[:, :4]].mean(axis=1)).astype(np.int32)
    f6 = np.array([[a, b, c, *FACES6[k, 3:]] for k, (a, b, c) in enumerate(TET_FACES)])
    tf = tets[:, f6].reshape(-1, 6)
    _, inv, cnt = np.unique(np.sort(tf[:, :3], axis=1), axis=0, return_inverse=True, return_counts=True)
    tris = tf[cnt[inv.ravel()] == 1]
    tris, tri_parts = orient(nodes, tets, part, tris)
    mesh = Mesh(nodes, tets, part, names, tris, np.ones(len(tris), np.int32), tri_parts, key=key)
    mesh.check()
    return mesh


# ------------------------------------------------------------------------------------------------ projects and sessions
SYM = [{"kind": "displacement", "selection": "F1", "ux": 0}, {"kind": "displacement", "selection": "F3", "uy": 0},
       {"kind": "displacement", "selection": "F5", "uz": 0}]                 # the symmetry planes x, y, z = 0 of box_mesh


def face_project(material: dict, type_="static", supports=(), cases=None, settings=None, name="A", faces=range(1, 7)):
    """Project of one material (name Steel unless given) and one analysis for box_mesh: selections F<i> = face i,
    supports [feature dicts], cases {name: [load dicts]}."""
    import json
    from feab.model import Analysis, LoadCase, Project, Selection, load_feature
    p = Project.from_json(json.dumps({"materials": [{"name": "Steel", **material}]}))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in faces]
    p.analyses = [Analysis(name=name, type=type_, supports=[load_feature(s) for s in supports],
                           cases=[LoadCase(name=n, loads=[load_feature(x) for x in ls]) for n, ls in (cases or {}).items()],
                           settings=dict(settings or {}))]
    return p


def solve_first(mod, p, mesh, inputs=None):
    """The first analysis of p solved by the analysis module mod (no session)."""
    from feab.discrete import build
    a = p.analyses[0]
    return mod.solve(build(p, mesh, a, mod.PHYSICS, inputs, {**mod.SETTINGS, **a.settings}))


def use_mesh(s, mesh, name="default"):
    """Put a ready mesh into the cache of the session s as its mesh `name` (no Gmsh)."""
    mesh.key = s._mesh_key(name)
    s._meshes[name] = mesh
    return mesh


def box_session(workdir, L, n=(2, 2, 2), *, faces=range(1, 7), mesh=None, **material):
    """In-process session of the box L with one material (name Steel unless given), selections F<i> = face i and
    box_mesh(L, n) (or `mesh`) as its mesh."""
    from feab.app import Session
    s = Session(workdir=workdir, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, *L]])
    s.run("add_material", **{"name": "Steel", **material})
    for i in faces:
        s.run("add_selection", name=f"F{i}", faces=[i])
    use_mesh(s, box_mesh(L, n) if mesh is None else mesh)
    return s


OCC_SCRIPT = """
import sys, math, gmsh
gmsh.initialize(["-noenv"], readConfigFiles=False)
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
exec(sys.argv[2])
occ.synchronize()
gmsh.write(sys.argv[1])
gmsh.finalize()
"""


def occ_step(path, code: str):
    """A STEP file written by Gmsh in a child process from OCC code (`occ` = gmsh.model.occ, math imported)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, "-c", OCC_SCRIPT, str(path), code], check=True, capture_output=True)
    return path


# ------------------------------------------------------------------------------------------------ frames
FRAME_E, FRAME_NU, FRAME_RHO, FRAME_ALPHA = 210000.0, 0.3, 7.85e-9, 12e-6


def two_blocks(lower=(2, 2, 2), upper=(3, 3, 2), size=(10.0, 10.0, 10.0), names=("Lower", "Upper")):
    """Two boxes (cubes 10 mm), meshed apart (no shared node): Lower z 0..h (faces 1-6), Upper z h..2 h (faces 7-12,
    finer)."""
    a, b = box_mesh(size, lower, names[0]), box_mesh(size, upper, names[1])
    off = len(a.nodes)
    m = Mesh(np.vstack([a.nodes, b.nodes + [0, 0, size[2]]]), np.vstack([a.tets, b.tets + off]),
             np.concatenate([a.tet_part, b.tet_part + 1]), list(names), np.vstack([a.tris, b.tris + off]),
             np.concatenate([a.tri_face, b.tri_face + 6]), np.vstack([a.tri_parts, np.where(b.tri_parts >= 0, b.tri_parts + 1, -1)]),
             key="two blocks")
    m.check()
    return m


def frame_project(nodes: dict, sections: dict, members: list, *, shear=True, arc_angle=2.0):
    """Project with one steel material and a frame: nodes {name: xyz}, sections {name: {profile | shape, dims, override}},
    members [{name, start, end, section, ...}]."""
    from feab.model import Frame, Material, Project, load
    p = Project(materials=[Material("Steel", FRAME_E, FRAME_NU, FRAME_RHO, FRAME_ALPHA)])
    p.frame = load(Frame, {"nodes": [{"name": k, "xyz": v} for k, v in nodes.items()],
                           "sections": [{"name": k, "material": "Steel", **v} for k, v in sections.items()],
                           "members": members, "shear": shear, "arc_angle": arc_angle}, "frame")
    return p


def frame_solve(p, type_: str, supports: list, cases: dict | None = None, **settings):
    """Solve a frame analysis type directly (no session): supports = frame_support fields, cases {name: [load dicts]}."""
    from feab.analyses import TYPES
    from feab.model import Analysis, LoadCase, load_feature
    a = Analysis(name="A", type=type_, supports=[load_feature({"kind": "frame_support", **s}) for s in supports],
                 cases=[LoadCase(n, [load_feature(ld) for ld in lds]) for n, lds in (cases or {}).items()])
    mod = TYPES[type_]
    return mod.solve_project(p, a, {**mod.SETTINGS, **{k: float(v) for k, v in settings.items()}}, {})


def arc_cantilever(R: float, theta: float, *, Fr: float = 0.0, Ft: float = 0.0, M: float = 0.0, E: float, I: float,
                   A: float | None = None, A_s: float | None = None, nu: float = 0.3, n: int = 64) -> dict:
    """Reference for tests: circular arc of radius R and angle theta, clamped at angle 0 (point (R, 0)), anticlockwise; at
    the free end F_r (radially out), F_t (towards increasing angle), M. Castigliano with bending, the axial term with A and
    the shear term with A_s (G = E / 2 (1 + nu)); Gauss quadrature (exact for the trigonometric integrand). Returns u_r,
    u_t, rot and the global ux, uy (centre at the origin)."""
    gx, gw = np.polynomial.legendre.leggauss(n)
    phi = 0.5 * theta * (gx + 1)
    w = gw * 0.5 * theta * R
    rx, ry = R * (np.cos(theta) - np.cos(phi)), R * (np.sin(theta) - np.sin(phi))
    t, nrm = np.array([-np.sin(phi), np.cos(phi)]), np.array([np.cos(phi), np.sin(phi)])
    m, ax, sh = [], [], []
    for F in (np.array([np.cos(theta), np.sin(theta)]), np.array([-np.sin(theta), np.cos(theta)])):
        m.append(rx * F[1] - ry * F[0])
        ax.append(F @ t)
        sh.append(F @ nrm)
    m, ax, sh = np.array(m + [np.ones_like(phi)]), np.array(ax + [0 * phi]), np.array(sh + [0 * phi])
    C = (m * w) @ m.T / (E * I)
    if A:
        C += (ax * w) @ ax.T / (E * A)
    if A_s:
        C += (sh * w) @ sh.T / (E / (2 * (1 + nu)) * A_s)
    ur, ut, rot = C @ np.array([Fr, Ft, M])
    c, s = np.cos(theta), np.sin(theta)
    return {"u_r": ur, "u_t": ut, "rot": rot, "ux": ur * c - ut * s, "uy": ur * s + ut * c}
