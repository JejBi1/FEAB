"""Structured tet10 meshes of a box without Gmsh (fast tests). Face numbers: 1 x=0, 2 x=Lx, 3 y=0, 4 y=Ly, 5 z=0, 6 z=Lz."""
from __future__ import annotations

import numpy as np

from feab.mesh import Mesh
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
    m = Mesh(pts, tets, tet_part, [part], tris, face, tri_parts, key=f"box{tuple(L)}{tuple(n)}")
    m.check()
    return m


# ------------------------------------------------------------------------------------------------ frames
FRAME_E, FRAME_NU, FRAME_RHO, FRAME_ALPHA = 210000.0, 0.3, 7.85e-9, 12e-6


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
