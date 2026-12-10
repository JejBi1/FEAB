"""Consistent nodal loads: exact Gauss integration over curved tri6 faces and tet10 volumes.

The faces of a hex mesh (`Mesh.quads`) come as (k, 8): quad8 rows (3 x 3 Gauss) and tri6 rows padded with -1 (their
6-point rule padded to 9 points of zero weight); its volumes (`Mesh.cells`, hex20 and padded wedge15) take
`body_force`, `body_force_field` and `cell_volumes`."""
from __future__ import annotations

import numpy as np

from feab.kernel.elements import (HEX_DN20, HEX_N20, HEX_W27, QUAD_DN8, QUAD_N8, QUAD_W9, TET_DN4, TET_DN64, TET_N4, TET_N64, TET_W4,
                                  TET_W64, TRI_DN6, TRI_N6, TRI_W6, WEDGE_DN15, WEDGE_N15, WEDGE_W18)


def _face_rules(faces: np.ndarray):
    """[(rows, width, N (q, w), dN (q, 2, w), W (q,))] of the tri6 and quad8 rows of faces (k, 6) or padded (k, 8)."""
    if faces.shape[1] == 6:
        return [(slice(None), 6, TRI_N6, TRI_DN6, TRI_W6)]
    quad = faces[:, 7] >= 0
    return [(r, w, N, dN, W) for r, w, N, dN, W in ((quad, 8, QUAD_N8, QUAD_DN8, QUAD_W9), (~quad, 6, TRI_N6, TRI_DN6, TRI_W6))
            if r.any()]


def face_geometry(nodes: np.ndarray, tris: np.ndarray):
    """Points x (k, q, 3), area vectors a = (x_r x x_s) w (k, q, 3) - outward, |a| sums to the area. Padded quad8 / tri6
    faces: q = 9, the tri6 rows with 3 points of zero weight."""
    q = 6 if tris.shape[1] == 6 else 9
    x, a = np.zeros((len(tris), q, 3)), np.zeros((len(tris), q, 3))
    for rows, w, N, dN, W in _face_rules(tris):
        X = nodes[tris[rows, :w]]                              # (k, w, 3)
        nq = len(W)
        x[rows, :nq] = np.einsum("qi,kic->kqc", N, X)
        x[rows, nq:] = x[rows, :1]
        a[rows, :nq] = np.cross(np.einsum("qi,kic->kqc", dN[:, 0], X), np.einsum("qi,kic->kqc", dN[:, 1], X)) * W[None, :, None]
    return x, a


def _tri6_only(tris: np.ndarray, what: str) -> None:
    if tris.shape[1] != 6:
        raise ValueError(f"{what} take tri6 faces of a tet10 mesh, not the faces of a hex20 mesh; mesh with element tet10")


def face_area(nodes: np.ndarray, tris: np.ndarray) -> float:
    _, a = face_geometry(nodes, tris)
    return float(np.linalg.norm(a, axis=2).sum())


def scatter_faces(nn: int, tris: np.ndarray, fq: np.ndarray) -> np.ndarray:
    """fq (k, q, 3) force density times weight at the points -> nodal forces (3n,); a node -1 (padding) takes nothing."""
    fe = np.zeros((*tris.shape, 3))
    for rows, w, N, _, W in _face_rules(tris):
        fe[rows, :w] = np.einsum("qi,kqc->kic", N, fq[rows, :len(W)])
    ok = tris >= 0
    F = np.zeros((nn, 3))
    for c in range(3):
        F[:, c] = np.bincount(tris[ok], fe[:, :, c][ok], minlength=nn)
    return F.ravel()


def traction(nodes: np.ndarray, tris: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Uniform traction t [MPa] (3,) over the faces."""
    _, a = face_geometry(nodes, tris)
    da = np.linalg.norm(a, axis=2)
    return scatter_faces(len(nodes), tris, da[:, :, None] * np.asarray(t, float)[None, None, :])


def area_properties(nodes: np.ndarray, tris: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    """(area A, centroid c (3,), inertia J (3, 3) = int (|r|^2 I - r r^T) dA about c) of faces."""
    x, a = face_geometry(nodes, tris)
    da = np.linalg.norm(a, axis=2)
    A = float(da.sum())
    c = np.einsum("kq,kqc->c", da, x) / A
    r = x - c
    J = np.einsum("kq,kq->", da, np.einsum("kqc,kqc->kq", r, r)) * np.eye(3) - np.einsum("kq,kqi,kqj->ij", da, r, r)
    return A, c, J


def remote_load(nodes: np.ndarray, tris: np.ndarray, F, M, point) -> np.ndarray:
    """Force F [N] and moment M [N mm] at `point`, spread over the faces as the traction t(x) = F / A + a x (x - c), a = J^-1 M_c
    (the distributing coupling with area weights): its resultant is F and its moment about `point` is M; the moment
    about the centroid, M_c = M + (point - c) x F, is carried by the linear part alone (int a x r dA = 0 about the centroid)."""
    A, c, J = area_properties(nodes, tris)
    F, M, p = (np.asarray(v, float) for v in (F, M, point))
    Mc = M + np.cross(p - c, F)
    if np.any(Mc):
        if np.linalg.cond(J) > 1e12:
            raise ValueError("the faces cannot carry a moment (they lie on a line)")
        av = np.linalg.solve(J, Mc)
    else:
        av = np.zeros(3)
    x, a = face_geometry(nodes, tris)
    da = np.linalg.norm(a, axis=2)
    t = F / A + np.cross(av, x - c)
    return scatter_faces(len(nodes), tris, da[:, :, None] * t)


def node_normals(nodes: np.ndarray, tris: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(node indices (k,), unit outward normals (k, 3)) of the nodes of faces: the mean of the area vectors of the faces
    around each node (a tri6 corner has no share of a consistent area, so every node of a face takes its whole vector)."""
    _, a = face_geometry(nodes, tris)
    fa = a.sum(axis=1)                                          # (k, 3) area vector of every face
    ok = tris >= 0
    idx = np.unique(tris[ok])
    pos = np.searchsorted(idx, tris)
    nrm = np.zeros((len(idx), 3))
    for c in range(3):
        nrm[:, c] = np.bincount(pos[ok], np.repeat(fa[:, c], tris.shape[1]).reshape(tris.shape)[ok], minlength=len(idx))
    n = np.linalg.norm(nrm, axis=1)
    return idx, nrm / np.where(n > 0, n, 1.0)[:, None]


def pressure(nodes: np.ndarray, tris: np.ndarray, p: float) -> np.ndarray:
    """Pressure p [MPa], positive = into the body (traction -p n)."""
    _, a = face_geometry(nodes, tris)
    return scatter_faces(len(nodes), tris, -p * a)


def _cell_points(nodes: np.ndarray, cells: np.ndarray):
    """[(rows, connectivity (m, w), N (q, w), points x (m, q, 3), weights det J w (m, q))] of the hex20 and wedge15 rows
    of padded cells (3 x 3 x 3 Gauss; 6-point triangle x 3-point Gauss)."""
    wedge = cells[:, 15] < 0
    out = []
    for rows, w, N, dN, W in ((~wedge, 20, HEX_N20, HEX_DN20, HEX_W27), (wedge, 15, WEDGE_N15, WEDGE_DN15, WEDGE_W18)):
        if rows.any():
            c = cells[rows, :w]
            X = nodes[c]
            out.append((rows, c, N, np.einsum("qi,mic->mqc", N, X), np.linalg.det(np.einsum("qai,mic->mqac", dN, X)) * W))
    return out


def cell_volumes(nodes: np.ndarray, cells: np.ndarray) -> np.ndarray:
    """(c,) volumes of the hex20 / wedge15 cells."""
    v = np.zeros(len(cells))
    for rows, _, _, _, w in _cell_points(nodes, cells):
        v[rows] = w.sum(axis=1)
    return v


def _scatter_cells(nn: int, parts) -> np.ndarray:
    F = np.zeros((nn, 3))
    for c, fe in parts:                                        # fe (m, w, 3)
        for k in range(3):
            F[:, k] += np.bincount(c.ravel(), fe[:, :, k].ravel(), minlength=nn)
    return F.ravel()


def body_force(nodes: np.ndarray, tets: np.ndarray, density: np.ndarray, accel: np.ndarray) -> np.ndarray:
    """Forces of rho * accel [N] (accel in mm/s^2, density per element) - the 4-point rule of C3D10 (hex20 / wedge15
    cells of a hex mesh: `_cell_points`)."""
    if tets.shape[1] == 20:
        return body_force_field(nodes, tets, density, lambda x: np.broadcast_to(np.asarray(accel, float), x.shape))
    X = nodes[tets]                                            # (m, 10, 3)
    J = np.einsum("qai,mic->mqac", TET_DN4, X)
    det = np.linalg.det(J)                                     # (m, 4)
    w = det * TET_W4 * density[:, None]                        # (m, 4)
    fe = np.einsum("qi,mq->mi", TET_N4, w)                     # (m, 10)
    nn = len(nodes)
    F = np.zeros((nn, 3))
    m = np.bincount(tets.ravel(), fe.ravel(), minlength=nn)
    F += m[:, None] * np.asarray(accel, float)[None, :]
    return F.ravel()


def tet_volumes(nodes: np.ndarray, tets: np.ndarray) -> np.ndarray:
    X = nodes[tets]
    J = np.einsum("qai,mic->mqac", TET_DN4, X)
    return np.linalg.det(J).sum(axis=1) * TET_W4


def face_scalar(nodes: np.ndarray, tris: np.ndarray, q) -> np.ndarray:
    """Nodal values of int N_i q dA (q a constant, or one value per face) -> (n,)."""
    _tri6_only(tris, "films and face fluxes")
    _, a = face_geometry(nodes, tris)
    da = np.linalg.norm(a, axis=2) * np.broadcast_to(np.asarray(q, float), (len(tris),))[:, None]
    fe = np.einsum("qi,kq->ki", TRI_N6, da)
    return np.bincount(tris.ravel(), fe.ravel(), minlength=len(nodes))


def volume_scalar(nodes: np.ndarray, tets: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Nodal values of int N_i q dV with q per element (4-point rule) -> (n,)."""
    X = nodes[tets]
    J = np.einsum("qai,mic->mqac", TET_DN4, X)
    w = np.linalg.det(J) * TET_W4 * np.asarray(q, float)[:, None]
    fe = np.einsum("qi,mq->mi", TET_N4, w)
    return np.bincount(tets.ravel(), fe.ravel(), minlength=len(nodes))


def face_spring(nodes: np.ndarray, tris: np.ndarray, kn: float, kt: float) -> np.ndarray:
    """(k, 18, 18) stiffness of surface springs on tri6 faces: K = int N^T (kn n n^T + kt (I - n n^T)) N dA, kn / kt = the
    normal / tangential stiffness per area [N/mm^3]; DOF 3 i + c of face node i."""
    _tri6_only(tris, "surface springs")
    _, a = face_geometry(nodes, tris)
    da = np.linalg.norm(a, axis=2)                             # (k, q)
    n = a / da[:, :, None]
    S = kt * np.eye(3) + (kn - kt) * np.einsum("kqi,kqj->kqij", n, n)      # (k, q, 3, 3)
    NN = np.einsum("qi,qj->qij", TRI_N6, TRI_N6)              # (q, 6, 6)
    K = np.einsum("kq,qij,kqcd->kicjd", da, NN, S)
    return K.reshape(len(tris), 18, 18)


def face_mass(nodes: np.ndarray, tris: np.ndarray, mu: float) -> np.ndarray:
    """(k, 18, 18) consistent mass of a mass per area mu [t/mm^2] on tri6 faces: M = mu int N^T N dA (x I3)."""
    _tri6_only(tris, "surface masses")
    _, a = face_geometry(nodes, tris)
    da = np.linalg.norm(a, axis=2)
    M6 = mu * np.einsum("kq,qi,qj->kij", da, TRI_N6, TRI_N6)  # (k, 6, 6)
    return np.einsum("kij,cd->kicjd", M6, np.eye(3)).reshape(len(tris), 18, 18)


def remote_operator(nodes: np.ndarray, tris: np.ndarray, point) -> tuple[np.ndarray, np.ndarray]:
    """(face nodes (m,), D (3 m, 6)): the nodal forces of the distributing coupling (`remote_load`) of a unit force x y z and
    a unit moment x y z at `point`. Its transpose is the motion of the point from the face motion (RBE3): D^T u = (t, theta)
    exactly for a rigid motion of the faces."""
    A, c, J = area_properties(nodes, tris)
    if np.linalg.cond(J) > 1e12:
        raise ValueError("the faces cannot carry a moment (they lie on a line)")
    Ji = np.linalg.inv(J)
    x, a = face_geometry(nodes, tris)
    da = np.linalg.norm(a, axis=2)
    ok = tris >= 0
    idx = np.unique(tris[ok])
    loc = np.where(ok, np.searchsorted(idx, tris), -1)
    r = x - c
    D = np.zeros((len(idx), 3, 6))
    for j, e in enumerate(np.eye(6)):                         # unit force x y z, unit moment x y z at the point
        av = Ji @ (e[3:] + np.cross(np.asarray(point, float) - c, e[:3]))
        D[:, :, j] = scatter_faces(len(idx), loc, da[:, :, None] * (e[:3] / A + np.cross(av, r))).reshape(-1, 3)
    return idx, D.reshape(-1, 6)


def body_force_field(nodes: np.ndarray, tets: np.ndarray, density: np.ndarray, field) -> np.ndarray:
    """Forces of rho a(x) [N] for an acceleration field `field(x (..., 3)) -> (..., 3)` [mm/s^2] (centrifugal, angular
    acceleration): the 64-point rule of the consistent mass, exact for a field linear in x (hex20 / wedge15 cells:
    `_cell_points`)."""
    if tets.shape[1] == 20:
        return _scatter_cells(len(nodes), [(c, np.einsum("qi,mqc->mic", N, field(x) * (w * density[rows, None])[:, :, None]))
                                           for rows, c, N, x, w in _cell_points(nodes, tets)])
    X = nodes[tets]                                            # (m, 10, 3)
    J = np.einsum("qai,mic->mqac", TET_DN64, X)
    w = np.linalg.det(J) * TET_W64 * density[:, None]          # (m, q)
    x = np.einsum("qi,mic->mqc", TET_N64, X)
    fq = field(x) * w[:, :, None]                              # (m, q, 3)
    fe = np.einsum("qi,mqc->mic", TET_N64, fq)                 # (m, 10, 3)
    F = np.zeros((len(nodes), 3))
    for c in range(3):
        F[:, c] = np.bincount(tets.ravel(), fe[:, :, c].ravel(), minlength=len(nodes))
    return F.ravel()


def pressure_field(nodes: np.ndarray, tris: np.ndarray, field) -> np.ndarray:
    """Forces of a pressure p(x) [MPa] (`field(x (..., 3)) -> (...)`, positive = into the body) on tri6 faces; the 6-point
    rule is exact for a pressure linear in x on flat faces."""
    x, a = face_geometry(nodes, tris)
    return scatter_faces(len(nodes), tris, -field(x)[:, :, None] * a)


_LG = np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)])            # 3-point Gauss on [-1, 1]
_LW = np.array([5.0, 8.0, 5.0]) / 9.0
LINE_N3 = np.stack([0.5 * _LG * (_LG - 1), 0.5 * _LG * (_LG + 1), 1 - _LG * _LG], axis=1)       # (3 points, 3 nodes)
LINE_DN3 = np.stack([_LG - 0.5, _LG + 0.5, -2 * _LG], axis=1)


def line_geometry(nodes: np.ndarray, edges: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(points x (k, 3, 3), length weights dl (k, 3)) of line3 elements (end, end, middle) with the 3-point Gauss rule."""
    X = nodes[edges]                                           # (k, 3, 3)
    x = np.einsum("qi,kic->kqc", LINE_N3, X)
    t = np.einsum("qi,kic->kqc", LINE_DN3, X)
    return x, np.linalg.norm(t, axis=2) * _LW


def line_length(nodes: np.ndarray, edges: np.ndarray) -> float:
    return float(line_geometry(nodes, edges)[1].sum())


def line_traction(nodes: np.ndarray, edges: np.ndarray, t) -> np.ndarray:
    """Nodal forces (3n,) of a force per length t (3,) [N/mm] on line3 elements."""
    _, dl = line_geometry(nodes, edges)
    fe = np.einsum("qi,kq->ki", LINE_N3, dl)                   # (k, 3)
    w = np.bincount(edges.ravel(), fe.ravel(), minlength=len(nodes))
    return (w[:, None] * np.asarray(t, float)[None, :]).ravel()
