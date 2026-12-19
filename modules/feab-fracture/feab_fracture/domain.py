"""Domain integrals along a straight crack front of a tet10 mesh (pure numpy).

J as an equivalent domain integral (Li, Shih, Needleman 1985; Shih, Moran, Nakamura 1986), x1 = direction of growth:

  J(s) int q_s ds = int_V (sigma_ij u_j,1 - W delta_1i) q,i dV

and the interaction integral with the fields `a` of `williams` for K_M = 1 (Yau, Wang, Corten 1980):

  I_M(s) int q_s ds = int_V (sigma_ij u^a_j,1 + sigma^a_ij u_j,1 - sigma_jk eps^a_jk delta_1i) q,i dV
                  - int_A n_i sigma^a_ij u_j,1 q dA
  K_I = E / (2 (1 - nu^2)) I_I,   K_II = E / (2 (1 - nu^2)) I_II,   K_III = mu I_III

A = the end faces of the body (normal along the front): the body is free there, the plane strain fields `a` are not
(sigma^a_33 = nu (sigma^a_11 + sigma^a_22)); without this term K at the ends of the front is wrong.

The weight q = q_r(r) q_s(s) lives in the finite element space (nodal values), so both integrals are sums over the nodes of q
times a nodal vector that is assembled once (`nodal_terms`); every contour and every position of the front is a dot product.
q_r = 1 up to half the radius of the contour and falls to 0 at it; q_s is a hat around the position. The Gauss points are those
of the stiffness. int q_s ds is integrated along the element edges of the front with the same nodal values.

The integrals hold without loads, thermal strains and a change of material inside the domain, and where every surface inside
it is parallel to x1 (crack faces, end faces); `Front.check_surfaces` refuses other surfaces.
"""
from __future__ import annotations

import dataclasses as dc

import numpy as np

from feab.kernel.elements import TET_DN4, TET_EDGES, TET_N4, TET_W4, TRI_DN6, TRI_N6, TRI_W6, iso_C

from feab_fracture import williams


class DomainError(ValueError):
    pass


@dc.dataclass
class Front:
    """A straight crack front: origin = its start, axes (3, 3) rows e1 (growth), e2 (normal), e3 (tangent), length [mm];
    `edges` (k, 3) the element edges on its line (corner, corner, middle node), `size` their median length."""
    origin: np.ndarray
    axes: np.ndarray
    length: float
    edges: np.ndarray
    size: float

    def local(self, x: np.ndarray) -> np.ndarray:
        return (np.asarray(x, float) - self.origin) @ self.axes.T

    def check_surfaces(self, mesh, radius: float) -> None:
        """DomainError when a free surface that is not parallel to the direction of growth cuts the domain of `radius`."""
        X = self.local(mesh.nodes)[mesh.tris[:, :3]]
        near = ((np.hypot(X[..., 0], X[..., 1]) < radius) & (X[..., 2] > -radius) & (X[..., 2] < self.length + radius)).any(axis=1)
        near &= (mesh.tri_parts < 0).any(axis=1)                       # an outer surface (not between two parts)
        n = np.cross(X[near, 1] - X[near, 0], X[near, 2] - X[near, 0])
        n /= np.linalg.norm(n, axis=1)[:, None]
        bad = np.abs(n[:, 0]) > 0.1
        if bad.any():
            c = mesh.nodes[mesh.tris[near][bad][0, :3]].mean(axis=0)
            raise DomainError(f"the domain of radius {radius:.4g} mm reaches another surface (near {np.round(c, 3).tolist()}): "
                              "give a smaller radius, or check the front and the direction")


def find_front(mesh, start, end, direction) -> Front:
    """The front between two points of the mesh; DomainError when no chain of element edges lies on the line."""
    a, b, d = (np.asarray(v, float) for v in (start, end, direction))
    if not all(v.shape == (3,) and np.isfinite(v).all() for v in (a, b, d)):
        raise DomainError("the start, the end and the direction need three numbers")
    L = float(np.linalg.norm(b - a))
    if not L > 0:
        raise DomainError("the start and the end of the front are the same point")
    e3 = (b - a) / L
    e1 = d - (d @ e3) * e3
    if not np.linalg.norm(e1) > 1e-6 * np.linalg.norm(d):
        raise DomainError("the direction of growth must not be zero or along the front")
    e1 /= np.linalg.norm(e1)
    f = Front(a, np.array([e1, np.cross(e3, e1), e3]), L, np.zeros((0, 3), np.int64), 0.0)
    x = f.local(mesh.nodes)
    on = np.hypot(x[:, 0], x[:, 1]) < 1e-4 * L
    T = mesh.tets[on[mesh.tets[:, :4]].sum(axis=1) >= 2]
    e = np.concatenate([T[:, [i, j, 4 + k]] for k, (i, j) in enumerate(TET_EDGES)])
    e = e[on[e].all(axis=1)]
    if len(e):
        e[:, :2] = np.sort(e[:, :2], axis=1)
        e = np.unique(e, axis=0)
    s = np.sort(x[e[:, :2], 2], axis=1) if len(e) else np.zeros((0, 2))
    covered = float(np.clip(np.minimum(s[:, 1], L) - np.maximum(s[:, 0], 0.0), 0.0, None).sum())
    if abs(covered - L) > 1e-3 * L:
        raise DomainError(f"the element edges cover {covered:.4g} mm of the {L:.4g} mm between the two points: the crack front must "
                          "be an edge of the geometry (the tip of a notch or of a thin slit, or the border of the ligament)")
    f.edges, f.size = e, float(np.median(s[:, 1] - s[:, 0]))
    return f


def isotropic(C: np.ndarray) -> tuple[float, float]:
    """(E, nu) of an isotropic elasticity (6, 6); DomainError for another one."""
    lam, mu = float(C[0, 1]), float(C[3, 3])
    nu = lam / (2 * (lam + mu))
    E = 2 * mu * (1 + nu)
    if not np.allclose(C, iso_C(E, nu), rtol=0, atol=1e-6 * float(np.abs(C).max())):
        raise DomainError("the material at the crack front is not isotropic")
    return E, nu


def _stress(H: np.ndarray, lam: float, mu: float) -> np.ndarray:
    """Stress tensors (..., 3, 3) of the displacement gradients H (..., 3, 3)."""
    return mu * (H + np.swapaxes(H, -1, -2)) + lam * np.trace(H, axis1=-2, axis2=-1)[..., None, None] * np.eye(3)


def nodal_terms(front: Front, nodes: np.ndarray, tets: np.ndarray, elems: np.ndarray, U: np.ndarray, E: float, nu: float) -> np.ndarray:
    """(n, 4): the nodal vectors of J and of the interaction integrals I, II, III over the elements `elems`; sum_a q_a G_a =
    the domain integral of the weight with the nodal values q. U (n, 3) global displacements."""
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    T = tets[elems]
    X, u = front.local(nodes)[T], U[T] @ front.axes.T
    G = np.zeros((len(nodes), 4))
    for N, dN in zip(TET_N4, TET_DN4):
        A = np.einsum("ak,ekj->eaj", dN, X)                            # d x_j / d xi_a
        B = np.linalg.solve(A, np.broadcast_to(dN, (len(T), 3, 10)))   # (e, i, k) d N_k / d x_i
        w = TET_W4 * np.abs(np.linalg.det(A))
        H = np.einsum("eik,ekj->eji", B, u)                            # d u_j / d x_i
        S = _stress(H, lam, mu)
        V = np.empty((4, len(T), 3))
        V[0] = np.einsum("eij,ej->ei", S, H[..., 0])
        V[0, :, 0] -= 0.5 * np.einsum("eij,eij->e", S, H)
        Ha = williams.gradient(np.einsum("k,ekj->ej", N, X), mu, nu)
        Sa = _stress(Ha, lam, mu)
        V[1:] = np.einsum("eij,mej->mei", S, Ha[..., 0]) + np.einsum("meij,ej->mei", Sa, H[..., 0])
        V[1:, :, 0] -= np.einsum("eij,meij->me", S, Ha)
        g = np.einsum("e,eik,mei->ekm", w, B, V)
        np.add.at(G, T, g)
    return G


def end_face_terms(front: Front, mesh, inside: np.ndarray, U: np.ndarray, E: float, nu: float) -> np.ndarray:
    """(n, 4): the nodal vectors of the surface term of the interaction integrals on the outer faces across the front (the
    column of J is 0: the body itself has no traction there)."""
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    G = np.zeros((len(mesh.nodes), 4))
    T = mesh.tris[inside[mesh.tris].any(axis=1) & (mesh.tri_parts < 0).any(axis=1)] if len(mesh.tris) else mesh.tris
    X, u = front.local(mesh.nodes)[T], U[T] @ front.axes.T
    n = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
    flat = np.abs(n[:, 2]) > 0.99 * np.linalg.norm(n, axis=1)
    T, X, u, sign = T[flat], X[flat], u[flat], np.sign(n[flat, 2])
    for N, dN, w in zip(TRI_N6, TRI_DN6, TRI_W6):
        A = np.einsum("ak,ekj->eaj", dN, X[..., :2])                   # the face is the plane x3 = const
        u1 = np.linalg.solve(A, np.einsum("ak,ekj->eaj", dN, u))[:, 0]                       # d u_j / d x_1
        Sa = _stress(williams.gradient(np.einsum("k,ekj->ej", N, X), mu, nu), lam, mu)
        t = np.einsum("mej,ej->me", Sa[..., 2, :], u1) * sign * w * np.abs(np.linalg.det(A))
        np.add.at(G[:, 1:], T, -np.einsum("k,me->ekm", N, t))
    return G


def integrate(front: Front, mesh, U: np.ndarray, mat_of: np.ndarray, Ctab: np.ndarray, radius: float, positions: np.ndarray,
              contours: int) -> dict:
    """J [N/mm] (contours, positions), K (contours, positions, 3) [MPa sqrt(mm)] and the facts of the model at the front."""
    x = front.local(mesh.nodes)
    h = float(positions[1] - positions[0])
    if h < front.size * (1 - 1e-6):
        raise DomainError(f"the positions are {h:.3g} mm apart, the elements at the front {front.size:.3g} mm long: ask for at "
                          f"most {int(front.length / front.size) + 1} points or refine the mesh at the front")
    r = np.hypot(x[:, 0], x[:, 1])
    inside = (r < radius) & (x[:, 2] > -h) & (x[:, 2] < front.length + h)
    elems = np.nonzero(inside[mesh.tets].any(axis=1))[0]
    mats = np.unique(mat_of[elems])
    if len(mats) != 1:
        raise DomainError(f"several materials lie within {radius:.4g} mm of the front: give a smaller radius")
    E, nu = isotropic(Ctab[mats[0]])
    tol = 1e-4 * radius
    half = bool((x[inside, 1] > -tol).all() or (x[inside, 1] < tol).all())
    G = nodal_terms(front, mesh.nodes, mesh.tets, elems, U, E, nu) + end_face_terms(front, mesh, inside, U, E, nu)
    G *= 2.0 if half else 1.0
    qs = np.clip(1.0 - np.abs(x[:, 2, None] - positions[None]) / h, 0.0, None)             # (n, positions)
    i, j, k = front.edges.T
    den = (np.abs(x[i, 2] - x[j, 2])[:, None] * (qs[i] + 4 * qs[k] + qs[j]) / 6.0).sum(axis=0)
    J, K = np.zeros((contours, len(positions))), np.zeros((contours, len(positions), 3))
    Ep, mu = E / (1 - nu * nu), E / (2 * (1 + nu))
    for c, ro in enumerate(np.linspace(0.5, 1.0, contours) * radius if contours > 1 else [radius]):
        qr = np.clip(2.0 - 2.0 * r / ro, 0.0, 1.0)
        v = (qr[:, None] * qs).T @ G / den[:, None]                                          # (positions, 4)
        J[c], K[c] = v[:, 0], v[:, 1:] * (Ep / 2, Ep / 2, mu)
    if half:
        K[..., 1:] = 0.0                                                                     # a symmetry plane: mode I only
    return {"J": J, "K": K, "E": E, "nu": nu, "half_model": half, "inside": inside, "elements": len(elems)}
