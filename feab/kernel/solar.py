"""Sunlight on the faces of a model: a parallel beam with shadows, and its diffuse reflections between the faces.

The solar band of a two-band (grey per band) radiation model: the solar absorptivity alpha of a face is not its infrared
emissivity eps. At the temperatures of a structure nothing is emitted in the solar band, so the absorbed sunlight does not
depend on the temperatures: it is a heat load. The infrared band is `feab.kernel.cavity` / the radiation to the ambient.

Direct part: at the points of a rule on every tri6 face the irradiance is S cos(theta) for a visible point, 0 in the shade.
A point is in the shade when a ray to the Sun hits any facet of the model (the facets of `feab.kernel.cavity`: 4 flat
sub-triangles per tri6 face, Moller-Trumbore on a bounding-volume hierarchy). The point lies on its own flat facet, so a
convex body does not shade its lit side.

Reflections (diffuse, grey in the band): J = rho (E + F J) per patch, rho = 1 - alpha, E = the mean direct irradiance, F the
view factors of the faces of the load; absorbed = alpha (E + F J), the rest leaves to space.
"""
from __future__ import annotations

import numba as nb
import numpy as np

from feab.kernel.cavity import SUB, _blocked, build_bvh, make_patches, view_factors
from feab.kernel.elements import tri6_dN, tri6_N
from feab.kernel.heat import sub_rule


@nb.njit(parallel=True, cache=True)
def _shade(P, d, V, bmin, bmax, left, right, start, count, order, lit):
    for i in nb.prange(len(P)):
        if lit[i]:
            stack = np.empty(128, np.int64)
            lit[i] = not _blocked(P[i], d, V, bmin, bmax, left, right, start, count, order, -1, -1, -1, -1, stack, 0)


def _flat_points(X6: np.ndarray, rs: np.ndarray) -> np.ndarray:
    """(k, q, 3) the points rs (q, 2) of the tri6 faces X6 (k, 6, 3) on their flat sub-triangles."""
    ref = np.array([[0, 0], [1, 0], [0, 1], [0.5, 0], [0.5, 0.5], [0, 0.5]])
    L = np.zeros((len(rs), 6))
    for q, p in enumerate(rs):
        sub = 0 if p[0] + p[1] <= 0.5 else 1 if p[0] >= 0.5 else 2 if p[1] >= 0.5 else 3
        T = ref[SUB[sub]]
        b = np.linalg.solve(np.stack([T[1] - T[0], T[2] - T[0]], axis=1), p - T[0])
        L[q, SUB[sub]] = 1.0 - b.sum(), b[0], b[1]
    return np.einsum("qi,kic->kqc", L, X6)


class Beams:
    """Parallel beams on tri6 faces (normals out of the lit side), shaded by the tri6 faces `blockers` (None = no shadows):
    the points of the faces and the hierarchy of the facets once, for any number of directions."""

    def __init__(self, nodes: np.ndarray, tris: np.ndarray, blockers: np.ndarray | None, divisions: int = 2):
        rs, w = sub_rule(divisions)
        self.N = np.stack([tri6_N(r, t) for r, t in rs])
        dN = np.stack([tri6_dN(r, t) for r, t in rs])
        X = nodes[tris]
        self.a = np.cross(np.einsum("qi,kic->kqc", dN[:, 0], X), np.einsum("qi,kic->kqc", dN[:, 1], X)) * w[None, :, None]
        self.tiny = 1e-12 * np.linalg.norm(self.a, axis=2)
        self.V = None
        if blockers is not None and len(blockers):
            self.V = np.ascontiguousarray(nodes[blockers[:, SUB]].reshape(-1, 3, 3), float)
            self.bvh = build_bvh(self.V)
            self.reach = 2.0 * float(np.linalg.norm(np.ptp(np.concatenate([self.V.reshape(-1, 3), X.reshape(-1, 3)]), axis=0)))
            self.P = np.ascontiguousarray(_flat_points(X, rs).reshape(-1, 3))

    def direct(self, to_sun: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Beam of unit flux from the unit direction `to_sun` -> (fe (k, 6) = int N_i cos(theta) V dA per face, E (k,) = its
        sum = the lit projected area of every face [mm^2])."""
        proj = self.a @ to_sun
        lit = proj > self.tiny
        if self.V is not None and lit.any():
            ok = lit.ravel().copy()
            _shade(self.P, np.ascontiguousarray(to_sun * self.reach), self.V, *self.bvh, ok)
            lit = ok.reshape(lit.shape)
        q = np.where(lit, proj, 0.0)
        return q @ self.N, q.sum(axis=1)


def direct(nodes: np.ndarray, tris: np.ndarray, to_sun: np.ndarray, blockers: np.ndarray | None, divisions: int = 2):
    """One beam of `Beams`."""
    return Beams(nodes, tris, blockers, divisions).direct(to_sun)


def face_weights(nodes: np.ndarray, tris: np.ndarray) -> np.ndarray:
    """(k, 6) int N_i dA of every face."""
    from feab.kernel.elements import TRI_N6
    from feab.kernel.integrate import face_geometry
    return np.linalg.norm(face_geometry(nodes, tris)[1], axis=2) @ TRI_N6


class Reflections:
    """Diffuse reflections of one band between the faces of an open enclosure (view factors once, any beam)."""

    def __init__(self, nodes, tris, group, absorptivity, *, patch_size: float, max_patches: int, rays: int):
        from feab.kernel.cavity import ViewFactorError
        from feab.kernel.integrate import face_geometry
        tris = np.asarray(tris, np.int64)
        self.patch = make_patches(nodes, tris, np.asarray(group), patch_size)
        n = int(self.patch.max()) + 1
        if n > max_patches:
            raise ViewFactorError(f"the reflections have {n} patches, more than max_patches = {max_patches}: raise patch_size "
                                  "or max_patches")
        Af = np.linalg.norm(face_geometry(nodes, tris)[1], axis=2).sum(axis=1)
        self.A = np.bincount(self.patch, Af, minlength=n)
        self.alpha = np.bincount(self.patch, Af * np.asarray(absorptivity, float), minlength=n) / self.A
        pg = np.zeros(n, np.int64)
        pg[self.patch] = group
        self.F, self.Fs, _, self.stats = view_factors(nodes[tris[:, SUB]].reshape(-1, 3, 3), np.repeat(self.patch, 4), n,
                                                      closed=False, rays=rays, obstruction=rays > 0, patch_area=self.A,
                                                      patch_group=pg)

    def solve(self, E_face: np.ndarray):
        """Direct power per face -> (reflected irradiance of every face, i.e. of its patch, power lost to space)."""
        E = np.bincount(self.patch, E_face, minlength=len(self.A)) / self.A
        rho = 1.0 - self.alpha
        M = -rho[:, None] * self.F
        M[np.diag_indices(len(rho))] += 1.0
        J = np.linalg.solve(M, rho * E)
        return (self.F @ J)[self.patch], float((self.A * self.Fs) @ J)
