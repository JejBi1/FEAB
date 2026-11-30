"""The unknowns of a structural analysis (statics, eigen analyses, model checks, responses, time integrations), with or
without constraint equations between nodes: the one reduced space of the free and of the bolted model.

Without constraints (no FE bolt) the unknowns are the free DOFs of the mesh (`feab.kernel.assembly`): `reduce` takes the
free rows of a mesh vector, `expand` puts the unknowns back and the prescribed values on the constrained DOFs.

With constraints (`feab.kernel.constraints`): the unknowns w of u = T w + c. K = T^T K T of the constraint assembly
(beam stiffness included), the consistent mass T^T M T + the bolt beam mass blocks (`Space.consistent_mass`), the geometric
stiffness T^T K_G T + sum N_b K_G,b (`Space.geometric`: the tet10 mass and K_G are assembled on the pattern of ALL mesh
DOFs and reduced by the same T; the rigid bodies have no mass of their own, the mass of their faces is the mesh mass), a
mesh load F becomes T^T F, a solution w becomes the mesh displacement T w + c. The rigid translation of the base is the
reduced vector whose T-image is the rigid translation of the mesh (`System.rigid_motions`), so -M r a_b also loads the
masses on the extra nodes (bolt shank, head, nut, washers); participation factors and effective masses keep their meaning.

Mesh vectors -> unknowns (`from_mesh`, for the mode shapes of a linked modal basis, which keep only the mesh DOFs): the
free mesh DOFs are the unknowns themselves; the displacement and the rotation of every rigid body come from its face
nodes by least squares on the dependent rows (exact: the face nodes follow u_ref + theta x (x - p) of the body).

Bolt section forces (`bolt_local`): the local end forces f = T_b (K_b u_e) - k g B of each bolt beam, u_e = the
unknowns of its four extra nodes. The components kept per bolt (`COMPONENTS`): the axial force N (> 0 = tension), the
shear forces Vy, Vz and the torsion T at the nut end, the bending moments My, Mz at the head and at the nut end, and the
clamp force F_clamp of the joint interface nearest to the head (`feab/post/bolt_clamp.py`: F_K = w . u, linear in the
displacements, so it superposes like the section forces; zero for a bolt without a joint plane).

Lumped mass (`lumped_mass`, explicit dynamics): the HRZ nodal masses of the mesh, reduced by the same T. The free mesh
DOFs keep their diagonal masses. The face nodes of every rigid body give a 6 x 6 rigid-body block on its pair of extra
nodes (T^T diag(m) T, exact for the rigid face), and the bolt beam mass block (shank, head, nut, washers; consistent)
couples the two bodies of a bolt: one 12 x 12 block per bolt. The mass is block diagonal and its inverse is exact.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.csgraph  # noqa: F401  (sp.csgraph)
import scipy.sparse.linalg  # noqa: F401  (sp.linalg)

from feab.discrete import DiscreteModel
from feab.kernel import constraints as cs
from feab.kernel import mass as mk
from feab.kernel.assembly import assemble
from feab.kernel.geometric import geometric
from feab.post.bolt_dynamics import COMPONENTS

LOCAL = np.array([6, 7, 8, 9, 4, 5, 10, 11])        # positions of COMPONENTS in the local end forces (12,)
FIT_TOL = 1e-6                                      # relative residual of the rigid-body fit of a mode shape


class SpaceError(ValueError):
    pass


class Space:
    """K (upper CSR of the unknowns), the maps mesh <-> unknowns, the masses, the geometric stiffness, the bolt operators.

    `g` = the prescribed values of the supports (default: those of the model; `Space.homogeneous` takes 0), `fixed` = the
    constrained DOFs (default: the supports of the model)."""

    def __init__(self, dm: DiscreteModel, g: np.ndarray | None = None, fixed: np.ndarray | None = None):
        self.dm = dm
        g = dm.g if g is None else np.asarray(g, float)
        fixed = dm.fixed if fixed is None else fixed
        self.g = g
        con = cs.Constraints.from_arrays(dm.arrays, len(dm.nodes))
        if con is None:
            free, indptr, indices, dK, rhs_g = assemble(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, fixed, g)
            self.sysm = None
        else:
            self.sysm = cs.assemble(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, fixed, g, con)
            free, indptr, indices, dK, rhs_g = (self.sysm.free, self.sysm.indptr, self.sysm.indices, self.sysm.data,
                                                self.sysm.rhs_g)
        self.free, self.indptr, self.indices, self.dK, self.rhs_g = free, indptr, indices, dK, rhs_g
        self.n = int(len(rhs_g))
        self.n3 = 3 * len(dm.nodes)
        self.mask = free[:self.n3] >= 0                      # free mesh DOFs
        beams = dm.info.get("constraints", {}).get("beams", [])
        nb = 0 if con is None else len(con.beam_dofs)
        self.bolt_names = [str(m.get("name") or f"Bolt {i + 1}") for i, m in enumerate(beams)][:nb] or             [f"Bolt {i + 1}" for i in range(nb)]
        self.F_V = np.zeros(nb) if con is None else np.nan_to_num(np.asarray(con.beam_preload, float), nan=0.0)
        self.preloaded = np.zeros(nb, bool) if con is None else ~np.isnan(con.beam_preload)
        self._pattern = None

    @classmethod
    def homogeneous(cls, dm: DiscreteModel, fixed: np.ndarray | None = None) -> "Space":
        """The space of the eigen analyses and checks: the DOFs `fixed` (default: the supports of the model) held at 0."""
        return cls(dm, np.zeros(dm.ndof), fixed)

    def release_matrix(self) -> None:
        """Drop K (after the factorization): its memory is free for the recovery. `rhs_g` and the maps stay."""
        self.dK = self.indptr = self.indices = None
        if self.sysm is not None:
            self.sysm.data = self.sysm.indptr = self.sysm.indices = None

    # ------------------------------------------------------------------------------------------- maps
    @property
    def constrained(self) -> bool:
        return self.sysm is not None

    @property
    def n_bolts(self) -> int:
        return len(self.bolt_names)

    def reduce(self, F: np.ndarray) -> np.ndarray:
        """Mesh loads (3n, ...) -> loads of the unknowns (n, ...)."""
        if self.sysm is None:
            return F[self.mask]
        sh = F.shape
        return np.asarray(self.sysm.M.T @ F.reshape(sh[0], -1)).reshape(self.n, *sh[1:])

    def expand(self, X: np.ndarray, offsets: bool = True) -> np.ndarray:
        """Unknowns (n, m) -> mesh DOFs (3n, m); `offsets` = with the prescribed values (and the fixed masters)."""
        if self.sysm is None:
            out = np.zeros((self.n3, X.shape[1]), X.dtype) if not offsets else \
                np.repeat(self.g[:, None], X.shape[1], axis=1).astype(np.result_type(X, float))
            out[self.mask] = X
            return out
        U = self.sysm.M @ X
        if offsets:
            U = U + self.sysm.off[:, None]
        return np.asarray(U)

    def translation(self, d) -> np.ndarray:
        """(n,) unknowns of the rigid translation d of the model (supported DOFs: 0)."""
        d = np.asarray(d, float)
        if self.sysm is None:
            return np.tile(d, len(self.dm.nodes))[self.mask]
        return self.sysm.rigid_motions()[:, :3] @ d

    def from_mesh(self, V: np.ndarray) -> np.ndarray:
        """Mesh vectors (3n, k) (homogeneous: no offsets) -> the unknowns (n, k) whose T-image they are."""
        if self.sysm is None:
            return V[self.mask]
        s = self.sysm
        k = V.shape[1]
        X = np.zeros((self.n, k))
        fm = s.free[:self.n3]
        own = fm >= 0
        X[fm[own]] = V[own]
        ex = s.free[self.n3:]
        ex = ex[ex >= 0]
        if len(ex):
            dep = np.unique(s.con.dep)
            Md = s.M[dep].tocsc()
            isx = np.zeros(self.n, bool)
            isx[ex] = True
            rest = Md[:, np.nonzero(~isx)[0]] @ X[~isx]                      # masters among the mesh DOFs
            A = Md[:, ex]
            b = V[dep] - rest
            N = (A.T @ A).tocsc()
            xe = sp.linalg.splu(N).solve(np.asarray(A.T @ b))
            X[ex] = xe
            res = np.abs(A @ xe - b).max(initial=0.0)
            scale = np.abs(V).max(initial=0.0)
            if res > FIT_TOL * max(scale, 1e-300):
                raise SpaceError(f"the mode shapes do not follow the rigid bearing faces (relative residual {res / scale:.1e}): "
                                 "the modal basis belongs to another model")
        return X

    # ------------------------------------------------------------------------------------------- masses
    def consistent_mass(self) -> np.ndarray:
        """Data of the consistent mass on the pattern of K (constrained: T^T M T + the bolt beam masses)."""
        dm = self.dm
        if self.sysm is None:
            return mk.consistent(dm.nodes, dm.tets, dm.density, 3, self.free, self.indptr, self.indices)
        d = self.sysm.mass(dm.nodes, dm.tets, dm.density)
        if len(self.sysm.con.beam_dofs):
            d = d.copy()                                           # the shared matrix is read-only
            self.sysm.add_beams(self.sysm.con.beam_m, d)
        return d

    def geometric(self, U: np.ndarray, alpha=None, dT=None, beam_N: np.ndarray | None = None) -> tuple[np.ndarray, dict]:
        """K_G data of the static state U (3n,) on the pattern of K (constrained: T^T K_G T + sum N_b K_G,b of the bolt beams)."""
        dm = self.dm
        if self.sysm is None:
            return geometric(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, U, self.free, self.indptr, self.indices, alpha, dT)
        if self._pattern is None:
            self._pattern = cs.all_dof_pattern(len(dm.nodes), dm.tets)
        f0, p0, i0 = self._pattern
        d0, info = geometric(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, U, f0, p0, i0, alpha, dT)
        d = self.sysm.project(p0, i0, d0)
        N = np.zeros(len(self.sysm.con.beam_dofs)) if beam_N is None else np.asarray(beam_N, float)
        if np.any(N):
            self.sysm.add_beams(self.sysm.con.beam_kg, d, N)
        info["bolt_axial_N"] = [float(x) for x in N]
        return d, info

    def rigid_motions(self, origin=(0.0, 0.0, 0.0)) -> np.ndarray:
        """(n, 6) unit translations and rotations about `origin` in the unknowns (constrained: through T, `System.rigid_motions`)."""
        if self.sysm is not None:
            return self.sysm.rigid_motions(origin)
        return cs.rigid_motions(self.dm.nodes - np.asarray(origin, float))[self.free >= 0]

    def dof_name(self, j: int) -> str:
        """Readable name of the unknown j (for messages)."""
        k = int(np.flatnonzero(self.free == j)[0])
        nm = len(self.dm.nodes)
        if k < 3 * nm:
            return f"node {k // 3}, component {'xyz'[k % 3]}"
        e = k // 3 - nm
        return f"{'rotation' if e % 2 else 'displacement'} of rigid body {e // 2 + 1}, component {'xyz'[k % 3]}"

    def lumped_mass(self):
        """Plain: the HRZ masses of the free DOFs (n,). Constrained: (M_L, M_L^-1, M_L^-1/2) sparse (n, n), block
        diagonal (M_L^-1/2 symmetric, for the stability estimate)."""
        dm = self.dm
        m = np.repeat(mk.lumped(dm.nodes, dm.tets, dm.density), 3)
        if self.sysm is None:
            return m[self.mask]
        s = self.sysm
        ML = (s.M.T @ sp.diags(m) @ s.M).tocsr()
        con = s.con
        if len(con.beam_dofs):
            r, c, v = [], [], []
            for d, Mb in zip(con.beam_dofs, con.beam_m):
                idx = s.free[d]
                r.append(np.repeat(idx, 12))
                c.append(np.tile(idx, 12))
                v.append(Mb.ravel())
            ML = (ML + sp.csr_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c))), shape=ML.shape)).tocsr()
        ML.sum_duplicates()
        off = ML - sp.diags(ML.diagonal())
        off.eliminate_zeros()
        ncomp, lab = sp.csgraph.connected_components(abs(off) > 0, directed=False)
        sizes = np.bincount(lab, minlength=ncomp)
        rows, cols, vals, hvals = [], [], [], []
        diag = np.ones(self.n, bool)
        for comp in np.nonzero(sizes > 1)[0]:
            idx = np.nonzero(lab == comp)[0]
            if len(idx) > 60:
                raise SpaceError(f"the lumped mass couples {len(idx)} unknowns: not a block of one bolt")
            B = ML[idx][:, idx].toarray()
            w, V = np.linalg.eigh(0.5 * (B + B.T))
            if not w.min() > 0:
                raise SpaceError("a lumped mass block of a bolt is not positive definite")
            rows.append(np.repeat(idx, len(idx)))
            cols.append(np.tile(idx, len(idx)))
            vals.append(((V / w) @ V.T).ravel())
            hvals.append(((V / np.sqrt(w)) @ V.T).ravel())
            diag[idx] = False
        d = ML.diagonal()
        if not (d > 0).all():
            raise SpaceError("every unknown needs a mass for the explicit scheme")
        di = np.nonzero(diag)[0]
        rows.append(di)
        cols.append(di)
        vals.append(1.0 / d[di])
        hvals.append(1.0 / np.sqrt(d[di]))
        r, c = np.concatenate(rows), np.concatenate(cols)
        Minv = sp.csr_matrix((np.concatenate(vals), (r, c)), shape=ML.shape)
        Mih = sp.csr_matrix((np.concatenate(hvals), (r, c)), shape=ML.shape)
        return ML, Minv, Mih

    def inertia(self, accel, nc: int) -> np.ndarray:
        """(n, nc) loads M_b (a, 0, a, 0) of the bolt beam masses (shank + head, nut, washers) under the acceleration fields
        `accel` (3, nc) of the cases (zero without bolts or without acceleration)."""
        out = np.zeros((self.n, nc))
        if self.sysm is None or accel is None or not len(self.sysm.con.beam_dofs):
            return out
        a = np.asarray(accel, float).reshape(3, nc)
        tr = np.zeros((12, nc))
        tr[0:3] = tr[6:9] = a
        for dofs, Mb in zip(self.sysm.con.beam_dofs, self.sysm.con.beam_m):
            out[self.sysm.free[dofs]] += Mb @ tr
        return out

    # ------------------------------------------------------------------------------------------- bolts
    def bolt_local(self, X: np.ndarray, gaps: np.ndarray | None = None) -> np.ndarray:
        """Local end forces (b, 12, m) of the bolt beams for the unknowns X (n, m), gaps (b,) or (b, m) = initial
        elongations (None = 0: a perturbation)."""
        con = self.sysm.con
        ue = X[self.sysm.free[con.beam_dofs]]                                # (b, 12, m)
        fg = np.einsum("bij,bjc->bic", con.beam_k, ue)
        if gaps is not None:
            g = np.asarray(gaps, float)
            g = np.broadcast_to(g[:, None] if g.ndim == 1 else g, (len(g), X.shape[1]))
            kg = con.beam_axial[:, None] * g
            e = con.beam_R[:, 0]
            fg[:, 0:3] += e[:, :, None] * kg[:, None, :]
            fg[:, 6:9] -= e[:, :, None] * kg[:, None, :]
        T = np.stack([np.kron(np.eye(4), R) for R in con.beam_R])
        return np.einsum("bij,bjc->bic", T, fg)

    def bolt_components(self, X: np.ndarray, gaps: np.ndarray | None = None) -> np.ndarray:
        """(b, 9, m) the COMPONENTS of every bolt: the 8 section forces and the clamp force F_clamp of the joint interface
        (`clamp_weights`; with `gaps` the total of the state, offsets of the prescribed values included)."""
        if not self.n_bolts:
            return np.zeros((0, len(COMPONENTS), X.shape[1]), X.dtype)
        out = np.zeros((self.n_bolts, len(COMPONENTS), X.shape[1]), np.result_type(X, float))
        out[:, :len(LOCAL)] = self.bolt_local(X, gaps)[:, LOCAL]
        cw = self.clamp_weights()
        if cw is not None:
            out[:, len(LOCAL)] = np.asarray(cw[0] @ X)
            if gaps is not None:
                out[:, len(LOCAL)] += cw[1][:, None]
        return out

    def clamp_weights(self):
        """(W_red (b, n) sparse, w_off (b,)) of the clamp force F_K = W_red w + w_off (`feab.post.bolt_clamp`: F_K = w . u
        of the mesh displacements u = T w + c), or None without a joint plane."""
        if not hasattr(self, "_clamp"):
            from feab.post.bolt_clamp import Clamp
            cl = Clamp.of(self.dm) if self.constrained and self.n_bolts else None
            if cl is None:
                self._clamp = None
            else:
                W = cl.weights(self.n_bolts)                                    # (b, 3n) on the mesh DOFs
                self._clamp = ((W @ self.sysm.M).tocsr(), np.asarray(W @ self.sysm.off).ravel())
        return self._clamp

    def preload(self, solve_K) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The preload state: (X0 (n,), gaps (b,), its load k g B (n,)) with the axial force F_V in every preloaded
        bolt (`constraints.preload_gaps`); `solve_K(B)` solves K X = B on the unknowns. Without preload: zeros."""
        cut = np.nonzero(self.preloaded)[0]
        gaps = np.zeros(self.n_bolts)
        if not len(cut):
            return np.zeros(self.n), gaps, np.zeros(self.n)
        Bu = self.sysm.elongation_loads(cut)
        Xu = solve_K(Bu)
        E = np.zeros((self.n_bolts, len(cut)))
        E[cut, np.arange(len(cut))] = 1.0
        C = self.bolt_local(Xu, E)[cut, 6, :]
        g = cs.preload_gaps(C, self.F_V[cut])
        gaps[cut] = g
        return Xu @ g, gaps, Bu @ g

