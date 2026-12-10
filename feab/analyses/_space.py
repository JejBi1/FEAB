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

Blocks outside the mesh (`feab.kernel.blocks`: surface springs, point masses, non-structural mass): A = the sparse sum of
the blocks on the extended DOFs, added as T^T A T (`springs` False leaves the stiffness blocks out: the free-free check of
`model_check`), - T^T A c into the right-hand side; their mass also into the consistent mass, and into the lumped mass:
a block on extra nodes (a point mass on a rigid face) exact, a block on mesh DOFs by the HRZ rule per component (the
diagonal scaled to the translational mass of the block; the rotary inertia of a distributed point mass is lost there).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.csgraph  # noqa: F401  (sp.csgraph)
import scipy.sparse.linalg  # noqa: F401  (sp.linalg)

from feab.discrete import DiscreteModel
from feab.kernel import blocks as bk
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

    `g` = the prescribed values of the supports (default: those of the model), `fixed` = the constrained DOFs (default: the
    supports of the model); `homogeneous` = every prescribed value at 0: g, the held reference points of remote supports and
    the offsets of the equations (`Space.homogeneous`)."""

    def __init__(self, dm: DiscreteModel, g: np.ndarray | None = None, fixed: np.ndarray | None = None, springs: bool = True,
                 homogeneous: bool = False):
        self.dm = dm
        self.kblocks = bk.BlockSet.from_arrays(dm.arrays, "blk_K_")      # surface springs
        self.mblocks = bk.BlockSet.from_arrays(dm.arrays, "blk_M_")      # point and surface masses
        groups = [g_ for b in (self.kblocks, self.mblocks) if b is not None for g_ in b.node_groups()] or None
        g = np.zeros(dm.ndof) if homogeneous else dm.g if g is None else np.asarray(g, float)
        fixed = dm.fixed if fixed is None else fixed
        self.g = g
        con = cs.Constraints.from_arrays(dm.arrays, len(dm.nodes))
        if con is not None and homogeneous:
            con = con.homogeneous()                            # held reference points and equation offsets at 0 too
        if con is None:
            free, indptr, indices, dK, rhs_g = assemble(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, fixed, g, groups)
            self.sysm = None
        else:
            self.sysm = cs.assemble(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, fixed, g, con, groups)
            free, indptr, indices, dK, rhs_g = (self.sysm.free, self.sysm.indptr, self.sysm.indices, self.sysm.data,
                                                self.sysm.rhs_g)
        self.free, self.indptr, self.indices, self.dK, self.rhs_g = free, indptr, indices, dK, rhs_g
        self.n = int(len(rhs_g))
        self.n3 = 3 * len(dm.nodes)
        self.mask = free[:self.n3] >= 0                      # free mesh DOFs
        self._T = None
        self._A: dict = {}
        self.springs = bool(springs and self.kblocks is not None)
        if self.springs:
            A = self.block_matrix("K")
            T, c = self.block_map()
            self.dK = self.dK + bk.insert_upper(indptr, indices, (T.T @ A @ T).tocsr(), "stiffness")
            self.rhs_g = self.rhs_g - np.asarray(T.T @ (A @ c)).ravel()
        beams = dm.info.get("constraints", {}).get("beams", [])
        nb = 0 if con is None else len(con.beam_dofs)
        self.bolt_names = [str(m.get("name") or f"Bolt {i + 1}") for i, m in enumerate(beams)][:nb] or             [f"Bolt {i + 1}" for i in range(nb)]
        self.F_V = np.zeros(nb) if con is None else np.nan_to_num(np.asarray(con.beam_preload, float), nan=0.0)
        self.preloaded = np.zeros(nb, bool) if con is None else ~np.isnan(con.beam_preload)
        self._pattern = None

    @classmethod
    def homogeneous(cls, dm: DiscreteModel, fixed: np.ndarray | None = None, springs: bool = True) -> "Space":
        """The space of the eigen analyses, responses and checks: the DOFs `fixed` (default: the supports of the model) at 0."""
        return cls(dm, None, fixed, springs, homogeneous=True)

    def block_matrix(self, kind: str, labels=None) -> sp.csr_matrix:
        """The sparse matrix (n_dof, n_dof) of the stiffness ('K') or mass ('M') blocks (of the label indices `labels`), once."""
        key = (kind, None if labels is None else tuple(sorted(labels)))
        if key not in self._A:
            b = self.kblocks if kind == "K" else self.mblocks
            n = len(self.free)
            self._A[key] = sp.csr_matrix((n, n)) if b is None else b.matrix(n, labels)
        return self._A[key]

    def block_map(self) -> tuple[sp.csr_matrix, np.ndarray]:
        """(T (n_dof, n) sparse, c (n_dof,)): every extended DOF (mesh, then extra nodes) from the unknowns, u = T w + c."""
        if self._T is None:
            n_dof = len(self.free)
            if self.sysm is None:
                own = np.nonzero(self.free >= 0)[0]
                T = sp.csr_matrix((np.ones(len(own)), (own, self.free[own])), shape=(n_dof, self.n))
                c = np.where(self.free >= 0, 0.0, self.g)
            else:
                s = self.sysm
                ex = s.free[self.n3:]
                own = np.nonzero(ex >= 0)[0]
                E = sp.csr_matrix((np.ones(len(own)), (own, ex[own])), shape=(len(ex), self.n))
                T = sp.vstack([s.M, E]).tocsr()
                c = np.concatenate([s.off, np.where(ex >= 0, 0.0, np.where(s.con.extra_fixed, s.con.extra_g, 0.0))])
            self._T = (T, c)
        return self._T

    def extended_rigid(self, origin=(0.0, 0.0, 0.0)) -> np.ndarray:
        """(n_dof, 6) unit translations and rotations about `origin` of every extended DOF (not reduced): the mesh nodes and
        the displacement node of every pair move rigidly, the rotation node of a pair carries the rotation."""
        X = self.dm.nodes if self.sysm is None else np.vstack([self.dm.nodes, self.sysm.con.extra_xyz])
        R = cs.rigid_motions(X - np.asarray(origin, float)).reshape(-1, 3, 6)
        if self.sysm is not None:
            rot = len(self.dm.nodes) + 1 + 2 * np.arange(self.sysm.con.n_extra // 2)
            R[rot] = 0.0
            R[rot, :, 3:] = np.eye(3)
        return R.reshape(-1, 6)

    def block_forces(self, U: np.ndarray, labels=None) -> np.ndarray:
        """Forces A u (n_dof, m) of the stiffness blocks (of the label indices `labels`, None = all) for the displacements
        U (3 n_mesh or n_dof, m)."""
        A = self.block_matrix("K", labels)
        Ue = np.zeros((len(self.free), U.shape[1]))
        Ue[:len(U)] = U
        return np.asarray(A @ Ue)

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
            d = mk.consistent(dm.nodes, dm.tets, dm.density, 3, self.free, self.indptr, self.indices)
        else:
            d = self.sysm.mass(dm.nodes, dm.tets, dm.density)
            if len(self.sysm.con.beam_dofs):
                d = d.copy()                                           # the shared matrix is read-only
                self.sysm.add_beams(self.sysm.con.beam_m, d)
        if self.mblocks is not None:
            T, _ = self.block_map()
            P = (T.T @ self.block_matrix("M") @ T).tocsr()
            d = d + bk.insert_upper(self.indptr, self.indices, P, "mass")
        return d

    def _block_lumped(self) -> sp.csr_matrix | None:
        """The lumped mass of the blocks on the extended DOFs: blocks on mesh DOFs by HRZ per component, the rest exact."""
        if self.mblocks is None:
            return None
        n_dof, n3 = len(self.free), self.n3
        A = self.block_matrix("M")
        if A[:n3, n3:].nnz:
            raise SpaceError("a mass block couples mesh DOFs with the reference points (it cannot be lumped)")
        mesh = A[:n3, :n3].tocsr()
        d = mesh.diagonal()
        diag = np.zeros(n3)
        for c in range(3):
            r = np.zeros(n3)
            r[c::3] = 1.0
            total = float(r @ (mesh @ r))
            s = d[c::3].sum()
            if total > 0 and s > 0:
                diag[c::3] = d[c::3] * (total / s)
        return (sp.diags(np.concatenate([diag, np.zeros(n_dof - n3)])) + sp.bmat(
            [[sp.csr_matrix((n3, n3)), None], [None, A[n3:, n3:]]])).tocsr()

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
        Bl = self._block_lumped()
        if self.sysm is None:
            if Bl is not None:
                m = m + Bl.diagonal()[:self.n3]
            return m[self.mask]
        s = self.sysm
        ML = (s.M.T @ sp.diags(m) @ s.M).tocsr()
        if Bl is not None:
            T, _ = self.block_map()
            ML = (ML + T.T @ Bl @ T).tocsr()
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
        if self.sysm is None or accel is None:
            return out
        a = np.asarray(accel, float).reshape(3, nc)
        if self.mblocks is not None:                          # mass blocks on the reference points (point masses)
            f = self.block_matrix("M") @ (self.extended_rigid()[:, :3] @ a)
            f[:self.n3] = 0.0                                      # the mesh part is a nodal load of the case (`Context.add_acceleration`)
            T, _ = self.block_map()
            out += np.asarray(T.T @ f)
        if not len(self.sysm.con.beam_dofs):
            return out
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
        b, m = fg.shape[0], fg.shape[2]                                     # T = kron(I_4, R) by its four 3 x 3 blocks
        return np.einsum("bkl,bjlc->bjkc", con.beam_R, fg.reshape(b, 4, 3, m)).reshape(b, 12, m)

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

