"""Constraint equations between nodes: master-slave elimination, extra nodes and beam elements on them.

A dependent DOF of the mesh follows its masters: u_d = sum_k a_dk u_k + c_d. The masters are free DOFs of the mesh,
constrained DOFs of the mesh (their prescribed value moves into the offset) or DOFs of the extra nodes (points outside the
mesh, numbered after the mesh nodes; they are always free). With u = T w + c the system is T^T K T w = T^T (F - K c): it
stays symmetric positive definite, so rslab factors it as before (no Lagrange multipliers, no penalty).

The elimination runs element by element like the one of the supports (`feab.kernel.assembly`): every mesh DOF has a
row of the map M (reduced unknowns -> mesh DOF) and an offset; a free DOF is the row (its index, 1), a constrained DOF
the empty row with the offset g. Beam elements on the extra nodes (the bolts) are added as 12 x 12 blocks.

Rigid body (`Builder.rigid_body`): every node of a face u = u_ref + theta x (x - p) from a pair of extra nodes
(displacement, rotation) at the point p.

Beam initial elongation (bolt preload, free thermal elongation): an element with the axial stiffness k = EA/L and the
initial elongation g carries N = k (e . (u_b - u_a) - g); g enters as the load k g B, B = (-e, 0, e, 0) on the DOFs of
the element.

Rigid mass on a reference point (`rigid_mass`): a body of mass m with its centre of gravity at p + r and the inertia
J_cg follows the rigid motion of the pair (u_p, theta): u_cg = u_p + theta x r = A (u_p, theta), A = [I, -[r]x]. Its
6 x 6 mass is m A^T A + diag(0, J_cg) (exact for a rigid body).
"""
from __future__ import annotations

import dataclasses as dc

import numba as nb
import numpy as np
import scipy.sparse as sp

from feab.kernel.assembly import ElementError, _find, add_blocks, dof_pattern, element_K, free_numbering, node_pattern
from feab.kernel.cache import memo
from feab.kernel.elements import TET_DN4, TET_DN64, TET_MREF, TET_N64, TET_W4, TET_W64, TET_WSUM
from feab.kernel.mass import _element_m

PREFIX = "con_"
FIELDS = ("extra_xyz", "dep", "ptr", "col", "val", "c", "beam_dofs", "beam_k", "beam_R", "beam_axial", "beam_preload",
          "beam_m", "beam_kg")
OPTIONAL = ("beam_m", "beam_kg")       # older files: zero blocks


class ConstraintError(ValueError):
    """Constraint equations that cannot be eliminated (a node in two rigid bodies, a dependent DOF that is also constrained ...)."""


@dc.dataclass
class Constraints:
    n_mesh: int
    extra_xyz: np.ndarray        # (nx, 3) extra nodes (pairs: displacement 2i, rotation 2i + 1)
    dep: np.ndarray              # (m,) dependent mesh DOFs
    ptr: np.ndarray              # (m + 1,) rows of A (CSR)
    col: np.ndarray              # master DOFs (extended numbering: 3 node + component, extra nodes after the mesh)
    val: np.ndarray              # coefficients
    c: np.ndarray                # (m,) offsets
    beam_dofs: np.ndarray        # (b, 12) DOFs of the beam elements (u_a, theta_a, u_b, theta_b) on extra nodes
    beam_k: np.ndarray           # (b, 12, 12) stiffness in global axes
    beam_R: np.ndarray           # (b, 3, 3) rows = local axes x (along the beam), y, z
    beam_axial: np.ndarray       # (b,) EA/L
    beam_preload: np.ndarray     # (b,) required axial force of the preload case; NaN = no condition
    beam_m: np.ndarray = None    # (b, 12, 12) consistent mass in global axes (eigen analyses)
    beam_kg: np.ndarray = None   # (b, 12, 12) geometric stiffness of a unit axial force (1 N tension) in global axes

    def __post_init__(self):
        for k in OPTIONAL:
            if getattr(self, k) is None:
                setattr(self, k, np.zeros((len(self.beam_dofs), 12, 12)))

    @property
    def n_extra(self) -> int:
        return len(self.extra_xyz)

    @property
    def n_dof(self) -> int:
        return 3 * (self.n_mesh + self.n_extra)

    def to_arrays(self) -> dict[str, np.ndarray]:
        return {PREFIX + k: np.asarray(getattr(self, k)) for k in FIELDS}

    @classmethod
    def from_arrays(cls, arrays: dict, n_mesh: int) -> "Constraints | None":
        if PREFIX + "dep" not in arrays:
            return None
        return cls(n_mesh, *(np.asarray(arrays[PREFIX + k]) if PREFIX + k in arrays else None for k in FIELDS))

    def validate(self, fixed: np.ndarray) -> None:
        """A DOF dependent twice, a dependent master, a dependent DOF that is also constrained -> ConstraintError."""
        u, cnt = np.unique(self.dep, return_counts=True)
        if (cnt > 1).any():
            d = int(u[cnt > 1][0])
            raise ConstraintError(f"node {d // 3} is in two constraint equations (for example two rigid bodies share it)")
        isdep = np.zeros(self.n_dof, bool)
        isdep[self.dep] = True
        if isdep[self.col].any():
            d = int(self.col[isdep[self.col]][0])
            raise ConstraintError(f"node {d // 3} is dependent and also the master of another constraint equation")
        hit = fixed[self.dep]
        if hit.any():
            d = int(self.dep[hit][0])
            raise ConstraintError(f"node {d // 3} is in a rigid body and also held by a support (a node is either dependent or constrained)")


class Builder:
    """Collects rigid bodies and beam elements while the features are discretized (`Context.constraint_builder`)."""

    def __init__(self, nodes: np.ndarray):
        self.nodes = nodes
        self.extra: list[np.ndarray] = []
        self.rows: list[tuple[int, list[tuple[int, float]]]] = []
        self.owner: dict[int, str] = {}
        self.beams: list[dict] = []
        self.bodies: list[dict] = []        # rigid bodies that expand with a temperature change (nodes, point, alpha)

    def rigid_body(self, idx: np.ndarray, point, label: str, alpha=None) -> int:
        """The nodes `idx` follow u = u_ref + theta x (x - p) of a new pair of extra nodes at p. -> the index of the pair.
        `alpha` (scalar or per node of `idx`) = the body expands with a temperature change: in a load case with the mean
        temperature change dT of its nodes, u = u_ref + theta x (x - p) + alpha dT (x - p) (`thermal_offsets`)."""
        for n in idx:
            other = self.owner.get(int(n))
            if other is not None:
                raise ConstraintError(f"node {int(n)} is in two rigid bodies ({other!r} and {label!r}): the faces touch")
            self.owner[int(n)] = label
        pair = len(self.extra) // 2
        p = np.asarray(point, float)
        self.extra += [p, p]
        nm = len(self.nodes)
        e0, e1 = 3 * (nm + 2 * pair), 3 * (nm + 2 * pair + 1)
        r = self.nodes[idx] - p
        if alpha is not None:
            self.bodies.append({"nodes": np.asarray(idx, np.int64), "r": r.copy(),
                                "alpha": np.broadcast_to(np.asarray(alpha, float), (len(idx),)).copy()})
        for n, (rx, ry, rz) in zip(idx, r):
            self.rows.append((3 * n + 0, [(e0 + 0, 1.0), (e1 + 1, rz), (e1 + 2, -ry)]))
            self.rows.append((3 * n + 1, [(e0 + 1, 1.0), (e1 + 2, rx), (e1 + 0, -rz)]))
            self.rows.append((3 * n + 2, [(e0 + 2, 1.0), (e1 + 0, ry), (e1 + 1, -rx)]))
        return pair

    def beam(self, pair_a: int, pair_b: int, K: np.ndarray, R: np.ndarray, axial: float, preload: float | None,
             M: np.ndarray | None = None, KG: np.ndarray | None = None, thermal: dict | None = None, **meta) -> int:
        """A beam element between the points of two rigid bodies (K in global axes, DOFs u_a theta_a u_b theta_b);
        M = its consistent mass (with the rigid masses on its end points), KG = its geometric stiffness per 1 N of axial
        tension (both global, None = zero); thermal = {"alpha_L": alpha L [mm/K], "nodes": mesh nodes} = the free thermal
        elongation alpha L x the mean temperature change of those nodes (None = the beam does not expand)."""
        nm = len(self.nodes)
        dofs = np.concatenate([3 * (nm + 2 * p + j) + np.arange(3) for p in (pair_a, pair_b) for j in (0, 1)])
        self.beams.append({"dofs": dofs, "K": np.asarray(K, float), "R": np.asarray(R, float), "axial": float(axial),
                           "preload": np.nan if preload is None else float(preload), "meta": meta,
                           "M": np.zeros((12, 12)) if M is None else np.asarray(M, float),
                           "KG": np.zeros((12, 12)) if KG is None else np.asarray(KG, float),
                           "thermal": None if thermal is None else {"alpha_L": float(thermal["alpha_L"]),
                                                                    "nodes": np.asarray(thermal["nodes"], np.int64)}})
        return len(self.beams) - 1

    def thermal_offsets(self, dT: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(dofs (m,), offsets (m, nc)) of the expanding rigid bodies for the nodal temperature changes dT (n, nc):
        alpha_n dT_mean (x_n - p), dT_mean = the mean of the body's nodes per case. Free thermal expansion of the part
        under a rigid face then stays stress free."""
        if not self.bodies:
            return np.zeros(0, np.int64), np.zeros((0, dT.shape[1]))
        dofs, offs = [], []
        for b in self.bodies:
            dTm = dT[b["nodes"]].mean(axis=0)                                  # (nc,)
            off = (b["alpha"][:, None] * b["r"])[:, :, None] * dTm[None, None, :]   # (k, 3, nc)
            dofs.append((3 * b["nodes"][:, None] + np.arange(3)).ravel())
            offs.append(off.reshape(-1, dT.shape[1]))
        return np.concatenate(dofs), np.concatenate(offs)

    def finish(self, fixed: np.ndarray) -> Constraints:
        nb_ = len(self.beams)
        dep = np.array([r[0] for r in self.rows], np.int64)
        ptr = np.zeros(len(self.rows) + 1, np.int64)
        np.cumsum([len(r[1]) for r in self.rows], out=ptr[1:])
        con = Constraints(
            len(self.nodes), np.asarray(self.extra, float).reshape(-1, 3), dep, ptr,
            np.array([k for r in self.rows for k, _ in r[1]], np.int64), np.array([v for r in self.rows for _, v in r[1]], float),
            np.zeros(len(dep)), np.array([b["dofs"] for b in self.beams], np.int64).reshape(nb_, 12),
            np.array([b["K"] for b in self.beams]).reshape(nb_, 12, 12), np.array([b["R"] for b in self.beams]).reshape(nb_, 3, 3),
            np.array([b["axial"] for b in self.beams]), np.array([b["preload"] for b in self.beams]),
            np.array([b["M"] for b in self.beams]).reshape(nb_, 12, 12), np.array([b["KG"] for b in self.beams]).reshape(nb_, 12, 12))
        con.validate(fixed)
        return con


def rigid_motions(nodes: np.ndarray) -> np.ndarray:
    """(3n, 6) unit translations x y z and rotations about the origin rx ry rz of the points `nodes`."""
    n = len(nodes)
    R = np.zeros((n, 3, 6))
    R[:, 0, 0] = R[:, 1, 1] = R[:, 2, 2] = 1.0
    x, y, z = nodes[:, 0], nodes[:, 1], nodes[:, 2]
    R[:, 1, 3], R[:, 2, 3] = -z, y
    R[:, 0, 4], R[:, 2, 4] = z, -x
    R[:, 0, 5], R[:, 1, 5] = -y, x
    return R.reshape(3 * n, 6)


def axes(e) -> np.ndarray:
    """(3, 3) rows = local axes x = e, y, z of a beam along e."""
    e = np.asarray(e, float) / np.linalg.norm(e)
    t = np.cross(e, [1.0, 0, 0] if abs(e[0]) < 0.9 else [0, 1.0, 0])
    t /= np.linalg.norm(t)
    return np.stack([e, t, np.cross(e, t)])


def rigid_mass(m: float, r, J_cg=None) -> np.ndarray:
    """(6, 6) mass of a rigid body (mass m, CG at the offset r from the reference point, inertia J_cg (3, 3) about its
    CG, None = a point mass) on the DOFs (u_p, theta) of the reference point."""
    r = np.asarray(r, float)
    S = np.array([[0.0, -r[2], r[1]], [r[2], 0.0, -r[0]], [-r[1], r[0], 0.0]])   # S w = r x w
    A = np.hstack([np.eye(3), -S])
    out = m * A.T @ A
    if J_cg is not None:
        out[3:, 3:] += np.asarray(J_cg, float)
    return out


def to_global(K_loc: np.ndarray, R: np.ndarray) -> np.ndarray:
    """K_glob = T^T K_loc T with T = diag(R, R, R, R)."""
    T = np.kron(np.eye(4), R)
    return T.T @ K_loc @ T


# ------------------------------------------------------------------------------------------------ assembly
@nb.njit(cache=True)
def _assemble_mapped(nodes, tets, mat_of, Ctab, mptr, mcol, mval, moff, indptr, indices, data, rhs, DN4, w):
    """Add T_e^T Ke T_e of every element: mesh DOF d -> reduced unknowns mcol[mptr[d]:mptr[d+1]] (coefficients mval) +
    offset moff[d]; rhs -= T^T Ke (offsets). Returns the smallest det J."""
    X = np.empty((10, 3))
    Ke = np.empty((30, 30))
    G = np.empty((3, 10))
    CBt = np.empty((30, 6))
    dof = np.empty(30, np.int64)
    dmin = 1e300
    for e in range(tets.shape[0]):
        for i in range(10):
            n = tets[e, i]
            for c in range(3):
                X[i, c] = nodes[n, c]
                dof[3 * i + c] = 3 * n + c
        d = element_K(X, Ctab[mat_of[e]], DN4, w, Ke, G, CBt)
        if d < dmin:
            dmin = d
        for i in range(30):
            di = dof[i]
            for p in range(mptr[di], mptr[di + 1]):
                ri, ai = mcol[p], mval[p]
                for j in range(30):
                    dj = dof[j]
                    kij = ai * Ke[i, j]
                    if moff[dj] != 0.0:
                        rhs[ri] -= kij * moff[dj]
                    for q in range(mptr[dj], mptr[dj + 1]):
                        rj = mcol[q]
                        if rj >= ri:
                            data[_find(indices, indptr[ri], indptr[ri + 1], rj)] += kij * mval[q]
    return dmin


@nb.njit(cache=True)
def _assemble_mapped_M(nodes, tets, coef, mptr, mcol, mval, indptr, indices, data, N64, DN64, w64, Mref, wsum):
    """Add T_e^T M_e T_e of the consistent mass of every element (coef = density per element) on the reduced pattern: the mass
    couples equal components of two nodes (M_e = m_e (x) I3), so mesh DOF d = 3 node + a only meets 3 node' + a."""
    X = np.empty((10, 3))
    me = np.empty((10, 10))
    for e in range(tets.shape[0]):
        if coef[e] == 0.0:
            continue
        for i in range(10):
            for c in range(3):
                X[i, c] = nodes[tets[e, i], c]
        _element_m(X, N64, DN64, w64, Mref, wsum, me)
        for i in range(10):
            for a in range(3):
                di = 3 * tets[e, i] + a
                for p in range(mptr[di], mptr[di + 1]):
                    ri, ai = mcol[p], mval[p]
                    for j in range(10):
                        dj = 3 * tets[e, j] + a
                        mij = ai * (coef[e] * me[i, j])
                        for q in range(mptr[dj], mptr[dj + 1]):
                            rj = mcol[q]
                            if rj >= ri:
                                data[_find(indices, indptr[ri], indptr[ri + 1], rj)] += mij * mval[q]


@dc.dataclass
class System:
    """The reduced system of a mesh with constraint equations."""
    con: Constraints
    free: np.ndarray             # (n_dof,) extended free numbering; -1 = constrained or dependent
    M: sp.csr_matrix             # (3 n_mesh, nr) mesh DOFs from the reduced unknowns
    off: np.ndarray              # (3 n_mesh,) offsets: prescribed values and the fixed masters of dependent DOFs
    indptr: np.ndarray
    indices: np.ndarray
    data: np.ndarray
    rhs_g: np.ndarray            # (nr,) -T^T K off
    con_nodes: np.ndarray = None # (n_mesh, 3) mesh node coordinates (rigid motions)

    @property
    def nr(self) -> int:
        return len(self.rhs_g)

    def rhs(self, F: np.ndarray, homogeneous: bool = False) -> np.ndarray:
        """Mesh loads F (3n, nc) -> T^T F (+ the terms of the prescribed values unless homogeneous)."""
        B = self.M.T @ F
        return B if homogeneous else B + self.rhs_g[:, None]

    def elongation_loads(self, beams) -> np.ndarray:
        """(nr, len(beams)): the load k B of a unit initial elongation of each beam (homogeneous right-hand sides)."""
        B = np.zeros((self.nr, len(beams)))
        for j, i in enumerate(beams):
            f = self.con.beam_axial[i] * np.concatenate([-self.con.beam_R[i, 0], np.zeros(3), self.con.beam_R[i, 0], np.zeros(3)])
            B[self.free[self.con.beam_dofs[i]], j] += f
        return B

    def extended(self, X: np.ndarray, homogeneous=None) -> np.ndarray:
        """Reduced solutions X (nr, nc) -> all DOFs (n_dof, nc); `homogeneous` (nc,) bool = columns without offsets."""
        n3 = 3 * self.con.n_mesh
        U = np.zeros((self.con.n_dof, X.shape[1]))
        U[:n3] = self.M @ X
        off = np.repeat(self.off[:, None], X.shape[1], axis=1)
        if homogeneous is not None:
            off[:, np.asarray(homogeneous, bool)] = 0.0
        U[:n3] += off
        ex = self.free[n3:]
        U[n3:] = X[ex]
        return U

    def beam_forces(self, U: np.ndarray, gaps: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Forces of the beams on their end nodes: (global (b, 12, nc), local (b, 12, nc)) = K u_e - k g B, g (b, nc)."""
        con = self.con
        ue = U[con.beam_dofs]                                       # (b, 12, nc)
        fg = np.einsum("bij,bjc->bic", con.beam_k, ue)
        e = con.beam_R[:, 0]
        kg = con.beam_axial[:, None] * gaps                         # (b, nc)
        fg[:, 0:3] += e[:, :, None] * kg[:, None, :]
        fg[:, 6:9] -= e[:, :, None] * kg[:, None, :]
        T = np.stack([np.kron(np.eye(4), R) for R in con.beam_R]) if len(con.beam_R) else np.zeros((0, 12, 12))
        return fg, np.einsum("bij,bjc->bic", T, fg)

    def rigid_motions(self, origin=(0.0, 0.0, 0.0)) -> np.ndarray:
        """(nr, 6) unit translations x y z and rotations rx ry rz about `origin` in the reduced unknowns: the mesh DOFs
        move rigidly, the displacement extra node of a pair at p moves like a mesh point at p, the rotation extra node
        carries the rotation. T r = the rigid motion of every free and dependent mesh DOF (constrained DOFs: 0)."""
        R = rigid_motions(np.vstack([self.con_nodes, self.con.extra_xyz]) - np.asarray(origin, float)).reshape(-1, 3, 6)
        rot = self.con.n_mesh + 1 + 2 * np.arange(self.con.n_extra // 2)
        R[rot] = 0.0
        R[rot, :, 3:] = np.eye(3)
        R = R.reshape(-1, 6)
        out = np.zeros((self.nr, 6))
        keep = self.free >= 0
        out[self.free[keep]] = R[keep]
        return out

    def mass(self, nodes, tets, coef) -> np.ndarray:
        """Data of T^T M T of the consistent tet10 mass (coef = density per element) on the reduced pattern, added element by
        element (no matrix of all the mesh DOFs, no sparse products); shared in the worker (`feab.kernel.cache`), so read-only.
        The beam blocks are not in it (`add_beams`)."""
        def make():
            data = np.zeros(len(self.indices))
            _assemble_mapped_M(nodes, tets.astype(np.int64), np.asarray(coef, float), self.M.indptr.astype(np.int64),
                               self.M.indices.astype(np.int64), self.M.data, self.indptr, self.indices, data, TET_N64, TET_DN64,
                               TET_W64, TET_MREF, TET_WSUM)
            return data
        return memo("Mc", (nodes, tets, coef, self.M.indptr, self.M.indices, self.M.data, self.indptr, self.indices), make)

    def project(self, ptr0: np.ndarray, idx0: np.ndarray, data0: np.ndarray) -> np.ndarray:
        """Data of T^T A T on the reduced pattern for a symmetric A of the mesh DOFs given by its upper CSR of ALL
        3 n_mesh DOFs (`all_dof_pattern`); the extra DOFs get nothing (beam blocks: `add_beams`)."""
        n3 = 3 * self.con.n_mesh
        U = sp.csr_matrix((data0, idx0, ptr0), shape=(n3, n3))
        A = (U + U.T - sp.diags(U.diagonal())).tocsr()
        P = sp.triu((self.M.T @ A @ self.M).tocsr()).tocsr()
        P.sum_duplicates()
        P.sort_indices()
        nr = np.int64(self.nr)
        key = np.repeat(np.arange(nr, dtype=np.int64), np.diff(P.indptr)) * nr + P.indices
        pkey = np.repeat(np.arange(nr, dtype=np.int64), np.diff(self.indptr)) * nr + self.indices
        pos = np.searchsorted(pkey, key)
        if len(key) and (pos.max() >= len(pkey) or not np.array_equal(pkey[pos], key)):
            raise ConstraintError("the reduced matrix has an entry outside the pattern of T^T K T")
        out = np.zeros(len(self.indices))
        out[pos] = P.data
        return out

    def add_beams(self, blocks: np.ndarray, data: np.ndarray, scale: np.ndarray | None = None) -> None:
        """data += the beam blocks (b, 12, 12) (times `scale` (b,), e.g. the axial forces for K_G) on their extra DOFs."""
        if not len(blocks):
            return
        b = np.asarray(blocks, float)
        if scale is not None:
            b = b * np.asarray(scale, float)[:, None, None]
        add_blocks(self.con.beam_dofs, b, self.free, np.zeros(self.con.n_dof), self.indptr, self.indices, data,
                   np.zeros(self.nr))

    def residual(self, R_mesh: np.ndarray, beam_global: np.ndarray) -> np.ndarray:
        """Residual of the reduced equations: T^T (F_int - F) + the beam end forces on the extra unknowns -> (nr, nc)."""
        r = self.M.T @ R_mesh
        for i, d in enumerate(self.con.beam_dofs):
            r[self.free[d]] += beam_global[i]
        return r


def assemble(nodes, tets, mat_of, Ctab, fixed: np.ndarray, g: np.ndarray, con: Constraints) -> System:
    """The reduced upper CSR of T^T K T, its right-hand side terms and the map of the mesh DOFs. The same inputs in one compute
    worker return the same (shared, read-only) arrays: `feab.kernel.cache`."""
    key = (nodes, tets, mat_of, Ctab, fixed, g, con.n_mesh, *(getattr(con, k) for k in FIELDS))
    free, M, off, indptr, indices, data, rhs_g = memo("Kc", key, lambda: _assemble_parts(nodes, tets, mat_of, Ctab, fixed, g, con))
    return System(con, free, M, off, indptr, indices, data, rhs_g, np.asarray(nodes, float))


def _assemble_parts(nodes, tets, mat_of, Ctab, fixed, g, con: Constraints) -> tuple:
    nn, n3 = len(nodes), 3 * len(nodes)
    con.validate(fixed)
    fixed_ext = np.concatenate([fixed, np.zeros(3 * con.n_extra, bool)])
    fixed_ext[con.dep] = True
    free = free_numbering(fixed_ext)
    nr = int((free >= 0).sum())
    g_ext = np.concatenate([g, np.zeros(3 * con.n_extra)])
    # the map: free mesh DOFs -> themselves; dependent DOFs -> their free masters, fixed masters into the offset
    rows_d = np.repeat(con.dep, np.diff(con.ptr))
    mf = free[con.col]
    off = np.where(fixed, g, 0.0)
    off[con.dep] = con.c
    np.add.at(off, rows_d[mf < 0], con.val[mf < 0] * g_ext[con.col[mf < 0]])
    own = np.nonzero(free[:n3] >= 0)[0]
    keep = mf >= 0
    M = sp.csr_matrix((np.concatenate([np.ones(len(own)), con.val[keep]]),
                       (np.concatenate([own, rows_d[keep]]), np.concatenate([free[own], mf[keep]]))), shape=(n3, nr))
    M.sum_duplicates()
    M.sort_indices()
    # pattern: elements touching a dependent node couple all their nodes with the masters' nodes; beams couple their 4 nodes
    masters: dict[int, set[int]] = {}
    for d, m in zip(rows_d, con.col):
        masters.setdefault(int(d) // 3, set()).add(int(m) // 3)
    isdep = np.zeros(nn, bool)
    isdep[list(masters)] = True
    lo, hi = [], []
    for t in tets[isdep[tets].any(axis=1)]:
        s = sorted(set(t.tolist()).union(*(masters.get(int(n), ()) for n in t)))
        a, b = np.triu_indices(len(s))
        lo.append(np.asarray(s)[a])
        hi.append(np.asarray(s)[b])
    for d in con.beam_dofs:
        s = np.unique(d // 3)
        a, b = np.triu_indices(len(s))
        lo.append(s[a])
        hi.append(s[b])
    extra = (np.concatenate(lo), np.concatenate(hi)) if lo else None
    nptr, ncol = node_pattern(nn + con.n_extra, tets, extra)
    indptr, indices = dof_pattern(nn + con.n_extra, nptr, ncol, free, 3)
    data = np.zeros(len(indices))
    rhs_g = np.zeros(nr)
    dmin = _assemble_mapped(nodes, tets.astype(np.int64), mat_of.astype(np.int64), Ctab, M.indptr.astype(np.int64),
                            M.indices.astype(np.int64), M.data, off, indptr, indices, data, rhs_g, TET_DN4, TET_W4)
    if not dmin > 0:
        raise ElementError(f"inverted or degenerate element (smallest Jacobian {dmin:.3g})")
    if len(con.beam_dofs):
        add_blocks(con.beam_dofs, con.beam_k, free, g_ext, indptr, indices, data, rhs_g)
    return free, M, off, indptr, indices, data, rhs_g


def all_dof_pattern(n_mesh: int, tets: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(free = arange, indptr, indices) of the upper CSR of ALL 3 n_mesh DOFs of the mesh (no support, no constraint)."""
    free = np.arange(3 * n_mesh, dtype=np.int64)
    nptr, ncol = node_pattern(n_mesh, tets)
    indptr, indices = dof_pattern(n_mesh, nptr, ncol, free, 3)
    return free, indptr, indices


def preload_gaps(C: np.ndarray, F_V: np.ndarray) -> np.ndarray:
    """Initial elongations g of the cut beams that give the axial forces N = F_V: C g = F_V, C_ij = force in beam i per
    unit elongation of beam j (symmetric negative definite for a stable structure)."""
    C = np.asarray(C, float)
    if C.shape[0] == 0:
        return np.zeros(0)
    sym = np.abs(C - C.T).max() / max(np.abs(C).max(), 1e-300)
    if sym > 1e-6:
        raise ConstraintError(f"the preload matrix is not symmetric ({sym:.1e}): the unit states do not belong to this matrix")
    if not (np.linalg.eigvalsh(0.5 * (C + C.T)) < 0).all():
        raise ConstraintError("the preload cannot be applied: the structure does not resist the elongation of a bolt "
                              "(a bolt is the only connection of a part)")
    return np.linalg.solve(C, np.asarray(F_V, float))
