"""Constraint equations between nodes: master-slave elimination, extra nodes and beam elements on them.

A dependent DOF of the mesh follows its masters: u_d = sum_k a_dk u_k + c_d. The masters are free DOFs of the mesh,
constrained DOFs of the mesh (their prescribed value moves into the offset) or DOFs of the extra nodes (points outside the
mesh, numbered after the mesh nodes; they are always free). With u = T w + c the system is T^T K T w = T^T (F - K c): it
stays symmetric positive definite, so rslab factors it as before (no Lagrange multipliers, no penalty).

The elimination runs element by element like the one of the supports (`feab.kernel.assembly`): every mesh DOF has a
row of the map M (reduced unknowns -> mesh DOF) and an offset; a free DOF is the row (its index, 1), a constrained DOF
the empty row with the offset g. Beam elements on the extra nodes (the bolts) are added as 12 x 12 blocks.

Rigid body (`Builder.rigid_body`): every node of a face u = u_ref + theta x (x - p) from a pair of extra nodes
(displacement, rotation) at the point p. With `fixed` a component of a face node that a support holds already stays held
(it is not made dependent), so a rigid face may touch a support.

Held extra DOFs (`Builder.hold`, remote supports and remote displacements): a component of the displacement or of the
rotation of a reference point gets a prescribed value. Like a held mesh DOF it is no unknown: a dependent DOF that names it
as a master takes coefficient x value into its offset (`extra_fixed`, `extra_g`).

General equations (`Builder.equation`, supports in local axes): u_d = sum a_k u_k + c with mesh masters and an offset c.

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

from feab.kernel.assembly import (ElementError, _batch_K, _find, add_blocks, chunks, dof_pattern, free_numbering,
                                   group_pairs_csr, node_pattern, owners)
from feab.kernel.cache import memo
from feab.kernel.elements import TET_DN4, TET_DN64, TET_MREF, TET_N64, TET_W4, TET_W64, TET_WSUM
from feab.kernel.mass import batch_m

PREFIX = "con_"
FIELDS = ("extra_xyz", "dep", "ptr", "col", "val", "c", "beam_dofs", "beam_k", "beam_R", "beam_axial", "beam_preload",
          "beam_m", "beam_kg", "extra_fixed", "extra_g")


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
    extra_fixed: np.ndarray = None   # (3 nx,) held DOFs of the extra nodes (remote supports)
    extra_g: np.ndarray = None       # (3 nx,) their prescribed values

    def __post_init__(self):
        for k in ("beam_m", "beam_kg"):
            if getattr(self, k) is None:
                setattr(self, k, np.zeros((len(self.beam_dofs), 12, 12)))
        self.extra_fixed = np.zeros(3 * len(self.extra_xyz), bool) if self.extra_fixed is None else np.asarray(self.extra_fixed, bool)
        self.extra_g = np.zeros(3 * len(self.extra_xyz)) if self.extra_g is None else np.asarray(self.extra_g, float)

    def homogeneous(self) -> "Constraints":
        """The same constraints with the held extra DOFs at 0 and no offsets (eigen analyses, perturbations)."""
        return dc.replace(self, extra_g=np.zeros_like(self.extra_g), c=np.zeros_like(self.c))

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
        self.rows: list[tuple[int, list[tuple[int, float]], float]] = []     # (dependent DOF, [(master, coefficient)], offset)
        self.owner: dict[int, str] = {}
        self.dep_owner: dict[int, str] = {}  # dependent mesh DOF -> the feature that made it dependent
        self.held: dict[int, float] = {}     # extra DOF (extended numbering) -> prescribed value
        self.beams: list[dict] = []
        self.bodies: list[dict] = []        # rigid bodies that expand with a temperature change (nodes, point, alpha)

    def rigid_body(self, idx: np.ndarray, point, label: str, alpha=None, fixed: np.ndarray | None = None) -> int:
        """The nodes `idx` follow u = u_ref + theta x (x - p) of a new pair of extra nodes at p. -> the index of the pair.
        `alpha` (scalar or per node of `idx`) = the body expands with a temperature change: in a load case with the mean
        temperature change dT of its nodes, u = u_ref + theta x (x - p) + alpha dT (x - p) (`thermal_offsets`).
        `fixed` (3n bool, the supports so far): a held component of a face node stays held and is not made dependent."""
        ids = np.asarray(idx, np.int64).ravel().tolist()
        if (len(set(ids)) != len(ids) or not self.owner.keys().isdisjoint(ids)
                or not self.dep_owner.keys().isdisjoint([3 * n + c for n in ids for c in range(3)])):
            for n in ids:                                    # a clash: the first one in the order of `idx` is reported
                other = self.owner.get(n)
                if other is not None:
                    raise ConstraintError(f"node {n} is in two rigid bodies ({other!r} and {label!r}): the faces touch")
                for c in range(3):
                    o = self.dep_owner.get(3 * n + c)
                    if o is not None:
                        raise ConstraintError(f"node {n} of {label!r} is already tied by {o!r}")
                self.owner[n] = label
        self.owner.update(dict.fromkeys(ids, label))
        pair = len(self.extra) // 2
        p = np.asarray(point, float)
        self.extra += [p, p]
        nm = len(self.nodes)
        e0, e1 = 3 * (nm + 2 * pair), 3 * (nm + 2 * pair + 1)
        r = self.nodes[idx] - p
        if alpha is not None:
            self.bodies.append({"nodes": np.asarray(idx, np.int64), "r": r.copy(),
                                "alpha": np.broadcast_to(np.asarray(alpha, float), (len(idx),)).copy()})
        held = (np.zeros((len(ids), 3), bool) if fixed is None else
                np.asarray(fixed)[3 * np.asarray(ids, np.int64)[:, None] + np.arange(3)]).tolist()
        for n, (rx, ry, rz), h in zip(ids, r.tolist(), held):
            for c, terms in ((0, [(e0 + 0, 1.0), (e1 + 1, rz), (e1 + 2, -ry)]),
                             (1, [(e0 + 1, 1.0), (e1 + 2, rx), (e1 + 0, -rz)]),
                             (2, [(e0 + 2, 1.0), (e1 + 0, ry), (e1 + 1, -rx)])):
                if not h[c]:
                    self.rows.append((3 * n + c, terms, 0.0))
                    self.dep_owner[3 * n + c] = label
        return pair

    def pair_dofs(self, pair: int) -> np.ndarray:
        """(6,) extended DOF numbers of a pair: displacement x y z, rotation x y z."""
        nm = len(self.nodes)
        return np.concatenate([3 * (nm + 2 * pair) + np.arange(3), 3 * (nm + 2 * pair + 1) + np.arange(3)])

    def hold(self, pair: int, values) -> None:
        """Prescribe components of the reference point of a pair: `values` (6,) = ux uy uz rx ry rz [mm, rad], None = free."""
        for d, v in zip(self.pair_dofs(pair), values):
            if v is not None:
                self.held[int(d)] = float(v)

    def equation(self, dep: int, terms: list[tuple[int, float]], c: float, label: str) -> None:
        """u_dep = sum coefficient u_master + c with masters among the mesh DOFs (they must stay independent)."""
        d = int(dep)
        o = self.dep_owner.get(d) or self.owner.get(d // 3)
        if o is not None:
            raise ConstraintError(f"node {d // 3} of {label!r} is already tied by {o!r}")
        self.rows.append((d, [(int(k), float(a)) for k, a in terms], float(c)))
        self.dep_owner[d] = label

    def is_dependent(self, dof: int) -> bool:
        return int(dof) in self.dep_owner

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
        n3, nx = 3 * len(self.nodes), len(self.extra)
        xf, xg = np.zeros(3 * nx, bool), np.zeros(3 * nx)
        for d, v in self.held.items():
            xf[d - n3], xg[d - n3] = True, v
        con = Constraints(
            len(self.nodes), np.asarray(self.extra, float).reshape(-1, 3), dep, ptr,
            np.array([k for r in self.rows for k, _ in r[1]], np.int64), np.array([v for r in self.rows for _, v in r[1]], float),
            np.array([r[2] for r in self.rows], float), np.array([b["dofs"] for b in self.beams], np.int64).reshape(nb_, 12),
            np.array([b["K"] for b in self.beams]).reshape(nb_, 12, 12), np.array([b["R"] for b in self.beams]).reshape(nb_, 3, 3),
            np.array([b["axial"] for b in self.beams]), np.array([b["preload"] for b in self.beams]),
            np.array([b["M"] for b in self.beams]).reshape(nb_, 12, 12), np.array([b["KG"] for b in self.beams]).reshape(nb_, 12, 12),
            xf, xg)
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
@nb.njit(parallel=True, cache=True)
def _scatter_mapped(tets, start, count, mptr, mcol, mval, moff, indptr, indices, data, rhs, Ke_all, own, nt):
    """Add T_e^T Ke T_e of the element matrices Ke_all[:count] (`assembly._batch_K`) in element order: mesh DOF d -> reduced
    unknowns mcol[mptr[d]:mptr[d+1]] (coefficients mval) + offset moff[d]; rhs -= T^T Ke (offsets). Thread t writes the
    reduced rows it owns (`assembly.owners` of the rows), each in element order."""
    for t in nb.prange(nt):
        dof = np.empty(30, np.int64)
        for k in range(count):
            e = start + k
            Ke = Ke_all[k]
            for i in range(10):
                for c in range(3):
                    dof[3 * i + c] = 3 * tets[e, i] + c
            for i in range(30):
                di = dof[i]
                for p in range(mptr[di], mptr[di + 1]):
                    ri, ai = mcol[p], mval[p]
                    if own[ri] != t:
                        continue
                    last = -1                                # the entry of the row used last
                    for j in range(30):
                        dj = dof[j]
                        kij = ai * Ke[i, j]
                        if moff[dj] != 0.0:
                            rhs[ri] -= kij * moff[dj]
                        for q in range(mptr[dj], mptr[dj + 1]):
                            rj = mcol[q]
                            if rj >= ri:
                                if last >= 0 and last + 1 < indptr[ri + 1] and indices[last + 1] == rj:
                                    last += 1                # the next component of a node: the next entry of the row
                                else:
                                    last = _find(indices, indptr[ri], indptr[ri + 1], rj)
                                data[last] += kij * mval[q]


@nb.njit(parallel=True, cache=True)
def _scatter_mapped_M(tets, start, count, coef, mptr, mcol, mval, indptr, indices, data, me_all, own, nt):
    """Add T_e^T M_e T_e of the consistent masses me_all[:count] (`mass.batch_m`, coef = density per element) in element
    order on the reduced pattern, thread t the rows it owns: the mass couples equal components of two nodes
    (M_e = m_e (x) I3), so mesh DOF d = 3 node + a only meets 3 node' + a."""
    for t in nb.prange(nt):
        for k in range(count):
            e = start + k
            if coef[e] == 0.0:
                continue
            me = me_all[k]
            for i in range(10):
                for a in range(3):
                    di = 3 * tets[e, i] + a
                    for p in range(mptr[di], mptr[di + 1]):
                        ri, ai = mcol[p], mval[p]
                        if own[ri] != t:
                            continue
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
        own = ex >= 0
        U[n3:][own] = X[ex[own]]
        if (~own).any():                                       # held DOFs of the reference points: their values
            gx = np.repeat(np.where(self.con.extra_fixed, self.con.extra_g, 0.0)[:, None], X.shape[1], axis=1)
            if homogeneous is not None:
                gx[:, np.asarray(homogeneous, bool)] = 0.0
            U[n3:][~own] = gx[~own]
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
            tets64, cf = tets.astype(np.int64), np.asarray(coef, float)
            mptr, mcol = self.M.indptr.astype(np.int64), self.M.indices.astype(np.int64)
            size, parts = chunks(len(tets64))
            me, (own, nt) = np.empty((size, 10, 10)), owners(self.nr)
            for s, c in parts:
                batch_m(nodes, tets64, s, c, cf, TET_N64, TET_DN64, TET_W64, TET_MREF, TET_WSUM, me)
                _scatter_mapped_M(tets64, s, c, cf, mptr, mcol, self.M.data, self.indptr, self.indices, data, me, own, nt)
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


def assemble(nodes, tets, mat_of, Ctab, fixed: np.ndarray, g: np.ndarray, con: Constraints, groups=None) -> System:
    """The reduced upper CSR of T^T K T, its right-hand side terms and the map of the mesh DOFs. `groups` = node sets
    (extended numbering) that the pattern couples too, with the masters of their dependent nodes (blocks outside the mesh).
    The same inputs in one compute worker return the same (shared, read-only) arrays: `feab.kernel.cache`."""
    groups = [np.unique(np.asarray(s, np.int64)) for s in groups or ()]
    gkey = (np.concatenate(groups), np.array([len(s) for s in groups])) if groups else ()
    key = (nodes, tets, mat_of, Ctab, fixed, g, con.n_mesh, *(getattr(con, k) for k in FIELDS), *gkey)
    free, M, off, indptr, indices, data, rhs_g = memo("Kc", key, lambda: _assemble_parts(nodes, tets, mat_of, Ctab, fixed, g, con,
                                                                                       groups))
    return System(con, free, M, off, indptr, indices, data, rhs_g, np.asarray(nodes, float))


def _assemble_parts(nodes, tets, mat_of, Ctab, fixed, g, con: Constraints, groups=()) -> tuple:
    nn, n3 = len(nodes), 3 * len(nodes)
    con.validate(fixed)
    fixed_ext = np.concatenate([fixed, con.extra_fixed])
    fixed_ext[con.dep] = True
    free = free_numbering(fixed_ext)
    nr = int((free >= 0).sum())
    g_ext = np.concatenate([g, np.where(con.extra_fixed, con.extra_g, 0.0)])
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
    nptr, ncol = node_pattern(nn + con.n_extra, tets, _coupled_pairs(tets, groups, con, rows_d))
    indptr, indices = dof_pattern(nn + con.n_extra, nptr, ncol, free, 3)
    data = np.zeros(len(indices))
    rhs_g = np.zeros(nr)
    tets64, mat64 = tets.astype(np.int64), mat_of.astype(np.int64)
    mptr, mcol = M.indptr.astype(np.int64), M.indices.astype(np.int64)
    size, parts = chunks(len(tets64))
    Ke, dm = np.empty((size, 30, 30)), np.empty(size)
    dmin, (own, nt) = 1e300, owners(nr)
    for s, c in parts:
        _batch_K(nodes, tets64, s, c, mat64, Ctab, TET_DN4, TET_W4, Ke, dm)
        dmin = float(np.fmin.reduce(dm[:c], initial=dmin))
        _scatter_mapped(tets64, s, c, mptr, mcol, M.data, off, indptr, indices, data, rhs_g, Ke, own, nt)
    if not dmin > 0:
        raise ElementError(f"inverted or degenerate element (smallest Jacobian {dmin:.3g})")
    if len(con.beam_dofs):
        add_blocks(con.beam_dofs, con.beam_k, free, g_ext, indptr, indices, data, rhs_g)
    return free, M, off, indptr, indices, data, rhs_g


def _coupled_pairs(tets, groups, con: Constraints, rows_d) -> tuple[np.ndarray, np.ndarray] | None:
    """The node pairs that the pattern couples besides the elements: every element and every group (`groups`) with a dependent
    node couples its nodes and the master nodes of its dependent nodes; every beam couples its 4 nodes."""
    N = con.n_mesh + con.n_extra
    key = np.unique((rows_d // 3) * N + con.col // 3)                 # (dependent node, master node), sorted
    dn, mn = key // N, key % N
    mcount = np.bincount(dn, minlength=N)
    mstart = np.cumsum(mcount) - mcount
    E = tets[(mcount[tets] > 0).any(axis=1)]
    sizes = np.array([E.shape[1]] * len(E) + [len(s) for s in groups], np.int64)
    base = np.concatenate([E.ravel().astype(np.int64), *groups])       # the node sets, then the masters of their nodes
    gid = np.repeat(np.arange(len(sizes)), sizes)
    c = mcount[base]
    tot = np.cumsum(c)
    masters = mn[np.repeat(mstart[base] - (tot - c), c) + np.arange(tot[-1] if len(tot) else 0)]
    g = np.concatenate([gid, np.repeat(gid, c), np.repeat(len(sizes) + np.arange(len(con.beam_dofs)), 12)])
    items = np.concatenate([base, masters, con.beam_dofs.ravel() // 3])[np.argsort(g, kind="stable")]
    if not len(g):
        return None
    ptr = np.concatenate([[0], np.cumsum(np.bincount(g, minlength=len(sizes) + len(con.beam_dofs)))]).astype(np.int64)
    return group_pairs_csr(ptr, items.astype(np.int64))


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
