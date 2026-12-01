"""Element blocks outside the tet10 mesh: small dense stiffness or mass matrices on lists of DOFs.

A block is a symmetric matrix on the DOFs d_b (extended numbering: the mesh DOFs 3 node + component, then the DOFs of the
extra nodes of the constraint equations). Uses: the surface springs of an elastic support (stiffness on the 18 DOFs of a
tri6 face), the non-structural mass of faces (mass on a face), a point mass on the reference point of a rigid face (6 x 6
on the two extra nodes) or carried by the distributing coupling (D M_p D^T on the face DOFs).

Stiffness and mass blocks are two separate sets (`BlockSet`), each with only the matrices that exist. The structural space
(`feab.analyses._space.Space`) adds them to K and to the masses of every analysis that eliminates constraint equations
(the capability "constraints"): A = the sum of the blocks as a sparse matrix of the extended DOFs, then T^T A T on the
unknowns (u = T w + c; no constraint: T selects the free DOFs) and - T^T A c on the right-hand side. A block that is not
`local` (its DOFs are not those of one mesh face, which the tet10 pattern couples already) adds every pair of its nodes to
the sparsity pattern (`node_groups`).

Arrays (prefix blk_K_ / blk_M_): ptr (b+1) and dof = the DOF lists, vptr (b+1) = the offsets of the d x d values in val (row
major), label (b,) = the index of its label in info["blocks"], local (b,).
"""
from __future__ import annotations

import dataclasses as dc

import numpy as np
import scipy.sparse as sp

FIELDS = ("ptr", "dof", "vptr", "val", "label", "local")
MAX_BLOCK = 6000                       # largest block (DOFs): a dense coupling of about 2000 face nodes


class BlockError(ValueError):
    pass


def eigen_modes(A: np.ndarray, rel_tol: float = 1e-12, scale: float = 0.0) -> list[tuple[float, np.ndarray]]:
    """A symmetric positive semi-definite block as a sum of modes, A = sum lambda phi phi^T: [(lambda, phi)] with lambda >
    rel_tol x max(the largest lambda, `scale`). The external solvers get a block this way as springs or masses on auxiliary
    nodes tied by phi . u (CalculiX: SPRING1 + *EQUATION; Nastran: CELAS2 / CONM2 + MPC). BlockError when A has a
    clearly negative eigenvalue."""
    lam, phi = np.linalg.eigh(0.5 * (A + A.T))
    top = max(float(np.abs(lam).max(initial=0.0)), float(scale))
    if top > 0 and lam.min() < -1e-9 * top:
        raise BlockError("a block is not positive semi-definite")
    return [(float(lam[i]), phi[:, i]) for i in range(len(lam)) if lam[i] > rel_tol * top]


@dc.dataclass
class BlockSet:
    ptr: np.ndarray
    dof: np.ndarray
    vptr: np.ndarray
    val: np.ndarray
    label: np.ndarray
    local: np.ndarray

    def __len__(self) -> int:
        return len(self.ptr) - 1

    def to_arrays(self, prefix: str) -> dict[str, np.ndarray]:
        return {prefix + k: getattr(self, k) for k in FIELDS}

    @classmethod
    def from_arrays(cls, arrays: dict, prefix: str) -> "BlockSet | None":
        if prefix + "ptr" not in arrays:
            return None
        return cls(*(np.asarray(arrays[prefix + k]) for k in FIELDS))

    def node_groups(self) -> list[np.ndarray]:
        """The nodes (extended numbering) of every block that is not local."""
        return [np.unique(self.dof[self.ptr[b]:self.ptr[b + 1]] // 3) for b in np.nonzero(~self.local.astype(bool))[0]]

    def matrix(self, n_dof: int, labels=None) -> sp.csr_matrix:
        """The full symmetric sparse matrix (n_dof, n_dof) of the blocks (`labels`: only the blocks of these label indices)."""
        sizes = np.diff(self.ptr)
        bid = np.repeat(np.arange(len(self)), sizes * sizes)
        j = np.arange(len(self.val)) - self.vptr[bid]
        row = self.dof[self.ptr[bid] + j // sizes[bid]]
        col = self.dof[self.ptr[bid] + j % sizes[bid]]
        keep = slice(None) if labels is None else np.isin(self.label[bid], list(labels))
        A = sp.csr_matrix((self.val[keep], (row[keep], col[keep])), shape=(n_dof, n_dof))
        A.sum_duplicates()
        return A


class Collector:
    """The blocks of one discretization (`Context.add_block`): batches of equal-size blocks per kind."""

    def __init__(self):
        self.labels: list[str] = []
        self.batches: dict[str, list[tuple[np.ndarray, np.ndarray, int, bool]]] = {"K": [], "M": []}

    def add(self, label: str, dofs, K=None, M=None, local: bool = False) -> None:
        """Blocks with the DOFs `dofs` (d,) or (k, d) and the matrices K and / or M (d, d) or (k, d, d)."""
        d = np.atleast_2d(np.asarray(dofs, np.int64))
        k, n = d.shape
        if n == 0 or k == 0:
            return
        if n > MAX_BLOCK:
            raise BlockError(f"{label}: a block of {n} DOFs is too large (limit {MAX_BLOCK}); select fewer faces")
        if (np.diff(np.sort(d, axis=1), axis=1) == 0).any():
            raise BlockError(f"{label}: a block names a DOF twice")
        if label not in self.labels:
            self.labels.append(label)
        for kind, A in (("K", K), ("M", M)):
            if A is None:
                continue
            A = np.asarray(A, float).reshape(k, n, n)
            if not np.allclose(A, A.transpose(0, 2, 1), rtol=1e-10, atol=1e-12 * max(np.abs(A).max(), 1e-300)):
                raise BlockError(f"{label}: a block is not symmetric")
            self.batches[kind].append((d, A, self.labels.index(label), bool(local)))

    def has(self, kind: str) -> bool:
        return bool(self.batches[kind])

    def finish(self, kind: str) -> BlockSet | None:
        bs = self.batches[kind]
        if not bs:
            return None
        sizes = np.concatenate([np.full(len(d), d.shape[1], np.int64) for d, *_ in bs])
        return BlockSet(np.concatenate([[0], np.cumsum(sizes)]), np.concatenate([d.ravel() for d, *_ in bs]),
                        np.concatenate([[0], np.cumsum(sizes * sizes)]), np.concatenate([A.ravel() for _, A, *_ in bs]),
                        np.concatenate([np.full(len(d), li, np.int32) for d, _, li, _ in bs]),
                        np.concatenate([np.full(len(d), loc) for d, _, _, loc in bs]))


def insert_upper(indptr: np.ndarray, indices: np.ndarray, P: sp.spmatrix, what: str) -> np.ndarray:
    """Data of the upper triangle of the symmetric P on the pattern (indptr, indices) (upper CSR, sorted columns)."""
    n = len(indptr) - 1
    U = sp.triu(P.tocsr()).tocsr()
    U.sum_duplicates()
    U.sort_indices()
    out = np.zeros(len(indices))
    if not U.nnz:
        return out
    nn = np.int64(n)
    key = np.repeat(np.arange(n, dtype=np.int64), np.diff(U.indptr)) * nn + U.indices
    pkey = np.repeat(np.arange(n, dtype=np.int64), np.diff(indptr)) * nn + indices
    pos = np.searchsorted(pkey, key)
    if pos.max() >= len(pkey) or not np.array_equal(pkey[pos], key):
        raise BlockError(f"the {what} blocks have an entry outside the sparsity pattern")
    out[pos] = U.data
    return out
