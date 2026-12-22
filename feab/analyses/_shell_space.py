"""The unknowns of the response analyses on a shell or mixed model (`shell_modal` of the own solver as the modal basis).

`ShellSpace` offers the interface of `feab.analyses._space.Space` that `_response.System` uses, over the matrices of the
own mixed model (`_mixed.system`, `_mixed.reduction`): K and M (lumped mass of the shells, consistent mass of the solids
and the frame members) of the free DOFs in the node axes, the rigid joint eliminated. A field of the unknowns expands to
the translations of the nodes (3n, k) and to the stresses of the TOP and the BOTTOM surface of the shells, stacked
(2n, 6, k): `LAYERS` = 2 (a node of the solids alone has the same stress in both, a node of the frame members alone 0).
FE bolts do not exist here (`n_bolts` = 0).
"""
from __future__ import annotations

import numpy as np

from feab.analyses import _mixed

BASIS_SETTINGS = ("solver", "joint", "beams", "material_temperature")      # the model settings of the basis (`_shell.build`)


class ShellSpace:
    n_bolts = 0
    bolt_names: list[str] = []
    LAYERS = 2

    def __init__(self, dm):
        self.dm = dm
        self.sys = _mixed.system(dm, mass=True)
        r = _mixed.reduction(dm, self.sys["K"])
        self.Q, self.T, self.kept = r["Q"], r["T"], r["kept"]
        Ml = self.sys["M"] if dm.arrays.get("shell_frames") is None else self.Q.T @ self.sys["M"] @ self.Q
        Kr, Mr = (self.T.T @ r["Kl"] @ self.T).tocsr(), (self.T.T @ Ml @ self.T).tocsr()
        self.n = Kr.shape[0]
        self.indptr, self.indices, (self.dK, self._dM) = _mixed._common_pattern(self.n, (Kr, Mr))
        self.free = np.nonzero(self.kept)[0]
        self.mask = self.kept

    def consistent_mass(self) -> np.ndarray:
        return self._dM

    def _down(self, V6: np.ndarray) -> np.ndarray:
        """Displacements of all DOFs in global axes (6n, k) -> the unknowns."""
        return (self.Q.T @ V6)[self.kept]

    def from_mesh(self, phi: np.ndarray) -> np.ndarray:
        """The mode shapes of the basis: the translations (3n, k) with the rotations of `phi_rot`."""
        n = len(self.dm.nodes)
        V = np.concatenate([phi.reshape(n, 3, -1), self.dm.arrays["phi_rot"].reshape(n, 3, -1)], axis=1)
        return self._down(V.reshape(6 * n, -1))

    def translation(self, d) -> np.ndarray:
        """The rigid translation along d in the unknowns (0 on the held DOFs: the fixed-base convention)."""
        V = np.zeros((len(self.dm.nodes), 6))
        V[:, :3] = np.asarray(d, float)
        return self._down(V.reshape(-1, 1))[:, 0]

    def reduce(self, F: np.ndarray) -> np.ndarray:
        """The nodal loads of the cases on the unknowns, with the element loads of the frame members and the moments of
        a shell offset, as `_mixed.solve_static`."""
        return self.T.T @ (self.Q.T @ (F + _mixed._beam_loads(self.dm, self.sys) + _mixed._offset_moments(self.dm, F)))

    def inertia(self, accel, nc: int) -> np.ndarray:
        return np.zeros((self.n, nc))                      # no masses outside the mesh

    def full(self, X: np.ndarray) -> np.ndarray:
        """All DOFs in global axes (6n, k) of the unknowns."""
        return self.Q @ (self.T @ X)

    def expand(self, X: np.ndarray, offsets: bool = False) -> np.ndarray:
        """The translations (3n, k) of the unknowns."""
        k = X.shape[1]
        return np.ascontiguousarray(self.full(X).reshape(-1, 6, k)[:, :3].reshape(-1, k))

    def stresses(self, X: np.ndarray) -> np.ndarray:
        """Nodal stresses (2n, 6, k) of real vectors of the unknowns: the top surfaces, then the bottom ones."""
        dm, U = self.dm, self.full(X)
        top, _, bot, _ = _mixed._shell_stresses(dm, self.sys, U)
        if len(dm.tets):
            from feab.kernel.recovery import recover
            solid = np.setdiff1d(np.unique(dm.tets), np.unique(dm.arrays["shell_tris"]))
            S, _ = recover(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, self.expand(X))
            top[solid], bot[solid] = S[solid], S[solid]
        return np.concatenate([top, bot], axis=0)
