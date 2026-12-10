"""Zienkiewicz-Zhu error estimate of a linear static result (energy norm).

sigma_h = C (B u - alpha dT) at the 4 Gauss points of every tet10 (the stresses of the solution, discontinuous between the
elements); sigma* = the recovered nodal stresses (extrapolated to the corners, averaged at the nodes: `feab.kernel.recovery`)
interpolated with the tet10 shape functions at the same points (continuous). Per element

  ||e||_e^2 = int (sigma* - sigma_h)^T C^-1 (sigma* - sigma_h) dV,     ||u||_e^2 = int sigma_h^T C^-1 sigma_h dV

(4-point rule, the rule of the stiffness). Global relative error eta = sqrt(sum ||e||^2 / (sum ||u||^2 + sum ||e||^2));
per element eta_e = ||e||_e / sqrt((sum ||u||^2 + sum ||e||^2) / m) (the element share of an even error distribution: 1 =
the mean, the refinement indicator).
"""
from __future__ import annotations

import numpy as np

from feab.kernel.elements import TET_DN4, TET_N4, TET_W4
from feab.mesh.small import inv3

CHUNK = 20000


def _geometry(nodes, tets):
    """(m, 4, 3, 10) shape function gradients d N_i / d x and (m, 4) volume weights det J w at the Gauss points."""
    J = TET_DN4 @ nodes[tets][:, None]                         # (m, 4, 3, 3) d x_c / d r_a (matmul: ~2.5x einsum)
    Ji, det = inv3(J)                                          # closed form: a batched LAPACK solve is ~50x slower
    return Ji @ TET_DN4, det * TET_W4


def _stress(G, tets, mat_of, Ctab, U, alpha=None, dT=None):
    """(m, 4, 6) stresses at the Gauss points of one displacement column U (3n,) on the geometry of `_geometry`."""
    g = np.swapaxes(G @ U.reshape(-1, 3)[tets][:, None], -1, -2)   # (m, 4, 3, 3) d u_c / d x_a (matmul: ~3x einsum)
    eps = np.stack([g[..., 0, 0], g[..., 1, 1], g[..., 2, 2], g[..., 0, 1] + g[..., 1, 0], g[..., 0, 2] + g[..., 2, 0],
                    g[..., 1, 2] + g[..., 2, 1]], axis=-1)    # xx yy zz xy xz yz (engineering shear)
    if dT is not None and alpha is not None:
        t = np.einsum("qi,mi->mq", TET_N4, dT[tets]) * np.asarray(alpha, float)[mat_of][:, None]
        eps[..., :3] -= t[..., None]
    return eps @ np.swapaxes(Ctab[mat_of], -1, -2)


def gauss_stress(nodes, tets, mat_of, Ctab, U, alpha=None, dT=None):
    """(m, 4, 6) stresses at the Gauss points and (m, 4) the volume weights det J w, for one displacement column U (3n,)."""
    G, w = _geometry(nodes, tets)
    return _stress(G, tets, mat_of, Ctab, U, alpha, dT), w


def estimate(nodes, tets, mat_of, Ctab, U: np.ndarray, S_nodal: np.ndarray, alpha=None, dT=None) -> dict:
    """ZZ estimate of one case: U (3n,), S_nodal (n, 6) recovered, dT (n,) or None -> {"eta", "error_energy",
    "strain_energy", "element_error" (m,), "element_eta" (m,)}."""
    return estimate_cases(nodes, tets, mat_of, Ctab, [(U, S_nodal, dT)], alpha)[0]


def estimate_cases(nodes, tets, mat_of, Ctab, cases: list, alpha=None) -> list[dict]:
    """`estimate` of several cases [(U, S_nodal, dT)] of one mesh: the geometry of a chunk of elements is made once for all."""
    m, nc = len(tets), len(cases)
    err, ene = np.zeros((nc, m)), np.zeros((nc, m))
    Cinv = np.linalg.inv(Ctab)
    for a in range(0, m, CHUNK):
        sl = slice(a, min(a + CHUNK, m))
        T = tets[sl]
        G, w = _geometry(nodes, T)
        CiT = np.swapaxes(Cinv[mat_of[sl]], -1, -2)                          # energies d^T C^-1 d: matmul, then a row sum
        for c, (U, S_nodal, dT) in enumerate(cases):
            sh = _stress(G, T, mat_of[sl], Ctab, U, alpha, dT)
            d = TET_N4 @ S_nodal[T] - sh                               # recovered (interpolated) - solution
            err[c, sl] = np.einsum("mq,mqi->m", w, d * (d @ CiT))
            ene[c, sl] = np.einsum("mq,mqi->m", w, sh * (sh @ CiT))
    out = []
    for c in range(nc):
        E2, U2 = float(err[c].sum()), float(ene[c].sum())
        total = U2 + E2
        eta = float(np.sqrt(E2 / total)) if total > 0 else 0.0
        eta_e = np.sqrt(np.maximum(err[c], 0.0) / (total / m)) if total > 0 else np.zeros(m)
        out.append({"eta": eta, "error_energy": E2, "strain_energy": U2, "element_error": np.sqrt(np.maximum(err[c], 0.0)),
                    "element_eta": eta_e})
    return out
