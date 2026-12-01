"""Zienkiewicz-Zhu error estimate of a linear static result (energy norm).

sigma_h = C (B u - alpha dT) at the 4 Gauss points of every tet10 (the stresses of the solution, discontinuous between the
elements); sigma* = the recovered nodal stresses (extrapolated to the corners, averaged at the nodes: `feab.kernel.recovery`)
interpolated with the tet10 shape functions at the same points (continuous). Per element

  ||e||_e^2 = int (sigma* - sigma_h)^T C^-1 (sigma* - sigma_h) dV,     ||u||_e^2 = int sigma_h^T C^-1 sigma_h dV

(4-point rule, the rule of the stiffness). Global relative error eta = sqrt(sum ||e||^2 / (sum ||u||^2 + sum ||e||^2));
per element eta_e = ||e||_e / sqrt((sum ||u||^2 + sum ||e||^2) / m) (the element share of an even error distribution: 1 =
the mean, the refinement indicator). The nodal field = the largest eta_e of the elements around each node.
"""
from __future__ import annotations

import numpy as np

from feab.kernel.elements import TET_DN4, TET_N4, TET_W4

CHUNK = 20000


def gauss_stress(nodes, tets, mat_of, Ctab, U, alpha=None, dT=None):
    """(m, 4, 6) stresses at the Gauss points and (m, 4) the volume weights det J w, for one displacement column U (3n,)."""
    X = nodes[tets]                                            # (m, 10, 3)
    J = np.einsum("qai,mic->mqac", TET_DN4, X)                 # (m, 4, 3, 3) d x_c / d r_a
    G = np.linalg.solve(J, np.broadcast_to(TET_DN4, (len(tets), 4, 3, 10)))     # (m, 4, 3, 10) d N_i / d x
    u = U.reshape(-1, 3)[tets]                                 # (m, 10, 3)
    g = np.einsum("mqai,mic->mqca", G, u)                      # (m, 4, 3, 3) d u_c / d x_a
    eps = np.stack([g[..., 0, 0], g[..., 1, 1], g[..., 2, 2], g[..., 0, 1] + g[..., 1, 0], g[..., 0, 2] + g[..., 2, 0],
                    g[..., 1, 2] + g[..., 2, 1]], axis=-1)    # xx yy zz xy xz yz (engineering shear)
    if dT is not None and alpha is not None:
        t = np.einsum("qi,mi->mq", TET_N4, dT[tets]) * np.asarray(alpha, float)[mat_of][:, None]
        eps[..., :3] -= t[..., None]
    C = Ctab[mat_of]                                           # (m, 6, 6)
    sig = np.einsum("mij,mqj->mqi", C, eps)
    return sig, np.linalg.det(J) * TET_W4


def estimate(nodes, tets, mat_of, Ctab, U: np.ndarray, S_nodal: np.ndarray, alpha=None, dT=None) -> dict:
    """ZZ estimate of one case: U (3n,), S_nodal (n, 6) recovered, dT (n,) or None -> {"eta", "error_energy",
    "strain_energy", "element_error" (m,), "element_eta" (m,), "node_eta" (n,)}."""
    m = len(tets)
    err = np.zeros(m)
    ene = np.zeros(m)
    Cinv = np.linalg.inv(Ctab)
    for a in range(0, m, CHUNK):
        sl = slice(a, min(a + CHUNK, m))
        T = tets[sl]
        sh, w = gauss_stress(nodes, T, mat_of[sl], Ctab, U, alpha, dT)
        ss = np.einsum("qi,mic->mqc", TET_N4, S_nodal[T])      # (k, 4, 6) recovered, interpolated
        d = ss - sh
        Ci = Cinv[mat_of[sl]]
        err[sl] = np.einsum("mq,mqi,mij,mqj->m", w, d, Ci, d)
        ene[sl] = np.einsum("mq,mqi,mij,mqj->m", w, sh, Ci, sh)
    E2, U2 = float(err.sum()), float(ene.sum())
    total = U2 + E2
    eta = float(np.sqrt(E2 / total)) if total > 0 else 0.0
    eta_e = np.sqrt(np.maximum(err, 0.0) / (total / m)) if total > 0 else np.zeros(m)
    node = np.zeros(len(nodes))
    np.maximum.at(node, tets.ravel(), np.repeat(eta_e, tets.shape[1]))
    return {"eta": eta, "error_energy": E2, "strain_energy": U2, "element_error": np.sqrt(np.maximum(err, 0.0)),
            "element_eta": eta_e, "node_eta": node}
