"""Backends: external finite element programs that FEAB drives through files (not linked).

`calculix` writes a CalculiX input deck from a `DiscreteModel`, runs the ccx executable as a separate process and
reads its output files (the Nastran cross-check is the optional module `feab-nastran` in `modules/`, it uses the helpers
here). FEAB imports no code of these programs (licence separation, see docs/methods/en/solvers.md).
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]                 # the FEAB folder
EXE = ".exe" if os.name == "nt" else ""
NO_WINDOW = 0x08000000 if os.name == "nt" else 0           # CREATE_NO_WINDOW


def find_tool(env: str, folder: str, patterns: list[str], path_names: tuple[str, ...]) -> Path | None:
    """An external program: the file named by the environment variable `env` (None when it is not a file), else the first
    match of the glob `patterns` (in order) in `tools/<folder>` under the FEAB folder, under its parent folder (the FEA
    Studio tree) and in the installed FEA Studio (`%LOCALAPPDATA%/Programs/FEA Studio`), else the first of `path_names`
    in PATH."""
    v = os.environ.get(env, "").strip()
    if v:
        p = Path(v)
        return p if p.is_file() else None
    local = os.environ.get("LOCALAPPDATA", "")
    for base in (ROOT, ROOT.parent, *((Path(local) / "Programs" / "FEA Studio",) if local else ())):
        d = base / "tools" / folder
        if not d.is_dir():
            continue
        for pattern in patterns:
            hits = sorted(p for p in d.glob(pattern) if p.is_file())
            if hits:
                return hits[0]
    for name in path_names:
        w = shutil.which(name)
        if w:
            return Path(w)
    return None


# ------------------------------------------------------------------------------------------------ shared by the writers
ISO_TOL = 1e-9                       # relative deviation of Ctab from an isotropic matrix that is still accepted


def elastic_constants(C: np.ndarray, error: type[Exception] = ValueError, target: str = "the input file") -> tuple[float, float]:
    """E, nu of an isotropic 6 x 6 elasticity (Voigt xx yy zz xy xz yz, engineering shear); `error` (with `target` in its
    text) otherwise."""
    from feab.kernel.elements import iso_C
    lam, mu = float(C[0, 1]), float(C[3, 3])
    if mu <= 0 or lam + mu <= 0:
        raise error("the elasticity matrix is not positive definite")
    E = mu * (3 * lam + 2 * mu) / (lam + mu)
    nu = lam / (2 * (lam + mu))
    ref = iso_C(E, nu)
    if np.abs(C - ref).max() > ISO_TOL * np.abs(ref).max():
        raise error(f"only isotropic materials can be written to {target} yet")
    return E, nu


def is_isotropic(C: np.ndarray) -> bool:
    """Whether a 6 x 6 elasticity is isotropic (within ISO_TOL)."""
    try:
        elastic_constants(C)
    except ValueError:
        return False
    return True


def upper_21(C: np.ndarray, order=(0, 1, 2, 3, 4, 5)) -> list[float]:
    """The 21 constants of the upper triangle of a symmetric 6 x 6, column by column (D11, D12, D22, D13, D23, D33, ...),
    with the rows and columns taken in `order` (the Voigt order of the target program)."""
    A = np.asarray(C, float)[np.ix_(order, order)]
    return [float(A[i, j]) for j in range(6) for i in range(j + 1)]


def groups(dm) -> list[tuple[int, float, np.ndarray]]:
    """(material index, density, element indices) per distinct pair, in the order of the first element."""
    key = np.stack([dm.mat_of.astype(float), dm.density.astype(float)], axis=1)
    uniq, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
    inv = inv.ravel()
    return [(int(uniq[g, 0]), float(uniq[g, 1]), np.nonzero(inv == g)[0]) for g in np.argsort(first)]



# ------------------------------------------------------------------------------------------------ shared by the comparisons
def reaction_scale(Ro: np.ndarray, F: np.ndarray, gross: float) -> float:
    """Scale of the reaction differences of a case: the largest support resultant (Ro (ns, 3)), the total load (F (3n,))
    or, for a self-equilibrated case (restrained thermal expansion: resultants ~0), 1e-2 x `gross` = the sum of
    |reaction| over the constrained DOFs."""
    return max(float(np.linalg.norm(Ro, axis=1).max()) if len(Ro) else 0.0,
               float(np.linalg.norm(F.reshape(-1, 3).sum(axis=0))), 1e-2 * gross, 1e-300)


def elastic_modes(own, freqs: np.ndarray, rigid_rel: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(indices of the elastic own modes, their frequencies, indices of the other modes above rigid_rel x the first
    elastic own frequency): the rigid-body modes of a free body are left out on both sides."""
    el = np.nonzero(~np.asarray(own.rigid, bool))[0]
    f_own = np.asarray(own.frequencies, float)[el]
    f1 = float(f_own[0]) if len(f_own) else 0.0
    return el, f_own, (np.nonzero(freqs > rigid_rel * f1)[0] if f1 > 0 else np.arange(len(freqs)))


def cluster_mac(mac: float, a: np.ndarray, B: np.ndarray, f: np.ndarray, j: int, rel: float) -> tuple[float, int]:
    """(MAC of the own shape a with mode j of B, size of the cluster of j): for a cluster of near-equal frequencies
    (within rel) the share of a in the subspace of the cluster, when that is larger."""
    cl = np.nonzero(np.abs(f - f[j]) <= rel * f[j])[0]
    if len(cl) > 1:                                        # repeated frequency: compare the subspace
        Q, _ = np.linalg.qr(B[:, cl])
        mac = max(mac, float(np.linalg.norm(Q.T @ a) ** 2 / (a @ a)))
    return mac, len(cl)
