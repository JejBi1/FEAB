"""The parts of a FEAB model outside the tet10 mesh in the bulk data file: constraint equations (rigid faces of remote
loads, supports and point masses, FE bolts, tied faces, supports in local axes), FE bolt beams, surface springs and
point / surface masses.

Exact and solver-neutral (MSC / NX Nastran and MYSTRAN read the same cards; MYSTRAN has no DMIG):
- a pair of extra nodes of FEAB (displacement, rotation) = ONE GRID with 6 DOFs (id n + p + 1): the rotation node's
  components are the GRID components 4-6;
- every dependent DOF u_d = sum a_k u_k is one MPC (set `MPC_SID`): coefficient 1 on u_d, -a_k on the masters;
- a symmetric block A (a bolt beam K or its consistent mass, the 18 x 18 face spring of an elastic support, a point or
  surface mass) = sum lambda phi phi^T over its eigenmodes (lambda > 1e-12 x the largest): per mode an auxiliary GRID q
  (only component 1 free) with the MPC q = phi . u and a spring CELAS2 lambda from q to a grounded GRID (stiffness) or a
  CONM2 mass lambda on q (mass); the energy is exactly 1/2 u^T A u (kinetic: 1/2 udot^T A udot);
- held reference DOFs (remote supports): SPC on the GRID components;
- statics with an acceleration: the inertia of the masses on the extra nodes (bolt shank, head, nut, rigid point masses)
  = A a_rigid on their DOFs, written as FORCE / MOMENT on the extra GRIDs (the mesh part of the mass blocks is in the FEAB
  load vector already).
Not written: an equation with an offset (a prescribed non-zero value through a constraint), the thermal expansion of
rigid faces and bolts. The bolt preload case of FEAB is not a load case of the deck: the load cases are the changes of the
state, the same as in FEAB.
"""
from __future__ import annotations

import dataclasses as dc

import numpy as np

from feab.discrete import DiscreteModel
from feab.kernel.blocks import BlockError, BlockSet, eigen_modes
from feab.kernel.constraints import Constraints

MPC_SID = 2
MODE_TOL = 1e-12


class ExtrasError(ValueError):
    pass


@dc.dataclass
class Layout:
    n: int                                  # mesh nodes
    pairs: int                              # extra GRIDs (one per pair)
    con: Constraints | None
    K: BlockSet | None
    M: BlockSet | None
    ground: int = 0                         # grounded GRID of the springs (0 = none)
    next_grid: int = 0
    next_eid: int = 0

    def grid_of(self, d) -> tuple[int, int]:
        """(GRID id, component 1..6) of an extended DOF."""
        d = int(d)
        j = d // 3
        if j < self.n:
            return j + 1, d % 3 + 1
        x = j - self.n
        return self.n + x // 2 + 1, d % 3 + 1 + 3 * (x % 2)


def layout(dm: DiscreteModel) -> Layout | None:
    n = len(dm.nodes)
    con = Constraints.from_arrays(dm.arrays, n)
    K, M = BlockSet.from_arrays(dm.arrays, "blk_K_"), BlockSet.from_arrays(dm.arrays, "blk_M_")
    if con is None and K is None and M is None:
        return None
    if con is not None and np.any(con.c != 0.0):
        raise ExtrasError("a constraint equation with an offset (a non-zero prescribed value through a rigid face or a "
                          "support in local axes) is not written to the bulk data file")
    pairs = 0 if con is None else con.n_extra // 2
    return Layout(n, pairs, con, K, M)


def has_mpc(lo: Layout, sol: str) -> bool:
    """Whether the deck gets an MPC set (constraint equations or blocks to write)."""
    return bool((lo.con is not None and len(lo.con.dep)) or _blocks(lo, "K", sol) or _blocks(lo, "M", sol))


def _blocks(lo: Layout, kind: str, sol: str):
    """(dofs (d,), matrix (d, d)) of every block of the kind (K | M) to write."""
    out = []
    con = lo.con
    if con is not None:
        mats = con.beam_k if kind == "K" else (con.beam_m if sol == "modal" else np.zeros((0, 12, 12)))
        out += [(d, A) for d, A in zip(con.beam_dofs, mats) if np.any(A)]
    bs = lo.K if kind == "K" else (lo.M if sol == "modal" else None)
    if bs is not None:
        for b in range(len(bs)):
            d = bs.dof[bs.ptr[b]:bs.ptr[b + 1]]
            out.append((d, bs.val[bs.vptr[b]:bs.vptr[b + 1]].reshape(len(d), len(d))))
    return out


def _mpc_fields(sid: int, terms: list[tuple[int, int, float]]) -> list:
    """MPC fields as small-field rows of 8 (SID G1 C1 A1 G2 C2 A2 | blank G3 C3 A3 G4 C4 A4 | ...), flattened."""
    out = [sid]
    for i, (g, c, a) in enumerate(terms):
        if i and i % 2 == 0:
            out += [None, None]                          # end of a row (field 8), the next row starts with a blank
        out += [g, c, float(a)]
    return out


def _dependent_mpcs(c, lo: Layout, con) -> int:
    """One MPC (`_mpc_fields`: u_d - sum a_k u_k = 0, zero a_k left out) per dependent DOF in their order, the runs of
    equations with the same number of terms written at once (`bdf._Cards.many`); returns the number of cards."""
    m = len(con.dep)
    if not m:
        return 0
    row = np.repeat(np.arange(m), np.diff(con.ptr[:m + 1]))
    nz = con.val != 0.0
    eqi = np.concatenate([np.arange(m), row[nz]])
    order = np.argsort(eqi, kind="stable")                       # per equation: the dependent DOF, then its masters
    dof = np.concatenate([con.dep, con.col[nz]]).astype(np.int64)[order]
    coef = np.concatenate([np.ones(m), -con.val[nz]]).astype(np.float64)[order]
    j = dof // 3                                                  # `Layout.grid_of` of every term
    x = j - lo.n
    grid = np.where(j < lo.n, j + 1, lo.n + x // 2 + 1)
    comp = np.where(j < lo.n, dof % 3 + 1, dof % 3 + 1 + 3 * (x % 2))
    cnt = np.bincount(eqi, minlength=m)
    start = np.r_[0, np.cumsum(cnt)[:-1]]
    cuts = np.r_[0, np.nonzero(np.diff(cnt))[0] + 1, m]
    for a, b in zip(cuts[:-1].tolist(), cuts[1:].tolist()):    # equations a..b-1 with t terms each
        t, s = int(cnt[a]), start[a:b]
        cols = [MPC_SID]
        for p in range(t):
            if p and p % 2 == 0:
                cols += [None, None]
            cols += [grid[s + p], comp[s + p], coef[s + p]]
        c.many("MPC", cols, large=True)
    return m


def write(c, dm: DiscreteModel, lo: Layout, sol: str, n_elements: int, case_names: list[str], load_sid: dict) -> dict:
    """Add the cards of the extras to the card writer `c` (`bdf._Cards`); returns counts."""
    con = lo.con
    nodes = dm.nodes
    if con is not None:
        if "con_th_dof" in dm.arrays or np.any(dm.arrays.get("con_beam_gth", 0.0)):
            raise ExtrasError("the thermal expansion of rigid faces and FE bolts is not written to the bulk data file")
        for p in range(lo.pairs):
            x, y, z = con.extra_xyz[2 * p]
            c.large("GRID", [lo.n + p + 1, None, float(x), float(y), float(z)])
    gid = lo.n + lo.pairs + 1
    k_blocks, m_blocks = _blocks(lo, "K", sol), _blocks(lo, "M", sol)
    if k_blocks:
        lo.ground = gid
        c.large("GRID", [gid, None, 0.0, 0.0, 0.0, None, "123456"])
        gid += 1
    eid = n_elements + 1
    mpc = 0
    if con is not None:
        mpc = _dependent_mpcs(c, lo, con)
    springs = masses = 0
    for kind, blocks in (("K", k_blocks), ("M", m_blocks)):
        for dofs, A in blocks:
            try:
                modes = eigen_modes(A, MODE_TOL)
            except BlockError as e:
                raise ExtrasError(str(e)) from None
            for lam, ph in modes:
                c.large("GRID", [gid, None, *(float(v) for v in nodes[0]), None, "23456"])
                nz = np.abs(ph) > 1e-14
                c.large("MPC", _mpc_fields(MPC_SID, [(gid, 1, 1.0)] + [(*lo.grid_of(d), -float(a)) for d, a in zip(dofs[nz], ph[nz])]))
                mpc += 1
                if kind == "K":
                    c.large("CELAS2", [eid, lam, gid, 1, lo.ground, 1])
                    springs += 1
                else:
                    c.large("CONM2", [eid, gid, 0, lam])
                    masses += 1
                gid += 1
                eid += 1
    held = np.nonzero(con.extra_fixed)[0] if con is not None else []
    for j in held:
        g, comp = lo.grid_of(3 * lo.n + int(j))
        v = float(con.extra_g[j]) if sol == "static" else 0.0
        c.large("SPC", [1, g, str(comp), v])
    inertia = 0
    acc = dm.arrays.get("con_accel")
    if sol == "static" and acc is not None:
        inertia = _inertia(c, dm, lo, np.asarray(acc, float).reshape(3, -1), case_names, load_sid)
    lo.next_grid, lo.next_eid = gid, eid
    return {"extra_grids": lo.pairs, "mpc": mpc, "mode_springs": springs, "mode_masses": masses, "held_dofs": int(len(held)),
            "inertia_cards": inertia, "mpc_sid": MPC_SID if mpc else None}


def extended_size(lo: Layout) -> int:
    """Number of the extended DOFs: the mesh nodes, then the extra nodes (3 DOFs each, a pair = one GRID)."""
    return 3 * lo.n + (0 if lo.con is None else 3 * lo.con.n_extra)


def inertia_forces(dm: DiscreteModel, lo: Layout, a3) -> np.ndarray:
    """Forces A a_rigid (extended DOFs) of the mass blocks (bolt beams, point and surface masses) under the uniform
    acceleration a3 [mm/s^2]: the translational DOFs (mesh, the displacement node of a pair) move with a3, the rotation
    nodes not. The mesh part of the blocks is included (the caller drops it when the FEAB loads hold it)."""
    nd = extended_size(lo)
    n3 = 3 * lo.n
    blocks = []
    if lo.con is not None:
        blocks += [(d, A) for d, A in zip(lo.con.beam_dofs, lo.con.beam_m) if np.any(A)]
    if lo.M is not None:
        for b in range(len(lo.M)):
            d = lo.M.dof[lo.M.ptr[b]:lo.M.ptr[b + 1]]
            blocks.append((d, lo.M.val[lo.M.vptr[b]:lo.M.vptr[b + 1]].reshape(len(d), len(d))))
    trans = np.zeros(nd, bool)
    trans[:n3] = True
    ex = np.arange(n3, nd)
    trans[ex[((ex // 3 - lo.n) % 2) == 0]] = True
    a = np.where(trans, np.tile(np.asarray(a3, float), nd // 3), 0.0)
    f = np.zeros(nd)
    for d, A in blocks:
        np.add.at(f, d, A @ a[d])
    return f


def write_vector(c, sid: int, f: np.ndarray, n_mesh: int, lo: Layout | None, scale: float = 1.0) -> int:
    """FORCE (mesh nodes; components 1-3 of an extra GRID) and MOMENT (components 4-6 of an extra GRID) cards of the set
    `sid` for the extended force vector f x scale; returns the number of cards."""
    count = 0
    F3 = f[:3 * n_mesh].reshape(n_mesh, 3) * scale
    nz = np.nonzero(np.abs(F3).sum(axis=1) > 0)[0]
    c.many("FORCE", [sid, nz + 1, None, 1.0, *F3[nz].T], large=True)
    count += len(nz)
    if lo is None or len(f) == 3 * n_mesh:
        return count
    for x in range((len(f) - 3 * n_mesh) // 6):
        v = f[3 * (n_mesh + 2 * x):3 * (n_mesh + 2 * x) + 6] * scale
        g = n_mesh + x + 1
        if np.any(v[:3]):
            c.large("FORCE", [sid, g, None, 1.0, *(float(t) for t in v[:3])])
            count += 1
        if np.any(v[3:]):
            c.large("MOMENT", [sid, g, None, 1.0, *(float(t) for t in v[3:])])
            count += 1
    return count


def _inertia(c, dm, lo: Layout, acc: np.ndarray, case_names, load_sid) -> int:
    """FORCE / MOMENT of the masses on the extra DOFs under the uniform acceleration of every case."""
    count = 0
    for k in range(acc.shape[1]):
        if not np.any(acc[:, k]):
            continue
        f = inertia_forces(dm, lo, acc[:, k])
        f[:3 * lo.n] = 0.0                                      # the mesh part is in the FEAB loads already
        count += write_vector(c, load_sid[k], f, lo.n, lo)
    return count
