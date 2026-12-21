"""Margins of safety of a spacecraft structure in the form of ECSS-E-ST-32-10 (structural factors of safety).

Design stress of a limit load case: sigma_d = KM x KP x KQ x sigma(limit load) (model factor, project factor, and the
qualification factor when the margin is shown at qualification level); margins of a metallic part:

    MoS_yield    = Re / (FOSY x sigma_d) - 1,    MoS_ultimate = Rm / (FOSU x sigma_d) - 1,

sigma = the von Mises stress (ductile metals). A margin >= 0 passes. The factors are inputs: the values of the project
follow the verification approach of ECSS-E-ST-32-10 (qualification or protoflight model, test or analysis only); the
defaults FOSY 1.1, FOSU 1.25 are the common values of metallic structures verified by a qualification test.

Quasi-static loads (QSL): the launcher gives limit accelerations along the launch axis and laterally, acting together.
From three static cases of 1 g along +x, +y, +z the stress of any acceleration vector (gx, gy, gz) [g] is the
superposition gx S_x + gy S_y + gz S_z (linear statics); `qsl_vectors` makes the axial load +-a with the lateral load l in
`directions` directions of the lateral plane (45 deg apart by default), and the lateral alone and the axial alone.
"""
from __future__ import annotations

import dataclasses as dc

import numpy as np


AXES = "xyz"


class MarginError(ValueError):
    pass


@dc.dataclass
class Factors:
    FOSY: float = 1.1                       # factor of safety, yield
    FOSU: float = 1.25                      # factor of safety, ultimate
    KM: float = 1.0                         # model factor
    KP: float = 1.0                         # project factor
    KQ: float = 1.0                         # qualification factor (1 = margins at limit level)

    def check(self) -> None:
        for k, v in dc.asdict(self).items():
            if not v >= 1.0:
                raise MarginError(f"the factor {k} must be at least 1 (given {v})")

    @property
    def load(self) -> float:
        return self.KM * self.KP * self.KQ


def qsl_vectors(axial_g: float, lateral_g: float, axis: str = "z", directions: int = 36) -> list[tuple[str, np.ndarray]]:
    """[(name, acceleration vector [g])]: axial +-a together with the lateral l in `directions` directions of the plane
    normal to `axis`, the axial +-a alone and the lateral l alone in the same directions. The worst direction lies at most
    180 deg / directions beside one of them: the lateral part of a stress is low by 1 - cos of it at most (8: 7.6 %, 36: 0.4 %)."""
    if axis not in AXES:
        raise MarginError(f"axis must be x, y or z (given {axis!r})")
    if directions < 1:
        raise MarginError("directions must be at least 1")
    i = AXES.index(axis)
    u, v = [j for j in range(3) if j != i]
    out = []
    lat = []
    for k in range(int(directions)):
        t = 2 * np.pi * k / directions
        d = np.zeros(3)
        d[u], d[v] = np.cos(t), np.sin(t)
        d[np.abs(d) < 1e-12] = 0.0
        lat.append((round(np.degrees(t), 6), lateral_g * d))
    for s in (1.0, -1.0):
        ax = np.zeros(3)
        ax[i] = s * axial_g
        sign = "+" if s > 0 else "-"
        if axial_g:
            out.append((f"QSL {sign}{axial_g:g} g {axis}", ax.copy()))
        if lateral_g:
            out += [(f"QSL {sign}{axial_g:g} g {axis}, {lateral_g:g} g lateral at {deg:g} deg", ax + lv) for deg, lv in lat]
    if lateral_g:
        out += [(f"QSL {lateral_g:g} g lateral at {deg:g} deg", lv) for deg, lv in lat]
    return out


def superpose(S_unit: np.ndarray, g: np.ndarray) -> np.ndarray:
    """Stress tensors (n, 6) of the acceleration g [g] from the unit cases S_unit (n, 6, 3) (1 g along x, y, z)."""
    return np.einsum("nic,c->ni", S_unit, np.asarray(g, float))


def part_margins(vm: np.ndarray, part: np.ndarray, Re: list, Rm: list, f: Factors, keep: np.ndarray | None = None,
                 at_nodes: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None) -> list[dict]:
    """Margins per part for one case: vm (n,) von Mises of the limit load, part (n,) part index of each node (-1 = none),
    Re / Rm per part (0 = not given), keep (n,) bool = the nodes that count. Rows {part, node, sigma, sigma_design,
    MoS_yield, MoS_ultimate} at the largest stress of the part. `at_nodes` = (Re (n,), Rm (n,), T (n,)): the strengths at
    the node temperatures (temperature-dependent materials): the row is the node of the smallest margin, with its T."""
    f.check()
    keep = np.ones(len(vm), bool) if keep is None else keep
    rows = []
    for p in range(len(Re)):
        idx = np.nonzero((part == p) & keep)[0]
        if not len(idx):
            continue
        re, rm = float(Re[p]), float(Rm[p])
        if at_nodes is None:
            j = int(idx[np.argmax(vm[idx])])
        else:
            R = at_nodes[0] if re > 0 else at_nodes[1]          # the yield governs where it is given (as the rows below)
            with np.errstate(divide="ignore", invalid="ignore"):
                ratio = np.where(vm[idx] > 0, R[idx] / np.where(vm[idx] > 0, vm[idx], 1.0), np.inf)
            j = int(idx[np.argmin(ratio)]) if np.isfinite(ratio).any() else int(idx[np.argmax(vm[idx])])
            re, rm = (float(at_nodes[0][j]) if re > 0 else 0.0), (float(at_nodes[1][j]) if rm > 0 else 0.0)
        s = float(vm[j])
        sd = f.load * s
        row = {"part": p, "node": j, "sigma_MPa": s, "sigma_design_MPa": sd}
        row["MoS_yield"] = (re / (f.FOSY * sd) - 1.0) if re > 0 and sd > 0 else None
        row["MoS_ultimate"] = (rm / (f.FOSU * sd) - 1.0) if rm > 0 and sd > 0 else None
        if at_nodes is not None:
            row.update(Re=re, Rm=rm, T_degC=float(at_nodes[2][j]))
        rows.append(row)
    return rows


def governing(table: dict[str, list[dict]]) -> dict[int, dict]:
    """{part: the row with the smallest margin over all the cases (yield or ultimate), with its case}."""
    out: dict[int, dict] = {}
    for case, rows in table.items():
        for r in rows:
            ms = [m for m in (r["MoS_yield"], r["MoS_ultimate"]) if m is not None]
            if not ms:
                continue
            m = min(ms)
            if r["part"] not in out or m < out[r["part"]]["MoS_min"]:
                out[r["part"]] = {**r, "case": case, "MoS_min": m}
    return out

