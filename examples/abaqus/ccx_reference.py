"""CalculiX in place of Abaqus for the comparison of this folder (`run_comparison.py --solver calculix`), when no Abaqus
licence is at hand: the same mesh solved by CalculiX 2.23.

- statics and modes: the CalculiX cross-check of FEAB (`feab.backends.calculix.check`, the deck of `deck.write_deck`);
- heat: the Abaqus input of `feab_abaqus.inp.write_heat` (its keywords are also CalculiX keywords) with *HEAT TRANSFER,
  DIRECT (CalculiX would pick its own increments) and *NODE FILE NT, read from the .frd;
- the crack: the cracked bar of `crack_bar.py` without the contour integral (CalculiX has none); K_I from the opening of
  the crack face, extrapolated to the front (`k_from_opening`);
- the plane truss P1: the input of `frames.write_inp` with *NODE PRINT and loads OP=NEW (CalculiX steps are not
  perturbation steps). The beam frames (I sections) have no CalculiX section: they stay for Abaqus.

The functions return the same objects as `feab_abaqus.comparison`, so the driver does not change.
"""
from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np

from feab.backends.calculix import check, frd
from feab.backends.calculix.run import run_ccx
from feab_abaqus import comparison as abq
from feab_abaqus import inp

JOB = "feab"
NAME = "calculix"
compare_heat = abq.compare_heat


def compare_static(own, ref, dm, tol=None) -> dict:
    return check.compare_static(own, ref, dm, {**abq.TOLERANCES, **(tol or {})}, label=NAME)


def solve_static(dm, workdir, *, title: str = "", cpus: int = 0, **_):
    r = check.solve_static(dm, workdir, title=title, threads=cpus)
    r.info["run"]["seconds"] = r.info["run"].get("seconds", 0.0)
    return r


def solve_modal(dm, workdir, modes: int, *, title: str = "", cpus: int = 0, **_):
    return check.solve_modal(dm, workdir, modes, title=title, threads=cpus)


def compare_modal(own, ref, tol=None) -> dict:
    return check.compare_modal(own, ref, {**abq.TOLERANCES, **(tol or {})}, label=NAME)


def _ccx_heat_text(txt: str) -> str:
    txt = txt.replace("*HEAT TRANSFER\n", "*HEAT TRANSFER, DIRECT\n")
    return txt.replace("*OUTPUT, FIELD\n*NODE OUTPUT\nNT, RFL\n", "*NODE FILE\nNT\n")


def solve_heat(dm, workdir, *, title: str = "", transient: dict | None = None, cpus: int = 0, **_) -> dict:
    wd = check.prepare(workdir)
    winfo = inp.write_heat(dm, wd / f"{JOB}.inp", title=title, transient=transient)
    p = wd / f"{JOB}.inp"
    p.write_text(_ccx_heat_text(p.read_text(encoding="ascii")), encoding="ascii", newline="\n")
    rinfo = run_ccx(wd, JOB, threads=cpus)
    n = len(dm.nodes)
    bl = frd.blocks(wd / f"{JOB}.frd", "NDTEMP")
    if not bl:
        raise check.frd_error(wd, "no NDTEMP block")
    times = np.array([b.time for b in bl])
    T = np.stack([frd.nodal(b, n, 1)[:, 0] for b in bl], axis=1)[:, :, None]
    if transient is not None:                              # the initial state as the first frame, as the odb
        times = np.concatenate([[0.0], times])
        T = np.concatenate([np.full((n, 1, 1), float(transient["T0"])), T], axis=1)
    return {"times": times, "T": T, "RFL": np.zeros((n, 1)), "info": {"backend": NAME, "deck": winfo, "run": rinfo}}


# ------------------------------------------------------------------------------------------------ crack
def run_crack(wd: Path, a: float, cpus: int = 0) -> dict:
    """The cracked bar in CalculiX: per case (n_nodes, 3) displacements; mesh of `crack_bar.mesh`."""
    import crack_bar
    wd.mkdir(parents=True, exist_ok=True)
    p = wd / "bar.inp"
    info = crack_bar.write_inp(p, a, contour=False)
    txt = p.read_text(encoding="ascii")
    txt = txt.replace("*OUTPUT, FIELD\n*NODE OUTPUT\nU\n*ELEMENT OUTPUT, DIRECTIONS=NO\nS\n", "*NODE FILE\nU\n")
    p.write_text(txt, encoding="ascii", newline="\n")
    rinfo = run_ccx(wd, "bar", threads=cpus)
    bl = frd.blocks(wd / "bar.frd", "DISP")
    n = info["nodes"]
    return {"U": [frd.nodal(b, n, 3) for b in bl], "info": info, "run": rinfo}


def k_from_opening(m: dict, U: np.ndarray, theta: float, E: float, nu: float, window=(0.02, 0.15)) -> dict:
    """K_I (MPa sqrt(mm)) at the front point at `theta` from the crack-face opening: K(r) = E u_z sqrt(2 pi / r) /
    (4 (1 - nu^2)) (plane strain, u_z = half the opening of the symmetric model) on the face nodes r - (R - a) in
    `window` * a, fitted by a straight line in r and taken at r = 0."""
    ids, rt, a = m["ids"], m["rt"], m["a"]
    t2 = m["theta_tip"]
    j = int(np.argmin(np.abs(t2 - theta)))
    X = m["nodes"]
    rows = []
    for (i, jj, k), v in ids.items():
        if k == 0 and jj == j and i > 0:
            r = math.hypot(X[v - 1, 0], X[v - 1, 1]) - rt
            if window[0] * a <= r <= window[1] * a:
                rows.append((r, E * U[v - 1, 2] * math.sqrt(2 * math.pi / r) / (4 * (1 - nu * nu))))
    rows.sort()
    r, K = np.array(rows).T
    c = np.polyfit(r, K, 1)
    return {"K": float(c[1]), "points": len(r), "K_at_r": K.tolist(), "r": r.tolist()}


# ------------------------------------------------------------------------------------------------ truss
def frame_ccx_text(txt: str) -> str:
    """The Abaqus frame input as a CalculiX input: plain static steps with OP=NEW loads and *NODE PRINT of U and RF."""
    if "*FREQUENCY" in txt or "*BUCKLE" in txt:
        raise ValueError("only the static frame input is converted")
    txt = re.sub(r"\*STEP, NAME=(\w+), PERTURBATION\n", r"*STEP\n", txt)
    txt = txt.replace("*CLOAD\n", "*CLOAD, OP=NEW\n").replace("*DLOAD\n", "*DLOAD, OP=NEW\n")
    return txt.replace("*OUTPUT, FIELD\n*NODE OUTPUT\nU, UR, RF, RM\n*ELEMENT OUTPUT\nSF, SM\n",
                       "*NODE PRINT, NSET=NALL\nU, RF\n")
