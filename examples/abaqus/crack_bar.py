"""Abaqus model of a round bar with a circumferential (all-round) crack: K_I along the crack front by the contour
integral, against the FEAB crack assessment (Tada / Benthem-Koiter on the linearized stress of the uncracked bar).

The mesh is made here (numpy), not by Abaqus/CAE: a structured mesh of the (r, theta, z) box revolved about the bar axis,
quadratic (C3D20, C3D15 wedges at the axis), graded towards the crack front r = R - a, z = 0. Half the bar in z (the
crack plane z = 0 is a plane of symmetry: u_z = 0 on the ligament r <= R - a, the crack face r > R - a free) and half in
theta (0..pi, u_y = 0 on y = 0: tension along z and bending about y are both symmetric). The far end z = Lh carries the
traction sigma_z = sigma_m + sigma_b x / R as consistent nodal forces (quad8 / tri6 faces, Gauss). The crack front is one
node set per node along it (corner and midside nodes, theta = 0..pi); the q vector points into the ligament (-r).

    python crack_bar.py <out.inp> [a]          # writes the input; `abaqus job=...` runs it

Units mm, N, MPa; K from Abaqus in MPa sqrt(mm) (/ sqrt(1000) = MPa sqrt(m)).
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

BAR = dict(D=40.0, Lh=100.0, E=210000.0, nu=0.3, n_theta=24, h0_rel=1 / 50, growth=1.2, hmax=2.0, contours=5)
CASES = (("TENSION", 100.0, 0.0), ("BENDING", 0.0, 100.0))         # (name, sigma_m, sigma_b) MPa


def graded(L: float, h0: float, q: float, hmax: float) -> np.ndarray:
    """Interval sizes from h0 growing by q (at most hmax) that fill L exactly (the last ones scaled)."""
    h, s = [], 0.0
    while s < L:
        x = min(h0 * q ** len(h), hmax)
        h.append(x)
        s += x
    h = np.array(h)
    if len(h) > 1 and h[-1] < 0.5 * h[-2]:                 # a sliver at the end: merge it
        h = np.concatenate([h[:-2], [h[-2] + h[-1]]])
    return h * (L / h.sum())


def doubled(c: np.ndarray) -> np.ndarray:
    """Corner coordinates -> corner and midside coordinates (2 n + 1)."""
    out = np.empty(2 * len(c) - 1)
    out[0::2] = c
    out[1::2] = 0.5 * (c[:-1] + c[1:])
    return out


def mesh(a: float, p: dict = BAR) -> dict:
    R, Lh, nt = p["D"] / 2, p["Lh"], p["n_theta"]
    rt = R - a
    h0 = p["h0_rel"] * a
    inner = np.cumsum(graded(rt, h0, p["growth"], p["hmax"]))        # distances inward from the front
    rc = np.concatenate([[0.0], rt - inner[::-1][1:], [rt], rt + np.cumsum(graded(a, h0, p["growth"], p["hmax"]))])
    rc[0], rc[-1] = 0.0, R
    zc = np.concatenate([[0.0], np.cumsum(graded(Lh, h0, p["growth"], p["hmax"] * 2))])
    tc = np.linspace(0.0, math.pi, nt + 1)
    r2, t2, z2 = doubled(rc), doubled(tc), doubled(zc)
    itip = int(np.argmin(np.abs(rc - rt))) * 2
    ids: dict = {}
    xyz: list = []

    def nid(i, j, k):
        key = (0, 0, k) if i == 0 else (i, j, k)
        v = ids.get(key)
        if v is None:
            v = ids[key] = len(xyz) + 1
            r, t, z = r2[i], t2[j], z2[k]
            xyz.append((r * math.cos(t), r * math.sin(t), z))
        return v

    hexes, wedges = [], []
    nr, nz = len(rc) - 1, len(zc) - 1
    for k in range(nz):
        K = 2 * k
        for j in range(nt):
            J = 2 * j
            # wedge at the axis: triangle (axis, r1 at theta_j, r1 at theta_j+1) bottom (z_k) and top (z_k+1)
            wedges.append([nid(0, J, K), nid(2, J, K), nid(2, J + 2, K), nid(0, J, K + 2), nid(2, J, K + 2), nid(2, J + 2, K + 2),
                           nid(1, J, K), nid(2, J + 1, K), nid(1, J + 2, K), nid(1, J, K + 2), nid(2, J + 1, K + 2),
                           nid(1, J + 2, K + 2), nid(0, J, K + 1), nid(2, J, K + 1), nid(2, J + 2, K + 1)])
            for i in range(1, nr):
                I = 2 * i
                c = [(I, J, K), (I + 2, J, K), (I + 2, J + 2, K), (I, J + 2, K)]
                top = [(x, y, K + 2) for x, y, _ in c]
                mids = [(I + 1, J, K), (I + 2, J + 1, K), (I + 1, J + 2, K), (I, J + 1, K)]
                mtop = [(x, y, K + 2) for x, y, _ in mids]
                vert = [(x, y, K + 1) for x, y, _ in c]
                hexes.append([nid(*q) for q in c + top + mids + mtop + vert])
    nodes = np.array(xyz)
    key = {v: k for k, v in ids.items()}
    tip = [nid(itip, j, 0) for j in range(2 * nt + 1)]
    lig = [v for (i, j, k), v in ids.items() if k == 0 and i <= itip]
    sym_y = [v for (i, j, k), v in ids.items() if j in (0, 2 * nt) or i == 0]
    return {"nodes": nodes, "hexes": np.array(hexes), "wedges": np.array(wedges), "tip": tip, "ligament": sorted(set(lig)),
            "sym_y": sorted(set(sym_y)), "axis0": nid(0, 0, 0), "top_k": 2 * nz, "ids": ids, "key": key, "rt": rt,
            "theta_tip": t2, "R": R, "Lh": Lh, "a": a}


# ------------------------------------------------------------------------------------------------ end traction
def _quad8(xi, eta):
    s = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
    N = [0.25 * (1 + xi * a) * (1 + eta * b) * (xi * a + eta * b - 1) for a, b in s]
    N += [0.5 * (1 - xi * xi) * (1 - eta), 0.5 * (1 + xi) * (1 - eta * eta), 0.5 * (1 - xi * xi) * (1 + eta),
          0.5 * (1 - xi) * (1 - eta * eta)]
    dxi = [0.25 * a * (1 + eta * b) * (2 * xi * a + eta * b) for a, b in s] + [-xi * (1 - eta), 0.5 * (1 - eta * eta), -xi * (1 + eta),
                                                                               -0.5 * (1 - eta * eta)]
    deta = [0.25 * b * (1 + xi * a) * (xi * a + 2 * eta * b) for a, b in s] + [-0.5 * (1 - xi * xi), -eta * (1 + xi), 0.5 * (1 - xi * xi),
                                                                               -eta * (1 - xi)]
    return np.array(N), np.array(dxi), np.array(deta)


def _tri6(l1, l2):
    l3 = 1 - l1 - l2
    N = np.array([l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), l3 * (2 * l3 - 1), 4 * l1 * l2, 4 * l2 * l3, 4 * l3 * l1])
    d1 = np.array([4 * l1 - 1, 0, -(4 * l3 - 1), 4 * l2, -4 * l2, 4 * (l3 - l1)])
    d2 = np.array([0, 4 * l2 - 1, -(4 * l3 - 1), 4 * l1, 4 * (l3 - l2), -4 * l1])
    return N, d1, d2


G3 = [(-math.sqrt(0.6), 5 / 9), (0.0, 8 / 9), (math.sqrt(0.6), 5 / 9)]
T6 = [(0.816847572980459, 0.091576213509771, 0.109951743655322), (0.091576213509771, 0.816847572980459, 0.109951743655322),
      (0.091576213509771, 0.091576213509771, 0.109951743655322), (0.108103018168070, 0.445948490915965, 0.223381589678011),
      (0.445948490915965, 0.108103018168070, 0.223381589678011), (0.445948490915965, 0.445948490915965, 0.223381589678011)]


def end_forces(m: dict, sm: float, sb: float) -> np.ndarray:
    """Consistent nodal forces (n,) along z of the traction sm + sb x / R on the end face z = Lh."""
    X = m["nodes"]
    F = np.zeros(len(X))
    R = m["R"]

    def add(nn, N, d1, d2, w):
        P = X[nn]
        x = N @ P
        jac = np.linalg.norm(np.cross(d1 @ P, d2 @ P))
        F[nn] += N * (sm + sb * x[0] / R) * jac * w

    top = np.isclose(X[:, 2], m["Lh"])                                  # only the elements with a face on the end
    quad = [(*_quad8(xi, eta), wx * we) for xi, wx in G3 for eta, we in G3]
    tri = [(*_tri6(l1, l2), 0.5 * w) for l1, l2, w in T6]
    for e in m["hexes"][top[m["hexes"][:, [4, 5, 6, 7]] - 1].all(axis=1)]:
        nn = e[[4, 5, 6, 7, 12, 13, 14, 15]] - 1
        for q in quad:
            add(nn, *q)
    for e in m["wedges"][top[m["wedges"][:, [3, 4, 5]] - 1].all(axis=1)]:
        nn = e[[3, 4, 5, 9, 10, 11]] - 1
        for q in tri:
            add(nn, *q)
    return F


# ------------------------------------------------------------------------------------------------ input
def _lines(rows) -> str:
    return "".join(", ".join(str(x) for x in r) + "\n" for r in rows)


def _set(name, ids) -> str:
    ids = list(ids)
    return f"*NSET, NSET={name}\n" + "".join(", ".join(map(str, ids[i:i + 16])) + "\n" for i in range(0, len(ids), 16))


def write_inp(path: Path, a: float, p: dict = BAR, contour: bool = True) -> dict:
    m = mesh(a, p)
    X = m["nodes"]
    out = ["*HEADING\n", f"Round bar D {p['D']} with a circumferential crack a = {a} mm: half model (z >= 0, theta 0..pi)\n",
           "** written by FEAB examples/abaqus/crack_bar.py\n",
           "*NODE, NSET=NALL\n" + "".join(f"{i + 1}, {x:.12e}, {y:.12e}, {z:.12e}\n" for i, (x, y, z) in enumerate(X)),
           "*ELEMENT, TYPE=C3D20, ELSET=BAR\n" + "".join(", ".join(map(str, [ie + 1, *e[:15]])) + ",\n"
                                                        + ", ".join(map(str, e[15:])) + "\n" for ie, e in enumerate(m["hexes"])),
           f"*ELEMENT, TYPE=C3D15, ELSET=BAR\n" + _lines([[len(m["hexes"]) + ie + 1, *e] for ie, e in enumerate(m["wedges"])]),
           "*MATERIAL, NAME=STEEL\n*ELASTIC\n" + f"{p['E']}, {p['nu']}\n", "*SOLID SECTION, ELSET=BAR, MATERIAL=STEEL\n",
           _set("LIG", m["ligament"]), _set("SYMY", m["sym_y"]), _set("AX0", [m["axis0"]])]
    for j, n in enumerate(m["tip"]):
        out.append(_set(f"TIP{j}", [n]))
    out.append("*BOUNDARY\nLIG, 3, 3\nSYMY, 2, 2\nAX0, 1, 1\n")
    totals = {}
    for name, sm, sb in CASES:
        F = end_forces(m, sm, sb)
        totals[name] = float(F.sum())
        nz = np.nonzero(np.abs(F) > 0)[0]
        out.append(f"*STEP, NAME={name}\n*STATIC\n*CLOAD, OP=NEW\n" + "".join(f"{i + 1}, 3, {F[i]:.12e}\n" for i in nz))
        if contour:
            out.append(f"*CONTOUR INTEGRAL, CONTOURS={p['contours']}, CRACK NAME=C, SYMM, TYPE=K FACTORS, OUTPUT=BOTH\n"
                       + "".join(f"TIP{j}, {-math.cos(t):.12e}, {-math.sin(t):.12e}, 0.\n" for j, t in enumerate(m["theta_tip"])))
        out.append("*OUTPUT, FIELD\n*NODE OUTPUT\nU\n*ELEMENT OUTPUT, DIRECTIONS=NO\nS\n*END STEP\n")
    Path(path).write_text("".join(out), encoding="ascii", newline="\n")
    return {"nodes": len(X), "hexes": len(m["hexes"]), "wedges": len(m["wedges"]), "front_nodes": len(m["tip"]),
            "theta": [float(t) for t in m["theta_tip"]], "rt": m["rt"], "forces": totals}


def read_k(dat: Path) -> dict:
    """K1 per step, front node set and contour from the .dat ('K1 :' rows in the order of the sets): {step: (n_front,
    contours)} in MPa sqrt(mm)."""
    out, cur, rows = {}, None, []
    for line in Path(dat).read_text(errors="replace").splitlines():
        u = line.strip()
        if u.startswith("S T E P") or u.startswith("STEP"):
            if cur is not None and rows:
                out[cur] = rows
            cur, rows = u, []
        if u.startswith("K1"):
            vals = []
            for x in u[2:].replace(":", " ").split():
                try:
                    vals.append(float(x))
                except ValueError:
                    pass
            rows.append(vals)
    if cur is not None and rows:
        out[cur] = rows
    return out


if __name__ == "__main__":
    info = write_inp(Path(sys.argv[1]), float(sys.argv[2]) if len(sys.argv) > 2 else 4.0)
    print({k: v for k, v in info.items() if k != "theta"})
