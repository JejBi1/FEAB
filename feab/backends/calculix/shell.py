"""CalculiX S6 shells: deck of a shell DiscreteModel (6 DOFs per node), run, readers of the expanded C3D15 elements.

CalculiX conventions (CalculiX 2.23 User's Manual, shell elements; checked by trials, see docs/methods/en/analyses.md
#shell_static):
- an S6 element is expanded into a C3D15 wedge of thickness t about the mid-surface x - OFFSET t n (*SHELL SECTION,
  OFFSET; a nodal force acts on the mid-surface). The .frd holds the expanded nodes only; the element block (3C) lists them in the order [0:3] corners at -t/2, [3:6] corners at +t/2,
  [6:9] mid-sides at -t/2, [9:12] corners at the mid-surface, [12:15] mid-sides at +t/2. "+" = the element normal
  (x1 - x0) x (x2 - x0);
- *BOUNDARY DOF 1-3 = translations, DOF 4-6 = rotations of the shell node (in its *TRANSFORM axes, else global); a held
  rotation ties the expanded nodes to a knot, and a held rotation about the shell normal (drilling) locks the wall unless
  all three rotations are held: rx and ry held where the normal lies in the x-y plane (a symmetry plane z = const across
  the shell) made the Scordelis-Lo roof 8-11 x too stiff. FEAB leaves the drilling out of a partial rotation constraint
  (`feab.analyses._shell.ShellContext`): a single rotation along the normal is dropped, two held rotations whose plane
  contains the normal become the one rotation about n x w (w = the free axis) in local node axes (*TRANSFORM);
- *NODE PRINT of the shell nodes gives U (mid-surface) and RF = the sum of the forces of its expanded nodes with 7
  significant digits; the moments of the expanded-node forces come from the .frd (6 significant digits);
- loads are consistent nodal forces and moments (*CLOAD DOF 1-6), never *DLOAD, so FEAB and CalculiX see the same load
  vector;
- a mixed model: the solid elements follow the shells as C3D10 (element m + 1 ...; *SOLID SECTION per material group); a
  node shared by a shell and a solid couples them (CalculiX ties the expanded shell nodes to it); the .frd element block
  then has both types, the expansion is read from the C3D15 (type 5) elements;
- *TRANSFORM, TYPE=R gives a node local axes: every *BOUNDARY and *CLOAD of the node is then read in them (the deck turns
  the global loads into the local axes); *NODE PRINT with GLOBAL=YES prints U and RF in global axes.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from feab.backends.calculix import frd
from feab.backends.calculix.frd import mode_table, read_dat, read_dat_all  # noqa: F401  (the readers are shared with twod)
from feab.backends import groups as solid_groups, is_isotropic
from feab.backends.calculix.deck import (DeckError, _f, _lines, boundary_card, cload_card, elastic_constants, material_card,
                                          node_card, text)

JOB = "feab_shell"
BOT, TOP = (0, 1, 2, 6, 7, 8), (3, 4, 5, 12, 13, 14)     # slots of the tri6 nodes in the C3D15 order (mid layer 9 10 11)


def groups(dm) -> list[tuple[int, float, float, float, int, np.ndarray]]:
    """(material index, thickness, density, offset, layup index (-1 = none), element indices) per distinct group, in the
    order of the first element."""
    m = len(dm.arrays["shell_t"])
    off = dm.arrays.get("shell_offset", np.zeros(m))
    lay = dm.arrays.get("shell_layup", np.full(m, -1))
    key = np.stack([dm.arrays["shell_mat"], dm.arrays["shell_t"], dm.arrays["shell_rho"], off, lay], axis=1).astype(float)
    uniq, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
    inv = inv.ravel()
    return [(int(uniq[g, 0]), float(uniq[g, 1]), float(uniq[g, 2]), float(uniq[g, 3]), int(uniq[g, 4]), np.nonzero(inv == g)[0])
            for g in np.argsort(first)]


def layup_cards(li: int, lay: dict, elset: str, off: float, mat_labels: dict) -> str:
    """Materials (engineering constants, once per name in `mat_labels`), one *ORIENTATION per ply (axis 1 = the fibre:
    e1 turned by the angle about the normal, axis 2 in the plane) and the *SHELL SECTION, COMPOSITE of a layup (plies from
    the bottom = the first line)."""
    out = []
    e1, e2 = np.asarray(lay["e1"]), np.asarray(lay["e2"])
    lines = []
    for k, p in enumerate(lay["plies"]):
        if p["material"] not in mat_labels:
            mat_labels[p["material"]] = f"MP{len(mat_labels) + 1}"
            out.append(material_card(mat_labels[p["material"]], p["material"], 0.0, 0.0, p["rho"], eng=p))
        a = np.radians(p["angle"])
        d1, d2 = np.cos(a) * e1 + np.sin(a) * e2, -np.sin(a) * e1 + np.cos(a) * e2
        name = f"OL{li + 1}_{k + 1}"
        out.append(f"*ORIENTATION, NAME={name}\n" + ", ".join(_f(v) for v in (*d1, *d2)) + "\n")
        lines.append(f"{_f(p['thickness'])}, , {mat_labels[p['material']]}, {name}\n")
    out.append(f"*SHELL SECTION, ELSET={elset}, COMPOSITE{f', OFFSET={_f(off)}' if off else ''}\n" + "".join(lines))
    return "".join(out)


def write_deck(dm, path: str | Path, procedure: str, modes: int = 10, title: str = "") -> dict:
    """Deck of `procedure` 'static' (one *STATIC step per load case) or 'modal' (*FREQUENCY, `modes` modes)."""
    if np.any(dm.arrays.get("dT", 0.0)):
        raise DeckError("temperatures of shells are not written to the CalculiX deck: use the own solver (solver 'feab')")
    if dm.ncomp != 6 or "shell_tris" not in dm.arrays:
        raise DeckError("the shell deck needs a shell discrete model (6 DOFs per node)")
    tris = dm.arrays["shell_tris"]
    names = dm.info.get("materials", [])
    out = ["*HEADING\n", (text(title) or "FEAB shell model") + "\n",
           "** written by FEAB (GPL-3.0-or-later); CalculiX runs as a separate program\n", node_card(dm.nodes)]
    grp = groups(dm)
    if procedure == "modal" and any(g[2] <= 0 for g in grp):
        raise DeckError("every material needs a density for natural frequencies")
    plies: dict = {}
    for gi, (mi, t, rho, off, li, els) in enumerate(grp):
        out.append(f"*ELEMENT, TYPE=S6, ELSET=EG{gi + 1}\n" + _lines("%d" + ", %d" * 6, np.column_stack([els + 1, tris[els] + 1])))
        if li >= 0:
            out.append(layup_cards(li, dm.info["layups"][li], f"EG{gi + 1}", off, plies))
            continue
        E, nu = elastic_constants(dm.Ctab[mi])
        out.append(material_card(f"M{gi + 1}", names[mi] if mi < len(names) else mi, E, nu, rho)
                   + f"*SHELL SECTION, ELSET=EG{gi + 1}, MATERIAL=M{gi + 1}{f', OFFSET={_f(off)}' if off else ''}\n{_f(t)}\n")
    solids = []
    for gi, (mi, rho, els) in enumerate(solid_groups(dm) if len(dm.tets) else []):     # mixed: the solid elements
        if procedure == "modal" and rho <= 0:
            raise DeckError("every material needs a density for natural frequencies")
        out.append(f"*ELEMENT, TYPE=C3D10, ELSET=ES{gi + 1}\n"
                   + _lines("%d" + ", %d" * 10, np.column_stack([els + 1 + len(tris), dm.tets[els] + 1])))
        iso = is_isotropic(dm.Ctab[mi])
        E, nu = elastic_constants(dm.Ctab[mi]) if iso else (0.0, 0.0)
        out.append(material_card(f"MS{gi + 1}", names[mi] if mi < len(names) else mi, E, nu, rho, None, "",
                                 None if iso else dm.Ctab[mi])
                   + f"*SOLID SECTION, ELSET=ES{gi + 1}, MATERIAL=MS{gi + 1}\n")
        solids.append({"material": names[mi] if mi < len(names) else None, "elements": int(len(els))})
    out.append(beam_cards(dm, procedure, len(tris) + len(dm.tets)))
    T = dm.arrays.get("shell_frames")
    local = np.zeros(len(dm.nodes), bool) if T is None else ~np.isclose(T, np.eye(3), atol=1e-12).all(axis=(1, 2))
    if local.any():
        uniq, inv = np.unique(np.round(T[local].reshape(-1, 9), 12), axis=0, return_inverse=True)
        for k, row in enumerate(uniq):
            r = row.reshape(3, 3)
            out.append(f"*NSET, NSET=NT{k + 1}\n" + _lines("%d", (np.nonzero(local)[0][inv.ravel() == k] + 1)[:, None])
                       + f"*TRANSFORM, NSET=NT{k + 1}, TYPE=R\n" + ", ".join(_f(c) for c in (*r[:, 0], *r[:, 1])) + "\n")
    fixed = np.nonzero(dm.fixed)[0]
    out.append(boundary_card(fixed, dm.g[fixed], ncomp=6))
    if procedure == "static":
        acc = dm.arrays.get("beam_accel")
        for k, case in enumerate(dm.case_names):
            f = dm.F[:, k].copy()
            grav = "*DLOAD, OP=NEW\n" if acc is not None and np.any(acc[:k]) else ""   # a load of a step stays in ccx
            if acc is not None and np.any(acc[k]):             # the beams: *DLOAD GRAV instead of their nodal inertia forces
                f.reshape(-1, 2, 3)[:, 0] -= dm.arrays["beam_mass"][:, None] * acc[k][None, :]
                a = float(np.linalg.norm(acc[k]))
                grav = "*DLOAD, OP=NEW\n" + "".join(f"EB{mi + 1}, GRAV, {_f(a)}, " + ", ".join(_f(c / a) for c in acc[k]) + "\n"
                                                    for mi in beam_members(dm))
            if local.any():                                    # loads of a node with local axes: in those axes
                f6 = f.reshape(-1, 2, 3)
                f6[local] = np.einsum("nji,ngj->ngi", T[local], f6[local])
            beam_print = "*EL PRINT, ELSET=EBALL\nS\n" if beam_members(dm) else ""   # the section forces of the beams
            out.append(f"** load case {k + 1}: {text(case)}\n*STEP\n*STATIC, SOLVER=SPOOLES\n" + cload_card(f, ", OP=NEW", 6)
                       + grav + "*NODE PRINT, NSET=NALL, GLOBAL=YES\nU, RF\n*NODE FILE\nU, RF\n*EL FILE\nS\n" + beam_print
                       + "*END STEP\n")
    elif procedure == "modal":
        if modes < 1:
            raise DeckError("modes must be at least 1")
        out.append(f"*STEP\n*FREQUENCY, SOLVER=SPOOLES\n{int(modes)}\n*NODE PRINT, NSET=NALL, GLOBAL=YES\nU\n*NODE FILE\nU\n*END STEP\n")
    else:
        raise DeckError(f"unknown shell procedure {procedure!r} (static, modal)")
    Path(path).write_text("".join(out), encoding="ascii", newline="\n")
    return {"procedure": procedure, "nodes": len(dm.nodes), "elements": int(len(tris)), "element": "S6",
            "boundary_dofs": int(len(fixed)), "transformed_nodes": int(local.sum()),
            "sections": [{"material": names[mi] if 0 <= mi < len(names) else None,
                          "layup": dm.info["layups"][li]["part"] if li >= 0 else None, "thickness": t, "offset": off,
                          "elements": int(len(els))} for mi, t, _, off, li, els in grp],
            **({"solids": solids} if solids else {}),
            **({"beams": int(len(dm.arrays["beam_elements"]))} if "beam_elements" in dm.arrays else {})}


def beam_ids(dm) -> np.ndarray:
    """Element ids of the B32R beams (after the shells and the solids)."""
    k = len(dm.arrays.get("beam_elements", ()))
    return len(dm.arrays["shell_tris"]) + len(dm.tets) + 1 + np.arange(k)


def _beam_constants(m: dict) -> dict:
    """Engineering constants of a beam material in the member axes: E in every direction, nu 0, G of the material (beam
    theory: no lateral strain, so a cross-section tied rigidly at a knot does not stiffen the beam)."""
    E, G = m["E"], m["G"]
    return {"E1": E, "E2": E, "E3": E, "nu12": 0.0, "nu13": 0.0, "nu23": 0.0, "G12": G, "G13": G, "G23": G}


def beam_members(dm) -> list[int]:
    """Indices of the B32R members (not the trusses) of a model with beams."""
    return [mi for mi, m in enumerate(dm.info.get("beams", {}).get("members", [])) if m.get("kind", "beam") != "truss"]


def beam_cards(dm, procedure: str, before: int) -> str:
    """The frame members: per beam member *ELEMENT TYPE=B32R (ids after the `before` shell and solid elements), its
    material (`_beam_constants` in the member axes) and per group of elements with the same axes (one group on a straight
    member, one per element on an arc) an *ORIENTATION and a *BEAM SECTION (the dims of `_beams.ccx_section`, the
    1-direction = the section axis z of FEAB); per truss member a SPRINGA (k = E A / L) and MASS elements (rho A L / 2) at
    its ends; the released ends tied to their frame nodes in the three translations (*EQUATION)."""
    if "beams" not in dm.info:
        return ""
    els, own, axes = dm.arrays["beam_elements"], dm.arrays["beam_member"], dm.arrays["beam_axes"]
    out = []
    for mi in beam_members(dm):
        m = dm.info["beams"]["members"][mi]
        k = np.nonzero(own == mi)[0]
        if procedure == "modal" and m["rho"] <= 0:
            raise DeckError(f"member {m['name']!r}: the material needs a density for natural frequencies")
        out.append(f"** member {text(m['name'])}: section {text(m['section'])}\n*ELEMENT, TYPE=B32R, ELSET=EB{mi + 1}\n"
                   + _lines("%d, %d, %d, %d", np.column_stack([before + 1 + k, els[k] + 1]))
                   + material_card(f"MB{mi + 1}", m["material"], 0.0, 0.0, m["rho"], eng=_beam_constants(m)))
        _, grp = np.unique(np.round(axes[k].reshape(len(k), 9), 12), axis=0, return_inverse=True)
        grp = grp.ravel()
        for g in range(int(grp.max()) + 1):
            name = f"EB{mi + 1}" if grp.max() == 0 else f"EB{mi + 1}_{g + 1}"
            R = axes[k[grp == g][0]]
            if grp.max() > 0:
                out.append(f"*ELSET, ELSET={name}\n" + _lines("%d", (before + 1 + k[grp == g])[:, None]))
            out.append(f"*ORIENTATION, NAME=O{name}\n" + ", ".join(_f(v) for v in (*R[0], *R[1])) + "\n"
                       + f"*BEAM SECTION, ELSET={name}, MATERIAL=MB{mi + 1}, SECTION={m['ccx_section']}, "
                         f"ORIENTATION=O{name}\n"
                       + ", ".join(_f(v) for v in m["dims"]) + "\n" + ", ".join(_f(v) for v in R[2]) + "\n")
    nxt = before + 1 + len(els)
    for t, mi in enumerate(dm.arrays["beam_truss_member"]):
        m = dm.info["beams"]["members"][mi]
        a, b = dm.arrays["beam_trusses"][t]
        mass = m["rho"] * m["A"] * m["length"] / 2
        if procedure == "modal" and mass <= 0:
            raise DeckError(f"member {m['name']!r}: the material needs a density for natural frequencies")
        out.append(f"** truss member {text(m['name'])}: section {text(m['section'])}\n"
                   f"*ELEMENT, TYPE=SPRINGA, ELSET=ET{mi + 1}\n{nxt}, {a + 1}, {b + 1}\n*SPRING, ELSET=ET{mi + 1}\n\n{_f(m['k'])}\n")
        nxt += 1
        if mass > 0:
            out.append(f"*ELEMENT, TYPE=MASS, ELSET=MT{mi + 1}\n{nxt}, {a + 1}\n{nxt + 1}, {b + 1}\n"
                       f"*MASS, ELSET=MT{mi + 1}\n{_f(mass)}\n")
            nxt += 2
    ties = dm.arrays.get("beam_ties")
    if ties is not None and len(ties):
        out.append("** released member ends: tied to the frame node in the translations (a spherical hinge)\n*EQUATION\n"
                   + "".join(f"2\n{a + 1}, {d}, 1., {f + 1}, {d}, -1.\n" for a, f in ties for d in (1, 2, 3)))
    if beam_members(dm):
        out.append("*ELSET, ELSET=EBALL\n" + "".join(f"EB{mi + 1}\n" for mi in beam_members(dm)))
    return "".join(out)


def _frd_nodes(body: str) -> tuple[np.ndarray, np.ndarray]:
    """Ids and coordinates of the lines of a node block (' -1', the id of the width of the rest, three E12.5)."""
    raw = frd.uniform_lines(body)
    if raw is not None and raw.shape[1] - 1 - 3 - 3 * frd.W >= 1:
        w = raw.shape[1] - 1 - 3 - 3 * frd.W
        return frd._integers(raw[:, 3:3 + w]), frd._columns(raw, 3 + w, 3)
    ids, xyz = [], []
    for ln in body.splitlines():
        w = len(ln) - 3 - 36
        ids.append(int(ln[3:3 + w]))
        xyz.append([float(ln[3 + w + 12 * j:3 + w + 12 * (j + 1)]) for j in range(3)])
    return np.array(ids, np.int64), np.array(xyz, float).reshape(-1, 3)


def _frd_elements(body: str, m: int, label: str) -> np.ndarray:
    """Connectivity (m, L, 15) of the expanded elements of an element block (a ' -1' line and the ' -2' lines of each
    element): L C3D15 per shell element, one per layer of a composite section (L = 1 without), numbered k + L e + l (shell
    element e, layer l from the bottom; k = 1, or m + 1 for a composite section: CalculiX numbers the expanded elements
    after the shell elements)."""
    try:
        a = np.array(body.split(), dtype=np.int64)
    except ValueError:
        a = np.zeros(0, np.int64)
    if a.size and a.size % 22 == 0:                                   # 5 numbers of the ' -1' line, 10 + 5 on two ' -2' lines
        a = a.reshape(-1, 22)
        if (a[:, 0] == -1).all() and (a[:, 5] == -2).all() and (a[:, 16] == -2).all() and len(a) >= m and len(a) % m == 0 \
                and np.array_equal(a[:, 1], a[0, 1] + np.arange(len(a))):
            return np.concatenate([a[:, 6:16], a[:, 17:22]], axis=1).reshape(m, len(a) // m, 15)
    els, cur = {}, None
    for ln in body.splitlines():                                     # C3D15 (frd type 5) only: a mixed model has C3D10 too
        if ln.startswith(" -1"):
            f = ln.split()
            cur = els.setdefault(int(f[1]), []) if len(f) < 3 or int(f[2]) == 5 else None
        elif ln.startswith(" -2") and cur is not None:
            cur.extend(int(v) for v in ln[3:].split())
    k0 = min(els) if els else 1
    L = max(len(els) // m, 1)
    try:
        conn = np.array([els[k0 + i] for i in range(m * L)], np.int64)
    except (KeyError, ValueError):
        raise DeckError(f"{label}: the expanded C3D15 elements are missing or incomplete") from None
    if conn.shape != (m * L, 15):
        raise DeckError(f"{label}: an expanded element has not 15 nodes")
    return conn.reshape(m, L, 15)


def faces(layers: np.ndarray) -> np.ndarray:
    """(m, 15) of the expanded layers (m, L, 15): the bottom slots of the first layer, the top slots of the last one, the
    rest of the first layer (the bottom and top faces of the whole wall)."""
    out = layers[:, 0].copy()
    out[:, TOP] = layers[:, -1][:, TOP]
    return out


def expansion_of_text(txt: str, m: int, label: str = "") -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(expanded node ids (m, L, 15) in the C3D15 order, L layers, ids of the .frd node block, their coordinates) of the m
    shell elements, from the text of the .frd."""
    ids, xyz, conn = [], [], None
    for kind, _, body in frd.iter_blocks(txt):
        if kind == "2C":
            i, x = _frd_nodes(body)
            ids.append(i)
            xyz.append(x)
        elif kind == "3C":
            conn = _frd_elements(body, m, label)
            break
    if conn is None:
        raise DeckError(f"{label}: the expanded C3D15 elements are missing or incomplete")
    return (conn, np.concatenate(ids) if ids else np.zeros(0, np.int64),
            np.concatenate(xyz) if xyz else np.zeros((0, 3)))


def expansion(path: str | Path, m: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(expanded node ids (m, L, 15) in the C3D15 order, ids of the .frd node block, their coordinates) of the m elements."""
    return expansion_of_text(frd.read_text(path), m, str(path))


def read_expanded(path: str | Path, m: int, names, dm=None):
    """The expansion (m, L, 15) of the m shell elements, the result blocks named in `names` ({name: [Block]}) and the
    expanded nodes (ids, coordinates), the .frd read once; with the discrete model `dm` of a model with beams also the
    beam expansion (`beam_expansion`: pairs of beam node and expanded node, and the expanded elements X20) as the fourth
    and fifth item."""
    txt = frd.read_text(path)
    got = {k: [] for k in names}
    for b in frd.parse_frd(txt, tuple(names), str(path)):
        got[b.name].append(b)
    conn, ids, xyz = expansion_of_text(txt, m, str(path))
    if dm is not None:
        return conn, got, (ids, xyz), *beam_expansion(txt, dm)
    return conn, got, (ids, xyz)


FRD_HE20 = np.r_[0:12, 16:20, 12:16]      # CalculiX node k of a C3D20 = node FRD_HE20[k] of the .frd element (type 4)


def beam_expansion(txt: str, dm) -> tuple[tuple[np.ndarray, np.ndarray], np.ndarray]:
    """The expanded nodes of the B32R beams (frd type 4, 20 nodes per element) assigned to their beam nodes: ((beam node
    ids (k,), expanded node ids (k,)), each pair once; the coordinates (e, 20, 3) of the expanded elements in the CalculiX
    node order). An expanded node belongs to the beam node of its element nearest along the element axis (CalculiX expands
    a beam node into the nodes of its cross-section)."""
    els = dm.arrays.get("beam_elements")
    if els is None or not len(els):
        return (np.zeros(0, np.int64), np.zeros(0, np.int64)), np.zeros((0, 20, 3))
    want = {int(e): k for k, e in enumerate(beam_ids(dm))}
    conn, cur, ids, xyz = {}, None, [], []
    for kind, _, body in frd.iter_blocks(txt):
        if kind == "2C":
            i, x = _frd_nodes(body)
            ids.append(i)
            xyz.append(x)
        elif kind == "3C":
            for ln in body.splitlines():
                if ln.startswith(" -1"):
                    f = ln.split()
                    cur = conn.setdefault(want[int(f[1])], []) if int(f[1]) in want else None
                elif ln.startswith(" -2") and cur is not None:
                    cur.extend(int(v) for v in ln[3:].split())
            break
    if len(conn) != len(els) or any(len(v) != 20 for v in conn.values()):
        raise DeckError("the expanded B32R elements (20 nodes) are missing or incomplete in the .frd")
    ids, xyz = np.concatenate(ids), np.concatenate(xyz)
    lut = np.full(int(ids.max()) + 1, -1, np.int64)
    lut[ids] = np.arange(len(ids))
    bn, xn, X20 = [], [], []
    for k, e in enumerate(els):
        xid = np.array(conn[k], np.int64)
        X20.append(xyz[lut[xid[FRD_HE20]]])
        P = dm.nodes[e]                                            # end, middle, end
        ax = (P[2] - P[0]) / np.linalg.norm(P[2] - P[0])
        s = (xyz[lut[xid]] - P[0]) @ ax
        near = np.argmin(np.abs(s[:, None] - ((P - P[0]) @ ax)[None, :]), axis=1)
        bn.append(e[near])
        xn.append(xid)
    pairs = np.unique(np.stack([np.concatenate(bn), np.concatenate(xn)], axis=1), axis=0)
    X20 = np.array(X20)
    other = X20[:, [1, 2, 3, 0, 5, 6, 7, 4]]                          # the edges of the two faces 1-4 and 5-8: their middle
    off = np.linalg.norm(X20[:, 8:16] - 0.5 * (X20[:, :8] + other), axis=2)    # nodes 9-16 (also on an arc element)
    if (off > 0.25 * np.linalg.norm(other - X20[:, :8], axis=2)).any():
        raise DeckError("the expanded B32R elements are not in the C3D20 node order")
    return (pairs[:, 0], pairs[:, 1]), X20


def gather(block, ids: np.ndarray, ncomp: int) -> np.ndarray:
    """Values of a .frd block at the expanded node ids (any shape) -> ids.shape + (ncomp,)."""
    if not ids.size:
        return np.zeros((*ids.shape, ncomp))
    lut = np.full(int(max(block.node_ids.max(), ids.max())) + 1, -1, np.int64)
    lut[block.node_ids] = np.arange(len(block.node_ids))
    pos = lut[ids]
    if (pos < 0).any():
        raise DeckError("the .frd output has no value for some expanded nodes")
    return block.values[pos, :ncomp]


def node_mean(tris: np.ndarray, per_elem: np.ndarray, n: int) -> np.ndarray:
    """Mean over the elements of the values (m, 6, k) at the tri6 nodes -> (n, k)."""
    cnt = np.maximum(np.bincount(tris.ravel(), minlength=n), 1).astype(float)
    return np.stack([np.bincount(tris.ravel(), per_elem[..., c].ravel(), minlength=n) / cnt
                     for c in range(per_elem.shape[-1])], axis=1)
