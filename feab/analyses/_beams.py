"""Beams in the mixed model: the frame members of the project (`Project.frame`) as CalculiX B32R elements (beams) and
SPRINGA elements (truss members) in `shell_static` / `shell_modal`, next to the shells (S6) and the solids (C3D10).

- A beam member runs from its start node to its end node in quadratic elements (end, middle, end), straight or along its
  circular arc (`through`: the element nodes on the arc, the middle nodes too). A frame node that lies on a node of the
  mesh (within `JOIN_TOL` x the model size) IS that node: the member shares it with the shell (CalculiX ties the expanded
  beam and the expanded shell at the node, a knot: rigid in the rotations about the in-plane axes, a hinge about the
  shell normal, on which the expanded shell nodes lie) or with a solid (a ball joint: the solid nodes have no rotation).
  The other frame nodes are new nodes after the mesh nodes.
- A member that runs along shell nodes (a stiffener on a shell edge, straight or on its arc) takes those nodes in order as
  its element nodes (corner, mid-side, corner, ... of the tri6 edges: an odd number of nodes from end to end); otherwise
  it gets `segments` elements (0 = automatic: ceil(L / max(mesh size, 2 x the section depth)), at least 2, on an arc at
  most 2 x `Frame.arc_angle` per element) on new nodes.
- A truss member (`kind` truss) is one CalculiX SPRINGA element (an axial spring k = E A / L between its end nodes,
  translations only, not expanded), its mass rho A L in halves at the ends. Measured on a shell node: the elongation
  F / k to 1e-7.
- An end release of a beam member: the released end is a new node at the frame node, tied to it in the three
  translations (*EQUATION): a spherical hinge, so the release must be T, My and Mz together (CalculiX takes no equation on
  a rotation of an expanded beam or shell: measured, the rotation is not carried). Releasing T at both ends would let the
  member spin: refused, as the other release sets.
- CalculiX spreads a force on a beam node over the expanded section, which deforms locally (more with shorter elements;
  measured on a free cantilever 50 mm, RECT 6 x 6, axial tip force: the tip moves 5 % (2 elements) to 30 % (10
  elements) more than F L / (E A), a PIPE 12 x 1.5 18 % to 470 %; the bending deflection is not affected, 3 %; on a
  middle node of an element far more). Hence the automatic element length of at least twice the section depth, loads
  only on the end nodes, and an acceleration of the beams is written as *DLOAD GRAV on their element sets (exact: 1e-7),
  not as nodal forces (the PIPE: +25 % axially).
- Sections (CalculiX 2.23 *BEAM SECTION of B32R): rect -> RECT (h along the section axis z, b along y), circle -> PIPE with
  the wall = the radius (measured: 0.7 % stiffer in bending than the exact circle, CIRC 2.3 %), tube -> PIPE (outer
  radius, wall), rhs -> BOX (h, b, the wall on the four sides; the corner radii are left out); a truss member takes any
  section (only its area A). The other shapes (I, U, L, T, ...) have no B32R section: CalculiX has a general section only
  for its U1 beam, which does not run together with expanded shells (measured: "first thickness ... is zero"), and RECT
  strands with offsets carry bending right but are about 100 x too stiff in torsion (measured: the strands are tied at
  every node). The section axis z of FEAB (`up`, `roll`, `arc_up`) is the 1-direction of CalculiX.
- Material: the elastic constants of the beam are E in every direction, Poisson's ratio 0 and the shear modulus G =
  E / (2 (1 + nu)) of the material, in the member axes (*ELASTIC, TYPE=ENGINEERING CONSTANTS with an *ORIENTATION; on an
  arc per element, along its chord). Beam theory has no lateral strain; CalculiX ties the cross-section of an expanded
  beam rigidly at a node it shares with a shell (a knot), and with nu > 0 a stiffener sharing every node is then held
  against its Poisson contraction: measured 1.35 x too stiff in bending (= (1 - nu) / ((1 + nu) (1 - 2 nu)) at nu 0.3),
  with nu = 0 and the true G 0.05 % from beam theory.
- Section forces: `section_forces` (below), from the stresses CalculiX prints at the integration points; a truss member
  N = k (u_end - u_start) . e.
- Not in this version: overrides of the section values, member loads.

Data only for the deck and the results: `Beams` (new nodes, elements, the section of each member).
"""
from __future__ import annotations

import dataclasses as dc
import math

import numpy as np

from feab.analytic import frame as F
from feab.discrete import DiscretizationError
from feab.mesh.small import inv3

JOIN_TOL = 1e-6               # a frame node on a mesh node / a mesh node on a member: distance below JOIN_TOL x the model size
SPHERICAL = {"T", "My", "Mz"}  # the one end release CalculiX can make (translations tied, every rotation free)


@dc.dataclass
class Beams:
    first: int                  # id of the first new node (= the number of mesh nodes)
    xyz: np.ndarray             # (k, 3) new nodes
    elements: np.ndarray        # (e, 3) node ids (end, middle, end) of the B32R elements
    member: np.ndarray          # (e,) member index of each element
    axes: np.ndarray            # (e, 3, 3) member axes x y z (rows) of each element (on an arc along its chord)
    members: list[dict]         # per member: name, kind, section, CalculiX section type and dims, axes, material, E, nu, G,
                                # rho, the section values, length, elements, along_shell, curved, nodes (ids from start to end)
    joint: dict[str, int]       # frame node -> node id
    node_mass: np.ndarray       # (first + k,) nodal masses: B32R rho A L (1/6, 2/3, 1/6 per element), truss rho A L / 2
    beam_mass: np.ndarray       # (first + k,) the B32R part of node_mass (the deck writes it as *DLOAD GRAV)
    trusses: np.ndarray         # (t, 2) node ids (start, end) of the SPRINGA elements
    truss_member: np.ndarray    # (t,) member index
    ties: np.ndarray            # (r, 2) released end node, frame node: tied in the three translations

    @property
    def n_nodes(self) -> int:
        return self.first + len(self.xyz)


def ccx_section(sec) -> tuple[str, list[float]]:
    """CalculiX B32R section (type, dims) of a FEAB section, or DiscretizationError."""
    d = sec.dims
    if sec.shape == "rect":
        return "RECT", [d["h"], d["b"]]
    if sec.shape == "circle":
        return "PIPE", [d["d"] / 2, d["d"] / 2]
    if sec.shape == "tube":
        return "PIPE", [d["D"] / 2, d["t"]]
    if sec.shape == "rhs":
        return "BOX", [d["h"], d["b"], d["t"], d["t"], d["t"], d["t"]]
    raise DiscretizationError(f"section {sec.name!r} ({sec.shape or 'profile'}): a beam of the mixed model in CalculiX needs a "
                              "rect, circle, tube or rhs section (B32R; a general section exists only for the U1 beam, which "
                              "does not run with shells); an I, U, L or T profile is a member of the own solver (setting "
                              "solver 'feab') or a truss member")


def _arc_points(pa, through, pb, n_el: int) -> np.ndarray:
    """2 n + 1 points along the arc start - through - end (equal angles)."""
    cen, r, nrm, e1, e2, th = F.arc(pa, through, pb)
    t = np.linspace(0.0, th, 2 * n_el + 1)
    return cen + r * (np.cos(t)[:, None] * e1 + np.sin(t)[:, None] * e2)


def build(project, mesh, shell_nodes: np.ndarray, own: bool = False) -> Beams | None:
    """The beams and trusses of the project frame on the mesh (None without a frame). `own` = for the own solver of the
    mixed model (`feab.analyses._mixed`): any section (also I, U, L, T and overrides; the member axes in the principal axes
    of the section), any end release (kept in the member, no tie nodes)."""
    fr = project.frame
    if fr is None or not fr.members:
        return None
    size = float(np.ptp(mesh.nodes, axis=0).max()) or 1.0
    tol = JOIN_TOL * size
    h = float(getattr(project.mesh, "size", 0.0) or size / 10)
    X = mesh.nodes
    S = X[np.asarray(shell_nodes, np.int64)]
    xyz: list[np.ndarray] = []
    joint: dict[str, int] = {}
    pos = {n.name: np.asarray(n.xyz, float) for n in fr.nodes}

    def new_node(p) -> int:
        xyz.append(np.asarray(p, float))
        return len(X) + len(xyz) - 1

    def node_at(name: str) -> int:
        if name not in pos:
            raise DiscretizationError(f"frame: unknown node {name!r}")
        if name not in joint:
            d = np.linalg.norm(X - pos[name], axis=1)
            i = int(np.argmin(d))
            joint[name] = i if d[i] <= tol else new_node(pos[name])
        return joint[name]

    secs = {fs.name: fs for fs in fr.sections}
    members, rows, owner, axes, trusses, t_owner, ties = [], [], [], [], [], [], []
    mass: dict[int, float] = {}
    bmass: dict[int, float] = {}
    for mi, m in enumerate(fr.members):
        if m.section not in secs:
            raise DiscretizationError(f"member {m.name!r}: unknown section {m.section!r}")
        fs = secs[m.section]
        if fs.override and not own:
            raise DiscretizationError(f"section {fs.name!r}: overrides of the section values are not in the mixed model in "
                                      "CalculiX (it integrates the section from its dimensions)")
        sec = F.section_of(fs)
        try:
            mat = project.material(fs.material)
        except Exception as e:                                   # noqa: BLE001 - the project names the problem
            raise DiscretizationError(f"section {fs.name!r}: {e}") from None
        a, b = node_at(m.start), node_at(m.end)
        pa, pb = pos[m.start], pos[m.end]
        G = mat.E / (2 * (1 + mat.nu))
        rec = {"name": m.name, "kind": m.kind, "section": fs.name, "shape": sec.shape, "material": fs.material,
               "E": float(mat.E), "nu": float(mat.nu), "G": float(G), "rho": float(mat.rho), "A": float(sec.A),
               "Iy": float(sec.Iy), "Iz": float(sec.Iz), "J": float(sec.J),
               "Asy": float(F.shear_areas(sec)[0]), "Asz": float(F.shear_areas(sec)[1]), "alpha": float(sec.alpha) if own else 0.0,
               "release_start": list(m.release_start), "release_end": list(m.release_end)}
        if m.kind == "truss":
            if m.release_start or m.release_end:
                raise DiscretizationError(f"member {m.name!r}: a truss member has hinged ends already (no releases)")
            L = float(np.linalg.norm(pb - pa))
            if L <= tol:
                raise DiscretizationError(f"member {m.name!r} has zero length")
            e = (pb - pa) / L
            trusses.append((a, b))
            t_owner.append(mi)
            for n in (a, b):
                mass[n] = mass.get(n, 0.0) + mat.rho * sec.A * L / 2
            rec.update({"element": "SPRINGA", "k": float(mat.E * sec.A / L), "length": L, "axis": [float(v) for v in e],
                        "elements": 1, "along_shell": False, "curved": False, "nodes": [a, b]})
            members.append(rec)
            continue
        typ, dims = ccx_section(sec) if not own else ("", [])
        for end, rel in (("start", m.release_start), ("end", m.release_end)):
            if rel and set(rel) != SPHERICAL and not own:
                raise DiscretizationError(f"member {m.name!r}: release_{end} {sorted(rel)}: CalculiX releases an end only "
                                          "as a spherical hinge (T, My and Mz together: the end is tied in the translations; "
                                          "an equation on a rotation is not carried); other releases are members of the "
                                          "own solver (setting solver 'feab')")
        if m.release_start and m.release_end and not own:
            raise DiscretizationError(f"member {m.name!r}: both ends released (T at both ends): the member would spin about "
                                      "its axis")
        # the element nodes: on the shell (a stiffener), else new nodes along the line or the arc
        if m.through is not None:
            try:
                cen, r, nrm, e1, e2, th = F.arc(pa, m.through, pb)
            except F.FrameError as ex:
                raise DiscretizationError(f"member {m.name!r}: {ex}") from None
            L = r * th
            d = S - cen
            t = np.arctan2(d @ e2, d @ e1) % (2 * math.pi)
            on = (np.abs(d @ nrm) <= tol) & (np.abs(np.linalg.norm(d - (d @ nrm)[:, None] * nrm, axis=1) - r) <= tol)                 & (t > tol / r) & (t < th - tol / r)
        else:
            L = float(np.linalg.norm(pb - pa))
            if L <= tol:
                raise DiscretizationError(f"member {m.name!r} has zero length")
            e = (pb - pa) / L
            t = (S - pa) @ e
            on = (t > tol) & (t < L - tol) & (np.linalg.norm(S - pa - t[:, None] * e, axis=1) <= tol)
        sa = new_node(pa) if m.release_start and not own else a  # CalculiX: a released end is a new node tied to the frame
        sb = new_node(pb) if m.release_end and not own else b    # node (the own solver releases it in the element)
        for s_, f_ in ((sa, a), (sb, b)):
            if s_ != f_:
                ties.append((s_, f_))
        if on.any():
            ids = np.asarray(shell_nodes, np.int64)[on][np.argsort(t[on])]
            chain = [sa, *ids.tolist(), sb]
            if len(chain) % 2 == 0:
                raise DiscretizationError(f"member {m.name!r} runs along {len(ids)} shell nodes: with its ends that is an "
                                          "even number, so they are not the corner and mid-side nodes of whole element "
                                          "edges; let the member start and end at corner nodes of the shell edge")
        else:
            n_el = m.segments or max(2, math.ceil(L / max(h, 2 * max(F.depth(sec)))))
            if m.through is not None:
                n_el = m.segments or max(n_el, math.ceil(math.degrees(th) / (2 * fr.arc_angle)))
                new = _arc_points(pa, m.through, pb, n_el)[1:-1]
            else:
                new = [pa + (pb - pa) * (j / (2 * n_el)) for j in range(1, 2 * n_el)]
            chain = [sa, *[new_node(p) for p in new], sb]
        allx = lambda i: X[i] if i < len(X) else xyz[i - len(X)]       # noqa: E731
        el_axes = []
        for j in range(0, len(chain) - 2, 2):
            rows.append(chain[j:j + 3])
            owner.append(mi)
            p0, p1, p2 = (allx(i) for i in chain[j:j + 3])
            up = m.up
            if up is None and m.through is not None:
                up = nrm if m.arc_up == "normal" else cen - p1
            try:
                R = F.member_axes(p2 - p0, up, m.roll, rec["alpha"])
            except F.FrameError as ex:
                raise DiscretizationError(f"member {m.name!r}: {ex}") from None
            axes.append(R)
            el_axes.append(R)
            Le = float(_element_lengths(np.array([[p0, p1, p2]]), {})[0])
            for n, w in zip(chain[j:j + 3], (1 / 6, 2 / 3, 1 / 6)):
                bmass[n] = bmass.get(n, 0.0) + w * mat.rho * sec.A * Le
        R0 = el_axes[0]
        rec.update({"element": "B32R", "ccx_section": typ, "dims": dims, "n1": [float(v) for v in R0[2]],
                    "axis": [float(v) for v in R0[0]], "y": [float(v) for v in R0[1]], "length": float(L),
                    "elements": (len(chain) - 1) // 2, "along_shell": bool(on.any()), "curved": m.through is not None,
                    "released": [end for end, s_ in (("start", sa != a), ("end", sb != b)) if s_],
                    "nodes": [int(v) for v in chain]})
        members.append(rec)
    n_all = len(X) + len(xyz)
    node_mass, beam_mass = np.zeros(n_all), np.zeros(n_all)
    for d_, arr in ((bmass, beam_mass), (mass, node_mass)):
        for i, v in d_.items():
            arr[i] += v
    node_mass += beam_mass
    return Beams(len(X), np.array(xyz, float).reshape(-1, 3), np.array(rows, np.int64).reshape(-1, 3),
                 np.array(owner, np.int64), np.array(axes, float).reshape(-1, 3, 3), members, joint, node_mass, beam_mass,
                 np.array(trusses, np.int64).reshape(-1, 2), np.array(t_owner, np.int64), np.array(ties, np.int64).reshape(-1, 2))


def info(b: Beams) -> dict:
    """The beams for the info of a discrete model or a result (JSON)."""
    return {"members": b.members, "first_node": b.first, "nodes": int(len(b.xyz)), "elements": int(len(b.elements)),
            "trusses": int(len(b.trusses)), "joints": {k: int(v) for k, v in b.joint.items()},
            "joined_to_mesh": sorted(k for k, v in b.joint.items() if v < b.first),
            "released_ends": [[int(a), int(f)] for a, f in b.ties],
            "mass_t": float(b.node_mass.sum()), "element": "B32R (CalculiX: expanded to C3D20R); truss: SPRINGA"}


# ------------------------------------------------------------------------------------------------ section forces
# CalculiX 2.23 writes the beam section forces only for beams that are not expanded (OUTPUT=2D), which shells do not
# allow. They are made here, as CalculiX itself balances the expanded element: the internal nodal forces of every C3D20R
# f = sum over its integration points of B^T sigma w det J, with the stresses CalculiX prints at those points (*EL PRINT,
# in the member axes of the *ORIENTATION) and its own integration scheme of the section (gauss3d13 for RECT,
# beamintscheme for PIPE and BOX; CalculiX source), minus the consistent body load (*DLOAD GRAV) of the element. The forces
# on the 8 nodes of an end face of the element, summed and taken about the beam node, are the end forces of the element;
# in the member axes they are the section forces N Vy Vz T My Mz (sign of FEAB: N tension, M_y = int z sigma dA,
# M_z = -int y sigma dA). Equilibrium of an element holds to the 7 digits of the .dat.

C3D20_NAT = np.array([(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1), (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1),
                      (0, -1, -1), (1, 0, -1), (0, 1, -1), (-1, 0, -1), (0, -1, 1), (1, 0, 1), (0, 1, 1), (-1, 0, 1),
                      (-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0)], float)       # CalculiX node order of the C3D20(R)


def c3d20_shape(p: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Shape functions (k, 20) and their natural derivatives (k, 20, 3) of the 20-node hexahedron at the points p (k, 3)."""
    p = np.atleast_2d(np.asarray(p, float))
    x, y, z = (p[:, i][:, None] for i in range(3))
    a, b, c = (C3D20_NAT[:, i][None, :] for i in range(3))
    N = np.zeros((len(p), 20))
    dN = np.zeros((len(p), 20, 3))
    corner = (a != 0) & (b != 0) & (c != 0)
    fx, fy, fz = 1 + a * x, 1 + b * y, 1 + c * z
    Nc = fx * fy * fz * (a * x + b * y + c * z - 2) / 8
    dc = [a * fy * fz * (2 * a * x + b * y + c * z - 1) / 8, b * fx * fz * (a * x + 2 * b * y + c * z - 1) / 8,
          c * fx * fy * (a * x + b * y + 2 * c * z - 1) / 8]
    gx, gy, gz = np.where(a == 0, 1 - x * x, fx), np.where(b == 0, 1 - y * y, fy), np.where(c == 0, 1 - z * z, fz)
    hx, hy, hz = np.where(a == 0, -2 * x, a), np.where(b == 0, -2 * y, b), np.where(c == 0, -2 * z, c)
    Nm = gx * gy * gz / 4
    dm = [hx * gy * gz / 4, gx * hy * gz / 4, gx * gy * hz / 4]
    cm = np.broadcast_to(corner, N.shape)
    N[:] = np.where(cm, Nc, Nm)
    for i in range(3):
        dN[:, :, i] = np.where(cm, dc[i], dm[i])
    return N, dN


def integration_points(ccx_section: str, dims) -> np.ndarray:
    """(k, 4) natural coordinates (xi along the beam, eta, zeta across) and weights of the integration points of an expanded
    B32R, in the order CalculiX prints them: RECT the 2 x 5 x 5 points of gauss3d13 (the 2 x 2 x 2 Gauss points first, then
    per xi the 5 x 5 grid without them; the 1D rule 0, +-1/sqrt 3, +-sqrt(6/7) with 28/45, 27/55, 98/495), PIPE and BOX the
    points of beamintscheme (16 / 32)."""
    s3, s67 = 1 / math.sqrt(3), math.sqrt(6 / 7)
    if ccx_section == "RECT":
        w1 = {0.0: 28 / 45, s3: 27 / 55, s67: 98 / 495}
        rows = [(x, e, z) for z in (-s3, s3) for e in (-s3, s3) for x in (-s3, s3)]
        grid = (-s67, -s3, 0.0, s3, s67)
        for x in (-s3, s3):
            rows += [(x, e, z) for z in grid for e in grid if not (abs(e) == s3 and abs(z) == s3)]
        return np.array([(x, e, z, w1[abs(e)] * w1[abs(z)]) for x, e, z in rows])
    if ccx_section == "PIPE":
        r_out, t = dims
        ratio2 = ((r_out - t) / r_out) ** 2
        r = math.sqrt((ratio2 + 1) / 2)
        return np.array([(x, r * math.cos(j * math.pi / 4), r * math.sin(j * math.pi / 4), math.pi / 4 * (1 - ratio2) / 2)
                         for x in (-s3, s3) for j in range(8)])
    if ccx_section == "BOX":
        a, b, t1, t2, t3, t4 = dims
        ab = a * b
        pts = [(-(t4 - b) / b, -(t1 - a) / a, -((((-2 * a) + 2 * t1 + t3) * t4 + t1 * t2 - 2 * b * t1) / ab) / 6),
               (-((3 * t4 - t2 - 2 * b) / b) / 4, -(t1 - a) / a, -((2 * t1 * t4 + 2 * t1 * t2 - 4 * b * t1) / ab) / 3),
               (-((t4 - t2) / b) / 2, -(t1 - a) / a, -((t1 * t4 + t1 * t2 - 2 * b * t1) / ab) / 3),
               (-((t4 - 3 * t2 + 2 * b) / b) / 4, -(t1 - a) / a, -((2 * t1 * t4 + 2 * t1 * t2 - 4 * b * t1) / ab) / 3),
               ((t2 - b) / b, -(t1 - a) / a, -((t1 * t4 + t2 * t3 + (2 * t1 - 2 * a) * t2 - 2 * b * t1) / ab) / 6),
               ((t2 - b) / b, ((t3 - 3 * t1 + 2 * a) / a) / 4, -((2 * t2 * t3 + (2 * t1 - 4 * a) * t2) / ab) / 3),
               ((t2 - b) / b, ((t3 - t1) / a) / 2, -((t2 * t3 + (t1 - 2 * a) * t2) / ab) / 3),
               ((t2 - b) / b, ((3 * t3 - t1 - 2 * a) / a) / 4, -((2 * t2 * t3 + (2 * t1 - 4 * a) * t2) / ab) / 3),
               ((t2 - b) / b, (t3 - a) / a, -((t3 * t4 + (2 * t2 - 2 * b) * t3 + (t1 - 2 * a) * t2) / ab) / 6),
               (-((t4 - 3 * t2 + 2 * b) / b) / 4, (t3 - a) / a, -((2 * t3 * t4 + (2 * t2 - 4 * b) * t3) / ab) / 3),
               (-((t4 - t2) / b) / 2, (t3 - a) / a, -((t3 * t4 + (t2 - 2 * b) * t3) / ab) / 3),
               (-((3 * t4 - t2 - 2 * b) / b) / 4, (t3 - a) / a, -((2 * t3 * t4 + (2 * t2 - 4 * b) * t3) / ab) / 3),
               (-(t4 - b) / b, (t3 - a) / a, -((((-2 * a) + t1 + 2 * t3) * t4 + (t2 - 2 * b) * t3) / ab) / 6),
               (-(t4 - b) / b, ((3 * t3 - t1 - 2 * a) / a) / 4, -(((2 * t3 + 2 * t1 - 4 * a) * t4) / ab) / 3),
               (-(t4 - b) / b, ((t3 - t1) / a) / 2, -(((t3 + t1 - 2 * a) * t4) / ab) / 3),
               (-(t4 - b) / b, ((t3 - 3 * t1 + 2 * a) / a) / 4, -(((2 * t3 + 2 * t1 - 4 * a) * t4) / ab) / 3)]
        return np.array([(x, *p) for x in (-s3, s3) for p in pts])
    raise DiscretizationError(f"no integration scheme for the CalculiX section {ccx_section!r}")


SECTION_FORCES = ("N", "Vy", "Vz", "T", "My", "Mz")


def element_forces(X20: np.ndarray, S: np.ndarray, scheme: np.ndarray, R: np.ndarray, body: np.ndarray | None = None) -> np.ndarray:
    """Internal nodal forces (e, 20, 3) of expanded elements: X20 (e, 20, 3) node coordinates in the CalculiX order, S (e, k, 6)
    the printed stresses (xx yy zz xy xz yz in the member axes R (3, 3), rows x y z), `scheme` (k, 4) their points and
    weights; `body` (3,) = a body force per volume (rho a): its consistent nodal forces are subtracted."""
    N, dN = c3d20_shape(scheme[:, :3])
    J = np.einsum("kai,eaj->ekij", dN, X20)                          # (e, k, 3, 3): d X_j / d xi_i
    Ji, det = inv3(J)
    dX = np.einsum("kai,ekij->ekaj", dN, Ji.transpose(0, 1, 3, 2))   # d N_a / d X_j
    T = S[..., [0, 3, 4, 3, 1, 5, 4, 5, 2]].reshape(*S.shape[:2], 3, 3)
    Tg = np.einsum("ai,ekab,bj->ekij", R, T, R)                       # global stress tensor
    wd = scheme[:, 3][None, :] * det                                  # (e, k)
    f = np.einsum("ekaj,ekij,ek->eai", dX, Tg, wd)
    if body is not None and np.any(body):
        f -= np.einsum("ka,ek->ea", N, wd)[:, :, None] * np.asarray(body, float)[None, None, :]
    return f


def _end_axes(R: np.ndarray, P: np.ndarray, side: int) -> np.ndarray:
    """(e, 3, 3) member axes at the start (side 0) or end (1) of quadratic elements P (e, 3, 3): x = the tangent of the
    element there (on a straight element its axis), y = the y of the element axes R made normal to it, z = x x y."""
    t = (-1.5 * P[:, 0] + 2 * P[:, 1] - 0.5 * P[:, 2]) if side == 0 else (0.5 * P[:, 0] - 2 * P[:, 1] + 1.5 * P[:, 2])
    x = t / np.linalg.norm(t, axis=1, keepdims=True)
    y = R[:, 1] - np.einsum("ei,ei->e", R[:, 1], x)[:, None] * x
    y /= np.linalg.norm(y, axis=1, keepdims=True)
    return np.stack([x, y, np.cross(x, y)], axis=1)


def section_forces(dm, X20: np.ndarray, stresses: list, U: np.ndarray | None = None) -> dict:
    """{case: {member: {'s': [2 m], 'N' ... 'Mz': [2 m]}}}: the section forces at the start and the end of each of the m
    elements of every beam member (s = distance from the start node of the member, along its arc), from the expanded
    elements X20 (e, 20, 3) and per case the stresses {element id: (k, 6)} of the *EL PRINT of the beam elements; a truss
    member: N = k (u_end - u_start) . e of the displacements U (n, 3, cases) at its two ends."""
    from feab.backends.calculix.shell import beam_ids
    els, own = dm.arrays["beam_elements"], dm.arrays["beam_member"]
    axes = dm.arrays["beam_axes"]
    members = dm.info["beams"]["members"]
    ids = beam_ids(dm)
    acc = dm.arrays.get("beam_accel")
    out = {}
    for k, case in enumerate(dm.case_names):
        per = {}
        for mi, m in enumerate(members):
            if m["kind"] == "truss":
                a, b = m["nodes"]
                N = 0.0 if U is None else float(m["k"] * (U[b, :, k] - U[a, :, k]) @ np.asarray(m["axis"]))
                per[m["name"]] = {"s": [0.0, m["length"]], **{c: [N, N] if c == "N" else [0.0, 0.0] for c in SECTION_FORCES}}
                continue
            e_idx = np.nonzero(own == mi)[0]
            scheme = integration_points(m["ccx_section"], m["dims"])
            try:
                S = np.stack([stresses[k][int(ids[e])] for e in e_idx])
            except KeyError:
                raise DiscretizationError(f"member {m['name']!r}: the .dat has no stresses of its elements") from None
            if S.shape[1] != len(scheme):
                raise DiscretizationError(f"member {m['name']!r}: {S.shape[1]} printed integration points, expected "
                                          f"{len(scheme)} ({m['ccx_section']})")
            body = m["rho"] * np.asarray(acc[k], float) if acc is not None and k < len(acc) else None
            P = dm.nodes[els[e_idx]]                                     # beam nodes: start, middle, end
            f = np.concatenate([element_forces(X20[e:e + 1], S[j:j + 1], scheme, axes[e], body)
                                for j, e in enumerate(e_idx)])            # the stresses in the axes of each element
            ax = np.einsum("eai,ei->ea", X20[e_idx] - P[:, :1], axes[e_idx, 0])   # along the chord of the element
            L_e = np.einsum("ei,ei->e", P[:, 2] - P[:, 0], axes[e_idx, 0])
            res = np.zeros((len(e_idx), 2, 6))
            for side, (sel, node) in enumerate(((ax < 0.25 * L_e[:, None], 0), (ax > 0.75 * L_e[:, None], 2))):
                if not (sel.sum(axis=1) == 8).all():
                    raise DiscretizationError(f"member {m['name']!r}: an end face of an expanded element has not 8 nodes")
                Fs = np.einsum("ea,eai->ei", sel, f)
                Ms = np.einsum("ea,eai->ei", sel, np.cross(X20[e_idx] - P[:, node][:, None, :], f))
                Re = _end_axes(axes[e_idx], P, side)
                sign = -1.0 if side == 0 else 1.0                       # start: the force of the part before the cut
                res[:, side] = sign * np.concatenate([np.einsum("eij,ej->ei", Re, Fs), np.einsum("eij,ej->ei", Re, Ms)], axis=1)
            arc = _element_lengths(P, m)
            s0 = np.concatenate([[0.0], np.cumsum(arc)])[:-1]
            rec = {"s": np.column_stack([s0, s0 + arc]).ravel().tolist()}           # lists: the result keeps them as JSON
            for c, name in enumerate(SECTION_FORCES):
                rec[name] = res[:, :, c].ravel().tolist()
            per[m["name"]] = rec
        out[case] = per
    return out


def _element_lengths(P: np.ndarray, m: dict | None = None) -> np.ndarray:
    """Length of quadratic elements P (e, 3, 3) along their curve (3-point Gauss; exact on a straight element)."""
    out = np.zeros(len(P))
    for xi, w in zip((-math.sqrt(0.6), 0.0, math.sqrt(0.6)), (5 / 9, 8 / 9, 5 / 9)):
        d = (xi - 0.5) * P[:, 0] - 2 * xi * P[:, 1] + (xi + 0.5) * P[:, 2]
        out += w * np.linalg.norm(d, axis=1)
    return out


def force_summary(forces: dict) -> dict:
    """Per case and member the largest |value| of every section force and the end forces (start of the first element, end
    of the last one), for the result summary."""
    out = {}
    for case, per in forces.items():
        out[case] = {name: {"max_abs": {c: float(np.abs(r[c]).max()) for c in SECTION_FORCES},
                            "start": {c: float(r[c][0]) for c in SECTION_FORCES},
                            "end": {c: float(r[c][-1]) for c in SECTION_FORCES}} for name, r in per.items()}
    return out
