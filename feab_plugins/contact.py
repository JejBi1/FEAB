"""Contact pair (connection): surface-to-surface penalty contact, solved by CalculiX in the analysis types
`nonlinear_static` and `nonlinear_dynamic` (`feab/backends/calculix/nonlinear.py`). Other analysis types refuse it.

Two ways to give the pair:

- `slave` + `master` = two face selections that share no mesh node (the parts are meshed apart, or a hand-merged mesh);
- `parts` = (A, B) of a conforming mesh (the parts touch and Gmsh meshes them together, so they share the interface
  nodes): `feab.discrete.build` opens the interface before the other features (`split_pieces`, `feab.mesh.split`): the
  elements of part B get copies of all the interface nodes (third parts: below). Slave = the faces of part B (the copies), master = the faces
  of part A (the original nodes). Both sides have the same mesh on the interface, so the choice of the slave does not
  change the mesh density; put the softer or the curved part as B when it matters. The results are on the split mesh:
  an original interface node shows side A, its copy (node `mesh nodes + i`) shows side B.

A third part C on the edge of the interface (a node of the interface is also a node of C): the elements around an
interface node form sides (elements that share a face through the node, the A-B faces cut). The side of B gets the
copy; a part bonded to B by a face is on that side and uses the copy too, a part bonded to A (or that touches only
along a line) keeps the original node. Refused: a third part bonded by faces to both A and B along the edge of the
interface (then A and B are one side at that node: no consistent split), and a weld on the same part pair (the weld
root and the contact would open the same interface). Several contacts are opened together. Welds and contacts of other
part pairs compose: their copied nodes are disjoint (the open weld root never copies a node of a third part).

Normal behaviour: linear penalty pressure p = K x overclosure, K = `stiffness` (0 = 10 x the smallest E of the model per
mm, the FEA Studio default); friction: Coulomb with the coefficient `mu` (0 = frictionless) and the stick slope
lambda = K / 100 (CalculiX *FRICTION).

Interference fit (`interference` > 0, a press or shrink fit; < 0 = a clearance): CalculiX *CLEARANCE replaces the
geometric gap of the pair by - interference, so the faces may coincide in the mesh (nominal diameters) and the
overlap is resolved in the first step (ramped with the step time).
"""
from __future__ import annotations

import numpy as np

from feab.discrete import Context, DiscretizationError
from feab.mesh.transfer import FACES6
from feab.model.schema import Feature, SchemaError, feature, field


@feature("contact", "connection", "Contact pair (nonlinear analyses)")
class Contact(Feature):
    """Surface-to-surface penalty contact: two face selections, or the interface of two parts meshed together."""

    SPLITS_MESH = True                    # `feab.discrete.build` calls split_pieces before the other features

    slave: str = field("", help="Selection of the slave faces (the finer mesh); empty with parts")
    master: str = field("", help="Selection of the master faces; empty with parts")
    parts: list[str] = field(default_factory=list,
                             help="(A, B) of a conforming mesh: the interface is opened, slave = B side, master = A side")
    mu: float = field(0.0, min=0.0, help="Coulomb friction coefficient (0 = frictionless)")
    stiffness: float = field(0.0, unit="MPa/mm", min=0.0, help="Penalty stiffness K (0 = 10 x the smallest E per mm)")
    interference: float = field(0.0, unit="mm", help="Interference (press fit) > 0 or clearance < 0 of the faces as they "
                                                      "are in the mesh (0 = the mesh gap)")
    name: str = field("", help="Name of the pair (empty = 'Contact i')")

    def validate(self) -> None:
        if self.parts:
            if len(self.parts) != 2 or self.parts[0] == self.parts[1]:
                raise SchemaError("contact: parts must be two different parts (A, B)")
            if self.slave or self.master:
                raise SchemaError("contact: give either parts or the slave and master selections, not both")
            return
        if not self.slave or not self.master:
            raise SchemaError("contact: give the slave and master selections (or parts)")
        if self.slave == self.master:
            raise SchemaError("contact: the slave and the master selections must differ")

    @classmethod
    def split_pieces(cls, ctx: Context, feats: list) -> tuple[list, list[dict]]:
        """Nodes to copy for the contacts given by parts (unsplit mesh in ctx), all the contacts together: around every
        interface node the elements form sides (`node_sides`); every side that holds part B of a contact gets one copy,
        shared by all the parts of that side."""
        mesh = ctx.mesh
        pairs, info, done = [], [], set()
        for f in feats:
            if not f.parts:
                continue
            try:
                ia, ib = (mesh.part_index(p) for p in f.parts)
            except Exception as e:
                raise DiscretizationError(f"contact: {e}") from None
            if frozenset((ia, ib)) in done:
                raise DiscretizationError(f"contact {f.parts[0]!r} - {f.parts[1]!r}: two contacts on the same part pair")
            done.add(frozenset((ia, ib)))
            tris = mesh.interface_tri_ids(ia, ib)
            if not len(tris):
                raise DiscretizationError(f"contact {f.parts[0]!r} - {f.parts[1]!r}: the parts share no mesh face (mesh them "
                                          "together, or give the slave and master selections)")
            nodes = np.unique(mesh.tris[tris])
            pairs.append((ia, ib, tris, nodes))
            x = mesh.nodes[mesh.tris[tris, :3]]
            area = float(np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1).sum() / 2)
            info.append({"parts": [mesh.part_names[ia], mesh.part_names[ib]], "contact": f.name or "",
                         "contact_faces": int(len(tris)), "contact_area_mm2": area, "duplicated_nodes": int(len(nodes)),
                         "copied_side": mesh.part_names[ib]})
        if not pairs:
            return [], []
        side = node_sides(mesh, np.concatenate([p[2] for p in pairs]))
        copied: dict[int, set[int]] = {}                        # node: its sides that get a copy
        for ia, ib, _, nodes in pairs:
            same = np.array([side[v][ia] == side[v][ib] for v in nodes.tolist()])
            if same.any():                                      # A and B on one side: joined through a bonded third part
                bad = nodes[same]
                via = sorted({mesh.part_names[q] for v in bad for q, s in side[v].items() if s == side[v][ia]} -
                             {mesh.part_names[ia], mesh.part_names[ib]})
                raise DiscretizationError(
                    f"contact {mesh.part_names[ia]!r} - {mesh.part_names[ib]!r}: at {len(bad)} interface node(s) the two parts "
                    f"stay joined through {', '.join(map(repr, via))}, which is bonded by faces to both of them along the edge "
                    "of the interface; give one of these bonds a contact too, or mesh that part apart")
            for v in nodes.tolist():
                copied.setdefault(v, set()).add(side[v][ib])
        groups: dict[tuple, list[int]] = {}
        for v in sorted(copied):
            if set(side[v].values()) <= copied[v]:              # every side copied: the first side keeps the original node
                copied[v].discard(min(side[v].values()))
            for s in sorted(copied[v]):
                groups.setdefault(tuple(sorted(q for q, x in side[v].items() if x == s)), []).append(v)
        for rec, (_, ib, _, nodes) in zip(info, pairs):
            follow = {q for v in nodes.tolist() for q, s in side[v].items() if q != ib and s == side[v][ib] in copied[v]}
            if follow:
                rec["copy_shared_with"] = sorted(mesh.part_names[q] for q in follow)
        return [(g, np.array(v, np.int64)) for g, v in groups.items()], info

    def discretize(self, ctx: Context) -> None:
        name = self.name or f"Contact {len(ctx.contacts) + 1}"
        if self.parts:
            s, m = self._interface(ctx)
            slave, master = self.parts[1], self.parts[0]
        else:
            s, m = ctx.faces(self.slave), ctx.faces(self.master)
            slave, master = self.slave, self.master
            if not len(s) or not len(m):
                raise DiscretizationError(f"contact {self.slave!r} - {self.master!r}: a selection has no mesh faces")
            if np.intersect1d(s, m).size:
                raise DiscretizationError(f"contact {self.slave!r} - {self.master!r}: the faces share mesh nodes (a bonded "
                                          "joint); mesh the two parts apart, or give the contact by parts")
        ctx.contacts.append({"name": name, "slave": slave, "master": master, "mu": float(self.mu),
                             "stiffness": float(self.stiffness), "interference": float(self.interference),
                             "slave_tris": s, "master_tris": m,
                             **({"parts": list(self.parts)} if self.parts else {})})

    def _interface(self, ctx: Context) -> tuple[np.ndarray, np.ndarray]:
        """(slave tris = the nodes of the B side, master tris = the nodes of the A side) on the split mesh."""
        from feab.mesh.split import part_map
        mesh = ctx.mesh
        ia, ib = (mesh.part_index(p) for p in self.parts)
        tris = mesh.tris[mesh.interface_tri_ids(ia, ib)]
        alias, part = ctx.split_alias, ctx.split_part
        if alias is None or part is None:
            raise DiscretizationError(f"contact {self.parts[0]!r} - {self.parts[1]!r}: the interface was not opened")
        n0 = len(mesh.nodes) - len(alias)
        master, slave = (part_map(n0, alias, part, ctx.split_share, ip)[tris] for ip in (ia, ib))
        if (slave == master).any():
            raise DiscretizationError(f"contact {self.parts[0]!r} - {self.parts[1]!r}: an interface node has no copy")
        return slave, master


@feature("compression_only_support", "support", "Compression-only support (nonlinear statics)")
class CompressionOnlySupport(Feature):
    """The faces may lift off but not move into the support: a contact pair with a rigid ground (CalculiX,
    nonlinear_static). The deck writer generates the ground: one fixed tet10 on every face (its base = a copy of the face,
    the apex outside the part), the master surface of the pair; the reaction = the force of the pair."""

    selection: str = field(help="Selection of the supported faces")
    stiffness: float = field(0.0, unit="MPa/mm", min=0.0, help="Foundation modulus = penalty stiffness K (0 = rigid: 10 x "
                                                                 "the smallest E per mm)")
    mu: float = field(0.0, min=0.0, help="Coulomb friction coefficient (0 = frictionless: the faces slide freely)")
    gap: float = field(0.0, unit="mm", min=0.0, help="Initial gap between the faces and the support")
    name: str = field("", help="Name (empty = the selection)")

    def discretize(self, ctx: Context) -> None:
        s = ctx.faces(self.selection)
        if not len(s):
            raise DiscretizationError(f"compression-only support {self.selection!r}: the selection has no mesh faces")
        ctx.contacts.append({"name": self.name or self.selection, "slave": self.selection, "master": "", "ground": True,
                             "mu": float(self.mu), "stiffness": float(self.stiffness), "interference": -float(self.gap),
                             "slave_tris": s, "master_tris": None})


def node_sides(mesh, cut: np.ndarray) -> dict[int, dict[int, int]]:
    """{node: {part: side}} for the nodes of the faces `cut` (indices into mesh.tris) when these faces are opened. Around
    a node two elements are on one side when they share a face through the node that is not cut (a face inside a part,
    or a bonded face of two parts); the side numbers are global. A part with two sides at one node is refused."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    n = len(mesh.nodes)
    on = np.zeros(n, bool)
    on[mesh.tris[cut]] = True
    at = on[mesh.tets].any(axis=1)
    tets, parts = mesh.tets[at], mesh.tet_part[at]                     # the elements at the nodes
    f6 = tets[:, FACES6].reshape(-1, 6)                                # face j of element e = row 4 e + j
    _, inv = np.unique(np.vstack([np.sort(f6[:, :3], axis=1), np.sort(mesh.tris[cut, :3], axis=1)]), axis=0,
                       return_inverse=True)
    fk, ck = inv.ravel()[:len(f6)], inv.ravel()[len(f6):]
    o = np.argsort(fk, kind="stable")
    k = np.nonzero(fk[o][1:] == fk[o][:-1])[0]
    keep = ~np.isin(fk[o[k]], ck)
    f1, f2 = o[k][keep], o[k + 1][keep]                                # faces shared by two elements, not cut
    e, j = np.nonzero(on[tets])
    inc = e * n + tets[e, j]                                           # incidences (element, node) at the nodes
    srt = np.argsort(inc)

    def ids(f, v):
        return srt[np.searchsorted(inc[srt], (f // 4) * n + v)]
    a, b = [], []
    for c in range(6):                                                 # the two elements of a face are joined at its nodes
        v = f6[f1, c]
        s = on[v]
        a.append(ids(f1[s], v[s]))
        b.append(ids(f2[s], v[s]))
    a, b = np.concatenate(a), np.concatenate(b)
    _, lab = connected_components(coo_matrix((np.ones(len(a)), (a, b)), shape=(len(inc),) * 2), directed=False)
    out: dict[int, dict[int, int]] = {}
    for v, p, s in set(zip(tets[e, j].tolist(), parts[e].tolist(), lab.tolist())):
        if out.setdefault(v, {}).setdefault(p, s) != s:
            raise DiscretizationError(f"contact: part {mesh.part_names[p]!r} has two separate sides at the interface node {v} "
                                      "(the part touches itself there); this is not supported")
    return out
