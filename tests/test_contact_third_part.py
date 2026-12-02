"""Contact by parts on a conforming mesh with a third part on the edge of the interface (`feab_plugins/contact.py`,
`feab/mesh/split.py`): the side of B gets the copies, a part bonded to B by a face uses them too, a part bonded to A
(or that touches B only along a line) keeps the original nodes; a part bonded by faces to both A and B is refused.

Independent references: uniaxial compression p = F / A (frictionless rollers), the static equilibrium of the whole model
(reactions = load) and the node sharing of the split mesh checked element by element."""
import dataclasses as dc

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.analyses import nonlinear_static as nls
from feab.backends import calculix
from feab.discrete import DiscretizationError, build
from feab.mesh.worker import orient
from feab.model import Analysis, LoadCase, Project, Selection, load_feature
from feab.model.schema import dump
from tests.helpers import box_mesh

E, NU = 210000.0, 0.3
CCX = calculix.find_ccx()
needs_ccx = pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not found: set FEAB_CCX")
PLANES = {"x0": (0, 0.0), "y0": (1, 0.0), "y1": (1, 10.0), "z0": (2, 0.0)}


def blocks(boxes: dict) -> tuple:
    """Conforming tet10 mesh of 10 mm blocks {part: (x0, z0[, height])} (y 0..10, 5 mm elements); outer faces get one
    face id per (part, plane): selection '<part>.<plane>' with plane x0, y0, y1, z0 or 'top' (the highest face of the part)."""
    m = box_mesh((30.0, 10.0, 30.0), (6, 2, 6))
    c = m.nodes[m.tets[:, :4]].mean(axis=1)
    names = list(boxes)
    tp = np.full(len(m.tets), -1)
    for i, (x0, z0, *h) in enumerate(boxes.values()):
        tp[(c[:, 0] > x0) & (c[:, 0] < x0 + 10) & (c[:, 2] > z0) & (c[:, 2] < z0 + (h or [10])[0])] = i
    keep = tp >= 0
    used = np.unique(m.tets[keep])
    new = np.full(len(m.nodes), -1)
    new[used] = np.arange(len(used))
    X, tets, tp = m.nodes[used], new[m.tets[keep]], tp[keep].astype(np.int32)
    f6 = np.array([[0, 1, 2, 4, 5, 6], [0, 1, 3, 4, 8, 7], [1, 2, 3, 5, 9, 8], [0, 2, 3, 6, 9, 7]])
    tf = tets[:, f6].reshape(-1, 6)
    _, first, inv, cnt = np.unique(np.sort(tf[:, :3], axis=1), axis=0, return_index=True, return_inverse=True,
                                   return_counts=True)
    tris = tf[first[cnt == 1]]
    two = np.nonzero(cnt == 2)[0]
    owner = np.full(len(cnt), -1)
    for f in range(len(tf)):                                  # the parts on both sides of a shared face
        k = inv.ravel()[f]
        if cnt[k] == 2:
            owner[k] = tp[f // 4] if owner[k] < 0 else (owner[k] if owner[k] == tp[f // 4] else -2)
    tris = np.vstack([tris, tf[first[two[owner[two] == -2]]]])
    tris, tri_parts = orient(X, tets, tp, tris)
    cen = X[tris[:, :3]].mean(axis=1)
    face = np.zeros(len(tris), np.int32)
    sel = []
    for i, nm in enumerate(names):
        outer = (tri_parts[:, 0] == i) & (tri_parts[:, 1] < 0)
        top = boxes[nm][1] + (boxes[nm][2:] or (10,))[0]
        for j, (pl, (ax, v)) in enumerate([*PLANES.items(), ("top", (2, top))]):
            f = outer & np.isclose(cen[:, ax], v)
            if f.any():
                face[f] = 10 * (i + 1) + j
                sel.append(Selection(name=f"{nm}.{pl}", faces=[10 * (i + 1) + j]))
    out = dc.replace(m, nodes=X, tets=tets, tet_part=tp, part_names=names, tris=tris, tri_face=face, tri_parts=tri_parts,
                     key=f"blocks{boxes}", edges=None, edge_id=None, vertex_node=None, vertex_id=None)
    out.check()
    return out, sel


def model(boxes, loads, fixed_z=("A",), parts=("A", "B")):
    mesh, sel = blocks(boxes)
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r}]}' % (E, NU))
    p.selections = sel
    names = {s.name for s in sel}
    sup = [{"kind": "displacement", "selection": s, **c} for s, c in
           [*((f"{q}.x0", {"ux": 0.0}) for q in boxes), *((f"{q}.y0", {"uy": 0.0}) for q in boxes),
            *((f"{q}.z0", {"uz": 0.0}) for q in fixed_z)] if s in names]
    a = Analysis(name="A", type="nonlinear_static", supports=[load_feature(s) for s in sup],
                 cases=[LoadCase(name="Go", loads=[load_feature({"kind": "force", "selection": s, "F": [0, 0, -f]})
                                                   for s, f in loads.items()])])
    a.connections = [load_feature({"kind": "contact", "parts": list(parts)}, "A", "connection")]
    a.settings = {"initial_increment": 0.25, "max_increment": 0.5}
    p.analyses = [a]
    dm = build(p, mesh, a, "structural", None, {**nls.SETTINGS, **a.settings})
    dm.info["material_data"] = {m.name: dump(m) for m in p.materials}
    return mesh, dm


def line_nodes(mesh, dm, part, x, z):
    """Nodes that the elements of `part` use on the line x, z (any y) of the split mesh."""
    nodes = np.unique(dm.tets[mesh.tet_part == mesh.part_index(part)])
    return np.sort(nodes[np.isclose(dm.nodes[nodes, 0], x) & np.isclose(dm.nodes[nodes, 2], z)])


def test_a_part_bonded_to_B_uses_the_copies_and_a_part_bonded_to_A_keeps_the_originals():
    n0 = len(blocks({"A": (0, 0), "B": (0, 10), "C": (10, 10)})[0].nodes)
    # C beside B (bonded to B by the face x = 10, touches A only along the line x = 10, z = 10)
    mesh, dm = model({"A": (0, 0), "B": (0, 10), "C": (10, 10)}, {"B.top": 1000.0})
    b, c, a = (line_nodes(mesh, dm, q, 10.0, 10.0) for q in "BCA")
    assert len(b) == 5 and np.array_equal(b, c) and (b >= n0).all()             # C follows B: one copy, shared
    assert (a < n0).all() and not np.intersect1d(a, b).size                      # A keeps the original nodes
    rec = dm.info["open_root"]["pairs"][0]
    assert rec["copied_side"] == "B" and rec["copy_shared_with"] == ["C"]
    assert len(dm.nodes) == n0 + 5 * 5                                          # 5 x 5 nodes of the interface (tet10)
    # T-junction: C beside A (bonded to A by the face x = 10, touches B only along the line x = 10, z = 10)
    mesh, dm = model({"A": (0, 0), "B": (0, 10), "C": (10, 0)}, {"B.top": 1000.0}, fixed_z=("A", "C"))
    b, c, a = (line_nodes(mesh, dm, q, 10.0, 10.0) for q in "BCA")
    assert np.array_equal(a, c) and (a < n0).all() and (b >= n0).all()          # C stays on A, B has the copies
    assert "copy_shared_with" not in dm.info["open_root"]["pairs"][0]
    # every element of B uses only copies on the interface, every element of A and C only the original nodes
    alias = dm.arrays["split_alias"]
    assert np.array_equal(np.concatenate([np.arange(len(mesh.nodes)), alias])[dm.tets], mesh.tets)


def test_a_part_bonded_to_both_A_and_B_is_refused_with_its_name():
    with pytest.raises(DiscretizationError, match=r"'A' - 'B': at 5 interface node\(s\) the two parts stay joined through 'C'"):
        model({"A": (0, 0), "B": (0, 10), "C": (10, 0, 20)}, {"B.top": 1.0}, fixed_z=("A", "C"))
    # C bonded to A and D, D bonded to B: A and B stay joined through C and D
    with pytest.raises(DiscretizationError, match="'C', 'D'"):
        model({"A": (0, 0), "B": (0, 10), "C": (10, 0), "D": (10, 10)}, {"B.top": 1.0})


def test_a_contact_on_each_bond_opens_the_corner():
    """Contacts A-B and C-D on the 2 x 2 block: at the corner line the sides of B and of D get one copy each."""
    mesh, sel = blocks({"A": (0, 0), "B": (0, 10), "C": (10, 0), "D": (10, 10)})
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r}]}' % (E, NU))
    p.selections = sel
    a = Analysis(name="A", type="nonlinear_static", supports=[load_feature({"kind": "fixed", "selection": "A.z0"})],
                 cases=[LoadCase(name="Go", loads=[])])
    a.connections = [load_feature({"kind": "contact", "parts": pp}, "A", "connection") for pp in (["A", "B"], ["C", "D"])]
    p.analyses = [a]
    dm = build(p, mesh, a, "structural", None, dict(nls.SETTINGS))
    a_, b, c, d = (line_nodes(mesh, dm, q, 10.0, 10.0) for q in "ABCD")
    assert np.array_equal(a_, c) and np.array_equal(b, d) and not np.intersect1d(a_, b).size   # B and D still bonded
    assert [x["copied_side"] for x in dm.info["open_root"]["pairs"]] == ["B", "D"]


@needs_ccx
def test_stacked_blocks_contact_A_B_with_C_bonded_to_B_carry_p_equal_F_over_A():
    F = 5000.0
    mesh, dm = model({"A": (0, 0), "B": (0, 10), "C": (0, 20)}, {"C.top": F})
    r = nls.solve(dm)
    name = r.case_names[0]
    pair = r.info["contacts"][0]["forces"][name]
    assert pair["normal_N"] / 100.0 == pytest.approx(F / 100.0, rel=1e-6) and pair["tangential_N"] < 1e-6 * F
    assert r.reactions[name]["A.z0"][2] == pytest.approx(F, rel=1e-6)
    closed = r.contact["contact_pressure"][:, 0] > 0
    assert closed.sum() == 25 and r.contact["contact_pressure"][closed, 0] == pytest.approx(np.full(25, F / 100.0), rel=1e-3)   # nodal CPRESS: 1.2e-4
    assert max(r.equilibrium.values()) < 1e-6


@needs_ccx
@pytest.mark.parametrize("third", ["beside B", "beside A"])
def test_a_third_part_on_the_interface_edge_solves_in_equilibrium(third):
    F = 4000.0
    if third == "beside B":                                   # C hangs on B: the contact carries F + F / 4
        boxes, loads, fz = {"A": (0, 0), "B": (0, 10), "C": (10, 10)}, {"B.top": F, "C.top": F / 4}, ("A",)
    else:                                                     # C stands beside A and is bonded to it
        boxes, loads, fz = {"A": (0, 0), "B": (0, 10), "C": (10, 0)}, {"B.top": F}, ("A", "C")
    mesh, dm = model(boxes, loads, fixed_z=fz)
    r = nls.solve(dm)
    name = r.case_names[0]
    total = sum(loads.values())
    assert sum(r.reactions[name][f"{q}.z0"][2] for q in fz) == pytest.approx(total, rel=1e-5)
    assert r.info["contacts"][0]["forces"][name]["normal_N"] == pytest.approx(total, rel=1e-4)
    assert max(r.equilibrium.values()) < 1e-6
    # the displacement of C on the shared line is the displacement of the part it follows (the same nodes)
    follow = "B" if third == "beside B" else "A"
    c, f = line_nodes(mesh, dm, "C", 10.0, 10.0), line_nodes(mesh, dm, follow, 10.0, 10.0)
    assert np.array_equal(c, f) and np.abs(r.U[c, :, 0]).max() > 0
