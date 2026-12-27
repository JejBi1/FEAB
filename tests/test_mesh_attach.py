"""Origin and axes of a coordinate system from the picked faces, edges and points (`feab.mesh.attach`): a turned part with a hole,
a countersink, a shaft with a fillet and a ball, on the preview and on a coarse mesh with straightened edges."""
import ast
import inspect
import math

import numpy as np
import pytest

from feab.mesh import GMSH_ARGV, attach, generate
from feab.mesh.attach import AttachError, attached_axes, edge_shape, face_shape, on_chords
from feab.mesh.preview import make_preview
from feab.ui.scene import axes_arrows, surface_triangles

K = np.array([1.0, 2.0, 3.0]) / math.sqrt(14)
W = np.array([[0, -K[2], K[1]], [K[2], 0, -K[0]], [-K[1], K[0], 0]])
R = np.eye(3) + math.sin(0.7) * W + (1 - math.cos(0.7)) * W @ W           # the turn of the part ...
T = np.array([200.0, -50.0, 33.0])                                        # ... and its move
X, Y, Z = np.eye(3)


def _part(path):
    """120 x 60 x 20, a hole R 10 with a countersink at (30, 30), a shaft R 12 with a fillet R 4 at (85, 30), a ball at (120, 30, 10)."""
    import gmsh
    gmsh.initialize(GMSH_ARGV, readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        occ = gmsh.model.occ
        plate = occ.addBox(0, 0, 0, 120, 60, 20)
        tools = [occ.addCylinder(30, 30, -5, 0, 0, 30, 10), occ.addCone(30, 30, 14, 0, 0, 6, 10, 16)]
        added = [occ.addCylinder(85, 30, 10, 0, 0, 50, 12), occ.addSphere(120, 30, 10, 8)]
        body, _ = occ.fuse([(3, plate)], [(3, t) for t in added])
        body, _ = occ.cut(body, [(3, t) for t in tools])
        occ.synchronize()
        foot = [t for _, t in gmsh.model.getEntities(1) if gmsh.model.getType(1, t) == "Circle"
                and np.allclose(gmsh.model.getBoundingBox(1, t), (73, 18, 20, 97, 42, 20), atol=1e-3)]
        occ.fillet([body[0][1]], foot, [4])
        occ.synchronize()
        occ.rotate(gmsh.model.getEntities(3), 0, 0, 0, *K, 0.7)
        occ.translate(gmsh.model.getEntities(3), *T)
        occ.synchronize()
        gmsh.write(str(path))
    finally:
        gmsh.finalize()
    return {"kind": "step", "path": path.name}


@pytest.fixture(scope="module")
def part(tmp_path_factory):
    """(preview, surface of the preview, surface of a coarse mesh)"""
    folder = tmp_path_factory.mktemp("attach")
    geometry = _part(folder / "part.step")
    mesh = generate(geometry, {"size": 25.0}, folder, folder / "work")
    assert mesh.info["straightened"] > 0                                  # nodes beside the round faces
    pv = make_preview(geometry, folder, folder / "work")
    return pv, pv.surface(), {**surface_triangles(mesh), "chords": on_chords(mesh)}


@pytest.fixture(params=["preview", "mesh"])
def surface(part, request):
    return part[1 if request.param == "preview" else 2]


def _local(p):
    return R.T @ (np.asarray(p) - T)


def _axes(surface, **picked):
    """The axes in the coordinates of the part before its turn."""
    out = attached_axes(surface, **picked)
    z, x = np.asarray(out["z"]), np.asarray(out["x"])
    assert abs(z @ x) < 1e-9 and np.allclose([z @ z, x @ x], 1)
    return _local(out["origin"]), R.T @ z, R.T @ x, out["from"]


def _is(axes, origin, z, x=None):
    assert np.allclose(axes[0], origin, atol=2e-5) and np.allclose(axes[1], z, atol=1e-6), axes
    assert x is None or np.allclose(axes[2], x, atol=1e-6), axes


@pytest.fixture
def find(part):
    """The numbers of the faces, edges and points of the part by their place (coordinates before the turn)."""
    pv = part[0]

    class Find:
        @staticmethod
        def face(kind, normal=None):
            return next(f["id"] for f in pv.faces if f["type"] == kind and (normal is None or R.T @ np.array(f["normal"]) @ normal > 0.999))

        @staticmethod
        def edge(kind, at):
            for c, t in pv.curve_types.items():
                if t == kind and (pv.edge_curve == c).any() and np.allclose(_local(edge_shape(pv.surface(), c).at), at, atol=1e-4):
                    return c
            raise LookupError(at)

        @staticmethod
        def point(at):
            d = np.linalg.norm(pv.nodes[pv.vertex_node] - (R @ np.asarray(at, float) + T), axis=1)
            assert d.min() < 1e-4
            return int(pv.vertex_id[d.argmin()])
    return Find


def test_every_face_of_the_part_is_recognized(surface, find, part):
    pv = part[0]
    axes = {"Cylinder": [((30, 30, 7), Z), ((85, 30, 42), Z)], "Cone": [((30, 30, 17), Z)], "Torus": [((85, 30, 22), Z)]}
    seen = 0
    for f in pv.faces:
        s = face_shape(surface, f["id"])
        at = _local(s.at)
        if f["type"] == "Plane":
            assert s.kind == "plane" and np.allclose(s.dir, f["normal"], atol=1e-7)                 # outwards
            assert np.allclose(face_shape(surface, f["id"], f).at, f["centroid"], atol=1e-12)        # exact with the face table
        elif f["type"] == "Sphere":
            assert s.kind == "sphere" and np.allclose(at, (120, 30, 10), atol=1e-5)
        else:
            assert s.kind == "axis" and any(np.allclose(at, o, atol=1e-5) and np.allclose(R.T @ s.dir, d, atol=1e-7)
                                            for o, d in axes[f["type"]]), (f["type"], at)
        seen += 1
    assert seen == 12


def test_one_shape_gives_the_origin_and_z(surface, find):
    _is(_axes(surface, faces=[find.face("Plane", -X)]), (0, 30, 10), -X)
    _is(_axes(surface, faces=[find.face("Cone")]), (30, 30, 17), Z)
    _is(_axes(surface, edges=[find.edge("Circle", (85, 30, 60))]), (85, 30, 60), Z)
    _is(_axes(surface, edges=[find.edge("Line", (0, 30, 20))]), (0, 30, 20), Y)
    ball = attached_axes(surface, faces=[find.face("Sphere")], z=(0, 1, 0), x=(0, 0, 2))
    assert np.allclose(_local(ball["origin"]), (120, 30, 10), atol=1e-5)
    assert ball["z"] == [0, 1, 0] and ball["x"] == [0, 0, 1] and ball["from"]["z"] == ball["from"]["x"] == "unchanged"


def test_the_x_axis_of_a_flat_face_follows_its_long_edge(surface, find):
    _is(_axes(surface, faces=[find.face("Plane", -Y)]), (60, 0, 10), -Y, X)


def test_a_second_shape_gives_x_or_moves_the_origin(surface, find):
    top, side = find.face("Plane", Z), find.face("Plane", -X)
    hole, sink = find.edge("Circle", (30, 30, 0)), find.face("Cone")
    _is(_axes(surface, faces=[top, sink]), (30, 30, 20), Z)                       # the hole on the face
    _is(_axes(surface, faces=[sink, top]), (30, 30, 20), Z)
    _is(_axes(surface, faces=[top, side], edges=[hole]), (30, 30, 20), Z, -X)
    _is(_axes(surface, faces=[top], edges=[find.edge("Line", (0, 30, 20))])[:3], _axes(surface, faces=[top])[0], Z, Y)
    _is(_axes(surface, faces=[top, side, find.face("Plane", -Y)]), (0, 0, 20), Z, -X)      # a corner
    both = _axes(surface, edges=[hole, find.edge("Circle", (85, 30, 60))])       # from one centre towards the other
    _is(both, (30, 30, 0), Z, X)
    assert both[3]["x"] == "towards the other centre"


def test_a_circle_across_the_face_gives_x(surface, find, part):
    """The rim of a round shape on the side of the part: its axis lies in the top face."""
    pv = part[0]
    rim = next(c for c, t in pv.curve_types.items() if t == "Circle" and (pv.edge_curve == c).any()
               and abs((R.T @ edge_shape(pv.surface(), c).dir)[0]) > 0.999)
    _is(_axes(surface, faces=[find.face("Plane", -Y)], edges=[rim]), (120, 30, 10), -Y, X)


def test_points_give_the_origin_and_directions(surface, find):
    a, b, c = (find.point(p) for p in ((0, 0, 0), (120, 0, 0), (0, 60, 0)))
    one = attached_axes(surface, points=[a], z=(0, 0, 3), x=(0, 1, 0))
    assert np.allclose(_local(one["origin"]), 0, atol=1e-5) and (one["z"], one["x"]) == ([0, 0, 1], [0, 1, 0])
    _is(_axes(surface, points=[b, a, c]), (120, 0, 0), -Z, -X)                    # the right-hand rule of the order
    _is(_axes(surface, faces=[find.face("Plane", Z)], points=[a, c]), (0, 0, 0), Z, Y)


def test_two_halves_of_a_hole_are_one_axis(part, find):
    pv, surf, _ = part
    hole = next(f["id"] for f in pv.faces if f["type"] == "Cylinder" and np.allclose(_local(f["centroid"])[:2], 30, atol=1e-3))
    ids = surf["face_id"].copy()
    middle = (surf["nodes"][surf["triangles"]].mean(axis=1) - T) @ R
    ids[(ids == hole) & (middle[:, 0] > 30)] = 999
    halves = {**surf, "face_id": ids}
    _is(_axes(halves, faces=[hole, 999]), (30, 30, 7), Z)
    assert _axes(halves, faces=[hole, 999])[3]["x"].startswith("nearest to the global")


def _sheet(height):
    """A square of 21 x 21 nodes with the height z = height(x, y)."""
    g = np.linspace(-1, 1, 21)
    x, y = (a.ravel() for a in np.meshgrid(g, g, indexing="ij"))
    i = (np.arange(20)[:, None] * 21 + np.arange(20)).ravel()
    tris = np.concatenate([np.stack([i, i + 21, i + 22], 1), np.stack([i, i + 22, i + 1], 1)])
    none = np.zeros(0, np.int32)
    return {"nodes": np.stack([x, y, height(x, y)], 1), "triangles": tris, "face_id": np.ones(len(tris), np.int32),
            "curve_segments": np.stack([np.arange(20), np.arange(1, 21)], 1), "curve_id": np.ones(20, np.int32), "vertex_node": none,
            "vertex_id": none}


def _ring(r0, r1, h, n=24):
    """A cone (cylinder) of revolution about z with nodes only on its two circles, as the preview draws a low one."""
    a = 2 * np.pi * np.arange(n) / n
    nodes = np.concatenate([np.stack([r * np.cos(a), r * np.sin(a), 0 * a + z], 1) for r, z in ((r0, 0.0), (r1, h))])
    i, j = np.arange(n), (np.arange(n) + 1) % n
    tris = np.concatenate([np.stack([i, j, n + j], 1), np.stack([i, n + j, n + i], 1)])
    return {**_sheet(lambda x, y: x), "nodes": nodes, "triangles": tris, "face_id": np.ones(len(tris), np.int32)}


@pytest.mark.parametrize(("r0", "r1", "h"), [(8.0, 8.0, 0.15), (8.0, 9.0, 1.0), (26.0, 20.0, 0.5)])
def test_a_low_ring_is_not_a_sphere(r0, r1, h):
    """A sphere goes through any two circles of one axis: a hole in a thin sheet or a chamfer keeps its axis."""
    out = attached_axes(_ring(r0, r1, h), faces=[1])
    assert np.allclose(out["origin"], (0, 0, h / 2), atol=1e-6) and out["z"] == [0, 0, 1] and out["from"]["z"] == "axis of the round face"


@pytest.mark.parametrize("sector", [20.0, 60.0, 360.0])
def test_a_piece_of_a_torus_has_the_axis_of_the_whole(sector):
    s = _sheet(lambda x, y: x)
    u, v = (s["nodes"][:, 0] + 1) / 2 * math.radians(sector), (s["nodes"][:, 1] + 1) * math.pi / 4
    rho = 10 + 2 * np.cos(v)
    s["nodes"] = np.stack([rho * np.cos(u), rho * np.sin(u), 2 * np.sin(v)], 1) @ R.T
    out = attached_axes(s, faces=[1])
    assert np.allclose(np.cross(out["z"], R @ Z), 0, atol=1e-6) and np.allclose((R.T @ out["origin"])[:2], 0, atol=1e-5)


def test_a_shape_without_axes_says_what_to_pick():
    saddle = _sheet(lambda x, y: 0.3 * x * y + 0.2 * y ** 3)
    with pytest.raises(AttachError, match="face 1 is neither flat nor round"):
        attached_axes(saddle, faces=[1])
    with pytest.raises(AttachError, match="edge 1 is neither straight nor circular"):
        attached_axes(saddle, edges=[1])
    with pytest.raises(AttachError, match="face 7 is not in the picture"):
        attached_axes(saddle, faces=[7])
    with pytest.raises(AttachError, match="point 4 is not in the picture"):
        attached_axes(saddle, points=[4])
    with pytest.raises(AttachError, match="nothing is picked"):
        attached_axes(saddle)


def test_a_round_shape_drawn_flat_is_not_taken_as_flat():
    """A tiny fillet may be one row of triangles in the preview: its type in the CAD file tells it from a flat face."""
    flat = _sheet(lambda x, y: 0 * x)
    row = {"id": 1, "type": "Cylinder", "centroid": [0, 0, 0]}
    assert attached_axes(flat, faces=[1])["z"] == [0, 0, 1]
    with pytest.raises(AttachError, match="face 1 is round but too small"):
        attached_axes(flat, faces=[1], face_table=[row])
    with pytest.raises(AttachError, match="edge 1 is an arc but too small"):
        attached_axes(flat, edges=[1], edge_types={1: "Circle"})


def test_the_arrows_of_the_axes():
    tails, tips, names = axes_arrows({"kind": "rectangular", "origin": [1, 2, 3], "z": [0, 0, 5], "x": [1, 0, 1]}, 10.0)
    assert np.allclose(tails, [1, 2, 3]) and np.allclose(tips - tails, 10 * np.eye(3)) and names == ("x", "y", "z")
    assert axes_arrows({"kind": "cylindrical", "origin": [0, 0, 0], "z": [0, 0, 1], "x": [1, 0, 0]}, 1.0)[2] == ("r", "t", "z")
    assert axes_arrows({"origin": [0, 0, 0], "z": [0, 0, 1], "x": [0, 0, 2]}, 1.0) is None
    assert axes_arrows({"origin": [0, 0, 0], "z": [0, 0, 1]}, 1.0) is None and axes_arrows(None, 1.0) is None


def test_the_words_of_the_axes_are_czech_in_the_window(monkeypatch):
    """The line under the form and the refusals: every text of `attached_axes` is in the catalog."""
    from feab.ui import i18n
    monkeypatch.setattr(i18n, "_lang", "cs")
    tree = ast.parse(inspect.getsource(attach))
    docs = {ast.get_docstring(n, clean=False) for n in ast.walk(tree) if isinstance(n, (ast.Module, ast.FunctionDef, ast.ClassDef))}
    parts = {id(v) for n in ast.walk(tree) if isinstance(n, ast.JoinedStr) for v in n.values}
    words = {n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str) and " " in n.value
             and n.value not in docs and id(n) not in parts} | {f"nearest to the global {a} axis" for a in "xyz"} | {"unchanged"}
    assert len(words) > 20 and [w for w in words if i18n.tr(w) == w] == []
    said = ["".join(str(v.value) if isinstance(v, ast.Constant) else "5" for v in n.values)
            for n in ast.walk(tree) if isinstance(n, ast.JoinedStr)]
    refusals = [t for t in said if t.startswith(("face", "edge", "point"))]
    assert len(refusals) == 7 and [t for t in refusals if i18n.sentence(t) == t] == []
