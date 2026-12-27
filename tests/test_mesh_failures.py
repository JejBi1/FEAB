"""A mesh that Gmsh does not make at the first attempt: the mesher tries again by itself, and when no setting helps the error
says which part and face of the geometry is to blame (never a Python traceback)."""
import json

import numpy as np
import pytest

from feab.mesh import GMSH_ARGV, MeshError, child_failed, generate
from feab.mesh.worker import false_solids


def _shape(path, build):
    """A BREP file of the solid that `build(gmsh)` makes."""
    import gmsh
    gmsh.initialize(GMSH_ARGV, readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        build(gmsh)
        gmsh.model.occ.synchronize()
        gmsh.write(str(path))
    finally:
        gmsh.finalize()
    return {"kind": "step", "path": path.name}


def _thin_tube(gmsh):
    """R 50, wall 0.1 mm: with elements of 14 mm the polygons of the two walls cross each other."""
    occ = gmsh.model.occ
    outer, inner = occ.addCylinder(0, 0, 0, 0, 0, 30, 50), occ.addCylinder(0, 0, -1, 0, 0, 32, 49.9)
    occ.rotate([(3, inner)], 0, 0, 0, 0, 0, 1, 0.1)
    occ.cut([(3, outer)], [(3, inner)])


def _open_box(gmsh):
    """A box of 20 mm without one of its faces, written as a solid."""
    occ = gmsh.model.occ
    box = occ.addBox(0, 0, 0, 20, 20, 20)
    occ.synchronize()
    faces = [t for _, t in gmsh.model.getBoundary([(3, box)], oriented=False)]
    occ.remove([(3, box)])
    occ.addVolume([occ.addSurfaceLoop(faces[:-1], sewing=False)])
    occ.remove([(2, faces[-1])])


def _log(work):
    return (work / "mesh.log").read_text(encoding="utf-8", errors="replace")


@pytest.mark.parametrize("min_size", [0.0, 12.0])
def test_walls_that_cross_get_smaller_elements_and_the_mesh_says_where(tmp_path, min_size):
    """HXT fails, Delaunay names a face, the face gets smaller elements (below the smallest size of the settings too: without
    them there is no mesh). Every attempt needs a new Gmsh: after an error Gmsh answers generate() with "I'm busy" and makes
    nothing, without an error."""
    m = generate(_shape(tmp_path / "tube.brep", _thin_tube), {"size": 14.0, "min_size": min_size}, tmp_path, tmp_path / "work")
    log = _log(tmp_path / "work")
    assert "meshing again with the Delaunay algorithm" in log and "meshing again with smaller elements on face" in log
    assert "busy" not in log
    finer = m.info["refinement"]["finer_faces"]
    assert finer and set(finer) <= {"1", "2", "3", "4"} and all(0 < h < (min_size or 14.0) for h in finer.values())
    assert m.summary()["warnings"] == m.notes
    assert all(f"{f} ({h:g} mm)" in m.notes[0] for f, h in finer.items())
    x = m.nodes[m.tets[:, :4]]
    volume = np.einsum("ij,ij->i", np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), x[:, 3] - x[:, 0]) / 6.0
    assert (volume > 0).all() and volume.sum() > 0


def test_an_easy_part_is_meshed_once_as_asked(tmp_path):
    m = generate({"kind": "boxes", "boxes": [[0, 0, 0, 20, 20, 5]]}, {"size": 5.0}, tmp_path, tmp_path / "work")
    assert "again" not in _log(tmp_path / "work")
    assert m.notes == [] and "warnings" not in m.summary() and "refinement" not in m.summary()


@pytest.mark.parametrize("algorithm", [1, 4, 10])
def test_a_solid_with_a_missing_face_is_named(tmp_path, algorithm):
    """Delaunay and Frontal make no element of it and report no error."""
    with pytest.raises(MeshError) as e:
        generate(_shape(tmp_path / "open.brep", _open_box), {"size": 5.0, "algorithm": algorithm}, tmp_path, tmp_path / "work")
    text = str(e.value)
    assert text.startswith("meshing failed: part Part1 is not a closed solid: its surface has a gap at face ")
    assert "Traceback" not in text and "|" not in text and "^" not in text


def test_the_error_of_a_child_is_one_sentence(tmp_path):
    log = tmp_path / "mesh.log"
    log.write_text("\n".join(["Info    : Meshing", "reason: part P is not closed", " el1 = 3"]))
    assert str(child_failed(log, 2, "meshing")) == "meshing failed: part P is not closed"
    log.write_text("\n".join(["Info    : Meshing", "Traceback (most recent call last):", "  File worker.py, line 574, in main",
                              "    tets = f(x)", "           ^^^^", "ValueError: need at least one array", "el1 = 3"]))
    assert str(child_failed(log, 1, "meshing")) == "meshing failed: ValueError: need at least one array"
    log.write_text("Info    : Meshing")
    for rc in (0xC0000005, -11, 70):
        assert str(child_failed(log, rc, "meshing")).startswith("meshing failed: Gmsh crashed (exit code ")


def test_a_crash_of_the_mesher_is_followed_by_delaunay_in_a_new_process(tmp_path, monkeypatch):
    import feab.mesh as mesh
    used, run = [], mesh.run_child

    def child(module, job, workdir, log, **kw):
        used.append(json.loads(job.read_text(encoding="utf-8"))["settings"].get("algorithm", 10))
        return 0xC0000005 if used[-1] == 10 else run(module, job, workdir, log, **kw)
    monkeypatch.setattr(mesh, "run_child", child)
    geometry = {"kind": "boxes", "boxes": [[0, 0, 0, 10, 10, 10]]}
    m = generate(geometry, {"size": 5.0}, tmp_path, tmp_path / "work")
    assert used == [10, 1] and len(m.tets) and m.key == mesh.mesh_key(geometry, {"size": 5.0}, tmp_path)
    used.clear()
    monkeypatch.setattr(mesh, "run_child", lambda *a, **k: used.append(1) or 0xC0000005)
    with pytest.raises(MeshError, match="Gmsh crashed"):
        generate(geometry, {"size": 5.0, "algorithm": 1}, tmp_path, tmp_path / "work")
    assert len(used) == 1                                    # Delaunay itself crashed: nothing else to try


def _rounded_block(gmsh):
    """A block of 40 mm with roundings of 1 mm on its upper edges, and a hole of 3 mm."""
    occ = gmsh.model.occ
    box = occ.addBox(0, 0, 0, 40, 40, 10)
    occ.synchronize()
    top = [t for _, t in gmsh.model.getEntities(1) if min(gmsh.model.getBoundingBox(1, t)[2::3]) > 9.0]
    occ.fillet([box], top, [1.0])
    occ.cut([(3, box)], [(3, occ.addCylinder(20, 20, -1, 0, 0, 12, 1.5))])


def test_elements_folded_by_a_small_rounding_get_straight_edges(tmp_path):
    """The mesher leaves no inverted or badly distorted element; the corners and the other elements stay as Gmsh made them."""
    from feab.mesh.quality import tet10_quality
    geometry, settings = _shape(tmp_path / "block.brep", _rounded_block), {"size": 12.0}
    m = generate(geometry, settings, tmp_path, tmp_path / "work")
    q = tet10_quality(m.nodes, m.tets)
    n = m.info["straightened"]
    assert n > 0 and not q.invalid.any() and not q.jacobian_poor.any()
    assert m.notes[-1] == f"the edges of {n} elements on small roundings were made straight, curved they would fold"
    assert f"straight edges for {n} elements" in _log(tmp_path / "work")


def test_straighten_moves_only_the_nodes_of_the_folded_element():
    from feab.mesh.quality import MID_SIDE, straighten, tet10_quality
    corners = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]], float)
    tets4 = np.array([[0, 1, 2, 3], [1, 2, 3, 4]])
    number, nodes, tets = {}, list(corners), []
    for t in tets4:
        mids = []
        for i, j in MID_SIDE:
            key = tuple(sorted((t[i], t[j])))
            if key not in number:
                number[key] = len(nodes)
                nodes.append((corners[t[i]] + corners[t[j]]) / 2)
            mids.append(number[key])
        tets.append([*t, *mids])
    x, tets = np.array(nodes), np.array(tets)
    if tet10_quality(x, tets).jacobian_ratio[1] < 0:                       # the second one is a left-handed tetrahedron
        tets[1] = tets[1][[0, 2, 1, 3, 6, 5, 4, 7, 9, 8]]
    assert (tet10_quality(x, tets).jacobian_ratio > 0.99).all() and straighten(x, tets)[1] == 0
    bent = x.copy()
    bent[number[(0, 1)]] += [0.0, 0.45, 0.45]                              # an edge of the first element only, through it
    slight = bent.copy()
    slight[number[(2, 4)]] += [0.02, 0.0, 0.0]                             # a harmless curve of the second one
    assert tet10_quality(slight, tets).jacobian_ratio[0] < 0.1
    y, n = straighten(slight, tets)
    assert n == 1 and np.allclose(y[number[(0, 1)]], x[number[(0, 1)]]) and np.allclose(y[number[(2, 4)]], slight[number[(2, 4)]])
    assert (tet10_quality(y, tets).jacobian_ratio > 0.1).all() and np.array_equal(y[:5], corners)


class _Joined:
    """A joined model as `false_solids` reads it: solid -> (volume, its faces), face -> area."""

    def __init__(self, solids: dict, areas: dict):
        self.model = self.occ = self
        self.solids, self.areas = solids, areas

    def getMass(self, dim, tag):
        return self.solids[tag][0] if dim == 3 else self.areas[tag]

    def getBoundary(self, entities, oriented=True):
        return [(2, f) for _, t in entities for f in self.solids[t][1]]


def test_a_false_solid_of_the_join_is_left_out():
    """A nut on a bolt of the same diameter: OpenCASCADE gives the nut a second solid with a face without an area. The numbers are
    those of an M4 nut from a CAD file (the same shapes made here do not show it)."""
    m = _Joined({9: (26.808, [1, 3, 4]), 10: (95.5804, [2, 3, 4]), 11: (40.0, [5, 6])}, {1: 0.0, 2: 40.2, 3: 9.0, 4: 9.0, 5: 3.0, 6: -2.0})
    assert false_solids(m, [(3, 9), (3, 10)], 95.5804) == [9]
    assert false_solids(m, [(3, 9), (3, 10)], 120.0) == []       # a piece is missing without it: solids that overlap
    assert false_solids(m, [(3, 9)], 26.808) == [] and false_solids(m, [(2, 1), (2, 2)], 0.0) == []
