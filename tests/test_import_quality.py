"""Quality of an imported model: how smooth it is drawn, the repair of tiny edges and faces, the mesh settings for a wanted quality."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from feab.app import CommandError, Session
from feab.mesh import mesh_key, same_shape, sizing, worker
from feab.mesh import preview as pv_mod
from feab.model import Geometry, dump


def _plate(path: Path) -> Path:
    """A plate 80 x 40 x 10 with a hole of radius 6 as a STEP file."""
    import gmsh
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("t")
        occ = gmsh.model.occ
        occ.cut([(3, occ.addBox(0, 0, 0, 80, 40, 10))], [(3, occ.addCylinder(20, 20, -1, 0, 0, 12, 6))])
        occ.synchronize()
        gmsh.write(str(path))
    finally:
        gmsh.finalize()
    return path


@pytest.fixture(scope="module")
def plate(tmp_path_factory):
    return _plate(tmp_path_factory.mktemp("step") / "plate.step")


@pytest.fixture
def session(tmp_path):
    pv_mod._MEMORY.clear()
    s = Session(workdir=tmp_path / "work", in_process=True)
    yield s
    s.close()


def test_the_quality_of_the_picture_changes_only_the_picture(session, plate):
    from feab.app.preview import preview_of
    seen = {}
    for q in ("coarse", "medium", "fine", "very_fine"):
        session.run("set_geometry", path=str(plate), display_quality=q)
        g = dump(session.project.geometry)
        pv = preview_of(session)
        seen[q] = (len(pv.tris), pv.faces, pv.volumes, mesh_key(g, {}, session.base), pv_mod.faces_key(g, session.base))
        hole = pv.tris[pv.tri_face == next(f["id"] for f in pv.faces if f["type"] == "Cylinder")]
        r = np.hypot(*(pv.nodes[hole].mean(axis=1)[:, :2] - [20, 20]).T)                     # the middle of a chord
        assert np.allclose(np.hypot(*(pv.nodes[np.unique(hole)][:, :2] - [20, 20]).T), 6.0) and r.min() > {"coarse": 5.5}.get(q, 5.9)
    counts = [v[0] for v in seen.values()]
    assert counts == sorted(counts) and counts[-1] > 4 * counts[0]
    assert all(v[1:] == seen["medium"][1:] for v in seen.values())                           # faces, volume, the keys of mesh and faces
    assert seen["medium"][2] == pytest.approx([80 * 40 * 10 - np.pi * 36 * 10])
    with pytest.raises(CommandError, match="display_quality"):
        session.run("set_geometry", path=str(plate), display_quality="superb")


def test_a_project_without_the_new_settings_is_written_and_keyed_as_before(session, plate, tmp_path):
    session.run("set_geometry", path=str(plate))
    g = dump(session.project.geometry)
    old = {k: v for k, v in g.items() if k not in ("display_quality", "min_feature")}
    assert mesh_key(old, {}, session.base) == mesh_key(g, {}, session.base) and same_shape(old, g)
    assert mesh_key({**g, "min_feature": 0.1}, {}, session.base) != mesh_key(g, {}, session.base)
    assert not same_shape(g, {**g, "min_feature": 0.1}) and same_shape(g, {**g, "display_quality": "fine"})
    f = tmp_path / "p.feab.json"
    session.run("save", path=str(f))
    assert not {"display_quality", "min_feature"} & set(json.loads(f.read_text(encoding="utf-8"))["geometry"])
    session.run("set_geometry", path=str(plate), display_quality="fine", min_feature=0.05)
    session.run("save", path=str(f))
    session.run("open", path=str(f))
    assert (session.project.geometry.display_quality, session.project.geometry.min_feature) == ("fine", 0.05)


def test_a_file_changed_in_place_finds_its_former_faces_in_any_quality(session, plate, tmp_path):
    f = tmp_path / "part.step"
    f.write_bytes(plate.read_bytes())
    session.run("set_geometry", path=str(f), display_quality="fine")
    top = next(x["id"] for x in session.run("geometry_preview")["faces"] if x["normal"][2] > 0.99)
    session.run("add_selection", name="Top", faces=[top])
    f.write_bytes(plate.read_bytes() + b"/* another revision */\n")
    pv_mod._MEMORY.clear()
    out = session.run("replace_geometry", path=str(f))
    assert out["mapping"] and "warning" not in out and session.project.selection("Top").faces == [top]
    assert session.project.geometry.display_quality == "fine"                                # the replaced file is drawn as the old one


def _short_edge(occ):
    p = [occ.addPoint(*q, 0) for q in ((0, 0), (40, 0), (40, 40), (20, 40), (19.95, 40), (0, 38))]
    occ.extrude([(2, occ.addPlaneSurface([occ.addCurveLoop([occ.addLine(p[i], p[i - 5]) for i in range(6)])]))], 0, 0, 10)


def _small_step(occ):
    occ.fuse([(3, occ.addBox(0, 0, 0, 40, 40, 10))], [(3, occ.addBox(39.95, 0, 10, 0.05, 40, 5))])


def _small_hole(occ):
    occ.cut([(3, occ.addBox(0, 0, 0, 40, 40, 10))], [(3, occ.addCylinder(20, 20, -1, 0, 0, 12, 0.03))])


def _ball(occ):
    occ.addSphere(0, 0, 0, 10)


@pytest.fixture
def gmsh_model():
    import gmsh
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    gmsh.option.setNumber("General.Terminal", 0)
    yield gmsh
    gmsh.finalize()


@pytest.mark.parametrize("build, faces", [(_short_edge, 7), (_small_step, 7), (_small_hole, 6), (_ball, 1)])
def test_the_repair_leaves_closed_parts_in_their_order(gmsh_model, build, faces):
    """OpenCASCADE takes a small face away and leaves the hole: such a solid has the right volume and cannot be meshed."""
    occ, model = gmsh_model.model.occ, gmsh_model.model
    occ.addRectangle(200, 0, 0, 10, 10)
    occ.addBox(100, 0, 0, 30, 30, 20)
    build(occ)
    occ.addBox(0, 100, 0, 30, 30, 10)
    build(occ)                                                                                 # a second part to repair
    occ.addRectangle(220, 0, 0, 5, 10)
    occ.synchronize()
    order = [*model.getEntities(3), *(e for e in model.getEntities(2) if not len(model.getAdjacencies(*e)[0]))]
    names = [f"Name{k}" for k in range(len(order))]
    for e, name in zip(order, names):
        model.setEntityName(*e, "Shapes/" + name)
    before = [occ.getMass(*e) for e in model.getEntities(3)]
    worker.remove_small(gmsh_model, 0.2)
    solids = model.getEntities(3)
    assert [occ.getMass(*e) for e in solids] == pytest.approx(before, rel=2e-3)
    assert [len(model.getBoundary([e], oriented=False)) for e in solids] == [6, faces, 6, faces]
    assert not any(worker.open_edges(gmsh_model, t) for _, t in solids)
    shells = [e for e in model.getEntities(2) if not len(model.getAdjacencies(*e)[0])]
    assert [occ.getMass(*e) for e in shells] == pytest.approx([100, 50]) and len(model.getEntities(2)) == 2 * faces + 14
    assert [model.getEntityName(*e).split("/")[-1] for e in [*solids, *shells]] == names
    gmsh_model.option.setNumber("Mesh.MeshSizeMax", 8)
    model.mesh.generate(3)
    assert all(len(model.mesh.getElementsByType(4, t)[0]) for _, t in solids)


@pytest.mark.parametrize("beside", [False, True])
def test_the_repaired_shells_meet_at_their_common_edge(gmsh_model, beside):
    occ, model = gmsh_model.model.occ, gmsh_model.model
    if beside:
        occ.addBox(100, 0, 0, 30, 30, 20)
    p = [occ.addPoint(*q, 0) for q in ((0, 0), (39.95, 0), (40, 0), (40, 40), (0, 40), (0, -20), (40, -20))]
    edge = [occ.addLine(p[i], p[(i + 1) % 5]) for i in range(5)]
    down = [occ.addLine(p[2], p[6]), occ.addLine(p[6], p[5]), occ.addLine(p[5], p[0])]
    plates = [occ.addPlaneSurface([occ.addCurveLoop(edge)]), occ.addPlaneSurface([occ.addCurveLoop([*edge[:2], *down])])]
    occ.synchronize()
    for t, name in zip(plates, ("Web", "Flange")):
        model.setEntityName(2, t, name)
    worker.remove_small(gmsh_model, 0.2)
    shells = [e for e in model.getEntities(2) if not len(model.getAdjacencies(*e)[0])]
    assert {model.getEntityName(*e): occ.getMass(*e) for e in shells} == pytest.approx({"Web": 1600, "Flange": 800}, rel=1e-3)
    occ.fragment(shells[:1], shells[1:])                                                        # as the mesher joins them
    occ.synchronize()
    a, b = ({int(c) for c in model.getAdjacencies(*e)[1]} for e in model.getEntities(2) if not len(model.getAdjacencies(*e)[0]))
    assert len(a & b) == 1 and len(a) == len(b) == 4                                            # one common edge, the short one is gone
    assert len(model.getEntities(3)) == beside


def _spoiled(gmsh, how):
    occ = gmsh.model.occ
    if how == "Gmsh":
        raise RuntimeError("Could not fix wire in surface 70")
    healed = max(occ.getEntities(3))
    occ.remove([healed], recursive=True)
    if how != "gone":
        occ.addBox(0, 0, 0, 40, 40, 8)                                                         # seen with a real part: 80 % of it gone


@pytest.mark.parametrize("how, said", [("smaller", "19 % of the volume would change"), ("gone", "no closed solid is left"),
                                       ("Gmsh", "Gmsh: Could not fix wire in surface 70")])
def test_a_repair_that_spoils_the_shape_is_refused(gmsh_model, monkeypatch, capsys, how, said):
    _short_edge(gmsh_model.model.occ)
    monkeypatch.setattr(gmsh_model.model.occ, "healShapes", lambda *_a: _spoiled(gmsh_model, how))
    with pytest.raises(ValueError):
        worker.remove_small(gmsh_model, 0.1)
    out = capsys.readouterr().out
    assert out.startswith("reason: ") and said in out and "0.1 mm" in out and "part Part1" in out
    from feab.ui import i18n
    try:
        i18n._lang = "cs"
        for lead in ("geometry preview failed: ", "meshing failed: "):
            czech = i18n.problem(lead + out.strip().removeprefix("reason: "))
            assert "zadejte menší velikost" in czech and "0.1 mm" in czech and "z dílu Part1" in czech, czech
    finally:
        i18n._lang = "en"


def test_a_repair_of_a_good_part_keeps_its_faces(session, plate):
    session.run("set_geometry", path=str(plate))
    before = session.run("geometry_preview")["faces"]
    session.run("set_geometry", path=str(plate), min_feature=0.01)
    after = session.run("geometry_preview")["faces"]
    assert [(f["type"], pytest.approx(f["area"], rel=1e-6)) for f in before] == [(f["type"], f["area"]) for f in after]


def _shape(box):
    return Geometry(kind="boxes", boxes=[(0, 0, 0, *box)])


@pytest.mark.parametrize("box, wall", [((100, 100, 100), 100 / 3), ((500, 300, 5), 4.87), ((20, 20, 200), 9.52)])
def test_the_presets_follow_the_wall_and_get_finer(session, box, wall):
    from feab.app.preview import preview_of
    session.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, *box]])
    m = sizing.measures(preview_of(session))
    assert m.wall == pytest.approx(wall, rel=1e-3) and m.diagonal == pytest.approx(np.linalg.norm(box))
    out = session.run("mesh_presets")
    assert list(out) == list(sizing.QUALITIES)
    sizes, counts = [v["size"] for v in out.values()], [v["elements"] for v in out.values()]
    assert sizes == sorted(sizes, reverse=True) and len(set(sizes)) == 4 and counts == sorted(counts) and counts[-1] < 1.2e6
    assert all(v["min_size"] < v["size"] <= 3 * wall for v in out.values())


def test_the_presets_of_all_parts_come_with_the_picture(session, plate, monkeypatch):
    from feab.app import preview as app_preview
    session.run("set_geometry", path=str(plate))
    pv = app_preview.preview_of(session)
    want = sizing.suggested(sizing.measures(pv))
    assert list(want) == list(sizing.QUALITIES) and pv.presets == want
    monkeypatch.setattr(app_preview, "suggested", None)                       # the page of a big assembly opens without the search
    assert session.run("mesh_presets") == want


def test_the_rough_number_of_elements_is_right_within_a_factor_two(session, plate):
    session.run("set_geometry", path=str(plate))
    for q in ("coarse", "medium"):
        v = session.run("mesh_presets")[q]
        about = v.pop("elements")
        session.run("set_mesh", **v)
        n = len(session.mesh_object().tets)
        assert about / 2 < n < 2 * about, (q, v, about, n)


def test_the_presets_take_the_parts_that_are_meshed(session):
    session.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 100, 100, 100], [200, 0, 0, 30, 30, 2]])
    both = session.run("mesh_presets")["fine"]["size"]
    session.run("set_mesh", parts=["Part2"])
    assert session.run("mesh_presets")["fine"]["size"] < both / 3
    session.run("set_mesh", parts=[], geometry={"kind": "boxes", "boxes": [[0, 0, 0, 1, 1, 1]]})
    assert session.run("mesh_presets")["coarse"]["size"] < 0.2
    with pytest.raises(CommandError, match="unknown mesh|no mesh"):
        session.run("mesh_presets", mesh="nothing")
