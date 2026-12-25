"""check_setup: what is wrong with the setup of an analysis before it is solved (small projects, box meshes, no solve)."""
from __future__ import annotations

from pathlib import Path


from feab.app import Session
from feab.app import checks
from feab.app.session import is_readonly
from tests.helpers import box_mesh, frame_project, use_mesh

ROOT = Path(__file__).resolve().parents[1]


def meshed(tmp_path, L=(20.0, 20.0, 200.0), n=(2, 2, 8)) -> Session:
    """The example cantilever (boxes) with a structured box mesh in the cache: faces 1..6 (x0 x1 y0 y1 z0 z1)."""
    s = Session(workdir=tmp_path / "work", in_process=True)
    s.run("open", path=str(ROOT / "examples" / "cantilever.feab.json"))
    use_mesh(s, box_mesh(L, n))
    return s


def rows(s: Session, analysis="Static") -> dict[str, list[dict]]:
    out: dict[str, list[dict]] = {}
    for r in s.run("check_setup", analysis=analysis):
        assert set(r) == {"level", "code", "item", "message"} and r["level"] in ("error", "warning", "info")
        out.setdefault(r["code"], []).append(r)
    return out


def levels(s: Session, analysis="Static") -> set[str]:
    return {r["level"] for r in s.run("check_setup", analysis=analysis)}


def test_a_complete_cantilever_has_nothing_to_report(tmp_path):
    s = meshed(tmp_path)
    assert s.run("check_setup", analysis="Static") == []
    assert is_readonly("check_setup")


def test_not_meshed_is_a_note_not_an_error(tmp_path):
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("open", path=str(ROOT / "examples" / "cantilever.feab.json"))
    r = rows(s)
    assert list(r) == ["mesh_missing"] and r["mesh_missing"][0]["level"] == "info"


def test_no_supports_is_a_mechanism_but_free_free_modal_is_fine(tmp_path):
    s = meshed(tmp_path)
    s.project.analysis("Static").supports.clear()
    r = rows(s)
    assert r["no_support"][0]["level"] == "error" and "mechanism" in r["no_support"][0]["message"]
    s.run("add_analysis", name="Modes", type="modal")
    r = rows(s, "Modes")
    assert "no_support" not in r and r["free_free"][0]["level"] == "info"
    assert "error" not in levels(s, "Modes")


def test_displacements_that_leave_a_translation_free(tmp_path):
    s = meshed(tmp_path)
    a = s.project.analysis("Static")
    a.supports.clear()
    s.run("add_support", analysis="Static", kind="displacement", selection="Root", ux=0.0, uy=0.0)
    r = rows(s)
    assert r["mechanism"][0]["level"] == "warning" and "z" in r["mechanism"][0]["message"]
    s.run("add_support", analysis="Static", kind="displacement", selection="Root", uz=0.0)
    assert "mechanism" not in rows(s)


def test_no_loads_and_an_empty_case(tmp_path):
    s = meshed(tmp_path)
    s.project.analysis("Static").cases[1].loads.clear()                  # "Gravity" keeps its name, no load
    r = rows(s)
    assert [x["item"] for x in r["empty_case"]] == ["load case 'Gravity'"] and "no_load" not in r
    s.project.analysis("Static").cases.clear()
    r = rows(s)
    assert r["no_load"][0]["level"] == "warning" and "error" not in levels(s)


def test_unknown_and_empty_selections(tmp_path):
    s = meshed(tmp_path)
    s.run("add_load", analysis="Static", case="Tip force", kind="pressure", selection="Nowhere", value=1.0)
    s.run("add_selection", name="Far", plane={"point": [0, 0, 5000], "normal": [0, 0, 1]})
    s.run("add_load", analysis="Static", case="Tip force", kind="pressure", selection="Far", value=1.0)
    r = rows(s)
    assert r["selection_unknown"][0]["level"] == "error" and "'Nowhere'" in r["selection_unknown"][0]["message"]
    assert r["selection_empty"][0]["level"] == "error" and r["selection_empty"][0]["item"] == "selection 'Far'"


def test_part_without_a_material_and_a_material_without_properties(tmp_path):
    s = meshed(tmp_path)
    s.run("add_material", name="Other", E=70000.0)
    s.project.default_material = ""                                     # two materials, no default, nothing assigned
    assert rows(s)["part_no_material"][0]["item"] == "part 'Box'"
    s.run("assign_material", part="Box", material="Other")
    assert "part_no_material" not in rows(s)
    s.project.assignment["Box"] = "Gone"
    assert rows(s)["material_unknown"][0]["level"] == "error"
    s.project.assignment["Box"] = "Other"
    s.project.materials = [m for m in s.project.materials if m.name != "Other"] + [type(s.project.materials[0])(name="Other", E=0.0)]
    assert any("Young" in r["message"] for r in rows(s)["material_property"])
    # density: needed by modal and transient (an error), a gravity load of a static without it is only a warning
    s.project.materials = [type(s.project.materials[0])(name="Other", E=70000.0, rho=0.0)]
    s.run("add_analysis", name="Modes", type="modal")
    s.run("add_analysis", name="Resp", type="transient")
    for name in ("Modes", "Resp"):
        assert any(r["level"] == "error" and "density" in r["message"] for r in rows(s, name)["material_property"])
    r = rows(s)
    assert any(x["level"] == "warning" and "acceleration" in x["message"] for x in r["material_property"])
    assert r["material_strength"][0]["level"] == "info"


def test_load_on_a_held_face_and_overlapping_supports(tmp_path):
    s = meshed(tmp_path)
    s.run("add_load", analysis="Static", case="Tip force", kind="pressure", selection="Root", value=1.0)
    r = rows(s)
    assert r["load_on_support"][0]["level"] == "warning" and "5" in r["load_on_support"][0]["message"]
    s.run("add_support", analysis="Static", kind="displacement", selection="Root", uz=0.1)
    assert rows(s)["support_overlap"][0]["level"] == "warning"
    s.run("add_load", analysis="Static", case="Tip force", kind="force", selection="Tip", F=[0, -1, 0])
    assert "duplicate_load" in rows(s)


def test_unused_selections_are_a_note(tmp_path):
    s = meshed(tmp_path)
    s.run("add_selection", name="Spare", faces=[3])
    r = rows(s)
    assert [x["item"] for x in r["selection_unused"]] == ["selection 'Spare'"] and r["selection_unused"][0]["level"] == "info"
    assert checks.worst_level(s.run("check_setup", analysis="Static")) == "info" and checks.worst_level([]) == ""


def test_missing_links_and_sources(tmp_path):
    s = meshed(tmp_path)
    s.run("add_analysis", name="Harm", type="harmonic", f_min=10.0, f_max=100.0)
    r = rows(s, "Harm")
    assert any("basis" in x["message"] for x in r["link_missing"]) and r["no_excitation"][0]["level"] == "error"
    s.run("add_analysis", name="Modes", type="modal")
    s.run("link_analysis", analysis="Harm", role="basis", source="Modes")
    r = rows(s, "Harm")
    assert "link_missing" not in r and r["source_unsolved"][0]["item"] == "analysis 'Modes'"
    # a harmonic analysis takes forces with their amplitude: no base excitation is needed
    s.run("add_load", analysis="Harm", case="Shaker", kind="force", selection="Tip", F=[0, -1, 0])
    assert "no_excitation" not in rows(s, "Harm")
    # a random vibration has the base excitation only
    s.run("add_analysis", name="Random", type="random_vibration", f_min=10.0, f_max=100.0)
    s.run("add_load", analysis="Random", case="R", kind="force", selection="Tip", F=[0, -1, 0])
    assert "random_base" in rows(s, "Random")["no_excitation"][0]["message"]
    # a temperature field of an analysis that is not in the project
    s.run("add_load", analysis="Static", case="Tip force", kind="temperature_field", source="Heat")
    r = rows(s)
    assert r["source_missing"][0]["level"] == "error" and "'Heat'" in r["source_missing"][0]["message"]
    s.run("add_material", name="Steel", E=210000.0, nu=0.3)
    # a project file can hold a link to a deleted analysis
    s.project.analysis("Harm").links["basis"] = "Deleted"
    assert rows(s, "Harm")["link_unknown"][0]["level"] == "error"


def test_required_setting_is_missing(tmp_path):
    s = meshed(tmp_path)
    s.run("add_analysis", name="Harm", type="harmonic")                 # f_min and f_max have no default
    assert {r["item"] for r in rows(s, "Harm")["setting_missing"]} == {"setting 'f_min'", "setting 'f_max'"}


def test_heat_needs_a_temperature_or_convection_and_conductivity(tmp_path):
    s = meshed(tmp_path)
    s.run("add_analysis", name="Heat", type="heat")
    s.run("add_load", analysis="Heat", case="LC", kind="heat_flux", selection="Tip", q=100.0)
    r = rows(s, "Heat")
    assert r["no_support"][0]["level"] == "error" and any("conductivity" in x["message"] for x in r["material_property"])
    s.run("add_material", name="S235", E=210000.0, nu=0.3, k=45.0)
    s.run("add_support", analysis="Heat", kind="temperature", selection="Root", value=20.0)
    assert "error" not in levels(s, "Heat")


def test_frame_support_rules():
    p = frame_project({"A": [0, 0, 0], "B": [0, 0, 1000.0]}, {"S": {"profile": "CHS 60.3x4"}},
                      [{"name": "m", "start": "A", "end": "B", "section": "S"}])
    s = Session(project=p, in_process=True)
    s.run("add_analysis", name="Fr", type="frame_static")
    s.run("add_analysis", name="FrModes", type="frame_modal")
    assert rows(s, "Fr")["no_support"][0]["level"] == "error"
    r = rows(s, "FrModes")
    assert "no_support" not in r and r["free_free"][0]["level"] == "info"
    s.run("add_support", analysis="Fr", kind="frame_support", node="A")
    s.run("add_load", analysis="Fr", case="P", kind="node_load", node="B", force=[0, 0, -10.0])
    assert s.run("check_setup", analysis="Fr") == []
    s.close()


def _step_with_a_box(path: Path) -> Path:
    import gmsh
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("t")
        gmsh.model.occ.addBox(0, 0, 0, 20, 10, 5)
        gmsh.model.occ.synchronize()
        gmsh.write(str(path))
    finally:
        gmsh.finalize()
    return path


def test_faces_are_checked_on_the_cached_geometry_before_meshing(tmp_path):
    step = _step_with_a_box(tmp_path / "box.step")
    s = Session(workdir=tmp_path / "w")
    s.run("set_geometry", kind="step", path=str(step))
    s.run("add_material", name="Steel", E=210000.0)
    s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": [1, 0, 0]})
    s.run("add_selection", name="Air", plane={"point": [100, 0, 0], "normal": [1, 0, 0]})
    s.run("add_selection", name="Old", faces=[77])
    s.run("add_analysis", name="Static")
    s.run("add_support", analysis="Static", kind="fixed", selection="Root")
    s.run("add_load", analysis="Static", case="LC", kind="pressure", selection="Air", value=1.0)
    assert "selection_empty" not in rows(s)                           # no mesh and no preview yet: the faces are unknown
    s.run("geometry_preview")
    r = rows(s)
    assert r["selection_empty"][0]["item"] == "selection 'Air'" and "geometry" in r["selection_empty"][0]["message"]
    assert r["selection_faces"][0]["item"] == "selection 'Old'"
    s.close()


def test_shell_edge_selections_and_a_layup_pass_the_check_and_an_empty_one_does_not(tmp_path):
    """A shell support on an edge plane takes nodes of the surface mesh (no face lies in the plane), and a part with a
    layup has its thickness: neither is an error. A plane that misses the panel still is."""
    from tests.test_shell import plane, session
    s = session(tmp_path, [(0, 0, 0, 100, 50)], 2.0, 10.0)
    part = s.run("mesh")["parts"][0]
    s.run("set_shell_thickness", part=part, thickness=0)
    s.run("set_shell_layup", part=part, plies=[{"material": "Steel", "thickness": 1.0}] * 2)
    plane("Root", s, 0, 0.0)
    plane("Air", s, 0, 500.0)
    s.run("add_analysis", name="A", type="shell_static")
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    r = rows(s, "A")
    assert "shell_thickness" not in r and "selection_empty" not in r
    s.run("add_support", analysis="A", kind="shell_support", selection="Air", type="fixed")
    r = rows(s, "A")
    assert [(x["level"], x["item"]) for x in r["selection_empty"]] == [("error", "selection 'Air'")]
    s.run("set_shell_layup", part=part, plies=[])
    assert rows(s, "A")["shell_thickness"][0]["level"] == "error"
