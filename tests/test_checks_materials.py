"""The setup check of the materials of layered shells."""
from tests.test_checks import rows


def test_the_materials_of_the_plies_are_checked_and_a_negative_expansion_is_a_value(tmp_path):
    from tests.test_shell import session
    s = session(tmp_path, [(0, 0, 0, 100, 50)], 2.0, 10.0)
    part = s.run("mesh")["parts"][0]
    s.run("add_material", name="Fibre", E=140000.0, nu=0.3, alpha=-0.5e-6, Re=100.0)
    s.run("set_shell_layup", part=part, plies=[{"material": "Fibre", "thickness": 1.0}] * 2)
    s.project.materials = [m for m in s.project.materials if m.name == "Fibre"] + [m for m in s.project.materials if m.name != "Fibre"]
    s.project.assignment, s.project.default_material = {}, ""
    s.run("add_analysis", name="A", type="shell_static")
    s.run("add_load", analysis="A", case="T", kind="uniform_temperature", T=50.0, T_ref=20.0)
    r = rows(s, "A")
    assert "part_no_material" not in r and "material_property" not in r and "material_unknown" not in r
    s.project.shell_layups[part].plies[0].material = "Gone"
    assert "Gone" in rows(s, "A")["material_unknown"][0]["message"]
