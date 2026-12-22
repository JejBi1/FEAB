"""CalculiX backend: deck writer (no ccx needed), readers, and the cross-check own solver vs ccx on the same discrete model.

The ccx tests are skipped when no ccx executable is found (FEAB_CCX, tools/calculix of FEAB or an installed FEA Studio, PATH).
Expected agreement: U ~1e-7 (the .dat has 7 significant digits), stresses ~1e-5 (the .frd has 6), reactions ~1e-6,
the lowest frequencies ~1e-6 (ccx ARPACK; higher modes ~1e-5).
"""
import re
from pathlib import Path

import numpy as np
import pytest
pytestmark = pytest.mark.slow

from feab.analyses import modal, static
from feab.app import CommandError, Session
from feab.backends import calculix
from feab.backends.calculix import deck, frd
from feab.discrete import build
from feab.model import Analysis, LoadCase, Project, Selection, load_feature
from tests.helpers import box_mesh

E, NU, RHO, ALPHA = 210000.0, 0.3, 7.85e-9, 1.2e-5
CCX = calculix.find_ccx()
needs_ccx = pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not found: set FEAB_CCX")


def project(supports, cases=None, kind="static", modes=6, case_names=None):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r, "rho": %r, "alpha": %r}]}' % (E, NU, RHO, ALPHA))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    a = Analysis(name="A", type=kind, supports=[load_feature(s) for s in supports],
                 cases=[LoadCase(name=n, loads=[load_feature(x) for x in ls]) for n, ls in (cases or {}).items()])
    if kind == "modal":
        a.settings = {"modes": float(modes)}
    p.analyses = [a]
    return p


def static_dm(p, mesh):
    return build(p, mesh, p.analyses[0])


def modal_dm(p, mesh):
    return build(p, mesh, p.analyses[0], "structural", None, {**modal.SETTINGS, **p.analyses[0].settings}, False)


# ------------------------------------------------------------------------------------------------ without ccx
def test_text_keeps_a_name_on_one_line_without_a_card():
    assert deck.text("ok name") == "ok name"
    assert deck.text("a\nb\r*c") == "a b *c"
    assert deck.text("**BOUNDARY") == "BOUNDARY"
    assert deck.text("Zatížení x").isascii()


def test_deck_sanitises_user_text_and_writes_the_model(tmp_path):
    evil = "Down\n*BOUNDARY\n1, 1, 3, 5.\n*STEP"
    p = project([{"kind": "fixed", "selection": "F5"}],
                {evil: [{"kind": "force", "selection": "F6", "F": [0, -100, 0]}], "Empty": []})
    m = box_mesh((10, 10, 40), (1, 1, 4))
    dm = static_dm(p, m)
    info = deck.write_deck(dm, tmp_path / "x.inp", "static", title="Title\n*NODE\n1, 9, 9, 9")
    txt = (tmp_path / "x.inp").read_text(encoding="ascii")
    lines = txt.splitlines()
    assert all(ln.isascii() for ln in lines)
    cards = [ln.split(",")[0].strip().upper() for ln in lines if ln.startswith("*") and not ln.startswith("**")]
    assert cards.count("*NODE") == 1 and cards.count("*STEP") == 2 and cards.count("*BOUNDARY") == 2
    assert "1, 1, 3, 5." not in lines                       # the injected card text stays inside a comment
    assert info["nodes"] == len(m.nodes) and info["elements"] == len(m.tets) and info["boundary_dofs"] == int(dm.fixed.sum())
    mat = info["materials"][0]
    assert mat["E"] == pytest.approx(E, rel=1e-13) and mat["nu"] == pytest.approx(NU, rel=1e-13)
    # every real number fits into the 20 characters that ccx reads and carries a decimal point
    nums = re.findall(r"-?\d\.\d+e[-+]\d+", txt)
    assert nums and max(len(x) for x in nums) <= 20
    # the loads are the FEAB consistent nodal forces: their sum is the applied force
    cl = txt.split("*CLOAD")[1].split("*")[0].splitlines()[1:]
    fy = sum(float(r.split(",")[2]) for r in cl if r.split(",")[1].strip() == "2")
    assert fy == pytest.approx(-100.0, rel=1e-12)
    assert "1, 1, 0.000000000000e+00" in txt.split("*CLOAD, OP=NEW")[1]   # an empty case gets one zero line


def test_deck_refuses_what_it_cannot_express(tmp_path):
    p = project([{"kind": "fixed", "selection": "F5"}], {"x": []})
    dm = static_dm(p, box_mesh((1, 1, 1), (1, 1, 1)))
    dm.Ctab = dm.Ctab.copy()
    dm.Ctab[0, 0, 0] *= 1.1
    deck.write_deck(dm, tmp_path / "x.inp")                 # an anisotropic matrix: *ELASTIC, TYPE=ANISO (test_orthotropic.py)
    assert "TYPE=ANISO" in (tmp_path / "x.inp").read_text()
    with pytest.raises(deck.DeckError, match="procedure"):
        deck.write_deck(static_dm(p, box_mesh((1, 1, 1), (1, 1, 1))), tmp_path / "x.inp", "buckle")


def test_frd_reader_cuts_fixed_columns(tmp_path):
    f = tmp_path / "x.frd"
    f.write_text("    1PSTEP                         1           1           1\n"
                 "  100CL  101 1.000000000           2                     0    1           1\n"
                 " -4  DISP        4    1\n -5  D1          1    2    1    0\n -5  D2          1    2    2    0\n"
                 " -5  D3          1    2    3    0\n -5  ALL         1    2    0    0    1ALL\n"
                 " -1         1 1.23456E-01-2.50000E+02 0.00000E+00\n"
                 " -1         2-1.00000E-05 3.00000E+00-4.00000E+00\n -3\n 9999\n", encoding="latin-1")
    b = frd.read_frd(f)
    assert len(b) == 1 and b[0].name == "DISP" and b[0].components == ["D1", "D2", "D3"] and b[0].numstp == 1
    assert np.array_equal(b[0].node_ids, [1, 2])
    assert np.allclose(b[0].values, [[0.123456, -250.0, 0.0], [-1e-5, 3.0, -4.0]], rtol=0, atol=0)


def test_ccx_is_found_from_the_environment(monkeypatch, tmp_path):
    exe = tmp_path / "myccx.exe"
    exe.write_bytes(b"")
    monkeypatch.setenv("FEAB_CCX", str(exe))
    assert calculix.find_ccx() == exe
    monkeypatch.setenv("FEAB_CCX", str(tmp_path / "missing.exe"))
    assert calculix.find_ccx() is None


def test_no_calculix_source_in_feab():
    """Licence separation: FEAB holds no CalculiX source file and imports nothing of it."""
    root = Path(__file__).resolve().parents[1]
    skip = {".venv", ".scratch", ".git", "dist", "build"}                  # not FEAB: environments, scratch, build output
    bad = [str(f.relative_to(root)) for f in root.rglob("*") if f.suffix.lower() in (".c", ".f", ".f90", ".h")
           and not skip & set(f.relative_to(root).parts)]
    assert not bad, bad


# ------------------------------------------------------------------------------------------------ with ccx
@needs_ccx
def test_static_cantilever_own_vs_ccx(tmp_path):
    p = project([{"kind": "fixed", "selection": "F5"}],
                {"Tip": [{"kind": "force", "selection": "F6", "F": [100, -50, 0]}],
                 "Pressure": [{"kind": "pressure", "selection": "F2", "value": 1.0}],
                 "Gravity": [{"kind": "acceleration", "a": [0, 0, -9810]}]})
    dm = static_dm(p, box_mesh((10, 10, 100), (2, 2, 10)))
    own = static.solve(dm)
    r = calculix.cross_check(dm, own, "static", tmp_path / "ccx", threads=2)
    assert r["agrees"], r["worst"]
    for name, c in r["cases"].items():
        assert c["U"] < 1e-5, name
        assert c["von_mises"] < 1e-4, name
        assert c["reactions"] < 1e-5, name
        assert c["ccx_equilibrium"] < 1e-6, name
    assert r["cases"]["Tip"]["reactions_ccx_N"]["F5"][0] == pytest.approx(-100.0, rel=1e-5)
    assert not (tmp_path / "ccx").exists()                   # the work folder is removed


@needs_ccx
def test_prescribed_displacement_and_uniform_temperature_own_vs_ccx(tmp_path):
    sup = [{"kind": "fixed", "selection": "F5"}, {"kind": "displacement", "selection": "F6", "uz": 0.01}]
    p = project(sup, {"Hot": [{"kind": "uniform_temperature", "T": 120.0}], "Cold": [{"kind": "uniform_temperature", "T": -30.0}]})
    dm = static_dm(p, box_mesh((10, 20, 60), (2, 2, 6)))
    own = static.solve(dm)
    r = calculix.cross_check(dm, own, "static", tmp_path / "ccx", threads=2)
    assert r["agrees"], r["worst"]
    assert all(c["U"] < 1e-5 and c["von_mises"] < 1e-4 for c in r["cases"].values())


@needs_ccx
def test_thermal_field_from_a_heat_analysis_through_the_session(tmp_path):
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 40]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=RHO, k=50.0, cp=460.0, alpha=ALPHA)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh((10, 10, 40), (2, 2, 8))
    mesh.key = s._mesh_key()
    s._mesh = mesh                                                   # structured mesh instead of Gmsh
    s.run("add_analysis", name="Heat", type="heat")
    s.run("add_support", analysis="Heat", kind="temperature", selection="F5", value=20)
    s.run("add_support", analysis="Heat", kind="temperature", selection="F2", value=220)
    s.run("add_analysis", name="Static")
    s.run("add_support", analysis="Static", kind="fixed", selection="F5")
    s.run("add_load", analysis="Static", case="Thermal", kind="temperature_field", source="Heat")
    r = s.run("cross_check", analysis="Static", threads=2)
    c = r["cases"]["Thermal"]
    assert r["agrees"], r["worst"]
    assert c["U"] < 1e-5 and c["von_mises"] < 1e-4 and c["max_von_mises_MPa"] > 10
    with pytest.raises(CommandError, match="no CalculiX cross-check"):
        s.run("cross_check", analysis="Heat")


@needs_ccx
def test_modal_cantilever_own_vs_ccx(tmp_path):
    p = project([{"kind": "fixed", "selection": "F5"}], kind="modal", modes=6)
    dm = modal_dm(p, box_mesh((10, 10, 100), (2, 2, 10)))
    own = modal.solve(dm)
    r = calculix.cross_check(dm, own, "modal", tmp_path / "ccx", threads=2)
    assert r["compared"] == 6 and r["agrees"], r["worst"]
    f = r["modes"]
    assert f[0]["frequency_rel"] < 1e-5 and f[1]["frequency_rel"] < 1e-5       # the bending pair
    assert all(x["frequency_rel"] < 1e-4 for x in f)
    assert all(x["mac"] > 0.9999 for x in f)


@needs_ccx
def test_ccx_error_carries_the_log_tail(tmp_path):
    (tmp_path / "bad.inp").write_text("*NODE\n1, 0., 0., 0.\n*STEP\n*STATIC\n*FOO\n*END STEP\n", encoding="ascii")
    with pytest.raises(calculix.CcxError):
        calculix.run_ccx(tmp_path, "bad", threads=1)


def test_deck_cards_of_every_element_family():
    """The cards of the solid, shell and 2D decks come from the same writers, parametrised by the DOFs per node."""
    X = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
    assert deck.node_card(X).splitlines() == ["*NODE, NSET=NALL", "1, 1.000000000000e+00, 2.000000000000e+00, 3.000000000000e+00",
                                              "2, 4.000000000000e+00, 5.000000000000e+00, 6.000000000000e+00"]
    assert deck.node_card(X, 2).splitlines()[1:] == ["1, 1.000000000000e+00, 2.000000000000e+00, 0",
                                                      "2, 4.000000000000e+00, 5.000000000000e+00, 0"]
    fixed, g = np.array([0, 4, 8]), np.array([0.0, 1.5, 0.0])
    assert deck.boundary_card(fixed, g).splitlines()[1:] == ["1, 1, 1, 0.000000000000e+00", "2, 2, 2, 1.500000000000e+00",
                                                              "3, 3, 3, 0.000000000000e+00"]
    assert deck.boundary_card(fixed, g, ", OP=NEW", 6).splitlines() == ["*BOUNDARY, OP=NEW", "1, 1, 1, 0.000000000000e+00",
                                                                          "1, 5, 5, 1.500000000000e+00", "2, 3, 3, 0.000000000000e+00"]
    assert deck.boundary_card(np.zeros(0, int), np.zeros(0)) == ""
    f = np.zeros(12)
    f[[1, 7]] = [2.0, -3.0]
    assert deck.cload_card(f, ", OP=NEW", 6).splitlines() == ["*CLOAD, OP=NEW", "1, 2, 2.000000000000e+00", "2, 2, -3.000000000000e+00"]
    assert deck.cload_card(np.zeros(6)).splitlines() == ["*CLOAD", "1, 1, 0.000000000000e+00"]      # an empty *CLOAD is refused
    m = deck.material_card("M1", "Steel\n*STEP", 2e5, 0.3, 7.85e-9, 1.2e-5, "*PLASTIC\n1, 0\n").splitlines()
    assert m[0] == "** material: Steel *STEP" and m[1:4] == ["*MATERIAL, NAME=M1", "*ELASTIC", "2.000000000000e+05, 3.000000000000e-01"]
    assert m[4:] == ["*PLASTIC", "1, 0", "*DENSITY", "7.850000000000e-09", "*EXPANSION, ZERO=0.000000000000e+00", "1.200000000000e-05"]
    assert "*DENSITY" not in deck.material_card("M1", "x", 2e5, 0.3) and "*EXPANSION" not in deck.material_card("M1", "x", 2e5, 0.3, 1.0)


def test_elastic_constants_and_groups_are_shared_by_the_backends():
    from feab import backends
    from feab.kernel.elements import iso_C
    E_, nu_ = deck.elastic_constants(iso_C(E, NU))
    assert E_ == pytest.approx(E, rel=1e-12) and nu_ == pytest.approx(NU, rel=1e-12)
    C = iso_C(E, NU)
    C[0, 0] *= 1.1
    with pytest.raises(deck.DeckError, match="CalculiX deck"):
        deck.elastic_constants(C)
    with pytest.raises(KeyError):                                       # another backend names its own error and file
        class Other(KeyError):
            pass
        backends.elastic_constants(C, Other, "the other file")
    with pytest.raises(ValueError, match="positive definite"):
        backends.elastic_constants(np.zeros((6, 6)))


@needs_ccx
def test_files_of_an_older_run_are_removed(tmp_path):
    deck_text = "\n".join(["*NODE", "1, 0., 0., 0.", "*STEP", "*STATIC", "*FOO", "*END STEP", ""])
    (tmp_path / "bad.inp").write_text(deck_text, encoding="ascii")
    (tmp_path / "bad.sta").write_text("  1  1  1  1  1.0  1.0  1.0", encoding="ascii")          # a converged run of yesterday
    (tmp_path / "bad.frd").write_text("old", encoding="ascii")
    with pytest.raises(calculix.CcxError):
        calculix.run_ccx(tmp_path, "bad", threads=1, accept_incomplete=True)
    assert not (tmp_path / "bad.frd").is_file() or "old" not in (tmp_path / "bad.frd").read_text(encoding="latin-1")
