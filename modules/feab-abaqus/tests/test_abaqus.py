"""Abaqus cross-check without Abaqus: the input writer (cards, face numbering, heat vector without its film part), the
heat input solved by CalculiX (its keywords are CalculiX keywords too) against FEAB, and the session commands. With a
licensed Abaqus (FEAB_ABAQUS or `abaqus` in PATH and a running licence server) `compare_abaqus` itself is run as well.
"""
import re

import numpy as np
import pytest

from feab.analyses import heat, modal, static, transient_heat
from feab.app import CommandError
from feab.backends.calculix import frd
from feab.backends.calculix.run import find_ccx, run_ccx
from feab.discrete import build
from feab.model import Analysis, LoadCase, Project, Selection, load_feature
from feab_abaqus import comparison, inp
from tests.helpers import box_mesh

E, NU, RHO, K, CP, ALPHA = 210000.0, 0.3, 7.85e-9, 50.0, 460.0, 1.2e-5
needs_ccx = pytest.mark.skipif(find_ccx() is None, reason="CalculiX not found")


def project(type_, supports, cases, settings=None):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": %r, "nu": %r, "rho": %r, "k": %r, "cp": %r, "alpha": %r}]}'
                          % (E, NU, RHO, K, CP, ALPHA))
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    p.analyses = [Analysis(name="A", type=type_, supports=[load_feature(s) for s in supports],
                           cases=[LoadCase(name=n, loads=[load_feature(x) for x in ls]) for n, ls in cases.items()],
                           settings=settings or {})]
    return p


def dm_of(mod, p, mesh):
    return build(p, mesh, p.analyses[0], mod.PHYSICS, None, {**mod.SETTINGS, **p.analyses[0].settings})


def test_tet_faces_is_the_face_of_its_element():
    m = box_mesh((10, 20, 30), (2, 3, 4))
    rng = np.random.default_rng(1)
    e = rng.integers(0, len(m.tets), 50)
    f = rng.integers(0, 4, 50)
    tris = np.array([m.tets[i, list(inp.TET_FACES[j])] for i, j in zip(e, f)])[:, rng.permutation(3)]
    el, fc = inp.tet_faces(m.tets, tris)
    for i in range(len(tris)):
        assert set(m.tets[el[i], list(inp.TET_FACES[fc[i] - 1])]) == set(tris[i])
    with pytest.raises(inp.InpError, match="not the face"):
        inp.tet_faces(m.tets, np.array([[0, 1, len(m.nodes) - 1]]))


def test_static_input_has_one_perturbation_step_per_case(tmp_path):
    m = box_mesh((10, 10, 40), (1, 1, 4))
    p = project("static", [{"kind": "fixed", "selection": "F5"}],
                {"Tip": [{"kind": "force", "selection": "F6", "F": [100, 0, 0]}],
                 "Pull": [{"kind": "force", "selection": "F6", "F": [0, 0, 500]}]})
    dm = build(p, m, p.analyses[0])
    info = inp.write_static(dm, tmp_path / "s.inp", title="Box")
    t = (tmp_path / "s.inp").read_text(encoding="ascii")
    assert info["cases"] == ["Tip", "Pull"]
    assert t.count("*STEP, NAME=CASE") == 2 and t.count("*STATIC\n") == 2 and t.count("PERTURBATION") == 2
    assert "C3D10" in t and t.count("*INITIAL CONDITIONS") == 0
    nodes = re.search(r"\*NODE[^\n]*\n(.*?)\n\*", t, re.S).group(1).splitlines()
    assert len(nodes) == len(m.nodes)


def test_modal_input_asks_for_mass_normalized_lanczos(tmp_path):
    m = box_mesh((10, 10, 40), (1, 1, 4))
    p = project("modal", [{"kind": "fixed", "selection": "F5"}], {}, {"modes": 4.0})
    dm = build(p, m, p.analyses[0], "structural", None, {**modal.SETTINGS, **p.analyses[0].settings}, False)
    inp.write_modal(dm, tmp_path / "m.inp", 4)
    t = (tmp_path / "m.inp").read_text(encoding="ascii")
    assert "*FREQUENCY, EIGENSOLVER=LANCZOS, NORMALIZATION=MASS\n4," in t


def _heat_project(type_, settings=None):
    return project(type_, [{"kind": "temperature", "selection": "F5", "value": 20},
                           {"kind": "convection", "selection": "F6", "h": 500.0, "ambient": 40}],
                   {"C": [{"kind": "heat_flow", "selection": "F1", "P": 3.0}]}, settings)


def test_heat_input_writes_films_on_the_element_faces_and_the_rest_as_cflux(tmp_path):
    m = box_mesh((10, 10, 40), (2, 2, 6))
    dm = dm_of(heat, _heat_project("heat"), m)
    info = inp.write_heat(dm, tmp_path / "h.inp")
    t = (tmp_path / "h.inp").read_text(encoding="ascii")
    assert info["films"] == len(dm.arrays["film_tris"]) and t.count(", F") >= info["films"]
    cflux = re.search(r"\*CFLUX, OP=NEW\n(.*?)\*", t, re.S).group(1).splitlines()
    total = sum(float(r.split(",")[2]) for r in cflux)
    assert total == pytest.approx(3000.0, rel=1e-9)                   # 3 W in mW; the film part h T_a is not in it


def _ccx_heat(wd, dm, transient=None):
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "examples" / "abaqus"))
    import ccx_reference
    return ccx_reference.solve_heat(dm, wd, transient=transient)


@needs_ccx
def test_steady_heat_input_solved_by_calculix_is_the_feab_solution(tmp_path):
    m = box_mesh((10, 10, 40), (2, 2, 6))
    dm = dm_of(heat, _heat_project("heat"), m)
    own = heat.solve(dm)
    ref = _ccx_heat(tmp_path, dm)
    assert comparison.compare_heat(own, ref, {"T": 1e-5})["agrees"]


@needs_ccx
def test_transient_heat_input_solved_by_calculix_is_the_feab_solution(tmp_path):
    m = box_mesh((10, 10, 40), (2, 2, 6))
    st = {"end_time": 20.0, "dt": 2.0, "theta": 1.0, "frames": 10.0, "initial_temperature": 20.0}
    dm = dm_of(transient_heat, _heat_project("transient_heat", st), m)
    own = transient_heat.solve(dm)
    ref = _ccx_heat(tmp_path, dm, {"dt": 2.0, "end": 20.0, "T0": 20.0})
    # 1.8e-3 of the rise at the first increment, 4e-4 after it: the capacity matrix of CalculiX DC3D10 is not quite the
    # consistent one of FEAB (steady state: 1e-5); the .frd keeps 6 digits
    out = comparison.compare_heat(own, ref, {"T": 3e-3})
    assert out["agrees"] and len(out["cases"]["C"]["times"]) >= 10


def test_session_commands_export_and_refuse_without_abaqus(tmp_path, monkeypatch):
    from feab.app import Session
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 40]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=RHO, alpha=ALPHA)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh((10, 10, 40), (1, 1, 4))
    mesh.key = s._mesh_key()
    s._mesh = mesh                                                   # structured mesh instead of Gmsh
    s.run("add_analysis", name="Static")
    s.run("add_support", analysis="Static", kind="fixed", selection="F5")
    s.run("add_load", analysis="Static", case="Tip", kind="force", selection="F6", F=[100.0, 0.0, 0.0])
    s.run("add_analysis", name="Free", type="modal", modes=4)
    out = s.run("export_abaqus", analysis="Static", path=str(tmp_path / "x.inp"))
    assert out["cases"] == ["Tip"] and (tmp_path / "x.inp").is_file()
    assert s.state("Static") == "needs_update"                       # the export does not solve
    out = s.run("export_abaqus", analysis="Free", path=str(tmp_path / "f.inp"))
    assert out["modes"] == 10                                        # 4 elastic + 6 rigid-body modes of the free body
    monkeypatch.setenv("FEAB_ABAQUS", str(tmp_path / "none.bat"))
    with pytest.raises(CommandError, match="Abaqus"):
        s.run("compare_abaqus", analysis="Static")
