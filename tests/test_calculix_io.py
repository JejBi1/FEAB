"""Deck export and result import of CalculiX (`feab.app.calculix_io`): the exported deck, run by ccx outside FEAB and read
back, gives the result of the FEAB solution of the same analysis; the reference points get their REF / ROT nodes in the
map and their history in the imported result."""
import json
import subprocess

import numpy as np
import pytest

from feab.app import Session
from feab.app.session import CommandError
from feab.backends import calculix
from tests.helpers import box_mesh

pytestmark = pytest.mark.slow
CCX = calculix.find_ccx()
needs_ccx = pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not found: set FEAB_CCX")


def session(tmp_path, sequence="Hold*1, Lift*1") -> Session:
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 20]])
    s.run("add_material", name="Steel", E=210000.0, nu=0.3)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh((10, 10, 20), (2, 2, 4))
    mesh.key = s._mesh_key()
    s._mesh = mesh
    s.run("add_analysis", name="NL", type="nonlinear_static", sequence=sequence)
    s.run("add_support", analysis="NL", kind="fixed", selection="F5")
    s.run("add_support", analysis="NL", kind="remote_support", selection="F6", ux=None, uy=None, uz=0.0)
    for case, lift in (("Hold", 0.0), ("Lift", 0.01)):
        s.run("add_load", analysis="NL", case=case, kind="remote_displacement", selection="F6", uz=lift)
        s.run("add_load", analysis="NL", case=case, kind="remote_force", selection="F6", F=[10.0, 0, 0], M=[0, 50.0, 0],
              behavior="rigid")
    return s


def test_export_writes_the_deck_and_the_map(tmp_path):
    s = session(tmp_path)
    out = s.run("export_calculix", analysis="NL", path=str(tmp_path / "deck" / "probe"))
    deck = tmp_path / "deck" / "probe.inp"
    assert out["deck"] == str(deck) and deck.is_file()
    mp = json.loads((tmp_path / "deck" / "probe.feabmap.json").read_text(encoding="utf-8"))
    n = len(s.cached_mesh().nodes)
    assert mp["nodes"] == n and [st["name"] for st in mp["steps"]] == ["Step 1: Hold x1", "Step 2: Lift x1"]
    rp = mp["reference_points"][0]
    assert rp["selection"] == "F6" and rp["ref_node"] == n + 1 and rp["rot_node"] == n + 2 and rp["held"] == ["uz"]
    txt = deck.read_text(encoding="ascii")
    assert txt.count("*STEP") == 2 and "*EQUATION" in txt
    with pytest.raises(CommandError, match="a CalculiX deck is written for"):
        s.run("add_analysis", name="M", type="modal")
        s.run("export_calculix", analysis="M", path=str(tmp_path / "m"))


@needs_ccx
def test_imported_external_run_equals_the_feab_solution(tmp_path):
    s = session(tmp_path)
    s.run("export_calculix", analysis="NL", path=str(tmp_path / "ext" / "job"))
    subprocess.run([str(CCX), "-i", "job"], cwd=tmp_path / "ext", check=True, capture_output=True, timeout=300)
    own = s.run("solve", analysis="NL")
    r0 = s.results("NL")
    U0, S0 = r0.U.copy(), r0.S.copy()
    out = s.run("import_calculix", analysis="NL", path=str(tmp_path / "ext" / "job.frd"))
    r = s.results("NL")
    assert out["frames"] == 2 and r.case_names == ["Step 1: Hold x1 (t = 1)", "Step 2: Lift x1 (t = 2)"]
    assert r.info["backend"] == "calculix (imported)"
    ov = s.run("result_overview", analysis="NL")                          # nobody checked the equilibrium: it is not "ok"
    assert all(b["imbalance"] is None and b["ok"] is None for b in ov["balance"]) and "not checked" in ov["warnings"][0]
    assert r.U == pytest.approx(U0, abs=1e-6 * np.abs(U0).max())
    assert r.S == pytest.approx(S0, abs=1e-5 * np.abs(S0).max())
    hist = next(iter(r.info["reference_history"].values()))
    assert [h["time"] for h in hist] == [1.0, 2.0] and hist[1]["U"][2] == pytest.approx(0.01)
    assert abs(hist[0]["U"][2]) < 1e-12 and "UR" in hist[0] and "RF" in hist[0]
    assert s.run("state", analysis="NL") == "up_to_date" and own["cases"]
    s.run("probe_point", analysis="NL", point=[5.0, 5.0, 20.0])          # the post-processing takes it


def test_import_refuses_another_mesh(tmp_path):
    s = session(tmp_path)
    frd = tmp_path / "x.frd"
    frd.write_text("    1C\n    2C                             1                                     1\n"
                   " -1         1 0.00000E+00 0.00000E+00 0.00000E+00\n -3\n", encoding="ascii")
    with pytest.raises(CommandError, match="not the deck of this mesh"):
        s.run("import_calculix", analysis="NL", path=str(frd))
