"""Frame analyses through the session (no mesh, cache keys, save / open) and the Sturm-proved completeness of the
sparse eigen path for repeated frequencies and buckling loads."""
import json
import math

import numpy as np
import pytest

from feab.analyses import frame_buckling, frame_modal
from feab.analytic import profiles
from feab.app import Session
from feab.model import Project
from tests.helpers import FRAME_E as E, frame_project, frame_solve


def column():
    """Vertical CHS column: a round section, so every bending frequency and buckling load is a repeated pair."""
    mem = {"name": "c", "start": "A", "end": "B", "section": "CHS"}
    return frame_project({"A": [0, 0, 0], "B": [0, 0, 3000.0]}, {"CHS": {"profile": "CHS 60.3x4"}}, [mem])


def test_sparse_modal_finds_both_modes_of_every_repeated_pair(monkeypatch):
    p = column()
    d = frame_solve(p, "frame_modal", [{"node": "A"}], modes=9, segments=40)
    assert d.info["method"].startswith("dense")
    monkeypatch.setattr(frame_modal, "DENSE_LIMIT", 10)
    s = frame_solve(p, "frame_modal", [{"node": "A"}], modes=9, segments=40)
    assert "Lanczos" in s.info["method"] and s.info["sturm"]["complete"]
    assert np.allclose(s.values, d.values, rtol=1e-8)
    f = s.values
    assert f[1] == pytest.approx(f[0], rel=1e-10) and f[3] == pytest.approx(f[2], rel=1e-10)     # the pairs
    assert s.info["sturm"]["negative_pivots"] >= len(f)


def test_sparse_buckling_finds_both_loads_of_every_repeated_pair(monkeypatch):
    p, sec, L = column(), profiles.get("CHS 60.3x4"), 3000.0
    sup = [{"node": "A", "fixed": ["ux", "uy", "uz", "rz"]}, {"node": "B", "fixed": ["ux", "uy"]}]
    P = {"P": [{"kind": "node_load", "node": "B", "force": [0, 0, -1000.0]}]}
    d = frame_solve(p, "frame_buckling", sup, P, modes=6, segments=40)
    monkeypatch.setattr(frame_buckling, "DENSE_LIMIT", 10)
    s = frame_solve(p, "frame_buckling", sup, P, modes=6, segments=40)
    assert "Lanczos" in s.info["method"] and s.info["sturm"]["complete"]
    assert np.allclose(s.values, d.values, rtol=1e-8)
    pe = math.pi ** 2 * E * sec.Iy / L ** 2 / 1000
    G, As = E / 2.6, sec.shear_area("z")
    eng = pe / (1 + pe * 1000 / (G * As))
    assert s.values[0] == pytest.approx(eng, rel=1e-4) and s.values[1] == pytest.approx(s.values[0], rel=1e-10)


def frame_session(tmp_path) -> Session:
    s = Session(workdir=tmp_path / "work")
    s.run("add_material", name="Steel", E=E, nu=0.3)
    s.run("set_frame", nodes=[{"name": "A", "xyz": [0, 0, 0]}, {"name": "B", "xyz": [0, 0, 3000.0]}],
          sections=[{"name": "CHS", "material": "Steel", "profile": "CHS 60.3x4"}],
          members=[{"name": "c", "start": "A", "end": "B", "section": "CHS"}])
    for name, typ, kw in (("Static", "frame_static", {}), ("Modes", "frame_modal", {"modes": 4}), ("Buckling", "frame_buckling", {})):
        s.run("add_analysis", name=name, type=typ, **kw)
        s.run("add_support", analysis=name, kind="frame_support", node="A")
    for name in ("Static", "Buckling"):
        s.run("add_load", analysis=name, case="P", kind="node_load", node="B", force=[0, 0, -1000.0])
    s.run("add_load", analysis="Static", case="Wind", kind="member_load", member="c", q=[0.1, 0, 0])
    return s


def test_frame_analyses_through_the_session(tmp_path):
    s = frame_session(tmp_path)
    sec = profiles.get("CHS 60.3x4")
    st = s.run("solve", analysis="Static")
    assert s._mesh is None                                             # no mesh was made
    assert st["cases"]["P"]["reactions"]["A"][2] == pytest.approx(1000.0, rel=1e-12)
    # vertical member: z of the section = global X, so q along X bends about y; a +z load = tension at -z at the root
    assert st["cases"]["Wind"]["members"]["c"]["My"]["value"] == pytest.approx(-0.1 * 3000.0 ** 2 / 2, rel=1e-12)
    md = s.run("solve", analysis="Modes")
    f1 = 1.8751 ** 2 / (2 * math.pi * 3000.0 ** 2) * math.sqrt(E * sec.Iy / (7.85e-9 * sec.A))
    assert md["modes"][0]["frequency_Hz"] == pytest.approx(f1, rel=5e-3)
    bk = s.run("solve", analysis="Buckling")
    assert bk["modes"][0]["load_factor"] == pytest.approx(math.pi ** 2 * E * sec.Iy / (2 * 3000.0) ** 2 / 1000, rel=2e-3)
    assert {s.run("state", analysis=a) for a in ("Static", "Modes", "Buckling")} == {"up_to_date"}
    # a change of the frame model makes them out of date
    s.run("set_frame", shear=False)
    assert s.run("state", analysis="Static") == "needs_update"
    s.run("solve", analysis="Static")
    p = tmp_path / "frame.feab.json"
    s.run("save", path=str(p))
    s2 = Session(workdir=tmp_path / "w2")
    s2.run("open", path=str(p))
    assert s2.project.frame == s.project.frame
    again, before = s2.run("solve", analysis="Static"), s.run("summary", analysis="Static")
    assert again["cases"] == before["cases"]
    assert s2.run("analysis_types")["types"]["frame_buckling"]["physics"] == "frame"


def test_frame_features_and_old_files():
    s = Session()
    kinds = s.run("feature_kinds", domain="load")
    assert {"node_load", "member_load", "member_temperature", "frame_acceleration"} <= set(kinds)
    assert kinds["node_load"]["x-physics"] == "frame"
    old = Project().to_json()
    d = json.loads(old)
    del d["frame"]                                                     # a file written before frames existed
    assert Project.from_json(json.dumps(d)).frame is None
    s.run("add_analysis", name="S", type="frame_static")
    with pytest.raises(Exception, match="no frame model"):
        s.run("solve", analysis="S")


@pytest.mark.parametrize("mod", [frame_modal, frame_buckling])
def test_a_pair_cut_by_the_mode_count_is_found_by_the_sturm_count(monkeypatch, mod):
    """Three modes asked: the third is half of a pair; the count at the bound (4) exceeds the modes found (3), the
    iteration is repeated with more vectors and the set is proved complete."""
    monkeypatch.setattr(mod, "DENSE_LIMIT", 10)
    if mod is frame_modal:
        r = frame_solve(column(), "frame_modal", [{"node": "A"}], modes=3, segments=40)
    else:
        sup = [{"node": "A", "fixed": ["ux", "uy", "uz", "rz"]}, {"node": "B", "fixed": ["ux", "uy"]}]
        r = frame_solve(column(), "frame_buckling", sup, {"P": [{"kind": "node_load", "node": "B", "force": [0, 0, -1000.0]}]},
                        modes=3, segments=40)
    a = r.info["attempts"]
    assert len(a) == 2 and a[0]["sturm_count"] == 4 > a[0]["found_below_bound"] and a[1]["found_below_bound"] == 4
    assert len(r.values) == 3 and r.values[1] == pytest.approx(r.values[0], rel=1e-10)
