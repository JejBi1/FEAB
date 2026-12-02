"""Nastran export and comparison of SHELL models (feab_nastran/shell.py): the bulk data file read back by pyNastran (grids
with local axes, CTRIA6 connectivity, PSHELL / PCOMP with MAT8 and the material axis, offsets, SPC components 1-6,
FORCE and MOMENT = the FEAB load vector) and the comparison of an OP2 that holds the values in the CD axes of the grids.
No solver runs here: MYSTRAN has no CTRIA6 and the own results are made up (the comparison is what is tested)."""
import math
import types

import numpy as np
import pytest

from feab.app import CommandError
import feab_nastran as nastran
from feab_nastran.comparison import shell_reactions
from tests.test_shell import session

pytest.importorskip("pyNastran")
ANG = math.radians(30.0)


def strip(tmp_path, layup=False):
    """Two strips 200 x 10 (the second at y 20 ... 30), rotated by 30 degrees about z: the first plain (t 2, offset 0.5),
    the second a layup [0 / 45 / 90] (or plain); held at the root by a symmetry plane + a roller along the normal + a
    corner roller (local node axes), a tip force and a tip moment."""
    s = session(tmp_path, [(0, 0, 0, 200, 10), (0, 20, 0, 200, 10)], 2.0, 10.0)
    c, sn = math.cos(ANG), math.sin(ANG)
    m = s._mesh_for()
    m.nodes[:] = m.nodes @ np.array([[c, -sn, 0], [sn, c, 0], [0, 0, 1]]).T
    ex, ey = [c, sn, 0.0], [-sn, c, 0.0]
    parts = s.run("mesh")["parts"]
    s.run("set_shell_thickness", part=parts[0], thickness=2.0, offset=0.5)
    if layup:
        s.run("add_material", name="CFRP", model="orthotropic", E=130000.0, E2=9000.0, E3=9000.0, nu=0.3, nu13=0.3,
              nu23=0.4, G12=5000.0, G13=5000.0, G23=3200.0, rho=1.6e-9)
        s.run("set_shell_layup", part=parts[1], reference=ex,
              plies=[{"material": "CFRP", "thickness": 0.25, "angle": a} for a in (0.0, 45.0, 90.0)])
    s.run("add_selection", name="Root", plane={"point": [0, 0, 0], "normal": ex, "tol": 1e-6})
    s.run("add_selection", name="Tip", plane={"point": [200 * c, 200 * sn, 0], "normal": ex, "tol": 1e-6})
    s.run("add_selection", name="Corner", plane={"point": [0, 0, 0], "normal": ex, "tol": 1e-6},
          box={"lo": [-1e-6, -1e-6, -1.0], "hi": [1e-6, 1e-6, 1.0]})
    s.run("add_analysis", name="A", type="shell_static")
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="symmetry")
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="roller", direction=[0, 0, 1])
    s.run("add_support", analysis="A", kind="shell_support", selection="Corner", type="roller", direction=ey)
    s.run("add_load", analysis="A", case="F", kind="shell_force", selection="Tip", F=[0, 0, -10])
    s.run("add_load", analysis="A", case="M", kind="shell_moment", selection="Tip", M=[0, 50.0, 0])
    s.run("add_analysis", name="Modes", type="shell_modal", modes=4)
    s.run("add_support", analysis="Modes", kind="shell_support", selection="Root", type="fixed")
    return s, s._discrete(s.project.analysis("A"))


def test_shell_bdf_round_trip(tmp_path):
    from pyNastran.bdf.bdf import read_bdf
    s, dm = strip(tmp_path, layup=True)
    info = s.run("export_bdf", analysis="A", path=str(tmp_path / "s.bdf"))
    assert info["element"] == "CTRIA6" and info["local_axes_grids"] > 0
    txt = (tmp_path / "s.bdf").read_text(encoding="ascii")
    assert all(len(ln) <= 80 for ln in txt.splitlines()) and "AUTOSPC" in txt
    b = read_bdf(str(tmp_path / "s.bdf"), debug=None)
    n, tris = len(dm.nodes), dm.arrays["shell_tris"]
    assert np.abs(np.array([b.nodes[i + 1].xyz for i in range(n)]) - dm.nodes).max() < 1e-9 * 200
    conn = np.array([b.elements[e + 1].node_ids for e in range(len(tris))]) - 1
    assert np.array_equal(conn, tris) and {el.type for el in b.elements.values()} == {"CTRIA6"}
    # local axes: the CD system of a grid = the FEAB node frame (columns = local axes)
    T = dm.arrays["shell_frames"]
    local = ~np.isclose(T, np.eye(3), atol=1e-12).all(axis=(1, 2))
    for i in np.nonzero(local)[0]:
        beta = b.coords[b.nodes[i + 1].cd].beta()                    # rows = the unit axes in basic
        assert np.abs(beta.T - T[i]).max() < 1e-9
    assert all(b.nodes[i + 1].cd == 0 for i in np.nonzero(~local)[0])
    # sections: the plain part with its offset, the layup with MAT8 plies and the material axis e1
    lay = dm.info["layups"][0]
    for e in range(len(tris)):
        el = b.elements[e + 1]
        prop = b.properties[el.pid]
        if dm.arrays["shell_layup"][e] >= 0:
            assert prop.type == "PCOMP" and np.allclose(prop.thicknesses, [0.25] * 3) and np.allclose(prop.thetas, [0, 45, 90])
            assert np.allclose(b.coords[el.theta_mcid].beta()[0], lay["e1"], atol=1e-9) and not el.zoffset
            m8 = b.materials[prop.mids[0]]
            assert (m8.type, m8.e11, m8.e22, m8.nu12, m8.g12, m8.g1z, m8.g2z) == ("MAT8", 130000.0, 9000.0, 0.3, 5000.0, 5000.0, 3200.0)
        else:
            assert prop.type == "PSHELL" and prop.t == 2.0 and el.zoffset == pytest.approx(-1.0)
            assert b.materials[prop.mid1].e == 210000.0 and prop.mid2 == prop.mid3 == prop.mid1
    # supports in the CD axes and the loads (global) = the FEAB model
    fixed = np.zeros(6 * n, bool)
    for card in b.spcs[1]:
        for g in card.node_ids:
            for comp in card.components:
                fixed[6 * (g - 1) + int(comp) - 1] = True
    assert np.array_equal(fixed, dm.fixed)
    for k, case in enumerate(info["cases"]):
        f = np.zeros((n, 6))
        for card in b.loads.get(case["load_sid"], []):
            sl = slice(0, 3) if card.type == "FORCE" else slice(3, 6)
            f[card.node - 1, sl] += card.mag * np.asarray(card.xyz)
        assert np.abs(f.ravel() - dm.F[:, k]).max() <= 1e-9 * np.abs(dm.F).max(), case["name"]
    r = s.run("export_bdf", analysis="Modes", path=str(tmp_path / "m.bdf"))
    assert r["sol"] == 103 and r["modes"] == 4
    with pytest.raises(CommandError, match="MYSTRAN has no CTRIA6"):
        s.run("compare_op2", analysis="A")


def write_shell_op2(path, dm, U, R, M, shapes=None, freqs=None, with_cd=True):
    """An OP2 of the strip: GRID geometry (CD of the export when `with_cd`), displacements U, SPC forces R and moments M
    (n, 3, nc) in basic axes written in the local axes of the grids (as Nastran does), modes alike."""
    from pyNastran.op2.op2_geom import OP2Geom
    from pyNastran.op2.tables.lama_eigenvalues.lama_objects import RealEigenvalues
    from pyNastran.op2.tables.oqg_constraintForces.oqg_spc_forces import RealSPCForcesArray
    from pyNastran.op2.tables.oug.oug_displacements import RealDisplacementArray
    from pyNastran.op2.tables.oug.oug_eigenvectors import RealEigenvectorArray
    n = len(dm.nodes)
    T = dm.arrays["shell_frames"]
    local = ~np.isclose(T, np.eye(3), atol=1e-12).all(axis=(1, 2))
    to_local = lambda A: np.where(local[:, None, None], np.einsum("nji,nj...->ni...", T, A), A)   # noqa: E731
    op = OP2Geom(debug=False)
    for i in range(n):
        if local[i] and with_cd:
            op.add_cord2r(100 + i, [0, 0, 0], T[i][:, 2], T[i][:, 0])
        op.add_grid(i + 1, dm.nodes[i], cd=(100 + i) if (local[i] and with_cd) else 0)
    ng = np.column_stack([np.arange(1, n + 1), np.ones(n, int)])
    if shapes is None:
        for k in range(U.shape[2]):
            d = np.zeros((1, n, 6), np.float32)
            d[0, :, :3] = to_local(U)[:, :, k]
            op.displacements[k + 1] = RealDisplacementArray.add_static_case("OUGV1", ng, d, k + 1, is_sort1=True)
            f = np.zeros((1, n, 6), np.float32)
            f[0, :, :3], f[0, :, 3:] = to_local(R)[:, :, k], to_local(M)[:, :, k]
            op.spc_forces[k + 1] = RealSPCForcesArray.add_static_case("OQG1", ng, f, k + 1, is_sort1=True)
    else:
        k = shapes.shape[2]
        d = np.zeros((k, n, 6), np.float32)
        d[:, :, :3] = np.moveaxis(to_local(shapes), -1, 0)
        lam = (2 * np.pi * freqs) ** 2
        op.eigenvectors[1] = RealEigenvectorArray.add_modal_case("OUGV1", ng, d, 1, np.arange(1, k + 1), lam, freqs, is_sort1=True)
        ev = RealEigenvalues("FEAB", "LAMA", k)
        for j in range(k):
            ev.add_f06_line([j + 1, j + 1, lam[j], 2 * np.pi * freqs[j], freqs[j], 1.0, lam[j]], j)
        op.eigenvalues["FEAB"] = ev
    op.write_op2(str(path), nastran_format="nx")
    return path


def test_shell_comparison_in_the_axes_of_the_grids(tmp_path):
    _, dm = strip(tmp_path)
    n, nc = len(dm.nodes), len(dm.case_names)
    rng = np.random.default_rng(1)
    U = rng.normal(size=(n, 3, nc))
    held = dm.fixed.reshape(n, 6).any(axis=1)
    R = np.where(held[:, None, None], rng.normal(size=(n, 3, nc)), 0.0)
    M = np.where(held[:, None, None], rng.normal(size=(n, 3, nc)), 0.0)
    own = types.SimpleNamespace(case_names=list(dm.case_names), U=U,
                                reactions={c: shell_reactions(dm, R[:, :, k], M[:, :, k]) for k, c in enumerate(dm.case_names)})
    op = nastran.read_op2(write_shell_op2(tmp_path / "s.op2", dm, U, R, M))
    out = nastran.compare(dm, own, "static", op)
    assert out["agrees"] and out["worst"]["U"] < 1e-6 and out["worst"]["reactions"] < 1e-6, out["worst"]
    assert all(c["reaction_moments_informative"] < 1e-6 for c in out["cases"].values())
    bad = nastran.compare(dm, own, "static", nastran.read_op2(write_shell_op2(tmp_path / "b.op2", dm, U, R, M, with_cd=False)))
    assert not bad["agrees"]                                 # local values read as basic: the rotation is what matters
    # modes: the same shapes in the local axes, paired by the MAC
    k = 4
    shapes = rng.normal(size=(n, 3, k))
    f = np.array([10.0, 20.0, 35.0, 50.0])
    own_m = types.SimpleNamespace(frequencies=f, shapes=shapes, rigid=np.zeros(k, bool))
    m = nastran.compare(dm, own_m, "modal", nastran.read_op2(write_shell_op2(tmp_path / "m.op2", dm, None, None, None, shapes, f)))
    assert m["agrees"] and m["worst"]["mac"] > 0.999999


def test_mixed_model_deck(tmp_path):
    """A plate on a block (tests/test_shell_mixed.py): CTRIA6 for the plate, CTETRA after it for the block, the joint
    grids shared."""
    from pyNastran.bdf.bdf import read_bdf
    from tests.test_shell_mixed import model
    s, _, _ = model(tmp_path)
    s.run("add_analysis", name="A", type="shell_static")
    s.run("add_support", analysis="A", kind="shell_support", selection="Bottom", type="fixed")
    s.run("add_load", analysis="A", case="G", kind="shell_acceleration", a=[0, 0, -9810.0])
    info = s.run("export_bdf", analysis="A", path=str(tmp_path / "x.bdf"))
    dm = s._discrete(s.project.analysis("A"))
    b = read_bdf(str(tmp_path / "x.bdf"), debug=None)
    m = len(dm.arrays["shell_tris"])
    types = [b.elements[e].type for e in sorted(b.elements)]
    assert types == ["CTRIA6"] * m + ["CTETRA"] * len(dm.tets) and info["solids"][0]["elements"] == len(dm.tets)
    conn = np.array([b.elements[m + e + 1].node_ids for e in range(len(dm.tets))]) - 1
    assert np.array_equal(conn, dm.tets)
    shell_grids = {g for e in range(m) for g in b.elements[e + 1].node_ids}
    assert len(shell_grids & set(conn.ravel() + 1)) == 17                # the joint (size 2.5)
    assert {b.properties[b.elements[m + 1].pid].type, b.properties[b.elements[1].pid].type} == {"PSOLID", "PSHELL"}


def test_mixed_model_with_beams_deck(tmp_path):
    """Frame members in the shell deck: two CBAR per B32R element on its grids (a curved member as chords), PBAR with the
    FEAB section values, CROD + PROD for a truss member, an MPC tie (components 1-3) for a released end."""
    from pyNastran.bdf.bdf import read_bdf
    from tests.test_shell_beams import session
    s = session(tmp_path, "occ.addRectangle(0, 0, 0, 50, 10)", 2.5, 2.0)
    s.run("set_frame", nodes=[{"name": "J", "xyz": [50, 5, 0]}, {"name": "M", "xyz": [75, 5, 0]},
                              {"name": "T", "xyz": [100, 5, 0]}, {"name": "U", "xyz": [75, 5, 25]}],
          sections=[{"name": "S", "material": "Steel", "shape": "rhs", "dims": {"h": 12.0, "b": 8.0, "t": 1.0}},
                    {"name": "R", "material": "Steel", "shape": "circle", "dims": {"d": 4.0}}],
          members=[{"name": "a", "start": "J", "end": "M", "section": "S", "release_start": ["T", "My", "Mz"]},
                   {"name": "b", "start": "M", "end": "T", "section": "S", "through": [87.5, 5, 6.0]},
                   {"name": "c", "start": "U", "end": "T", "section": "R", "kind": "truss"}])
    s.run("add_analysis", name="A", type="shell_static", beams=1)
    s.run("add_support", analysis="A", kind="shell_support", selection="Root", type="fixed")
    s.run("add_support", analysis="A", kind="frame_support", node="U")
    s.run("add_load", analysis="A", case="F", kind="node_load", node="T", force=[0, 0, -10.0])
    info = s.run("export_bdf", analysis="A", path=str(tmp_path / "b.bdf"))
    dm = s._discrete(s.project.analysis("A"))
    b = read_bdf(str(tmp_path / "b.bdf"), debug=None)
    els = dm.arrays["beam_elements"]
    bars = [e for e in b.elements.values() if e.type == "CBAR"]
    rods = [e for e in b.elements.values() if e.type == "CROD"]
    assert len(bars) == 2 * len(els) == info["beams"]["cbar"] and len(rods) == 1
    pairs = {tuple(e.node_ids) for e in bars}
    assert all((int(r[0]) + 1, int(r[1]) + 1) in pairs and (int(r[1]) + 1, int(r[2]) + 1) in pairs for r in els)
    members = dm.info["beams"]["members"]
    p = b.properties[bars[0].pid]
    assert p.type == "PBAR" and abs(p.A / members[0]["A"] - 1) < 1e-9 and abs(p.i1 / members[0]["Iz"] - 1) < 1e-9 \
        and abs(p.i2 / members[0]["Iy"] - 1) < 1e-9 and abs(p.j / members[0]["J"] - 1) < 1e-9     # large field: 10 digits
    assert abs(p.k1 * p.A / members[0]["Asy"] - 1) < 1e-9 and abs(p.k2 * p.A / members[0]["Asz"] - 1) < 1e-9
    assert abs(b.properties[rods[0].pid].A / (math.pi * 4.0) - 1) < 1e-9
    assert not b.mpcs and str(bars[0].pa) == "456" and not bars[0].pb       # own solver (default): pin flags of the end
    s.run("add_analysis", name="C", type="shell_static", beams=1, solver="calculix")   # CalculiX model: a tie node + MPC
    s.run("add_support", analysis="C", kind="shell_support", selection="Root", type="fixed")
    s.run("add_support", analysis="C", kind="frame_support", node="U")
    s.run("add_load", analysis="C", case="F", kind="node_load", node="T", force=[0, 0, -10.0])
    s.run("export_bdf", analysis="C", path=str(tmp_path / "c.bdf"))
    dmc = s._discrete(s.project.analysis("C"))
    bc = read_bdf(str(tmp_path / "c.bdf"), debug=None)
    mpcs = [m for v in bc.mpcs.values() for m in v]
    a, f = (int(v) + 1 for v in dmc.arrays["beam_ties"][0])
    assert len(mpcs) == 3 and {(m.nodes[0], m.nodes[1]) for m in mpcs} == {(a, f)}
    assert "MPC = 2" in (tmp_path / "c.bdf").read_text()
    from feab.analytic.frame import arc
    cen, r = arc([75, 5, 0], [87.5, 5, 6.0], [100, 5, 0])[:2]      # the curved member: chords between its arc nodes
    assert np.allclose(np.linalg.norm(dm.nodes[members[1]["nodes"]] - cen, axis=1), r)
    v = np.array(bars[0].x)
    assert abs(np.linalg.norm(v) - 1) < 1e-12 and abs(v @ (dm.nodes[els[0][2]] - dm.nodes[els[0][0]])) < 1e-9   # y normal to x
