"""Nastran cross-check: BDF writer (read back by pyNastran), the CTETRA node order, the OP2 reader and the comparison.

Without a Nastran solver the OP2 side is tested with OP2 files that pyNastran writes from known arrays (the FEAB results
themselves, renumbered, perturbed, with the modes swapped). With MYSTRAN (FEAB_MYSTRAN, tools/mystran, PATH) the
exported BDF is also solved (SOL 101, SOL 103) and its OP2 compared with FEAB; without it those tests are skipped.
"""
import sys

import numpy as np
import pytest

from feab.analyses import modal, static
from feab.app import CommandError, Session
import feab_nastran as nastran
from feab_nastran import bdf as bdfmod
from feab.discrete import build
from feab.kernel.elements import tet10_N
from feab.kernel.recovery import recover
from feab.model import Analysis, LoadCase, Project, Selection, load_feature
from tests.helpers import box_mesh

E, NU, RHO, ALPHA = 210000.0, 0.3, 7.85e-9, 1.2e-5
MYSTRAN = nastran.find_mystran()
needs_mystran = pytest.mark.skipif(MYSTRAN is None, reason="MYSTRAN not found: set FEAB_MYSTRAN")


def has_pynastran() -> bool:
    try:
        nastran.op2.pynastran()
        return True
    except nastran.PyNastranMissing:
        return False


needs_pynastran = pytest.mark.skipif(not has_pynastran(), reason="pyNastran not installed")


def project(supports, cases=None, kind="static", modes=6):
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


CASES = {"Tip": [{"kind": "force", "selection": "F6", "F": [100, -50, 0]}],
         "Pressure": [{"kind": "pressure", "selection": "F2", "value": 1.0}],
         "Gravity": [{"kind": "acceleration", "a": [0, 0, -9810]}]}


def cantilever(n=(2, 2, 10)):
    p = project([{"kind": "fixed", "selection": "F5"}], CASES)
    return static_dm(p, box_mesh((10, 10, 100), n))


# ------------------------------------------------------------------------------------------------ synthetic OP2
def write_op2(path, nodes, *, static_res=None, dm=None, modal_res=None, ids=None, perm=None, scale=None, df=0.0):
    """An OP2 written by pyNastran: GRID geometry (ids[i] for node i), the static results of `static_res` (SPC forces =
    the internal minus the external forces on the constrained DOFs), or the modes of `modal_res` (order `perm`, sign or
    scale `scale`, frequencies x (1 + df))."""
    from pyNastran.op2.op2_geom import OP2Geom
    n = len(nodes)
    ids = np.arange(1, n + 1) if ids is None else np.asarray(ids)
    order = np.argsort(ids)
    op = OP2Geom(debug=False)
    for i in order:
        op.add_grid(int(ids[i]), nodes[i])
    ng = np.column_stack([ids[order], np.ones(n, int)])
    if static_res is not None:
        U = static_res.U.reshape(3 * n, -1)
        _, Fint = recover(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, U, dm.arrays.get("alpha"), dm.arrays.get("dT"))
        R = np.where(dm.fixed[:, None], Fint - dm.F, 0.0).reshape(n, 3, -1)
        add_results(op, ng, static_res.U[order], R[order])
    if modal_res is not None:
        k = len(modal_res.frequencies)
        perm = np.arange(k) if perm is None else np.asarray(perm)
        sc = np.ones(k) if scale is None else np.asarray(scale, float)
        add_results(op, ng, shapes=(modal_res.shapes[:, :, perm] * sc)[order],
                    freqs=np.asarray(modal_res.frequencies, float)[perm] * (1 + df))
    op.write_op2(str(path), nastran_format="nx")
    return path


def add_results(op, ng, U=None, R=None, shapes=None, freqs=None):
    """Into the pyNastran OP2 model `op` (grids `ng`): the static displacements U (n, 3, nc) with the SPC forces R
    (n, 3 or 6, nc), or the modes `shapes` (n, 3, k) at `freqs` with their LAMA table."""
    from pyNastran.op2.tables.lama_eigenvalues.lama_objects import RealEigenvalues
    from pyNastran.op2.tables.oqg_constraintForces.oqg_spc_forces import RealSPCForcesArray
    from pyNastran.op2.tables.oug.oug_displacements import RealDisplacementArray
    from pyNastran.op2.tables.oug.oug_eigenvectors import RealEigenvectorArray
    n = len(ng)
    for k in range(0 if U is None else U.shape[2]):
        d, s = np.zeros((1, n, 6), np.float32), np.zeros((1, n, 6), np.float32)
        d[0, :, :3], s[0, :, :R.shape[1]] = U[:, :, k], R[:, :, k]
        op.displacements[k + 1] = RealDisplacementArray.add_static_case("OUGV1", ng, d, k + 1, is_sort1=True)
        op.spc_forces[k + 1] = RealSPCForcesArray.add_static_case("OQG1", ng, s, k + 1, is_sort1=True)
    if shapes is not None:
        k = shapes.shape[2]
        d = np.zeros((k, n, 6), np.float32)
        d[:, :, :3] = np.moveaxis(shapes, -1, 0)
        lam = (2 * np.pi * freqs) ** 2
        op.eigenvectors[1] = RealEigenvectorArray.add_modal_case("OUGV1", ng, d, 1, np.arange(1, k + 1), lam, freqs, is_sort1=True)
        ev = RealEigenvalues("FEAB", "LAMA", k)
        for j in range(k):
            ev.add_f06_line([j + 1, j + 1, lam[j], 2 * np.pi * freqs[j], freqs[j], 1.0, lam[j]], j)
        op.eigenvalues["FEAB"] = ev


# ------------------------------------------------------------------------------------------------ BDF writer
def test_real_fields_fit_and_carry_a_point():
    for v in (0.0, 1.0, -1.0, 210000.0, 7.85e-9, -1.234567890123e-150, 3.3e200, 1e-5):
        s = nastran.real16(v)
        assert len(s) <= 16 and "." in s
        assert float(s.replace("D", "E")) == pytest.approx(v, rel=1e-8)
    with pytest.raises(nastran.BdfError):
        nastran.real16(float("nan"))


def test_ctetra_order_is_the_tet10_order():
    """Nastran CTETRA: G1-G4 corners, G5..G10 on the edges 1-2, 2-3, 3-1, 1-4, 2-4, 3-4. In the natural coordinates of the
    FEAB element every Nastran node j has shape function 1 at its own point and 0 at the others."""
    corners = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
    pts = np.vstack([corners, [(corners[a] + corners[b]) / 2 for a, b in edges]])     # Nastran G1..G10
    order = np.array(bdfmod.CTETRA_ORDER)
    for j, x in enumerate(pts):
        N = tet10_N(*x)[order]                                       # FEAB local node order[j] -> Nastran G(j + 1)
        assert np.allclose(N, np.eye(10)[j], atol=1e-14), j
    # on a real mesh: mid-side nodes at the middle of the Nastran edges, positive volume
    m = box_mesh((10, 20, 30), (2, 2, 2))
    X = m.nodes[m.tets[:, order]]
    for j, (a, b) in enumerate(edges):
        assert np.allclose(X[:, 4 + j], (X[:, a] + X[:, b]) / 2, atol=1e-12)
    det = np.einsum("ij,ij->i", np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), X[:, 3] - X[:, 0])
    assert (det > 0).all()


@needs_pynastran
def test_bdf_round_trip_through_the_pynastran_reader(tmp_path):
    from pyNastran.bdf.bdf import read_bdf
    sup = [{"kind": "fixed", "selection": "F5"}, {"kind": "displacement", "selection": "F6", "uz": 0.01}]
    p = project(sup, {**CASES, "Hot": [{"kind": "uniform_temperature", "T": 120.0}], "Empty": []})
    dm = static_dm(p, box_mesh((10, 10, 40), (2, 2, 4)))
    info = nastran.write_bdf(dm, tmp_path / "m.bdf", "static", title="A")
    txt = (tmp_path / "m.bdf").read_text(encoding="ascii")
    assert all(len(ln) <= 80 for ln in txt.splitlines())
    b = read_bdf(str(tmp_path / "m.bdf"), debug=None)
    n = len(dm.nodes)
    assert sorted(b.nodes) == list(range(1, n + 1))
    xyz = np.array([b.nodes[i + 1].xyz for i in range(n)])
    assert np.abs(xyz - dm.nodes).max() <= 1e-9 * np.abs(dm.nodes).max()
    assert sorted(b.elements) == list(range(1, len(dm.tets) + 1))
    conn = np.array([b.elements[e + 1].node_ids for e in range(len(dm.tets))]) - 1
    assert np.array_equal(conn, dm.tets) and all(b.elements[e].type == "CTETRA" for e in b.elements)
    (mat,) = b.materials.values()
    assert mat.e == pytest.approx(E, rel=1e-12) and mat.nu == pytest.approx(NU, rel=1e-12)
    assert mat.rho == pytest.approx(RHO, rel=1e-9) and mat.a == pytest.approx(ALPHA, rel=1e-9) and mat.tref == 0.0
    # loads: the FORCE cards of every subcase = the FEAB consistent nodal forces
    for k, c in enumerate(info["cases"]):
        f = np.zeros((n, 3))
        for card in b.loads.get(c["load_sid"], []):
            f[card.node - 1] += card.mag * np.asarray(card.xyz)
        assert np.abs(f.ravel() - dm.F[:, k]).max() <= 1e-9 * max(np.abs(dm.F).max(), 1.0), c["name"]
        assert b.subcases[k + 1].get_parameter("LOAD")[0] == c["load_sid"]
        assert b.subcases[k + 1].get_parameter("TEMPERATURE(LOAD)")[0] == c["temp_sid"]
        temps = {}
        for card in b.loads.get(c["temp_sid"], []) + list(b.tempds.values()):
            if getattr(card, "sid", None) == c["temp_sid"] and hasattr(card, "temperatures"):
                temps.update(card.temperatures)
        dT = np.array([temps.get(i + 1, 0.0) for i in range(n)])
        assert np.allclose(dT, dm.arrays["dT"][:, k], rtol=1e-9, atol=0), c["name"]
    # supports: SPC1 (zero) + SPC (value), together exactly the fixed DOFs and their values
    fixed, val = np.zeros(3 * n, bool), np.zeros(3 * n)
    for card in b.spcs[1]:
        if card.type == "SPC1":
            for g in card.node_ids:
                for comp in card.components:
                    fixed[3 * (g - 1) + int(comp) - 1] = True
        else:
            for g, comp, d in zip(card.node_ids, card.components, card.enforced):
                fixed[3 * (g - 1) + int(comp) - 1] = True
                val[3 * (g - 1) + int(comp) - 1] = d
    assert np.array_equal(fixed, dm.fixed) and np.allclose(val, dm.g, rtol=1e-9, atol=0)
    assert info["prescribed_nonzero"] > 0 and info["thermal"]


@needs_pynastran
def test_modal_bdf_has_eigrl_and_consistent_mass(tmp_path):
    from pyNastran.bdf.bdf import read_bdf
    p = project([{"kind": "fixed", "selection": "F5"}], kind="modal")
    dm = modal_dm(p, box_mesh((10, 10, 40), (1, 1, 4)))
    nastran.write_bdf(dm, tmp_path / "m.bdf", "modal", modes=7)
    b = read_bdf(str(tmp_path / "m.bdf"), debug=None)
    (eig,) = b.methods.values()
    assert eig.type == "EIGRL" and eig.nd == 7 and eig.norm == "MASS"
    assert b.params["COUPMASS"].values[0] == 1 and b.sol == 103
    assert not b.loads


def test_user_text_cannot_start_a_card_or_a_command(tmp_path):
    evil = "Down\nBEGIN BULK\nGRID,99,,0.,0.,0.\n$x"
    p = project([{"kind": "fixed", "selection": "F5"}], {evil: [{"kind": "force", "selection": "F6", "F": [0, -1, 0]}]})
    dm = static_dm(p, box_mesh((1, 1, 4), (1, 1, 2)))
    nastran.write_bdf(dm, tmp_path / "x.bdf", title="T\nSOL 103\x00")
    lines = (tmp_path / "x.bdf").read_text(encoding="ascii").splitlines()
    assert sum(ln.strip() == "BEGIN BULK" for ln in lines) == 1
    assert not any(ln.startswith("GRID,") for ln in lines) and sum(ln.startswith("SOL ") for ln in lines) == 1
    assert nastran.text("a\nb$c") == "a b c" and len(nastran.text("x" * 200)) == 64


def test_the_case_control_lines_fit_in_72_columns(tmp_path):
    """Nastran reads columns 1-72 of a case control line: a long title or case name is cut to fit."""
    p = project([{"kind": "fixed", "selection": "F5"}], {"L" * 200: [{"kind": "force", "selection": "F6", "F": [0, -1, 0]}]})
    dm = static_dm(p, box_mesh((1, 1, 4), (1, 1, 2)))
    nastran.write_bdf(dm, tmp_path / "x.bdf", title="T" * 200)
    lines = (tmp_path / "x.bdf").read_text(encoding="ascii").splitlines()
    head = lines[:next(i for i, ln in enumerate(lines) if ln.strip() == "BEGIN BULK")]
    assert max(map(len, head)) <= 72
    assert any(ln == "  LABEL = " + "L" * 62 for ln in head) and any(ln == "TITLE = " + "T" * 64 for ln in head)


def test_bdf_refuses_what_it_cannot_express(tmp_path):
    dm = cantilever((1, 1, 2))
    dm.Ctab = dm.Ctab.copy()
    dm.Ctab[0, 0, 0] *= 1.1
    nastran.write_bdf(dm, tmp_path / "x.bdf")               # an anisotropic matrix: MAT9 (test_orthotropic.py)
    assert "MAT9*" in (tmp_path / "x.bdf").read_text()
    with pytest.raises(nastran.BdfError, match="unknown solution"):
        nastran.write_bdf(cantilever((1, 1, 2)), tmp_path / "x.bdf", "buckling")
    p = project([{"kind": "fixed", "selection": "F5"}],
                {"T": [{"kind": "remote_force", "selection": "F6", "F": [1.0, 0, 0], "behavior": "rigid"}]})
    dm = static_dm(p, box_mesh((10, 10, 100), (1, 1, 2)))
    dm.arrays["con_c"] = dm.arrays["con_c"].copy()
    dm.arrays["con_c"][0] = 0.1                              # an equation with an offset
    with pytest.raises(nastran.BdfError, match="offset"):
        nastran.write_bdf(dm, tmp_path / "x.bdf")


def test_export_works_without_pynastran(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "pyNastran", None)
    nastran.write_bdf(cantilever((1, 1, 2)), tmp_path / "x.bdf")
    with pytest.raises(nastran.PyNastranMissing, match="pip install pyNastran"):
        nastran.read_op2(tmp_path / "x.bdf")


# ------------------------------------------------------------------------------------------------ OP2 reader + comparison
@needs_pynastran
def test_static_comparison_same_mesh_by_ids_and_renumbered(tmp_path):
    dm = cantilever()
    own = static.solve(dm)
    n = len(dm.nodes)
    op = nastran.read_op2(write_op2(tmp_path / "a.op2", dm.nodes, static_res=own, dm=dm))
    r = nastran.compare(dm, own, "static", op)
    assert r["node_match"] == "ids" and r["agrees"], r["worst"]
    assert r["worst"]["U"] < 1e-6 and r["worst"]["reactions"] < 1e-6      # float32 of the OP2
    assert r["cases"]["Tip"]["reactions_nastran_N"]["F5"][0] == pytest.approx(-100.0, rel=1e-5)
    # a pre-processor that renumbered the grids: found by the coordinates
    ids = 1000 + np.random.default_rng(1).permutation(n) * 7
    op = nastran.read_op2(write_op2(tmp_path / "b.op2", dm.nodes, static_res=own, dm=dm, ids=ids))
    r = nastran.compare(dm, own, "static", op)
    assert r["node_match"] == "coordinates" and r["agrees"] and r["worst"]["U"] < 1e-6


@needs_pynastran
def test_static_comparison_finds_a_difference_and_another_mesh(tmp_path):
    dm = cantilever()
    own = static.solve(dm)
    bad = static.solve(dm)
    bad.U = bad.U * 1.001
    r = nastran.compare(dm, own, "static", nastran.read_op2(write_op2(tmp_path / "a.op2", dm.nodes, static_res=bad, dm=dm)))
    assert not r["agrees"] and r["worst"]["U"] == pytest.approx(1e-3, rel=1e-3)
    # another mesh of the same cantilever: only global quantities
    dm2 = cantilever((2, 2, 12))
    own2 = static.solve(dm2)
    op = nastran.read_op2(write_op2(tmp_path / "b.op2", dm2.nodes, static_res=own2, dm=dm2))
    assert nastran.compare(dm, own, "static", op)["agrees"]      # the grids are known: the displacements at them are compared
    # the file of the coarser mesh without its grid geometry: only global quantities
    op = nastran.read_op2(write_op2(tmp_path / "c.op2", dm.nodes, static_res=own, dm=dm))
    op.xyz = None
    r = nastran.compare(dm2, own2, "static", op)
    assert "limits" in r
    tip = r["cases"]["Tip"]
    assert tip["reaction_resultant_N"]["rel"] < 1e-6 and tip["max_U_mm"]["rel"] < 2e-2
    assert r["agrees"] is None and "no verdict" in r["limits"]   # equal resultants: the same loads, not the same model
    own2.reactions = {c: {k: [1.01 * x for x in v] for k, v in sup.items()} for c, sup in own2.reactions.items()}
    assert nastran.compare(dm2, own2, "static", op)["agrees"] is False


@needs_pynastran
def test_modal_comparison_pairs_the_modes_by_mac(tmp_path):
    p = project([{"kind": "fixed", "selection": "F5"}], kind="modal", modes=6)
    dm = modal_dm(p, box_mesh((10, 12, 100), (2, 2, 10)))
    own = modal.solve(dm)
    k = len(own.frequencies)
    perm = np.arange(k)
    perm[[0, 1]] = perm[[1, 0]]                                    # Nastran lists the first two in the other order
    scale = np.where(np.arange(k) % 2, -1.0, 2.0)                  # sign and normalization do not change the MAC
    op = nastran.read_op2(write_op2(tmp_path / "m.op2", dm.nodes, modal_res=own, perm=perm, scale=scale, df=2e-5))
    r = nastran.compare(dm, own, "modal", op)
    assert r["agrees"] and r["compared"] == 6 and r["node_match"] == "ids"
    assert [m["nastran_mode"] for m in r["modes"][:2]] == [2, 1]
    assert all(m["mac"] > 0.99999 and m["frequency_rel"] == pytest.approx(2e-5, rel=1e-2) for m in r["modes"])
    M = np.array(r["mac_matrix"])
    assert M.shape == (6, 6) and M[0, 1] > 0.99999 and M[0, 0] < 1e-3
    r = nastran.compare(dm, own, "modal", op, {"frequency": 1e-5})
    assert not r["agrees"]


@needs_pynastran
def test_modal_comparison_of_a_free_body_leaves_out_the_rigid_modes(tmp_path):
    p = project([], kind="modal", modes=4)
    dm = modal_dm(p, box_mesh((10, 12, 60), (1, 1, 6)))
    own = modal.solve(dm)
    assert own.rigid.sum() == 6
    op = nastran.read_op2(write_op2(tmp_path / "m.op2", dm.nodes, modal_res=own))
    r = nastran.compare(dm, own, "modal", op)
    assert r["agrees"] and r["compared"] == 4 and r["rigid_modes_feab"] == 6 and r["rigid_modes_nastran"] == 6


@needs_pynastran
def test_ctetra_corner_stresses_are_averaged_per_grid(tmp_path, monkeypatch):
    """CTETRA stress tables (centroid + 4 corners per element, pyNastran column order oxx oyy ozz txy tyz txz) through
    a stand-in of the pyNastran model: corner values averaged per grid, an OP2 without geometry matched by ids."""
    from types import SimpleNamespace as NS
    dm = cantilever((1, 1, 4))
    own = static.solve(dm)
    n, m, nc = len(dm.nodes), len(dm.tets), len(own.case_names)
    ng = np.column_stack([np.arange(1, n + 1), np.ones(n, int)])
    disp, spc, st = {}, {}, {}
    to_op2 = [0, 1, 2, 3, 5, 4]                                     # FEAB xx yy zz xy xz yz -> oxx oyy ozz txy tyz txz
    en = np.array([[e + 1, nid] for e in range(m) for nid in [0, *(dm.tets[e, :4] + 1)]])
    rng = np.random.default_rng(0)
    for k in range(nc):
        d = np.zeros((1, n, 6))
        d[0, :, :3] = own.U[:, :, k]
        disp[k + 1] = NS(node_gridtype=ng, data=d, label=f"L{k}", analysis_code=1)
        spc[k + 1] = NS(node_gridtype=ng, data=np.zeros((1, n, 6)))
        rows = []
        for e in range(m):
            rows.append(rng.normal(size=6))                           # the centroid row: not used for the grids
            rows += [own.S[g, to_op2, k] for g in dm.tets[e, :4]]
        data = np.zeros((1, len(en), 10))
        data[0, :, :6] = np.array(rows)
        st[k + 1] = NS(element_node=en, data=data)
    fake = NS(displacements=disp, spc_forces=spc, eigenvectors={}, op2_results=NS(stress=NS(ctetra_stress=st)))
    monkeypatch.setattr(nastran.op2, "_load", lambda path, mode: (fake, False))
    (tmp_path / "f.op2").write_bytes(b"")
    op = nastran.read_op2(tmp_path / "f.op2")
    assert op.labels == ["L0", "L1", "L2"] and op.xyz is None
    corners = np.unique(dm.tets[:, :4])
    assert np.allclose(op.stress_corner[corners], own.S[corners], rtol=0, atol=1e-9 * np.abs(own.S).max())
    assert np.isnan(op.stress_corner[np.setdiff1d(np.arange(n), corners)]).all()     # mid-side grids: no stress
    r = nastran.compare(dm, own, "static", op)
    assert r["node_match"].startswith("ids (no geometry")
    assert all(c["stress_informative"]["tensor"] < 1e-12 for c in r["cases"].values())
    assert "informative" in r["stress_note"]


@needs_pynastran
def test_reader_errors(tmp_path):
    with pytest.raises(nastran.Op2Error, match="no OP2"):
        nastran.read_op2(tmp_path / "missing.op2")
    dm = cantilever((1, 1, 2))
    own = static.solve(dm)
    op = nastran.read_op2(write_op2(tmp_path / "a.op2", dm.nodes, static_res=own, dm=dm))
    with pytest.raises(nastran.Op2Error, match="eigenvectors"):
        nastran.compare(dm, own, "modal", op)
    own.case_names = own.case_names[:2]
    with pytest.raises(nastran.Op2Error, match="no case 'Gravity'"):
        nastran.compare(dm, own, "static", op)
    dm.case_names = dm.case_names[:2]                          # a deck of two cases, an OP2 of three subcases
    with pytest.raises(nastran.Op2Error, match="subcase"):
        nastran.compare(dm, own, "static", op)


# ------------------------------------------------------------------------------------------------ session
def _session(tmp_path):
    s = Session(workdir=tmp_path / "w", in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 60]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=RHO, alpha=ALPHA)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh((10, 10, 60), (2, 2, 6))
    mesh.key = s._mesh_key()
    s._mesh = mesh                                                   # structured mesh instead of Gmsh
    s.run("add_analysis", name="Static")
    s.run("add_support", analysis="Static", kind="fixed", selection="F5")
    s.run("add_load", analysis="Static", case="Tip", kind="force", selection="F6", F=[0, -100, 0])
    s.run("add_analysis", name="Free", type="modal", modes=4)
    return s


def test_session_export_bdf(tmp_path):
    s = _session(tmp_path)
    r = s.run("export_bdf", analysis="Static", path=str(tmp_path / "out" / "static.bdf"))
    assert r["sol"] == 101 and (tmp_path / "out" / "static.bdf").is_file() and r["cases"][0]["name"] == "Tip"
    r = s.run("export_bdf", analysis="Free", path=str(tmp_path / "free.bdf"))
    assert r["sol"] == 103 and r["modes"] == 10                      # 4 elastic + 6 rigid-body modes of the free body
    assert s.state("Static") == "needs_update"                       # the export does not solve
    s.run("add_analysis", name="Heat", type="heat")
    with pytest.raises(CommandError, match="no Nastran export"):
        s.run("export_bdf", analysis="Heat", path=str(tmp_path / "h.bdf"))


@needs_pynastran
def test_session_compare_op2(tmp_path):
    s = _session(tmp_path)
    s.run("solve", analysis="Static")
    own = s.results("Static")
    dm = build(s.project, s._mesh, s.project.analysis("Static"))
    write_op2(tmp_path / "nx.op2", dm.nodes, static_res=own, dm=dm)
    r = s.run("compare_op2", analysis="Static", path=str(tmp_path / "nx.op2"))
    assert r["agrees"] and r["backend"] == "nastran" and r["type"] == "static"
    with pytest.raises(CommandError, match="no OP2"):
        s.run("compare_op2", analysis="Static", path=str(tmp_path / "none.op2"))


# ------------------------------------------------------------------------------------------------ MYSTRAN round trip
@needs_mystran
@needs_pynastran
def test_mystran_sol101_round_trip(tmp_path):
    dm = cantilever()
    own = static.solve(dm)
    nastran.write_bdf(dm, tmp_path / "s.bdf", "static")
    run = nastran.run_mystran(tmp_path / "s.bdf")
    r = nastran.compare(dm, own, "static", nastran.read_op2(run["op2"]))
    print("MYSTRAN SOL 101:", r["worst"], {k: c.get("stress_informative") for k, c in r["cases"].items()})
    assert r["node_match"].startswith("ids")
    assert r["worst"]["U"] < 1e-4 and r["worst"]["reactions"] < 1e-4


@needs_mystran
@needs_pynastran
def test_mystran_sol103_round_trip(tmp_path):
    p = project([{"kind": "fixed", "selection": "F5"}], kind="modal", modes=6)
    dm = modal_dm(p, box_mesh((10, 12, 100), (2, 2, 10)))
    own = modal.solve(dm)
    nastran.write_bdf(dm, tmp_path / "m.bdf", "modal", modes=6)
    run = nastran.run_mystran(tmp_path / "m.bdf")
    r = nastran.compare(dm, own, "modal", nastran.read_op2(run["op2"]))
    print("MYSTRAN SOL 103:", [(m["frequency_rel"], m.get("mac")) for m in r["modes"]])
    assert r["compared"] == 6 and r["worst"]["frequency"] < 1e-3 and r["worst"]["mac"] > 0.99


# ------------------------------------------------------------------------------------------------ outside the mesh
def _extras_model(kind="static"):
    """Cantilever with a rigid point mass on the tip face (RBE2-like: extra GRID, MPC, mass modes), an elastic support on
    a side face (18 x 18 face springs as mode springs) and gravity (inertia of the point mass on its GRID)."""
    cases = {"T": [{"kind": "force", "selection": "F6", "F": [100.0, 0, 50.0]}], "G": [{"kind": "acceleration", "a": [0, 0, -9810.0]}]}
    p = project([{"kind": "fixed", "selection": "F5"}, {"kind": "elastic_support", "selection": "F2", "k_normal": 50.0,
                                                         "k_tangential": 5.0}], cases if kind == "static" else None, kind)
    p.analyses[0].connections = [load_feature({"kind": "point_mass", "selection": "F6", "mass": 2e-3, "point": [5, 5, 120],
                                               "behavior": "rigid"}, "A", "connection")]
    mesh = box_mesh((10, 10, 100), (2, 2, 10))
    return static_dm(p, mesh) if kind == "static" else modal_dm(p, mesh)


@needs_pynastran
def test_parts_outside_the_mesh_are_written_as_mpc_springs_and_masses(tmp_path):
    from pyNastran.bdf.bdf import read_bdf
    dm = _extras_model()
    info = nastran.write_bdf(dm, tmp_path / "x.bdf", "static")["outside_mesh"]
    n = len(dm.nodes)
    assert info["extra_grids"] == 1 and info["mode_springs"] > 0 and info["inertia_cards"] == 1
    model = read_bdf(str(tmp_path / "x.bdf"), xref=False, debug=None)
    assert len(model.mpcs[2]) == info["mpc"] and len(model.masses) == 0       # statics: no mass cards
    assert sum(1 for e in model.elements.values() if e.type == "CELAS2") == info["mode_springs"]
    g = model.nodes[n + 1]                                                    # the reference point of the point mass
    assert np.allclose(g.xyz, [5, 5, 120]) and model.nodes[n + 2].ps == "123456"
    m = _extras_model("modal")
    mi = nastran.write_bdf(m, tmp_path / "m.bdf", "modal", modes=4)["outside_mesh"]
    assert mi["mode_masses"] > 0 and mi["inertia_cards"] == 0


@needs_mystran
@needs_pynastran
def test_mystran_round_trip_of_the_parts_outside_the_mesh(tmp_path):
    dm = _extras_model()
    own = static.solve(dm)
    nastran.write_bdf(dm, tmp_path / "s.bdf", "static")
    r = nastran.compare(dm, own, "static", nastran.read_op2(nastran.run_mystran(tmp_path / "s.bdf")["op2"]))
    assert r["worst"]["U"] < 1e-6 and r["worst"]["reactions"] < 1e-6         # measured 4e-8 and 6e-9
    dm = _extras_model("modal")
    own = modal.solve(dm)
    nastran.write_bdf(dm, tmp_path / "m.bdf", "modal", modes=6)
    r = nastran.compare(dm, own, "modal", nastran.read_op2(nastran.run_mystran(tmp_path / "m.bdf")["op2"]))
    assert r["compared"] == 6 and r["worst"]["frequency"] < 1e-3 and r["worst"]["mac"] > 0.9999
    p = project([{"kind": "fixed", "selection": "F5"}], {"T": [{"kind": "remote_force", "selection": "F6", "F": [100.0, 0, 50.0],
                                                               "M": [0, 2000.0, 300.0], "behavior": "rigid"}]})
    dm = static_dm(p, box_mesh((10, 10, 100), (2, 2, 10)))
    own = static.solve(dm)
    nastran.write_bdf(dm, tmp_path / "r.bdf", "static")
    r = nastran.compare(dm, own, "static", nastran.read_op2(nastran.run_mystran(tmp_path / "r.bdf")["op2"]))
    assert r["worst"]["U"] < 1e-6


@needs_mystran
@needs_pynastran
def test_mystran_round_trip_of_a_bolted_joint(tmp_path):
    """Two plates with a preloaded M10: the load case (the change of the state, without the preload case) and the modes
    with the bolt mass agree with FEAB."""
    from tests.test_fe_bolt import bolted_project, two_plates
    m = two_plates(n=(8, 8, 2))
    p = bolted_project(4000.0, 10000.0, 500.0)
    dm = build(p, m, p.analyses[0])
    own = static.solve(dm)
    nastran.write_bdf(dm, tmp_path / "b.bdf", "static")
    r = nastran.compare(dm, own, "static", nastran.read_op2(nastran.run_mystran(tmp_path / "b.bdf")["op2"]))
    assert r["worst"]["U"] < 1e-6 and r["not_compared"] == ["Bolt preload"]
    a = Analysis("M", type="modal", supports=list(p.analyses[0].supports), connections=list(p.analyses[0].connections))
    p.analyses = [a]
    dmm = build(p, m, a, "structural", None, {**modal.SETTINGS, "modes": 6.0}, False)
    own = modal.solve(dmm)
    nastran.write_bdf(dmm, tmp_path / "bm.bdf", "modal", modes=6)
    r = nastran.compare(dmm, own, "modal", nastran.read_op2(nastran.run_mystran(tmp_path / "bm.bdf")["op2"]))
    assert r["worst"]["frequency"] < 1e-3 and r["worst"]["mac"] > 0.9999


# ------------------------------------------------------------------------------------------------ another mesh (S6)
@needs_pynastran
def test_another_mesh_compares_mapped_displacements_and_mac(tmp_path):
    """The FEAB results of one mesh against an OP2 of another mesh of the same cantilever (written from the FEAB results
    of that mesh): the displacements interpolated to the other grids agree to the discretization (< 2 %), the modes are
    paired by the MAC at the mapped grids (MAC > 0.99, frequencies < 2 %)."""
    dm = cantilever((2, 2, 10))
    own = static.solve(dm)
    dm2 = cantilever((3, 3, 14))
    own2 = static.solve(dm2)
    r = nastran.compare(dm, own, "static", nastran.read_op2(write_op2(tmp_path / "s.op2", dm2.nodes, static_res=own2, dm=dm2)))
    assert "differ" in r["node_match"] and r["mapped_grids"] == len(dm2.nodes)
    assert r["worst"]["U_mapped"] < 0.02 and r["agrees"]
    p = project([{"kind": "fixed", "selection": "F5"}], kind="modal", modes=6)
    m1 = modal_dm(p, box_mesh((10, 12, 100), (2, 2, 10)))
    m2 = modal_dm(p, box_mesh((10, 12, 100), (3, 3, 14)))
    o1, o2 = modal.solve(m1), modal.solve(m2)
    r = nastran.compare(m1, o1, "modal", nastran.read_op2(write_op2(tmp_path / "m.op2", m2.nodes, modal_res=o2)))
    assert r["compared"] == 6 and r["worst"]["mac"] > 0.99 and r["worst"]["frequency"] < 0.02 and r["agrees"]
    assert "mapped_grids" in r and r["tolerances"]["mac"] == 0.9


def test_deck_asks_for_mass_properties_and_grid_forces(tmp_path):
    dm = cantilever((1, 1, 2))
    nastran.write_bdf(dm, tmp_path / "a.bdf")
    txt = (tmp_path / "a.bdf").read_text()
    assert "GRDPNT" in txt and "GPFORCE" not in txt
    nastran.write_bdf(dm, tmp_path / "b.bdf", grid_forces=True)
    assert "GPFORCE(PLOT) = ALL" in (tmp_path / "b.bdf").read_text()


@needs_mystran
@needs_pynastran
def test_mystran_mass_properties_and_section_forces(tmp_path):
    """MYSTRAN: the grid point weight generator (MO about the origin) = FEAB's R^T M R, and the grid point forces of the
    elements above a cut = the FEAB section force (a plane cut and an interface between parts would sum the same rows)."""
    s = _session(tmp_path)
    s.run("add_load", analysis="Static", case="Tip", kind="force", selection="F6", F=[30.0, 0, 20.0])
    r = s.run("compare_op2", analysis="Static", sections=[{"name": "Mid", "point": [5, 5, 30], "normal": [0, 0, 1]},
                                                          {"point": [5, 5, 15], "normal": [0, 0, -1]}])
    mp = r["mass_properties"]
    print("MYSTRAN mass:", mp["mass_rel"], mp["cg_rel"], mp["inertia_origin_rel"], "sections:", r["section_forces"]["worst"])
    assert mp["mass_t"]["feab"] == pytest.approx(10 * 10 * 60 * RHO, rel=1e-12)
    assert mp["agrees"] and mp["cg_mm"]["nastran"] == pytest.approx([5, 5, 30], rel=1e-6)
    sec = r["section_forces"]
    assert sec["agrees"] and sec["worst"] < 1e-5 and r["agrees"]
    mid = sec["sections"]["Mid"]["cases"]["Tip"]["feab"]
    assert mid["force_N"] == pytest.approx([-30.0, 100.0, -20.0], abs=1e-6)   # the lower part holds the upper one
    with pytest.raises(CommandError, match="free body"):
        s.run("compare_op2", analysis="Free")
    s.run("add_support", analysis="Free", kind="fixed", selection="F5")
    m = s.run("compare_op2", analysis="Free")          # MYSTRAN SOL 103 (COUPMASS): the grid point weight is informative
    assert m["agrees"] and m["mass_properties"]["agrees"] is None and "COUPMASS" in m["mass_properties"]["note"]
    with pytest.raises(CommandError, match="static solid"):
        s.run("compare_op2", analysis="Free", sections=[{"point": [0, 0, 1], "normal": [0, 0, 1]}])


def test_export_refuses_what_the_deck_would_leave_out(tmp_path, monkeypatch):
    s = _session(tmp_path)
    real = s.discrete_model
    for key, what in (("temperature_tables", "temperature-dependent"), ("contacts", "contacts")):
        def model(analysis, solve, key=key):
            dm, res = real(analysis, solve)
            dm.info = {**dm.info, key: ["x"]}
            if key == "temperature_tables":                     # the tables count only when a temperature reads them
                dm.arrays["T_ref"] = np.zeros(len(dm.nodes))
            return dm, res
        monkeypatch.setattr(s, "discrete_model", model)
        with pytest.raises(CommandError, match=what):
            s.run("export_bdf", analysis="Static", path=str(tmp_path / "x.bdf"))
        assert not (tmp_path / "x.bdf").exists()


def test_a_steel_with_a_temperature_table_exports_when_nothing_reads_it(tmp_path):
    """S235 of the library has E(T): an analysis without a temperature uses the constants, the deck is complete; with a
    uniform temperature the table is read and the export refuses."""
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 40]])
    s.run("set_mesh", size=8.0)
    s.run("add_material", name="S", E=2e5, nu=0.3, alpha=1e-5, rho=7.85e-9, temperature_table=[{"T": 20, "E": 2e5}, {"T": 220, "E": 1e5}])
    s.run("add_selection", name="a", faces=[5])
    s.run("add_selection", name="b", faces=[6])
    s.run("add_analysis", name="A")
    s.run("add_support", analysis="A", kind="fixed", selection="a")
    s.run("add_load", analysis="A", case="P", kind="force", selection="b", F=[100.0, 0, 0])
    s.run("export_bdf", analysis="A", path=str(tmp_path / "x.bdf"))
    assert "MAT1" in (tmp_path / "x.bdf").read_text()
    s.run("add_load", analysis="A", case="P", kind="uniform_temperature", T=220.0, T_ref=20.0)
    with pytest.raises(CommandError, match="temperature-dependent"):
        s.run("export_bdf", analysis="A", path=str(tmp_path / "y.bdf"))
    s.close()
