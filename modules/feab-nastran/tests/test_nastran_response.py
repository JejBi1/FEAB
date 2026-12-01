"""Nastran frequency response deck of a harmonic analysis (feab_nastran/response.py) and the comparison of its OP2: the deck
read back by pyNastran (SOL 111 / 108, FREQ = the FEAB frequencies, the RLOAD1 tables = the FEAB amplitudes, the base
column = -M r d of FEAB, the damping cards), and the comparison against an OP2 of complex displacements that the test
solves directly from the FEAB matrices (what SOL 108 computes). No Nastran here (MYSTRAN has no frequency response)."""
import numpy as np
import pytest

from feab.analyses import _response as rsp
from feab.analyses.harmonic import frequency_grid
from feab.app import CommandError, Session
from feab_nastran.response import amplitude, columns
from tests.helpers import box_mesh

pytest.importorskip("pyNastran")
E, NU, RHO, G = 210000.0, 0.3, 7.85e-9, 9810.0
TABLE = [[100.0, 0.5], [3000.0, 2.0]]


def session(tmp_path, method="modal", **settings) -> Session:
    s = Session(workdir=tmp_path, in_process=True)
    s.run("set_geometry", kind="boxes", boxes=[[0, 0, 0, 10, 10, 60]])
    s.run("add_material", name="Steel", E=E, nu=NU, rho=RHO)
    for i in range(1, 7):
        s.run("add_selection", name=f"F{i}", faces=[i])
    mesh = box_mesh((10, 10, 60), (1, 1, 4))
    mesh.key = s._mesh_key()
    s._mesh = mesh
    s.run("add_analysis", name="Modal", type="modal", modes=10 ** 4)
    s.run("add_support", analysis="Modal", kind="fixed", selection="F5")
    s.run("add_analysis", name="H", type="harmonic", f_min=200.0, f_max=20000.0, points=30, method=method, **settings)
    s.run("link_analysis", analysis="H", role="basis", source="Modal")
    s.run("add_load", analysis="H", case="Sine", kind="sine_base", direction=[0, 1, 0], table=TABLE)
    s.run("add_load", analysis="H", case="Tip", kind="force", selection="F6", F=[0, 0, -5.0])
    return s


def test_harmonic_deck_round_trip(tmp_path):
    from pyNastran.bdf.bdf import read_bdf
    s = session(tmp_path, damping=0.02)
    info = s.run("export_bdf", analysis="H", path=str(tmp_path / "h.bdf"))
    dm = s._discrete(s.project.analysis("H"))
    f = frequency_grid(dm)
    assert info["sol"] == 111 and info["frequencies"] == len(f) and info["modes"] == len(dm.arrays["lam"])
    b = read_bdf(str(tmp_path / "h.bdf"), debug=None)
    freqs = np.concatenate([np.asarray(card.freqs) for card in b.frequencies[2]])
    assert np.allclose(np.sort(freqs), f, rtol=1e-9)
    assert b.params["RESVEC"].values[0] == "YES" and b.tables_sdamping[3].y[0] == 0.02
    cols = columns(dm)
    assert [c["kind"] for c in cols] == ["sine", "load"]
    n = len(dm.nodes)
    sysm = rsp.System(dm, mass=True)
    base = sysm.base_loads([[0, 1, 0]])[:, 0]                      # FEAB: -M r d on the unknowns (1 mm/s^2)
    for j, col in enumerate(info["columns"]):
        (rl,) = b.dload_entries[col["rload"]]
        tab = b.tables_d[rl.tabled_ref.tid if hasattr(rl, "tabled_ref") and rl.tabled_ref else rl.tc]
        assert np.allclose(tab.y, amplitude(cols[j], tab.x), rtol=1e-9) and np.allclose(tab.x, f, rtol=1e-9)
        vec = np.zeros((n, 3))
        for card in b.loads.get(col["lseq_lid"], []):
            vec[card.node - 1] += card.mag * np.asarray(card.xyz)
        if col["kind"] == "sine":                                  # the deck holds the vector per g
            assert np.abs(vec.ravel()[sysm.mask] - G * base).max() < 1e-9 * G * np.abs(base).max()
        else:
            assert np.abs(vec.ravel() - dm.F[:, 1]).max() < 1e-9 * np.abs(dm.F[:, 1]).max()
    (dl,) = [d for d in b.dloads[1000]]
    assert dl.load_ids == [info["columns"][0]["rload"]]
    with pytest.raises(CommandError, match="MYSTRAN has no frequency response"):
        s.run("compare_op2", analysis="H")


def direct_op2(path, s, own, analysis="H"):
    """The OP2 of SOL 108: the complex displacements of the direct solution (K (1 + i eta) - w^2 M) u = L amplitude at
    the frequencies of `own`, solved here from the FEAB matrices; one subcase per loaded case (harmonic) or per random
    column (the transfer function per g)."""
    import scipy.sparse as sps
    from pyNastran.op2.op2_geom import OP2Geom
    from pyNastran.op2.tables.oug.oug_displacements import ComplexDisplacementArray
    dm = s._discrete(s.project.analysis(analysis))
    eta = float(dm.info["settings"]["eta"])
    sysm = rsp.System(dm, mass=True)
    def full(d):
        A = sps.csr_matrix((d, sysm.indices, sysm.indptr), shape=(sysm.nf, sysm.nf))
        return A + sps.triu(A, 1).T
    K, M = full(sysm.dK), full(sysm.dM)
    f = np.asarray(own.frequencies)
    n = len(dm.nodes)
    op = OP2Geom(debug=False)
    for i in range(n):
        op.add_grid(i + 1, dm.nodes[i])
    ng = np.column_stack([np.arange(1, n + 1), np.ones(n, int)])
    cols = columns(dm)
    loads = [sysm.space.reduce(dm.F[:, [c["case"]]])[:, 0] if c["kind"] == "load" else
             G * sysm.base_loads([c["excitation"]["direction"]])[:, 0] for c in cols]
    random = cols[0]["kind"] == "psd"
    groups = [[j] for j in range(len(cols))] if random else \
        [[j for j, c in enumerate(cols) if c["case"] == k] for k in sorted({c["case"] for c in cols})]
    for k, js in enumerate(groups):
        data = np.zeros((len(f), n, 6), np.complex64)
        for j, fr in enumerate(f):
            om = 2 * np.pi * fr
            rhs = sum(loads[j] * amplitude(cols[j], np.array([fr]))[0] for j in js)
            x = sps.linalg.spsolve((K * (1 + 1j * eta) - om * om * M).tocsc(), rhs)
            data[j, :, :3] = sysm.space.expand(x[:, None], offsets=False)[:, 0].reshape(n, 3)
        op.displacements[k + 1] = ComplexDisplacementArray.add_freq_case("OUGV1", ng, data, k + 1, f, is_sort1=True)
    op.write_op2(str(path), nastran_format="nx")
    return path


@pytest.mark.parametrize("method", ["direct", "modal"])
def test_harmonic_comparison_with_the_direct_solution(tmp_path, method):
    s = session(tmp_path, method, damping=0.0, eta=0.03)
    s.run("solve", analysis="H")
    own = s.results("H")
    r = s.run("compare_op2", analysis="H", path=str(direct_op2(tmp_path / "d.op2", s, own)))
    print(method, r["worst"], {c: (v["curve_u"], v["curve_acc"]) for c, v in r["cases"].items()})
    assert r["type"] == "frequency" and r["compared_frequencies"] == len(own.frequencies)
    assert set(r["cases"]) == {"Sine", "Tip"} and "envelope_u" in r["cases"]["Sine"]
    assert r["agrees"]                       # direct: 1e-4 (float32); modal (every mode + static correction): 2 %
    if method == "direct":
        assert r["worst"]["response"] < 1e-5


def test_base_load_of_a_model_with_a_rigid_point_mass(tmp_path):
    """A rigid point mass on the tip face (an extra GRID, MPC equations, mode masses): the nodal base load of the deck,
    reduced by the constraint map, is the FEAB load of the unknowns; the deck has the MPC set and the mass cards."""
    from pyNastran.bdf.bdf import read_bdf
    from feab.analyses.harmonic import base_load_vector
    s = session(tmp_path)
    s.run("add_connection", analysis="Modal", kind="point_mass", selection="F6", mass=2e-3, point=[5, 5, 80], behavior="rigid")
    s.run("solve", analysis="Modal")
    dm = s._discrete(s.project.analysis("H"))
    f = base_load_vector(dm, [0, 1, 0])
    sysm = rsp.System(dm, mass=True)
    T, _ = sysm.space.block_map()
    g = sysm.base_loads([[0, 1, 0]])[:, 0]
    assert len(f) > 3 * len(dm.nodes) and np.abs(T.T @ f - g).max() < 1e-12 * np.abs(g).max()
    assert abs(f.reshape(-1, 3)[:, 1].sum()) > abs(g.sum()) * 0.5 and f.reshape(-1, 3)[len(dm.nodes):, 1].any()
    s.run("export_bdf", analysis="H", path=str(tmp_path / "pm.bdf"))
    b = read_bdf(str(tmp_path / "pm.bdf"), debug=None)
    assert b.mpcs and any(e.type == "CONM2" for e in b.masses.values())


def test_random_deck_and_rms_comparison(tmp_path):
    """Two uncorrelated random_base columns in one case and one in another: one subcase per column with RANDPS /
    TABRND1 in the RANDOM set of its case; the RMS of the transfer functions of the direct solution = FEAB's RMS."""
    from pyNastran.bdf.bdf import read_bdf
    s = session(tmp_path)
    s.run("add_analysis", name="R", type="random_vibration", damping=0.0, eta=0.03, points=40)
    s.run("link_analysis", analysis="R", role="basis", source="Modal")
    psd = [[200.0, 0.01], [800.0, 0.04], [5000.0, 0.04]]
    s.run("add_load", analysis="R", case="Y", kind="random_base", direction=[0, 1, 0], psd=psd)
    s.run("add_load", analysis="R", case="Y", kind="random_base", direction=[1, 0, 0], psd=[[300.0, 0.02], [3000.0, 0.02]])
    s.run("add_load", analysis="R", case="Z", kind="random_base", direction=[0, 0, 1], psd=psd)
    info = s.run("export_bdf", analysis="R", path=str(tmp_path / "r.bdf"))
    assert info["random"] and [c["name"] for c in info["cases"]] == ["Y", "Y", "Z"]
    b = read_bdf(str(tmp_path / "r.bdf"), debug=None)
    assert sorted(b.subcases) == [0, 1, 2, 3]
    rp = {k: v for k, v in b.dload_entries.items() if v[0].type == "RANDPS"}
    assert sorted(rp) == [6000, 6001] and len(rp[6000]) == 2 and rp[6000][1].j == rp[6000][1].k == 2
    tab = b.random_tables[rp[6001][0].tid]
    assert tab.type == "TABRND1" and np.allclose(tab.x, [p[0] for p in psd]) and np.allclose(tab.y, [p[1] for p in psd])
    s.run("solve", analysis="R")
    own = s.results("R")
    r = s.run("compare_op2", analysis="R", path=str(direct_op2(tmp_path / "r.op2", s, own, "R")))
    print("random", r["worst"], r["cases"])
    assert r["type"] == "random" and set(r["cases"]) == {"Y", "Z"} and r["agrees"] and r["worst"]["random"] < 1e-4
