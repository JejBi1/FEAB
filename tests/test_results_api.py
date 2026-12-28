"""Result access of the viewer and the session commands: result_fields, result_overview, probe_point, hotspots, export_results.

A 10 x 10 x 60 mm bar (structured tet10 mesh, clamped at z = 0): a static analysis with two load cases, the modes and a
transient step load. The interpolation of the probe is checked on a quadratic nodal field (the tet10 functions reproduce
it exactly on straight elements), the exports are read back."""
import json

import numpy as np
import pytest

from feab.app import CommandError, Session
from feab.discrete import resolve_selection
from feab.app.results_api import (ResultView, describe, locate_point, modal_rows, safety_rows, unit_of,
                                  write_vtu)
from feab.post import BucklingResults, ThermalResults
from feab.post.convergence import pick_peaks
from tests.helpers import box_mesh, box_session

L = (10.0, 10.0, 60.0)


def solved_bar(workdir, harmonic=False) -> Session:
    """The bar L clamped at z = 0, solved: Static (cases Pull, Press), Modal (5 modes), with `harmonic` the harmonic H over
    the modal basis with the probe Tip, and Trans (a step load)."""
    s = box_session(workdir, L, (2, 2, 8), E=210000.0, nu=0.3, rho=7.85e-9, Re=235.0, Rm=360.0)
    s.run("add_analysis", name="Static", type="static")
    s.run("add_support", analysis="Static", kind="fixed", selection="F5")
    s.run("add_load", analysis="Static", case="Pull", kind="force", selection="F6", F=[0, 100, 0])
    s.run("add_load", analysis="Static", case="Press", kind="pressure", selection="F6", value=2.0)
    s.run("add_analysis", name="Modal", type="modal", modes=5)
    s.run("add_support", analysis="Modal", kind="fixed", selection="F5")
    if harmonic:
        s.run("add_analysis", name="H", type="harmonic", f_min=10.0, f_max=3000.0, points=30)
        s.run("link_analysis", analysis="H", role="basis", source="Modal")
        s.run("add_load", analysis="H", case="Sine", kind="sine_base", direction=[0, 1, 0], g=1.0)
        s.run("add_probe", analysis="H", name="Tip", point=[5.0, 5.0, 60.0], quantities=["displacement", "acceleration"])
    T = 4 * L[2] / np.sqrt(210000.0 / 7.85e-9)
    s.run("add_analysis", name="Trans", type="transient", end_time=2 * T, dt=T / 40, frames=8)
    s.run("add_support", analysis="Trans", kind="fixed", selection="F5")
    s.run("add_load", analysis="Trans", case="Step", kind="force", selection="F6", F=[0, 0, 400])
    for a in ("Static", "Modal", *(("H",) if harmonic else ()), "Trans"):
        s.run("solve", analysis=a)
    return s


@pytest.fixture(scope="module")
def sess(tmp_path_factory):
    s = solved_bar(tmp_path_factory.mktemp("res"))
    yield s
    s.close()


def test_describe_static_modal_and_time_results(sess):
    n = sess._mesh.n_nodes
    v = describe(sess.results("Static"), n)
    assert v.kind == "static" and v.cases == ["Pull", "Press"] and v.animation == "static" and v.n_steps == 1
    assert {"von Mises [MPa]", "|U| [mm]", "Uy [mm]", "Sxx [MPa]"} <= set(v.fields) and v.default_field == "von Mises [MPa]"
    res = sess.results("Static")
    assert np.array_equal(v.field("von Mises [MPa]", 1), res.vm[:, 1])
    assert np.allclose(v.field("|U| [mm]", 0), np.linalg.norm(res.U[:, :, 0], axis=1))
    assert v.displacement(0).shape == (n, 3)
    lo, hi = v.value_range("von Mises [MPa]", 0)
    assert lo == res.vm[:, 0].min() and hi == res.vm[:, 0].max()
    m = describe(sess.results("Modal"), n)
    assert m.kind == "modal" and m.animation == "mode" and m.cases[0].startswith("Mode 1 (") and "|phi|" in m.fields
    t = describe(sess.results("Trans"), n)
    tr = sess.results("Trans")
    assert t.kind == "transient" and t.animation == "time" and t.n_steps == len(tr.times) and np.array_equal(t.times, tr.times)
    assert np.array_equal(t.field("von Mises [MPa]", 0, 3), tr.vm[:, 3, 0])             # the step selects the output time
    assert np.array_equal(t.field("von Mises [MPa]", 0), tr.vm[:, -1, 0])               # last by default
    assert np.array_equal(t.displacement(0, 2), tr.U[:, :, 2, 0])
    assert t.value_range("|U| [mm]", 0)[1] >= t.value_range("|U| [mm]", 0, all_steps=False)[1]
    assert describe(object()).kind == "none" and describe(object()).animation is None


def test_describe_thermal_has_times_only_when_transient():
    n, nc = 5, 2
    T = np.arange(n * 4 * nc, dtype=float).reshape(n, 4, nc)
    r = ThermalResults(["a", "b"], np.array([0.0, 1.0, 2.0, 3.0]), T, np.zeros((n, 3, nc)), {"a": {}, "b": {}}, {"a": None, "b": None})
    v = describe(r)
    assert v.kind == "thermal" and v.n_steps == 4 and v.animation == "time"
    assert np.array_equal(v.field("T [degC]", 1, 2), T[:, 2, 1]) and v.disp is None
    steady = ThermalResults(["a"], np.array([0.0]), T[:, :1, :1], np.zeros((n, 3, 1)), {"a": {}}, {"a": 0.0})
    vs = describe(steady)
    assert vs.times is None and vs.n_steps == 1 and vs.animation is None
    assert unit_of("von Mises [MPa]") == "MPa" and unit_of("safety") == ""


def test_describe_buckling_modes():
    shapes = np.random.default_rng(1).normal(size=(7, 3, 2))
    v = describe(BucklingResults(np.array([2.5, 4.0]), shapes))
    assert v.kind == "buckling" and v.animation == "mode" and v.cases == ["Mode 1 (x2.5)", "Mode 2 (x4)"]
    assert np.array_equal(v.displacement(1), shapes[:, :, 1]) and np.allclose(v.field("|phi|", 0), np.linalg.norm(shapes[:, :, 0], axis=1))


def test_result_fields_command(sess):
    out = sess.run("result_fields", analysis="Static")
    assert out["kind"] == "static" and out["cases"] == ["Pull", "Press"] and out["times"] is None and out["has_displacement"]
    vm = out["fields"]["von Mises [MPa]"]
    res = sess.results("Static")
    row = vm["cases"][0]
    assert vm["unit"] == "MPa" and row["max"] == pytest.approx(res.vm[:, 0].max()) and row["max_node"] == int(np.argmax(res.vm[:, 0]))
    assert row["min"] == pytest.approx(res.vm[:, 0].min())
    tr = sess.run("result_fields", analysis="Trans")
    r = tr["fields"]["|U| [mm]"]["cases"][0]
    nt = len(sess.results("Trans").times)
    assert len(tr["times"]) == nt == 9 and len(r["max_by_time"]) == nt and r["max"] == max(r["max_by_time"])
    assert r["max_time_s"] == tr["times"][r["max_step"]]
    json.dumps(out)
    json.dumps(tr)
    with pytest.raises(CommandError, match="not solved"):
        sess.run("add_analysis", name="New", type="static")
        sess.run("result_fields", analysis="New")


def test_locate_point_interpolates_a_quadratic_field_exactly():
    m = box_mesh((10.0, 12.0, 14.0), (2, 2, 2))
    X = m.nodes
    f = lambda p: p[..., 0] ** 2 + 2 * p[..., 1] * p[..., 2] - p[..., 0] * p[..., 2] + 3 * p[..., 1]
    vals = f(X)
    for p in ([3.3, 7.1, 4.4], [9.9, 0.2, 13.5], [5.0, 6.0, 7.0]):
        nodes, w, meta = locate_point(m, p)
        assert meta["method"] == "interpolated" and meta["inside"] and len(nodes) == 10
        assert float(w @ vals[nodes]) == pytest.approx(float(f(np.array(p))), rel=1e-10)
    nodes, w, _ = locate_point(m, X[17])
    assert float(w @ vals[nodes]) == pytest.approx(vals[17], rel=1e-10)
    _, _, meta = locate_point(m, [10.0 + 1e-4, 6.0, 7.0])                  # a rounding error outside the face is moved onto it
    assert meta["method"] == "interpolated" and not meta["inside"] and meta["distance_mm"] == pytest.approx(1e-4, rel=1e-3)
    with pytest.raises(CommandError, match="outside the mesh"):
        locate_point(m, [30.0, 6.0, 7.0])
    with pytest.raises(CommandError, match="three finite"):
        locate_point(m, [1.0, 2.0])


def test_probe_point_command(sess):
    res, mesh = sess.results("Static"), sess._mesh
    k = int(np.argmax(res.vm[:, 0]))
    out = sess.run("probe_point", analysis="Static", point=list(mesh.nodes[k]), case="Pull", field="von Mises [MPa]")
    assert out["values"]["Pull"]["von Mises [MPa]"] == pytest.approx(res.vm[k, 0], rel=1e-9)
    assert list(out["values"]) == ["Pull"] and out["time_s"] is None
    allf = sess.run("probe_point", analysis="Static", point=[5.0, 5.0, 30.0])         # all cases, all fields
    assert set(allf["values"]) == {"Pull", "Press"} and "|U| [mm]" in allf["values"]["Pull"]
    assert allf["located"]["method"] == "interpolated" and allf["located"]["part"] == "Box"
    uz = sess.run("probe_point", analysis="Static", point=[5.0, 5.0, 60.0], case="1", field="Uz")["values"]["Press"]
    assert next(iter(uz.values())) == pytest.approx(res.U[np.argmin(np.linalg.norm(mesh.nodes - [5, 5, 60], axis=1)), 2, 1], rel=1e-6)
    with pytest.raises(CommandError, match="no case"):
        sess.run("probe_point", analysis="Static", point=[5, 5, 5], case="nope")
    with pytest.raises(CommandError, match="no field"):
        sess.run("probe_point", analysis="Static", point=[5, 5, 5], field="nope")
    with pytest.raises(CommandError, match="outside the mesh"):
        sess.run("probe_point", analysis="Static", point=[50, 5, 5])


def test_probe_point_history_of_a_time_result(sess):
    tr, mesh = sess.results("Trans"), sess._mesh
    k = int(np.argmin(np.linalg.norm(mesh.nodes - np.array([5.0, 5.0, 60.0]), axis=1)))
    out = sess.run("probe_point", analysis="Trans", point=list(mesh.nodes[k]), field="Uz", history=True)
    h = out["history"]["Step"]["Uz [mm]"]
    assert len(h) == len(tr.times) == len(out["times"]) and np.allclose(h, tr.U[k, 2, :, 0], rtol=1e-9, atol=1e-15)
    at = sess.run("probe_point", analysis="Trans", point=list(mesh.nodes[k]), field="Uz", step=4)
    assert at["step"] == 4 and at["time_s"] == pytest.approx(tr.times[4]) and next(iter(at["values"]["Step"].values())) == pytest.approx(h[4])
    assert "history" not in at


def test_hotspots(sess):
    res = sess.results("Static")
    out = sess.run("hotspots", analysis="Static", n=4)
    assert out["case"] == "Pull" and out["field"] == "von Mises [MPa]" and len(out["spots"]) == 4
    assert out["spots"][0]["node"] == int(np.argmax(res.vm[:, 0])) and out["spots"][0]["share_of_extreme"] == 1.0
    vals = [s["value"] for s in out["spots"]]
    assert vals == sorted(vals, reverse=True)
    xyz = np.array([s["xyz"] for s in out["spots"]])
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=2) + np.eye(4) * 1e9
    assert d.min() >= out["radius_mm"] - 1e-9                                           # the spots are apart
    low = sess.run("hotspots", analysis="Static", case="Press", field="|U| [mm]", n=2, largest=False)
    assert low["spots"][0]["value"] == pytest.approx(np.linalg.norm(res.U[:, :, 1], axis=1).min())
    tr = sess.run("hotspots", analysis="Trans", field="|U| [mm]", n=1, step=0)
    assert tr["time_s"] == 0.0
    near = sess.run("hotspots", analysis="Static", n=3, exclude="F5", exclude_distance=2.0)
    f5 = np.unique(sess._mesh.tris[resolve_selection(sess.project.selection("F5"), sess._mesh)])
    xyz5 = sess._mesh.nodes[f5]
    for sp in near["spots"]:                                                            # no spot within 2 mm of the support face
        assert np.linalg.norm(xyz5 - np.array(sp["xyz"]), axis=1).min() > 2.0
    assert near["filters"]["exclude"] == ["F5"] and near["filters"]["excluded_nodes"] > 0
    part = sess._mesh.part_names[0]
    assert sess.run("hotspots", analysis="Static", n=4, parts=part)["spots"] == out["spots"]
    with pytest.raises(CommandError):
        sess.run("hotspots", analysis="Static", parts="nope")
    ids = pick_peaks(np.array([1.0, 5.0, 4.9, 0.0]), np.array([[0, 0, 0], [10, 0, 0], [10.5, 0, 0], [20, 0, 0]], float), 3, 2.0)
    assert ids == [1, 0, 3]                                                             # node 2 is within 2 mm of node 1


def test_result_overview_tables(sess):
    out = sess.run("result_overview", analysis="Static")
    json.dumps(out)
    ext = {(r["field"], r["case"]): r for r in out["extremes"]}
    assert ext[("von Mises [MPa]", "Pull")]["max"] == pytest.approx(sess.results("Static").vm[:, 0].max())
    assert {r["support"] for r in out["reactions"]} == {"F5"} and out["reactions"][0]["components"] == ["Fx", "Fy", "Fz", "Mx", "My", "Mz"][:3]
    b = {r["case"]: r for r in out["balance"]}
    assert b["Pull"]["sum"][1] == pytest.approx(-100.0, rel=1e-6) and b["Pull"]["ok"] is True
    s = {(r["case"]): r for r in out["safety"]}
    row = s["Pull"]
    assert row["part"] == "Box" and row["Re"] == 235.0 and row["safety_Re"] == pytest.approx(235.0 / row["max_von_mises_MPa"])
    assert row["safety_Rm"] == pytest.approx(360.0 / row["max_von_mises_MPa"]) and out["modes"] == [] and out["warnings"] == []
    mo = sess.run("result_overview", analysis="Modal")
    assert [r["mode"] for r in mo["modes"]] == [1, 2, 3, 4, 5] and mo["safety"] == []
    cum = mo["modes"][-1]["cumulative"]
    assert all(0 <= cum[d] <= 1 + 1e-9 for d in "xyz") and mo["modes"][0]["frequency_Hz"] > 0
    assert modal_rows(sess.results("Modal"))[0]["cumulative"] == mo["modes"][0]["cumulative"]
    assert safety_rows(sess.results("Modal"), sess._mesh, sess.project) == []
    tt = sess.run("result_overview", analysis="Trans")
    assert tt["times"] and tt["reactions"] == []


def test_safety_rows_count_interface_nodes_for_both_parts_and_all_output_times():
    """Two tetrahedra (parts A and B) share the nodes 1-3: the largest stress of each part includes them. The rows are listed per
    case, then per part (the order of the report). A transient result (vm per output time) gives the largest over all times."""
    from types import SimpleNamespace as NS
    mesh = NS(tets=np.array([[0, 1, 2, 3], [1, 2, 3, 4]]), tet_part=np.array([0, 1]), tris=np.zeros((0, 3), int), part_names=["A", "B"])
    mats = {"A": NS(name="S", Re=200.0, Rm=0.0), "B": NS(name="T", Re=100.0, Rm=300.0)}
    project = NS(material_of=lambda part: mats[part])
    vm = np.array([[1.0, 5.0], [8.0, 2.0], [3.0, 3.0], [4.0, 1.0], [6.0, 9.0]])             # (nodes, cases)
    rows = safety_rows(NS(vm=vm, case_names=["c0", "c1"]), mesh, project)
    assert [(r["case"], r["part"]) for r in rows] == [("c0", "A"), ("c0", "B"), ("c1", "A"), ("c1", "B")]
    assert [r["max_von_mises_MPa"] for r in rows] == [8.0, 8.0, 5.0, 9.0]                       # node 1 (8.0) is in both parts
    assert rows[0]["safety_Re"] == 25.0 and rows[0]["safety_Rm"] is None and rows[1]["safety_Rm"] == 300.0 / 8.0
    steps = np.stack([vm, 2 * vm, 0.5 * vm], axis=1)                                          # (nodes, output times, cases)
    over_time = safety_rows(NS(vm=steps, case_names=["c0", "c1"]), mesh, project)
    assert [r["max_von_mises_MPa"] for r in over_time] == [16.0, 16.0, 10.0, 18.0]


def test_export_csv_and_vtu(sess, tmp_path):
    res, mesh = sess.results("Static"), sess._mesh
    csv = tmp_path / "one.csv"
    out = sess.run("export_results", analysis="Static", path=str(csv), case="Pull")
    assert out["format"] == "csv" and out["nodes"] == mesh.n_nodes
    head = csv.read_text(encoding="utf-8-sig").splitlines()[0].split(",")
    assert head[:4] == ["node", "x", "y", "z"] and '"von Mises [MPa]"' in head
    assert csv.read_bytes().startswith("node".encode("utf-8-sig"))            # UTF-8 with the mark: Excel reads names with accents
    data = np.genfromtxt(csv, delimiter=",", skip_header=1)
    assert data.shape == (mesh.n_nodes, len(head)) and np.allclose(data[:, 1:4], mesh.nodes)
    j = head.index('"von Mises [MPa]"')
    assert np.allclose(data[:, j], res.vm[:, 0], rtol=1e-8)
    many = tmp_path / "all.csv"
    sess.run("export_results", analysis="Static", path=str(many))
    assert any(c.endswith('| Press"') for c in many.read_text().splitlines()[0].split(","))
    with pytest.raises(CommandError, match="format"):
        sess.run("export_results", analysis="Static", path=str(tmp_path / "x.dat"))

    vtu = tmp_path / "res.vtu"
    out = sess.run("export_results", analysis="Static", path=str(vtu), case="Pull")
    assert out["format"] == "vtu" and vtu.stat().st_size > 1000
    vtk_io = pytest.importorskip("vtkmodules.vtkIOXML")
    from vtkmodules.util.numpy_support import vtk_to_numpy
    rd = vtk_io.vtkXMLUnstructuredGridReader()
    rd.SetFileName(str(vtu))
    rd.Update()
    g = rd.GetOutput()
    assert g.GetNumberOfPoints() == mesh.n_nodes and g.GetNumberOfCells() == len(mesh.tets)
    assert g.GetCellType(0) == 24 and g.GetCell(5).GetNumberOfPoints() == 10                      # VTK_QUADRATIC_TETRA
    assert np.allclose(vtk_to_numpy(g.GetPoints().GetData()), mesh.nodes)
    pd = g.GetPointData()
    assert np.allclose(vtk_to_numpy(pd.GetArray("von Mises [MPa]")), res.vm[:, 0], rtol=1e-8)
    assert np.allclose(vtk_to_numpy(pd.GetArray("displacement")), res.U[:, :, 0])
    assert np.array_equal(vtk_to_numpy(g.GetCellData().GetArray("part")), np.zeros(len(mesh.tets)))
    assert np.array_equal(vtk_to_numpy(g.GetCells().GetConnectivityArray()), mesh.tets.ravel())


def test_write_vtu_quadratic_triangles(tmp_path):
    nodes = np.array([[0, 0, 0], [2, 0, 0], [0, 2, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], float)
    write_vtu(tmp_path / "t.vtu", nodes, np.arange(6)[None, :], {"a": np.arange(6.0)})
    vtk_io = pytest.importorskip("vtkmodules.vtkIOXML")
    rd = vtk_io.vtkXMLUnstructuredGridReader()
    rd.SetFileName(str(tmp_path / "t.vtu"))
    rd.Update()
    assert rd.GetOutput().GetCellType(0) == 22 and rd.GetOutput().GetNumberOfPoints() == 6


def test_commands_are_registered_and_listed(sess):
    cmds = Session.commands()
    for name in ("result_fields", "result_overview", "probe_point", "hotspots", "export_results"):
        assert name in cmds and "self" not in cmds[name]["params"] and cmds[name]["help"]
    assert isinstance(describe(sess.results("Static")), ResultView)


def test_frame_results_have_an_overview_but_no_nodal_fields(tmp_path):
    from tests.test_frame_session import frame_session
    s = frame_session(tmp_path)
    for a in ("Static", "Modes", "Buckling"):
        s.run("solve", analysis=a)
    assert s._mesh is None
    ov = s.run("result_overview", analysis="Static")
    assert ov["kind"] == "frame" and ov["cases"] == ["P", "Wind"] and ov["extremes"] == [] and ov["safety"] == []
    assert {r["support"] for r in ov["reactions"]} == {"A"} and len(ov["reactions"][0]["values"]) == 6
    assert ov["balance"][0]["ok"] is True and ov["balance"][0]["imbalance"] < 1e-6
    assert s.run("result_overview", analysis="Modes")["modes"][0]["frequency_Hz"] > 0
    bk = s.run("result_overview", analysis="Buckling")
    assert bk["kind"] == "frame_buckling" and bk["modes"][0]["load_factor"] > 0
    for cmd in ("result_fields", "probe_point", "hotspots"):
        with pytest.raises(CommandError, match="no nodal fields"):
            s.run(cmd, analysis="Static", **({"point": [0, 0, 0]} if cmd == "probe_point" else {}))
    assert s._mesh is None                                                       # nothing meshed for it
    s.close()


def test_locate_point_in_tri6_of_a_2d_section_and_of_a_shell(tmp_path):
    """tri6 meshes (2D sections, shells): the shape functions of the element that holds the point, not the nearest node;
    a shell: the foot of the point on the curved mid-surface."""
    from feab.app import verification as V
    s = V._planar(tmp_path / "p", "occ.addDisk(0, 0, 0, 100, 60)")
    s.run("set_mesh", size=15.0)
    s.run("mesh")
    m = s.mesh_object()
    assert not len(m.tets) and len(m.tris)
    f = lambda p: 3 * p[..., 0] ** 2 - p[..., 0] * p[..., 1] + 2 * p[..., 1] + 7      # quadratic: exact inside (straight tri6)
    for p in ([10.3, -7.7, 0.0], [-55.5, 20.1, 0.0], [0.0, 0.0, 0.0]):
        nodes, w, meta = locate_point(m, p)
        assert meta["method"] == "interpolated" and meta["element_type"] == "tri6" and meta["inside"] and len(nodes) == 6
        assert np.allclose(w @ m.nodes[nodes], p, atol=1e-9)
        assert float(w @ f(m.nodes[nodes])) == pytest.approx(float(f(np.array(p))), rel=1e-9, abs=1e-9)
    with pytest.raises(CommandError, match="outside the mesh"):
        locate_point(m, [99.0, 59.0, 0.0])
    R = 100.0                                                                     # a cylinder shell (axis z), curved tri6
    sh = V._planar(tmp_path / "s", f"o = occ.addPoint(0, 0, 0); a = occ.addPoint({R}, 0, 0); b = occ.addPoint(0, {R}, 0); "
                                   f"occ.extrude([(1, occ.addCircleArc(a, o, b))], 0, 0, 80)")
    sh.run("set_mesh", size=20.0)
    sh.run("mesh")
    m = sh.mesh_object()
    c = np.radians(33.0)
    p = np.array([R * np.cos(c), R * np.sin(c), 47.0])
    nodes, w, meta = locate_point(m, p)
    assert meta["element_type"] == "tri6" and meta["inside"] and meta["distance_mm"] < 0.05
    assert float(w @ m.nodes[nodes, 2]) == pytest.approx(47.0, abs=1e-3)       # the foot point is the point
    _, _, off = locate_point(m, p * [1.002, 1.002, 1.0])                        # 0.2 mm off the surface: within 5 %
    assert off["distance_mm"] == pytest.approx(0.2, abs=0.05)
    with pytest.raises(CommandError, match="outside the mesh"):
        locate_point(m, p * [1.3, 1.3, 1.0])
