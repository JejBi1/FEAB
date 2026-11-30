"""Probes: the response at chosen points (harmonic, random vibration, response spectrum, transient, explicit dynamics).

The cantilever of test_response (8 x 16 x 200 mm, clamped at z = 0): the tip transmissibility at the first bending
resonance = Q Gamma phi of the single mode and = 1 far below it; the PSD of a probe at a node integrates to the field
RMS of that node; the history of a probe at every step equals the fields at the output frames; an interpolated probe
reproduces the point and, at a node, the nodal value; a probe outside the mesh is refused.
"""
import json

import numpy as np
import pytest

from feab.app import CommandError, Session
from feab.post import ResponseResults, TransientResults
from feab.post.probes import ProbeError, locate
from tests.helpers import box_mesh
from tests.test_response import add, session

L = (8.0, 16.0, 200.0)


def trapz(y, x):
    """Trapezoidal integral (numpy 1.x has no np.trapezoid)."""
    y, x = np.asarray(y, float), np.asarray(x, float)
    return float((0.5 * (y[1:] + y[:-1]) * np.diff(x)).sum())


def tip_node(s) -> int:
    """The tip node at the corner x = 8, y = 16."""
    X = s._mesh.nodes
    return int(np.argmin(np.linalg.norm(X - np.array([8.0, 16.0, 200.0]), axis=1)))


def test_locate_interpolates_inside_and_refuses_outside():
    m = box_mesh(L, (2, 2, 20))
    p = np.array([3.3, 7.1, 123.4])
    nodes, w, meta = locate(m.nodes, m.tets, p)
    assert meta["method"] == "interpolated" and len(nodes) == 10
    assert w.sum() == pytest.approx(1.0, abs=1e-12)
    assert np.allclose(w @ m.nodes[nodes], p, atol=1e-10)                    # the shape functions reproduce the point
    j = 17
    nodes, w, meta = locate(m.nodes, m.tets, m.nodes[j])                       # at a node: weight 1 there, 0 elsewhere
    assert np.allclose(w[nodes == j], 1.0, atol=1e-10) and np.abs(w[nodes != j]).max() < 1e-10
    nodes, w, meta = locate(m.nodes, m.tets, [4.0, 8.0, 200.0 + 1e-4])        # a rounding error outside the tip face
    assert meta["method"] == "interpolated" and meta["moved_onto_mesh_mm"] == pytest.approx(1e-4, rel=1e-6)
    nodes, w, meta = locate(m.nodes, m.tets, p, location="node")
    assert meta["method"] == "node" and len(nodes) == 1 and w[0] == 1.0
    with pytest.raises(ProbeError, match="outside the mesh"):
        locate(m.nodes, m.tets, [4.0, 8.0, 210.0])


def test_harmonic_transmissibility_at_the_tip(tmp_path):
    s = session(tmp_path, modes=10)
    s.run("solve", analysis="Modal")
    mr = s.results("Modal")
    zeta = 0.02
    add(s, "H", "harmonic", "sine", f_min=1.0, f_max=2000.0, points=80, damping=zeta)
    s.run("add_load", analysis="H", case="Sine", kind="sine_base", direction=[0, 1, 0], g=1.0)
    s.run("add_probe", analysis="H", name="Tip", point=[4.0, 8.0, 200.0], quantities=["displacement", "acceleration", "stress"])
    s.run("add_probe", analysis="H", name="Corner", point=list(s._mesh.nodes[tip_node(s)]), quantities=["acceleration"])
    out = s.run("solve", analysis="H")
    r = s.results("H")
    T = r.probes["Tip"]["transmissibility"][:, 1, 0]                         # y, g per g of base input
    assert abs(T[0]) == pytest.approx(1.0, abs=1e-4) and abs(np.angle(T[0])) < 1e-3   # 1 Hz: moves with the base
    j = int(np.argmax(np.abs(mr.gamma[:, 1])))                              # first bending mode in y
    fj = mr.frequencies[j]
    i = int(np.argmin(np.abs(r.frequencies - fj)))
    assert r.frequencies[i] == pytest.approx(fj, rel=1e-9)                  # the grid has the resonance itself
    tip = np.nonzero(np.isclose(s._mesh.nodes[:, 2], 200.0))[0]
    phi = np.abs(mr.shapes[tip, 1, j]).mean()
    single = abs(mr.gamma[j, 1]) * phi / (2 * zeta)                         # Q Gamma phi
    assert abs(T[i]) == pytest.approx(single, rel=0.03)
    assert abs(T).argmax() == i
    assert np.array_equal(r.probes["Tip"]["input_g"][:, 0], np.ones(len(r.frequencies)))
    assert set(r.probes["Corner"]) == {"acc_g", "transmissibility", "input_g"}
    # the probe at a node = the envelope of the field there (largest over the phase of the absolute acceleration)
    k = tip_node(s)
    a = r.probes["Corner"]["acc_g"][:, :, 0]
    A, B, C = (a.real ** 2).sum(1), (a.imag ** 2).sum(1), (a.real * a.imag).sum(1)
    amax = np.sqrt(0.5 * (A + B) + np.sqrt(0.25 * (A - B) ** 2 + C ** 2)).max()
    assert amax == pytest.approx(r.fields["acc_g"][k, 0], rel=1e-9)
    pk = out["probes"]["Tip"]["cases"]["Sine"]["transmissibility"]
    assert pk["peak_components"]["y"] == pytest.approx(abs(T[i]), rel=1e-5) and pk["at_Hz"]["y"] == pytest.approx(fj, rel=1e-5)
    cur = s.run("probe_curves", analysis="H", probe="Tip", quantity="acceleration")
    json.dumps(cur, allow_nan=False)
    assert cur["axis"] == "frequency_Hz" and len(cur["values"]) == len(r.frequencies)
    assert set(cur["curves"]) == {"acc_g", "transmissibility", "input_g"}
    mag = np.array(cur["curves"]["transmissibility"]["cases"]["Sine"]["magnitude"])
    assert mag[i, 1] == pytest.approx(abs(T[i]), rel=1e-5)
    r.save(tmp_path / "h.npz")
    back = ResponseResults.load(tmp_path / "h.npz")
    assert np.array_equal(back.probes["Tip"]["transmissibility"], r.probes["Tip"]["transmissibility"], equal_nan=True)
    assert back.summary()["probes"] == r.summary()["probes"]


def test_random_psd_of_a_probe_integrates_to_the_field_rms(tmp_path):
    s = session(tmp_path)
    add(s, "R", "random_vibration", "psd", damping=0.02, points=120)
    s.run("add_load", analysis="R", case="Random", kind="random_base", direction=[0, 1, 0], psd=[[20, 0.01], [3000, 0.01]])
    k = tip_node(s)
    s.run("add_probe", analysis="R", name="Corner", point=list(s._mesh.nodes[k]), quantities=["displacement", "acceleration",
                                                                                                  "von_mises", "stress"])
    s.run("add_probe", analysis="R", name="Tip face", selection="F6", quantities=["acceleration"])
    out = s.run("solve", analysis="R")
    r = s.results("R")
    f = r.frequencies
    d = r.probes["Corner"]
    acc = np.sqrt(trapz(d["acc_psd_g2Hz"][:, :, 0].sum(axis=1), f))
    assert acc == pytest.approx(r.fields["acc_rms_g"][k, 0], rel=1e-9)
    u = np.sqrt(trapz(d["u_psd_mm2Hz"][:, :, 0].sum(axis=1), f))
    assert u == pytest.approx(r.fields["u_rms_mm"][k, 0], rel=1e-9)
    vm = np.sqrt(trapz(d["von_mises_psd_MPa2Hz"][:, 0], f))
    assert vm == pytest.approx(r.fields["von_mises_rms_MPa"][k, 0], rel=1e-9)
    assert vm ** 2 == pytest.approx(r.moments["vm_eq"][k, 0, 0], rel=1e-9)  # m0 of the equivalent stress process
    pk = out["probes"]["Corner"]["cases"]["Random"]
    assert pk["acc_psd_g2Hz"]["rms"] == pytest.approx(acc, rel=1e-5)
    assert pk["acc_psd_g2Hz"]["three_sigma"] == pytest.approx(3 * acc, rel=1e-5)
    miles = pk["acc_psd_g2Hz"]["miles"]
    assert miles["Q"] == pytest.approx(25.0)
    band = f < 1000.0                                                       # the first bending mode (334 Hz) alone
    first = np.sqrt(trapz(d["acc_psd_g2Hz"][band, :, 0].sum(axis=1), f[band]))
    assert miles["f_n_Hz"] == pytest.approx(334.37, rel=1e-3)
    assert miles["grms"] == pytest.approx(first, rel=0.05)                  # Miles = the single-mode part of the RMS
    assert miles["grms_sdof"] == pytest.approx(np.sqrt(0.5 * np.pi * miles["f_n_Hz"] * 25.0 * 0.01), rel=1e-9)
    assert first < acc                                                      # the second mode (2037 Hz) adds the rest
    assert np.allclose(d["input_psd_g2Hz"][:, 0], r.curves["input_psd_g2Hz"][:, 0])
    face = r.probes["Tip face"]["acc_psd_g2Hz"][:, 1, 0]                     # the mean over the tip face nodes moves like the tip
    assert np.sqrt(trapz(face, f)) == pytest.approx(np.sqrt(trapz(d["acc_psd_g2Hz"][:, 1, 0], f)), rel=0.05)
    json.dumps(s.run("probe_curves", analysis="R", probe="Corner", case="Random"), allow_nan=False)


def test_response_spectrum_probe_at_a_node_equals_the_field(tmp_path):
    s = session(tmp_path)
    for comb in ("srss", "cqc"):
        add(s, comb, "response_spectrum", "srs", combination=comb, damping=0.05)
        s.run("add_load", analysis=comb, case="Shock", kind="shock_base", direction=[0, 1, 0], srs=[[10, 100.0], [10000, 100.0]])
        k = tip_node(s)
        s.run("add_probe", analysis=comb, name="Corner", point=list(s._mesh.nodes[k]),
              quantities=["displacement", "acceleration", "von_mises"])
        out = s.run("solve", analysis=comb)
        r = s.results(comb)
        d = r.probes["Corner"]
        assert np.linalg.norm(d["u_mm"][0, :, 0]) == pytest.approx(r.fields["u_mm"][k, 0], rel=1e-9)
        assert d["von_mises_MPa"][0, 0] == pytest.approx(r.fields["von_mises_MPa"][k, 0], rel=1e-9)
        assert out["probes"]["Corner"]["cases"]["Shock"]["u_mm"]["peak"] == pytest.approx(r.fields["u_mm"][k, 0], rel=1e-5)
        # flat 100 g SRS: every mode adds 100 g Gamma_j phi_j, the missing mass 100 g (1 - sum Gamma_j phi_j)
        mr = s.results("Modal")
        gp = mr.gamma[:, 1] * mr.shapes[k, 1, :]
        ref = 100.0 * np.sqrt((gp ** 2).sum() + (1.0 - gp.sum()) ** 2)
        assert d["acc_g"][0, 1, 0] == pytest.approx(ref, rel=1e-9 if comb == "srss" else 0.02)


def _transient(s, type_, **settings):
    s.run("add_analysis", name=type_, type=type_, **settings)
    s.run("add_support", analysis=type_, kind="fixed", selection="F5")
    s.run("add_load", analysis=type_, case="Kick", kind="force", selection="F6", F=[0, 200.0, 0],
          curve={"shape": "half_sine", "duration": 2e-4})
    s.run("add_probe", analysis=type_, name="Corner", point=list(s._mesh.nodes[tip_node(s)]),
          quantities=["displacement", "acceleration", "von_mises", "stress"])
    s.run("add_probe", analysis=type_, name="Root", point=[4.0, 0.0, 5.0], quantities=["von_mises", "stress"])
    s.run("add_probe", analysis=type_, name="Tip face", selection="F6", quantities=["displacement"])
    return s.run("solve", analysis=type_), s.results(type_)


@pytest.mark.parametrize("type_", ["transient", "explicit_dynamics"])
def test_transient_probe_history_at_every_step_equals_the_frames(tmp_path, type_):
    s = session(tmp_path, n=(1, 1, 10))
    nsteps = 40
    out, r = _transient(s, type_, end_time=4e-3, dt=1e-4, frames=8)
    k = tip_node(s)
    d = r.probes["Corner"]
    assert d["u_mm"].shape == (nsteps + 1, 3, 1) and d["acc_g"].shape == (nsteps + 1, 3, 1)
    idx = np.rint(r.times / 1e-4).astype(int)                                # the output frames among the steps
    assert np.allclose(d["u_mm"][idx, :, 0], r.U[k, :, :, 0].T, rtol=1e-12, atol=1e-15)
    assert np.allclose(d["acc_g"][idx, :, 0], r.accel_g[k, :, :, 0].T, rtol=1e-12, atol=1e-12)
    assert np.allclose(d["von_mises_MPa"][idx, 0], r.vm[k, :, 0], rtol=1e-9, atol=1e-9)
    assert np.isclose(np.linalg.norm(d["u_mm"][:, :, 0], axis=1).max(), r.umax[:, 0].max(), rtol=1e-12)   # the corner is the largest
    root = r.probes["Root"]["von_mises_MPa"][:, 0]
    assert root.max() > 0 and set(r.probes["Root"]) == {"von_mises_MPa", "S_MPa"}
    face = r.probes["Tip face"]["u_mm"][idx, :, 0]
    tipn = np.unique(s._mesh.tris[s._mesh.tri_face == 6])
    assert np.allclose(face, r.U[tipn, :, :, 0].mean(axis=0).T, rtol=1e-12, atol=1e-15)
    pk = out["probes"]["Corner"]["cases"]["Kick"]["acc_g"]
    a = np.abs(d["acc_g"][:, 1, 0])
    assert pk["peak_components"]["y"] == pytest.approx(a.max(), rel=1e-5)
    cur = s.run("probe_curves", analysis=type_, probe="Corner", quantity="acc_g")
    json.dumps(cur, allow_nan=False)
    assert cur["axis"] == "time_s" and len(cur["values"]) == nsteps + 1
    r.save(tmp_path / "t.npz")
    back = TransientResults.load(tmp_path / "t.npz")
    assert np.array_equal(back.probes["Root"]["S_MPa"], r.probes["Root"]["S_MPa"])


def test_probe_refusals(tmp_path):
    s = session(tmp_path)
    s.run("add_analysis", name="S")
    s.run("add_support", analysis="S", kind="fixed", selection="F5")
    with pytest.raises(CommandError, match="does not record probes"):
        s.run("add_probe", analysis="S", name="P", point=[4.0, 8.0, 100.0])
    add(s, "H", "harmonic", "sine", f_min=10.0, f_max=100.0, points=5)
    s.run("add_load", analysis="H", case="Sine", kind="sine_base", direction=[0, 1, 0], g=1.0)
    with pytest.raises(Exception, match="either a point or a selection"):
        s.run("add_probe", analysis="H", name="P")
    with pytest.raises(Exception, match="unknown quantity"):
        s.run("add_probe", analysis="H", name="P", point=[4.0, 8.0, 100.0], quantities=["velocity"])
    s.run("add_probe", analysis="H", name="Out", point=[4.0, 8.0, 260.0])
    with pytest.raises(CommandError, match="already"):
        s.run("add_probe", analysis="H", name="Out", point=[4.0, 8.0, 100.0])
    with pytest.raises(Exception, match="outside the mesh"):
        s.run("solve", analysis="H")
    s.project.analysis("H").probes.clear()
    s.run("solve", analysis="H")
    with pytest.raises(CommandError, match="no probe"):
        s.run("probe_curves", analysis="H", probe="Out")


def test_probes_are_saved_with_the_project(tmp_path):
    s = session(tmp_path)
    add(s, "H", "harmonic", "sine", f_min=10.0, f_max=100.0, points=5)
    s.run("add_probe", analysis="H", name="Unit", point=[4.0, 8.0, 150.0], quantities=["acceleration"])
    path = tmp_path / "p.feab.json"
    s.run("save", path=str(path))
    s2 = Session(workdir=tmp_path / "w2", in_process=True)
    s2.run("open", path=str(path))
    pr = s2.project.analysis("H").probes
    assert len(pr) == 1 and pr[0].name == "Unit" and pr[0].quantities == ["acceleration"]
