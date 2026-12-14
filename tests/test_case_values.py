"""Values of held DOFs per load case (`Context.set_case_values`): remote_displacement and case_displacement change the value
that a remote_support / displacement support prescribes, step by step in nonlinear_static (one *BOUNDARY per step).

Reference: the own linear static solution with the support value of the last step (a linear material, small
displacements: the path does not matter)."""
import numpy as np
import pytest

from feab.analyses import nonlinear_static as nls
from feab.analyses import static
from feab.backends import calculix
from feab.backends.calculix import nonlinear as ccxnl
from feab.discrete import DiscretizationError, build
from feab.model import Analysis, LoadCase, Project, Selection, load_feature
from tests.helpers import box_mesh

CCX = calculix.find_ccx()
needs_ccx = pytest.mark.skipif(CCX is None, reason="CalculiX (ccx) not found: set FEAB_CCX")
LIFT = 0.01


def model(kind: str, supports, cases, mesh=None, **settings):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": 210000.0, "nu": 0.3}]}')
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    a = Analysis(name="A", type=kind, supports=[load_feature(s) for s in supports],
                 cases=[LoadCase(name=n, loads=[load_feature(x) for x in ls]) for n, ls in cases.items()])
    a.settings = dict(settings)
    p.analyses = [a]
    return p, a, mesh if mesh is not None else box_mesh((10, 10, 20), (2, 2, 4))


SUP = [{"kind": "fixed", "selection": "F5"},
       {"kind": "remote_support", "selection": "F6", "ux": None, "uy": None, "uz": 0.0}]      # the head: uz held, rest free
PUSH = {"kind": "remote_force", "selection": "F6", "F": [10.0, 0, 0], "behavior": "rigid"}
CASES = {"Hold": [{"kind": "remote_displacement", "selection": "F6", "uz": 0.0}, PUSH],
         "Lift": [{"kind": "remote_displacement", "selection": "F6", "uz": LIFT}, PUSH]}


def test_case_values_reach_the_arrays_and_the_deck(tmp_path):
    p, a, mesh = model("nonlinear_static", SUP, CASES, sequence="Hold*1, Lift*1")
    dm = build(p, mesh, a, "structural", None, {**nls.SETTINGS, **a.settings})
    xg = dm.arrays["case_extra_g"]
    held = np.nonzero(dm.arrays["con_extra_fixed"])[0]
    assert len(held) == 1 and xg[held[0]].tolist() == [0.0, LIFT] and dm.info["case_values"] == {"Hold": 1, "Lift": 1}
    seq = ccxnl.parse_sequence("Hold*1, Lift*1", dm.case_names)
    ccxnl.write_nonlinear_deck(dm, tmp_path / "x.inp", seq, [None])
    txt = (tmp_path / "x.inp").read_text(encoding="ascii")
    ref = f"{len(dm.nodes) + held[0] // 3 + 1}, 3, 3, "
    vals = [ln[len(ref):] for ln in txt.splitlines() if ln.startswith(ref)]
    assert [float(v) for v in vals] == [0.0, LIFT]                     # one value per step


def test_refusals():
    # a load case can only change the value of a held component
    bad = {"Lift": [{"kind": "remote_displacement", "selection": "F6", "ux": 1.0}, PUSH]}
    p, a, mesh = model("nonlinear_static", SUP, bad)
    with pytest.raises(DiscretizationError, match="not held by a support"):
        build(p, mesh, a, "structural", None, dict(nls.SETTINGS))
    # it needs the remote_support at the same point
    bad = {"Lift": [{"kind": "remote_displacement", "selection": "F6", "point": [0, 0, 0], "uz": 1.0}, PUSH]}
    p, a, mesh = model("nonlinear_static", SUP, bad)
    with pytest.raises(DiscretizationError, match="no remote_support"):
        build(p, mesh, a, "structural", None, dict(nls.SETTINGS))
    # one linear factorization for all cases: a value per case is a step-wise feature
    p, a, mesh = model("static", SUP, CASES)
    with pytest.raises(DiscretizationError, match="step-wise analysis"):
        build(p, mesh, a)


def test_check_setup_knows_the_shared_reference_point(tmp_path):
    from feab.app.checks import _shared_reference
    sup = load_feature({"kind": "remote_support", "selection": "Head", "ux": None, "uy": None, "uz": 5.5})
    moment = load_feature({"kind": "remote_force", "selection": "Head", "M": [0, -16.21, 0], "behavior": "rigid"})
    assert _shared_reference(moment, sup, "Head") == []               # the moment acts on free rotations: no warning
    push = load_feature({"kind": "remote_force", "selection": "Head", "F": [1.0, 0, 2.0]})
    assert _shared_reference(push, sup, "Head") == ["Fz"]
    other = load_feature({"kind": "remote_force", "selection": "Head", "F": [0, 0, 2.0], "point": [0, 0, 1.0]})
    assert _shared_reference(other, sup, "Head") is None             # another point: the general check


@pytest.mark.slow
@needs_ccx
def test_remote_displacement_changes_from_step_to_step_in_calculix():
    """Step 1 holds the head at uz = 0 under the push, step 2 lifts it to LIFT: the last step equals the linear static
    solution with the support at LIFT; the first one has the head at 0."""
    p, a, mesh = model("nonlinear_static", SUP, CASES, sequence="Hold*1, Lift*1")
    dm = build(p, mesh, a, "structural", None, {**nls.SETTINGS, **a.settings})
    r = nls.solve(dm)
    top = np.isclose(mesh.nodes[:, 2], 20.0)
    assert np.abs(r.U[top, 2, 0].mean()) < 1e-9
    assert r.U[top, 2, 1].mean() == pytest.approx(LIFT, rel=1e-6)
    sup = [SUP[0], {**SUP[1], "uz": LIFT}]
    p0, a0, _ = model("static", sup, {"Lift": [PUSH]})
    r0 = static.solve(build(p0, mesh, a0))
    assert r.U[:, :, 1] == pytest.approx(r0.U[:, :, 0], abs=2e-6 * np.abs(r0.U).max())
    assert max(r.equilibrium.values()) < 1e-6


@pytest.mark.slow
@needs_ccx
def test_case_displacement_of_a_plain_support():
    sup = [{"kind": "fixed", "selection": "F5"}, {"kind": "displacement", "selection": "F6", "uz": 0.0}]
    cases = {"Zero": [{"kind": "case_displacement", "selection": "F6", "uz": 0.0}],
             "Pull": [{"kind": "case_displacement", "selection": "F6", "uz": LIFT}]}
    p, a, mesh = model("nonlinear_static", sup, cases, sequence="Zero*1, Pull*1")
    r = nls.solve(build(p, mesh, a, "structural", None, {**nls.SETTINGS, **a.settings}))
    top = np.isclose(mesh.nodes[:, 2], 20.0)
    assert np.abs(r.U[top, 2, 0]).max() < 1e-12 and r.U[top, 2, 1] == pytest.approx(LIFT)


@pytest.mark.slow
@needs_ccx
def test_output_times_and_the_reference_history():
    """Extra frames inside the steps (*TIME POINTS): the lift ramps from the end of the step before, so at t = 1.5 the
    head is at LIFT / 2; the reference point is printed after every increment."""
    p, a, mesh = model("nonlinear_static", SUP, CASES, sequence="Hold*1, Lift*1", nlgeom=1.0, output_times="0.5, 1.5",
                       initial_increment=0.25, max_increment=0.25)
    dm = build(p, mesh, a, "structural", None, {**nls.SETTINGS, **a.settings})
    r = nls.solve(dm)
    assert r.case_names == ["Step 1: Hold x1 @ t = 0.5", "Step 1: Hold x1", "Step 2: Lift x1 @ t = 1.5", "Step 2: Lift x1"]
    top = np.isclose(mesh.nodes[:, 2], 20.0)
    assert r.U[top, 2, 2].mean() == pytest.approx(LIFT / 2, rel=1e-6) and r.U[top, 2, 3].mean() == pytest.approx(LIFT, rel=1e-6)
    assert r.info["frame_times"] == [0.5, 1.0, 1.5, 2.0] and max(r.equilibrium.values()) < 1e-4
    hist = next(iter(r.info["reference_history"].values()))
    t = [h["time"] for h in hist]
    assert t == sorted(t) and len(t) >= 8 and {0.5, 1.0, 1.5, 2.0} <= set(t)
    assert hist[-1]["U"][2] == pytest.approx(LIFT) and len(hist[-1]["UR"]) == 3 and "RF" in hist[-1]
    assert r.info["rigid_bodies"] == 1                                 # NLGEOM: the head is a *RIGID BODY


@pytest.mark.slow
@needs_ccx
@pytest.mark.parametrize("rigid", ["rigid_body", "equations"])
def test_rigid_body_follows_a_large_rotation_exactly(rigid):
    """The top face turned by 0.2 rad about z through its centre: *RIGID BODY moves every face node on the exact circle
    (R - I) r; the linear equations give theta x r (off by r (1 - cos theta) = 2 % of r)."""
    th = 0.2
    sup = [{"kind": "fixed", "selection": "F5"},
           {"kind": "remote_support", "selection": "F6", "rx": 0.0, "ry": 0.0, "rz": th}]
    p, a, mesh = model("nonlinear_static", sup, {"Turn": [{"kind": "force", "selection": "F6", "F": [0, 0, 1e-3]}]},
                       nlgeom=1.0, rigid_faces=rigid, initial_increment=0.1, max_increment=0.1)
    r = nls.solve(build(p, mesh, a, "structural", None, {**nls.SETTINGS, **a.settings}))
    top = np.isclose(mesh.nodes[:, 2], 20.0)
    x = mesh.nodes[top, :2] - [5.0, 5.0]
    c, s = np.cos(th), np.sin(th)
    exact = np.column_stack([c * x[:, 0] - s * x[:, 1], s * x[:, 0] + c * x[:, 1]]) - x
    err = np.abs(r.U[top, :2, 0] - exact).max()
    if rigid == "rigid_body":
        assert err < 1e-6 * np.abs(exact).max()
    else:
        assert err > 1e-2 * np.abs(exact).max()
