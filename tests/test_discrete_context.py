"""Context.fix: a DOF held by two supports (faces that share an edge) keeps the first owner and the first value; another
value makes one warning per pair of supports."""
import numpy as np

from feab.analyses import heat
from feab.discrete import Context, build
from feab.model import Analysis, Project, Selection, load_feature
from feab.analyses import static
from tests.helpers import box_mesh


def test_a_dof_held_by_two_supports_keeps_the_first_value_and_warns():
    ctx = Context(Project(), box_mesh((2.0, 2.0, 2.0), (1, 1, 1)), 1)
    nodes = np.array([0, 1, 2])
    ctx.fix("A", nodes, (0, 1), (0.5, 0.0))
    ctx.fix("B", nodes[1:], (0,), (0.5 * (1 + 1e-14),))            # the same value (to rounding): the first owner stays
    assert list(ctx.owner[[3 * 1, 3 * 2]]) == [0, 0] and ctx.g[3 * 1] == 0.5 and ctx.fixed[[3, 6]].all()
    ctx.fix("C", np.array([1, 3]), (2,), (7.0,))                    # another component of a shared node: no conflict
    assert ctx.g[3 * 1 + 2] == 7.0 and ctx.owner[3 * 1 + 2] == 2
    assert ctx.warnings == []
    ctx.fix("D", nodes[:2], (0,), (0.25,))                          # another value: the first one stays, a warning
    assert list(ctx.g[[0, 3]]) == [0.5, 0.5] and list(ctx.owner[[0, 3]]) == [0, 0] and ctx.owner[3 * 2] == 0
    ctx.fix("E", np.array([2]), (1,), (1e-3,))                      # also a value against the 0 of a plain fixed support
    assert ctx.g[3 * 2 + 1] == 0.0 and ctx.owner[3 * 2 + 1] == 0
    ctx.fix("F", nodes, (0, 1), (0.5, 0.0))                          # a repeated support with its own values is fine
    assert ctx.g[3 * 2] == 0.5 and ctx.owner[3 * 2] == 0
    w = ctx.warnings                                                 # one text per pair of supports, not per node or component
    assert len(w) == 2
    assert "'A' and 'D' prescribe different values (0.5 and 0.25) at 2 shared node(s)" in w[0] and "'A' (the first) is kept" in w[0]
    assert "'A' and 'E' prescribe different values (0 and 0.001) at 1 shared node(s)" in w[1]


def test_two_temperatures_on_a_shared_edge_keep_the_first():
    ctx = Context(Project(), box_mesh((2.0, 2.0, 2.0), (1, 1, 1)), 1, "thermal")
    ctx.fix("hot", np.array([0, 1]), values=(120.0,))
    ctx.fix("hot again", np.array([1]), values=(120.0,))
    assert ctx.warnings == []
    ctx.fix("cold", np.array([1, 2, 3]), values=(20.0,), curve={"kind": "ramp"})
    assert list(ctx.g[:4]) == [120.0, 120.0, 20.0, 20.0] and list(ctx.owner[:4]) == [0, 0, 2, 2]
    assert list(ctx.g_curve[:4]) == [-1, -1, 0, 0]                  # the shared node keeps the curve of its first value too
    assert len(ctx.warnings) == 1 and "'hot' and 'cold' prescribe different values (120 and 20) at 1 shared node(s)" in ctx.warnings[0]


def _project(type_, supports):
    p = Project.from_json('{"materials": [{"name": "Steel", "E": 210000, "rho": 7.85e-9, "k": 50, "cp": 460, "alpha": 1.2e-5}]}')
    p.selections = [Selection(name=f"F{i}", faces=[i]) for i in range(1, 7)]
    p.analyses = [Analysis(name="A", type=type_, supports=[load_feature(s) for s in supports], cases=[], settings={})]
    return p


def test_the_warning_reaches_the_result_info():
    m = box_mesh((10.0, 10.0, 40.0), (2, 2, 4))
    p = _project("heat", [{"kind": "temperature", "selection": "F5", "value": 20}, {"kind": "temperature", "selection": "F6", "value": 120},
                          {"kind": "temperature", "selection": "F1", "value": 300}])      # F1 shares an edge with F5 and with F6
    dm = build(p, m, p.analyses[0], "thermal", None, dict(heat.SETTINGS))
    assert len(dm.info["warnings"]) == 2 and all("different values" in w for w in dm.info["warnings"])
    assert any("'F5'" in w and "'F1'" in w for w in dm.info["warnings"]) and any("'F6'" in w and "'F1'" in w for w in dm.info["warnings"])
    assert heat.solve(dm).info["warnings"] == dm.info["warnings"]
    q = _project("static", [{"kind": "fixed", "selection": "F5"}, {"kind": "displacement", "selection": "F1", "ux": 0.1}])
    dm = build(q, m, q.analyses[0], "structural", None, dict(static.SETTINGS))
    assert len(dm.info["warnings"]) == 1 and "'F5' and 'F1'" in dm.info["warnings"][0]
    assert static.solve(dm).info["warnings"] == dm.info["warnings"]
