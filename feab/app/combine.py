"""Commands of the load combinations and envelopes: the EN 1990 category of a load case (`set_case_category`), user
combinations (`add_combination`, `remove_combination`), the generated EN 1990 combinations (`en1990_combinations`) and the
envelope of a field over cases and combinations (`envelope`). The numerics are `feab.post.combinations`."""
from __future__ import annotations

import numpy as np

from feab.app.session import CommandError, Session, command
from feab.model import COMBINED_TYPES, Combination, SchemaError, dump, load


def _case(a, case: str):
    lc = next((c for c in a.cases if c.name == case), None)
    if lc is None:
        raise CommandError(f"analysis {a.name!r} has no load case {case!r}")
    return lc


@command
def set_case_category(self: Session, analysis: str, case: str, category: str, psi_class: str = "A", exclusive: str = "") -> dict:
    """The EN 1990 action of a load case: category permanent | variable | accidental | '' (not combined); `psi_class` of a
    variable action = a class of Table A1.1 (A ... H, snow, snow_high, wind, temperature) or 'psi0,psi1,psi2'; `exclusive` =
    the group of variable cases that never act together (for example the wind directions)."""
    from feab.model.project import ACTION_CATEGORIES
    from feab.post.combinations import CombinationError, psi
    a = self.project.analysis(analysis)
    lc = _case(a, case)
    if category not in ACTION_CATEGORIES:
        raise CommandError(f"category must be one of {', '.join(repr(c) for c in ACTION_CATEGORIES)}")
    old = (lc.category, lc.psi_class, lc.exclusive)
    lc.category, lc.psi_class, lc.exclusive = category, psi_class, exclusive
    if category == "variable":
        try:
            psi(lc)
        except CombinationError as e:
            lc.category, lc.psi_class, lc.exclusive = old
            raise CommandError(str(e)) from None
    return {"case": case, "category": category, "psi_class": psi_class, "exclusive": exclusive}


@command
def add_combination(self: Session, analysis: str, name: str, factors: dict, kind: str = "") -> dict:
    """Add or replace a combination of the load cases of a static or shell_static analysis: `factors` = {load case: factor}. The results
    get it as one more case (superposition)."""
    from feab.post.combinations import CombinationError, check
    a = self.project.analysis(analysis)
    if a.type not in COMBINED_TYPES:
        raise CommandError(f"analysis {analysis!r} is {a.type}: combinations superpose a linear static analysis")
    try:
        c = load(Combination, {"name": name, "factors": factors, "kind": kind}, f"combination {name}")
        rest = [x for x in a.combinations if x.name != name]
        check([*rest, c], [lc.name for lc in a.cases])
    except (SchemaError, CombinationError) as e:
        raise CommandError(str(e)) from None
    a.combinations = [*rest, c]
    return dump(c)


@command
def remove_combination(self: Session, analysis: str, name: str = "") -> dict:
    """Remove a combination ('' = all of them)."""
    a = self.project.analysis(analysis)
    before = len(a.combinations)
    a.combinations = [c for c in a.combinations if name and c.name != name]
    if before == len(a.combinations):
        raise CommandError(f"analysis {analysis!r} has no combination {name!r}")
    return {"removed": before - len(a.combinations), "left": len(a.combinations)}


@command(results=COMBINED_TYPES)
def en1990_combinations(self: Session, analysis: str, sets: str = "uls,characteristic,frequent,quasi_permanent",
                        expression: str = "6.10", gamma_G_sup: float = 1.35, gamma_G_inf: float = 1.0, gamma_Q: float = 1.5,
                        xi: float = 0.85, accidental_psi: str = "psi1", replace: bool = True) -> dict:
    """Generate the EN 1990 combinations of a static analysis from the categories of its load cases (`set_case_category`):
    `sets` = uls (6.10, or 6.10a / 6.10b with expression '6.10ab' and xi), accidental (6.11b, the leading variable with psi1
    or psi2), characteristic, frequent, quasi_permanent (6.14b - 6.16b). Every variable action is taken as unfavourable and
    permanent actions all with gamma_G_sup or all with gamma_G_inf. `replace` = drop the generated combinations of before
    (user combinations stay)."""
    from feab.post.combinations import KINDS, CombinationError, check, en1990
    a = self.project.analysis(analysis)
    if a.type not in COMBINED_TYPES:
        raise CommandError(f"analysis {analysis!r} is {a.type}: combinations superpose a linear static analysis")
    try:
        gen = en1990(a.cases, [s.strip() for s in sets.split(",") if s.strip()], expression, gamma_G_sup, gamma_G_inf,
                     gamma_Q, xi, accidental_psi)
        keep = [c for c in a.combinations if not (replace and c.kind in KINDS.values())]
        new = [Combination(**c) for c in gen]
        check([*keep, *new], [lc.name for lc in a.cases])
    except CombinationError as e:
        raise CommandError(str(e)) from None
    a.combinations = [*keep, *new]
    counts: dict[str, int] = {}
    for c in new:
        counts[c.kind] = counts.get(c.kind, 0) + 1
    return {"added": len(new), "by_kind": counts, "combinations": [dump(c) for c in new]}


@command(readonly=True, results=COMBINED_TYPES)
def envelope(self: Session, analysis: str, field: str = "", over: str = "combinations", kind: str = "", largest: bool = True,
             top: int = 5) -> dict:
    """The envelope of a nodal field of a solved static analysis: per node the largest (or smallest) value over the cases
    `over` = combinations | cases | all, only the combinations of `kind` (for example 'ULS') when given. Returns the extreme,
    its node and governing case, the `top` governing cases with the number of nodes they govern and the value range."""
    from feab.app.results_api import _field_name, view_and_mesh
    from feab.post.combinations import envelope as env
    view, mesh, res = view_and_mesh(self, analysis)
    if view.kind != "static":
        raise CommandError(f"analysis {analysis!r}: an envelope needs a static result")
    combos = {c["name"]: c.get("kind", "") for c in (res.info.get("combinations") or [])}
    if over == "combinations":
        names = [n for n in view.cases if n in combos]
    elif over == "cases":
        names = [n for n in view.cases if n not in combos]
    elif over == "all":
        names = list(view.cases)
    else:
        raise CommandError("over must be combinations, cases or all")
    if kind:
        names = [n for n in names if combos.get(n, "") == kind]
    if not names:
        raise CommandError(f"analysis {analysis!r}: no {over} to envelope" + (f" of the kind {kind!r}" if kind else ""))
    name = _field_name(view, field)
    idx = [view.cases.index(n) for n in names]
    V = np.stack([view.field(name, k) for k in idx], axis=1)
    e, g = env(V, largest)
    i = int(np.argmax(e) if largest else np.argmin(e))
    gov, cnt = np.unique(g, return_counts=True)
    order = np.argsort(-cnt)[:max(int(top), 1)]
    return {"analysis": analysis, "field": name, "over": over, "kind": kind, "largest": largest, "cases": len(names),
            "extreme": float(e[i]), "node": i, "point": [float(x) for x in mesh.nodes[i]], "governing": names[int(g[i])],
            "range": [float(np.nanmin(e)), float(np.nanmax(e))],
            "governing_cases": [{"case": names[int(gov[j])], "nodes": int(cnt[j])} for j in order]}
