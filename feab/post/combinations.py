"""Load combinations (EN 1990) and envelopes of linear results.

Superposition: a combination of a linear static analysis is the sum of factor x case of the displacements, the stress
tensors, the temperature changes and the reactions; the von Mises stress (not linear) is computed from the combined
tensor. The combinations are appended to the cases of the results, so every result tool (fields, overview, hot spots,
report, fatigue) sees them as cases.

EN 1990 generator (`en1990`): the cases carry an action category (permanent G, variable Q with the psi class of Table
A1.1, accidental A) and, for variable actions that never act together, an exclusive group. Every variable action is taken
as unfavourable (it is either present with its factor or the combination with it absent exists too):
- ULS (STR/GEO, 6.10): gamma_G,sup or gamma_G,inf x all G + gamma_Q Q_lead + gamma_Q psi0 Q_accompanying, one combination per
  leading action and per choice of G; 6.10a / 6.10b (expression "6.10ab"): gamma_G G + gamma_Q psi0 sum Q, and
  xi gamma_G G + gamma_Q Q_lead + gamma_Q psi0 Q_acc; G alone (sup and inf).
- accidental (6.11b): G + A_d + psi1 Q_lead + psi2 Q_acc (psi1 or psi2 for the leading one: setting).
- SLS characteristic (6.14b): G + Q_lead + psi0 Q_acc; frequent (6.15b): G + psi1 Q_lead + psi2 Q_acc; quasi-permanent
  (6.16b): G + psi2 sum Q.
An exclusive group takes one of its cases at a time: the accompanying actions run over every choice of one case per group.
"""
from __future__ import annotations

import dataclasses as dc
import itertools

import numpy as np

from feab.model.schema import MAX_NAME

# EN 1990 Table A1.1 (buildings): psi0, psi1, psi2
PSI = {"A": (0.7, 0.5, 0.3), "B": (0.7, 0.5, 0.3), "C": (0.7, 0.7, 0.6), "D": (0.7, 0.7, 0.6), "E": (1.0, 0.9, 0.8),
       "F": (0.7, 0.7, 0.6), "G": (0.7, 0.5, 0.3), "H": (0.0, 0.0, 0.0), "snow": (0.5, 0.2, 0.0), "snow_high": (0.7, 0.5, 0.2),
       "wind": (0.6, 0.2, 0.0), "temperature": (0.6, 0.5, 0.0)}
SETS = ("uls", "accidental", "characteristic", "frequent", "quasi_permanent")
KINDS = {"uls": "ULS", "accidental": "ULS accidental", "characteristic": "SLS characteristic", "frequent": "SLS frequent",
         "quasi_permanent": "SLS quasi-permanent"}
MAX_COMBINATIONS = 2000


class CombinationError(ValueError):
    pass


def psi(case) -> tuple[float, float, float]:
    """(psi0, psi1, psi2) of a variable case: its class of Table A1.1 or three numbers 'psi0,psi1,psi2'."""
    c = (case.psi_class or "A").strip()
    if c in PSI:
        return PSI[c]
    try:
        v = tuple(float(x) for x in c.split(","))
    except ValueError:
        v = ()
    if len(v) != 3 or not all(0.0 <= x <= 1.0 for x in v):
        raise CombinationError(f"load case {case.name!r}: psi class {c!r} is neither one of {', '.join(PSI)} nor 'psi0,psi1,psi2'")
    return v


def _choices(variables: list) -> list[list]:
    """Every set of variable cases that may act together: at most one case of each exclusive group."""
    groups: dict[str, list] = {}
    free = []
    for c in variables:
        (groups.setdefault(c.exclusive, []) if c.exclusive else free).append(c)
    out = []
    for pick in itertools.product(*groups.values()):
        out.append([*free, *pick])
    return out or [free]


def en1990(cases: list, sets=("uls", "characteristic", "frequent", "quasi_permanent"), expression: str = "6.10",
           gamma_G_sup: float = 1.35, gamma_G_inf: float = 1.0, gamma_Q: float = 1.5, xi: float = 0.85,
           accidental_psi: str = "psi1") -> list[dict]:
    """The combinations of the cases by EN 1990 -> [{"name", "factors", "kind"}] (factors of the cases, zeros left out)."""
    unknown = [s for s in sets if s not in SETS]
    if unknown:
        raise CombinationError(f"unknown combination set(s) {unknown}; known: {', '.join(SETS)}")
    if expression not in ("6.10", "6.10ab"):
        raise CombinationError("expression must be 6.10 or 6.10ab")
    if accidental_psi not in ("psi1", "psi2"):
        raise CombinationError("accidental_psi must be psi1 or psi2")
    G = [c for c in cases if c.category == "permanent"]
    Q = [c for c in cases if c.category == "variable"]
    A = [c for c in cases if c.category == "accidental"]
    if not G and not Q:
        raise CombinationError("no load case has the category permanent or variable (set LoadCase.category)")
    ps = {c.name: psi(c) for c in Q}
    out: list[dict] = []
    seen: set = set()

    def add(kind, label, f):
        f = {k: round(v, 12) for k, v in f.items() if v != 0.0}
        key = (kind, tuple(sorted(f.items())))
        if not f or key in seen:
            return
        seen.add(key)
        name = f"{KINDS[kind]} {len([o for o in out if o['kind'] == KINDS[kind]]) + 1}: {label}"
        if len(name) > MAX_NAME:                        # many cases: the label is cut, the number keeps the name unique
            name = name[:MAX_NAME - 3].rstrip() + "..."
        out.append({"name": name, "factors": f, "kind": KINDS[kind]})
        if len(out) > MAX_COMBINATIONS:
            raise CombinationError(f"more than {MAX_COMBINATIONS} combinations: group the cases or use exclusive groups")

    def g(factor):
        return {c.name: factor for c in G}

    def label(lead, acc):
        return " + ".join([*(["G"] if G else []), *([lead.name] if lead is not None else []), *(c.name for c in acc)])

    sets_ = []
    for choice in _choices(Q):
        leads = choice or [None]
        for lead in leads:
            acc = [c for c in choice if c is not lead]
            sets_.append((lead, acc))
    for st in sets:
        if st == "uls":
            for lead, acc in sets_:
                for gG, sup in ((gamma_G_sup, True), (gamma_G_inf, False)):
                    if expression == "6.10":
                        f = g(gG)
                        if lead is not None:
                            f[lead.name] = gamma_Q
                        f.update({c.name: gamma_Q * ps[c.name][0] for c in acc})
                        add("uls", label(lead, acc), f)
                    else:                               # 6.10a and 6.10b
                        fa = g(gG)
                        fa.update({c.name: gamma_Q * ps[c.name][0] for c in [*([lead] if lead else []), *acc]})
                        add("uls", "6.10a " + label(lead, acc), fa)
                        fb = g(xi * gG if sup else gG)
                        if lead is not None:
                            fb[lead.name] = gamma_Q
                        fb.update({c.name: gamma_Q * ps[c.name][0] for c in acc})
                        add("uls", "6.10b " + label(lead, acc), fb)
            for gG in (gamma_G_sup, gamma_G_inf):
                add("uls", "G", g(gG))
        elif st == "accidental":
            k = 1 if accidental_psi == "psi1" else 2
            for ad in A:
                for lead, acc in sets_:
                    f = g(1.0)
                    f[ad.name] = 1.0
                    if lead is not None:
                        f[lead.name] = ps[lead.name][k]
                    f.update({c.name: ps[c.name][2] for c in acc})
                    add("accidental", f"{ad.name} + " + label(lead, acc), f)
        elif st == "characteristic":
            for lead, acc in sets_:
                f = g(1.0)
                if lead is not None:
                    f[lead.name] = 1.0
                f.update({c.name: ps[c.name][0] for c in acc})
                add("characteristic", label(lead, acc), f)
        elif st == "frequent":
            for lead, acc in sets_:
                f = g(1.0)
                if lead is not None:
                    f[lead.name] = ps[lead.name][1]
                f.update({c.name: ps[c.name][2] for c in acc})
                add("frequent", label(lead, acc), f)
        else:
            for choice in _choices(Q):
                f = g(1.0)
                f.update({c.name: ps[c.name][2] for c in choice})
                add("quasi_permanent", label(None, choice), f)
    return out


def check(combinations: list, case_names: list[str]) -> None:
    """`feab.model.project.check_combinations` as a CombinationError."""
    from feab.model.project import check_combinations
    from feab.model.schema import SchemaError
    try:
        check_combinations(combinations, case_names)
    except SchemaError as e:
        raise CombinationError(str(e)) from None


def matrix(combinations: list, case_names: list[str]) -> np.ndarray:
    """(nc, k) factors: column j = combination j over the cases."""
    W = np.zeros((len(case_names), len(combinations)))
    for j, c in enumerate(combinations):
        for k, v in c.factors.items():
            W[case_names.index(k), j] = float(v)
    return W


def append_static(res, combinations: list):
    """StaticResults with the combinations appended as cases (superposition)."""
    from feab.kernel.recovery import von_mises
    if not combinations:
        return res
    W = matrix(combinations, res.case_names)
    U = np.concatenate([res.U, np.einsum("ijc,ck->ijk", res.U, W)], axis=2)
    S = np.concatenate([res.S, np.einsum("ijc,ck->ijk", res.S, W)], axis=2)
    vm = np.concatenate([res.vm, von_mises(S[:, :, len(res.case_names):])], axis=1)
    dT = None if res.dT is None else np.concatenate([res.dT, res.dT @ W], axis=1)
    reactions, equilibrium = dict(res.reactions), dict(res.equilibrium)
    for c in combinations:
        sup: dict = {}
        for k, v in c.factors.items():
            for lab, r in res.reactions[k].items():
                sup[lab] = sup.get(lab, 0.0) + v * np.asarray(r, float)
        reactions[c.name] = {lab: [float(x) for x in r] for lab, r in sup.items()}
        equilibrium[c.name] = max(res.equilibrium[k] for k in c.factors)
    info = {**res.info, "combinations": [{"name": c.name, "factors": dict(c.factors), "kind": c.kind} for c in combinations]}
    extra = {}
    if getattr(res, "side_S", None) is not None:          # the per-part stresses at the shared nodes: superposed as well
        extra["side_S"] = np.concatenate([res.side_S, np.einsum("ijc,ck->ijk", res.side_S, W)], axis=2)
    return dc.replace(res, case_names=[*res.case_names, *(c.name for c in combinations)], U=U, S=S, vm=vm,
                      reactions=reactions, equilibrium=equilibrium, info=info, dT=dT, **extra)


def envelope(values: np.ndarray, largest: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """(the envelope (n,), the index of the governing case (n,)) of nodal values (n, nc)."""
    idx = np.argmax(values, axis=1) if largest else np.argmin(values, axis=1)
    return np.take_along_axis(values, idx[:, None], axis=1)[:, 0], idx
