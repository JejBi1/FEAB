"""Local elastic-plastic stress and strain from a linear-elastic result: the notch rules of Neuber and Glinka on the monotonic
stress-strain curve of the material.

Curve: eps(s) = s / E + eps_p(s), eps_p piecewise linear in s: bilinear from the yield stress Re and the tangent modulus Et
(hardening modulus H = E Et / (E - Et), eps_p = (s - Re) / H above Re; Et = 0 = perfectly plastic), or the table
`plastic_curve` (stress, plastic strain) with its first plastic strain 0; beyond its last point the last slope continues
(a flat last segment = perfectly plastic there).

e = the elastic (pseudo-elastic) equivalent stress of the linear result (von Mises: the uniaxial curve with the equivalent
stress, a simplification of the multiaxial rules):
  Neuber (1961):  s eps(s) = e^2 / E
  Glinka (ESED, Molski and Glinka 1981):  int_0^s s' d eps(s') = s^2 / (2 E) + int_0^s s' d eps_p = e^2 / (2 E)
Neuber gives the larger strain (the upper bound of the two). Both hold for a local plastic zone in an elastic surrounding:
when the stress of a whole section exceeds the yield (net section yield), they do not apply.

Temperature-dependent materials (nodal temperatures T given): the yield of a node is Re(T), and the curve of a peak is that
of E(T), Re(T), Rm(T) at its temperature (`at_temperature`; a plastic_curve is scaled to the yield Re(T)).
"""
from __future__ import annotations

import dataclasses as dc

import numpy as np


class PlasticityError(ValueError):
    pass


def curve(material) -> tuple[np.ndarray, np.ndarray]:
    """(stresses s_i (k,), plastic strains p_i (k,)) of the piecewise linear eps_p(s), starting at the yield stress."""
    if material.plastic_curve:
        t = np.asarray(material.plastic_curve, float)
        if t[0, 1] != 0.0 or np.any(np.diff(t[:, 0]) < 0) or np.any(np.diff(t[:, 1]) <= 0):
            raise PlasticityError(f"material {material.name!r}: plastic_curve must start at plastic strain 0 and rise in both "
                                  "columns (stress not decreasing)")
        return t[:, 0], t[:, 1]
    if not material.Re > 0:
        raise PlasticityError(f"material {material.name!r} has no yield strength Re and no plastic_curve")
    E, Et = material.E, material.plastic_Et
    if Et >= E:
        raise PlasticityError(f"material {material.name!r}: plastic_Et must be below E")
    if Et == 0.0:
        return np.array([material.Re, material.Re]), np.array([0.0, 1.0])     # flat: perfectly plastic
    H = E * Et / (E - Et)
    return np.array([material.Re, material.Re + H]), np.array([0.0, 1.0])


def at_temperature(material, T: float):
    """A copy of the material with E, Re and Rm of its temperature table at T (a plastic_curve scaled to the yield Re(T));
    the material itself without a table."""
    from feab.kernel import temperature as kt
    tab = material.temperature_table
    if not tab:
        return material
    Re = kt.property_at(tab, "Re", material.Re, T)
    curve_ = material.plastic_curve
    if curve_ and kt.given(tab, "Re") and curve_[0][0] > 0:
        curve_ = [(s * Re / curve_[0][0], e) for s, e in curve_]
    return dc.replace(material, E=kt.property_at(tab, "E", material.E, T), Re=Re, Rm=kt.property_at(tab, "Rm", material.Rm, T),
                      plastic_curve=curve_)


def _plastic(s, S, P):
    """eps_p(s) and int_0^s s' d eps_p of the piecewise linear table (S, P), the last slope continued."""
    s = np.asarray(s, float)
    ep = np.zeros_like(s)
    w = np.zeros_like(s)
    for i in range(len(S) - 1):
        a, b, dp = S[i], S[i + 1], P[i + 1] - P[i]
        if b <= a:
            continue
        last = i == len(S) - 2
        hi = s if last else np.minimum(s, b)
        on = s > a
        lo_ = np.where(on, a, 0.0)
        hi_ = np.where(on, hi, 0.0)
        ep += np.where(on, (hi_ - lo_) * dp / (b - a), 0.0)
        w += np.where(on, (hi_ ** 2 - lo_ ** 2) / 2 * dp / (b - a), 0.0)
    return ep, w


def local(e: np.ndarray, E: float, S: np.ndarray, P: np.ndarray, rule: str) -> dict:
    """Local stress, total and plastic strain of the elastic stresses e (n,) by `rule` ('neuber' | 'glinka')."""
    e = np.abs(np.asarray(e, float))
    flat_at = None
    if len(S) >= 2 and S[-1] <= S[-2] + 1e-12 * max(S[-1], 1.0):       # perfectly plastic last segment
        flat_at = float(S[-1])
    target = e * e / E if rule == "neuber" else e * e / (2 * E)

    def lhs(s):
        ep, w = _plastic(s, S, P)
        return s * (s / E + ep) if rule == "neuber" else s * s / (2 * E) + w
    hi = np.maximum(e, 1e-300)                                  # the local stress never exceeds the elastic one
    if flat_at is not None:
        hi = np.minimum(hi, flat_at)
    lo = np.zeros_like(e)
    for _ in range(200):                                       # bisection: lhs rises with s
        mid = 0.5 * (lo + hi)
        up = lhs(mid) < target
        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
        if np.all(hi - lo <= 1e-12 * np.maximum(e, 1.0)):
            break
    s = 0.5 * (lo + hi)
    ep, w = _plastic(s, S, P)
    eps = s / E + ep
    if flat_at is not None:                                    # on the plateau the rule sets the strain
        on = lhs(np.full_like(s, flat_at)) < target * (1 - 1e-12)
        if np.any(on):
            s = np.where(on, flat_at, s)
            if rule == "neuber":
                eps = np.where(on, target / np.maximum(s, 1e-300), eps)
            else:
                w0 = flat_at ** 2 / (2 * E) + _plastic(np.array([flat_at]), S, P)[1][0]
                eps = np.where(on, flat_at / E + _plastic(np.array([flat_at]), S, P)[0][0]
                               + (target - w0) / max(flat_at, 1e-300), eps)
    return {"stress": s, "strain": eps, "plastic_strain": np.maximum(eps - s / E, 0.0)}


def assess(vm: np.ndarray, part: np.ndarray, materials: list, peaks, strain_limit: float = 0.0,
           zone_limit: float = 0.05, T: np.ndarray | None = None) -> tuple[list[dict], dict[int, float]]:
    """Rows of the peak nodes `peaks(values) -> nodes` of the elastic von Mises stresses vm (n,) above the yield of their
    part (`part` (n,) index into `materials`, -1 = none), and {part: share of its nodes above the yield} for the parts above
    `zone_limit`. The yield of a part = the start of its curve (Re, or the first stress of its plastic_curve, which
    replaces Re as in `nonlinear_static`); with nodal temperatures T (n,) and a
    temperature table: Re(T) of every node and the curve at the temperature of the peak (`at_temperature`)."""
    curves, ys = [], []
    for m in materials:
        try:
            S, P = curve(m)
            curves.append((S, P))
            ys.append(float(S[0]))
        except PlasticityError as e:
            curves.append(str(e))
            ys.append(np.inf)
    y = np.append(np.asarray(ys, float), np.inf)[part]        # part -1: the appended inf
    from feab.kernel import temperature as kt
    hot = [] if T is None else [i for i, m in enumerate(materials) if kt.given(m.temperature_table, "Re") and not isinstance(curves[i], str)]
    for i in hot:
        sel = part == i
        y[sel] = kt.property_at(materials[i].temperature_table, "Re", ys[i], T[sel])
    over = vm > y
    rows = []
    for nd in peaks(np.where(over, vm, -np.inf)):
        p = int(part[nd])
        m, c = materials[p], curves[p]
        if isinstance(c, str):
            rows.append({"node": nd, "part": p, "error": c})
            continue
        row = {"node": nd, "part": p, "elastic_MPa": float(vm[nd]), "yield_MPa": float(y[nd])}
        if T is not None and m.temperature_table:
            m = at_temperature(m, float(T[nd]))
            c = curve(m)
            row["T_degC"] = float(T[nd])
        for rule in ("neuber", "glinka"):
            q = local(np.array([vm[nd]]), m.E, *c, rule)
            row[rule] = {"stress_MPa": float(q["stress"][0]), "strain": float(q["strain"][0]),
                         "plastic_strain": float(q["plastic_strain"][0])}
        if strain_limit > 0:
            row["status"] = "pass" if row["neuber"]["strain"] <= strain_limit else "fail"
        if m.Rm > 0 and row["neuber"]["stress_MPa"] > m.Rm:
            row["above_Rm"] = True
        rows.append(row)
    ok = part >= 0
    n_all = np.bincount(part[ok], minlength=len(materials))
    n_over = np.bincount(part[ok & over], minlength=len(materials))
    share = n_over / np.maximum(n_all, 1)
    return rows, {int(i): float(share[i]) for i in np.nonzero(share > zone_limit)[0]}
