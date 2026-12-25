"""Beam or shaft in bending and torsion: the bending of `beams.beam` (supports, forces, moments, distributed loads), the
torque along the member from the applied torques and the ends that hold the twist, the bending stress M / W_el, the
torsional shear T / W_t and the equivalent stress (von Mises sqrt(sigma^2 + 3 tau^2) or Tresca sqrt(sigma^2 + 4 tau^2))
along the length, its largest value and where it acts. Units mm, N, MPa.

Torque: the applied torques T_i at x_i (positive about +x, right-hand rule), the internal torque T(x) = sum of the torques
right of x minus the reaction at the right end. An end that holds the twist takes a reaction; both ends: statically
indeterminate, the reactions from phi(L) = 0 with constant GJ, R_A = -sum T_i (L - x_i) / L.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from feab.analytic import beams
from feab.analytic.checks import Row, check_item
from feab.analytic.inputs import SUPPORTS, BeamLoad, SectionInput
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError, field

HOLDS = ("left", "right", "both")
CRITERIA = ("von_mises", "tresca")
ROUND = ("circle", "tube")


@dataclass
class Torque:
    value: float = field(unit="N mm", help="torque about the member axis (right-hand rule)")
    x: float = field(0.0, unit="mm", help="position from the left end")


def torque_line(L: float, torques: list[tuple[float, float]], held: str) -> tuple[callable, float, float]:
    """(T(x), reaction at the left end, at the right end) of point torques [(value, x)] on a member of length L."""
    total = sum(v for v, _x in torques)
    if held == "left":
        ra, rb = -total, 0.0
    elif held == "right":
        ra, rb = 0.0, -total
    else:
        ra = -sum(v * (L - x) for v, x in torques) / L
        rb = -total - ra

    def T(x, right=False):
        """The torque at x: the left limit at a torque, the right one with `right` (bool or an array of them)."""
        x = np.asarray(x, float)
        out = np.full(x.shape, -ra, float)
        for v, xi in torques:
            out = out - np.where((x > xi) | ((x == xi) & right), v, 0.0)
        return out
    return T, ra, rb


@calculator("beam_torsion", "Beam in bending and torsion (shaft)")
class BeamTorsionCalc:
    """A beam or shaft loaded by forces, moments and distributed loads (bending) and by torques (torsion): the diagrams of
    M and T, the bending stress, the torsional shear and the equivalent stress (von Mises or Tresca) along the length,
    the governing section, the deflection and the angle of twist."""
    length: float = field(unit="mm", min=0.0)
    section: SectionInput
    E: float = field(210000.0, unit="MPa", min=0.0)
    loads: list[BeamLoad] = field(default_factory=list, help="bending loads, positive down")
    torques: list[Torque] = field(default_factory=list, help="torques along the member")
    left: str = field("pinned", choices=SUPPORTS)
    right: str = field("pinned", choices=SUPPORTS)
    twist_held: str = field("left", choices=HOLDS, help="the end(s) that hold the twist (take the torque)")
    axis: str = field("y", choices=("y", "z"), help="bending axis of the section (y = strong)")
    nu: float = field(0.3, min=0.0, max=0.5)
    G: float | None = field(None, unit="MPa", min=0.0, help="shear modulus (default E / 2(1 + nu))")
    criterion: str = field("von_mises", choices=CRITERIA, help="equivalent stress: von Mises (HMH) or Tresca")
    Re: float | None = field(None, unit="MPa", min=0.0, help="yield strength for the check (None = no check)")
    safety: float = field(1.5, min=1.0, help="required safety factor against yield")
    points: list[float] = field(default_factory=list, unit="mm", help="positions to report the stresses at")
    diagram: bool = field(True, help="return the sampled diagrams")

    def run(self) -> dict:
        L = self.length
        if L <= 0:
            raise SchemaError("length must be > 0")
        sec = self.section.resolve()
        for t in self.torques:
            if not 0 <= t.x <= L:
                raise SchemaError(f"torque at x = {t.x:g}: outside the member 0 .. {L:g}")
        G = self.G if self.G is not None else self.E / (2 * (1 + self.nu))
        W = sec.Wel_y if self.axis == "y" else sec.Wel_z
        if W <= 0 or sec.Wt <= 0 or sec.J <= 0:
            raise SchemaError("section: the elastic modulus, the torsion modulus and I_t must be > 0")
        loads = [ld.make() for ld in self.loads]
        r = beams.beam(L, loads, supports=(self.left, self.right), E=self.E, section=sec, axis=self.axis, nu=self.nu)
        tq = [(t.value, t.x) for t in self.torques]
        T, ra, rb = torque_line(L, tq, self.twist_held)
        # the points of the beam (both limits at its jumps) and both limits of T at every torque
        xt = np.array(sorted({p for _v, p in tq}), float)
        at_t = r.at(xt) if xt.size else {"M": np.zeros(0), "w": np.zeros(0)}
        xs = np.concatenate([r.x, xt, xt])
        side = np.concatenate([np.zeros(r.x.size + xt.size, bool), np.ones(xt.size, bool)])
        M = np.concatenate([r.M, np.atleast_1d(at_t["M"]), np.atleast_1d(at_t["M"])])
        wv = np.concatenate([r.w, np.atleast_1d(at_t["w"]), np.atleast_1d(at_t["w"])])
        o = np.lexsort((side, xs))
        xs, side, M, wv = xs[o], side[o], M[o], wv[o]
        Tx = T(xs, side)
        sigma = np.abs(M) / W
        tau = np.abs(Tx) / sec.Wt
        k = 3.0 if self.criterion == "von_mises" else 4.0
        seq = np.sqrt(sigma ** 2 + k * tau ** 2)
        i = int(np.argmax(seq))
        # angle of twist relative to the left end, then measured from the end that holds it
        dx = np.diff(xs)
        phi = np.concatenate([[0.0], np.cumsum(0.5 * (Tx[1:] + Tx[:-1]) * dx)]) / (G * sec.J)
        if self.twist_held == "right":
            phi = phi - phi[-1]
        j = int(np.argmax(np.abs(phi)))
        res = {
            "M_max": float(M[np.argmax(np.abs(M))]), "x_M_max": float(xs[np.argmax(np.abs(M))]),
            "T_max": float(Tx[np.argmax(np.abs(Tx))]), "x_T_max": float(xs[np.argmax(np.abs(Tx))]),
            "sigma_b_max": float(sigma.max()), "tau_t_max": float(tau.max()),
            "sigma_eq_max": float(seq[i]), "x_crit": float(xs[i]), "sigma_b_crit": float(sigma[i]), "tau_t_crit": float(tau[i]),
            "w_max": float(r.extremes["w"]["abs"][0]), "x_w_max": float(r.extremes["w"]["abs"][1]),
            "phi_max": float(phi[j]), "phi_max_deg": math.degrees(float(phi[j])), "x_phi_max": float(xs[j]),
            "T_A": float(ra) + 0.0, "T_B": float(rb) + 0.0, "reactions": r.reactions,
            "W_el": W, "W_t": sec.Wt, "I_t": sec.J, "G": G,
        }
        if sec.shape in ROUND:                                    # the equivalent moment of a round shaft
            res["M_eq"] = float(math.sqrt(M[i] ** 2 + k / 4 * Tx[i] ** 2))
        if self.points:
            pts = np.asarray(self.points, float)
            ap, Tp = r.at(pts), T(pts)
            res["at"] = [{"x": float(p), "M": float(m), "T": float(t), "sigma_b": float(abs(m) / W), "tau_t": float(abs(t) / sec.Wt),
                          "sigma_eq": float(math.hypot(m / W, math.sqrt(k) * t / sec.Wt))}
                         for p, m, t in zip(pts, np.atleast_1d(ap["M"]), np.atleast_1d(Tp))]
        if self.diagram:
            res["diagram"] = {"x": xs.tolist(), "M": M.tolist(), "T": Tx.tolist(), "w": wv.tolist(), "phi": phi.tolist(),
                              "sigma_eq": seq.tolist()}
        warns = list(r.warnings)
        if sec.shape not in ROUND:
            warns.append("not a round section: the largest bending and torsional stresses act at different points of the "
                         "section, the equivalent stress of their maxima is on the safe side; open sections also warp")
        if not self.torques:
            warns.append("no torque given: bending only")
        rows = []
        if self.Re is not None:
            rows.append(Row("equivalent", f"sigma_eq <= R_e / S ({'von Mises' if k == 3 else 'Tresca'})", res["sigma_eq_max"],
                            self.Re / self.safety, "MPa"))
            res["safety_factor"] = self.Re / res["sigma_eq_max"] if res["sigma_eq_max"] > 0 else math.inf
        total = sum(v for v, _x in tq)
        checks = beams.self_check(r, loads) + [check_item("T_A + T_B + sum T_i (torque balance) / max|T_i|",
                                                          (ra + rb + total) / max([abs(v) for v, _x in tq] + [1.0]), 1e-9)]
        if self.twist_held == "both" and tq:
            checks.append(check_item("phi(L) / max|phi| (both ends hold the twist)", phi[-1] / max(np.abs(phi).max(), 1e-300), 1e-6))
        units = {"M_max": "N mm", "x_M_max": "mm", "T_max": "N mm", "x_T_max": "mm", "sigma_b_max": "MPa", "tau_t_max": "MPa",
                 "sigma_eq_max": "MPa", "x_crit": "mm", "sigma_b_crit": "MPa", "tau_t_crit": "MPa", "w_max": "mm (positive down)",
                 "x_w_max": "mm", "phi_max": "rad", "phi_max_deg": "deg", "x_phi_max": "mm", "T_A": "N mm", "T_B": "N mm",
                 "R_*": "N", "M_*": "N mm", "W_el": "mm^3", "W_t": "mm^3", "I_t": "mm^4", "G": "MPa", "M_eq": "N mm",
                 "safety_factor": "-",
                 **dict.fromkeys(("x", "w"), "mm"), **dict.fromkeys(("M", "T"), "N mm"), "phi": "rad",      # curves, points
                 **dict.fromkeys(("sigma_b", "tau_t", "sigma_eq"), "MPa")}
        return {"results": res, "units": units,
                "method": ["bending: Macaulay singularity functions (as the beam calculator), sigma_b = |M| / W_el",
                           "torsion: T(x) from the torques and the held end(s); tau_t = |T| / W_t; phi = int T / (G I_t) dx",
                           "equivalent stress: " + ("von Mises sqrt(sigma^2 + 3 tau^2)" if k == 3 else "Tresca sqrt(sigma^2 + 4 tau^2)")
                           + "; shear from V left out (slender member)"],
                "validity": {"theory": "linear elastic, small displacements, Euler-Bernoulli bending, Saint-Venant torsion",
                             "notches": "nominal stresses: no notch factor (see the Shaft calculator, DIN 743, for fatigue)"},
                "warnings": warns, "checks": rows, "self_check": checks}
