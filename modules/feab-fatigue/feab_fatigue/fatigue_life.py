"""Fatigue life without a mesh (nominal stress approach): S-N curve, mean stress correction, rainflow, Palmgren-Miner.

Units MPa. S-N curve in stress amplitudes (Basquin with a knee at N_D): N = N_D (S_D / S)^k above S_D, below it the rule
of Miner: original = fatigue limit (no damage), elementary = the slope k goes on, Haibach = slope k2 = 2 k - 1, custom = k2
given. The fatigue strength of the component S_D = sigma_W C_s C_size C_R / K_f (or sigma_W / K_total); sigma_W given or
estimated f_W Rm (FKM, tension-compression: f_W of the material group, 0.45 for steel). Reliability factors C_R of Shigley table 6-5.
Mean stress: the equivalent fully reversed amplitude S_ar = S_a S_D / S_A(S_m), S_A = the Haigh curve at the same mean:
Goodman 1 - S_m/Rm, Gerber 1 - (S_m/Rm)^2, Soderberg 1 - S_m/Re (no benefit of a compressive mean in these three); FKM
(guideline, 7th ed. 2020, 4.4.2.3) with M = a_M 1e-3 Rm + b_M of the material group (`FKM_GROUPS`) in its four regimes of R, S_ar = the S_W of the diagram
through the point (regime II S_ar = S_a + M S_m); Smith-Watson-Topper S_ar = sqrt((S_a + S_m) S_a). Rainflow: the three-point method of ASTM E1049-85 (2017) 5.4.4, residue as half cycles; a
repeated block is first rotated to start and end at its largest absolute value. Damage D = sum n_i / N_i per repetition,
life = D_limit / D repetitions, safety = the factor on the amplitudes (means fixed) that gives D = D_limit at the required
repetitions (Brent's method, D is non-decreasing in the factor).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from feab.analytic.checks import Row, check_item
from feab.analytic.registry import add_texts, calculator
from feab.model.schema import SchemaError, field

RELIABILITY = {50.0: 1.0, 90.0: 0.897, 95.0: 0.868, 99.0: 0.814, 99.9: 0.753, 99.99: 0.702}   # Shigley table 6-5
_BELOW_KNEE = {"original": "no damage (original Miner rule)", "elementary": "the same slope (elementary Miner rule)", "haibach": "Haibach",
               "custom": "given"}                                                                 # the S-N curve below the knee
MEAN = ("none", "goodman", "gerber", "soderberg", "fkm", "swt")


def reversals(x) -> np.ndarray:
    """Turning points of a history (plateaus removed, first and last point kept)."""
    x = np.asarray(x, float)
    x = x[np.r_[True, np.diff(x) != 0]]
    if x.size < 3:
        return x
    d = np.diff(x)
    return x[np.r_[True, d[1:] * d[:-1] < 0, True]]


def rainflow(x, close: bool = False) -> np.ndarray:
    """Rows (range, mean, count 0.5 / 1) of ASTM E1049-85 5.4.4; close = a repeated block (rotated to its max |x|)."""
    r = reversals(x)
    if close and r.size > 1:
        i = int(np.argmax(np.abs(r)))
        r = reversals(np.r_[r[i:], r[:i + 1]])
    out, st = [], []
    for p in r:
        st.append(p)
        while len(st) >= 3:
            X, Y = abs(st[-1] - st[-2]), abs(st[-2] - st[-3])
            if X < Y:
                break
            if len(st) == 3:
                out.append((Y, (st[0] + st[1]) / 2, 0.5))
                st.pop(0)
            else:
                out.append((Y, (st[-2] + st[-3]) / 2, 1.0))
                del st[-3:-1]
    out += [(abs(b - a), (a + b) / 2, 0.5) for a, b in zip(st, st[1:])]
    return np.array(out, float).reshape(-1, 3)


# FKM guideline: a_M, b_M of the mean stress sensitivity M = a_M 1e-3 Rm + b_M and f_W = sigma_W / Rm (tension-compression)
FKM_GROUPS = {"steel": (0.35, -0.10, 0.45), "cast steel": (0.35, 0.05, 0.34), "ductile iron": (0.35, 0.08, 0.34),
              "malleable iron": (0.35, 0.13, 0.30), "grey iron": (0.0, 0.50, 0.30), "wrought aluminium": (1.0, -0.04, 0.30),
              "cast aluminium": (1.0, 0.20, 0.30)}


@dataclass
class SpectrumBin:
    amplitude: float = field(unit="MPa", min=0.0, help="stress amplitude")
    mean: float = field(0.0, unit="MPa", help="mean stress")
    cycles: float = field(1.0, min=0.0, help="number of cycles in one repetition of the spectrum")


@calculator("fatigue_life", "Fatigue life (S-N curve, Miner, rainflow)")
class FatigueLifeCalc:
    """Fatigue life of a part with a known nominal or local stress history without a mesh: an S-N curve (Basquin with a
    knee, given or estimated from Rm), modification factors (surface, size, reliability, notch, or one total factor), a
    mean stress correction (Goodman, Gerber, Soderberg, Smith-Watson-Topper, FKM), the load as a constant amplitude, a
    load spectrum or a time series counted by rainflow (ASTM E1049), the Palmgren-Miner damage sum (original, elementary,
    Haibach), the life in cycles and in repetitions and the safety factor on the stress amplitude."""
    Rm: float = field(unit="MPa", min=0.0, help="tensile strength")
    group: str = field("steel", choices=tuple(FKM_GROUPS), help="material group: f_W and the FKM mean stress sensitivity")
    load: str = field("constant", choices=("constant", "spectrum", "history"), help="form of the load input")
    sigma_a: float | None = field(None, unit="MPa", min=0.0, help="constant: stress amplitude")
    sigma_m: float = field(0.0, unit="MPa", help="constant: mean stress")
    cycles: float | None = field(None, min=0.0, help="constant: required number of cycles (None = life only)")
    spectrum: list[SpectrumBin] = field(default_factory=list, help="spectrum: blocks of amplitude, mean and cycles")
    history: list[float] = field(default_factory=list, unit="MPa", help="history: stress values of one block")
    closed_block: bool = field(True, help="history: the block repeats (all cycles closed)")
    repetitions: float = field(1.0, min=0.0, help="spectrum / history: required repetitions of the block")
    Re: float | None = field(None, unit="MPa", min=0.0, help="yield strength (Soderberg)")
    sigma_W: float | None = field(None, unit="MPa", min=0.0, help="fatigue limit of the material, amplitude at R = -1 "
                                                                  "(None = f_W Rm)")
    f_W: float | None = field(None, min=0.0, max=1.0, help="estimate sigma_W = f_W Rm (None = FKM value of the group: steel "
                                                          "0.45, aluminium 0.30)")
    N_D: float = field(1.0e6, min=1.0, help="cycles at the knee of the S-N curve")
    k: float = field(5.0, min=1.0, help="slope of the S-N curve above the knee")
    miner: str = field("haibach", choices=("original", "elementary", "haibach", "custom"),
                       help="Below the knee. original: fatigue limit. elementary: slope k. haibach: slope 2k - 1. custom: slope k2")
    k2: float | None = field(None, min=1.0, help="custom: slope below the knee")
    K_f: float = field(1.0, min=1.0, help="fatigue notch factor")
    C_surface: float = field(1.0, min=0.0, max=1.0, help="surface factor")
    C_size: float = field(1.0, min=0.0, max=1.0, help="size factor")
    reliability: float = field(50.0, choices=tuple(RELIABILITY), help="survival probability in percent")
    K_total: float | None = field(None, min=0.0, help="total reduction factor (replaces K_f, C_surface, C_size and the reliability)")
    mean_stress: str = field("goodman", choices=MEAN, help="mean stress correction")
    D_limit: float = field(1.0, min=0.0, help="allowed damage sum")
    j_required: float = field(1.0, min=0.0, help="required safety factor on the stress amplitude")

    def _bins(self) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray | None]:
        if self.load == "constant":
            if self.sigma_a is None:
                raise SchemaError("constant: give sigma_a")
            return np.array([self.sigma_a]), np.array([self.sigma_m]), np.array([self.cycles or 1.0]), None
        if self.load == "spectrum":
            if not self.spectrum:
                raise SchemaError("spectrum: give at least one block")
            a = np.array([(b.amplitude, b.mean, b.cycles) for b in self.spectrum], float)
            return a[:, 0], a[:, 1], a[:, 2], None
        if len(self.history) < 2:
            raise SchemaError("history: give at least two stress values")
        rf = rainflow(self.history, self.closed_block)
        if not rf.size:
            raise SchemaError("history: the stress does not change")
        return rf[:, 0] / 2, rf[:, 1], rf[:, 2], rf

    def _M(self) -> float:
        """FKM mean stress sensitivity of the material group, not below 0."""
        a, b, _ = FKM_GROUPS[self.group]
        return max(a * 1e-3 * self.Rm + b, 0.0)

    def _haigh(self, sm, SD: float):
        """Allowable amplitude S_A(S_m) of the chosen criterion through S_D at S_m = 0."""
        sm = np.asarray(sm, float)
        crit, smp = self.mean_stress, np.maximum(sm, 0.0)
        if crit == "none":
            return np.full_like(sm, SD)
        if crit == "goodman":
            return SD * (1 - smp / self.Rm)
        if crit == "gerber":
            return SD * (1 - (smp / self.Rm) ** 2)
        if crit == "soderberg":
            return SD * (1 - smp / self.Re)
        if crit == "swt":
            return (np.sqrt(sm * sm + 4 * SD * SD) - sm) / 2
        M = self._M()
        s3 = SD * (1 + M / 3) / (1 + M) ** 2              # regime III ends at R = 0.5 (S_m = 3 S_A)
        return np.select([sm < -SD / (1 - M), sm <= SD / (1 + M), sm <= 3 * s3],
                         [np.full_like(sm, SD / (1 - M)), SD - M * sm, SD * (1 + M / 3) / (1 + M) - M / 3 * sm], s3)

    def _equivalent(self, sa, sm, SD):
        if self.mean_stress == "swt":
            return np.sqrt(np.maximum(sa + sm, 0.0) * sa)
        if self.mean_stress == "fkm":                     # S_W of the FKM Haigh diagram through (S_m, S_a), by regime (R)
            M = self._M()
            return np.select([sm < -sa, sm <= sa, sm <= 3 * sa],
                             [sa * (1 - M), sa + M * sm, (1 + M) * (sa + M / 3 * sm) / (1 + M / 3)],
                             sa * (1 + M) ** 2 / (1 + M / 3))
        SA = self._haigh(sm, SD)
        with np.errstate(divide="ignore"):
            return np.where(SA > 0, sa * SD / np.where(SA > 0, SA, 1.0), np.inf)

    def run(self) -> dict:
        if self.mean_stress == "soderberg" and self.Re is None:
            raise SchemaError("soderberg: give Re")
        if self.miner == "custom" and self.k2 is None:
            raise SchemaError("custom: give k2")
        sa, sm, n, rf = self._bins()
        if self.K_total == 0:
            raise SchemaError("K_total: give a positive factor")
        sW = self.sigma_W if self.sigma_W is not None else (FKM_GROUPS[self.group][2] if self.f_W is None else self.f_W) * self.Rm
        Kt = self.K_total if self.K_total is not None else self.K_f / (self.C_surface * self.C_size * RELIABILITY[self.reliability])
        SD, k = sW / Kt, self.k
        k2 = {"original": math.inf, "elementary": k, "haibach": 2 * k - 1}.get(self.miner, self.k2)

        def life(s):
            s = np.asarray(s, float)
            with np.errstate(divide="ignore", over="ignore"):
                r = SD / s
                return np.where(s >= SD, self.N_D * r ** k, np.inf if math.isinf(k2) else self.N_D * r ** k2)

        def damage(j=1.0):
            with np.errstate(divide="ignore"):
                return float(np.sum(n / life(self._equivalent(j * sa, sm, SD))))
        sar = self._equivalent(sa, sm, SD)
        Ni = life(sar)
        with np.errstate(divide="ignore"):
            D1 = float(np.sum(n / Ni))
        reps = self.repetitions if self.load != "constant" else 1.0
        D = D1 * reps
        with np.errstate(divide="ignore"):
            life_rep = self.D_limit / D1 if D1 else math.inf
        target = self.D_limit / reps

        def g(j):
            return min(damage(j), 1e300) - target
        hi = 1.0
        while g(hi) < 0 and hi < 1e6:
            hi *= 2
        from scipy.optimize import brentq          # imported here: slow to import, needed by few inputs
        j = 0.0 if target <= 0 or g(0.0) >= 0 else brentq(g, 0.0, hi, xtol=1e-14, rtol=1e-12) if g(hi) >= 0 else math.inf
        sm_max = self.Re if self.mean_stress == "soderberg" else self.Rm
        xm = np.linspace(-sm_max, sm_max, 81)
        Nc = np.logspace(3, 9, 61)
        with np.errstate(divide="ignore"):
            Sc = np.where(Nc <= self.N_D, SD * (self.N_D / Nc) ** (1 / k), SD * (self.N_D / Nc) ** (1 / k2) if k2 < math.inf else SD)
        table = {"S_a": sa, "S_m": sm, "n": n, "S_ar": sar, "N": Ni, "D": n / Ni}
        res = {"sigma_W": sW, "K_total": Kt, "S_D": SD, "N_D": self.N_D, "k": k, "k2": k2 if k2 < math.inf else None,
               "cycles_per_repetition": float(n.sum()), "D_repetition": D1, "D": D, "life_repetitions": life_rep,
               "life_cycles": life_rep * float(n.sum()), "safety": j, "bins": table,
               "haigh": {"x": xm, "S_a": np.maximum(self._haigh(xm, SD), 0.0)}, "sn_curve": {"x": Nc, "S_a": Sc}}
        checks = [check_item("D (spectrum) / (sum n_i / N_i of S_ar) - 1",
                             D1 / float(np.sum(n / (self.N_D * (SD / sar) ** np.where(sar >= SD, k, k2)))) - 1 if 0 < D1 < math.inf else 0.0,
                             1e-12)]
        if self.load == "history":
            rev = reversals(self.history)
            res["rainflow"] = {"range": rf[:, 0], "mean": rf[:, 1], "count": rf[:, 2]}
            if not self.closed_block:
                checks.append(check_item("2 sum(count) - (reversals - 1)", 2 * rf[:, 2].sum() - (rev.size - 1), 1e-9))
        if 0 < j < 1e6:
            checks += [check_item("D(0.999999 j) / D_limit - 1 <= 0", damage(j * (1 - 1e-6)) * reps / self.D_limit - 1, 0.0, True),
                       check_item("1 - D(1.000001 j) / D_limit <= 0", 1 - damage(j * (1 + 1e-6)) * reps / self.D_limit, 0.0, True)]
        rows = [Row("damage", "D <= D_limit (Palmgren-Miner)", D, self.D_limit, "-"),
                Row("safety", "j_required <= j (safety on the stress amplitude)", self.j_required, j, "-")]
        warns = []
        if np.any(np.isinf(sar)):
            warns.append("the mean stress reaches the strength of the criterion: static failure, infinite damage")
        if np.any(sa + np.abs(sm) > (self.Re or self.Rm)):
            warns.append("the maximum stress exceeds " + ("Re" if self.Re else "Rm") + ": local plasticity, the stress "
                         "approach is not valid there (use a strain approach)")
        if self.miner == "original" and np.any(sar < SD) and D1 == 0:
            warns.append("all cycles are below the fatigue limit: infinite life by the original Miner rule (not "
                         "conservative for spectra, prefer Haibach)")
        units = {"sigma_W": "MPa", "K_total": "-", "S_D": "MPa", "N_D": "cycles", "k": "-", "k2": "-",
                 "cycles_per_repetition": "cycles", "D_repetition": "-", "D": "-", "life_repetitions": "repetitions",
                 "life_cycles": "cycles", "safety": "-",
                 "bins": {"S_a": "MPa", "S_m": "MPa", "n": "cycles", "S_ar": "MPa", "N": "cycles", "D": "-"},
                 "haigh": {"x": "MPa", "S_a": "MPa"}, "sn_curve": {"x": "cycles", "S_a": "MPa"},
                 "rainflow": {"range": "MPa", "mean": "MPa", "count": "cycles"}}
        return {"results": res, "units": units, "checks": rows, "self_check": checks, "warnings": warns,
                "method": [f"S-N: N = N_D (S_D / S)^k, k = {k:g}, below the knee {_BELOW_KNEE[self.miner]} (k2 = {k2:g}); "
                           f"S_D = sigma_W / K_total = {sW:.4g} / {Kt:.4g}",
                           f"mean stress: {self.mean_stress.capitalize()}, S_ar = S_a S_D / S_A(S_m)"
                           if self.mean_stress not in ("swt", "fkm")
                           else "mean stress: FKM, S_ar = S_W of the Haigh diagram through (S_m, S_a), M = a_M 1e-3 Rm + b_M = "
                           f"{self._M():.3g} ({self.group})"
                           if self.mean_stress == "fkm"
                           else "mean stress: Smith-Watson-Topper S_ar = sqrt(S_max S_a)",
                           "rainflow ASTM E1049-85 (2017) 5.4.4" if self.load == "history" else f"load: {self.load}",
                           "Palmgren-Miner D = sum n_i / N_i; safety = factor on the amplitudes giving D = D_limit"],
                "validity": {"theory": "uniaxial nominal or local elastic stress, high-cycle fatigue (N > 1e4), "
                                       "linear damage accumulation without sequence effects",
                             "sn_curve": "estimate from Rm (scatter 50 %)" if self.sigma_W is None else "given sigma_W"}}


add_texts(Path(__file__).with_name("calculators.json"))
