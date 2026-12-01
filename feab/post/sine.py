"""Sine vibration assessment of a harmonic result at a probe: resonance search, the response against a limit (the
qualification level of a unit, an allowable stress or acceleration) and primary notching of the input.

Resonance search: the local maxima of |H(f)| (a transmissibility or a response per unit input) above
`min_amplification`; the quality factor Q = f0 / (f2 - f1) from the half-power points |H| = |H(f0)| / sqrt 2 on both
sides (linear interpolation between the frequency points; a side that does not fall to the half-power level gives no Q).

Notching: the response is linear in the input level, so the input that keeps the response at the limit is
input(f) x min(1, limit(f) / response(f)); the notched response is then min(response, limit). The bands where the factor
is below 1 are the notches, their depth 20 log10(factor) dB. Margin of the unnotched response: 20 log10(limit / response)
dB, < 0 = above the limit.
"""
from __future__ import annotations

import numpy as np

HALF_POWER = 1.0 / np.sqrt(2.0)


class SineError(ValueError):
    pass


def loglog(table, f: np.ndarray) -> np.ndarray:
    """Log-log interpolation of a (frequency, value) table; zero outside it."""
    t = np.asarray(table, float)
    out = np.zeros_like(f, dtype=float)
    ok = (f >= t[0, 0]) & (f <= t[-1, 0])
    v = np.maximum(t[:, 1], 1e-300)
    out[ok] = np.exp(np.interp(np.log(f[ok]), np.log(t[:, 0]), np.log(v)))
    out[ok & (np.interp(f, t[:, 0], t[:, 1]) == 0)] = 0.0
    return out


def magnitude(v: np.ndarray, component: str = "", components: tuple | None = None) -> np.ndarray:
    """|v| per frequency of a complex probe array: (nf,) scalar key, or (nf, c) with `component` = a component name or
    '' / 'magnitude' = sqrt(sum |v_c|^2) (the amplitude of the resultant: an upper bound of every direction)."""
    v = np.asarray(v)
    if v.ndim == 1:
        return np.abs(v)
    if component in ("", "magnitude"):
        return np.sqrt((np.abs(v) ** 2).sum(axis=1))
    if not components or component not in components:
        raise SineError(f"component {component!r} is not one of {', '.join(components or ())} or magnitude")
    return np.abs(v[:, list(components).index(component)])


def resonances(f: np.ndarray, H: np.ndarray, min_amplification: float = 1.5, max_peaks: int = 10) -> list[dict]:
    """Peaks of |H| over f: [{f_Hz, amplification, Q, f1_Hz, f2_Hz}] by decreasing amplification."""
    f, H = np.asarray(f, float), np.abs(np.asarray(H))
    if len(f) < 3:
        return []
    inner = np.nonzero((H[1:-1] >= H[:-2]) & (H[1:-1] > H[2:]))[0] + 1
    peaks = [int(i) for i in inner if H[i] >= min_amplification]
    if len(H) > 1 and H[-1] > H[-2] and H[-1] >= min_amplification:
        peaks.append(len(H) - 1)                         # rising at the end of the range: the peak is not resolved
    out = []
    for i in sorted(peaks, key=lambda i: -H[i])[:max(int(max_peaks), 0)]:
        lvl = HALF_POWER * H[i]
        f1 = f2 = None
        j = i
        while j > 0 and H[j] > lvl:
            j -= 1
        if H[j] <= lvl and j < i:
            f1 = float(np.interp(lvl, [H[j], H[j + 1]], [f[j], f[j + 1]]))
        j = i
        while j < len(H) - 1 and H[j] > lvl:
            j += 1
        if H[j] <= lvl and j > i:
            f2 = float(np.interp(lvl, [H[j], H[j - 1]], [f[j], f[j - 1]]))
        q = float(f[i] / (f2 - f1)) if f1 is not None and f2 is not None and f2 > f1 else None
        out.append({"f_Hz": float(f[i]), "amplification": float(H[i]), "Q": q, "f1_Hz": f1, "f2_Hz": f2,
                    "at_range_end": i == len(H) - 1})
    return out


def notch(f: np.ndarray, input_level: np.ndarray, response: np.ndarray, limit: np.ndarray) -> dict:
    """Primary notching of the input: factor = min(1, limit / response); the notched input, the notch bands and the
    margins. All arrays (nf,) over f."""
    f, x, r, lim = (np.asarray(a, float) for a in (f, input_level, response, limit))
    if np.any(lim < 0):
        raise SineError("the limit must not be negative")
    fac = np.ones_like(r)
    pos = r > 0
    fac[pos] = np.minimum(1.0, lim[pos] / r[pos])
    with np.errstate(divide="ignore"):
        margin = np.where(pos & (lim > 0), 20 * np.log10(np.where(pos, lim, 1.0) / np.where(pos, r, 1.0)), np.inf)
    margin = np.where(pos & (lim == 0), -np.inf, margin)
    bands, k = [], 0
    under = fac < 1.0
    while k < len(f):
        if not under[k]:
            k += 1
            continue
        e = k
        while e + 1 < len(f) and under[e + 1]:
            e += 1
        j = k + int(np.argmin(fac[k:e + 1]))
        bands.append({"f_start_Hz": float(f[k]), "f_end_Hz": float(f[e]), "at_Hz": float(f[j]),
                      "factor": float(fac[j]), "depth_dB": float(20 * np.log10(fac[j])) if fac[j] > 0 else -np.inf,
                      "notched_input": float(x[j] * fac[j])})
        k = e + 1
    i = int(np.argmin(margin)) if len(margin) else 0
    return {"factor": fac, "notched_input": x * fac, "notched_response": r * fac, "margin_dB": margin, "bands": bands,
            "min_margin_dB": float(margin[i]) if len(margin) else float("inf"), "min_margin_at_Hz": float(f[i]) if len(f) else 0.0,
            "notched": bool(under.any())}
