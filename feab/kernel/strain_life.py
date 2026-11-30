"""Strain-life (epsilon-N) fatigue kernels (numba): notch correction, cyclic stress-strain curve, Coffin-Manson-Basquin.

Cyclic stress-strain curve (Ramberg-Osgood): eps = sigma / E + (sigma / K')^(1 / n'). Hysteresis branch (Masing): the
curve doubled, d_eps = d_sigma / E + 2 (d_sigma / (2 K'))^(1 / n'), so the amplitudes (d_sigma / 2, d_eps / 2) lie on the
cyclic curve itself.
Notch correction of the linear-elastic FE stress e (pseudo-elastic, at the notch root) to the local elastic-plastic
stress sigma and strain eps:
    Neuber (1961):  sigma eps = e^2 / E;
    Glinka (ESED, Molski and Glinka 1981): sigma^2 / (2 E) + sigma / (n' + 1) (sigma / K')^(1 / n') = e^2 / (2 E);
    none: sigma = e (the FE stress is the local stress), eps from the curve.
The equations for the amplitudes take e_a = d_e / 2 (Masing), the cycle extreme with the larger |e| is evaluated on the
cyclic curve from zero, the other extreme = that one -/+ d_sigma; mean stress sigma_m = the middle of the two.
Simplification: every cycle is evaluated on its own (no memory of the loading sequence).

Life in reversals 2N (Coffin-Manson-Basquin):
    eps_a = sigma'_f / E (2N)^b + eps'_f (2N)^c;
    Morrow (1968, elastic term):  eps_a = (sigma'_f - sigma_m) / E (2N)^b + eps'_f (2N)^c;
    Smith-Watson-Topper (1970):  sigma_max eps_a = sigma'_f^2 / E (2N)^(2b) + sigma'_f eps'_f (2N)^(b+c), no damage for
    sigma_max <= 0.
Solved for log10(2N) in [0, 30] by a safeguarded Newton method (above 1e30 reversals: no damage). Miner damage.
"""
from __future__ import annotations

import math

import numba as nb
import numpy as np

from feab.kernel import rainflow as rf

NOTCH_NONE = 0
NOTCH_NEUBER = 1
NOTCH_GLINKA = 2
EN_NONE = 0
EN_MORROW = 1
EN_SWT = 2
LOG_MAX = 30.0            # log10 of the largest number of reversals evaluated


@nb.njit(cache=True)
def ro_strain(s, E, K, n):
    """Strain of the cyclic curve at the stress s >= 0."""
    if s <= 0.0:
        return 0.0
    return s / E + (s / K) ** (1.0 / n)


@nb.njit(cache=True)
def local_stress(e, E, K, n, notch):
    """Local stress (>= 0) from the pseudo-elastic stress e >= 0 by the notch rule."""
    if e <= 0.0:
        return 0.0
    if notch == NOTCH_NONE:
        return e
    target = e * e / E if notch == NOTCH_NEUBER else e * e / (2.0 * E)
    lo, hi = 0.0, e                         # sigma eps(sigma) >= sigma^2 / E: the local stress is not above e
    s = e
    for _ in range(200):
        ep = (s / K) ** (1.0 / n)
        if notch == NOTCH_NEUBER:
            g = s * (s / E + ep) - target
            dg = 2.0 * s / E + ep * (1.0 + 1.0 / n)
        else:
            g = s * s / (2.0 * E) + s * ep / (n + 1.0) - target
            dg = s / E + ep * (1.0 + 1.0 / n) / (n + 1.0)
        if g > 0.0:
            hi = s
        else:
            lo = s
        sn = s - g / dg if dg > 0.0 else 0.5 * (lo + hi)
        if not (lo < sn < hi):
            sn = 0.5 * (lo + hi)
        if abs(sn - s) <= 1e-15 * e or hi - lo <= 1e-15 * e:
            return sn
        s = sn
    return s


@nb.njit(cache=True)
def _life_g(x, ea, sm, smax, E, sf, b, ef, c, mean_method):
    """Residual of the life equation at log10(2N) = x and its derivative in x (decreasing in x)."""
    r = 10.0 ** x
    l10 = math.log(10.0)
    if mean_method == EN_SWT:
        a1, a2 = sf * sf / E * r ** (2.0 * b), sf * ef * r ** (b + c)
        return a1 + a2 - smax * ea, l10 * (2.0 * b * a1 + (b + c) * a2)
    A = sf - sm if mean_method == EN_MORROW else sf
    a1, a2 = A / E * r ** b, ef * r ** c
    return a1 + a2 - ea, l10 * (b * a1 + c * a2)


@nb.njit(cache=True)
def reversals_to_failure(ea, sm, smax, E, sf, b, ef, c, mean_method):
    """2N of a cycle with the strain amplitude ea, mean stress sm and largest stress smax (inf = no damage)."""
    if ea <= 0.0:
        return math.inf
    if mean_method == EN_SWT and smax <= 0.0:
        return math.inf
    if mean_method == EN_MORROW and sm >= sf:
        return 1.0
    g0 = _life_g(0.0, ea, sm, smax, E, sf, b, ef, c, mean_method)[0]
    if g0 <= 0.0:
        return 1.0
    if _life_g(LOG_MAX, ea, sm, smax, E, sf, b, ef, c, mean_method)[0] > 0.0:
        return math.inf
    lo, hi = 0.0, LOG_MAX
    x = 0.5 * (lo + hi)
    for _ in range(200):
        g, dg = _life_g(x, ea, sm, smax, E, sf, b, ef, c, mean_method)
        if g > 0.0:
            lo = x
        else:
            hi = x
        xn = x - g / dg if dg < 0.0 else 0.5 * (lo + hi)
        if not (lo < xn < hi):
            xn = 0.5 * (lo + hi)
        if abs(xn - x) <= 1e-14 or hi - lo <= 1e-14:
            return 10.0 ** xn
        x = xn
    return 10.0 ** x


@nb.njit(cache=True)
def cycle_local(e_hi, e_lo, E, K, n, notch):
    """(local strain amplitude, mean stress, largest stress) of one elastic cycle e_lo -> e_hi."""
    a = local_stress(0.5 * (e_hi - e_lo), E, K, n, notch)       # amplitude of the local stress (Masing)
    ea = ro_strain(a, E, K, n)
    if abs(e_hi) >= abs(e_lo):
        s_hi = math.copysign(local_stress(abs(e_hi), E, K, n, notch), e_hi)
        s_lo = s_hi - 2.0 * a
    else:
        s_lo = math.copysign(local_stress(abs(e_lo), E, K, n, notch), e_lo)
        s_hi = s_lo + 2.0 * a
    return ea, 0.5 * (s_hi + s_lo), s_hi


@nb.njit(cache=True)
def en_damage(rng, mean, cnt, nc, lam, E, K, n, sf, b, ef, c, notch, mean_method):
    """Miner damage of the elastic cycles with every stress multiplied by lam > 0."""
    D = 0.0
    for i in range(nc):
        if rng[i] <= 0.0:
            continue
        e_hi, e_lo = lam * (mean[i] + 0.5 * rng[i]), lam * (mean[i] - 0.5 * rng[i])
        ea, sm, smax = cycle_local(e_hi, e_lo, E, K, n, notch)
        x = reversals_to_failure(ea, sm, smax, E, sf, b, ef, c, mean_method)
        if x == math.inf:
            continue
        D += cnt[i] / max(0.5 * x, 0.5)
    return D


@nb.njit(cache=True)
def en_result(rng, mean, cnt, nc, E, K, n, sf, b, ef, c, notch, mean_method, blocks):
    """(damage per block, safety on the elastic stress, largest local strain amplitude)."""
    amax = 0.0
    for i in range(nc):
        if rng[i] > 0.0:
            amax = max(amax, cycle_local(mean[i] + 0.5 * rng[i], mean[i] - 0.5 * rng[i], E, K, n, notch)[0])
    D1 = en_damage(rng, mean, cnt, nc, 1.0, E, K, n, sf, b, ef, c, notch, mean_method)
    if nc == 0 or amax <= 0.0:
        return D1, math.inf, amax
    lo, hi = 0.0, 1.0
    while blocks * en_damage(rng, mean, cnt, nc, hi, E, K, n, sf, b, ef, c, notch, mean_method) < 1.0:
        lo = hi
        hi *= 2.0
        if hi > 1e6:
            return D1, math.inf, amax
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if blocks * en_damage(rng, mean, cnt, nc, mid, E, K, n, sf, b, ef, c, notch, mean_method) < 1.0:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-12 * hi:
            break
    return D1, 0.5 * (lo + hi), amax


@nb.njit(parallel=True, cache=True)
def strain_life_nodes(F, S, node, eq_method, mean_method, notch, E, K, n, sf, b, ef, c, blocks, closed,
                      out_D, out_sf, out_amp):
    """Equivalent elastic stress history per (node, material) pair (as `rainflow.history_nodes`), rainflow, local
    strain by the notch rule, Coffin-Manson-Basquin life with the mean-stress correction, Miner."""
    T = F.shape[0]
    for p in nb.prange(node.shape[0]):
        j = node[p]
        x = np.empty(T)
        for t in range(T):
            s0 = s1 = s2 = s3 = s4 = s5 = 0.0
            for q in range(F.shape[1]):
                f = F[t, q]
                s0 += f * S[j, 0, q]
                s1 += f * S[j, 1, q]
                s2 += f * S[j, 2, q]
                s3 += f * S[j, 3, q]
                s4 += f * S[j, 4, q]
                s5 += f * S[j, 5, q]
            x[t] = rf.equivalent(s0, s1, s2, s3, s4, s5, eq_method)
        rng, mean, cnt, nc = rf.cycles(x, closed)
        out_D[p], out_sf[p], out_amp[p] = en_result(rng, mean, cnt, nc, E[p], K[p], n[p], sf[p], b[p], ef[p], c[p],
                                                    notch, mean_method, blocks)
