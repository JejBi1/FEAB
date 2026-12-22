"""Strain-life (epsilon-N) fatigue kernels (numba): notch correction, cyclic stress-strain curve, Coffin-Manson-Basquin.

Cyclic stress-strain curve (Ramberg-Osgood): eps = sigma / E + (sigma / K')^(1 / n'). Hysteresis branch (Masing): the
curve doubled, d_eps = d_sigma / E + 2 (d_sigma / (2 K'))^(1 / n'), so the amplitudes (d_sigma / 2, d_eps / 2) lie on the
cyclic curve itself.
Notch correction of the linear-elastic FE stress e (pseudo-elastic, at the notch root) to the local elastic-plastic
stress sigma and strain eps:
    Neuber (1961):  sigma eps = e^2 / E;
    Glinka (ESED, Molski and Glinka 1981): sigma^2 / (2 E) + sigma / (n' + 1) (sigma / K')^(1 / n') = e^2 / (2 E);
    none: sigma = e (the FE stress is the local stress), eps from the curve.
Sequence memory (default, `memory` true; Wetzel 1977, Dowling ch. 14): the local path follows the turning points of
the pseudo-elastic history e(t): the first loading on the cyclic curve from zero, every reversal on the doubled (Masing)
branch from the last reversal point, the notch rule applied to the increment of the branch (d_e = e - e_r, amplitude
equations with d_e / 2, d_sigma = 2 sigma(d_e / 2)); memory rule: when a branch reaches the point where an earlier
loop started, that loop closes and the path continues on the branch it came from (on the cyclic curve again beyond
the largest |e| so far). The closed loops are the rainflow cycles of e (the closing condition is the rainflow one), so
the turning points are counted by ASTM rainflow and every cycle takes the local strain range, sigma_max and
sigma_m = (sigma_max + sigma_min) / 2 of its own loop on the path.
Without memory (`memory` false): every cycle is evaluated on its own, the extreme with the larger |e| on the cyclic
curve from zero, the other extreme = that one -/+ d_sigma.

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

from feab_fatigue import rainflow as rf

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
def _miner(cnt, ea, sm, smax, E, sf, b, ef, c, mean_method):
    x = reversals_to_failure(ea, sm, smax, E, sf, b, ef, c, mean_method)
    return 0.0 if x == math.inf else cnt / max(0.5 * x, 0.5)


@nb.njit(cache=True)
def en_damage(rng, mean, cnt, nc, lam, E, K, n, sf, b, ef, c, notch, mean_method):
    """(Miner damage, largest local strain amplitude) of the elastic cycles (no memory), every stress times lam > 0."""
    D = amax = 0.0
    for i in range(nc):
        if rng[i] > 0.0:
            ea, sm, smax = cycle_local(lam * (mean[i] + 0.5 * rng[i]), lam * (mean[i] - 0.5 * rng[i]), E, K, n, notch)
            D += _miner(cnt[i], ea, sm, smax, E, sf, b, ef, c, mean_method)
            amax = max(amax, ea)
    return D, amax


@nb.njit(cache=True)
def local_path(h, m, lam, E, K, n, notch, ls, le, st):
    """Local stress ls and strain le at the m pseudo-elastic turning points lam h (Masing branches, memory rule; st =
    integer work row of the open reversal points)."""
    k = 0
    for i in range(m):
        x = lam * h[i]
        while k > 0:                                    # loops closed by x: continue on the branch they interrupted
            t = lam * h[st[k - 1]]
            ref = lam * h[st[k - 2]] if k > 1 else -t   # k = 1: the branch meets the cyclic curve at -t
            if (x - ref) * (x - t) < 0.0:
                break
            k -= 2 if k > 1 else 1
        if k == 0:                                      # on the cyclic curve from zero
            a = local_stress(abs(x), E, K, n, notch)
            ls[i], le[i] = math.copysign(a, x), math.copysign(ro_strain(a, E, K, n), x)
        else:                                           # doubled branch from the reversal point j
            j = st[k - 1]
            d = x - lam * h[j]
            a = local_stress(0.5 * abs(d), E, K, n, notch)
            ls[i], le[i] = ls[j] + math.copysign(2.0 * a, d), le[j] + math.copysign(2.0 * ro_strain(a, E, K, n), d)
        st[k] = i
        k += 1


@nb.njit(cache=True)
def pair_cycles(h, m, st, i0, i1, cnt):
    """ASTM E1049 three-point rainflow of the m turning points h by index: cycle j between the points i0[j], i1[j] with
    the count cnt[j] (1 or 0.5); returns the number of cycles."""
    top = bot = nc = 0
    for i in range(m):
        st[top] = i
        top += 1
        while top - bot >= 3 and abs(h[st[top - 1]] - h[st[top - 2]]) >= abs(h[st[top - 2]] - h[st[top - 3]]):
            i0[nc], i1[nc] = st[top - 3], st[top - 2]
            if top - bot == 3:                          # contains the starting point: half cycle
                cnt[nc] = 0.5
                bot += 1
            else:
                cnt[nc] = 1.0
                st[top - 3] = st[top - 1]
                top -= 2
            nc += 1
    for j in range(bot, top - 1):                       # residue: half cycles
        i0[nc], i1[nc], cnt[nc] = st[j], st[j + 1], 0.5
        nc += 1
    return nc


@nb.njit(cache=True)
def memory_damage(h, m, i0, i1, cnt, nc, lam, E, K, n, sf, b, ef, c, notch, mean_method, ls, le, st):
    """(Miner damage, largest local strain amplitude) of the counted loops on the local path of lam h."""
    local_path(h, m, lam, E, K, n, notch, ls, le, st)
    D = amax = 0.0
    for j in range(nc):
        p, q = i0[j], i1[j]
        ea = 0.5 * abs(le[p] - le[q])
        D += _miner(cnt[j], ea, 0.5 * (ls[p] + ls[q]), max(ls[p], ls[q]), E, sf, b, ef, c, mean_method)
        amax = max(amax, ea)
    return D, amax


@nb.njit(cache=True)
def _damage(mem, lam, rng, mean, cnt, nc, h, m, i0, i1, ls, le, st, E, K, n, sf, b, ef, c, notch, mean_method):
    if mem:
        return memory_damage(h, m, i0, i1, cnt, nc, lam, E, K, n, sf, b, ef, c, notch, mean_method, ls, le, st)
    return en_damage(rng, mean, cnt, nc, lam, E, K, n, sf, b, ef, c, notch, mean_method)


@nb.njit(cache=True)
def en_result(mem, rng, mean, cnt, nc, h, m, i0, i1, E, K, n, sf, b, ef, c, notch, mean_method, blocks):
    """(damage per block, safety on the elastic stress, largest local strain amplitude); mem: the loops i0, i1 of the
    turning points h on the memory path, else the elastic cycles rng, mean."""
    ls, le, st = np.empty(m), np.empty(m), np.empty(m, np.int64)
    a = (rng, mean, cnt, nc, h, m, i0, i1, ls, le, st, E, K, n, sf, b, ef, c, notch, mean_method)
    D1, amax = _damage(mem, 1.0, *a)
    if nc == 0 or amax <= 0.0:
        return D1, math.inf, amax
    lo, hi = 0.0, 1.0
    while blocks * _damage(mem, hi, *a)[0] < 1.0:
        lo = hi
        hi *= 2.0
        if hi > 1e6:
            return D1, math.inf, amax
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if blocks * _damage(mem, mid, *a)[0] < 1.0:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-12 * hi:
            break
    return D1, 0.5 * (lo + hi), amax


@nb.njit(parallel=True, cache=True)
def strain_life_nodes(F, S, node, eq_method, mean_method, notch, E, K, n, sf, b, ef, c, blocks, closed, memory,
                      out_D, out_sf, out_amp):
    """Equivalent elastic stress history per (node, material) pair (as `rainflow.history_nodes`), rainflow, local
    strain by the notch rule (with sequence memory or per cycle), Coffin-Manson-Basquin life with the mean-stress
    correction, Miner."""
    for p in nb.prange(node.shape[0]):
        x = rf.equivalent_history(F, S, node[p], eq_method)
        if memory:
            if closed and x.shape[0] > 1:
                x = rf.close_block(x)
            h = np.empty(x.shape[0] + 1)
            m = rf.reversals(x, h)
            i0, i1, cnt = np.empty(m, np.int64), np.empty(m, np.int64), np.empty(m)
            nc = pair_cycles(h, m, np.empty(m, np.int64), i0, i1, cnt)
            rng = mean = np.empty(0)
        else:
            rng, mean, cnt, nc = rf.cycles(x, closed)
            h, m, i0, i1 = np.empty(0), 0, np.empty(0, np.int64), np.empty(0, np.int64)
        out_D[p], out_sf[p], out_amp[p] = en_result(memory, rng, mean, cnt, nc, h, m, i0, i1, E[p], K[p], n[p], sf[p],
                                                    b[p], ef[p], c[p], notch, mean_method, blocks)
