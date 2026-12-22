"""Stress-life fatigue kernels (numba): equivalent stress with a sign, rainflow counting, Miner damage, safety factor.

Rainflow = the three-point method of ASTM E1049-85 (2017), section 5.4.4, on the reversals (turning points) of the
history: a range Y between the last three points that is not larger than the following range X is counted as a full
cycle, unless it contains the starting point, then as a half cycle; what is left at the end (the residue) is counted as
half cycles. This is also the algorithm of the `rainflow` Python package (a 2-point history gives one half cycle).
A repeated block is closed first (`close_block`): it is rotated to start and end at its largest absolute value, so
every cycle of the repetition is a full cycle (ASTM E1049 5.4.4 note on repeated histories).

S-N in stress amplitudes s (Basquin with a knee): N(s) = N_D (S_D / s)^k for s >= S_D, N_D (S_D / s)^k2 below,
k2 = 0 = fatigue limit (no damage below S_D). Mean stress: Goodman s / (1 - s_m / Rm), Gerber s / (1 - (s_m / Rm)^2),
only for a tensile mean (a compressive mean gives no benefit). Miner: D = sum n_i / N_i. Safety = the multiple of the
stress (amplitudes and means together) at which `blocks` repetitions give D = 1, by bisection (D is non-decreasing).

Voigt order of FEAB: xx yy zz xy xz yz.
"""
from __future__ import annotations

import math

import numba as nb
import numpy as np

EQ_SIGNED_VM = 0
EQ_MAX_PRINCIPAL = 1
MEAN_NONE = 0
MEAN_GOODMAN = 1
MEAN_GERBER = 2


@nb.njit(cache=True)
def principal(sx, sy, sz, txy, txz, tyz):
    """Principal stresses e1 >= e2 >= e3 of a symmetric tensor (closed form of the cubic, Smith 1961)."""
    q = (sx + sy + sz) / 3.0
    a, b, c = sx - q, sy - q, sz - q
    p1 = txy * txy + txz * txz + tyz * tyz
    p2 = a * a + b * b + c * c + 2.0 * p1
    if p2 <= 1e-30 * (q * q + 1e-300):
        return q, q, q
    p = math.sqrt(p2 / 6.0)
    det = a * (b * c - tyz * tyz) - txy * (txy * c - tyz * txz) + txz * (txy * tyz - b * txz)
    r = det / (2.0 * p * p * p)
    if r <= -1.0:
        phi = math.pi / 3.0
    elif r >= 1.0:
        phi = 0.0
    else:
        phi = math.acos(r) / 3.0
    e1 = q + 2.0 * p * math.cos(phi)
    e3 = q + 2.0 * p * math.cos(phi + 2.0 * math.pi / 3.0)
    return e1, 3.0 * q - e1 - e3, e3


@nb.njit(cache=True)
def equivalent(sx, sy, sz, txy, txz, tyz, method):
    """Signed von Mises (sign of the principal stress of the largest magnitude) or that principal stress itself."""
    e1, _e2, e3 = principal(sx, sy, sz, txy, txz, tyz)
    dom = e1 if abs(e1) >= abs(e3) else e3
    if method == EQ_MAX_PRINCIPAL:
        return dom
    vm = math.sqrt(max(0.0, 0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3.0 * (txy * txy + txz * txz + tyz * tyz)))
    return vm if dom >= 0.0 else -vm


@nb.njit(cache=True)
def reversals(x, out):
    """Turning points of x into out (first and last point included, plateaus skipped); returns their number."""
    n = x.shape[0]
    if n == 0:
        return 0
    m = 0
    out[m] = x[0]
    m += 1
    last = x[0]
    d_last = 0.0
    for i in range(1, n):
        d = x[i] - last
        if d == 0.0:
            continue
        if d_last * d < 0.0:
            out[m] = last
            m += 1
        d_last = d
        last = x[i]
    if n > 1:                                      # the last point (never written above)
        out[m] = last
        m += 1
    return m


@nb.njit(cache=True)
def rainflow(x, rng, mean, cnt):
    """ASTM E1049 three-point rainflow of the history x; writes range, mean and count (1 or 0.5); returns the number."""
    rev = np.empty(x.shape[0] + 1)
    m = reversals(x, rev)
    return stack_count(rev, m, np.empty(max(m, 1)), rng, mean, cnt)


@nb.njit(cache=True)
def stack_count(rev, m, st, rng, mean, cnt):
    """The three-point stack of the m reversals rev (work row st, length >= m): writes the cycles, returns their number."""
    top = 0                      # stack size
    bot = 0                      # index of the first point still in the stack (the starting point)
    nc = 0
    for i in range(m):
        st[top] = rev[i]
        top += 1
        while top - bot >= 3:
            X = abs(st[top - 1] - st[top - 2])
            Y = abs(st[top - 2] - st[top - 3])
            if X < Y:
                break
            rng[nc] = Y
            mean[nc] = 0.5 * (st[top - 2] + st[top - 3])
            if top - bot == 3:                     # Y contains the starting point: half cycle, drop the start
                cnt[nc] = 0.5
                bot += 1
            else:                                  # full cycle: remove its two points
                cnt[nc] = 1.0
                st[top - 3] = st[top - 1]
                top -= 2
            nc += 1
    for j in range(bot, top - 1):                  # residue: half cycles
        rng[nc] = abs(st[j + 1] - st[j])
        mean[nc] = 0.5 * (st[j + 1] + st[j])
        cnt[nc] = 0.5
        nc += 1
    return nc


@nb.njit(cache=True)
def close_block(x):
    """A repeated block rotated to start and end at its largest |value| (every cycle of the repetition closes)."""
    out = np.empty(x.shape[0] + 1)
    close_into(x, out)
    return out


@nb.njit(cache=True)
def close_into(x, y):
    """`close_block` of x written into y (length >= len(x) + 1); returns len(x) + 1."""
    n = x.shape[0]
    j = 0
    best = -1.0
    for i in range(n):
        if abs(x[i]) > best:
            best = abs(x[i])
            j = i
    for i in range(n):
        y[i] = x[(j + i) % n]
    y[n] = x[j]
    return n + 1


@nb.njit(cache=True)
def cycles(x, closed):
    """Merged rainflow cycles of x (closed first when `closed` and longer than 1 point): (range, mean, count, number)."""
    if closed and x.shape[0] > 1:
        x = close_block(x)
    L = x.shape[0] + 1
    rng, mean, cnt = np.empty(L), np.empty(L), np.empty(L)
    return rng, mean, cnt, merge(rng, mean, cnt, rainflow(x, rng, mean, cnt))


@nb.njit(cache=True)
def history(F, S, j, H):
    """H (T, 6) = the stress history sum_q F[t, q] S[j, :, q] of node j (T factors of the K source cases)."""
    for t in range(F.shape[0]):
        for c in range(6):
            v = 0.0
            for q in range(F.shape[1]):
                v += F[t, q] * S[j, c, q]
            H[t, c] = v


@nb.njit(cache=True)
def cycles_to_failure(s, SD, ND, k, k2):
    if s <= 0.0:
        return math.inf
    if s >= SD:
        return ND * (SD / s) ** k
    if k2 <= 0.0:
        return math.inf
    return ND * (SD / s) ** k2


@nb.njit(cache=True)
def miner(rng, mean, cnt, nc, lam, SD, ND, k, k2, Rm, mean_method, sign=1.0):
    """Damage of the cycles with every stress multiplied by lam (amplitude 0.5 range lam, mean sign lam mean;
    sign = -1: the cycles of the history multiplied by -lam, the means change sign)."""
    D = 0.0
    for i in range(nc):
        s = 0.5 * rng[i] * lam
        sm = sign * mean[i] * lam
        if mean_method != MEAN_NONE and sm > 0.0 and Rm > 0.0:
            r = sm / Rm
            if r >= 1.0:
                return math.inf
            s = s / (1.0 - r) if mean_method == MEAN_GOODMAN else s / (1.0 - r * r)
        N = cycles_to_failure(s, SD, ND, k, k2)
        if N < 1.0:
            N = 1.0
        D += cnt[i] / N
    return D


@nb.njit(cache=True)
def node_result(rng, mean, cnt, nc, lam, SD, ND, k, k2, Rm, mean_method, blocks):
    """(damage per block, safety factor on the stress, largest amplitude) of cycles scaled by lam (signed)."""
    a = abs(lam)
    amax = 0.0
    for i in range(nc):
        amax = max(amax, 0.5 * rng[i] * a)
    D1 = _d(rng, mean, cnt, nc, lam, 1.0, SD, ND, k, k2, Rm, mean_method)
    if nc == 0 or amax <= 0.0:
        return D1, math.inf, amax
    lo, hi = 0.0, 1.0
    while blocks * _d(rng, mean, cnt, nc, lam, hi, SD, ND, k, k2, Rm, mean_method) < 1.0:
        lo = hi
        hi *= 2.0
        if hi > 1e6:
            return D1, math.inf, amax
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if blocks * _d(rng, mean, cnt, nc, lam, mid, SD, ND, k, k2, Rm, mean_method) < 1.0:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-12 * hi:
            break
    return D1, 0.5 * (lo + hi), amax


@nb.njit(cache=True)
def _d(rng, mean, cnt, nc, lam, mult, SD, ND, k, k2, Rm, mean_method):
    a = abs(lam) * mult
    if lam >= 0:
        return miner(rng, mean, cnt, nc, a, SD, ND, k, k2, Rm, mean_method)
    return miner(rng, mean, cnt, nc, a, SD, ND, k, k2, Rm, mean_method, -1.0)


@nb.njit(cache=True)
def merge(rng, mean, cnt, nc):
    """Add up cycles with the same range and mean (relative 1e-12); returns the new number (speeds up the bisection)."""
    if nc == 0:
        return 0
    scale = 1e-300
    for i in range(nc):
        scale = max(scale, abs(rng[i]), abs(mean[i]))
    tol = 1e-12 * scale
    order = np.argsort(rng[:nc])
    r2, m2, c2 = rng[order].copy(), mean[order].copy(), cnt[order].copy()
    m = 0
    for i in range(nc):
        found = False
        j = m - 1
        while j >= 0 and r2[i] - rng[j] <= tol:
            if abs(m2[i] - mean[j]) <= tol:
                cnt[j] += c2[i]
                found = True
                break
            j -= 1
        if not found:
            rng[m], mean[m], cnt[m] = r2[i], m2[i], c2[i]
            m += 1
    return m


@nb.njit(cache=True)
def equivalent_history(F, S, j, eq_method):
    """The equivalent stress history (T,) of node j: sigma(t) = sum_c F[t, c] S[j, :, c], then `equivalent`."""
    T = F.shape[0]
    x = np.empty(T)
    for t in range(T):
        s0 = s1 = s2 = s3 = s4 = s5 = 0.0
        for c in range(F.shape[1]):
            f = F[t, c]
            s0 += f * S[j, 0, c]
            s1 += f * S[j, 1, c]
            s2 += f * S[j, 2, c]
            s3 += f * S[j, 3, c]
            s4 += f * S[j, 4, c]
            s5 += f * S[j, 5, c]
        x[t] = equivalent(s0, s1, s2, s3, s4, s5, eq_method)
    return x


@nb.njit(parallel=True, cache=True)
def range_loss(F, S, eq_method, own, full):
    """Non-proportional histories: own[j] = half the range of the signed equivalent stress of node j, full[j] = half the
    equivalent of the largest stress DIFFERENCE between two times (two sweeps from the largest state: a lower bound of the
    largest one). The two agree when the principal directions stay; own < full = the sign of the equivalent does not follow
    the load (a shear reversal), the amplitude is too low."""
    T = F.shape[0]
    for j in nb.prange(S.shape[0]):
        H = np.empty((T, 6))
        history(F, S, j, H)
        lo, hi, at, big = math.inf, -math.inf, 0, -1.0
        for t in range(T):
            v = equivalent(H[t, 0], H[t, 1], H[t, 2], H[t, 3], H[t, 4], H[t, 5], eq_method)
            lo, hi = min(lo, v), max(hi, v)
            if abs(v) > big:
                big, at = abs(v), t
        top = 0.0
        for _ in range(2):
            far, best = at, -1.0
            for t in range(T):
                d = abs(equivalent(H[t, 0] - H[at, 0], H[t, 1] - H[at, 1], H[t, 2] - H[at, 2], H[t, 3] - H[at, 3],
                                   H[t, 4] - H[at, 4], H[t, 5] - H[at, 5], eq_method))
                if d > best:
                    best, far = d, t
            top, at = max(top, best), far
        own[j], full[j] = 0.5 * (hi - lo), 0.5 * top


@nb.njit(parallel=True, cache=True)
def history_nodes(F, S, node, eq_method, mean_method, SD, ND, k, k2, Rm, blocks, closed, out_D, out_sf, out_amp):
    """Non-proportional loading. F (T, K) factors of the K source cases, S (n, 6, K) their nodal stresses; one entry per
    (node, material) pair: node[p] and the S-N data of the pair."""
    for p in nb.prange(node.shape[0]):
        rng, mean, cnt, nc = cycles(equivalent_history(F, S, node[p], eq_method), closed)
        out_D[p], out_sf[p], out_amp[p] = node_result(rng, mean, cnt, nc, 1.0, SD[p], ND[p], k[p], k2[p], Rm[p], mean_method, blocks)


@nb.njit(parallel=True, cache=True)
def proportional_nodes(f, S1, node, eq_method, mean_method, SD, ND, k, k2, Rm, blocks, closed, out_D, out_sf, out_amp):
    """One source case: sigma(t) = f(t) S1, and the equivalent is homogeneous of degree 1 (eq(f S) = f eq(S)), so the
    rainflow of f(t) is counted once and scaled by eq(S1) per node."""
    rng, mean, cnt, nc = cycles(f, closed)
    for p in nb.prange(node.shape[0]):
        j = node[p]
        e = equivalent(S1[j, 0], S1[j, 1], S1[j, 2], S1[j, 3], S1[j, 4], S1[j, 5], eq_method)
        out_D[p], out_sf[p], out_amp[p] = node_result(rng, mean, cnt, nc, e, SD[p], ND[p], k[p], k2[p], Rm[p], mean_method, blocks)


def count(history, closed: bool = False) -> np.ndarray:
    """Rainflow cycles of one history: (m, 3) = range, mean, count (0.5 = half cycle), in the order of counting."""
    x = np.ascontiguousarray(history, dtype=np.float64)
    if closed and len(x) > 1:
        x = close_block(x)
    L = len(x) + 1
    rng, mean, cnt = np.empty(L), np.empty(L), np.empty(L)
    nc = rainflow(x, rng, mean, cnt)
    return np.column_stack([rng[:nc], mean[:nc], cnt[:nc]])
