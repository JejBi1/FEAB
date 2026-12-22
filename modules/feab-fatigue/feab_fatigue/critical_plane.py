"""Critical-plane fatigue kernels (numba): Findley and a normal-stress criterion, plane search per node.

On a plane with the unit normal n the stress tensor sigma(t) gives the normal stress sigma_n = n . sigma n and the shear
vector tau = sigma n - sigma_n n in the plane. Shear under non-proportional loading: tau is projected onto `ndirs`
directions d(theta) = cos(theta) e1 + sin(theta) e2 of the plane (theta in [0, pi)); every projection tau_d(t) is
counted by rainflow, and the direction with the largest damage decides (for an elliptical path this gives the major
semi-axis). At the final plane the direction is refined by a golden-section search.

Findley (1959): f = tau_a + k sigma_n,max per shear cycle, sigma_n,max = the largest normal stress on the plane over the
block (conservative for variable amplitude: the largest value of the block is taken for every cycle). The equivalent
amplitude f / lambda enters the uniaxial S-N curve; lambda = (k + sqrt(1 + k^2)) / 2 makes uniaxial fully reversed
tension sigma_a give f / lambda = sigma_a. k from s = f_-1 / t_-1 (Socie and Marquis 2000): k = (2 - s) / (2 sqrt(s - 1)),
then pure torsion tau_a gives f / lambda = s tau_a.
Normal criterion: rainflow of sigma_n(t) with the mean-stress correction of the stress-life analysis (uniaxial: the plane
normal to the principal direction = the max principal method).

Plane search: the given set of normals (a Fibonacci hemisphere) plus the principal directions of the stress at the time of
the largest stress norm; the best `ncand` distinct normals are refined by a pattern search (8 neighbours at the angle h,
h halved without an improvement, down to 1e-3 rad; the best plane then on to 1e-5 rad). Score of a plane = damage
per block, or -1 / amplitude where no cycle damages (fatigue limit), so the search still goes to the largest amplitude.
Voigt order of FEAB: xx yy zz xy xz yz.
"""
from __future__ import annotations

import math

import numba as nb
import numpy as np

from feab_fatigue import rainflow as rf

CRIT_FINDLEY = 0
CRIT_NORMAL = 1
CRIT_FATEMI_SOCIE = 2   # strain-based criteria: kernel feab_fatigue.strain_critical_plane
CRIT_BROWN_MILLER = 3
H_MIN = 1e-3            # rad: end of the pattern search of every candidate
H_FINAL = 1e-5          # rad: end of the pattern search of the best plane
GOLDEN_STEPS = 40       # direction refinement at the final plane


def findley_k(s: float) -> float:
    """k of Findley from s = f_-1 / t_-1 in (1, 2]."""
    if not 1.0 < s <= 2.0:
        raise ValueError(f"the ratio s = f_-1 / t_-1 must be in (1, 2], got {s}")
    return (2.0 - s) / (2.0 * math.sqrt(s - 1.0))


def findley_lambda(k: float) -> float:
    return 0.5 * (k + math.sqrt(1.0 + k * k))


def hemisphere(m: int) -> np.ndarray:
    """m unit normals spread evenly over the half sphere z >= 0 (Fibonacci lattice)."""
    i = np.arange(m) + 0.5
    z = 1.0 - i / m
    r = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    phi = i * math.pi * (3.0 - math.sqrt(5.0))
    return np.ascontiguousarray(np.column_stack([r * np.cos(phi), r * np.sin(phi), z]))


@nb.njit(cache=True)
def _basis(n0, n1, n2):
    """Two unit vectors e1, e2 of the plane with the normal n (right-handed: e2 = n x e1)."""
    if abs(n0) < 0.9:
        a0, a1, a2 = 1.0, 0.0, 0.0
    else:
        a0, a1, a2 = 0.0, 1.0, 0.0
    d = a0 * n0 + a1 * n1 + a2 * n2
    u0, u1, u2 = a0 - d * n0, a1 - d * n1, a2 - d * n2
    L = math.sqrt(u0 * u0 + u1 * u1 + u2 * u2)
    u0, u1, u2 = u0 / L, u1 / L, u2 / L
    return u0, u1, u2, n1 * u2 - n2 * u1, n2 * u0 - n0 * u2, n0 * u1 - n1 * u0


@nb.njit(cache=True)
def _project(H, n0, n1, n2, sn, t1, t2):
    """sigma_n(t) and the shear components in the plane basis (t1, t2) of the history H (T, 6)."""
    u0, u1, u2, v0, v1, v2 = _basis(n0, n1, n2)
    for t in range(H.shape[0]):
        sx, sy, sz, txy, txz, tyz = H[t, 0], H[t, 1], H[t, 2], H[t, 3], H[t, 4], H[t, 5]
        w0 = sx * n0 + txy * n1 + txz * n2            # traction sigma n
        w1 = txy * n0 + sy * n1 + tyz * n2
        w2 = txz * n0 + tyz * n1 + sz * n2
        sn[t] = w0 * n0 + w1 * n1 + w2 * n2
        t1[t] = w0 * u0 + w1 * u1 + w2 * u2
        t2[t] = w0 * v0 + w1 * v1 + w2 * v2


@nb.njit(cache=True)
def _count(x, closed, rng, mean, cnt, wk):
    """Rainflow of x (closed block first) as `rainflow.rainflow`, without allocation: wk (3, T + 2) work rows."""
    n = x.shape[0]
    y = wk[0]
    if closed and n > 1:
        n = rf.close_into(x, y)
    else:
        for i in range(n):
            y[i] = x[i]
    m = rf.reversals(y[:n], wk[1])
    return rf.stack_count(wk[1], m, wk[2], rng, mean, cnt)


@nb.njit(cache=True)
def _noise(rng, nc, snmax):
    """Shear range below which a cycle is the rounding of the stresses: Findley gives every cycle the whole k sigma_n,max, so
    such cycles would count as real ones."""
    top = abs(snmax)
    for i in range(nc):
        top = max(top, rng[i])
    return 1e-9 * top


@nb.njit(cache=True)
def _inverse_safety(rng, mean, nc, SD, Rm, mean_method):
    """Largest 1 / (load factor to S_D) of the cycles of a normal stress history, with the mean stress correction."""
    top = 0.0
    for i in range(nc):
        if rng[i] <= 0.0:
            continue
        p = 0.5 * rng[i] / SD
        q = mean[i] / Rm if mean_method != rf.MEAN_NONE and mean[i] > 0.0 and Rm > 0.0 else 0.0
        top = max(top, 0.5 * (p + math.sqrt(p * p + 4.0 * q * q)) if mean_method == rf.MEAN_GERBER else p + q)
    return top


@nb.njit(cache=True)
def _findley_damage(rng, cnt, nc, snmax, kf, lamf, SD, ND, k, k2):
    """(damage, largest equivalent amplitude) of the shear cycles with f / lambda."""
    D = 0.0
    amax = 0.0
    tol = _noise(rng, nc, snmax)
    for i in range(nc):
        s = (0.5 * rng[i] + kf * snmax) / lamf
        if s <= 0.0 or rng[i] <= tol:
            continue
        amax = max(amax, s)
        N = rf.cycles_to_failure(s, SD, ND, k, k2)
        if N < 1.0:
            N = 1.0
        D += cnt[i] / N
    return D, amax


@nb.njit(cache=True)
def _score(D, amax):
    if D > 0.0:
        return D
    return -1.0 / (amax + 1e-300)


@nb.njit(cache=True)
def _direction(t1, t2, theta, x):
    c, s = math.cos(theta), math.sin(theta)
    for t in range(t1.shape[0]):
        x[t] = c * t1[t] + s * t2[t]


@nb.njit(cache=True)
def plane_score(H, n0, n1, n2, crit, kf, lamf, mean_method, SD, ND, k, k2, Rm, closed, ndirs, sn, t1, t2, x, rng, mean, cnt, wk):
    """(score, damage, amplitude, best direction angle) of one plane."""
    _project(H, n0, n1, n2, sn, t1, t2)
    if crit == CRIT_NORMAL:
        nc = _count(sn, closed, rng, mean, cnt, wk)
        D = rf.miner(rng, mean, cnt, nc, 1.0, SD, ND, k, k2, Rm, mean_method)
        amax = 0.0
        for i in range(nc):
            amax = max(amax, 0.5 * rng[i])
        return _score(D, _inverse_safety(rng, mean, nc, SD, Rm, mean_method)), D, amax, 0.0
    snmax = sn[0]
    for t in range(1, sn.shape[0]):
        snmax = max(snmax, sn[t])
    best, bD, bA, bth = -math.inf, 0.0, 0.0, 0.0
    for j in range(ndirs):
        th = math.pi * j / ndirs
        _direction(t1, t2, th, x)
        nc = _count(x, closed, rng, mean, cnt, wk)
        D, amax = _findley_damage(rng, cnt, nc, snmax, kf, lamf, SD, ND, k, k2)
        sc = _score(D, amax)
        if sc > best:
            best, bD, bA, bth = sc, D, amax, th
    return best, bD, bA, bth


@nb.njit(cache=True)
def _refine_direction(H, n0, n1, n2, th0, half, kf, lamf, SD, ND, k, k2, closed, sn, t1, t2, x, rng, mean, cnt, wk):
    """Golden-section search of the shear direction in [th0 - half, th0 + half] at a fixed plane; returns the angle."""
    _project(H, n0, n1, n2, sn, t1, t2)
    snmax = sn[0]
    for t in range(1, sn.shape[0]):
        snmax = max(snmax, sn[t])
    g = 0.5 * (math.sqrt(5.0) - 1.0)
    a, b = th0 - half, th0 + half
    c, d = b - g * (b - a), a + g * (b - a)

    def f(th):
        _direction(t1, t2, th, x)
        nc = _count(x, closed, rng, mean, cnt, wk)
        D, amax = _findley_damage(rng, cnt, nc, snmax, kf, lamf, SD, ND, k, k2)
        return _score(D, amax)

    fc, fd = f(c), f(d)
    f0 = f(th0)
    for _ in range(GOLDEN_STEPS):
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = f(d)
    th = 0.5 * (a + b)
    return th if f(th) >= f0 else th0


@nb.njit(cache=True)
def _normalise(a0, a1, a2):
    L = math.sqrt(a0 * a0 + a1 * a1 + a2 * a2)
    a0, a1, a2 = a0 / L, a1 / L, a2 / L
    if a2 < 0.0 or (a2 == 0.0 and (a1 < 0.0 or (a1 == 0.0 and a0 < 0.0))):
        return -a0, -a1, -a2
    return a0, a1, a2


@nb.njit(cache=True)
def start_normals(X, planes, extra):
    """(P, V): the given normals + the 3 principal directions of the Voigt history X (T, 6) at the time of its largest
    norm (P with `extra` >= 3 rows after the given ones, the rows after the first 3 left to the caller), V = those
    directions as columns."""
    tm, best = 0, -1.0
    for t in range(X.shape[0]):
        q = 0.0
        for c in range(3):
            q += X[t, c] * X[t, c]
        for c in range(3, 6):
            q += 2.0 * X[t, c] * X[t, c]
        if q > best:
            best, tm = q, t
    A = np.empty((3, 3))
    A[0, 0], A[1, 1], A[2, 2] = X[tm, 0], X[tm, 1], X[tm, 2]
    A[0, 1] = A[1, 0] = X[tm, 3]
    A[0, 2] = A[2, 0] = X[tm, 4]
    A[1, 2] = A[2, 1] = X[tm, 5]
    _w, V = np.linalg.eigh(A)
    m0 = planes.shape[0]
    P = np.empty((m0 + extra, 3))
    P[:m0] = planes
    for c in range(3):
        P[m0 + c, 0], P[m0 + c, 1], P[m0 + c, 2] = _normalise(V[0, c], V[1, c], V[2, c])
    return P, V


@nb.njit(cache=True)
def candidates(P, sc, ncand, spacing):
    """(cand (ncand, 3), number found, index of the best plane): the best-scoring normals at least 2 spacing apart."""
    order = np.argsort(-sc)
    cand = np.empty((ncand, 3))
    nca = 0
    cmin = math.cos(2.0 * spacing)
    for ii in range(P.shape[0]):
        i = order[ii]
        ok = True
        for q in range(nca):
            if abs(P[i, 0] * cand[q, 0] + P[i, 1] * cand[q, 1] + P[i, 2] * cand[q, 2]) > cmin:
                ok = False
                break
        if ok:
            cand[nca] = P[i]
            nca += 1
            if nca == ncand:
                break
    return cand, nca, order[0]


@nb.njit(cache=True)
def neighbour(n0, n1, n2, u0, u1, u2, v0, v1, v2, ch, shh, dd):
    """Neighbour dd (0..7: +-e1, +-e2, the 4 diagonals) of the normal n tilted by the angle h (ch, shh = cos, sin h)."""
    r2 = math.sqrt(0.5)
    if dd < 4:
        a = 1.0 if dd == 0 else (-1.0 if dd == 1 else 0.0)
        bb = 1.0 if dd == 2 else (-1.0 if dd == 3 else 0.0)
    else:
        a = r2 if (dd == 4 or dd == 5) else -r2
        bb = r2 if (dd == 4 or dd == 6) else -r2
    return _normalise(ch * n0 + shh * (a * u0 + bb * v0), ch * n1 + shh * (a * u1 + bb * v1), ch * n2 + shh * (a * u2 + bb * v2))


@nb.njit(cache=True)
def node_plane(H, planes, ncand, spacing, crit, kf, lamf, mean_method, SD, ND, k, k2, Rm, blocks, closed, ndirs):
    """Critical plane of one node: (damage per block, safety, amplitude, n0, n1, n2)."""
    T = H.shape[0]
    sn, t1, t2, x = np.empty(T), np.empty(T), np.empty(T), np.empty(T)
    L = T + 2
    rng, mean, cnt = np.empty(L), np.empty(L), np.empty(L)
    wk = np.empty((3, L))
    # start normals: the set + the principal directions at the time of the largest stress norm
    P = start_normals(H, planes, 3)[0]
    m = P.shape[0]
    sc = np.empty(m)
    for i in range(m):
        sc[i] = plane_score(H, P[i, 0], P[i, 1], P[i, 2], crit, kf, lamf, mean_method, SD, ND, k, k2, Rm, closed, ndirs,
                            sn, t1, t2, x, rng, mean, cnt, wk)[0]
    cand, nca, i0 = candidates(P, sc, ncand, spacing)
    gbest, g0, g1, g2 = -math.inf, P[i0, 0], P[i0, 1], P[i0, 2]
    for q in range(nca + 1):                 # the candidates to H_MIN, then the best one on to H_FINAL
        if q < nca:
            n0, n1, n2, h, hmin = cand[q, 0], cand[q, 1], cand[q, 2], spacing, H_MIN
        else:
            n0, n1, n2, h, hmin = g0, g1, g2, H_MIN, H_FINAL
        s = plane_score(H, n0, n1, n2, crit, kf, lamf, mean_method, SD, ND, k, k2, Rm, closed, ndirs, sn, t1, t2, x, rng, mean, cnt, wk)[0]
        it = 0
        while h > hmin and it < 400:
            it += 1
            u0, u1, u2, v0, v1, v2 = _basis(n0, n1, n2)
            ch, shh = math.cos(h), math.sin(h)
            bs, b0, b1, b2 = s, n0, n1, n2
            for dd in range(8):
                w0, w1, w2 = neighbour(n0, n1, n2, u0, u1, u2, v0, v1, v2, ch, shh, dd)
                sw = plane_score(H, w0, w1, w2, crit, kf, lamf, mean_method, SD, ND, k, k2, Rm, closed, ndirs,
                                 sn, t1, t2, x, rng, mean, cnt, wk)[0]
                if sw > bs:
                    bs, b0, b1, b2 = sw, w0, w1, w2
            if bs > s:
                s, n0, n1, n2 = bs, b0, b1, b2
            else:
                h *= 0.5
        if s > gbest:
            gbest, g0, g1, g2 = s, n0, n1, n2
    # final plane: the cycles of the decisive history, merged; damage and safety with the stress multiple
    if crit == CRIT_NORMAL:
        _project(H, g0, g1, g2, sn, t1, t2)
        nc = rf.merge(rng, mean, cnt, _count(sn, closed, rng, mean, cnt, wk))
        D, sf, amp = rf.node_result(rng, mean, cnt, nc, 1.0, SD, ND, k, k2, Rm, mean_method, blocks)
        return D, sf, amp, g0, g1, g2
    th = plane_score(H, g0, g1, g2, crit, kf, lamf, mean_method, SD, ND, k, k2, Rm, closed, ndirs, sn, t1, t2, x, rng, mean, cnt, wk)[3]
    th = _refine_direction(H, g0, g1, g2, th, math.pi / ndirs, kf, lamf, SD, ND, k, k2, closed, sn, t1, t2, x, rng, mean, cnt, wk)
    _project(H, g0, g1, g2, sn, t1, t2)
    snmax = sn[0]
    for t in range(1, T):
        snmax = max(snmax, sn[t])
    _direction(t1, t2, th, x)
    nc = _count(x, closed, rng, mean, cnt, wk)
    tol = _noise(rng, nc, snmax)
    for i in range(nc):                                   # equivalent amplitudes as ranges of zero-mean cycles
        rng[i] = 2.0 * max((0.5 * rng[i] + kf * snmax) / lamf, 0.0) if rng[i] > tol else 0.0
        mean[i] = 0.0
    nc = rf.merge(rng, mean, cnt, nc)
    D, sf, amp = rf.node_result(rng, mean, cnt, nc, 1.0, SD, ND, k, k2, Rm, rf.MEAN_NONE, blocks)
    return D, sf, amp, g0, g1, g2


@nb.njit(parallel=True, cache=True)
def critical_plane_nodes(F, S, node, planes, ncand, spacing, crit, kf, lamf, mean_method, SD, ND, k, k2, Rm, blocks,
                         closed, ndirs, out_D, out_sf, out_amp, out_n):
    """F (T, K) factors of the K source cases, S (n, 6, K) their nodal stresses; one entry per (node, material) pair."""
    T = F.shape[0]
    for p in nb.prange(node.shape[0]):
        H = np.empty((T, 6))
        rf.history(F, S, node[p], H)
        D, sf, amp, n0, n1, n2 = node_plane(H, planes, ncand, spacing, crit, kf, lamf, mean_method, SD[p], ND[p], k[p],
                                            k2[p], Rm[p], blocks, closed, ndirs)
        out_D[p], out_sf[p], out_amp[p] = D, sf, amp
        out_n[p, 0], out_n[p, 1], out_n[p, 2] = n0, n1, n2
