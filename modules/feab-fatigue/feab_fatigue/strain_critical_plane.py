"""Strain-based critical-plane fatigue kernels (numba): Fatemi-Socie and Brown-Miller.

Local strain from the linear-elastic FE stress history H(t) (pseudo-elastic, Voigt xx yy zz xy xz yz):
- equivalent elastic amplitude e = half the largest von Mises range over all pairs of time points of the block;
- notch rule (Neuber, Glinka or none, `strain_life.local_stress`) on e with the cyclic Ramberg-Osgood curve gives the
  local equivalent amplitude s and the plastic strain amplitude ep = (s / K')^(1 / n');
- proportional assumption (simplified Hoffmann-Seeger): local stress L(t) = (s / e) H(t); local strain = Hooke of L(t)
  (E, nu) + the plastic part 3/2 p dev(L(t)) with p = ep / s (J2 flow: plastic Poisson's ratio 1/2).
  Uniaxial: the local amplitudes are those of the uniaxial strain-life analysis; pure shear: tau = s / sqrt(3),
  gamma_p = sqrt(3) ep.
Critical plane = the plane (and the direction in it) of the largest engineering shear strain amplitude
gamma_a = (max - min) / 2 of the projection gamma_d(t) (Brown and Miller, Fatemi and Socie). Ties: the largest
amplitude belongs to the two planes of the largest shear of the governing strain range d_eps = eps(t_max) - eps(t_min)
(at 45 degrees between its extreme principal directions), or to a cone of planes when two of its principal values are
equal (uniaxial-like range); the tie plane with the largest damage decides (cone: 72 samples + a golden-section search).
On that plane every rainflow cycle of gamma_d(t) is evaluated:
- Fatemi-Socie: gamma_a (1 + k sigma_n,max / sigma_y) = tau'_f / G (2N)^b0 + gamma'_f (2N)^c0;
- Brown-Miller: gamma_a + S d_eps_n = A (sigma'_f - 2 sigma_n,m) / E (2N)^b + B eps'_f (2N)^c,
  A = (1 + nu) + (1 - nu) S, B = 1.5 + 0.5 S (A = 1.3 + 0.7 S for nu = 0.3), sigma_n,m = 0 without the Morrow term.
sigma_n,max, sigma_n,m and d_eps_n are block values on the plane (largest local normal stress, middle of its extremes,
range of the normal strain): exact for constant amplitude, conservative for variable amplitude.
Miner damage per block; safety = multiple of the elastic stress at which `blocks` repetitions give D = 1 (the plane and
the direction of the design loading are kept, the plasticity correction is evaluated again for every multiple).
"""
from __future__ import annotations

import math

import numba as nb
import numpy as np

from feab_fatigue import critical_plane as cpk
from feab_fatigue import rainflow as rf
from feab_fatigue import strain_life as enk

CRIT_FATEMI_SOCIE = cpk.CRIT_FATEMI_SOCIE
CRIT_BROWN_MILLER = cpk.CRIT_BROWN_MILLER
TIE_REL = 1e-7          # a tie plane may have this much less shear strain amplitude than the plane found by the search
DEGENERATE_REL = 1e-6   # two principal values of the strain range closer than this (relative) = a cone of tie planes
CONE_SAMPLES = 72       # samples of a cone of tie planes (5 degrees), then a golden-section search


@nb.njit(cache=True)
def eq_amplitude(H):
    """Half the largest von Mises range over all pairs of time points of H (T, 6)."""
    T = H.shape[0]
    best = 0.0
    for i in range(T):
        for j in range(i + 1, T):
            a, b, c = H[i, 0] - H[j, 0], H[i, 1] - H[j, 1], H[i, 2] - H[j, 2]
            d, e, f = H[i, 3] - H[j, 3], H[i, 4] - H[j, 4], H[i, 5] - H[j, 5]
            q = 0.5 * ((a - b) ** 2 + (b - c) ** 2 + (c - a) ** 2) + 3.0 * (d * d + e * e + f * f)
            if q > best:
                best = q
    return 0.5 * math.sqrt(best)


@nb.njit(cache=True)
def mapping(e, E, K, n, notch):
    """(stress ratio s / e, plastic ratio p = ep / s) of the equivalent elastic amplitude e."""
    if e <= 0.0:
        return 1.0, 0.0
    s = enk.local_stress(e, E, K, n, notch)
    if s <= 0.0:
        return 1.0, 0.0
    return s / e, (s / K) ** (1.0 / n) / s


@nb.njit(cache=True)
def local_fill(H, lam, r, p, E, nu, L, Ep):
    """Local stress L and local strain Ep (tensor components, Voigt order) of the history lam H."""
    a = (1.0 + nu) / E
    for t in range(H.shape[0]):
        l0, l1, l2 = lam * r * H[t, 0], lam * r * H[t, 1], lam * r * H[t, 2]
        tr = l0 + l1 + l2
        m = tr / 3.0
        L[t, 0], L[t, 1], L[t, 2] = l0, l1, l2
        Ep[t, 0] = a * l0 - nu / E * tr + 1.5 * p * (l0 - m)
        Ep[t, 1] = a * l1 - nu / E * tr + 1.5 * p * (l1 - m)
        Ep[t, 2] = a * l2 - nu / E * tr + 1.5 * p * (l2 - m)
        for c in range(3, 6):
            v = lam * r * H[t, c]
            L[t, c] = v
            Ep[t, c] = (a + 1.5 * p) * v


@nb.njit(cache=True)
def _gamma_dir(g1, g2, th):
    """Engineering shear strain amplitude (max - min) / 2 of the projection onto the direction th."""
    c, s = math.cos(th), math.sin(th)
    mx, mn = -math.inf, math.inf
    for t in range(g1.shape[0]):
        v = 2.0 * (c * g1[t] + s * g2[t])
        mx = max(mx, v)
        mn = min(mn, v)
    return 0.5 * (mx - mn)


@nb.njit(cache=True)
def plane_gamma(Ep, n0, n1, n2, ndirs, en, g1, g2):
    """(largest shear strain amplitude, its direction angle) of one plane."""
    cpk._project(Ep, n0, n1, n2, en, g1, g2)
    best, bth = -1.0, 0.0
    for j in range(ndirs):
        th = math.pi * j / ndirs
        a = _gamma_dir(g1, g2, th)
        if a > best:
            best, bth = a, th
    return best, bth


@nb.njit(cache=True)
def refine_theta(Ep, n0, n1, n2, th0, half, en, g1, g2):
    """Golden-section search of the direction of the largest shear strain amplitude in [th0 - half, th0 + half]."""
    cpk._project(Ep, n0, n1, n2, en, g1, g2)
    g = 0.5 * (math.sqrt(5.0) - 1.0)
    a, b = th0 - half, th0 + half
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = _gamma_dir(g1, g2, c), _gamma_dir(g1, g2, d)
    f0 = _gamma_dir(g1, g2, th0)
    for _ in range(cpk.GOLDEN_STEPS):
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = _gamma_dir(g1, g2, c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = _gamma_dir(g1, g2, d)
    th = 0.5 * (a + b)
    return th if _gamma_dir(g1, g2, th) >= f0 else th0


@nb.njit(cache=True)
def cycle_reversals(ga, crit, snmax, snm, den, E, nu, sf, b, ef, c, tauf, b0, gf, c0, kfs, sy, S, morrow):
    """2N of one shear cycle with the amplitude ga (inf = no damage)."""
    if ga <= 0.0:
        return math.inf
    if crit == CRIT_FATEMI_SOCIE:
        fac = 1.0 + kfs * snmax / sy
        if fac <= 0.0:
            return math.inf
        G = E / (2.0 * (1.0 + nu))
        return enk.reversals_to_failure(ga * fac, 0.0, 1.0, 1.0, tauf / G, b0, gf, c0, enk.EN_NONE)
    A = (1.0 + nu) + (1.0 - nu) * S
    B = 1.5 + 0.5 * S
    a1 = A * ((sf - 2.0 * snm) if morrow else sf) / E
    if a1 <= 0.0:
        return 1.0
    return enk.reversals_to_failure(ga + S * den, 0.0, 1.0, 1.0, a1, b, B * ef, c, enk.EN_NONE)


@nb.njit(cache=True)
def plane_damage(H, lam, eq, n0, n1, n2, th, crit, E, nu, K, n, notch, sf, b, ef, c, tauf, b0, gf, c0, kfs, sy, S,
                 morrow, closed, L, Ep, sn, t1, t2, x, rng, mean, cnt, wk):
    """(damage per block, largest shear strain amplitude) on the plane n and the direction th for the history lam H."""
    r, p = mapping(lam * eq, E, K, n, notch)
    local_fill(H, lam, r, p, E, nu, L, Ep)
    cpk._project(L, n0, n1, n2, sn, t1, t2)
    snmax, snmin = sn[0], sn[0]
    for t in range(1, sn.shape[0]):
        snmax = max(snmax, sn[t])
        snmin = min(snmin, sn[t])
    cpk._project(Ep, n0, n1, n2, sn, t1, t2)
    enmax, enmin = sn[0], sn[0]
    for t in range(1, sn.shape[0]):
        enmax = max(enmax, sn[t])
        enmin = min(enmin, sn[t])
    cs, ss = math.cos(th), math.sin(th)
    for t in range(x.shape[0]):
        x[t] = 2.0 * (cs * t1[t] + ss * t2[t])
    nc = cpk._count(x, closed, rng, mean, cnt, wk)
    D, amax = 0.0, 0.0
    for i in range(nc):
        ga = 0.5 * rng[i]
        amax = max(amax, ga)
        rev = cycle_reversals(ga, crit, snmax, 0.5 * (snmax + snmin), enmax - enmin, E, nu, sf, b, ef, c, tauf, b0, gf,
                              c0, kfs, sy, S, morrow)
        if rev == math.inf:
            continue
        D += cnt[i] / max(0.5 * rev, 0.5)
    return D, amax


@nb.njit(cache=True)
def _cone_normal(V, ka, kb, kc, phi):
    r2 = math.sqrt(0.5)
    ca, sa = math.cos(phi), math.sin(phi)
    return cpk._normalise(r2 * (ca * V[0, ka] + sa * V[0, kb] + V[0, kc]), r2 * (ca * V[1, ka] + sa * V[1, kb] + V[1, kc]),
                          r2 * (ca * V[2, ka] + sa * V[2, kb] + V[2, kc]))


@nb.njit(cache=True)
def _tie_plane(H, eq, n0, n1, n2, ndirs, lim, args, r, p, L, Ep, sn, t1, t2, x, rng, mean, cnt, wk):
    """(damage, shear strain amplitude, direction) of a tie candidate plane; damage -1 when its amplitude is below lim."""
    E, nu = args[1], args[2]
    local_fill(H, 1.0, r, p, E, nu, L, Ep)
    th = plane_gamma(Ep, n0, n1, n2, ndirs, sn, t1, t2)[1]
    th = refine_theta(Ep, n0, n1, n2, th, math.pi / ndirs, sn, t1, t2)
    gam = _gamma_dir(t1, t2, th)
    if gam < lim:
        return -1.0, gam, th
    D, a = plane_damage(H, 1.0, eq, n0, n1, n2, th, *args, L, Ep, sn, t1, t2, x, rng, mean, cnt, wk)
    return D, a, th


@nb.njit(cache=True)
def _cone_damage(H, eq, V, ka, kb, kc, phi, ndirs, lim, args, r, p, L, Ep, sn, t1, t2, x, rng, mean, cnt, wk):
    m0, m1, m2 = _cone_normal(V, ka, kb, kc, phi)
    return _tie_plane(H, eq, m0, m1, m2, ndirs, lim, args, r, p, L, Ep, sn, t1, t2, x, rng, mean, cnt, wk)[0]


@nb.njit(cache=True)
def node_plane(H, planes, ncand, spacing, ndirs, crit, E, nu, K, n, notch, sf, b, ef, c, tauf, b0, gf, c0, kfs, sy, S,
               morrow, blocks, closed):
    """Critical plane of one node: (damage per block, safety, shear strain amplitude, n0, n1, n2)."""
    T = H.shape[0]
    L, Ep = np.empty((T, 6)), np.empty((T, 6))
    sn, t1, t2, x = np.empty(T), np.empty(T), np.empty(T), np.empty(T)
    Lw = T + 2
    rng, mean, cnt = np.empty(Lw), np.empty(Lw), np.empty(Lw)
    wk = np.empty((3, Lw))
    eq = eq_amplitude(H)
    r, p = mapping(eq, E, K, n, notch)
    local_fill(H, 1.0, r, p, E, nu, L, Ep)
    # start normals: the set + the principal directions of the strain at the time of the largest strain norm and the
    # six planes of the largest shear of that strain (at 45 degrees between two principal directions)
    P, V = cpk.start_normals(Ep, planes, 9)
    m0 = planes.shape[0]
    q = m0 + 3
    for i in range(3):
        for j in range(i + 1, 3):
            for sg in (1.0, -1.0):
                P[q, 0], P[q, 1], P[q, 2] = cpk._normalise(V[0, i] + sg * V[0, j], V[1, i] + sg * V[1, j],
                                                           V[2, i] + sg * V[2, j])
                q += 1
    m = P.shape[0]
    sc = np.empty(m)
    for i in range(m):
        sc[i] = plane_gamma(Ep, P[i, 0], P[i, 1], P[i, 2], ndirs, sn, t1, t2)[0]
    cand, nca, i0 = cpk.candidates(P, sc, ncand, spacing)
    gbest, g0, g1, g2 = -math.inf, P[i0, 0], P[i0, 1], P[i0, 2]
    for qq in range(nca + 1):                 # the candidates to H_MIN, then the best one on to H_FINAL
        if qq < nca:
            n0, n1, n2, h, hmin = cand[qq, 0], cand[qq, 1], cand[qq, 2], spacing, cpk.H_MIN
        else:
            n0, n1, n2, h, hmin = g0, g1, g2, cpk.H_MIN, cpk.H_FINAL
        s = plane_gamma(Ep, n0, n1, n2, ndirs, sn, t1, t2)[0]
        it = 0
        while h > hmin and it < 400:
            it += 1
            u0, u1, u2, v0, v1, v2 = cpk._basis(n0, n1, n2)
            ch, shh = math.cos(h), math.sin(h)
            bs, b0_, b1_, b2_ = s, n0, n1, n2
            for dd in range(8):
                w0, w1, w2 = cpk.neighbour(n0, n1, n2, u0, u1, u2, v0, v1, v2, ch, shh, dd)
                sw = plane_gamma(Ep, w0, w1, w2, ndirs, sn, t1, t2)[0]
                if sw > bs:
                    bs, b0_, b1_, b2_ = sw, w0, w1, w2
            if bs > s:
                s, n0, n1, n2 = bs, b0_, b1_, b2_
            else:
                h *= 0.5
        if s > gbest:
            gbest, g0, g1, g2 = s, n0, n1, n2
    th = plane_gamma(Ep, g0, g1, g2, ndirs, sn, t1, t2)[1]
    th = refine_theta(Ep, g0, g1, g2, th, math.pi / ndirs, sn, t1, t2)
    args = (crit, E, nu, K, n, notch, sf, b, ef, c, tauf, b0, gf, c0, kfs, sy, S, morrow, closed)
    D1, amp = plane_damage(H, 1.0, eq, g0, g1, g2, th, *args, L, Ep, sn, t1, t2, x, rng, mean, cnt, wk)
    # ties: the planes of the largest shear of the governing strain range (both planes at 45 degrees between the
    # extreme principal directions, a cone of them when two principal values are equal) have the same shear strain
    # amplitude; the plane with the largest damage decides
    local_fill(H, 1.0, r, p, E, nu, L, Ep)
    cpk._project(Ep, g0, g1, g2, sn, t1, t2)
    cs, ss = math.cos(th), math.sin(th)
    i1, i2, mx, mn = 0, 0, -math.inf, math.inf
    for t in range(T):
        v = 2.0 * (cs * t1[t] + ss * t2[t])
        if v > mx:
            mx, i1 = v, t
        if v < mn:
            mn, i2 = v, t
    gam = 0.5 * (mx - mn)
    A = np.empty((3, 3))
    for cc in range(3):
        A[cc, cc] = Ep[i1, cc] - Ep[i2, cc]
    A[0, 1] = A[1, 0] = Ep[i1, 3] - Ep[i2, 3]
    A[0, 2] = A[2, 0] = Ep[i1, 4] - Ep[i2, 4]
    A[1, 2] = A[2, 1] = Ep[i1, 5] - Ep[i2, 5]
    w, V = np.linalg.eigh(A)
    spread = w[2] - w[0]
    if gam > 0.0 and spread > 0.0:
        lim = gam * (1.0 - TIE_REL)
        r2 = math.sqrt(0.5)
        for sg in (1.0, -1.0):
            m0_, m1_, m2_ = cpk._normalise(r2 * (V[0, 0] + sg * V[0, 2]), r2 * (V[1, 0] + sg * V[1, 2]),
                                           r2 * (V[2, 0] + sg * V[2, 2]))
            Dc, ac, thc = _tie_plane(H, eq, m0_, m1_, m2_, ndirs, lim, args, r, p, L, Ep, sn, t1, t2, x, rng, mean, cnt, wk)
            if Dc > D1:
                D1, amp, th, g0, g1, g2 = Dc, ac, thc, m0_, m1_, m2_
        for axis in range(2):                     # cone around v2 (w0 = w1) or around v0 (w1 = w2)
            if (w[1] - w[0] if axis == 0 else w[2] - w[1]) > DEGENERATE_REL * spread:
                continue
            ka, kb, kc = (0, 1, 2) if axis == 0 else (1, 2, 0)
            best_k, best_D = -1, -1.0
            for kk in range(CONE_SAMPLES):
                phi = 2.0 * math.pi * kk / CONE_SAMPLES
                Dc = _cone_damage(H, eq, V, ka, kb, kc, phi, ndirs, lim, args, r, p, L, Ep, sn, t1, t2, x, rng, mean,
                                  cnt, wk)
                if Dc > best_D:
                    best_k, best_D = kk, Dc
            if best_k < 0:
                continue
            gg = 0.5 * (math.sqrt(5.0) - 1.0)
            half = 2.0 * math.pi / CONE_SAMPLES
            lo_, hi_ = 2.0 * math.pi * best_k / CONE_SAMPLES - half, 2.0 * math.pi * best_k / CONE_SAMPLES + half
            pc, pd = hi_ - gg * (hi_ - lo_), lo_ + gg * (hi_ - lo_)
            fc = _cone_damage(H, eq, V, ka, kb, kc, pc, ndirs, lim, args, r, p, L, Ep, sn, t1, t2, x, rng, mean, cnt, wk)
            fd = _cone_damage(H, eq, V, ka, kb, kc, pd, ndirs, lim, args, r, p, L, Ep, sn, t1, t2, x, rng, mean, cnt, wk)
            for _ in range(cpk.GOLDEN_STEPS):
                if fc > fd:
                    hi_, pd, fd = pd, pc, fc
                    pc = hi_ - gg * (hi_ - lo_)
                    fc = _cone_damage(H, eq, V, ka, kb, kc, pc, ndirs, lim, args, r, p, L, Ep, sn, t1, t2, x, rng, mean,
                                      cnt, wk)
                else:
                    lo_, pc, fc = pc, pd, fd
                    pd = lo_ + gg * (hi_ - lo_)
                    fd = _cone_damage(H, eq, V, ka, kb, kc, pd, ndirs, lim, args, r, p, L, Ep, sn, t1, t2, x, rng, mean,
                                      cnt, wk)
            for phi in (0.5 * (lo_ + hi_), 2.0 * math.pi * best_k / CONE_SAMPLES):
                m0_, m1_, m2_ = _cone_normal(V, ka, kb, kc, phi)
                Dc, ac, thc = _tie_plane(H, eq, m0_, m1_, m2_, ndirs, lim, args, r, p, L, Ep, sn, t1, t2, x, rng, mean,
                                         cnt, wk)
                if Dc > D1:
                    D1, amp, th, g0, g1, g2 = Dc, ac, thc, m0_, m1_, m2_
    if amp <= 0.0:
        return D1, math.inf, amp, g0, g1, g2
    lo, hi = 0.0, 1.0
    while blocks * plane_damage(H, hi, eq, g0, g1, g2, th, *args, L, Ep, sn, t1, t2, x, rng, mean, cnt, wk)[0] < 1.0:
        lo = hi
        hi *= 2.0
        if hi > 1e6:
            return D1, math.inf, amp, g0, g1, g2
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if blocks * plane_damage(H, mid, eq, g0, g1, g2, th, *args, L, Ep, sn, t1, t2, x, rng, mean, cnt, wk)[0] < 1.0:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-12 * hi:
            break
    return D1, 0.5 * (lo + hi), amp, g0, g1, g2


@nb.njit(parallel=True, cache=True)
def strain_plane_nodes(F, S_, node, planes, ncand, spacing, ndirs, crit, E, nu, K, n, notch, sf, b, ef, c, tauf, b0,
                       gf, c0, kfs, sy, S, morrow, blocks, closed, out_D, out_sf, out_amp, out_n):
    """F (T, Kc) factors of the source cases, S_ (nn, 6, Kc) their nodal stresses; one entry per (node, material) pair,
    material arrays per pair."""
    T = F.shape[0]
    for p in nb.prange(node.shape[0]):
        H = np.empty((T, 6))
        rf.history(F, S_, node[p], H)
        D, sfy, amp, n0, n1, n2 = node_plane(H, planes, ncand, spacing, ndirs, crit, E[p], nu[p], K[p], n[p], notch,
                                             sf[p], b[p], ef[p], c[p], tauf[p], b0[p], gf[p], c0[p], kfs[p], sy[p], S[p],
                                             morrow, blocks, closed)
        out_D[p], out_sf[p], out_amp[p] = D, sfy, amp
        out_n[p, 0], out_n[p, 1], out_n[p, 2] = n0, n1, n2
