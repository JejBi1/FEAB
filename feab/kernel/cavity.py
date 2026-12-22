"""Grey diffuse radiation between the faces of an enclosure (cavity): view factors, radiosity, nodal heat and tangent.

Geometry: every tri6 face is split into its 4 flat sub-triangles (corner and mid-side nodes: on curved faces they lie on
the surface), the "facets". Facets are grouped into patches (one temperature, one radiosity per patch): a patch is the
set of faces of one surface group (selection) whose centroids fall in one cube of side `patch_size` and whose normals
have the same dominant axis and sign (patch_size 0 = one patch per mesh face).

View factor of patch P to patch Q (Howell, Menguc & Siegel, ch. 4):
    F_PQ = 1/A_P sum_(facets a of P) int_a F_(dA(x) -> Q) dA,
the inner part is EXACT for an unobstructed flat polygon (Lambert's contour formula for a differential area to a polygon,
the facet of Q clipped by the tangent plane of x), the outer integral is a 3-point rule on each facet, refined into 4^k
sub-triangles when the facet is large against its distance d to Q (k = ceil(log2(h / d)), at most MAX_LEVEL). Obstruction: the unobstructed value is multiplied by
the visible fraction of `rays` fixed sample rays between the two patches (Moller-Trumbore ray-triangle tests on a
bounding-volume hierarchy of all facets of the enclosure; the facets of P and Q do not block). Then reciprocity
(A_P F_PQ = A_Q F_QP, symmetric mean) and closure (closed enclosure: row sums 1, symmetric scaling; open: the rest of each
row goes to space) are enforced; the errors BEFORE the correction are reported.

Radiosity (net radiation method, grey diffuse, Howell ch. 6): J = eps E_b + (1 - eps) H, H = F J + F_s E_s, net outgoing
heat q = A eps (E_b - H). It is linear in E_b = sigma T^4, so q = Q E_b - s with a constant dense matrix Q (np, np) and a
vector s (space at E_s = sigma T_s^4). E_b of a patch = area mean of sigma T^4 at the 6 face points. The heat q of a patch
is spread over its nodes with the consistent face weights int N_i dA / A_P (exact energy). Units: as `feab.kernel.heat`
(mm, mW, K); the kernel does not convert units.
"""
from __future__ import annotations

import math
import time

import numba as nb
import numpy as np

from feab.kernel.assembly import add_blocks
from feab.kernel.elements import TRI_N6

SUB = np.array([[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]])     # the 4 flat sub-triangles of a tri6 (mid 3 = 0-1, 4 = 1-2, 5 = 2-0)
# low-discrepancy barycentric points for the visibility samples (inside the triangle)
_R = np.array([[(0.5 + i * 0.6180339887) % 1.0, (0.5 + i * 0.7548776662) % 1.0] for i in range(64)])
SAMPLES = np.where((_R.sum(1) <= 1.0)[:, None], _R, 1.0 - _R[:, ::-1])
SCALING_TOL = 1e-13
MAX_LEVEL = 4           # outer rule: at most 4^4 sub-triangles x 3 points per facet (facets close to the other patch)
BIG_PATCH = 4           # facets of one tri6 face; a patch of more facets has BIG_RAYS x the rays
BIG_RAYS = 4
VIS_MIN = 1e-5          # pairs with both view factors below this are not ray tested (taken as visible; closure corrects)


class ViewFactorError(ValueError):
    pass


# ----------------------------------------------------------------------------------------------- geometry kernels
@nb.njit(cache=True)
def _point_tri(x, na, T, nt, poly):
    """Unobstructed view factor of the differential area (x, na) to the flat triangle T (3, 3) with the normal nt."""
    rx, ry, rz = x[0] - T[0, 0], x[1] - T[0, 1], x[2] - T[0, 2]
    if nt[0] * rx + nt[1] * ry + nt[2] * rz <= 1e-11 * (abs(rx) + abs(ry) + abs(rz)):
        return 0.0                                          # it faces away, or x lies in its plane (the other side of a shell)
    m = 0
    for k in range(3):                                      # clip by the tangent plane of x (Sutherland-Hodgman)
        j = (k + 1) % 3
        dk = na[0] * (T[k, 0] - x[0]) + na[1] * (T[k, 1] - x[1]) + na[2] * (T[k, 2] - x[2])
        dj = na[0] * (T[j, 0] - x[0]) + na[1] * (T[j, 1] - x[1]) + na[2] * (T[j, 2] - x[2])
        if dk > 0.0:
            for c in range(3):
                poly[m, c] = T[k, c]
            m += 1
        if (dk > 0.0) != (dj > 0.0):
            t = dk / (dk - dj)
            for c in range(3):
                poly[m, c] = T[k, c] + t * (T[j, c] - T[k, c])
            m += 1
    if m < 3:
        return 0.0
    s = 0.0
    for k in range(m):
        j = (k + 1) % m
        r1x, r1y, r1z = poly[k, 0] - x[0], poly[k, 1] - x[1], poly[k, 2] - x[2]
        r2x, r2y, r2z = poly[j, 0] - x[0], poly[j, 1] - x[1], poly[j, 2] - x[2]
        cx, cy, cz = r1y * r2z - r1z * r2y, r1z * r2x - r1x * r2z, r1x * r2y - r1y * r2x
        cn = math.sqrt(cx * cx + cy * cy + cz * cz)
        if cn < 1e-300:
            continue
        ang = math.atan2(cn, r1x * r2x + r1y * r2y + r1z * r2z)
        s += ang * (na[0] * cx + na[1] * cy + na[2] * cz) / cn
    return abs(s) / (2.0 * math.pi)


@nb.njit(cache=True)
def _outer(V, a, w0, x, na, Q, fptr, nrm, level, poly, tri):
    """int over facet a of F_(dA -> patch Q): 3-point rule on each of the 4^level sub-triangles (no allocation)."""
    nsub = 1
    for _ in range(level):
        nsub *= 4
    s = 0.0
    for i in range(nsub):
        for c in range(3):
            tri[0, c] = V[a, 0, c]
            tri[1, c] = V[a, 1, c]
            tri[2, c] = V[a, 2, c]
        d = i
        for _ in range(level):                               # walk down: digit 0..3 = child of the 4-split
            ch = d % 4
            d //= 4
            for c in range(3):
                A, B, C = tri[0, c], tri[1, c], tri[2, c]
                ab, bc, ca = 0.5 * (A + B), 0.5 * (B + C), 0.5 * (C + A)
                if ch == 0:
                    tri[0, c], tri[1, c], tri[2, c] = A, ab, ca
                elif ch == 1:
                    tri[0, c], tri[1, c], tri[2, c] = ab, B, bc
                elif ch == 2:
                    tri[0, c], tri[1, c], tri[2, c] = ca, bc, C
                else:
                    tri[0, c], tri[1, c], tri[2, c] = ab, bc, ca
        for k in range(3):
            for c in range(3):
                x[c] = (4.0 * tri[k, c] + tri[(k + 1) % 3, c] + tri[(k + 2) % 3, c]) / 6.0
            acc = 0.0
            for b in range(fptr[Q], fptr[Q + 1]):
                if b != a:
                    acc += _point_tri(x, na, V[b], nrm[b], poly)
            s += acc
    return s * w0 / (3.0 * nsub)


@nb.njit(parallel=True, cache=True)
def _view_factors(V, nrm, fa, hf, fcen, fptr, cen, rad, area, max_level, F):
    """F[P, Q] for all pairs; the outer rule of facet a is refined (level k: 4^k sub-triangles) when the facet size h_a is
    large against its distance to the bounding sphere of Q: k = ceil(log2(h_a / d)), at most max_level."""
    npch = len(fptr) - 1
    for idx in nb.prange(npch * npch):
        P = idx // npch
        Q = idx % npch
        poly = np.empty((5, 3))
        tri = np.empty((3, 3))
        x = np.empty(3)
        s = 0.0
        for a in range(fptr[P], fptr[P + 1]):
            dx = fcen[a, 0] - cen[Q, 0]
            dy = fcen[a, 1] - cen[Q, 1]
            dz = fcen[a, 2] - cen[Q, 2]
            if nrm[a, 0] * dx + nrm[a, 1] * dy + nrm[a, 2] * dz > rad[Q] * (1.0 + 1e-9):
                continue                                     # all of Q lies behind the tangent plane of a: exact 0
            d = math.sqrt(dx * dx + dy * dy + dz * dz) - rad[Q]
            if d < 2.0 * hf[a]:                              # near: the distance to the nearest facet of Q (its bounding sphere)
                d = 1e300
                for b in range(fptr[Q], fptr[Q + 1]):
                    front = (nrm[b, 0] * (fcen[a, 0] - fcen[b, 0]) + nrm[b, 1] * (fcen[a, 1] - fcen[b, 1])
                             + nrm[b, 2] * (fcen[a, 2] - fcen[b, 2]))
                    if b != a and front > 1e-6 * hf[b]:          # in front of b (not coplanar: a coplanar b gives 0)
                        ex = fcen[a, 0] - fcen[b, 0]
                        ey = fcen[a, 1] - fcen[b, 1]
                        ez = fcen[a, 2] - fcen[b, 2]
                        d = min(d, max(math.sqrt(ex * ex + ey * ey + ez * ez) - 0.5 * hf[b], 0.0))
            level = 0
            if d < 2.0 * hf[a]:
                level = max_level if d <= hf[a] / 2.0 ** max_level else min(max_level, 1 + int(math.ceil(math.log2(hf[a] / d))))
                level = max(level, 1)
            s += _outer(V, a, fa[a], x, nrm[a], Q, fptr, nrm, level, poly, tri)
        F[P, Q] = s / area[P]


@nb.njit(cache=True)
def _hits(o, d, V, f):
    """Moller-Trumbore: does the segment o + t d, t in (1e-9, 1 - 1e-9), cross the triangle V[f]?"""
    e1 = V[f, 1] - V[f, 0]
    e2 = V[f, 2] - V[f, 0]
    px, py, pz = d[1] * e2[2] - d[2] * e2[1], d[2] * e2[0] - d[0] * e2[2], d[0] * e2[1] - d[1] * e2[0]
    det = e1[0] * px + e1[1] * py + e1[2] * pz
    if abs(det) < 1e-300:
        return False
    inv = 1.0 / det
    tv = o - V[f, 0]
    u = (tv[0] * px + tv[1] * py + tv[2] * pz) * inv
    if u < 0.0 or u > 1.0:
        return False
    qx, qy, qz = tv[1] * e1[2] - tv[2] * e1[1], tv[2] * e1[0] - tv[0] * e1[2], tv[0] * e1[1] - tv[1] * e1[0]
    v = (d[0] * qx + d[1] * qy + d[2] * qz) * inv
    if v < 0.0 or u + v > 1.0:
        return False
    t = (e2[0] * qx + e2[1] * qy + e2[2] * qz) * inv
    return 1e-9 < t < 1.0 - 1e-9


@nb.njit(cache=True)
def _blocked(o, d, V, bmin, bmax, left, right, start, count, order, p0, p1, q0, q1, stack, root):
    sp = 1
    stack[0] = root
    while sp > 0:
        sp -= 1
        nd = stack[sp]
        t0, t1 = 0.0, 1.0
        miss = False
        for c in range(3):                                  # slab test of the segment against the box
            if abs(d[c]) < 1e-300:
                if o[c] < bmin[nd, c] or o[c] > bmax[nd, c]:
                    miss = True
                    break
            else:
                ta = (bmin[nd, c] - o[c]) / d[c]
                tb = (bmax[nd, c] - o[c]) / d[c]
                if ta > tb:
                    ta, tb = tb, ta
                t0 = max(t0, ta)
                t1 = min(t1, tb)
                if t0 > t1:
                    miss = True
                    break
        if miss:
            continue
        if count[nd] > 0:
            for i in range(start[nd], start[nd] + count[nd]):
                f = order[i]
                if (p0 <= f < p1) or (q0 <= f < q1):
                    continue
                if _hits(o, d, V, f):
                    return True
        else:
            stack[sp] = left[nd]
            stack[sp + 1] = right[nd]
            sp += 2
    return False


@nb.njit(cache=True)
def _coprime_stride(nr):
    """Smallest stride >= 5 with gcd(stride, nr) = 1: i -> (stride i + 1) mod nr is then a permutation (5 for 16 rays)."""
    s = 5
    while True:
        a, b = s, nr
        while b:
            a, b = b, a % b
        if a == 1:
            return s
        s += 1


@nb.njit(cache=True)
def _visibility_row(P, F, fmin, samp, sn, few, big, fptr, V, bmin, bmax, left, right, start, count, order, pgroup, groot, never,
                    convex, vis, stack, d):
    npch = len(fptr) - 1
    ng = len(groot)
    strides = (_coprime_stride(few), _coprime_stride(samp.shape[1]))
    for Q in range(P, npch):
        if F[P, Q] <= fmin and F[Q, P] <= fmin:
            continue
        gP, gQ = pgroup[P], pgroup[Q]
        nb_ = 0                                              # groups that can block this pair
        for g in range(ng):
            if not (never[g] or (convex[g] and (g == gP or g == gQ))):
                nb_ += 1
        if nb_ == 0:
            continue                                         # no facet can cross a segment of this pair: visible
        valid, free = 0.0, 0.0
        many = big[P] or big[Q]                              # a patch of many facets: more rays
        nr, stride = (samp.shape[1], strides[1]) if many else (few, strides[0])
        for i in range(nr):
            j = (i * stride + 1) % nr                        # a permutation of the samples of Q (stride coprime with nr)
            for c in range(3):
                d[c] = samp[Q, j, c] - samp[P, i, c]
            cp = d[0] * sn[P, i, 0] + d[1] * sn[P, i, 1] + d[2] * sn[P, i, 2]
            cq = d[0] * sn[Q, j, 0] + d[1] * sn[Q, j, 1] + d[2] * sn[Q, j, 2]
            if cp <= 0.0 or cq >= 0.0:
                continue                                     # the ray leaves the back of P or enters the back of Q
            w = 1.0
            if many:                                         # large patches: the share of the ray in the view factor
                r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2]
                w = -cp * cq / (r2 * r2)
            valid += w
            hit = False
            for g in range(ng):
                if never[g] or (convex[g] and (g == gP or g == gQ)):
                    continue
                if _blocked(samp[P, i], d, V, bmin, bmax, left, right, start, count, order, fptr[P], fptr[P + 1], fptr[Q],
                            fptr[Q + 1], stack, groot[g]):
                    hit = True
                    break
            if not hit:
                free += w
        f = free / valid if valid > 0 else 1.0
        vis[P, Q] = f
        vis[Q, P] = f


@nb.njit(parallel=True, cache=True)
def _visibility(F, fmin, samp, sn, few, big, fptr, V, bmin, bmax, left, right, start, count, order, pgroup, groot, never, convex, vis):
    npch = len(fptr) - 1
    half = (npch + 1) // 2
    for k in nb.prange(half):                                # rows k and npch-1-k together: equal work per index
        stack = np.empty(128, np.int64)
        d = np.empty(3)
        _visibility_row(k, F, fmin, samp, sn, few, big, fptr, V, bmin, bmax, left, right, start, count, order, pgroup, groot,
                        never, convex, vis, stack, d)
        if npch - 1 - k != k:
            _visibility_row(npch - 1 - k, F, fmin, samp, sn, few, big, fptr, V, bmin, bmax, left, right, start, count, order,
                            pgroup, groot, never, convex, vis, stack, d)


@nb.njit(parallel=True, cache=True)
def _group_shape(V, nrm, gfac, gptr, tol, never, convex):
    """never[g]: every vertex of the enclosure lies on the front side of every facet plane of group g (g bounds a convex
    region that holds the enclosure: no segment between two points of the enclosure crosses g). convex[g]: every vertex of
    g lies on the back side of every facet plane of g (g bounds a convex solid: a ray that leaves the front of a facet of g
    does not meet g again)."""
    ng = len(gptr) - 1
    m = len(V)
    for g in range(ng):
        lo = np.full(gptr[g + 1] - gptr[g], 1e300)
        hi = np.full(gptr[g + 1] - gptr[g], -1e300)
        for ii in nb.prange(gptr[g + 1] - gptr[g]):
            b = gfac[gptr[g] + ii]
            mn = 1e300
            for f in range(m):
                for k in range(3):
                    s = (nrm[b, 0] * (V[f, k, 0] - V[b, 0, 0]) + nrm[b, 1] * (V[f, k, 1] - V[b, 0, 1])
                         + nrm[b, 2] * (V[f, k, 2] - V[b, 0, 2]))
                    mn = min(mn, s)
            mx = -1e300
            for jj in range(gptr[g], gptr[g + 1]):
                f = gfac[jj]
                for k in range(3):
                    s = (nrm[b, 0] * (V[f, k, 0] - V[b, 0, 0]) + nrm[b, 1] * (V[f, k, 1] - V[b, 0, 1])
                         + nrm[b, 2] * (V[f, k, 2] - V[b, 0, 2]))
                    mx = max(mx, s)
            lo[ii] = mn
            hi[ii] = mx
        never[g] = lo.min() >= -tol
        convex[g] = hi.max() <= tol


def _sample_facets(fptr: np.ndarray, cnt: np.ndarray, fa: np.ndarray, nr: int) -> np.ndarray:
    """(np, nr) facet of each visibility sample. A patch of one tri6 face (up to 4 facets): in turn. A larger patch: at equal
    steps of its running area, so the samples cover the whole patch, a large facet more often, in a mixed (fixed) order: in
    the order of the area the rays of two patches would join corresponding places only and miss or hit a screen as a whole."""
    pick = fptr[:-1, None] + np.arange(nr)[None, :] % cnt[:, None]
    run = np.r_[0.0, np.cumsum(fa)]
    big = np.flatnonzero(cnt > BIG_PATCH)
    a, b = run[fptr[big]], run[fptr[big + 1]]
    at = a[:, None] + (np.arange(nr) + 0.5)[None, :] / nr * (b - a)[:, None]
    pick[big] = np.clip(np.searchsorted(run, at, side="right") - 1, fptr[big, None], fptr[big + 1, None] - 1)
    rng = np.random.default_rng(20)
    pick[big] = rng.permuted(pick[big], axis=1)
    return pick


def build_bvh(V: np.ndarray, leaf: int = 4):
    """Bounding-volume hierarchy of triangles (median split along the longest axis of the centroids)."""
    m = len(V)
    cen = V.mean(axis=1)
    lo, hi = V.min(axis=1), V.max(axis=1)
    order = np.arange(m)
    bmin, bmax, left, right, start, count = [], [], [], [], [], []
    todo = [(0, m, -1, 0)]
    while todo:
        s, e, parent, side = todo.pop()
        idx = order[s:e]
        k = len(bmin)
        bmin.append(lo[idx].min(axis=0))
        bmax.append(hi[idx].max(axis=0))
        left.append(-1)
        right.append(-1)
        start.append(s)
        count.append(0)
        if parent >= 0:
            (left if side == 0 else right)[parent] = k
        if e - s <= leaf:
            count[k] = e - s
            continue
        ax = int(np.argmax(np.ptp(cen[idx], axis=0)))
        srt = idx[np.argsort(cen[idx, ax], kind="stable")]
        order[s:e] = srt
        mid = (s + e) // 2
        todo.append((mid, e, k, 1))
        todo.append((s, mid, k, 0))
    return (np.array(bmin), np.array(bmax), np.array(left, np.int64), np.array(right, np.int64), np.array(start, np.int64),
            np.array(count, np.int64), order.astype(np.int64))


def build_group_bvh(V: np.ndarray, fgroup: np.ndarray, ngroup: int):
    """One bounding-volume hierarchy per group, stored in one set of arrays -> (bvh arrays..., root node of each group)."""
    parts, roots, nnode, nfac = [], [], 0, 0
    for g in range(ngroup):
        idx = np.flatnonzero(fgroup == g)
        if len(idx) == 0:
            roots.append(-1)
            continue
        bmin, bmax, left, right, start, count, order = build_bvh(V[idx])
        left = np.where(left >= 0, left + nnode, -1)
        right = np.where(right >= 0, right + nnode, -1)
        parts.append((bmin, bmax, left, right, start + nfac, count, idx[order]))
        roots.append(nnode)
        nnode += len(bmin)
        nfac += len(idx)
    out = tuple(np.concatenate([p[i] for p in parts]) for i in range(7))
    return out + (np.array(roots, np.int64),)


# ----------------------------------------------------------------------------------------------- patches, factors
def make_patches(nodes: np.ndarray, tris: np.ndarray, group: np.ndarray, size: float) -> np.ndarray:
    """Patch number of every face: same group, same cube of side `size`, same dominant normal axis and sign."""
    k = len(tris)
    if size <= 0.0:
        return np.arange(k)
    X = nodes[tris[:, :3]]
    c = X.mean(axis=1)
    n = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
    ax = np.argmax(np.abs(n), axis=1)
    cls = 2 * ax + (n[np.arange(k), ax] > 0)
    key = np.column_stack([group, cls, np.floor(c / size).astype(np.int64)])
    _, inv = np.unique(key, axis=0, return_inverse=True)
    return inv.ravel()


def view_factors(V: np.ndarray, fpatch: np.ndarray, npatch: int, *, closed: bool, rays: int = 16, obstruction: bool = True,
                 patch_area: np.ndarray | None = None, patch_group: np.ndarray | None = None):
    """Facets V (m, 3, 3) with the patch of each facet -> (F (np, np), F_space (np,), area (np,), stats).

    The facets need not be sorted. `patch_group` (np,) = surface group of each patch (default: one group); a group that is
    found convex (or that bounds a convex region holding the enclosure) is not ray tested where it cannot block. Reciprocity and closure are enforced with the areas `patch_area` (default: the facet
    areas; a cavity passes the curved tri6 areas so that the radiosity conserves energy exactly); `stats` has the errors
    before the correction."""
    t0 = time.perf_counter()
    order = np.argsort(fpatch, kind="stable")
    V = np.ascontiguousarray(V[order], float)
    fp = fpatch[order]
    fptr = np.searchsorted(fp, np.arange(npatch + 1))
    e1, e2 = V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]
    cr = np.cross(e1, e2)
    fa = 0.5 * np.linalg.norm(cr, axis=1)
    if not (fa > 0).all():
        raise ViewFactorError("a facet of the cavity has zero area")
    nrm = cr / (2.0 * fa[:, None])
    area = np.bincount(fp, fa, minlength=npatch)
    cen = np.stack([np.bincount(fp, fa * V[:, :, c].mean(axis=1), minlength=npatch) for c in range(3)], axis=1) / area[:, None]
    rad = np.zeros(npatch)
    np.maximum.at(rad, np.repeat(fp, 3), np.linalg.norm(V.reshape(-1, 3) - cen[np.repeat(fp, 3)], axis=1))
    fcen = V.mean(axis=1)
    hf = np.linalg.norm(V - fcen[:, None], axis=2).max(axis=1) * 2.0      # facet size (twice the circumradius bound)
    F = np.zeros((npatch, npatch))
    _view_factors(V, nrm, fa, hf, fcen, fptr, cen, rad, area, MAX_LEVEL, F)
    t_vf = time.perf_counter() - t0
    stats = {"patches": int(npatch), "facets": int(len(V)), "rays": int(rays) if obstruction else 0}
    if obstruction and rays > 0:
        t0 = time.perf_counter()
        nr = int(rays)
        cnt = np.diff(fptr)
        if (cnt <= 0).any():
            raise ViewFactorError("a patch of the cavity has no facet")
        big = cnt > BIG_PATCH
        few, nr = nr, nr * (BIG_RAYS if big.any() else 1)
        pick = _sample_facets(fptr, cnt, fa, nr)                                # (np, nr) facet of each sample
        b = SAMPLES[np.arange(nr) % len(SAMPLES)]
        w = np.column_stack([1.0 - b.sum(1), b])
        samp = np.einsum("rj,prjc->prc", w, V[pick])
        sn = nrm[pick]
        vis = np.ones((npatch, npatch))
        pg = np.zeros(npatch, np.int64) if patch_group is None else np.asarray(patch_group, np.int64)
        ng = int(pg.max()) + 1 if npatch else 1
        fg = pg[fp]
        gfac = np.argsort(fg, kind="stable").astype(np.int64)
        gptr = np.searchsorted(fg[gfac], np.arange(ng + 1)).astype(np.int64)
        never, convex = np.zeros(ng, np.bool_), np.zeros(ng, np.bool_)
        size = float(np.ptp(V.reshape(-1, 3), axis=0).max()) if len(V) else 1.0
        _group_shape(V, nrm, gfac, gptr, 1e-10 * size, never, convex)
        *bvh, groot = build_group_bvh(V, fg, ng)
        _visibility(F, VIS_MIN, samp, sn, few, big, fptr, V, *bvh, pg, groot, never | (groot < 0), convex, vis)
        stats["convex_groups"] = int(convex.sum())
        stats["non_blocking_groups"] = int(never.sum())
        F *= vis
        stats["blocked_pairs"] = int(((vis < 1.0) & (F > 0)).sum())
        del vis
        stats["visibility_s"] = round(time.perf_counter() - t0, 3)
    if patch_area is not None:
        area = np.asarray(patch_area, float)
    rows = F.sum(axis=1)
    # dense steps in place (at most two (np, np) arrays at a time): G = A F, sym = (G + G^T) / 2, F = s sym s / A
    G = F
    G *= area[:, None]
    if npatch:
        D = G - G.T
        np.abs(D, out=D)
        D /= area[:, None]
        stats["reciprocity_error"] = float(D.max())
        del D
    else:
        stats["reciprocity_error"] = 0.0
    G += G.T
    G *= 0.5
    sym = G
    stats["closure_error"] = float(np.abs(1.0 - rows).max() if closed else max(0.0, float((rows - 1.0).max())))
    if closed and (rows <= 0).any():
        raise ViewFactorError("a patch of a closed cavity sees no other patch (check the face normals: they must point into "
                              "the cavity)")
    target = area.copy() if closed else np.minimum(area, sym.sum(axis=1))
    s = np.ones(npatch)
    ok = target > 0
    for it in range(1000):
        r = np.ones(npatch)
        r[ok] = (sym[ok] @ s) * s[ok] / target[ok]
        err = float(np.abs(r - 1.0).max(initial=0.0))
        if err < SCALING_TOL:
            break
        s[ok] /= np.sqrt(r[ok])
    sym *= s[:, None]
    sym *= s[None, :]
    sym /= area[:, None]
    F = sym
    Fs = np.zeros(npatch) if closed else np.clip(1.0 - F.sum(axis=1), 0.0, None)
    stats.update(scaling_iterations=it, view_factors_s=round(t_vf, 3))
    return F, Fs, area, stats


def radiosity_operator(F, Fs, A, eps):
    """Net outgoing heat q = Q E_b - c E_s of the patches (q = A eps (E_b - H)) -> (Q (np, np), c (np,))."""
    n = len(A)
    M = (eps - 1.0)[:, None] * F
    M[np.diag_indices(n)] += 1.0
    R = np.zeros((n, n + 1))
    R[np.diag_indices(n)] = eps
    R[:, n] = (1.0 - eps) * Fs
    try:
        X = np.linalg.solve(M, R)
    except np.linalg.LinAlgError:
        raise ViewFactorError("the radiosity system is singular (a closed cavity with all emissivities 0?)") from None
    del M, R
    c = A * eps * (F @ X[:, n] + Fs)
    Q = F @ X[:, :n]
    del X
    Q *= -1.0
    Q[np.diag_indices(n)] += 1.0
    Q *= (A * eps)[:, None]
    return Q, c


# ----------------------------------------------------------------------------------------------- the cavity on a mesh
class Cavity:
    """One enclosure on tri6 faces (normals into the cavity). evaluate(T) -> nodal heat into the body etc. (see RadiationFaces)."""

    def __init__(self, nodes, tris, eps_face, group_face, *, closed: bool, T_space: float, patch_size: float, max_patches: int,
                 rays: int, obstruction: bool, sigma: float, abs_zero: float, keep_factors: bool = True):
        """keep_factors False: the view factor matrix F is released after Q is formed (self.F = None; the heat analyses
        need only Q, the space vector and the statistics)."""
        import scipy.sparse as sp
        from feab.kernel.integrate import face_geometry
        self.tris = np.asarray(tris, np.int64)
        self.nn, self.z, self.sigma = len(nodes), float(abs_zero), float(sigma)
        k = len(self.tris)
        if k and not np.any(np.asarray(eps_face, float) > 0.0):
            raise ViewFactorError("every face of the cavity has the emissivity 0: nothing radiates in it (give the "
                                  "emissivities, or remove the cavity)")
        patch = make_patches(nodes, self.tris, np.asarray(group_face), patch_size)
        npch = int(patch.max()) + 1 if k else 0
        if npch > max_patches:
            raise ViewFactorError(f"the cavity has {npch} patches, more than max_patches = {max_patches} (dense view factor "
                                  f"matrix {8 * npch ** 2 / 1e9:.2f} GB): raise patch_size or max_patches")
        self.patch = patch
        _, a = face_geometry(nodes, self.tris)
        self.da = np.linalg.norm(a, axis=2)                                     # (k, q)
        self.Af = self.da.sum(axis=1)
        self.A = np.bincount(patch, self.Af, minlength=npch)
        V = nodes[self.tris[:, SUB]].reshape(-1, 3, 3)
        pgroup = np.zeros(npch, np.int64)
        pgroup[patch] = np.unique(np.asarray(group_face), return_inverse=True)[1].ravel()
        F, Fs, _, self.stats = view_factors(V, np.repeat(patch, 4), npch, closed=closed, rays=rays, obstruction=obstruction,
                                            patch_area=self.A, patch_group=pgroup)
        eps = np.bincount(patch, self.Af * np.asarray(eps_face, float), minlength=npch) / self.A
        self.eps = eps
        self.Q, self.c = radiosity_operator(F, Fs, self.A, eps)
        self.set_space(T_space)
        self.F, self.Fs = (F if keep_factors else None), Fs
        del F
        self.stats["memory_mb"] = round(8 * npch ** 2 * (2 if keep_factors else 1) / 1e6, 1)    # dense matrices held
        fe = np.einsum("kq,qi->ki", self.da, TRI_N6) / self.A[patch][:, None]
        self.W = sp.csr_matrix((fe.ravel(), (np.repeat(patch, 6), self.tris.ravel())), shape=(npch, self.nn))
        absN = np.abs(TRI_N6)
        dsum = np.bincount(patch, 4.0 * sigma * np.einsum("kq,q->k", self.da, absN.sum(axis=1)), minlength=npch) / self.A
        self.row_bound = np.abs(self.W).T @ (np.abs(self.Q) @ dsum)
        self.stats.update(open=not closed, area_mm2=float(self.A.sum()))

    def set_space(self, T_space: float) -> None:
        """Space (sink) temperature [degC] of an open cavity; the view factors and Q do not change."""
        self.T_space = float(T_space) + self.z
        if self.T_space < 0.0:
            raise ViewFactorError("the space temperature is below absolute zero")
        self.s = self.c * self.sigma * self.T_space ** 4

    def emissive(self, T):
        Tk = np.einsum("ki,qi->kq", T[self.tris], TRI_N6) + self.z
        Eb = np.bincount(self.patch, self.sigma * (self.da * Tk ** 4).sum(axis=1), minlength=len(self.A)) / self.A
        return Eb, Tk

    def evaluate(self, T, tangent: bool = False):
        Eb, Tk = self.emissive(T)
        qout = self.Q @ Eb - self.s
        f = -(self.W.T @ qout)
        qface = -qout[self.patch] * self.Af / self.A[self.patch]
        H = _CavityTangent(self, Tk) if tangent else None
        return f, qface, H, Tk


class _CavityTangent:
    """Tangent -df/dT = W^T Q D of a cavity (dense in the patches): the local part (the diagonal of Q on each face, inside the
    sparse pattern) goes into the factored matrix, the rest is applied as a product (`correction`)."""

    def __init__(self, cav: Cavity, Tk, scale: float = 1.0):
        import scipy.sparse as sp
        self.cav, self.scale = cav, scale
        g = 4.0 * cav.sigma * cav.da * Tk ** 3                                  # (k, q)
        de = np.einsum("kq,qi->ki", g, TRI_N6) / cav.A[cav.patch][:, None]
        self.D = sp.csr_matrix((de.ravel(), (np.repeat(cav.patch, 6), cav.tris.ravel())), shape=(len(cav.A), cav.nn))
        qd = np.diag(cav.Q)[cav.patch] / cav.A[cav.patch]
        self.Hloc = np.einsum("kq,qi,qj->kij", g * qd[:, None], TRI_N6, TRI_N6)

    def scaled(self, c: float) -> "_CavityTangent":
        out = object.__new__(_CavityTangent)
        out.cav, out.scale, out.D, out.Hloc = self.cav, self.scale * c, self.D, self.Hloc
        return out

    def correction(self, v_full):
        cav = self.cav
        full = cav.W.T @ (cav.Q @ (self.D @ v_full))
        he = np.einsum("kij,kj->ki", self.Hloc, v_full[cav.tris])
        return self.scale * (full - np.bincount(cav.tris.ravel(), he.ravel(), minlength=cav.nn))


class _Tangents:
    def __init__(self, amb, cav):
        self.amb, self.cav = amb, cav

    def __rmul__(self, c):
        return _Tangents(None if self.amb is None else c * self.amb, [h.scaled(c) for h in self.cav])

    __mul__ = __rmul__


class RadiationSet:
    """Radiation to the ambient (`feab.kernel.heat.RadiationFaces`, optional) and cavities, with the interface of
    RadiationFaces (evaluate, add_tangent, row_bound, Ta4, T_ambient_max) plus `coupled` / `coupling` for the dense tangent."""

    coupled = True

    def __init__(self, amb, amb_labels, cavities: list[Cavity], cav_labels: list[np.ndarray], names: list[str], nn: int):
        self.amb, self.cav, self.nn = amb, cavities, nn
        labs = ([] if amb is None else [np.asarray(amb_labels)]) + list(cav_labels)
        self.face_label = np.concatenate(labs) if labs else np.zeros(0, np.int32)
        self.label_names = names
        rb = np.zeros(nn) if amb is None else amb.row_bound.copy()
        for c in cavities:
            rb = rb + c.row_bound
        self.row_bound = rb

    @property
    def _space(self):
        return max((c.T_space for c in self.cav), default=0.0)

    @property
    def Ta4(self):
        return None if self.amb is None else self.amb.Ta4

    @Ta4.setter
    def Ta4(self, v):
        if self.amb is not None:
            self.amb.Ta4 = v

    @property
    def T_ambient_max(self):
        return max(self._space, 0.0 if self.amb is None else self.amb.T_ambient_max)

    @T_ambient_max.setter
    def T_ambient_max(self, v):
        if self.amb is not None:
            self.amb.T_ambient_max = v

    def evaluate(self, T, tangent: bool = False):
        f = np.zeros(self.nn)
        qf, Tks, Ha, Hc = [], [], None, []
        if self.amb is not None:
            fa, qa, Ha, Ta = self.amb.evaluate(T, tangent)
            f += fa
            qf.append(qa)
            Tks.append(Ta)
        for c in self.cav:
            fc, qc, hc, Tc = c.evaluate(T, tangent)
            f += fc
            qf.append(qc)
            Tks.append(Tc)
            Hc.append(hc)
        return f, np.concatenate(qf), (_Tangents(Ha, Hc) if tangent else None), np.concatenate(Tks)

    def add_tangent(self, H: _Tangents, free, indptr, indices, data) -> None:
        if H.amb is not None:
            self.amb.add_tangent(H.amb, free, indptr, indices, data)
        nf = int((free >= 0).sum())
        for h in H.cav:
            add_blocks(h.cav.tris, h.scale * h.Hloc, free, np.zeros(self.nn), indptr, indices, data, np.zeros(nf))

    def coupling(self, H: _Tangents, free):
        """-> callable v (free nodes) -> the part of the tangent product that is not in the factored matrix."""
        fm = free >= 0

        def corr(v):
            full = np.zeros(self.nn)
            full[fm] = v
            out = np.zeros(self.nn)
            for h in H.cav:
                out += h.correction(full)
            return out[fm]
        return corr

    def stats(self) -> list[dict]:
        return [c.stats for c in self.cav]
