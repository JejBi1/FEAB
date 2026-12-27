"""Shape quality of tet10 elements: plain NumPy, no Qt, no Gmsh (the session command `mesh_quality`, the setup check, the
"Mesh quality" colouring of the window).

Measures of every element (vectorised, in chunks of CHUNK elements):

- Jacobian ratio = min det J / max |det J| of the isoparametric map x(r, s, t) at the 4 Gauss points and the 4 corners.
  1 = the mid-side nodes sit at the middle of straight edges (det J is constant), < 1 = curved or shifted mid-side nodes,
  <= 0 = the element is inverted or folded (det J changes sign: the stiffness integral is wrong, a solver stops on it). This is
  Gmsh's "minJ / maxJ" of a high-order element (the "Jacobian range" of its AnalyseMeshQuality plugin), and the reciprocal of
  the Jacobian ratio of ANSYS MAPDL (max / min, sampled at the corners and the integration points).
  In a mesh with a crack (mesh setting `cracks`) a corner where det J is zero to rounding is left out when the Gauss points
  are positive: the crack front of a quarter-point element, singular on purpose and valid for the integration. Its ratio
  is taken over the Gauss points (0.11 to 0.15 for straight edges).
- Radius ratio = 3 r_in / R_circ of the corner tetrahedron (1 = regular, -> 0 for a sliver, a needle, a wedge, a cap); the
  "gamma" quality measure of Gmsh (Mesh.QualityType = 0), normalised like there.
- Smallest and largest dihedral angle of the corner tetrahedron (70.53 deg for the regular one). Angles near 180 deg make the
  gradient of the interpolation (the strains, the stresses) badly wrong; angles near 0 deg make the stiffness matrix badly
  conditioned (Shewchuk, "What is a good linear finite element?", 2002).

The thresholds are the constants below with their sources. A mesh without tets (a hex20 mesh, surface parts only) gives an
empty result: nothing to check here.
"""
from __future__ import annotations

import dataclasses as dc

import numpy as np

from feab.mesh.transfer import dshape

CHUNK = 20_000               # elements per vectorised batch (about 40 MB of temporaries; larger batches are not faster)

# Thresholds.
# det J <= 0 somewhere in the element: inverted or folded (Abaqus and CalculiX stop with "negative Jacobian", ANSYS with
# "shape testing revealed that ... has a negative Jacobian"; Gmsh calls such an element invalid).
JACOBIAN_INVALID = 0.0
# min / max det J below 0.1: badly distorted (Gmsh optimises high-order elements whose minJ / maxJ is below
# Mesh.HighOrderThresholdMin = 0.1). ANSYS MAPDL warns at a max / min Jacobian ratio of 30 (SHPP defaults), i.e. 0.033
# here: FEAB is stricter because a curved tet10 with J ratio < 0.1 already gives visibly wrong stresses at the boundary.
JACOBIAN_POOR = 0.1
# Radius ratio below 0.1: a sliver or a needle (Gmsh optimises tets with gamma < Mesh.OptimizeThreshold = 0.3; 0.1 is the
# level below which a tet is degenerate for practical purposes - its stiffness is dominated by one direction).
RADIUS_RATIO_POOR = 0.1
# Dihedral angles: below 5 deg or above 170 deg is poor (the face-angle limits of Abaqus/CAE Verify Mesh, 5 / 170 deg, taken
# for the dihedral angles; Shewchuk 2002 for why both ends matter).
DIHEDRAL_MIN_POOR = 5.0
DIHEDRAL_MAX_POOR = 170.0
# Degenerate: radius ratio below 1e-6 or a dihedral angle above 179 deg = a flat tet (all four corners nearly in one plane,
# typically where an edge of one body lies in a face of another). Its stiffness is numerically singular in one direction:
# the solve becomes inaccurate (equilibrium check fails, negative pivots in float32), not just the local stress.
RADIUS_RATIO_DEGENERATE = 1e-6
DIHEDRAL_MAX_DEGENERATE = 179.0
# Share of shape-poor elements above which the setup check warns (below it: a note; a few slivers in a large Gmsh mesh are
# normal and harmless away from the stress peaks).
POOR_SHARE_WARN = 0.01

MEASURES = ("jacobian_ratio", "radius_ratio", "min_dihedral", "max_dihedral")

_A, _B = 0.5854101966249685, 0.1381966011250105               # 4-point Gauss rule of a tetrahedron
_SAMPLES = np.array([[_B, _B, _B], [_A, _B, _B], [_B, _A, _B], [_B, _B, _A],   # (r, s, t): the Gauss points ...
                     [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=np.float64)   # ... and the corners
_D = np.ascontiguousarray(np.transpose(dshape(_SAMPLES), (2, 0, 1)).reshape(10, -1))    # (10, 8 * 3): dN_n / d(r, s, t)
MID_SIDE = np.array([[0, 1], [1, 2], [0, 2], [0, 3], [1, 3], [2, 3]])   # the corners at the ends of the mid-side nodes 4 to 9 (C3D10)
_PAIRS = np.array([(i, j) for i in range(4) for j in range(i + 1, 4)])   # the 6 face pairs = the 6 edges


@dc.dataclass
class Quality:
    """Per-element measures (all of length = number of tets; empty for a mesh without tets)."""
    jacobian_ratio: np.ndarray
    radius_ratio: np.ndarray
    min_dihedral: np.ndarray           # degrees
    max_dihedral: np.ndarray           # degrees
    centroid: np.ndarray               # (m, 3) centroid of the corners

    @property
    def n(self) -> int:
        return len(self.jacobian_ratio)

    @property
    def invalid(self) -> np.ndarray:
        """Inverted / folded elements (det J <= 0 somewhere)."""
        return self.jacobian_ratio <= JACOBIAN_INVALID

    @property
    def jacobian_poor(self) -> np.ndarray:
        return ~self.invalid & (self.jacobian_ratio < JACOBIAN_POOR)

    @property
    def shape_poor(self) -> np.ndarray:
        """Valid elements with a poor corner tetrahedron (radius ratio or a dihedral angle beyond its threshold)."""
        return ~self.invalid & ((self.radius_ratio < RADIUS_RATIO_POOR) | (self.min_dihedral < DIHEDRAL_MIN_POOR)
                                | (self.max_dihedral > DIHEDRAL_MAX_POOR))

    @property
    def degenerate(self) -> np.ndarray:
        """Valid but flat elements (radius ratio < RADIUS_RATIO_DEGENERATE or a dihedral > DIHEDRAL_MAX_DEGENERATE)."""
        return ~self.invalid & ((self.radius_ratio < RADIUS_RATIO_DEGENERATE) | (self.max_dihedral > DIHEDRAL_MAX_DEGENERATE))


def _dot(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a[:, 0] * b[:, 0] + a[:, 1] * b[:, 1] + a[:, 2] * b[:, 2]


def _cross(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Cross products of the vectors along axis 1 (k, 3, ...), written out (np.cross is slow on many small vectors)."""
    return np.stack([a[:, 1] * b[:, 2] - a[:, 2] * b[:, 1], a[:, 2] * b[:, 0] - a[:, 0] * b[:, 2],
                     a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]], axis=1)


def _chunk(X: np.ndarray, quarter_points: bool = False) -> tuple[np.ndarray, ...]:
    """The measures of elements with node coordinates X (k, 10, 3)."""
    k = len(X)
    # Jacobian at the 8 samples: G[e, a, p, b] = sum_n X[e, n, a] dN_n/dxi_b (p); det J = col0 . (col1 x col2)
    G = (np.transpose(X, (0, 2, 1)) @ _D).reshape(k, 3, 8, 3)
    det = _dot(G[..., 0], _cross(G[..., 1], G[..., 2]))                 # (k, 8)
    big = np.abs(det).max(axis=1)
    if quarter_points:
        tip = (np.abs(det[:, 4:]) <= 1e-9 * big[:, None]) & (det[:, :4] > 0).all(axis=1)[:, None]
        det[:, 4:] = np.where(tip, det[:, :4].min(axis=1)[:, None], det[:, 4:])
        big = np.where(tip.any(axis=1), np.abs(det[:, :4]).max(axis=1), big)
    with np.errstate(divide="ignore", invalid="ignore"):
        jr = np.where(big > 0, det.min(axis=1) / big, 0.0)

    P = X[:, :4]
    u, v, w = P[:, 1] - P[:, 0], P[:, 2] - P[:, 0], P[:, 3] - P[:, 0]
    vw, wu, uv = _cross(v, w), _cross(w, u), _cross(u, v)
    six_v = _dot(u, vw)                                                # 6 x signed volume
    # circumcentre relative to P0: (|u|^2 v x w + |v|^2 w x u + |w|^2 u x v) / (2 u . (v x w))
    num = _dot(u, u)[:, None] * vw + _dot(v, v)[:, None] * wu + _dot(w, w)[:, None] * uv
    # area vectors of the faces opposite corners 0..3 (all outward or all inward, by the sign of the volume): the sign
    # cancels in the dihedral angles, cos = -n_i . n_j
    n = np.stack([vw + wu + uv, -vw, -wu, -uv], axis=1)                 # (k, 4, 3)
    area2 = np.sqrt(np.einsum("ijk,ijk->ij", n, n))                     # 2 x face area
    vol = np.abs(six_v)
    with np.errstate(divide="ignore", invalid="ignore"):
        R = np.sqrt(_dot(num, num)) / (2 * vol)
        r_in = vol / area2.sum(axis=1)                                  # 3 V / sum(A) = (6V) / (sum 2A)
        rr = np.where(vol > 0, 3 * r_in / R, 0.0)
        nh = n / area2[..., None]
        cosd = -np.einsum("ijk,ijk->ij", nh[:, _PAIRS[:, 0]], nh[:, _PAIRS[:, 1]])
    deg = np.degrees(np.arccos(np.clip(cosd, -1.0, 1.0)))
    flat = ~np.isfinite(deg).all(axis=1) | (vol == 0)                   # a face of zero area: degenerate
    dmin = np.where(flat, 0.0, np.nan_to_num(deg).min(axis=1))
    dmax = np.where(flat, 180.0, np.nan_to_num(deg).max(axis=1))
    return jr, np.nan_to_num(rr), dmin, dmax, P.mean(axis=1)


def tet10_quality(nodes: np.ndarray, tets: np.ndarray, quarter_points: bool = False) -> Quality:
    """The measures of tet10 elements (C3D10 node order); `tets` (m, 10). An empty `tets` gives an empty Quality.
    `quarter_points`: the corners at a crack front with det J = 0 are intended (see the Jacobian ratio above)."""
    tets = np.asarray(tets).reshape(-1, 10) if np.size(tets) else np.zeros((0, 10), np.int64)
    m = len(tets)
    out = [np.empty(m), np.empty(m), np.empty(m), np.empty(m), np.empty((m, 3))]
    x = np.asarray(nodes, dtype=np.float64)
    for s in range(0, m, CHUNK):
        part = _chunk(x[tets[s:s + CHUNK]], quarter_points)
        for dst, src in zip(out, part):
            dst[s:s + CHUNK] = src
    return Quality(*out)


def straighten(nodes: np.ndarray, tets: np.ndarray) -> tuple[np.ndarray, int]:
    """(nodes, number of elements changed): the mid-side nodes of the tet10 elements that their curved edges fold or badly
    distort (Jacobian ratio < JACOBIAN_POOR) are moved to the middle of the straight edges. The mid-side nodes on a small
    rounding lie on the CAD surface, and with elements larger than the rounding the edge reaches through the element. The
    other elements keep their curved edges; a neighbour that gets worse by a moved node is treated in the next pass."""
    x, tets = np.array(nodes, dtype=np.float64), np.asarray(tets)
    changed, look = np.zeros(len(tets), bool), np.arange(len(tets))
    while len(look):                                          # a node moves once at most: this ends
        bad = look[tet10_quality(x, tets[look]).jacobian_ratio < JACOBIAN_POOR]
        ends, mid = tets[bad][:, MID_SIDE], tets[bad][:, 4:]
        middle = 0.5 * (x[ends[..., 0]] + x[ends[..., 1]])
        length = np.linalg.norm(x[ends[..., 0]] - x[ends[..., 1]], axis=2)
        off = np.linalg.norm(x[mid] - middle, axis=2) > 1e-9 * length
        x[mid[off]] = middle[off]
        changed[bad[off.any(axis=1)]] = True
        moved = np.zeros(len(x), bool)
        moved[mid[off]] = True
        look = np.flatnonzero(moved[tets[:, 4:]].any(axis=1)) if off.any() else look[:0]
    return x, int(changed.sum())


def mesh_quality_of(mesh) -> Quality:
    """The measures of the tets of a `feab.mesh.Mesh`, computed once per mesh object (a new mesh = a new object: the
    session keys its meshes by their inputs, so this is a cache per mesh key)."""
    q = mesh.__dict__.get("_quality")
    if q is None:
        q = mesh.__dict__["_quality"] = tet10_quality(mesh.nodes, mesh.tets, bool(mesh.info.get("cracks")))
    return q


def _flags(q: Quality) -> dict[str, np.ndarray]:
    """The threshold flags of every element (computed once for the totals and the parts)."""
    inv = q.invalid
    ok = ~inv
    jp = ok & (q.jacobian_ratio < JACOBIAN_POOR)
    rp = ok & (q.radius_ratio < RADIUS_RATIO_POOR)
    dmin = ok & (q.min_dihedral < DIHEDRAL_MIN_POOR)
    dmax = ok & (q.max_dihedral > DIHEDRAL_MAX_POOR)
    return {"invalid": inv, "jacobian_poor": jp, "radius_ratio_poor": rp, "min_dihedral_poor": dmin,
            "max_dihedral_poor": dmax, "degenerate": q.degenerate, "poor": jp | rp | dmin | dmax}


def _counts(q: Quality, flags: dict[str, np.ndarray]) -> dict:
    return {"elements": int(q.n), **{k: int(np.count_nonzero(v)) for k, v in flags.items()}}


def _part_counts(part: np.ndarray, names: list[str], flags: dict[str, np.ndarray]) -> dict:
    """`_counts` of every part that has elements (one bincount per flag, not a mask per part)."""
    m = len(names)
    if not len(part):
        return {}
    sel = (part >= 0) & (part < m)
    p = part[sel].astype(np.int64)
    elems = np.bincount(p, minlength=m)
    per = {k: np.bincount(p[v[sel]], minlength=m) for k, v in flags.items()}
    return {nm: {"elements": int(elems[i]), **{k: int(c[i]) for k, c in per.items()}}
            for i, nm in enumerate(names) if elems[i]}


def _smallest(key: np.ndarray, k: int) -> np.ndarray:
    """The indices of the k smallest values of `key` in the order of a stable argsort (ties: the lower index first),
    without sorting all of them."""
    if k >= len(key):
        return np.argsort(key, kind="stable")[:k]
    t = np.partition(key, k - 1)[k - 1]
    if np.isnan(t):                                          # fewer than k numbers: NaNs sort last
        return np.argsort(key, kind="stable")[:k]
    less = np.flatnonzero(key < t)                           # fewer than k
    less = less[np.argsort(key[less], kind="stable")]
    return np.concatenate([less, np.flatnonzero(key == t)[:k - len(less)]])


def _stats(v: np.ndarray) -> dict:
    return {"min": float(v.min()), "mean": float(v.mean()), "max": float(v.max())} if len(v) else {}


def thresholds() -> dict:
    return {"jacobian_invalid": JACOBIAN_INVALID, "jacobian_poor": JACOBIAN_POOR, "radius_ratio_poor": RADIUS_RATIO_POOR,
            "min_dihedral_poor_deg": DIHEDRAL_MIN_POOR, "max_dihedral_poor_deg": DIHEDRAL_MAX_POOR,
            "radius_ratio_degenerate": RADIUS_RATIO_DEGENERATE, "max_dihedral_degenerate_deg": DIHEDRAL_MAX_DEGENERATE}


def summary(q: Quality, part: np.ndarray, part_names: list[str], worst: int = 5) -> dict:
    """Counts below each threshold (all and per part), the distribution of each measure and the `worst` elements of each
    (element = 0-based index into the tets, part, value, centroid). Small: fit for an MCP answer."""
    part = np.asarray(part)
    flags = _flags(q)
    out = {"thresholds": thresholds(), **_counts(q, flags), "parts": _part_counts(part, part_names, flags),
           "stats": {k: _stats(getattr(q, k)) for k in MEASURES}, "worst": {}}
    worst = max(int(worst), 0)
    for k in MEASURES:
        v = getattr(q, k)
        if not len(v) or not worst:
            continue
        idx = _smallest(-v if k == "max_dihedral" else v, worst)
        out["worst"][k] = [{"element": int(e), "part": part_names[int(part[e])] if len(part) else "", "value": float(v[e]),
                            "centroid": [float(c) for c in q.centroid[e]]} for e in idx]
    return out


def node_minimum(values: np.ndarray, tets: np.ndarray, n_nodes: int, fill: float = np.nan) -> np.ndarray:
    """Per node the smallest value of the elements that contain it (`fill` where no element does): an element measure
    to colour a surface with (a node shows the worst element touching it)."""
    out = np.full(n_nodes, np.inf)
    if len(tets):
        np.minimum.at(out, np.asarray(tets).reshape(-1), np.repeat(np.asarray(values, np.float64), np.shape(tets)[1]))
    out[~np.isfinite(out)] = fill
    return out
