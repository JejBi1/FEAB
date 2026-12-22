"""Probes: the response at chosen points of the model (for example where an equipment unit sits on a panel).

A probe is a point or a selection of faces. A point is located in the tet10 mesh and interpolated with the tet10 shape
functions at its local coordinates (Newton on the curved element map); a selection gives the plain mean over its nodes.
The probe is then a row of weights over the nodes, `value(probe) = sum_i w_i value(node i)`, used for displacements,
accelerations and the nodal (averaged) stresses alike. The von Mises stress of a probe is that of its interpolated stress
tensor, not an interpolation of the nodal von Mises values.

The analyses store only the probe curves (a few numbers per output time or frequency), never more full fields.

Layout of the stored arrays (per probe, key -> array, axis 0 = frequency, time step, or one row for a peak value):
    vector keys (..._mm, acc_g, transmissibility, ..._psd ...): (na, 3 or 6, nc); scalar keys: (na, nc).
Complex arrays (harmonic) hold amplitude and phase; random keys hold one-sided PSDs; response-spectrum keys peak values.
"""
from __future__ import annotations

import numpy as np

from feab.kernel.elements import tet10_N, tri6_dN, tri6_N
from feab.mesh.transfer import Locator

QUANTITIES = ("displacement", "acceleration", "von_mises", "stress")
DEFAULT_QUANTITIES = ("displacement", "acceleration", "von_mises")
LOCATIONS = ("interpolate", "node")
AUTO_TOL = 0.05            # automatic tolerance: 5 % of the size of the element next to the point
STRESS = ("xx", "yy", "zz", "xy", "xz", "yz")
XYZ = ("x", "y", "z")
# key -> (unit, component names or None for a scalar)
KEYS = {"u_mm": ("mm", XYZ), "acc_g": ("g", XYZ), "transmissibility": ("g/g", XYZ), "input_g": ("g", None),
        "S_MPa": ("MPa", STRESS), "von_mises_MPa": ("MPa", None),
        "u_psd_mm2Hz": ("mm^2/Hz", XYZ), "acc_psd_g2Hz": ("g^2/Hz", XYZ), "S_psd_MPa2Hz": ("MPa^2/Hz", STRESS),
        "von_mises_psd_MPa2Hz": ("MPa^2/Hz", None), "input_psd_g2Hz": ("g^2/Hz", None)}
# quantity of the request -> keys it gives (per analysis kind the analysis picks the ones it makes)
OF_QUANTITY = {"displacement": ("u_mm", "u_psd_mm2Hz"), "acceleration": ("acc_g", "transmissibility", "input_g", "acc_psd_g2Hz",
                                                                         "input_psd_g2Hz"),
               "von_mises": ("von_mises_MPa", "von_mises_psd_MPa2Hz"), "stress": ("S_MPa", "S_psd_MPa2Hz")}


class ProbeError(ValueError):
    pass


# ----------------------------------------------------------------------------------------------------- location

def _nearest_on_shell(nodes: np.ndarray, tris: np.ndarray, p: np.ndarray) -> tuple[int, np.ndarray, float]:
    """(element, (r, s), distance) of the point of the curved tri6 faces nearest to p: among the elements around the nodes
    nearest to p, Gauss-Newton on every element map with the local coordinates kept in the triangle."""
    d = np.linalg.norm(nodes - p, axis=1)
    used = np.unique(tris)
    near = used[np.argsort(d[used], kind="stable")[:4]]
    best = (-1, np.zeros(2), np.inf)
    for e in np.nonzero(np.isin(tris, near).any(axis=1))[0]:
        X = nodes[tris[e]]
        for start in ((1 / 3, 1 / 3), (0.0, 0.0), (1.0, 0.0), (0.0, 1.0)):
            rs = np.array(start)
            for _ in range(30):
                J = tri6_dN(*rs) @ X                                      # (2, 3)
                new = rs + np.linalg.lstsq(J.T, p - tri6_N(*rs) @ X, rcond=None)[0]
                new = np.maximum(new, 0.0)
                if new.sum() > 1.0:                                      # onto the edge r + s = 1
                    r = min(max(0.5 * (1.0 + new[0] - new[1]), 0.0), 1.0)
                    new = np.array([r, 1.0 - r])
                step, rs = np.abs(new - rs).max(), new
                if step < 1e-12:
                    break
            dist = float(np.linalg.norm(tri6_N(*rs) @ X - p))
            if dist < best[2]:
                best = (int(e), rs, dist)
    return best


def _locate_shell(nodes, tris, p, location, tolerance, name):
    """`locate` on the tri6 faces of shells: the nearest point of the mid-surface within the tolerance."""
    e, rs, dist = _nearest_on_shell(nodes, tris, p)
    size = float(np.ptp(nodes[tris[e]], axis=0).max())
    tol = float(tolerance) if tolerance > 0 else AUTO_TOL * size
    meta = {"name": name, "point": [float(x) for x in p], "location": location, "tolerance_mm": tol}
    if dist > tol:
        raise ProbeError(f"probe {name!r}: the point {meta['point']} is not on the shell ({dist:.4g} mm away from it, tolerance {tol:.4g} mm)")
    if location == "node":
        near = int(tris[e][np.argmin(np.linalg.norm(nodes[tris[e]] - p, axis=1))])
        meta.update(method="node", node=near, distance_mm=float(np.linalg.norm(nodes[near] - p)))
        return np.array([near]), np.array([1.0]), meta
    meta.update(method="interpolated", element=e, local=[float(x) for x in rs])
    if dist > 1e-9 * size:
        meta.update(moved_onto_mesh_mm=dist)
    return tris[e].copy(), tri6_N(*rs), meta


def locate(nodes: np.ndarray, tets: np.ndarray, point, location: str = "interpolate", tolerance: float = 0.0,
           name: str = "", shells: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray, dict]:
    """Nodes, weights and a description of a point probe.

    interpolate: the element that contains the point (`feab.mesh.transfer.Locator`: local coordinates by Newton on the
    curved tet10 map), weights = the 10 shape functions there. A point just outside the mesh (a curved face beyond its
    chord, a rounding error) is moved onto the nearest element when it is within the tolerance (`tolerance` mm, 0 = 5 %
    of the size of the element next to it); when that fails too, the nearest node within the tolerance is taken and
    reported (method "node").
    node: the nearest node (the point must still lie in the mesh or within the tolerance). Farther = ProbeError.
    `shells`: the tri6 faces (m, 6) of a shell or mixed model: the nearest point of the shells within the tolerance,
    else (mixed) the solid elements.
    """
    p = np.asarray(point, float)
    if p.shape != (3,) or not np.isfinite(p).all():
        raise ProbeError(f"probe {name!r}: a point (x, y, z) is required")
    if shells is not None:
        try:
            return _locate_shell(nodes, shells, p, location, tolerance, name)
        except ProbeError:
            if not len(tets):
                raise
    d2 = ((nodes - p) ** 2).sum(axis=1)
    near = int(np.argmin(d2))
    d_near = float(np.sqrt(d2[near]))
    around = np.nonzero((tets == near).any(axis=1))[0]
    size = float(np.ptp(nodes[tets[around]], axis=1).max(axis=1).min()) if len(around) else 0.0
    tol = float(tolerance) if tolerance > 0 else AUTO_TOL * size
    tr = Locator(nodes, tets).locate(p[None], far=None)
    best, best_xi = int(tr.elem[0]), tr.xi[0]
    meta = {"name": name, "point": [float(x) for x in p], "location": location, "tolerance_mm": tol}
    moved = float(tr.distance[0])                                # just outside: onto the nearest element
    inside = bool(tr.inside[0]) or moved <= tol
    if location == "node":
        if not inside and d_near > tol:
            raise ProbeError(f"probe {name!r}: the point {meta['point']} is outside the mesh (nearest node {d_near:.4g} mm away, "
                             f"tolerance {tol:.4g} mm)")
        meta.update(method="node", node=near, distance_mm=d_near)
        return np.array([near]), np.array([1.0]), meta
    if inside:
        w = tet10_N(*best_xi)
        meta.update(method="interpolated", element=best, local=[float(x) for x in best_xi])
        if moved > 0:
            meta.update(moved_onto_mesh_mm=moved)
        return tets[best].copy(), w, meta
    if d_near <= tol:
        meta.update(method="node", node=near, distance_mm=d_near,
                    note="the point is not inside an element: the nearest node is used")
        return np.array([near]), np.array([1.0]), meta
    raise ProbeError(f"probe {name!r}: the point {meta['point']} is outside the mesh (nearest node {d_near:.4g} mm away, "
                     f"tolerance {tol:.4g} mm)")


# ----------------------------------------------------------------------------------------------------- operator

class Probes:
    """The probes of a discrete model: a weight matrix W (np, n) over the nodes and the requested quantities."""

    def __init__(self, meta: list[dict], ptr: np.ndarray, node: np.ndarray, w: np.ndarray, n_nodes: int):
        from scipy.sparse import csr_matrix
        self.meta = meta
        self.names = [m["name"] for m in meta]
        self.quantities = [tuple(m["quantities"]) for m in meta]
        self.ptr, self.node, self.w = np.asarray(ptr, np.int64), np.asarray(node, np.int64), np.asarray(w, float)
        self.n = n_nodes
        self.W = csr_matrix((self.w, self.node, self.ptr), shape=(len(meta), n_nodes))

    @classmethod
    def of(cls, dm) -> "Probes | None":
        if "probe_ptr" not in dm.arrays:
            return None
        return cls(dm.info["probes"], dm.arrays["probe_ptr"], dm.arrays["probe_node"], dm.arrays["probe_w"], len(dm.nodes))

    def __len__(self) -> int:
        return len(self.names)

    def wants(self, quantity: str) -> bool:
        return any(quantity in q for q in self.quantities)

    def nodal(self, X: np.ndarray) -> np.ndarray:
        """X (n, ...) -> (np, ...)."""
        sh = X.shape
        return np.asarray(self.W @ X.reshape(sh[0], -1)).reshape(len(self), *sh[1:])

    def vectors(self, V: np.ndarray) -> np.ndarray:
        """DOF vectors V (3n, ...) -> (np, 3, ...)."""
        sh = V.shape
        return self.nodal(V.reshape(self.n, 3, *sh[1:]))

    def keep(self, i: int, curves: dict) -> dict:
        """Only the keys of the quantities that probe i asked for."""
        want = {k for q in self.quantities[i] for k in OF_QUANTITY[q]}
        return {k: v for k, v in curves.items() if k in want}

    def collect(self, arrays: dict) -> dict:
        """{key: (np, ...)} -> {probe name: {key: (...)}} with the requested quantities only."""
        return {nm: self.keep(i, {k: np.ascontiguousarray(v[i]) for k, v in arrays.items()}) for i, nm in enumerate(self.names)}


class StressPatch:
    """Stresses at the probes from the displacements of their element patch only (all elements around the probe nodes,
    so the nodal averages there are those of the whole mesh). Used by the time integrations: they keep the patch
    displacements of every step and recover the stresses once at the end."""

    def __init__(self, dm, probes: Probes):
        pn = np.unique(probes.node)
        elems = np.nonzero(np.isin(dm.tets, pn).any(axis=1))[0]
        sub = np.unique(dm.tets[elems])
        loc = np.full(len(dm.nodes), -1, np.int64)
        loc[sub] = np.arange(len(sub))
        self.dm, self.sub, self.elems = dm, sub, elems
        self.tets = loc[dm.tets[elems]]
        self.dofs = (3 * sub[:, None] + np.arange(3)).ravel()
        from scipy.sparse import csr_matrix
        self.W = csr_matrix((probes.w, loc[probes.node], probes.ptr), shape=(len(probes), len(sub)))

    def stresses(self, Up: np.ndarray, dT: np.ndarray | None = None) -> np.ndarray:
        """Patch displacements Up (3 nsub, m) [and patch temperature changes (nsub, m)] -> probe stresses (np, 6, m)."""
        from feab.kernel.recovery import recover
        dm = self.dm
        S, _ = recover(dm.nodes[self.sub], self.tets, dm.mat_of[self.elems], dm.Ctab, np.ascontiguousarray(Up),
                       dm.arrays.get("alpha"), dT)
        m = Up.shape[1]
        return np.asarray(self.W @ S.reshape(len(self.sub), 6 * m)).reshape(-1, 6, m)


# ----------------------------------------------------------------------------------------------------- results side

def save_arrays(items: dict, prefix: str = "pr") -> tuple[dict, list]:
    """npz arrays and the meta list [[name, [keys]], ...] of {name: {key: array}} (probe curves; bolts: prefix 'bo')."""
    arrays, meta = {}, []
    for i, (nm, d) in enumerate(items.items()):
        meta.append([nm, list(d)])
        for k, v in d.items():
            arrays[f"{prefix}{i}__{k}"] = v
    return arrays, meta


def load_arrays(z, meta: list | None, prefix: str = "pr") -> dict:
    """{name: {key: array}} of `save_arrays`. The meta list must name each array of the file at most once (ValueError):
    a list from a damaged or crafted file could otherwise make it read one array again and again."""
    files, out = set(z.files), {}
    for i, entry in enumerate(meta or []):
        if not (isinstance(entry, list) and len(entry) == 2 and isinstance(entry[0], str) and isinstance(entry[1], list)
                and all(isinstance(k, str) for k in entry[1]) and len(set(entry[1])) == len(entry[1])
                and {f"{prefix}{i}__{k}" for k in entry[1]} <= files):
            raise ValueError(f"the list of the arrays {prefix} does not fit the file")
        out[entry[0]] = {k: z[f"{prefix}{i}__{k}"] for k in entry[1]}
    return out


def _r(x) -> float | None:
    """6 significant digits; None for a value that does not exist (NaN: no base input, no acceleration)."""
    x = float(x)
    return float(f"{x:.6g}") if np.isfinite(x) else None


def _list(a: np.ndarray) -> list:
    """Nested lists of rounded values (JSON)."""
    if a.ndim == 0:
        return _r(a)  # type: ignore[return-value]
    return [_list(x) for x in a] if a.ndim > 1 else [_r(x) for x in a]


AXIS_NAMES = {"harmonic": "frequency_Hz", "random": "frequency_Hz", "transient": "time_s"}   # by kind; else no axis


def trapz_weights(f: np.ndarray) -> np.ndarray:
    """Weights of the trapezoidal integral over the points f (the analyses integrate with the same weights)."""
    w = np.zeros_like(f, dtype=float)
    if len(f) > 1:
        w[1:] += 0.5 * np.diff(f)
        w[:-1] += 0.5 * np.diff(f)
    return w


def _trapz(y: np.ndarray, f: np.ndarray) -> np.ndarray:
    """Trapezoidal integral over axis 0."""
    return np.tensordot(trapz_weights(f), y, axes=(0, 0))


def case_indices(case_names: list[str], case: str = "") -> list[int]:
    """All cases, or the one named (KeyError when unknown)."""
    if not case:
        return list(range(len(case_names)))
    if case not in case_names:
        raise KeyError(f"no case {case!r} (cases: {', '.join(case_names)})")
    return [case_names.index(case)]


def curve_json(a: np.ndarray):
    """Rounded nested lists; complex values as magnitude and phase in degrees."""
    if np.iscomplexobj(a):
        return {"magnitude": _list(np.abs(a)), "phase_deg": _list(np.degrees(np.angle(a)))}
    return _list(a)


def rms(psd: np.ndarray, f: np.ndarray) -> np.ndarray:
    """RMS from a one-sided PSD over the frequencies f (trapezoid)."""
    return np.sqrt(np.maximum(_trapz(psd, f), 0.0))


def summary(probes: dict, kind: str, axis: np.ndarray, case_names: list[str], info: dict) -> dict:
    """Peak values of every probe and case (JSON). kind: harmonic | random | spectrum | transient."""
    out = {}
    where = {m["name"]: m for m in info.get("probes", [])}
    unit_axis = "Hz" if kind in ("harmonic", "random") else "s"
    for nm, d in probes.items():
        m = where.get(nm, {})
        loc = {k: m[k] for k in ("method", "point", "selection", "nodes", "element", "distance_mm", "moved_onto_mesh_mm", "note")
               if k in m}
        cases = {}
        for c, cn in enumerate(case_names):
            row = {}
            for k, v in d.items():
                unit, comps = KEYS.get(k, ("", None))
                a = v[..., c]                                  # (na,) or (na, ncomp)
                if kind == "random":
                    r = rms(a, axis)
                    j = int(np.argmax(a if comps is None else a.sum(axis=1)))
                    e = {"rms": _r(np.sqrt((r ** 2).sum())) if comps else _r(r), "unit": unit.replace("^2/Hz", "")}
                    if comps:
                        e["rms_components"] = {n: _r(x) for n, x in zip(comps, r)}
                    e["three_sigma"] = _r(3 * e["rms"])
                    e["peak_psd"], e["at_Hz"] = _r(a[j].sum() if comps else a[j]), _r(axis[j])
                    if k == "acc_psd_g2Hz" and "miles" in m:
                        e["miles"] = m["miles"].get(cn)
                elif kind == "spectrum":
                    e = {"unit": unit, "peak": _r(np.sqrt((a[0] ** 2).sum())) if comps else _r(a[0])}
                    if comps:
                        e["components"] = {n: _r(x) for n, x in zip(comps, a[0])}
                else:
                    mag = np.abs(a)
                    e = {"unit": unit}
                    if comps:
                        j = np.where(np.isfinite(mag), mag, -1.0).argmax(axis=0)
                        e["peak_components"] = {n: _r(mag[j[i], i]) for i, n in enumerate(comps)}
                        e[f"at_{unit_axis}"] = {n: _r(axis[j[i]]) for i, n in enumerate(comps)}
                        if kind == "transient" and len(comps) == 3:
                            nrm = np.sqrt((mag ** 2).sum(axis=1))
                            jj = int(np.nanargmax(nrm)) if np.isfinite(nrm).any() else 0
                            e["peak_magnitude"], e["at_s_magnitude"] = _r(nrm[jj]), _r(axis[jj])
                    else:
                        jj = int(np.nanargmax(mag)) if np.isfinite(mag).any() else 0
                        e["peak"], e[f"at_{unit_axis}"] = _r(mag[jj]), _r(axis[jj])
                row[k] = e
            cases[cn] = row
        out[nm] = {"location": loc, "cases": cases}
    return out


def curves(probes: dict, kind: str, axis: np.ndarray, case_names: list[str], probe: str, quantity: str = "",
           case: str = "") -> dict:
    """The curves of one probe as compact JSON: the axis and, per key and case, the values (complex: magnitude and phase)."""
    if probe not in probes:
        raise KeyError(f"no probe {probe!r} (probes: {', '.join(probes) or 'none'})")
    d = probes[probe]
    keys = list(d)
    if quantity:
        keys = [k for k in keys if k == quantity or k in OF_QUANTITY.get(quantity, ())]
        if not keys:
            raise KeyError(f"probe {probe!r} has no quantity {quantity!r} (keys: {', '.join(d)})")
    cs = case_indices(case_names, case)
    ax_name = AXIS_NAMES.get(kind, "")
    out = {"probe": probe, "kind": kind, "axis": ax_name, "values": [_r(x) for x in axis] if ax_name else [], "curves": {}}
    for k in keys:
        unit, comps = KEYS.get(k, ("", None))
        v = d[k]
        out["curves"][k] = {"unit": unit, "components": list(comps) if comps else None,
                            "cases": {case_names[c]: curve_json(v[..., c]) for c in cs}}
    return out
