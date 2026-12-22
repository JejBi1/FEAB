"""Commands that refine the mesh where the result asks for it: `refine_hot_spots` (local refinement spheres at the stress maxima),
`adapt_mesh` (adaptive refinement by the Zienkiewicz-Zhu error estimate until a target) and `convergence` (the same
quantity on a series of finer meshes). Registered from this module (`@command` free functions: the
first parameter is the session, named `self` like a method)."""
from __future__ import annotations

import contextlib

from feab.app.session import STATIC_RESULTS, CommandError, Session, command
from feab.model import MeshSettings, SchemaError, dump, load


@contextlib.contextmanager
def _command_errors():
    """The errors of the numerics of `feab.post.convergence` as command errors (the same text)."""
    from feab.post.convergence import ConvergenceError
    try:
        yield
    except ConvergenceError as e:
        raise CommandError(str(e)) from None


@command(results=STATIC_RESULTS, tet10=True)
def refine_hot_spots(self: Session, analysis: str, count: int = 3, radius: float = 0.0, size: float = 0.0, case: str = "",
                     mesh: str = "", replace: bool = False) -> dict:
    """Add refinement spheres at the von Mises peaks of a solved static analysis: the `count` highest nodes (of the
    case, or the maximum over all cases when `case` is empty), at least `radius` apart. radius 0 = 2 x the global size,
    size 0 = global size / 4. `mesh` = the mesh that gets the spheres ('' = the mesh of the analysis); `replace` =
    drop its old spheres. FEAB has no singularity classification: peaks at support edges, point loads and sharp
    re-entrant edges are NOT excluded (check them with the command convergence)."""
    from feab.post import convergence as conv
    a = self.project.analysis(analysis)
    res = self.results(analysis)
    if not (hasattr(res, "vm") and hasattr(res, "reactions")):
        raise CommandError(f"refine_hot_spots: {analysis!r} is a {a.type} analysis (a static result is required)")
    target = mesh or a.mesh
    try:
        ms = self.project.mesh_settings(target)
    except SchemaError as e:
        raise CommandError(f"refine_hot_spots: {e}") from None
    if count < 1:
        raise CommandError("refine_hot_spots: count must be at least 1")
    radius = float(radius) if radius > 0 else 2.0 * ms.size
    size = float(size) if size > 0 else ms.size / 4.0
    with _command_errors():
        vm = res.vm[:, conv.case_index(res, case)] if case or len(res.case_names) == 1 else res.vm.max(axis=1)
        X = conv.result_points(res, self._mesh_for(a.mesh))
    picked = conv.pick_peaks(vm, X, count, radius)
    new = [{"center": [float(x) for x in X[i]], "radius": radius, "size": size} for i in picked]
    old = [] if replace else dump(ms.spheres)
    self._put_mesh(target, load(MeshSettings, {**dump(ms), "spheres": old + new}, f"mesh {target}"), chosen=False)
    return {"mesh": target, "added": [{**sp, "node": i, "von_mises_MPa": float(vm[i])} for sp, i in zip(new, picked)],
            "spheres": len(old) + len(new),
            "note": "singular peaks (support edges, point loads, re-entrant edges) are not excluded"}


@command(tet10=True)
def convergence(self: Session, analysis: str, quantity: str = "max_von_mises", levels: int = 3, ratio: float = 1.5,
                refine: str = "global", case: str = "", part: str = "", selection: str = "", point: list[float] | None = None,
                component: str = "magnitude", mode: int = 1, order: float = 0.0) -> dict:
    """Mesh convergence check of an analysis: solve it on `levels` meshes, each `ratio` times finer than the one before
    (refine 'global': every size of its mesh; 'local': only the sizes of the refinement spheres and face sizes), track
    a quantity (max_von_mises in the model / a part / a selection, von_mises_at or displacement_at a point (component
    x | y | z | magnitude), frequency of the elastic mode `mode`) and report Richardson extrapolation, observed order
    p, GCI (Celik et al. 2008: Fs 1.25 for 3+ meshes, 3.0 for 2 with the theoretical order), the asymptotic range and
    warnings (maximum moving by more than 2 elements, maximum at a support, no convergence = singularity). `order`
    0 = theoretical order of tet10 (displacement 3, stress 2, frequency 4). The project and its results are restored
    afterwards (the first level = the current mesh)."""
    import copy
    import time

    import numpy as np
    from feab.post import convergence as conv
    a = self.project.analysis(analysis)
    if self.solves_project(a):
        raise CommandError("convergence: a frame analysis has no mesh")
    if levels < 2:
        raise CommandError("convergence: at least two levels are required")
    if not ratio > 1.0:
        raise CommandError("convergence: the ratio must be above 1")
    if refine not in ("global", "local"):
        raise CommandError("convergence: refine is global or local")
    kinds = {"max_von_mises": "stress", "von_mises_at": "stress", "displacement_at": "displacement", "frequency": "frequency"}
    if quantity not in kinds:
        raise CommandError(f"convergence: unknown quantity {quantity!r} ({', '.join(kinds)})")
    p_th = float(order) if order > 0 else conv.THEORETICAL_ORDER[kinds[quantity]]
    name = a.mesh
    ms0 = copy.deepcopy(self.project.mesh_settings(name))
    if refine == "local" and not (ms0.spheres or ms0.face_sizes):
        raise CommandError(f"convergence: refine 'local' needs refinement spheres or face sizes on the mesh {name!r}")
    saved = (dict(self._results), dict(self._failed), dict(self._meshes))
    rows, keep = [], None
    try:
        for i in range(levels):
            d = conv.scale_mesh_settings(dump(ms0), ratio ** i, refine)
            self._put_mesh(name, load(MeshSettings, d, f"mesh {name}"), chosen=False)
            t0 = time.perf_counter()
            self.solve(analysis)
            seconds = time.perf_counter() - t0
            res, mesh = self._results[analysis][1], self._meshes[name]
            with _command_errors():
                value, where = conv.quantity(res, mesh, a, quantity, case, part, selection, point, component, mode,
                                             self.project.selection)
            h = conv.element_size(mesh)
            rows.append({"level": i, "size": d["size"], "nodes": int(len(mesh.nodes)), "elements": int(len(mesh.tets)),
                         "h": h, "value": value, "location": where, "seconds": round(seconds, 3)})
            if where is not None and quantity == "max_von_mises":
                rows[-1]["at_support"] = conv.near_support(a, mesh, np.asarray(where), 1.5 * h, self.project.selection)
            if i == 0:
                keep = ({n_: self._results[n_] for n_ in self.solve_order(analysis) if n_ in self._results}, mesh)
    finally:
        self._put_mesh(name, ms0, chosen=False)
        self._results, self._failed, self._meshes = saved
        self._dm_cache = None                          # the model of the finest level would keep its mesh alive
        if keep is not None:                           # the first level is the current mesh: keep its results
            for n_, entry in keep[0].items():
                try:
                    if entry[0] == self._result_key(self.project.analysis(n_)):
                        self._results[n_] = entry
                except (OSError, SchemaError, CommandError):
                    pass
            if keep[1].key == self._mesh_key(name):
                self._meshes[name] = keep[1]
    with _command_errors():
        out = conv.assess(rows, quantity, p_th)
    return {"analysis": analysis, "quantity": quantity, "mesh": name, "refine": refine, "ratio": ratio, "levels": rows,
            **out, "total_seconds": round(sum(r["seconds"] for r in rows), 3)}


@command(results=STATIC_RESULTS, tet10=True)
def adapt_mesh(self: Session, analysis: str, target: float = 0.05, cycles: int = 4, spheres: int = 20, factor: float = 0.5,
               cases: str = "") -> dict:
    """Adaptive h-refinement of a static analysis by the Zienkiewicz-Zhu estimate: solve, estimate the relative error eta
    (energy norm, the largest of the cases); while eta > `target` and cycles are left, put refinement spheres on the
    `spheres` elements with the largest indicator eta_e (at least two element sizes apart; radius 2 h, size `factor` h,
    h = the size of that element) into the mesh of the analysis and solve again. The refined mesh stays. Returns a row
    per cycle (nodes, elements, eta, the largest von Mises stress) and whether the target was reached. A singular peak
    (re-entrant corner, point load, support edge) keeps its error: the cycles end without reaching the target there."""
    import numpy as np
    from feab.app.evaluate import zz_estimates
    from feab.post.convergence import element_sizes, pick_peaks
    if not 0 < target < 1:
        raise CommandError("adapt_mesh: target is a relative error between 0 and 1 (e.g. 0.05)")
    if cycles < 1 or spheres < 1 or not 0 < factor < 1:
        raise CommandError("adapt_mesh: cycles and spheres at least 1, factor between 0 and 1")
    a = self.project.analysis(analysis)
    rows, added = [], 0
    for i in range(int(cycles) + 1):
        mesh, per_case = zz_estimates(self, analysis, cases, "adapt_mesh")
        eta = max(r["eta"] for r in per_case.values())
        res = self.results(analysis)
        rows.append({"cycle": i, "nodes": int(len(mesh.nodes)), "elements": int(len(mesh.tets)), "eta": float(eta),
                     "max_von_mises_MPa": float(res.vm[:len(mesh.nodes)].max())})
        if eta <= target or i == cycles:
            break
        ind = np.max([r["element_eta"] for r in per_case.values()], axis=0)
        cen, h = element_sizes(mesh)
        picked = pick_peaks(ind, cen, int(spheres), 2.0 * float(np.median(h)))
        ms = self.project.mesh_settings(a.mesh)
        new = [{"center": [float(x) for x in cen[e]], "radius": 2.0 * float(h[e]), "size": float(factor * h[e])} for e in picked]
        self._put_mesh(a.mesh, load(MeshSettings, {**dump(ms), "spheres": dump(ms.spheres) + new}, f"mesh {a.mesh}"), chosen=False)
        added += len(new)
    return {"analysis": analysis, "target": target, "reached": rows[-1]["eta"] <= target, "cycles": rows,
            "spheres_added": added, "mesh": a.mesh}
