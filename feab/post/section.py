"""Section force: the force and the moment that one side of a cut transmits to the other (a free body).

The positive side E+ = the elements whose centroid lies on the side of the plane normal n (and in the given parts), or all
elements of the given parts (an interface between parts, no plane). The cut nodes = the nodes that E+ shares with the other
elements. The internal nodal forces of E+ alone, f+ = sum_{e in E+} f_int,e (thermal strain included), at the cut nodes
are the force of the negative side on the positive one: T = sum_cut f+, M = sum_cut (x - p) x f+. For the free body E+:
T + the loads and reactions on E+ = 0.

Reported (force on the positive side, components in global axes): T, M about the point, the normal force N = - T . n
(> 0 = tension), the shear force |T - (T.n) n|, the torsion M . n and the bending moment |M - (M.n) n|.

Not included: the forces of surface springs, of rigid faces and of FE bolts that cross the cut (their equations are not
element forces); a load or a support on a cut node is split between the two sides as the element forces split it.
"""
from __future__ import annotations

import numpy as np

from feab.post.bolt_assessment import CaseState
from feab.post.bolt_clamp import element_forces, incident_elements


class SectionError(ValueError):
    pass


def positive_side(mesh, point=None, normal=None, parts: list[int] | None = None) -> np.ndarray:
    """(m,) bool: the elements on the positive side."""
    keep = np.ones(len(mesh.tets), bool) if not parts else np.isin(mesh.tet_part, parts)
    if normal is not None:
        n = np.asarray(normal, float)
        if not np.linalg.norm(n) > 0:
            raise SectionError("the normal of the cut is a zero vector")
        n = n / np.linalg.norm(n)
        c = mesh.nodes[mesh.tets[:, :4]].mean(axis=1)
        keep &= (c - np.asarray(point, float)) @ n > 0
    return keep


def section_forces(mesh, dm, results, kc: list[int], point, normal=None, parts: list[int] | None = None) -> dict:
    """{"cases": {case: {...}}, "cut_nodes", "elements_positive"} of the cut."""
    plus = positive_side(mesh, point, normal, parts)
    if not plus.any() or plus.all():
        raise SectionError("the cut leaves no element on one side (check the point, the normal and the parts)")
    np_ = np.zeros(len(mesh.nodes), bool)
    nm = np.zeros(len(mesh.nodes), bool)
    np_[np.unique(mesh.tets[plus])] = True
    nm[np.unique(mesh.tets[~plus])] = True
    cut = np.nonzero(np_ & nm)[0]
    if not len(cut):
        raise SectionError("the two sides of the cut share no node (separate bodies)")
    st = CaseState(mesh, dm, results, kc)
    near = np.intersect1d(incident_elements(mesh, cut), np.nonzero(plus)[0])      # the elements of E+ at the cut
    F = element_forces(mesh.nodes, mesh.tets, dm.mat_of, dm.Ctab, near, st.U, st.alpha, st.dT)
    F = F.reshape(len(mesh.nodes), 3, -1)[cut]                # (k, 3, nc) internal forces of E+ at the cut nodes
    p = np.asarray(point, float)
    r = mesh.nodes[cut] - p
    T = F.sum(axis=0)                                         # (3, nc)
    M = np.cross(r[:, :, None], F, axis=1).sum(axis=0)
    out = {}
    n = None if normal is None else np.asarray(normal, float) / np.linalg.norm(normal)
    for i, k in enumerate(kc):
        row = {"force_N": [float(x) for x in T[:, i]], "moment_Nmm": [float(x) for x in M[:, i]]}
        if n is not None:
            tn, mn = float(T[:, i] @ n), float(M[:, i] @ n)
            row.update({"normal_force_N": -tn, "shear_force_N": float(np.linalg.norm(T[:, i] - tn * n)),
                        "torsion_Nmm": mn, "bending_moment_Nmm": float(np.linalg.norm(M[:, i] - mn * n))})
        out[results.case_names[k]] = row
    return {"cases": out, "cut_nodes": int(len(cut)), "elements_positive": int(plus.sum()), "about": [float(x) for x in p]}
