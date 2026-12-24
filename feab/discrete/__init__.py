"""DiscreteModel: the one input of every analysis and backend, made from the project model and the mesh.

Features translate themselves into it through `Context` (constraints, nodal loads, films, temperature changes); no
analysis reads the project features directly. Results of linked analyses reach the features through `Context.input`,
so the discrete model already carries everything it took from them (for example the nodal temperatures).

Structural: 3 DOFs per node (ux uy uz), `Ctab` = 6x6 elasticity per material. Thermal: 1 DOF per node (T), `Ctab` =
3x3 conductivity per material in mW/(mm K); the other arrays are in `arrays`.

Layering: this layer knows no analysis type, no post-processing and no plugin. What an analysis type can take from the
discretization (`CAPABILITIES`: "constraints" = constraint equations between nodes, "probes") reaches `build` as a set of
names (filled by `feab.analyses`, or passed by the caller), and a feature that needs a step after the arrays are made
(for example the bolt: the interface regions of the clamp force) has a classmethod `finalize(ctx, analysis, arrays, info)`,
called once per feature class of the analysis at the end of `build` (like `split_pieces` at its start).
"""
from feab.discrete.builder import CAPABILITIES, add_probe_arrays, build, split_features
from feab.discrete.context import Context, PointMass
from feab.discrete.materials import conductivity, elasticity, part_materials
from feab.discrete.model import ABS_ZERO, J_KGK, SIGMA_SB, W, W_M2, W_MK, DiscreteModel, DiscretizationError
from feab.discrete.selections import (SHELL_SIDES, ShellSections, point_rules, resolve_selection, selection_edges, selection_face_ids,
                                      selection_points, selection_tris, shared_faces, shell_part_ids, shell_sections)

__all__ = [
    "ABS_ZERO", "CAPABILITIES", "J_KGK", "SHELL_SIDES", "SIGMA_SB", "W", "W_M2", "W_MK", "Context", "DiscreteModel",
    "DiscretizationError", "PointMass", "ShellSections", "add_probe_arrays", "build", "conductivity", "elasticity", "part_materials",
    "point_rules", "resolve_selection", "selection_edges", "selection_face_ids", "selection_points", "selection_tris", "shared_faces",
    "shell_part_ids", "shell_sections", "split_features",
]
