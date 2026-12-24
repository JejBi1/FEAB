"""The discrete model (nodes, elements, material tables, supports, loads) and the units of the kernel."""
from __future__ import annotations

import dataclasses as dc
import json
from pathlib import Path

import numpy as np


class DiscretizationError(ValueError):
    pass


# engineering units of the model -> units of the kernel (mm, s, t, N, mW = N mm/s)
W = 1e3          # W -> mW
W_M2 = 1e-3      # W/m^2 -> mW/mm^2, also W/(m^2 K) -> mW/(mm^2 K)
W_MK = 1.0       # W/(m K) -> mW/(mm K)
J_KGK = 1e6      # J/(kg K) -> N mm/(t K); rho [t/mm^3] * cp -> mW s/(mm^3 K)
SIGMA_SB = 5.670374419e-8 * W_M2   # Stefan-Boltzmann constant (CODATA 2018, exact in SI) W/(m^2 K^4) -> mW/(mm^2 K^4)
ABS_ZERO = 273.15                  # degC -> K


@dc.dataclass
class DiscreteModel:
    nodes: np.ndarray            # (n, 3)
    tets: np.ndarray             # (m, 10)
    mat_of: np.ndarray           # (m,) index into Ctab
    Ctab: np.ndarray             # (k, 6, 6) elasticity | (k, 3, 3) conductivity
    density: np.ndarray          # (m,) t/mm^3
    fixed: np.ndarray            # (ndof,) bool
    g: np.ndarray                # (ndof,) prescribed values
    F: np.ndarray                # (ndof, nc) external nodal loads per load case
    case_names: list[str]
    support_dofs: dict[str, np.ndarray]   # support label -> constrained DOFs it owns
    info: dict = dc.field(default_factory=dict)
    ncomp: int = 3               # DOFs per node
    arrays: dict = dc.field(default_factory=dict)   # physics-specific arrays (dT, alpha, capacity, film_*)

    @property
    def ndof(self) -> int:
        return self.ncomp * len(self.nodes)

    @property
    def supported(self) -> bool:
        """Held against rigid motion by something: fixed DOFs, supports by equations (local axes, rigid faces), held reference
        points of remote supports or surface springs (a free body has none of them)."""
        a = self.arrays
        return bool(self.fixed.any() or any(len(d) for d in self.support_dofs.values())
                    or np.any(a.get("con_extra_fixed", False)) or "blk_K_ptr" in a)

    def save(self, path: str | Path) -> None:
        names = list(self.support_dofs)
        np.savez(path, nodes=self.nodes, tets=self.tets, mat_of=self.mat_of, Ctab=self.Ctab, density=self.density, fixed=self.fixed,
                 g=self.g, F=self.F, **{f"sup{i}": self.support_dofs[n] for i, n in enumerate(names)},
                 **{f"a_{k}": v for k, v in self.arrays.items()},
                 meta=np.array(json.dumps({"cases": self.case_names, "supports": names, "info": self.info, "ncomp": self.ncomp})))

    @classmethod
    def load(cls, path: str | Path) -> "DiscreteModel":
        with np.load(path, allow_pickle=False) as z:
            meta = json.loads(str(z["meta"]))
            sup = {n: z[f"sup{i}"] for i, n in enumerate(meta["supports"])}
            arrays = {k[2:]: z[k] for k in z.files if k.startswith("a_")}
            return cls(z["nodes"], z["tets"], z["mat_of"], z["Ctab"], z["density"], z["fixed"], z["g"], z["F"], meta["cases"], sup,
                       meta["info"], int(meta.get("ncomp", 3)), arrays)
