"""Shared part of the response analyses over a modal basis (harmonic, random vibration, response spectrum).

Mode superposition with the mode-acceleration correction: u(w) = sum_j phi_j q_j(w) + r, where r is the static
response minus what the computed modes already carry statically, so the truncated (higher) modes are not lost. The
correction needs one factorization of K with the supports of the modal analysis (rslab); everything else is small.

Base excitation: all supported DOFs move together (rigid table); the response u is relative to the base, the load is
-M r a_b with r the rigid translation of the free DOFs (the convention of CalculiX and FEA Studio: the mass coupled to
supported DOFs is not loaded). Modal load of a unit base acceleration in direction d: p_j = -Gamma_j . d.

Damping (all may be combined): modal ratio `damping` (zeta per mode, mode superposition only), structural `eta`
(K (1 + i eta)), Rayleigh `rayleigh_a` M + `rayleigh_b` K.
    d_j(w) = lam_j (1 + i eta) - w^2 + i w (2 zeta w_j + a + b lam_j)
The static correction is quasi-static: it carries the stiffness-proportional damping 1 / (1 + i (eta + w b))
(`residual_factor`), like the direct solution.

FE bolts (`_space.Space`): the unknowns are the reduced ones of u = T w + c, the same as the modal basis; the mode shapes
come back to them from the mesh DOFs, the static correction is solved in them, and the bolt section forces of the modes
and of the correction (`Space.bolt_components`) superpose like the stresses. The response is a linear perturbation about
the static state of the bolts (`bolt_preload`: a linked static analysis or F_V); `bolt_results` gives the peaks, the
totals N_static +/- the dynamic amplitude and the warnings of a separation.

Temperature-dependent materials: K and M of the response are those of the modal basis at its temperature (`ModalResults.T`,
E(T), nu(T) per element by `_temperature.at_nodes`), so the modes and the static correction agree.

Shells: a `shell_modal` basis of the own solver gives the response of the shell or mixed model (`build`: the model of
the basis; `_shell_space.ShellSpace`: 6 DOFs per node). Stress fields then have two layers (top and bottom surface,
`System.layers`), the results keep the larger von Mises stress of the two; probes read the top surface.
"""
from __future__ import annotations

import numpy as np

from feab import discrete
from feab.analyses import _shell, _shell_space, buckling
from feab.analyses._space import Space
from feab.discrete import DiscreteModel
from feab.kernel.recovery import recover
from feab.kernel.solver import Factorization, Upper
from feab.post import bolt_dynamics as bd
from feab.post.sine import loglog  # noqa: F401  (the table interpolation of the excitations: rsp.loglog)
from feab.model.units import G  # noqa: F401  (rsp.G of the response analyses)

BASIS_TOL = 1e-4         # `System.check_basis`: relative residual and modal mass of the basis on this model
BASIS_BACKWARD = 1e-10   # ... or this backward error (low modes of a finely divided model: rounding of K)

DAMPING = {"damping": 0.01, "eta": 0.0, "rayleigh_a": 0.0, "rayleigh_b": 0.0}
# declarations of the response analysis modules (harmonic, random_vibration, response_spectrum import them)
PHYSICS = "structural"
INPUTS = {"basis": "modal | shell_modal", "base_state": "static"}   # base_state (optional): the static state of the bolts
OPTIONAL_INPUTS = ("base_state",)
CONSTRAINTS = True                       # FE bolts: the reduced system of the basis (`_space`)
TEXT_SETTINGS = ("base_case",)
PROBES = True                            # records the probes of the analysis (feab.post.probes)
INHERIT_SUPPORTS = "basis"
SHELL_BASIS = "basis"                    # the role whose `shell_modal` source makes this a shell analysis (`analyses.physics_of`)


class ResponseError(ValueError):
    pass


def build(project, mesh, analysis, physics: str, inputs=None, settings=None, require_support: bool = True) -> DiscreteModel:
    """The discrete model of a response analysis: the solid one (`feab.discrete.build`), or with a `shell_modal` basis the
    shell model with the model settings of that basis (`_shell.build`)."""
    basis = (inputs or {}).get(analysis.links.get("basis"))
    info = getattr(basis, "info", None) or {}
    if info.get("physics") != "shell":
        return discrete.build(project, mesh, analysis, physics, inputs, settings, require_support)
    if getattr(basis, "rotations", None) is None:
        raise ResponseError("the response of a shell model needs a shell_modal basis of the own solver (setting solver 'feab'): "
                            "the CalculiX modes have no nodal rotations")
    if (inputs or {}).get(analysis.links.get("base_state")) is not None:
        raise ResponseError("the link 'base_state' is the static state of FE bolts; a shell model has none")
    model = {k: info.get("settings", {})[k] for k in _shell_space.BASIS_SETTINGS if k in info.get("settings", {})}
    return _shell.build(project, mesh, analysis, "shell", inputs, {**(settings or {}), **model}, require_support)


def _attach_shell(dm: DiscreteModel, basis) -> None:
    """The checks and the rotations of a shell basis: the same nodes and no motion of a held DOF (in the node axes)."""
    n = len(dm.nodes)
    if basis.shapes.shape[0] != n:
        raise ResponseError("the modal basis belongs to another mesh or other frame members")
    V = np.concatenate([basis.shapes, basis.rotations], axis=1)              # (n, 6, k)
    T = dm.arrays["shell_frames"]
    L = np.concatenate([np.einsum("nji,njk->nik", T, V[:, :3]), np.einsum("nji,njk->nik", T, V[:, 3:])], axis=1).reshape(6 * n, -1)
    limit = 1e-9 * np.repeat(np.abs(V).reshape(n, 2, 3, -1).max(axis=(0, 2)), 3, axis=0)    # rounding of the node axes
    if (np.abs(L).reshape(n, 6, -1) > limit[None])[dm.fixed.reshape(n, 6)].any():
        raise ResponseError("the modal basis has other supports than this analysis (it must use the same ones)")
    dm.arrays["phi_rot"] = np.ascontiguousarray(basis.rotations.reshape(3 * n, -1)[:, ~np.asarray(basis.rigid, bool)])


def attach(dm: DiscreteModel, inputs: dict) -> None:
    """Copy the modal basis into the discrete model (it is then self-contained for the compute worker), and the bolt
    preload of the optional `base_state` link (`bolt_preload`)."""
    basis = inputs["basis"]
    if not hasattr(basis, "shapes"):
        raise ResponseError("the 'basis' link must point to a modal analysis")
    n = len(dm.nodes)
    if basis.shapes.shape[0] != n and dm.ncomp == 3:
        raise ResponseError("the modal basis belongs to another mesh")
    if dm.ncomp == 6:
        _attach_shell(dm, basis)
    phi = basis.shapes.reshape(3 * n, -1)
    if dm.ncomp == 3 and np.abs(phi[dm.fixed]).max(initial=0.0) > 0:
        raise ResponseError("the modal basis has other supports than this analysis (it must use the same ones)")
    here = [str(m.get("name")) for m in dm.info.get("constraints", {}).get("beams", [])]
    there = [str(m.get("name")) for m in basis.info.get("constraints", {}).get("beams", [])]
    if here != there:
        raise ResponseError(f"the modal basis has the bolts {there or 'none'}, this analysis {here or 'none'}: "
                            "the response needs the model of the basis")
    keep = ~np.asarray(basis.rigid, bool)
    dm.arrays.update(phi=phi[:, keep], lam=np.asarray(basis.eigenvalues)[keep], gamma=np.asarray(basis.gamma)[keep],
                     n_rigid=np.array(int((~keep).sum())))
    dm.info["basis"] = {"modes": int(keep.sum()), "f_max_Hz": float(np.sqrt(basis.eigenvalues[keep].max()) / (2 * np.pi)) if keep.any() else 0.0,
                        "total_mass": [float(x) for x in basis.total_mass[:3]],
                        "effective_mass": [float(x) for x in np.asarray(basis.effective_mass)[keep, :3].sum(axis=0)]}
    dm.arrays.update(getattr(basis, "prestress", None) or {})    # a prestressed basis: K + K_G here too (`System`)
    if here:
        dm.info["bolt_preload"] = bolt_preload(dm, here, inputs.get("base_state"))
    if getattr(basis, "T", None) is not None:          # the basis at temperature-dependent materials: its E(T), nu(T)
        from feab.analyses import _temperature
        _temperature.at_nodes(dm, basis.T, "the temperature of the modal basis")


def bolt_preload(dm: DiscreteModel, names: list[str], base) -> dict:
    """The static state of every bolt about which the response is a linear perturbation: from a linked static analysis
    (`base_state`: its preload case + the load case of the setting `base_case`, empty = the preload case alone), or
    F_V of the bolt feature (no shear, no bending; clamp force F_clamp = F_V)."""
    beams = dm.info.get("constraints", {}).get("beams", [])
    zero = {"F_axial": 0.0, "F_shear": 0.0, "M_bending": 0.0}
    if base is None:
        return {"source": "F_V of the bolt feature",
                "bolts": {nm: {**zero, "F_axial": float(m.get("preload_N") or 0.0), "F_clamp": float(m.get("preload_N") or 0.0)}
                          for nm, m in zip(names, beams)}}
    if not (hasattr(base, "case_names") and hasattr(base, "reactions")):
        raise ResponseError("the 'base_state' link must point to a static analysis")
    info = base.info.get("bolts") or {}
    forces = info.get("forces", {})
    if list(forces) != names:
        raise ResponseError(f"the base state has the bolts {list(forces) or 'none'}, this analysis {names}: "
                            "the preload needs the same model")
    case = str(dm.info.get("settings", {}).get("base_case", "") or "")
    pcase = info.get("preload_case")
    if case and case not in base.case_names:
        raise ResponseError(f"the base state has no load case {case!r} (cases: {', '.join(base.case_names)})")
    cases = [c for c in (pcase, case) if c]
    out = {}
    for nm in names:
        f = [forces[nm][c] for c in dict.fromkeys(cases)]
        out[nm] = {"F_axial": float(sum(x["F_axial"] for x in f)), "F_shear": float(sum(x["F_shear"] for x in f)),
                   "M_bending": float(sum(x["M_bending"] for x in f))}
        if f and all("F_clamp" in x for x in f):                      # the clamp force of the joint plane (`bolt_clamp`)
            out[nm]["F_clamp"] = float(sum(x["F_clamp"] for x in f))
    src = " + ".join(f"case {c!r}" for c in dict.fromkeys(cases)) or "no preload case"
    return {"source": f"static analysis ({src})", "bolts": out}


def damping_terms(s: dict, lam: np.ndarray):
    zeta, eta, a, b = (float(s[k]) for k in ("damping", "eta", "rayleigh_a", "rayleigh_b"))
    if min(zeta, eta, a, b) < 0:
        raise ResponseError("damping values must not be negative")
    w = np.sqrt(np.maximum(lam, 0))
    return lambda om: lam * (1 + 1j * eta) - om ** 2 + 1j * om * (2 * zeta * w + a + b * lam)


def residual_factor(s: dict, om: float):
    """Factor of the static correction at the circular frequency om: 1 / (1 + i (eta + om b)). The correction is
    quasi-static (the truncated modes lie far above om), so it carries the stiffness-proportional damping of K
    (K (1 + i eta) + i om b K) like the direct method; the mass terms are negligible there. 1.0 (exactly) without
    structural or stiffness-proportional damping."""
    d = float(s["eta"]) + om * float(s["rayleigh_b"])
    return 1.0 if d == 0.0 else 1.0 / (1.0 + 1j * d)


def grid(s: dict, lam: np.ndarray, dense: bool) -> np.ndarray:
    """Frequency points: a log or linear grid plus points around every mode (resonance, half-power points), spaced by the
    damping ratio of the mode from all the damping settings: zeta + eta / 2 + a / (2 w) + b w / 2."""
    f0, f1, npts = float(s["f_min"]), float(s["f_max"]), int(s["points"])
    if not 0 < f0 < f1:
        raise ResponseError("0 < f_min < f_max is required")
    base = np.geomspace(f0, f1, npts) if s.get("spacing", "log") == "log" else np.linspace(f0, f1, npts)
    fj = np.sqrt(np.maximum(lam, 0)) / (2 * np.pi)
    w = np.sqrt(np.maximum(lam, 1e-300))
    z = np.maximum(float(s["damping"]) + 0.5 * float(s["eta"]) + 0.5 * float(s["rayleigh_a"]) / w + 0.5 * float(s["rayleigh_b"]) * w, 1e-4)
    x = np.tan(np.linspace(-1.45, 1.45, 41)) * 2 if dense else np.array([-3, -1, -0.5, 0, 0.5, 1, 3.0])
    extra = (fj[:, None] * (1 + z[:, None] * x[None, :])).ravel()
    f = np.unique(np.concatenate([base, extra[(extra >= f0) & (extra <= f1)]]))
    return f


class System:
    """K (and M on request) of the unknowns with the supports of the modal analysis, assembled once: the free DOFs of
    the mesh, or the reduced unknowns of the constraint elimination of the bolts (`_space.Space`)."""

    def __init__(self, dm: DiscreteModel, mass: bool = False):
        self.dm = dm
        self.space = _shell_space.ShellSpace(dm) if dm.ncomp == 6 else Space.homogeneous(dm)
        self.layers = getattr(self.space, "LAYERS", 1)     # stress values per node: 1, shells 2 (top, bottom)
        sp_ = self.space
        self.free, self.indptr, self.indices, self.dK = sp_.free, sp_.indptr, sp_.indices, sp_.dK
        self.mask = sp_.mask
        self.nf = sp_.n
        self.warnings: list[str] = []                      # of the factorizations made here (`add_warnings(info, label, self)`)
        self.dM = sp_.consistent_mass() if mass else None
        self.R_red: np.ndarray | None = None               # the static correction in the unknowns (bolt forces)
        if "base_U" in dm.arrays:                          # the stress stiffening of a prestressed basis
            self.dK = self.dK + buckling.prestress(dm, sp_)[0]
        if "phi" in dm.arrays:
            self.check_basis(dm.arrays["phi"], dm.arrays["lam"])

    def check_basis(self, phi: np.ndarray, lam: np.ndarray) -> None:
        """The modes of the basis are modes of this model: K phi = lam M phi and phi^T M phi = 1 with its own K and M (other
        masses, springs, supports, materials or bolts than the modal analysis would give a wrong response without a sign)."""
        if not len(lam):
            return
        K, M = Upper(self.nf, self.indptr, self.indices, self.dK), self.M()
        V = self.basis(phi)
        KV, MV = K @ V, M @ V
        size = np.maximum(np.linalg.norm(KV, axis=0), lam * np.linalg.norm(MV, axis=0))
        res = np.linalg.norm(KV - MV * lam, axis=0) / np.maximum(size, 1e-300)
        back = res * size / np.maximum((K.norm1() + lam * M.norm1()) * np.linalg.norm(V, axis=0), 1e-300)
        mass = np.abs(np.einsum("ij,ij->j", V, MV) - 1.0)
        bad = ((res > BASIS_TOL) & (back > BASIS_BACKWARD)) | (mass > BASIS_TOL)
        if bad.any():
            j = int(np.flatnonzero(bad)[0])
            raise ResponseError(f"the modal basis is not of this model (mode {j + 1}, {np.sqrt(lam[j]) / (2 * np.pi):.4g} Hz: residual "
                                f"{res[j]:.1e}, modal mass {float(V[:, j] @ MV[:, j]):.4g}): the masses, "
                                "springs, supports, connections and materials must be those of the modal analysis. Leave the supports "
                                "and connections of this analysis empty to take them from it")

    def M(self) -> Upper:
        if self.dM is None:
            self.dM = self.space.consistent_mass()
        return Upper(self.nf, self.indptr, self.indices, self.dM)

    def force_loads(self) -> np.ndarray:
        """(nf, nc) the structural loads of every case on the unknowns (the bolt masses under an acceleration load too)."""
        return self.space.reduce(self.dm.F) + self.space.inertia(self.dm.arrays.get("con_accel"), self.dm.F.shape[1])

    def basis(self, phi: np.ndarray) -> np.ndarray:
        """The mode shapes (3n, k) of the basis in the unknowns (nf, k)."""
        return self.space.from_mesh(phi)

    def base_loads(self, directions: list) -> np.ndarray:
        """-M r d for unit base accelerations in the given directions (unknowns, columns)."""
        M = self.M()
        out = np.zeros((self.nf, len(directions)))
        for i, d in enumerate(directions):
            out[:, i] = -(M @ self.space.translation(d))
        return out

    def static_correction(self, loads: np.ndarray, phi, lam, p, budget_gb=None):
        """Residual r = K^-1 F - sum phi_j p_j / lam_j (mesh DOFs) for load columns F (unknowns), modal loads p (k, m),
        phi = the mode shapes in the unknowns. The residual in the unknowns is kept in `R_red` (bolt forces)."""
        fac = Factorization(self.nf, self.indptr, self.indices, self.dK, budget_gb=budget_gb, nrhs=max(loads.shape[1], 1))
        X, _ = fac.solve(loads)
        plan = fac.plan.as_dict()
        self.warnings += [w for w in fac.warnings if w not in self.warnings]
        fac.release()
        self.R_red = X - phi @ (p / lam[:, None])
        return self.space.expand(self.R_red, offsets=False), plan


    def stresses(self, vectors: np.ndarray, unknowns: np.ndarray) -> np.ndarray:
        """Nodal stresses (layers n, 6, m) of real displacement fields, given on the mesh DOFs (3n, m) and in the unknowns."""
        return modal_stresses(self.dm, vectors) if self.layers == 1 else self.space.stresses(unknowns)

    def worst(self, a: np.ndarray) -> np.ndarray:
        """The largest value over the layers of nodal values (..., layers n) -> (..., n)."""
        return a if self.layers == 1 else a.reshape(*a.shape[:-1], self.layers, -1).max(axis=-2)


def modal_stresses(dm: DiscreteModel, vectors: np.ndarray) -> np.ndarray:
    """Nodal stresses (n, 6, m) of displacement vectors (3n, m) - linear, so they superpose like the vectors."""
    S, _ = recover(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, np.ascontiguousarray(vectors))
    return S


def vm_parts(a: np.ndarray, b: np.ndarray):
    """For a harmonic stress a cos - b sin (Voigt (..., 6)): A = vm^2(a), B = vm^2(b), C = bilinear(a, b)."""
    def bil(x, y):
        return (0.5 * ((x[..., 0] - x[..., 1]) * (y[..., 0] - y[..., 1]) + (x[..., 1] - x[..., 2]) * (y[..., 1] - y[..., 2])
                       + (x[..., 2] - x[..., 0]) * (y[..., 2] - y[..., 0]))
                + 3 * (x[..., 3] * y[..., 3] + x[..., 4] * y[..., 4] + x[..., 5] * y[..., 5]))
    return bil(a, a), bil(b, b), bil(a, b)


def vm_envelope(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Largest von Mises stress over one period of the harmonic stress a cos - b sin (real and imaginary part, Voigt (..., 6))."""
    A, B, C = vm_parts(a, b)
    return np.sqrt(np.maximum(0.5 * (A + B) + np.sqrt(0.25 * (A - B) ** 2 + C ** 2), 0.0))


def vm_max_over_phase(s: np.ndarray) -> np.ndarray:
    """Largest von Mises stress over one period of a complex (harmonic) stress s (..., 6)."""
    return vm_envelope(s.real, s.imag)


def mass_check(dm: DiscreteModel, directions: list) -> list[str]:
    """Warnings when the basis carries too little effective mass in an excited direction (NASA-STD-5002B: aim 90 %)."""
    b = dm.info.get("basis", {})
    warn = []
    for d in directions:
        d = np.abs(np.asarray(d, float))
        tot = float(np.dot(d, b.get("total_mass", [0, 0, 0])))
        eff = float(np.dot(d, b.get("effective_mass", [0, 0, 0])))
        if tot > 0 and eff / tot < 0.9:
            warn.append(f"the modes carry {100 * eff / tot:.0f} % of the mass in direction {list(np.round(d, 3))} (aim: 90 %); "
                        "the static correction covers the rest quasi-statically")
    return warn


def bolt_results(info: dict, kind: str, space: Space, B: np.ndarray | None, axis: np.ndarray, case_names: list[str]) -> dict:
    """Bolt arrays {bolt: {key: B[i]}} of a response analysis (B (b, na, 8, nc), None without bolts); puts the peaks, the
    static state and the separation warnings into `info` (`feab.post.bolt_dynamics`)."""
    if B is None or not space.n_bolts:
        return {}
    bolts = {nm: {bd.KEY[kind]: np.ascontiguousarray(B[i])} for i, nm in enumerate(space.bolt_names)}
    pk, warn = bd.peaks(kind, bolts, axis, case_names, info)
    info["bolt_kind"] = kind
    info["bolts"] = {"components": list(bd.COMPONENTS), "units": list(bd.UNITS),
                     "static_state": (info.get("bolt_preload") or {}).get("source"), "peaks": pk}
    info.setdefault("warnings", [])
    info["warnings"] = list(info["warnings"]) + warn
    return bolts
