"""Shared part of the two structural time integrators (`transient` implicit, `explicit_dynamics` explicit).

Linear elasticity, small displacements, Rayleigh damping C = a M + b K, start from rest. All load cases march together
as columns. Prescribed displacements are constant in time.

Loads over time: the force of a case is F(t) = F_0 + sum_i a_i(t) F_i. F_0 = the loads without a curve (a step at t = 0,
the behaviour without curves), F_i = a load with its own curve a_i(t) (`curve` of force, pressure, acceleration; shapes
see `curve_factor`). A `base_acceleration_history` of a case moves every supported DOF together (a rigid table) with the
acceleration a_b(t) d; the response is relative to the base and its load is -M r d a_b(t), r = rigid translation of the
free DOFs (the convention of the response analyses `_response`: the mass coupled to supported DOFs is not loaded).
The results then carry the relative displacements and the absolute acceleration (relative + base) in g.

Temperature changes over time: a(t) dT with a `curve` of uniform_temperature / temperature_field, or the history of a
transient heat source (`follow_source_time`, linear between its frames); the thermal force follows, and the stresses of
every frame take the thermal strain of the frame time (`Recorder.results`; the probes take it at every step).

FE bolts (`feab_plugins/bolt.py`): the unknowns are the reduced unknowns w of u = T w + c (`_space.Space`); the loads
are T^T F, the base translation is the reduced rigid translation (it also loads the bolt masses), an acceleration load
also loads the bolt masses (with its curve). The Recorder keeps the section forces of every bolt at every step (total
forces: the preload gaps of the start state included).
"""
from __future__ import annotations

import numpy as np

from feab.analyses._space import Space
from feab.discrete import DiscreteModel
from feab.kernel.assembly import thermal_forces
from feab.kernel.recovery import recover, von_mises
from feab.post import TransientResults
from feab.post.bolt_dynamics import COMPONENTS
from feab.post.probes import Probes, StressPatch
from feab.model.units import G

PROBE_CHUNK = 4096               # columns (steps x cases) per stress recovery of the probe patches

COMMON: dict[str, float | None] = {"end_time": None, "dt": None, "frames": 10.0, "rayleigh_a": 0.0, "rayleigh_b": 0.0}
CURVE_SHAPES = ("table", "ramp", "sine", "half_sine")
BASE = "base_history"            # excitation kind of base_acceleration_history


class SettingsError(ValueError):
    pass


def settings(dm: DiscreteModel, defaults: dict) -> dict:
    s = {**defaults, **dm.info.get("settings", {})}
    missing = [k for k, v in s.items() if v is None]
    if missing:
        raise SettingsError(f"{dm.info.get('type')} needs the setting(s) {', '.join(missing)}")
    if s["rayleigh_a"] < 0 or s["rayleigh_b"] < 0:
        raise SettingsError("Rayleigh damping coefficients must not be negative")
    if float(dm.density.min(initial=1.0)) <= 0:
        raise SettingsError("every material needs a density for a dynamic analysis")
    return s


def schedule(s: dict) -> tuple[float, int, np.ndarray]:
    T_end, dt = float(s["end_time"]), float(s["dt"])
    if T_end <= 0 or dt <= 0:
        raise SettingsError("end_time and dt must be positive")
    n = int(round(T_end / dt))
    if n < 1 or abs(n * dt - T_end) > 1e-9 * T_end:
        raise SettingsError(f"end_time {T_end} s is not a whole number of steps dt = {dt} s")
    frames = int(s["frames"])
    if frames < 1:
        raise SettingsError("frames must be at least 1")
    return dt, n, np.unique(np.round(np.linspace(0, n, min(frames, n) + 1)).astype(int))


def curve_factor(c: dict, t: float) -> float:
    """Factor a(t) of a load-time curve (JSON of `feab_plugins.structural.Curve`).

    table: linear between the (time, factor) points, the end values hold outside the table; a `period`
    repeats it.
    ramp: 0 until `start`, linear to 1 at start + duration, then 1.
    half_sine: sin(pi (t - start) / duration) during the pulse, 0 before and after.
    sine: sin(2 pi frequency (t - start)) from `start` on, during `duration` (0 = no end), 0 outside.
    """
    shape = c.get("shape", "table")
    s = t - float(c.get("start", 0.0))
    d = float(c.get("duration", 0.0))
    if shape == "table":
        p = np.asarray(c["points"], float)
        if c.get("period"):
            t = t % float(c["period"])
        return float(np.interp(t, p[:, 0], p[:, 1]))
    if shape == "ramp":
        return min(max(s / d, 0.0), 1.0)
    if shape == "half_sine":
        return float(np.sin(np.pi * s / d)) if 0.0 <= s <= d else 0.0
    if shape == "sine":
        return float(np.sin(2 * np.pi * float(c["frequency"]) * s)) if s >= 0.0 and (d == 0.0 or s <= d) else 0.0
    raise SettingsError(f"unknown curve shape {shape!r} (known: {', '.join(CURVE_SHAPES)})")


def step_load(dm: DiscreteModel, free: np.ndarray, rhs_g: np.ndarray, F: np.ndarray | None = None,
              dT: np.ndarray | None = None, reduce=None) -> np.ndarray:
    """Constant load of the free DOFs: external forces (`F`, default all of dm.F), prescribed displacements, thermal forces
    of `dT` (default dm.arrays["dT"]). `reduce` = mesh loads -> loads of the unknowns (default: the free rows)."""
    red = (lambda X: X[free >= 0]) if reduce is None else reduce      # noqa: E731
    B = red(dm.F if F is None else F) + rhs_g[:, None]
    dT = dm.arrays.get("dT") if dT is None else dT
    if dT is not None:
        B = B + red(thermal_forces(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, dm.arrays["alpha"], dT))
    return B


class Loads:
    """F(t) of the free DOFs for every case (columns). `mass_times(x)` = M x of the free DOFs (consistent or lumped mass).

    Without curves and base excitations `constant` is True and `at` returns the one step load (the former behaviour).
    Temperature changes over time (structural): the thermal force of a change with a curve is a(t) f_th (f_th is linear
    in dT); a change that follows a transient heat history keeps f_th of every heat frame (free DOFs x frames) and takes
    it linear between the frames. `dT_at(t)` is the change of every case at t (for the thermal strain of the stresses).
    The same class gives F(t) of transient_heat (one DOF per node, no thermal force).
    `space` (structural, `_space.Space`): the unknowns of the constraint elimination of the bolts (default: free DOFs).
    """

    def __init__(self, dm: DiscreteModel, free: np.ndarray, rhs_g: np.ndarray, mass_times, space: Space | None = None):
        mask = free >= 0
        nc = dm.F.shape[1]
        a = dm.arrays
        reduce = (lambda X: X[mask]) if space is None else space.reduce      # noqa: E731
        self.dT_step = a.get("dT_step")                         # None = no temperature change over time
        self.const = step_load(dm, free, rhs_g, a.get("F_step"), self.dT_step, reduce)
        vecs: list[np.ndarray] = []
        self.cases: list[int] = []
        self.curves: list[dict] = []
        if "curve_F" in a:
            vecs.append(reduce(np.asarray(a["curve_F"], float)))
            self.cases += [int(c) for c in a["curve_case"]]
            self.curves += list(dm.info["curves"])
        if space is not None and space.constrained and a.get("con_accel") is not None:
            # the bolt masses: the accelerations without a curve are constant, those with a curve follow it
            acc = np.array(a["con_accel"], float).reshape(3, nc)
            if "con_accel_curve" in a:
                ac = np.asarray(a["con_accel_curve"], float).reshape(3, -1)
                cc = [int(c) for c in a["con_accel_curve_case"]]
                for i, k in enumerate(cc):
                    acc[:, k] -= ac[:, i]
                vecs.append(space.inertia(ac, len(cc)))
                self.cases += cc
                self.curves += list(dm.info["constraints"]["accel_curves"])
            self.const = self.const + space.inertia(acc, nc)
        self.dT_curved: list[tuple[int, np.ndarray, dict]] = []                 # (case, dT (n,), curve)
        self.follow: list[tuple[int, np.ndarray, np.ndarray, np.ndarray]] = []  # (case, times, f_th (nf, nt), dT (n, nt))
        if self.dT_step is not None:
            th = lambda d: thermal_forces(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, a["alpha"], d)[mask]   # noqa: E731
            if "dT_curve" in a:
                dTc = np.asarray(a["dT_curve"], float)
                vecs.append(th(dTc))
                for i, (k, c) in enumerate(zip(a["dT_curve_case"], dm.info["dT_curves"])):
                    self.cases.append(int(k))
                    self.curves.append(c)
                    self.dT_curved.append((int(k), dTc[:, i], c))
            for i, k in enumerate(dm.info.get("dT_follow_cases", [])):
                fr = np.asarray(a[f"dT_follow{i}"], float)
                self.follow.append((int(k), np.asarray(a[f"dT_follow{i}_t"], float), th(fr), fr))
        self.base: list[tuple[int, np.ndarray, dict]] = []      # (case, d * level [g], curve)
        n = len(dm.nodes)
        exc = dm.info.get("excitation", {})
        for k, name in enumerate(dm.case_names):
            for e in exc.get(name, []):
                if e["kind"] != BASE:
                    raise SettingsError(f"case {name!r}: a {e['kind']} excitation belongs to a response analysis over a modal "
                                        "basis, not to a time integration (use base_acceleration_history)")
                d = np.asarray(e["direction"], float) * float(e.get("g", 1.0))
                r = np.tile(d, n)[mask] if space is None else space.translation(d)
                vecs.append(-G * mass_times(r)[:, None])
                self.cases.append(k)
                self.curves.append(e["curve"])
                self.base.append((k, d, e["curve"]))
        self.constant = not vecs and not self.follow
        self.vecs = np.hstack(vecs) if vecs else np.zeros((len(self.const), 0))
        self._P = np.zeros((len(self.curves), nc))

    def add_constant(self, F: np.ndarray) -> None:
        """Add a constant load (n,) to every case (the preload of the bolts)."""
        self.const = self.const + np.asarray(F, float)[:, None]

    def factors(self, t: float) -> np.ndarray:
        return np.array([curve_factor(c, t) for c in self.curves])

    def at(self, t: float) -> np.ndarray:
        if self.constant:
            return self.const
        self._P[np.arange(len(self.cases)), self.cases] = self.factors(t)
        out = self.const + self.vecs @ self._P
        for k, times, f, _ in self.follow:
            j, w = frame_weight(times, t)
            out[:, k] += (1.0 - w) * f[:, j - 1] + w * f[:, j]
        return out

    @property
    def thermal_varies(self) -> bool:
        return bool(self.dT_curved or self.follow)

    def dT_at(self, t: float) -> np.ndarray | None:
        """Temperature change (n, nc) of every case at t; None without a temperature change over time."""
        if self.dT_step is None:
            return None
        out = np.array(self.dT_step, float)
        for k, d, c in self.dT_curved:
            out[:, k] += curve_factor(c, t) * d
        for k, times, _, fr in self.follow:
            j, w = frame_weight(times, t)
            out[:, k] += (1.0 - w) * fr[:, j - 1] + w * fr[:, j]
        return out

    def base_acceleration(self, t: float, nc: int) -> np.ndarray | None:
        """Absolute acceleration of the base per case (3, nc) in g, None without a base excitation."""
        if not self.base:
            return None
        out = np.zeros((3, nc))
        for k, d, c in self.base:
            out[:, k] += d * curve_factor(c, t)
        return out


def frame_weight(times: np.ndarray, t: float) -> tuple[int, float]:
    """(j, w): the value at t is (1 - w) x[j - 1] + w x[j] between the frames at `times`; the end frames hold outside."""
    if t <= times[0]:
        return 1, 0.0
    if t >= times[-1]:
        return len(times) - 1, 1.0
    j = int(np.searchsorted(times, t, side="right"))
    return j, float((t - times[j - 1]) / (times[j] - times[j - 1]))


def bolt_start(dm: DiscreteModel, space: Space, loads: Loads, budget_gb=None, precision: str = "auto",
               threads: int = 0) -> tuple[np.ndarray | None, np.ndarray | None, list[str]]:
    """Start state of a time integration with FE bolts: (u0 of the unknowns (n,) or None = rest at zero, the preload
    gaps (b,) or None without bolts, the warnings of the factorization of K).

    Preloaded bolts: the static preload state u0 = K^-1 k g B with the gaps g of N = F_V (`Space.preload`: unit states
    on one factorization of K, as `static`), and the preload load k g B is added to every case for the whole history, so
    the start state is an equilibrium (a0 = M^-1 (F(0) - K u0) = M^-1 F_other(0)) and no spurious vibration starts.
    A temperature change with bolts is not supported in the time integrations (error)."""
    from feab.kernel.solver import Factorization
    if not space.constrained:
        return None, None, []
    if dm.arrays.get("dT") is not None or loads.dT_step is not None:
        raise SettingsError("a temperature change with FE bolts is not supported in the time integrations yet "
                            "(the thermal elongation of the bolts and the expanding bearing faces are statics only)")
    if not space.preloaded.any():
        return None, np.zeros(space.n_bolts), []
    fac = Factorization(space.n, space.indptr, space.indices, space.dK, budget_gb=budget_gb, precision=precision,
                        threads=threads, nrhs=int(space.preloaded.sum()))
    try:
        X0, gaps, Fp = space.preload(lambda B: fac.solve(B)[0])
    finally:
        warn = list(fac.warnings)
        fac.release()
    loads.add_constant(Fp)
    return X0, gaps, warn


def work(F0: np.ndarray, F1: np.ndarray, dU: np.ndarray) -> np.ndarray:
    """Work of a load varying linearly over a step (trapezoidal rule), per case."""
    return 0.5 * np.einsum("ij,ij->j", F0 + F1, dU)


class Recorder:
    """Collects the output frames (displacement, absolute acceleration), the max |u| of every step and the energy, and
    the probe histories at EVERY step (displacement, absolute acceleration [g]; the displacements of the probe element
    patches, whose stresses are recovered once at the end), and the section forces of the bolts at every step.

    `space` (`_space.Space`, constrained): the unknowns are the reduced ones; `bolt_gaps` (b,) = the initial elongations
    of the bolt beams (the preload of the start state), so the bolt forces are totals."""

    def __init__(self, dm: DiscreteModel, free: np.ndarray, out: np.ndarray, nsteps: int, dt: float, loads: Loads | None = None,
                 space: Space | None = None, bolt_gaps: np.ndarray | None = None):
        self.dm, self.free, self.out, self.dt, self.loads = dm, free, set(int(x) for x in out), dt, loads
        nc = dm.F.shape[1]
        self.space = space if space is not None and space.constrained else None
        self.gaps = bolt_gaps
        nb = 0 if self.space is None else self.space.n_bolts
        self.bolts = np.zeros((nsteps + 1, nb, len(COMPONENTS), nc)) if nb else None
        self.frames: list[np.ndarray] = []
        self.accel: list[np.ndarray] = []
        self.energy: list[np.ndarray] = []
        self.umax = np.zeros((nsteps + 1, nc))
        self.mask = free >= 0
        self._full = np.repeat(dm.g[:, None], nc, axis=1)
        self.probes = Probes.of(dm)
        if self.probes is not None:
            npr = len(self.probes)
            self.p_u = np.zeros((nsteps + 1, npr, 3, nc))
            self.p_a = np.full((nsteps + 1, npr, 3, nc), np.nan)
            self._acc = np.zeros_like(self._full)
            stress = self.probes.wants("von_mises") or self.probes.wants("stress")
            self.patch = StressPatch(dm, self.probes) if stress else None
            if self.patch is not None:
                self.p_patch = np.zeros((nsteps + 1, len(self.patch.dofs), nc))
                varies = loads is not None and getattr(loads, "thermal_varies", False)
                self._dT_at = loads.dT_at if varies else None     # a temperature change over time: its value at every step
                self.p_dT = np.zeros((nsteps + 1, len(self.patch.sub), nc)) if self._dT_at is not None else None

    def full(self, X: np.ndarray) -> np.ndarray:
        if self.space is not None:
            return self.space.expand(X)
        self._full[self.mask] = X
        return self._full

    def _mesh_acc(self, A: np.ndarray) -> np.ndarray:
        """Relative acceleration of the mesh DOFs [g] of the unknowns A (constrained)."""
        return self.space.expand(A, offsets=False) / G

    def step(self, k: int, X: np.ndarray, energy=None, A: np.ndarray | None = None) -> None:
        U = self.full(X)
        n = len(self.dm.nodes)
        self.umax[k] = np.sqrt((U.reshape(n, 3, -1) ** 2).sum(axis=1)).max(axis=0)
        if self.probes is not None:
            self._probe_step(k, U, A)
        if self.bolts is not None:
            self.bolts[k] = self.space.bolt_components(X, self.gaps)
        if k in self.out:
            self.frames.append(U.copy())
            self.energy.append(energy() if energy is not None else np.full(U.shape[1], np.nan))
            if A is not None:
                if self.space is not None:
                    acc = self._mesh_acc(A)
                else:
                    acc = np.zeros_like(U)
                    acc[self.mask] = A / G
                ab = None if self.loads is None else self.loads.base_acceleration(k * self.dt, U.shape[1])
                if ab is not None:
                    acc += np.tile(ab, (n, 1))
                self.accel.append(acc)

    def _probe_step(self, k: int, U: np.ndarray, A: np.ndarray | None) -> None:
        pr = self.probes
        self.p_u[k] = pr.vectors(U)
        if A is not None:
            if self.space is not None:
                a = pr.vectors(self._mesh_acc(A))
            else:
                self._acc[self.mask] = A / G
                a = pr.vectors(self._acc)
            ab = None if self.loads is None else self.loads.base_acceleration(k * self.dt, U.shape[1])
            self.p_a[k] = a if ab is None else a + ab[None]
        if self.patch is not None:
            self.p_patch[k] = U[self.patch.dofs]
            if self.p_dT is not None:
                self.p_dT[k] = np.asarray(self._dT_at(k * self.dt))[self.patch.sub]

    def probe_results(self) -> dict:
        """Probe histories {probe: {key: (ns, 3 | 6, nc) or (ns, nc)}} with the requested quantities."""
        pr = self.probes
        arrays = {"u_mm": np.moveaxis(self.p_u, 1, 0), "acc_g": np.moveaxis(self.p_a, 1, 0)}
        if self.patch is not None:
            dm = self.dm
            ns, nd, nc = self.p_patch.shape
            cols = np.moveaxis(self.p_patch, 0, 1).reshape(nd, ns * nc)          # column = step * nc + case
            if self.p_dT is not None:
                dTc = np.moveaxis(self.p_dT, 0, 1).reshape(len(self.patch.sub), ns * nc)
            elif dm.arrays.get("dT") is not None:
                dTc = np.tile(np.asarray(dm.arrays["dT"])[self.patch.sub], (1, ns))
            else:
                dTc = None
            S = np.empty((len(pr), 6, ns * nc))
            for j in range(0, ns * nc, PROBE_CHUNK):
                sl = slice(j, j + PROBE_CHUNK)
                S[:, :, sl] = self.patch.stresses(cols[:, sl], None if dTc is None else np.ascontiguousarray(dTc[:, sl]))
            S = np.moveaxis(S.reshape(len(pr), 6, ns, nc), 2, 1)                 # (np, ns, 6, nc)
            arrays["S_MPa"] = S
            arrays["von_mises_MPa"] = von_mises(S, axis=2)
        return pr.collect(arrays)

    def results(self, info: dict) -> TransientResults:
        dm = self.dm
        n, nc, nf = len(dm.nodes), dm.F.shape[1], len(self.frames)
        Uall = np.stack(self.frames, axis=1)                          # (3n, nf, nc)
        times = np.array(sorted(self.out)) * self.dt
        if self.loads is not None and self.loads.thermal_varies:
            # a temperature change over time: the thermal strain of every frame time (as the probes at every step)
            dT = np.stack([self.loads.dT_at(float(t)) for t in times], axis=1).reshape(n, nf * nc)
        else:
            dT = dm.arrays.get("dT")
            dT = None if dT is None else np.tile(dT, (1, nf))
        S, _ = recover(dm.nodes, dm.tets, dm.mat_of, dm.Ctab, Uall.reshape(3 * n, nf * nc), dm.arrays.get("alpha"), dT)
        vm = von_mises(S).reshape(n, nf, nc)
        acc = np.stack(self.accel, axis=1).reshape(n, 3, nf, nc) if len(self.accel) == nf else None
        probes = self.probe_results() if self.probes is not None else {}
        step_times = np.arange(len(self.umax)) * self.dt
        bolts = self.bolt_results(info, step_times) if self.bolts is not None else {}
        return TransientResults(dm.case_names, times, Uall.reshape(n, 3, nf, nc), vm, step_times, self.umax,
                                np.array(self.energy), info, accel_g=acc, probes=probes, bolts=bolts)

    def bolt_results(self, info: dict, step_times: np.ndarray) -> dict:
        """{bolt: {"forces": (ns, 9, nc)}}; the peaks, the start state and the warnings of a compression go into info."""
        from feab.post import bolt_dynamics as bd
        sp_ = self.space
        bolts = {nm: {"forces": np.ascontiguousarray(self.bolts[:, i])} for i, nm in enumerate(sp_.bolt_names)}
        info["bolt_preload_N"] = {nm: float(v) if sp_.preloaded[i] else 0.0 for i, (nm, v) in enumerate(zip(sp_.bolt_names, sp_.F_V))}
        pk, warn = bd.peaks("transient", bolts, step_times, self.dm.case_names, info)
        info["bolts"] = {"components": list(bd.COMPONENTS), "units": list(bd.UNITS), "peaks": pk,
                         "start_state": "preload (static state with the preload gaps)" if sp_.preloaded.any() else "rest"}
        info["warnings"] = list(info.get("warnings", [])) + warn
        return bolts
