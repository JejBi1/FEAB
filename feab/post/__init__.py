"""Results of an analysis: fields, reactions, equilibrium check, summary."""
from __future__ import annotations

import dataclasses as dc
import json
from pathlib import Path

import numpy as np

from feab.mesh import NpzArrays
from feab.post import probes as _probes
from feab.post import bolt_dynamics as _bolts

EQUILIBRIUM_TOL = 1e-6


class EquilibriumError(RuntimeError):
    pass


class CaseError(KeyError, ValueError):
    """Unknown load case (a KeyError and, as `list.index` raised before, a ValueError)."""


class _Cases:
    """Index of a load case by its name or index; '' = the only case."""
    _WHAT = "case"

    def case(self, name: str | int) -> int:
        if isinstance(name, int):
            return name
        if name == "" and len(self.case_names) == 1:
            return 0
        try:
            return self.case_names.index(name)
        except ValueError:
            raise CaseError(f"no {self._WHAT} {name!r} (cases: {', '.join(self.case_names)})") from None


class _Saved:
    """save / load as .npz: the fields of META (file key -> field name) as JSON in the member 'meta'; a field of DICTS
    ({name: array}) as the arrays '<prefix><name>'; a field of NESTED ({name: {key: array}}: probes, bolts) by
    `probes.save_arrays` with its prefix and its key list in the meta; every other field (an array; None = not stored)
    as the array of its name."""
    META = {"info": "info"}
    DICTS: dict = {}
    NESTED: dict = {}

    @classmethod
    def _plain(cls) -> list[str]:
        return [f.name for f in dc.fields(cls) if f.name not in (*cls.META.values(), *cls.DICTS, *cls.NESTED)]

    def save(self, path: str | Path) -> None:
        arrays = {k: v for k in self._plain() if (v := getattr(self, k)) is not None}
        meta = {k: getattr(self, f) for k, f in self.META.items()}
        for name, pre in self.DICTS.items():
            arrays.update({f"{pre}{k}": v for k, v in getattr(self, name).items()})
        for name, pre in self.NESTED.items():
            a, meta[name] = _probes.save_arrays(getattr(self, name), pre)
            arrays.update(a)
        np.savez(path, **arrays, meta=np.array(json.dumps(meta)))

    @classmethod
    def load(cls, path: str | Path):
        with NpzArrays(path) as z:
            m = json.loads(str(z["meta"]))
            kw = {f: m[k] for k, f in cls.META.items()} | {k: z[k] for k in cls._plain() if k in z.files}
            kw |= {name: {k[len(pre):]: z[k] for k in z.files if k.startswith(pre)} for name, pre in cls.DICTS.items()}
            kw |= {name: _probes.load_arrays(z, m.get(name), pre) for name, pre in cls.NESTED.items()}
            return cls(**kw)


class _Modes:
    """Case names 'Mode 1' ... of the eigen results (as many as the array field _COUNT)."""
    _COUNT = "frequencies"

    @property
    def case_names(self) -> list[str]:
        return [f"Mode {i + 1}" for i in range(len(getattr(self, self._COUNT)))]


def _modal_rows(freq, rigid, effective_mass, total_mass) -> tuple[list[dict], np.ndarray]:
    """Mode rows (frequency, rigid, effective mass ratios x y z) and the total masses used as the divisor."""
    tot = np.where(total_mass > 0, total_mass, 1.0)
    return [{"mode": i + 1, "frequency_Hz": float(f), "rigid": bool(r),
             "effective_mass_ratio": {d: float(effective_mass[i, j] / tot[j]) for j, d in enumerate("xyz")}}
            for i, (f, r) in enumerate(zip(freq, rigid))], tot


@dc.dataclass
class StaticResults(_Cases, _Saved):
    case_names: list[str]
    U: np.ndarray                # (n, 3, nc)
    S: np.ndarray                # (n, 6, nc)
    vm: np.ndarray               # (n, nc)
    reactions: dict              # case -> support -> [Fx, Fy, Fz]
    equilibrium: dict            # case -> imbalance
    info: dict = dc.field(default_factory=dict)
    dT: np.ndarray | None = None  # (n, nc) temperature change of the cases (thermal strain), None without one
    # the nodes shared by several parts: the stress averaged over the elements of each part alone (one row per node and
    # part; S itself is the average over all the elements at a node, which mixes the sides of a material or temperature step)
    side_node: np.ndarray | None = dc.field(default=None, kw_only=True)     # (k,)
    side_part: np.ndarray | None = dc.field(default=None, kw_only=True)     # (k,) part index of the mesh
    side_S: np.ndarray | None = dc.field(default=None, kw_only=True)        # (k, 6, nc)
    META = {"cases": "case_names", "reactions": "reactions", "equilibrium": "equilibrium", "info": "info"}

    def with_sides(self, sides) -> "StaticResults":
        """The result with the per-part stresses `sides` = (nodes, parts, S) of `feab.kernel.recovery.part_sides` (None:
        unchanged)."""
        if sides is None:
            return self
        return dc.replace(self, side_node=np.asarray(sides[0], np.int64), side_part=np.asarray(sides[1], np.int32),
                          side_S=np.asarray(sides[2], float))

    def part_stress(self, part: int) -> np.ndarray:
        """S (n, 6, nc) as part `part` sees it: at its nodes shared with other parts the average over its own elements."""
        if self.side_node is None:
            return self.S
        rows = self.side_part == part
        out = self.S.copy()
        out[self.side_node[rows]] = self.side_S[rows]
        return out

    def summary(self) -> dict:
        out = {"cases": {}, "info": self.info}
        for k, name in enumerate(self.case_names):
            umag = np.linalg.norm(self.U[:, :, k], axis=1)
            iu, iv = int(np.argmax(umag)), int(np.argmax(self.vm[:, k]))
            out["cases"][name] = {
                "max_displacement_mm": float(umag[iu]), "at_node": iu,
                "max_von_mises_MPa": float(self.vm[iv, k]), "at_node_vm": iv,
                "reactions_N": self.reactions[name], "equilibrium": self.equilibrium[name]}
        return out


def reactions_and_balance(dm, Fint: np.ndarray, free: np.ndarray, extra_scale=None, residual=None):
    """Reaction of every support = internal minus external force on its DOFs; imbalance = residual of the free DOFs.

    `extra_scale` (nc,) = size of loads that are not in dm.F (thermal forces), so a stress-free expansion is judged on them.
    `residual` (nr, nc) = the residual of the reduced equations with constraint equations between nodes
    (`feab.kernel.constraints.System.residual`); it replaces the residual of the free DOFs.
    """
    R = Fint - dm.F
    reactions, balance = {}, {}
    scale = np.abs(dm.F).sum(axis=0) + np.abs(R[dm.fixed]).sum(axis=0) + 1e-300
    if extra_scale is not None:
        scale = scale + extra_scale
    for k, name in enumerate(dm.case_names):
        reactions[name] = support_reactions(dm, R[:, k])
        res = R[free >= 0, k] if residual is None else residual[:, k]
        balance[name] = float(np.abs(res).sum() / scale[k]) if len(res) else 0.0
    return reactions, balance


def equilibrium_tol(dm) -> float:
    """The limit of the relative imbalance of a linear solve: the analysis setting `equilibrium_tol` (when it has one and it is
    set), else EQUILIBRIUM_TOL."""
    v = ((getattr(dm, "info", None) or {}).get("settings") or {}).get("equilibrium_tol")
    try:
        v = float(v)
    except (TypeError, ValueError):
        return EQUILIBRIUM_TOL
    return v if v > 0 else EQUILIBRIUM_TOL


def imbalance_where(dm, R: np.ndarray, free: np.ndarray, top: int = 3) -> str:
    """Where the out-of-balance forces of a failed equilibrium check sit: the `top` nodes with the largest residual |R| on
    their free DOFs (R (3n,) = internal - external force of one case), with their coordinates and part, as a sentence."""
    free = np.asarray(free)[: len(R)] >= 0
    r = np.where(free, np.abs(R), 0.0).reshape(-1, 3)
    mag = np.linalg.norm(r, axis=1)
    if not len(mag) or not mag.max() > 0:
        return ""
    idx = np.argsort(-mag)[:top]
    ep = (getattr(dm, "arrays", None) or {}).get("elem_part")
    names = list(((getattr(dm, "info", None) or {}).get("mesh") or {}).get("parts") or [])
    tets = getattr(dm, "tets", None)
    rows = []
    for i in idx:
        if not mag[i] > 0:
            break
        p = ""
        if ep is not None and tets is not None and len(tets) == len(ep):
            hit = np.flatnonzero((tets == i).any(axis=1))
            if len(hit) and 0 <= int(ep[hit[0]]) < len(names):
                p = f" '{names[int(ep[hit[0]])]}'"
        rows.append(f"node {int(i) + 1}{p} at ({', '.join(f'{c:.4g}' for c in dm.nodes[i])}) {mag[i]:.3g} N")
    share = float(mag[idx].sum() / mag.sum())
    return (f"; largest residuals: {'; '.join(rows)} ({100 * share:.0f} % of the total; a few nodes = a local defect such as "
            "flat elements, check_setup mesh_degenerate)")


def support_reactions(dm, R: np.ndarray) -> dict:
    """{support: [Fx, Fy, Fz]} = the sum of the DOF forces R (3n,) over the DOFs of every support."""
    out = {}
    for lab, dofs in dm.support_dofs.items():
        r = np.zeros(3)
        np.add.at(r, dofs % 3, R[dofs])
        out[lab] = [float(x) for x in r]
    return out


@dc.dataclass
class ThermalResults(_Cases, _Saved):
    """Temperatures [degC] at the output times, heat flux [W/m^2] at the last time, heat flows [W] of the conditions."""

    case_names: list[str]
    times: np.ndarray            # (nf,) s; [0.] for a steady analysis
    T: np.ndarray                # (n, nf, nc)
    q: np.ndarray                # (n, 3, nc) at the last time
    heat: dict                   # case -> condition label -> W into the body (last time)
    balance: dict                # case -> relative heat imbalance (steady), None (transient)
    info: dict = dc.field(default_factory=dict)
    META = {"cases": "case_names", "heat": "heat", "balance": "balance", "info": "info"}
    _WHAT = "thermal case"

    def temperature(self, case: str | int = "", time: float | None = None) -> np.ndarray:
        """Nodal temperatures (n,) of a case at a time (linear between the output times; None = last)."""
        k = self.case(case)
        if time is None or len(self.times) == 1:
            return self.T[:, -1, k].copy()
        t = self.times
        if time < t[0] - 1e-12 or time > t[-1] * (1 + 1e-12) + 1e-12:
            raise ValueError(f"time {time} s is outside the computed range {t[0]}..{t[-1]} s")
        j = int(np.clip(np.searchsorted(t, time), 1, len(t) - 1))
        a = (time - t[j - 1]) / (t[j] - t[j - 1])
        return (1 - a) * self.T[:, j - 1, k] + a * self.T[:, j, k]

    def summary(self) -> dict:
        out = {"cases": {}, "info": self.info}
        for k, name in enumerate(self.case_names):
            T = self.T[:, -1, k]
            qm = np.linalg.norm(self.q[:, :, k], axis=1)
            out["cases"][name] = {"time_s": float(self.times[-1]), "min_T_C": float(T.min()), "max_T_C": float(T.max()),
                                  "at_node_max": int(np.argmax(T)), "max_heat_flux_W_m2": float(qm.max()),
                                  "heat_W": self.heat[name], "balance": self.balance[name]}
        return out


@dc.dataclass
class TransientResults(_Cases, _Saved):
    """Displacements [mm] and von Mises stress [MPa] at the output times, max |u| at every step, energy at the outputs."""

    case_names: list[str]
    times: np.ndarray            # (nf,) s
    U: np.ndarray                # (n, 3, nf, nc)
    vm: np.ndarray               # (n, nf, nc)
    step_times: np.ndarray       # (ns,) s
    umax: np.ndarray             # (ns, nc) largest nodal |u| at every step
    energy: np.ndarray           # (nf, nc) kinetic + strain - work of the loads [N mm]
    info: dict = dc.field(default_factory=dict)
    accel_g: np.ndarray | None = None   # (n, 3, nf, nc) absolute acceleration [g] (relative + base acceleration)
    probes: dict = dc.field(default_factory=dict)   # probe -> key -> history at every step (`feab.post.probes`, axis step_times)
    bolts: dict = dc.field(default_factory=dict)    # bolt -> {"forces": (ns, 8, nc)} total forces at every step (`bolt_dynamics`)
    META = {"cases": "case_names", "info": "info"}
    NESTED = {"probes": "pr", "bolts": "bo"}

    def summary(self) -> dict:
        out = {"cases": {}, "info": self.info}
        for k, name in enumerate(self.case_names):
            js = int(np.argmax(self.umax[:, k]))
            jv = np.unravel_index(int(np.argmax(self.vm[:, :, k])), self.vm[:, :, k].shape)
            out["cases"][name] = {"max_displacement_mm": float(self.umax[js, k]), "at_time_s": float(self.step_times[js]),
                                  "max_von_mises_MPa": float(self.vm[jv[0], jv[1], k]), "at_node_vm": int(jv[0]),
                                  "at_output_time_s": float(self.times[jv[1]]),
                                  "final_displacement_mm": float(self.umax[-1, k])}
            if self.accel_g is not None:
                a = np.sqrt((self.accel_g[:, :, :, k] ** 2).sum(axis=1))
                ja = np.unravel_index(int(np.argmax(a)), a.shape)
                out["cases"][name].update({"max_acceleration_g": float(a[ja]), "at_node_acceleration": int(ja[0]),
                                           "at_output_time_acceleration_s": float(self.times[ja[1]])})
        if self.probes:
            out["probes"] = _probes.summary(self.probes, "transient", self.step_times, self.case_names, self.info)
        if self.bolts:
            out["bolts"] = self.info.get("bolts", {}).get("peaks", {})
        return out

    def probe_curves(self, probe: str, quantity: str = "", case: str = "") -> dict:
        """History of a probe at every time step (compact JSON)."""
        return _probes.curves(self.probes, "transient", self.step_times, self.case_names, probe, quantity, case)

    def bolt_curves(self, bolt: str, case: str = "") -> dict:
        """Section forces of a bolt at every time step (compact JSON)."""
        return _bolts.curves("transient", self.bolts, self.step_times, self.case_names, bolt, case)



@dc.dataclass
class ModalResults(_Modes, _Saved):
    """Natural frequencies [Hz], mass-normalized mode shapes, participation factors and effective masses [t]."""

    frequencies: np.ndarray      # (k,) Hz, 0 for rigid-body modes
    eigenvalues: np.ndarray      # (k,) (rad/s)^2
    shapes: np.ndarray           # (n, 3, k), phi^T M phi = 1
    gamma: np.ndarray            # (k, 6) participation x y z rx ry rz (rotations about the origin)
    effective_mass: np.ndarray   # (k, 6) t, t mm^2
    total_mass: np.ndarray       # (6,) of the free DOFs
    rigid: np.ndarray            # (k,) bool
    info: dict = dc.field(default_factory=dict)
    T: np.ndarray | None = None  # (n,) degC: the temperature of temperature-dependent materials (None = the constants)
    rotations: np.ndarray | None = None   # (n, 3, k) rad: nodal rotations of the modes (own shell model; None = no such DOFs)
    prestress: dict = dc.field(default_factory=dict, kw_only=True)    # the state of K_G (`feab.analyses.buckling.STATE`), {} = none
    DICTS = {"prestress": "pre_"}

    def summary(self) -> dict:
        modes, tot = _modal_rows(self.frequencies, self.rigid, self.effective_mass, self.total_mass)
        cum = np.cumsum(self.effective_mass, axis=0) / tot
        return {"modes": modes, "total_mass_t": [float(x) for x in self.total_mass[:3]],
                "cumulative_effective_mass": {d: float(cum[-1, j]) for j, d in enumerate("xyz")}, "info": self.info}


@dc.dataclass
class ResponseResults(_Saved):
    """Results of a response analysis over a modal basis (harmonic, random vibration, response spectrum).

    `fields`: name -> (n, nc) nodal values (envelopes, RMS or peak values); `curves`: name -> (nf, nc) over `frequencies`.
    Units in the names: _mm, _MPa, _g. Random results are 1-sigma; the summary also gives 3-sigma explicitly.
    """

    case_names: list[str]
    frequencies: np.ndarray      # (nf,) Hz (empty for a response spectrum)
    fields: dict
    curves: dict
    info: dict = dc.field(default_factory=dict)
    moments: dict = dc.field(default_factory=dict)   # name -> (n, 4, nc) spectral moments m0 m1 m2 m4 (random vibration)
    probes: dict = dc.field(default_factory=dict)    # probe -> key -> curve (`feab.post.probes`; info["probe_kind"])
    bolts: dict = dc.field(default_factory=dict)     # bolt -> key -> section forces (`feab.post.bolt_dynamics`; info["bolt_kind"])
    META = {"cases": "case_names", "info": "info"}
    DICTS = {"fields": "f_", "curves": "c_", "moments": "m_"}
    NESTED = {"probes": "pr", "bolts": "bo"}

    def summary(self) -> dict:
        out = {"cases": {}, "info": self.info}
        for k, name in enumerate(self.case_names):
            c = {}
            for f, a in self.fields.items():
                i = int(np.argmax(a[:, k]))
                c[f] = {"max": float(a[i, k]), "at_node": i}
                if self.info.get("sigma") == 1:
                    c[f]["max_3sigma"] = 3 * float(a[i, k])
            for f, a in self.curves.items():
                j = int(np.argmax(a[:, k]))
                c[f] = {"peak": float(a[j, k]), "at_Hz": float(self.frequencies[j])}
            out["cases"][name] = c
        if self.probes:
            out["probes"] = _probes.summary(self.probes, self.info.get("probe_kind", "harmonic"), self.frequencies, self.case_names,
                                            self.info)
        if self.bolts:
            out["bolts"] = self.info.get("bolts", {}).get("peaks", {})
        return out

    def bolt_curves(self, bolt: str, case: str = "") -> dict:
        """Section forces of a bolt over frequency (harmonic: magnitude and phase; random: PSD) or their peaks (spectrum)."""
        return _bolts.curves(self.info.get("bolt_kind", "harmonic"), self.bolts, self.frequencies, self.case_names, bolt, case)

    def probe_curves(self, probe: str, quantity: str = "", case: str = "") -> dict:
        """Curves of a probe over frequency (harmonic: magnitude and phase, random: PSD) or its peak values (spectrum)."""
        return _probes.curves(self.probes, self.info.get("probe_kind", "harmonic"), self.frequencies, self.case_names, probe,
                              quantity, case)



FRAME_FORCES = ("N", "Vy", "Vz", "T", "My", "Mz")
DIAGRAM_KEYS = ("s", *FRAME_FORCES, "x", "u", "sigma")


MAX_FRAME_PAIRS = 1_000_000     # members x cases of a frame result read from a file (about 1.5 kB of Python objects each)


@dc.dataclass
class FrameResults(_Cases):
    """Frame statics: displacements of the system nodes, reactions of the held nodes, member end forces and diagrams.

    U (nj, 6, nc): ux uy uz [mm], rx ry rz [rad], global. reactions: case -> node -> [Fx Fy Fz N, Mx My Mz N mm] that the
    support gives to the node. end_forces (nm, 12, nc): local forces ON the member (start of its first element, end of its
    last). diagrams[case][member]: s [mm along the member], N Vy Vz [N], T My Mz [N mm] (My > 0 = tension at +z), x and
    u (k, 3) [mm, global], sigma [MPa] = the largest |normal stress| over the outline.
    """

    case_names: list[str]
    node_names: list[str]
    member_names: list[str]
    U: np.ndarray
    reactions: dict
    end_forces: np.ndarray
    diagrams: list
    equilibrium: dict
    info: dict = dc.field(default_factory=dict)

    def node(self, name: str, case: str | int = 0) -> np.ndarray:
        return self.U[self.node_names.index(name), :, self.case(case)]

    def member(self, name: str, case: str | int = 0) -> dict:
        return self.diagrams[self.case(case)][name]

    def summary(self) -> dict:
        out = {"cases": {}, "info": self.info}
        for k, name in enumerate(self.case_names):
            um = np.linalg.norm(self.U[:, :3, k], axis=1)
            i = int(np.argmax(um))
            members = {}
            for mn, d in self.diagrams[k].items():
                ex = {}
                for q in (*FRAME_FORCES, "sigma"):
                    j = int(np.argmax(np.abs(d[q])))
                    ex[q] = {"value": float(d[q][j]), "s_mm": float(d["s"][j])}
                ex["max_displacement_mm"] = float(np.linalg.norm(d["u"], axis=1).max())
                members[mn] = ex
            out["cases"][name] = {"max_displacement_mm": float(um[i]), "at_node": self.node_names[i],
                                  "reactions": self.reactions[name], "members": members, "equilibrium": self.equilibrium[name]}
        return out

    def save(self, path: str | Path) -> None:
        arrays = {}
        for k, dg in enumerate(self.diagrams):
            off = np.cumsum([0] + [len(dg[m]["s"]) for m in self.member_names])
            arrays[f"d{k}_off"] = off
            for key in DIAGRAM_KEYS:
                arrays[f"d{k}_{key}"] = np.concatenate([dg[m][key] for m in self.member_names])
        meta = {"cases": self.case_names, "nodes": self.node_names, "members": self.member_names, "reactions": self.reactions,
                "equilibrium": self.equilibrium, "info": self.info}
        np.savez(path, U=self.U, end_forces=self.end_forces, meta=np.array(json.dumps(meta)), **arrays)

    @classmethod
    def load(cls, path: str | Path) -> "FrameResults":
        with NpzArrays(path) as z:
            m = json.loads(str(z["meta"]))
            nm, nc = len(m["members"]), len(m["cases"])
            if z["end_forces"].shape != (nm, 12, nc) or nm * nc > MAX_FRAME_PAIRS:   # the meta of a damaged or crafted file
                raise ValueError("the members and cases of the meta do not fit the arrays")
            dgs = []
            for k in range(nc):
                off = z[f"d{k}_off"]
                cols = {key: z[f"d{k}_{key}"] for key in DIAGRAM_KEYS}
                if (off.dtype.kind not in "iu" or off.shape != (nm + 1,) or (nm and (off[0] != 0 or np.any(off[1:] < off[:-1])))
                        or any(len(v) != (off[-1] if nm else 0) for v in cols.values())):
                    raise ValueError("the diagrams do not fit their offsets")
                dgs.append({mn: {key: v[off[i]:off[i + 1]] for key, v in cols.items()} for i, mn in enumerate(m["members"])})
            return cls(m["cases"], m["nodes"], m["members"], z["U"], m["reactions"], z["end_forces"], dgs, m["equilibrium"],
                       m["info"])


@dc.dataclass
class FrameModeResults(_Modes, _Saved):
    """Natural frequencies (kind 'modal', values in Hz) or buckling load factors (kind 'buckling') of a frame.

    shapes (n, 6, k) at the nodes `xyz` of the subdivision (the system nodes `node_names` first): modal = mass-normalized
    (phi^T M phi = 1), buckling = largest translation 1. gamma, effective_mass (k, 6) and total_mass (6,) for modal only
    (free DOFs, rotations about the origin; zero for buckling)."""

    kind: str
    values: np.ndarray
    eigenvalues: np.ndarray
    xyz: np.ndarray
    node_names: list[str]
    shapes: np.ndarray
    gamma: np.ndarray
    effective_mass: np.ndarray
    total_mass: np.ndarray
    rigid: np.ndarray
    info: dict = dc.field(default_factory=dict)
    META = {"kind": "kind", "nodes": "node_names", "info": "info"}
    _COUNT = "values"

    def summary(self) -> dict:
        if self.kind == "buckling":
            return {"modes": _buckling_rows(self.values), "info": self.info}
        modes, _ = _modal_rows(self.values, self.rigid, self.effective_mass, self.total_mass)
        return {"modes": modes, "total_mass_t": [float(x) for x in self.total_mass[:3]], "info": self.info}


def _buckling_rows(values) -> list[dict]:
    return [{"mode": i + 1, "load_factor": float(v)} for i, v in enumerate(values)]


@dc.dataclass
class BucklingResults(_Modes, _Saved):
    """Linear buckling of solids: load factors (multiples of the reference load case) and buckling shapes (n, 3, k),
    scaled to the largest nodal displacement 1."""

    load_factors: np.ndarray     # (k,) ascending, > 0
    shapes: np.ndarray           # (n, 3, k)
    info: dict = dc.field(default_factory=dict)
    _COUNT = "load_factors"

    def summary(self) -> dict:
        return {"modes": _buckling_rows(self.load_factors), "base_case": self.info.get("case"), "info": self.info}


@dc.dataclass
class ModelCheckResults(_Saved):
    """Model checks (NASA-STD-5002B 4.9.3.1 and industry checks): one row per check with value, limit, status
    (pass | fail | warning | not_applicable), the standard reference and an explanation; the mass properties; the
    free-free frequencies [Hz] (rigid ones first, signed); the displacements (n, 3, 3) under 1 g in X, Y, Z (empty
    without supports)."""

    checks: list
    mass_properties: dict
    free_frequencies: np.ndarray
    U_1g: np.ndarray
    info: dict = dc.field(default_factory=dict)
    META = {"checks": "checks", "mass": "mass_properties", "info": "info"}

    @property
    def case_names(self) -> list[str]:
        return ["1 g X", "1 g Y", "1 g Z"][: self.U_1g.shape[2]]

    @property
    def passed(self) -> bool:
        return not any(c["status"] == "fail" for c in self.checks)

    def check(self, cid: str) -> dict:
        return next(c for c in self.checks if c["id"] == cid)

    def summary(self) -> dict:
        return {"passed": self.passed, "checks": self.checks, "mass_properties": self.mass_properties,
                "free_frequencies_Hz": [float(x) for x in self.free_frequencies], "info": self.info}


@dc.dataclass
class FatigueResults(_Cases, _Saved):
    """Fatigue per node. kind 'history' (stress-life over load blocks): fields damage (per block), total_damage (over the
    design blocks), life_blocks, safety (multiple of the stress for D = 1 over the design blocks), amplitude_MPa (largest
    equivalent amplitude). kind 'spectral' (random vibration over the exposure time): damage (of the chosen method),
    damage_dirlik, damage_narrow_band, life_s, safety, vm_rms_MPa (1-sigma equivalent von Mises), zero_crossing_Hz,
    peak_rate_Hz, irregularity. Critical plane (history): also plane_nx, plane_ny, plane_nz (normal of the critical
    plane). Strain-life (history): strain_amplitude (local) in place of amplitude_MPa. All (n, nc); info has the S-N
    curves (or the strain-life parameters) used, the method and the worst nodes per case."""

    kind: str
    case_names: list[str]
    fields: dict
    info: dict = dc.field(default_factory=dict)
    META = {"kind": "kind", "cases": "case_names", "info": "info"}
    DICTS = {"fields": "f_"}

    def summary(self) -> dict:
        out = {"kind": self.kind, "cases": {}, "sn_curves": self.info.get("sn_curves"), "info": self.info}
        life = "life_blocks" if self.kind == "history" else "life_s"
        for k, name in enumerate(self.case_names):
            d = np.nan_to_num(self.fields["damage"][:, k], nan=-1.0)
            i = int(np.argmax(d))
            sf = np.nan_to_num(self.fields["safety"][:, k], nan=np.inf)
            j = int(np.argmin(sf))
            c = {"max_damage": float(d[i]), "at_node": i, f"min_{life}": float(self.fields[life][i, k]),
                 "min_safety": float(sf[j]), "at_node_safety": j,
                 "worst_nodes": self.info.get("worst_nodes", {}).get(name, [])}
            if self.kind == "history":
                c["max_total_damage"] = float(np.nanmax(self.fields["total_damage"][:, k]))
            else:
                c["max_damage_narrow_band"] = float(np.nanmax(self.fields["damage_narrow_band"][:, k]))
                c["three_sigma"] = self.info.get("three_sigma", {}).get(name)
            out["cases"][name] = c
        return out
