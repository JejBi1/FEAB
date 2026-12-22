"""Natural frequencies of simple elements (Blevins type): uniform beam in bending (all classic end conditions, optional tip
mass and tip rotary inertia), uniform bar in axial vibration (optional tip mass), circular plate (clamped or simply
supported edge), rectangular simply supported plate, mass on a spring, Dunkerley combination. Units mm, N, t, s, Hz.

Beam and bar: the characteristic determinant of the exact Euler-Bernoulli (or bar) solution is solved by root search;
the mode shapes give the generalised and the effective masses for a base translation normal to the axis (bending)
or along the axis (bar).
"""
from __future__ import annotations

import math

import numpy as np

from feab.analytic.checks import NeedsFields, Row, check_item
from feab.analytic.plates import rigidity
from feab.analytic.registry import calculator
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield


def _brentq():
    """scipy.optimize.brentq, imported on first use: scipy.optimize takes seconds to import and would slow the opening
    of the calculators (the registry imports every calculator module)."""
    from scipy.optimize import brentq
    return brentq

ENDS = ("free", "pinned", "fixed", "guided")
_TRANSLATION_HELD = {"pinned", "fixed"}
_ROTATION_HELD = {"fixed", "guided"}

# Frequency parameters lambda_1 of Euler-Bernoulli beams without tip mass (Blevins, table 8-1), for the self-check
LAMBDA1 = {("free", "free"): 4.73004074, ("fixed", "fixed"): 4.73004074, ("fixed", "free"): 1.87510407,
           ("pinned", "pinned"): math.pi, ("fixed", "pinned"): 3.92660231, ("pinned", "free"): 3.92660231,
           ("fixed", "guided"): 2.36502037, ("pinned", "guided"): math.pi / 2, ("guided", "guided"): math.pi,
           ("free", "guided"): 2.36502037}


def _trap(y, x, axis=-1):
    """Trapezoidal rule along `axis` (numpy < 2 has no np.trapezoid)."""
    y = np.moveaxis(np.asarray(y, float), axis, -1)
    dx = np.diff(x)
    return np.sum(0.5 * (y[..., 1:] + y[..., :-1]) * dx, axis=-1)


# ------------------------------------------------------------------------------------------------ beam in bending

def _basis(lam: float, xi: np.ndarray, k: int) -> np.ndarray:
    """k-th derivative / lam^k of the bounded basis cos(lam xi), sin(lam xi), exp(-lam xi), exp(-lam (1 - xi)): (len(xi), 4)."""
    c, s = np.cos(lam * xi), np.sin(lam * xi)
    trig = [(c, s), (-s, c), (-c, -s), (s, -c)][k]
    e1, e2 = np.exp(-lam * xi), np.exp(-lam * (1 - xi))
    return np.stack([trig[0], trig[1], (-1) ** k * e1, e2], axis=-1)


def _beam_matrix(lam: float, left: str, right: str, r: float, j: float) -> np.ndarray:
    """4 x 4 boundary matrix; at the right end a tip mass r = M / (m L) and a rotary inertia j = J / (m L^3).
    Weak form: EI w'''(L) = -M w^2 w(L), EI w''(L) = w^2 J w'(L)."""
    b0, b1 = ([_basis(lam, np.array([x]), k)[0] for k in range(4)] for x in (0.0, 1.0))
    rows = [b0[0] if left in _TRANSLATION_HELD else b0[3], b0[1] if left in _ROTATION_HELD else b0[2],
            b1[0] if right in _TRANSLATION_HELD else b1[3] + r * lam * b1[0],
            b1[1] if right in _ROTATION_HELD else b1[2] - j * lam ** 3 * b1[1]]
    return np.array(rows)


def _beam_dets(lam: np.ndarray, left: str, right: str, r: float, j: float) -> np.ndarray:
    """The determinants of `_beam_matrix` for an array of lam (the boundary matrices as one stack)."""
    lam = np.asarray(lam, float)
    b0, b1 = ([_basis(lam[:, None], np.array([x]), k)[:, 0, :] for k in range(4)] for x in (0.0, 1.0))
    col = lam[:, None]
    rows = [b0[0] if left in _TRANSLATION_HELD else b0[3], b0[1] if left in _ROTATION_HELD else b0[2],
            b1[0] if right in _TRANSLATION_HELD else b1[3] + r * col * b1[0],
            b1[1] if right in _ROTATION_HELD else b1[2] - j * col ** 3 * b1[1]]
    return np.linalg.det(np.stack(rows, axis=1))


def _roots(fn, n: int, start: float, step: float, stop: float, vec=None, chunk: int = 512) -> list[float]:
    """The first n sign changes of fn on the grid start, start + step, ... (x_{i+1} = x_i + step, as repeated addition)
    below `stop`, each refined by brentq on its grid interval. The grid is scanned `chunk` points at a time, with `vec`
    (the same function for an array of x) when it is given, else with fn point by point."""
    out: list[float] = []
    x0, f0 = start, fn(start)
    eps = 4 * np.finfo(float).eps
    while len(out) < n and x0 < stop:
        x = np.cumsum(np.concatenate(([x0], np.full(chunk, step))))     # sequential sums: the grid of the scalar loop
        with np.errstate(all="ignore"):
            f = np.asarray(vec(x[1:]), float) if vec is not None else np.array([fn(float(v)) for v in x[1:]])
            f = np.concatenate(([f0], f))
            live = x[:-1] < stop
            hit = live & ((f[:-1] == 0.0) | (f[:-1] * f[1:] < 0))
        for i in np.nonzero(hit)[0]:
            if f[i] == 0.0:
                out.append(float(x[i]))
            else:
                out.append(_brentq()(fn, float(x[i]), float(x[i + 1]), xtol=1e-14, rtol=eps, maxiter=200))
            if len(out) >= n:
                return out
        x0, f0 = float(x[-1]), float(f[-1])
    return out


def beam_bending(n: int, left: str, right: str, r: float = 0.0, j: float = 0.0, npts: int = 4001) -> dict:
    """Frequency parameters lambda_i (omega = lambda^2 / L^2 sqrt(EI / m)) of the first n elastic modes and their shapes on a
    grid xi (normalised to max |w| = 1); rigid-body modes (lambda = 0) are not listed."""
    if right not in ("free", "guided") and r:
        raise ValueError("a tip mass needs a right end free in translation (free or guided)")
    if right not in ("free", "pinned") and j:
        raise ValueError("a tip rotary inertia needs a right end free in rotation (free or pinned)")
    det = lambda lam: float(np.linalg.det(_beam_matrix(lam, left, right, r, j)))   # noqa: E731
    # a heavy tip mass or inertia pulls the first modes far below 0.05: start the scan below Dunkerley's lower bound
    # lambda^4 >= 1 / (r / 3 + j + 0.2) (tip flexibilities of a cantilever 1/3 and 1; the roots come from the determinant)
    start = min(0.05, 0.8 * (1.0 / (r / 3.0 + j + 0.2)) ** 0.25)
    lams = _roots(det, n, start, min(0.01, start), 60.0 + 4.0 * n, vec=lambda x: _beam_dets(x, left, right, r, j))
    xi = np.linspace(0.0, 1.0, npts)
    shapes, w1_end, smallest = [], [], []
    for lam in lams:
        A = _beam_matrix(lam, left, right, r, j)
        _, sv, vt = np.linalg.svd(A)
        c = vt[-1]
        w = _basis(lam, xi, 0) @ c
        d1 = lam * (_basis(lam, np.array([1.0]), 1)[0] @ c)          # dw/dxi at the right end
        s = w[np.argmax(np.abs(w))]
        shapes.append(w / s)
        w1_end.append(d1 / s)
        smallest.append(sv[-1] / sv[0])
    return {"lam": np.array(lams), "xi": xi, "w": np.array(shapes).reshape(len(lams), npts), "w1_end": np.array(w1_end),
            "sv_ratio": np.array(smallest)}


def bar_axial(n: int, left: str, right: str, r: float = 0.0, npts: int = 4001) -> dict:
    """Axial modes u = A cos(beta xi) + B sin(beta xi) (omega = beta / L sqrt(EA / m)); ends fixed | free, tip mass at the
    right end: EA u'(L) = M omega^2 u(L) -> u'(1) / beta = r beta u(1)."""
    for e in (left, right):
        if e not in ("fixed", "free"):
            raise ValueError("axial vibration: ends 'fixed' or 'free'")
    if r and right != "free":
        raise ValueError("a tip mass needs a free right end")

    def mat(b):
        c, s = math.cos(b), math.sin(b)
        r0 = [1.0, 0.0] if left == "fixed" else [0.0, 1.0]
        r1 = [c, s] if right == "fixed" else [-s - r * b * c, c - r * b * s]
        return np.array([r0, r1])

    def dets(b):
        c, s = np.cos(b), np.sin(b)
        r0 = np.broadcast_to([1.0, 0.0] if left == "fixed" else [0.0, 1.0], (len(b), 2))
        r1 = np.stack([c, s], axis=1) if right == "fixed" else np.stack([-s - r * b * c, c - r * b * s], axis=1)
        return np.linalg.det(np.stack([r0, r1], axis=1))
    lams = _roots(lambda b: float(np.linalg.det(mat(b))), n, min(0.01, 0.5 / math.sqrt(r + 0.5)), 0.01, 10.0 + 4.0 * n,
                  vec=dets)                                        # beta_1 -> 1 / sqrt(r + 1/3) with a heavy tip mass
    xi = np.linspace(0.0, 1.0, npts)
    shapes = []
    for b in lams:
        c = np.linalg.svd(mat(b))[2][-1]
        u = c[0] * np.cos(b * xi) + c[1] * np.sin(b * xi)
        shapes.append(u / u[np.argmax(np.abs(u))])
    return {"lam": np.array(lams), "xi": xi, "w": np.array(shapes).reshape(len(lams), npts)}


def _modal_masses(xi, w, mL, M_tip, J_tip=0.0, w1_end=None, L=1.0):
    """Generalised mass m_i and translational effective mass Gamma_i^2 / m_i of mode shapes w (k, npts) on xi."""
    gen = mL * _trap(w * w, xi, axis=1) + M_tip * w[:, -1] ** 2
    if J_tip and w1_end is not None:
        gen = gen + J_tip * (np.asarray(w1_end) / L) ** 2
    gam = mL * _trap(w, xi, axis=1) + M_tip * w[:, -1]
    return gen, gam * gam / gen, gam


# ------------------------------------------------------------------------------------------------ plates

def circular_plate(n_modes: int, edge: str, nu: float, max_n: int = 400) -> list[dict]:
    """lambda^2 of a circular plate (omega = lambda^2 / a^2 sqrt(D / (rho t))): clamped J_n I_{n+1} + I_n J_{n+1} = 0,
    simply supported J_{n+1}/J_n + I_{n+1}/I_n = 2 lambda / (1 - nu) (Leissa, NASA SP-160, eq. 2.8, 2.15).
    Returns [{n nodal diameters, s nodal circles, lam}] sorted, each n >= 1 mode once (a degenerate pair). The families
    n = 0, 1, 2 ... are added until the lowest root of the next family is above the last listed mode (the lowest root
    rises with n), so the listed modes are the lowest ones; max_n limits the families (max_n = 0: axisymmetric only)."""
    from scipy.special import iv, jv               # scipy imported on use: the calculators open faster
    out = []
    for n in range(max_n + 1):
        if len(out) >= n_modes:
            lam_last = sorted(d["lam"] for d in out)[n_modes - 1]
        else:
            lam_last = None
        def f(x, n=n):
            ratio = iv(n + 1, x) / iv(n, x)
            if edge == "clamped":
                return jv(n, x) * ratio + jv(n + 1, x)
            return jv(n + 1, x) + jv(n, x) * ratio - 2.0 * x / (1.0 - nu) * jv(n, x)
        stop = (lam_last + 0.02) if lam_last is not None else 40.0 + 4 * n_modes + 2.0 * n
        roots = _roots(f, n_modes, 0.5, 0.01, stop, vec=f)
        if lam_last is not None and (not roots or roots[0] > lam_last):
            break
        for s, lam in enumerate(roots):
            out.append({"n": n, "s": s, "lam": lam})
    out.sort(key=lambda d: d["lam"])
    return out[:n_modes]


def circular_plate_mass(lam: float, nu: float) -> tuple[float, float]:
    """(generalised mass, effective mass) / (rho t pi a^2) of an axisymmetric mode W = J0(lam r) - J0(lam)/I0(lam) I0(lam r)."""
    from scipy.special import i0, j0
    rho = np.linspace(0.0, 1.0, 20001)
    W = j0(lam * rho) - j0(lam) / i0(lam) * i0(lam * rho)
    W = W / W[np.argmax(np.abs(W))]
    gen = 2.0 * _trap(W * W * rho, rho)
    gam = 2.0 * _trap(W * rho, rho)
    return gen, gam * gam / gen


def _moment_residual(lam: float, n: int, nu: float) -> float:
    """|M_r(a)| relative to |W''(a)| for W = J_n(lam r) + C I_n(lam r) with W(a) = 0 (direct check of the edge moment)."""
    from scipy.special import iv, ivp, jv, jvp
    C = -jv(n, lam) / iv(n, lam)
    W1 = lam * (jvp(n, lam, 1) + C * ivp(n, lam, 1))
    W2 = lam * lam * (jvp(n, lam, 2) + C * ivp(n, lam, 2))
    return abs(W2 + nu * W1) / abs(W2)          # M_r ~ W'' + nu (W'/r - n^2 W / r^2), W(a) = 0


def rect_plate_ss(n_modes: int, a: float, b: float) -> list[dict]:
    """omega_mn = pi^2 ((m/a)^2 + (n/b)^2) sqrt(D / (rho t)); effective mass 64 / (m^2 n^2 pi^4) of the total for odd m, n."""
    K = n_modes + 4
    modes = [{"m": m, "n": n, "c": math.pi ** 2 * ((m / a) ** 2 + (n / b) ** 2),
              "eff": 64.0 / (m * m * n * n * math.pi ** 4) if (m % 2 and n % 2) else 0.0}
             for m in range(1, K + 1) for n in range(1, K + 1)]
    modes.sort(key=lambda d: d["c"])
    return modes[:n_modes]


# ------------------------------------------------------------------------------------------------ calculator

UNITS = {"f": "Hz", "f_*": "Hz", "lambda": "-", "effective_mass": "t", "effective_mass_fraction": "-", "generalised_mass": "t",
         "total_mass": "t", "MS": "-", "f_dunkerley": "Hz", "f_rayleigh": "Hz", "k": "N/mm"}


@calculator("natural_frequency", "Natural frequencies (beam, bar, plate, spring-mass, Dunkerley)")
class NaturalFrequencyCalc(NeedsFields):
    """Natural frequencies f1..fn of simple elements by closed or exact formulas (Blevins), effective masses where they are
    defined, and a check of the first frequency against a required minimum (e.g. a launcher requirement)."""
    model: str = sfield(choices=("beam", "bar", "circular_plate", "rect_plate", "spring_mass", "dunkerley"),
                        help="beam = bending; bar = axial vibration")
    modes: int = sfield(3, min=1, max=50)
    E: float | None = sfield(None, unit="MPa", min=0.0)
    nu: float = sfield(0.3, min=0.0, max=0.5)
    density: float | None = sfield(None, unit="t/mm^3", min=0.0, help="with A (beam, bar) or t (plates)")
    L: float | None = sfield(None, unit="mm", min=0.0, help="beam / bar length")
    I: float | None = sfield(None, unit="mm^4", min=0.0, help="beam second moment of area in the plane of vibration")
    A: float | None = sfield(None, unit="mm^2", min=0.0, help="cross-section area (mass and slenderness)")
    mass_per_length: float | None = sfield(None, unit="t/mm", min=0.0, help="or density x A")
    left: str = sfield("fixed", choices=ENDS)
    right: str = sfield("free", choices=ENDS)
    tip_mass: float = sfield(0.0, unit="t", min=0.0, help="point mass at the right end")
    tip_inertia: float = sfield(0.0, unit="t mm^2", min=0.0, help="rotary inertia at the right end (beam)")
    radius: float | None = sfield(None, unit="mm", min=0.0, help="circular plate radius")
    a: float | None = sfield(None, unit="mm", min=0.0, help="rectangular plate side")
    b: float | None = sfield(None, unit="mm", min=0.0, help="rectangular plate side")
    t: float | None = sfield(None, unit="mm", min=0.0, help="plate thickness")
    edge: str = sfield("clamped", choices=("clamped", "simply_supported"), help="circular plate edge")
    k: float | None = sfield(None, unit="N/mm", min=0.0, help="spring stiffness")
    mass: float | None = sfield(None, unit="t", min=0.0, help="mass on the spring")
    frequencies: list[float] = sfield(default_factory=list, unit="Hz", help="Dunkerley: frequencies of the partial systems")
    f_required: float | None = sfield(None, unit="Hz", min=0.0, help="required minimum first frequency")
    _VARIANT = "model"

    def _m(self) -> float:
        if self.mass_per_length is not None:
            return self.mass_per_length
        if self.density is None or self.A is None:
            raise SchemaError(f"{self.model}: give mass_per_length or density and A")
        return self.density * self.A

    def run(self) -> dict:
        try:
            out = getattr(self, "_" + self.model)()
        except ValueError as e:
            raise SchemaError(str(e)) from None
        res, method, validity, warns, items = out
        f = res["f"]
        rows = []
        if self.f_required is not None and f:
            res["MS"] = f[0] / self.f_required - 1.0
            rows.append(Row("frequency", "f_required <= f1", self.f_required, f[0], "Hz"))
        if not f:
            warns.append("no elastic mode found")
        return {"results": res, "units": UNITS, "method": method, "validity": validity, "warnings": warns, "checks": rows,
                "self_check": items}

    # -------------------------------------------------------------------------------------------- models
    def _beam(self):
        self._need("E", "I", "L")
        m, L, EI = self._m(), self.L, self.E * self.I
        r, j = self.tip_mass / (m * L), self.tip_inertia / (m * L ** 3)
        d = beam_bending(self.modes, self.left, self.right, r, j)
        lam = d["lam"]
        f = (lam ** 2 / (2 * math.pi * L ** 2) * math.sqrt(EI / m)).tolist()
        res = self._line_res(d, f, m * L, self.tip_inertia, L)
        items = [check_item("max singular value ratio of the boundary matrix at the roots", float(d["sv_ratio"].max(initial=0)), 1e-8)]
        if len(lam) > 1:
            W = d["w"]
            Mx = (m * L * _trap(W[:, None, :] * W[None, :, :], d["xi"], axis=2) + self.tip_mass * np.outer(W[:, -1], W[:, -1])
                  + self.tip_inertia / L ** 2 * np.outer(d["w1_end"], d["w1_end"]))
            off = np.abs(Mx - np.diag(np.diag(Mx))).max() / np.diag(Mx).max()
            items.append(check_item("mass orthogonality of the modes max |m_ij| / max m_ii", float(off), 1e-5))
        key = (self.left, self.right)
        ref = LAMBDA1.get(key) or LAMBDA1.get(key[::-1])
        if ref and not (self.tip_mass or self.tip_inertia) and len(lam):
            items.append(check_item("lambda_1 / Blevins table value - 1", lam[0] / ref - 1, 1e-8))
        if self.left == "fixed" and self.right == "free" and self.tip_mass and not self.tip_inertia and len(lam):
            k_st = 3 * EI / L ** 3
            f_ray = math.sqrt(k_st / (self.tip_mass + 33 / 140 * m * L)) / (2 * math.pi)
            f_dk = 1 / math.sqrt((2 * math.pi * L ** 2 / (1.87510407 ** 2 * math.sqrt(EI / m))) ** 2
                                 + (2 * math.pi / math.sqrt(k_st / self.tip_mass)) ** 2)
            res["f_rayleigh"], res["f_dunkerley"] = f_ray, f_dk
            items.append(check_item("f1 / f_Rayleigh - 1 <= 0 (Rayleigh is an upper bound)", f[0] / f_ray - 1, 1e-9, signed=True))
            items.append(check_item("f_Dunkerley / f1 - 1 <= 0 (Dunkerley is a lower bound)", f_dk / f[0] - 1, 1e-9, signed=True))
        warns = []
        if self.A is not None and self.L / math.sqrt(self.I / self.A) < 20:
            warns.append("L / i < 20: shear deformation and rotary inertia are not negligible (Euler-Bernoulli overestimates f)")
        if self.left == "free" and self.right in ("free", "guided") or self.left == "guided" and self.right in ("free", "guided") \
                or self.left == "pinned" and self.right == "free":
            warns.append("the system has rigid-body modes (frequency 0); only the elastic modes are listed")
        method = ["Euler-Bernoulli beam: w = A cos + B sin + C e^-lam xi + D e^-lam(1-xi); det of the 4 x 4 boundary matrix = 0",
                  "f_i = lam_i^2 / (2 pi L^2) sqrt(E I / m); tip mass EI w''' = -M omega^2 w, tip inertia EI w'' = J omega^2 w'",
                  "effective mass (base translation normal to the axis) = (int m w dx + M w(L))^2 / generalised mass"]
        return res, method, {"theory": "Euler-Bernoulli beam, uniform, no shear deformation, no rotary inertia of the beam"}, warns, items

    def _bar(self):
        self._need("E", "L")
        m, L = self._m(), self.L
        if self.A is None:
            raise SchemaError("bar: give A (the axial stiffness E A)")
        EA = self.E * self.A
        r = self.tip_mass / (m * L)
        d = bar_axial(self.modes, self.left, self.right, r)
        lam = d["lam"]
        f = (lam / (2 * math.pi * L) * math.sqrt(EA / m)).tolist()
        res = self._line_res(d, f, m * L)
        items = []
        if len(lam):
            if self.left != self.right and not self.tip_mass:
                items.append(check_item("beta_1 / (pi/2) - 1 (fixed-free)", lam[0] / (math.pi / 2) - 1, 1e-10))
            elif self.left == self.right == "fixed" or (self.left == self.right == "free"):
                items.append(check_item("beta_1 / pi - 1", lam[0] / math.pi - 1, 1e-10))
            if self.tip_mass and self.left == "fixed":
                items.append(check_item("beta tan(beta) - m L / M (fixed-free with tip mass)",
                                        lam[0] * math.tan(lam[0]) * r - 1, 1e-9))
                f_sp = math.sqrt(EA / L / (self.tip_mass + m * L / 3)) / (2 * math.pi)
                res["f_rayleigh"] = f_sp
                items.append(check_item("f1 / f_Rayleigh - 1 <= 0 (spring EA/L with M + mL/3)", f[0] / f_sp - 1, 1e-9, signed=True))
        method = ["bar: u = A cos(beta xi) + B sin(beta xi); f_i = beta_i / (2 pi L) sqrt(E A / m); tip mass EA u'(L) = M omega^2 u(L)"]
        return res, method, {"theory": "uniform bar, axial vibration, no lateral inertia (Rayleigh-Love) correction"}, [], items

    def _circular_plate(self):
        self._need("E", "radius", "t", "density")
        a, t = self.radius, self.t
        D, mt = rigidity(self.E, t, self.nu), self.density * t
        modes = circular_plate(self.modes, self.edge, self.nu)
        total = mt * math.pi * a * a
        f, gens, effs = [], [], []
        for md in modes:
            f.append(md["lam"] ** 2 / (2 * math.pi * a * a) * math.sqrt(D / mt))
            if md["n"] == 0:
                g, e = circular_plate_mass(md["lam"], self.nu)
                gens.append(g * total)
                effs.append(e * total)
            else:
                gens.append(None)
                effs.append(0.0)
        res = {"f": f, "lambda": [md["lam"] ** 2 for md in modes], "nodal_diameters": [md["n"] for md in modes],
               "nodal_circles": [md["s"] for md in modes], "generalised_mass": gens, "effective_mass": effs,
               "effective_mass_fraction": [e / total for e in effs], "total_mass": total}
        items = [check_item("sum of the effective masses / total mass - 1 <= 0", sum(effs) / total - 1, 1e-9, signed=True)]
        if self.edge == "clamped":
            items.append(check_item("lambda^2 (0,0) / 10.2158 - 1 (Leissa table 2.1)", modes[0]["lam"] ** 2 / 10.2158 - 1, 1e-5))
        else:
            items.append(check_item("max radial moment residual |M_r(a)| / |W''(a)| of the modes (simply supported edge)",
                                    max(_moment_residual(md["lam"], md["n"], self.nu) for md in modes), 1e-9))
        method = ["f = lambda^2 / (2 pi a^2) sqrt(D / (rho t)), D = E t^3 / (12 (1 - nu^2))",
                  "clamped: J_n(l) I_n+1(l) + I_n(l) J_n+1(l) = 0; simply supported: J_n+1/J_n + I_n+1/I_n = 2 l / (1 - nu)",
                  "modes with n >= 1 nodal diameters are double (two orthogonal shapes); only n = 0 has effective mass"]
        return res, method, {"theory": "Kirchhoff plate, uniform, thin (t << a)"}, self._thin(t, a), items

    def _rect_plate(self):
        self._need("E", "a", "b", "t", "density")
        a, b, t = self.a, self.b, self.t
        D, mt = rigidity(self.E, t, self.nu), self.density * t
        modes = rect_plate_ss(self.modes, a, b)
        total = mt * a * b
        f = [md["c"] / (2 * math.pi) * math.sqrt(D / mt) for md in modes]
        effs = [md["eff"] * total for md in modes]
        res = {"f": f, "m": [md["m"] for md in modes], "n": [md["n"] for md in modes], "generalised_mass": [total / 4] * len(modes),
               "effective_mass": effs, "effective_mass_fraction": [md["eff"] for md in modes], "total_mass": total}
        all_eff = sum(64.0 / (m * m * n * n * math.pi ** 4) for m in range(1, 400, 2) for n in range(1, 400, 2))
        items = [check_item("sum over all odd m, n of 64 / (m^2 n^2 pi^4) - 1 (completeness)", all_eff - 1, 1e-2)]
        method = ["simply supported: f_mn = pi / 2 ((m/a)^2 + (n/b)^2) sqrt(D / (rho t)); w = sin(m pi x/a) sin(n pi y/b)",
                  "effective mass (base translation normal to the plate) = 64 / (m^2 n^2 pi^4) rho t a b for odd m, n"]
        return res, method, {"theory": "Kirchhoff plate, simply supported on all edges"}, self._thin(t, min(a, b)), items

    def _spring_mass(self):
        self._need("k", "mass")
        f = math.sqrt(self.k / self.mass) / (2 * math.pi)
        res = {"f": [f], "effective_mass": [self.mass], "effective_mass_fraction": [1.0], "total_mass": self.mass, "k": self.k}
        items = [check_item("(2 pi f)^2 m / k - 1", (2 * math.pi * f) ** 2 * self.mass / self.k - 1, 1e-12)]
        return res, ["f = sqrt(k / m) / (2 pi)"], {"theory": "single degree of freedom, massless spring"}, [], items

    def _dunkerley(self):
        fs = [x for x in self.frequencies if x > 0]
        if not fs:
            raise SchemaError("dunkerley: give positive frequencies")
        f = 1.0 / math.sqrt(sum(1.0 / x ** 2 for x in fs))
        res = {"f": [f], "f_dunkerley": f}
        items = [check_item("f_D / min(f_i) - 1 <= 0", f / min(fs) - 1, 1e-12, signed=True)]
        return res, ["1 / f^2 = sum 1 / f_i^2 (Dunkerley): a lower bound of the exact first frequency"], \
            {"theory": "Dunkerley: the partial systems share one structure; the result is a lower bound of f1"}, [], items

    def _line_res(self, d, f, mL, J_tip=0.0, L=1.0):
        """Results of a beam or bar: frequencies, parameters and the masses of the mode shapes with the tip mass."""
        gen, eff, _ = _modal_masses(d["xi"], d["w"], mL, self.tip_mass, J_tip, d.get("w1_end"), L)
        total = mL + self.tip_mass
        return {"f": f, "lambda": d["lam"].tolist(), "generalised_mass": gen.tolist(), "effective_mass": eff.tolist(),
                "effective_mass_fraction": (eff / total).tolist(), "total_mass": total}

    @staticmethod
    def _thin(t, span):
        return [f"t / span = {t / span:.3g} > 0.1: thick plate, Kirchhoff theory overestimates f"] if t / span > 0.1 else []
