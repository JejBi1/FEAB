"""Saint-Venant torsion of sections: solid circle, tube, ellipse, rectangle (series), thin-walled open sections (strips) and
thin-walled closed single- and multi-cell sections (Bredt-Batho). Torsion constant I_t, torsion modulus W_t, maximum
shear stress and its location, twist rate and angle, shear flows. Units mm, N, MPa, rad.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from feab.analytic.checks import NeedsFields, check_item
from feab.analytic.registry import calculator
from feab.analytic.shapes import rect_series, strip_J
from feab.model.schema import SchemaError
from feab.model.schema import field as sfield


def roark_rect_J(a: float, b: float) -> float:
    """Roark (table 10.7, case 4) approximation with half sides A >= B: K = A B^3 [16/3 - 3.36 B/A (1 - B^4 / (12 A^4))]."""
    A, B = a / 2, b / 2
    return A * B ** 3 * (16 / 3 - 3.36 * B / A * (1 - B ** 4 / (12 * A ** 4)))


def multicell(areas: list[float], walls: list) -> dict:
    """Bredt-Batho for cells 1..n: wall (length s, thickness t, cell left, cell right; 0 = outside). Unit twist rate
    G theta = 1: for each cell sum over its walls (q_i - q_j) s / t = 2 A_i; T = sum 2 A_i q_i; I_t = T / (G theta)."""
    n = len(areas)
    K = np.zeros((n, n))
    for w in walls:
        f = w.length / w.t
        for i, j in ((w.left, w.right), (w.right, w.left)):
            if i > 0:
                K[i - 1, i - 1] += f
                if j > 0:
                    K[i - 1, j - 1] -= f
    rhs = 2.0 * np.asarray(areas, float)
    q = np.linalg.solve(K, rhs)                  # shear flows for G theta = 1
    J = float(rhs @ q)
    res = float(np.abs(K @ q - rhs).max() / rhs.max())
    return {"q_unit": q, "J": J, "compat_residual": res}


@dataclass
class Wall:
    length: float = sfield(unit="mm", min=0.0, help="length of the wall mid-line")
    t: float = sfield(unit="mm", min=0.0)
    left: int = sfield(1, min=0, help="cell on one side (1..n)")
    right: int = sfield(0, min=0, help="cell on the other side (0 = outside)")


@dataclass
class Strip:
    length: float = sfield(unit="mm", min=0.0)
    t: float = sfield(unit="mm", min=0.0)
    free_ends: int = sfield(0, min=0, max=2, help="free ends of the strip (end correction); 0 = plain L t^3 / 3")


UNITS = {"J": "mm^4", "J_strips": "mm^4", "W_t": "mm^3", "tau_max": "MPa", "tau_strips": "MPa", "tau_walls": "MPa", "theta": "rad/mm", "phi": "rad", "phi_deg": "deg", "q": "N/mm",
         "Ip": "mm^4", "J_bredt_thin": "mm^4", "terms": "-"}


@calculator("torsion_section", "Torsion of sections (Saint-Venant, Bredt-Batho)")
class TorsionCalc(NeedsFields):
    """Torsion constant I_t, torsion modulus W_t, maximum shear stress and its location, twist and shear flows of a circle,
    tube, ellipse, solid rectangle (series), thin-walled open section (strips) or thin-walled closed single / multi-cell
    section (Bredt-Batho)."""
    shape: str = sfield(choices=("circle", "tube", "ellipse", "rectangle", "open", "closed"))
    T: float = sfield(0.0, unit="N mm", help="torque")
    G: float | None = sfield(None, unit="MPa", min=0.0, help="shear modulus (for the twist)")
    length: float | None = sfield(None, unit="mm", min=0.0, help="member length (for the twist angle)")
    d: float | None = sfield(None, unit="mm", min=0.0, help="circle diameter")
    D: float | None = sfield(None, unit="mm", min=0.0, help="tube outer diameter")
    wall: float | None = sfield(None, unit="mm", min=0.0, help="tube wall thickness")
    a: float | None = sfield(None, unit="mm", min=0.0, help="ellipse / rectangle: one side or semi-axis")
    b: float | None = sfield(None, unit="mm", min=0.0, help="ellipse / rectangle: the other side or semi-axis")
    terms: int = sfield(200, min=1, max=100000, help="rectangle: odd terms of the series")
    strips: list[Strip] = sfield(default_factory=list, help="open section: rectangular strips")
    cells: list[float] = sfield(default_factory=list, unit="mm^2", help="closed section: area enclosed by the mid-line of each cell")
    walls: list[Wall] = sfield(default_factory=list, help="closed section: walls between the cells / outside")
    _VARIANT = "shape"

    def run(self) -> dict:
        res, method, validity, warns, items = getattr(self, "_" + self.shape)()
        J = res["J"]
        if self.G is not None and J > 0:
            res["theta"] = self.T / (self.G * J)
            if self.length is not None:
                res["phi"] = res["theta"] * self.length
                res["phi_deg"] = math.degrees(res["phi"])
        return {"results": res, "units": UNITS, "method": method, "validity": validity, "warnings": warns, "self_check": items}

    def _circle(self):
        self._need("d")
        d = self.d
        J = math.pi * d ** 4 / 32
        Wt = math.pi * d ** 3 / 16
        Ip = 2 * (math.pi * d ** 4 / 64)              # Iy + Iz
        res = {"J": J, "W_t": Wt, "Ip": Ip, "tau_max": self.T / Wt, "location": "outer surface"}
        items = [check_item("J / (Iy + Iz) - 1 (circle: I_t = polar moment)", J / Ip - 1, 1e-14)]
        return res, ["I_t = pi d^4 / 32, W_t = pi d^3 / 16"], {"theory": "Saint-Venant (exact)"}, [], items

    def _tube(self):
        self._need("D", "wall")
        Do, t = self.D, self.wall
        if t * 2 >= Do:
            raise SchemaError("tube: wall must be smaller than D / 2")
        di = Do - 2 * t
        J = math.pi * (Do ** 4 - di ** 4) / 32
        Wt = J / (Do / 2)
        rm = (Do - t) / 2
        Jb = 2 * math.pi * rm ** 3 * t                 # Bredt: 4 A^2 / (int ds / t), A = pi rm^2
        res = {"J": J, "W_t": Wt, "Ip": J, "tau_max": self.T / Wt, "location": "outer surface", "J_bredt_thin": Jb,
               "q": self.T / (2 * math.pi * rm * rm)}
        items = [check_item("J / (pi/32 (D^4 - d^4)) - 1", J / (math.pi / 32 * (Do ** 4 - di ** 4)) - 1, 1e-14),
                 check_item("J_Bredt / J - 1 / (1 + (t / 2 r_m)^2) (thin-wall limit identity)",
                            Jb / J - 1 / (1 + (t / (2 * rm)) ** 2), 1e-12)]
        warns = [] if t / Do < 0.1 else ["thick tube: the exact formula is used; the Bredt value is for comparison only"]
        return res, ["exact: I_t = pi (D^4 - d^4) / 32, W_t = I_t / (D/2)", "Bredt thin wall: I_t = 2 pi r_m^3 t, q = T / (2 pi r_m^2)"], \
            {"theory": "Saint-Venant (exact for a circular tube)"}, warns, items

    def _ellipse(self):
        self._need("a", "b")
        a, b = max(self.a, self.b), min(self.a, self.b)
        J = math.pi * a ** 3 * b ** 3 / (a * a + b * b)
        Wt = math.pi * a * b * b / 2
        Ip = math.pi * a * b * (a * a + b * b) / 4
        res = {"J": J, "W_t": Wt, "Ip": Ip, "tau_max": self.T / Wt, "location": "ends of the minor axis"}
        items = [check_item("J / Ip - 1 <= 0 (I_t <= polar moment, equality for a circle)", J / Ip - 1, 1e-14, signed=True)]
        return res, ["I_t = pi a^3 b^3 / (a^2 + b^2), tau_max = 2 T / (pi a b^2) at the ends of the minor axis (a, b semi-axes)"], \
            {"theory": "Saint-Venant (exact)"}, [], items

    def _rectangle(self):
        self._need("a", "b")
        a, b = max(self.a, self.b), min(self.a, self.b)
        J, k = rect_series(a, b, self.terms)
        J2, k2 = rect_series(a, b, 2 * self.terms)
        Wt = 1 / k
        Ip = a * b * (a * a + b * b) / 12
        res = {"J": J, "W_t": Wt, "Ip": Ip, "tau_max": self.T * k, "location": "middle of the long sides",
               "beta": J / (a * b ** 3), "alpha": Wt / (a * b * b), "terms": self.terms}
        items = [check_item("series convergence |J(n) / J(2n) - 1|", J / J2 - 1, 1e-9),
                 check_item("series convergence |W_t(n) / W_t(2n) - 1|", k2 / k - 1, 1e-8),
                 check_item("J / Ip - 1 <= 0 (I_t <= polar moment)", J / Ip - 1, 0.0, signed=True),
                 check_item("J / Roark approximation - 1", J / roark_rect_J(a, b) - 1, 5e-3)]
        return res, ["Saint-Venant series: I_t = a b^3 / 3 [1 - 192 b / (pi^5 a) sum tanh(n pi a / 2b) / n^5], n odd",
                     "tau_max = T b / I_t [1 - 8 / pi^2 sum 1 / (n^2 cosh(n pi a / 2b))] at the middle of the long sides"], \
            {"theory": "Saint-Venant (exact series)", "a": "longer side", "b": "shorter side"}, [], items

    def _open(self):
        if not self.strips:
            raise SchemaError("open: give strips")
        Js = [strip_J(s.length, s.t, s.free_ends) for s in self.strips]
        J = sum(Js)
        i = int(np.argmax([s.t for s in self.strips]))
        tmax = self.strips[i].t
        Wt = J / tmax
        res = {"J": J, "J_strips": Js, "W_t": Wt, "tau_max": self.T / Wt, "location": f"surface of strip {i} (thickest)",
               "tau_strips": [self.T * s.t / J for s in self.strips]}
        items = [check_item("J / sum L t^3 / 3 - 1 <= 0 (end corrections only reduce)",
                            J / sum(s.length * s.t ** 3 / 3 for s in self.strips) - 1, 1e-14, signed=True),
                 check_item("tau_max I_t / (T t_max) - 1", (res["tau_max"] * J / (self.T * tmax) - 1) if self.T else 0.0, 1e-14)]
        warns = []
        if any(s.length < 10 * s.t for s in self.strips):
            warns.append("a strip with L < 10 t: the thin-wall formula is approximate")
        warns.append("stress peaks at re-entrant corners and junctions are not included (fillet radius)")
        return res, ["I_t = sum L t^3 / 3 (optional end correction, Roark table 10.7)", "tau = T t / I_t, maximum in the thickest strip"], \
            {"theory": "thin-walled open section; warping restraint not included (free warping)"}, warns, items

    def _closed(self):
        if not self.cells or not self.walls:
            raise SchemaError("closed: give cells and walls")
        n = len(self.cells)
        for k, w in enumerate(self.walls):
            if w.left > n or w.right > n or w.left == w.right:
                raise SchemaError(f"walls[{k}]: cells must lie in 0..{n} and differ")
        counts = [0] * (n + 1)
        for w in self.walls:
            counts[w.left] += 1
            counts[w.right] += 1
        if any(c == 0 for c in counts[1:]):
            raise SchemaError("closed: every cell needs walls")
        try:
            m = multicell(self.cells, self.walls)
        except np.linalg.LinAlgError:
            raise SchemaError("closed: the cell walls do not close any cell to the outside") from None
        J = m["J"]
        q = m["q_unit"] * self.T / J if J else m["q_unit"] * 0
        qa = np.concatenate([[0.0], q])
        tau_w = [abs(qa[w.left] - qa[w.right]) / w.t for w in self.walls]
        qu = np.concatenate([[0.0], m["q_unit"]])
        unit_tau = [abs(qu[w.left] - qu[w.right]) / w.t for w in self.walls]     # tau for G theta = 1
        i = int(np.argmax(unit_tau))
        Wt = J / max(unit_tau)
        res = {"J": J, "W_t": Wt, "q": q.tolist(), "tau_walls": tau_w, "tau_max": max(tau_w) if tau_w else 0.0,
               "location": f"wall {i}"}
        Tq = 2 * float(np.dot(self.cells, q))
        items = [check_item("compatibility residual of the cell equations", m["compat_residual"], 1e-12),
                 check_item("(sum 2 A_i q_i - T) / max(|T|, 1)", (Tq - self.T) / max(abs(self.T), 1.0), 1e-12)]
        if n == 1:
            ds_t = sum(w.length / w.t for w in self.walls)
            items.append(check_item("single cell: J / (4 A^2 / int ds/t) - 1", J / (4 * self.cells[0] ** 2 / ds_t) - 1, 1e-12))
        warns = ["thin wall: tau is the mean over the thickness; open parts and stress peaks at corners are not included"]
        return res, ["Bredt-Batho: per cell sum (q_i - q_j) s / t = 2 A_i G theta; T = sum 2 A_i q_i; I_t = T / (G theta)",
                     "single cell: I_t = 4 A^2 / int ds / t, q = T / (2 A), tau = q / t"], \
            {"theory": "thin-walled closed section, uniform shear over the thickness, free warping"}, warns, items
