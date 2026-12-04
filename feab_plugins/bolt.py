"""FE bolt with preload: an exact Timoshenko beam between two rigid bearing faces.

Model (ported from FEA Studio `fea_core/joints/own.py`, F13 step 1b part 2):
- each bearing face (head; nut, or the engaged thread face of a tapped joint) is a rigid body: its nodes follow
  u = u_ref + theta x (x - p) of a reference point p = the area centroid of the face (on the bolt axis);
- one exact Timoshenko element (`feab.analytic.frame.beam_k`) joins the two reference points; the bolt axis is the line
  between them, its length L the grip;
- stiffness of the beam = the compliance delta_S of VDI 2230 (head, shank pieces, free thread, engaged thread, nut;
  `bolt_vdi2230.bolt_compliance`): A_eq = L / (E delta_S), I = pi d_eq^4 / 64 of the same equivalent diameter, J = 2 I,
  shear area 0.9 A_eq (round section);
- preload F_V: the beam gets an initial elongation g with N = F_V in the case `preload_case`
  (`feab/analyses/static.py`); the clamped parts are not cut, friction and separation are not modelled;
- eigen analyses (modal, buckling, model checks): the consistent Timoshenko mass of the REAL shank inside the grip
  (unthreaded pieces pi d^2 / 4, the threaded rest the stress area A_s; density `density`, steel by default) with the
  shape functions of the stiffness, and the geometric stiffness of the beam per 1 N of axial force. A_eq is a stiffness
  quantity (it holds the compliance of the head and the nut), not the metal area;
- head, nut and washers (ISO 4014/4017 or ISO 4762 head, ISO 4032 nut, ISO 7089 washers; `fittings`) are rigid masses on
  the two rigid bearing faces, with their centres of gravity outside the faces on the axis (`fitting_pieces`); the mass
  enters the eigen analyses and the acceleration loads of the statics (`_space.Space.inertia`);
- clamp force at the joint interface (`feab/post/bolt_clamp.py`): the fields clamp_min, slip_F_Q, mu_T, q_F give the
  required clamp force F_K,req, k_peak and k_random the factors of the dynamic separation check, clamp_phi a second
  VDI 2230 estimate of F_K;
- temperature: the beam gets the free thermal elongation alpha L dT_mean of each load case (dT_mean = the mean
  temperature change of the nodes of both bearing faces; alpha of the bolt class, or the field `alpha`), and each rigid
  bearing face expands with the part under it (alpha of the part material, the mean dT of the face).

The bolt is a connection (`Analysis.connections`, command `add_connection`): it changes the model of the whole analysis.
"""
from __future__ import annotations

import numpy as np

from feab.analytic import fasteners as fs
from feab.analytic.bolt_vdi2230 import bolt_compliance
from feab.analytic.frame import Elements, beam_k, beam_kg, beam_m
from feab.discrete import Context, DiscretizationError
from feab.kernel import integrate
from feab.model.schema import Feature, SchemaError, feature, field

SHEAR_COEFFICIENT = 0.9                  # shear area kappa A of the round section (Timoshenko)
PRELOAD_CASE = "Bolt preload"
STEEL_DENSITY = 7.85e-9                  # t/mm^3 (FEA Studio wrote the steel *DENSITY for its bolt beams)


def _element(L, E, G, A, I, As, rho=0.0) -> Elements:
    one = lambda v: np.array([float(v)])  # noqa: E731
    return Elements(member=["bolt"], a=np.array([0]), b=np.array([1]), L=one(L), R=np.eye(3)[None], s0=one(0.0),
                    sec=np.array([0]), E=one(E), G=one(G), rho=one(rho), alpha=one(0.0), A=one(A), Iy=one(I), Iz=one(I),
                    J=one(2 * I), Asy=one(As), Asz=one(As), rel=np.zeros((1, 12), bool))


def beam_mass_and_kg(L, E, G, A_eq, A_m, rho) -> tuple[np.ndarray, np.ndarray]:
    """Local consistent mass (12, 12) of the metal area A_m (rotary inertia of the same round shank, I_m = A_m^2 / 4 pi)
    with the Timoshenko shape functions of the stiffness (A_eq, shear area 0.9 A_eq), and the local geometric stiffness
    (12, 12) of a unit axial force (1 N, tension positive)."""
    I_eq, I_m = A_eq * A_eq / (4 * np.pi), A_m * A_m / (4 * np.pi)
    As = SHEAR_COEFFICIENT * A_eq
    # beam_m takes one I for the shear parameter phi and for the rotary inertia: split the two by linearity in rho
    M = (beam_m(_element(L, E, G, A_m, I_eq, As, rho)) - beam_m(_element(L, E, G, 0.0, I_eq, As, rho))
         + beam_m(_element(L, E, G, 0.0, I_eq, As, rho * I_m / I_eq)))[0]
    KG = beam_kg(_element(L, E, G, A_eq, I_eq, As), np.ones((1, 3)))[0]
    return M, KG


def _prism(A: float, Ip: float, z0: float, z1: float, sign: float = 1.0) -> tuple[float, float, float, float]:
    """(volume, centre z, polar area moment x length, transverse area moment x length) of a prism of the cross-section
    area A and polar area moment Ip between z0 and z1 along the axis (sign -1 = a hole)."""
    h = z1 - z0
    return sign * A * h, 0.5 * (z0 + z1), sign * Ip * h, sign * (0.5 * Ip * h + A * h ** 3 / 12.0)


def _hexagon(s: float) -> tuple[float, float]:
    """Area and polar area moment of a regular hexagon with the width across flats s (side a = s / sqrt 3)."""
    a = s / np.sqrt(3.0)
    return 1.5 * np.sqrt(3.0) * a * a, 5.0 * np.sqrt(3.0) / 8.0 * a ** 4


def _circle(D: float) -> tuple[float, float]:
    return np.pi * D * D / 4.0, np.pi * D ** 4 / 32.0


def fitting_pieces(d: float, head_type: str, connection: str, washer_head: bool, washer_nut: bool, rho: float) -> dict:
    """Rigid bodies outside the mesh at the two bearing faces: {"head": [...], "nut": [...]} of (name, mass [t], z [mm]
    = distance of the centre of gravity outside the face along the axis, J_axial, J_transverse about the CG [t mm^2]).

    Shapes from the dimensions of `feab.analytic.fasteners` (chamfers, the washer face of the head and the thread teeth
    are not modelled; a few per cent of the mass):
    - hexagon head ISO 4014/4017: a hexagon prism s x k;
    - socket head ISO 4762: a cylinder dk x k minus the hexagon socket s, depth t = 0.5 k (t_min of ISO 4762 is 0.5 d,
      and k = d);
    - nut ISO 4032: a hexagon prism s x m minus the hole of the nominal diameter d;
    - washer ISO 7089: an annulus d1 / d2, thickness h, between the face and the head or the nut."""
    out = {"head": [], "nut": []}

    def body(side, name, parts):
        V = sum(p[0] for p in parts)
        zc = sum(p[0] * p[1] for p in parts) / V
        Ja = rho * sum(p[2] for p in parts)
        Jt = rho * sum(p[3] + p[0] * (p[1] - zc) ** 2 for p in parts)
        out[side].append((name, rho * V, zc, Ja, Jt))

    z = {"head": 0.0, "nut": 0.0}
    for side, on in (("head", washer_head), ("nut", washer_nut)):
        if on:
            w = fs.washer(d)
            h = float(w["h"])
            Ao, Io = _circle(float(w["d2"]))
            Ai, Ii = _circle(float(w["d1"]))
            body(side, "washer", [_prism(Ao, Io, 0.0, h), _prism(Ai, Ii, 0.0, h, -1.0)])
            z[side] = h
    hd = fs.head(d, head_type)
    k = float(hd["k"])
    z0 = z["head"]
    if head_type == "socket":
        Ac, Ic = _circle(float(hd["dk"]))
        As, Is = _hexagon(float(hd["s"]))
        body("head", "head", [_prism(Ac, Ic, z0, z0 + k), _prism(As, Is, z0 + 0.5 * k, z0 + k, -1.0)])
    else:
        Ah, Ih = _hexagon(float(hd["s"]))
        body("head", "head", [_prism(Ah, Ih, z0, z0 + k)])
    if connection == "nut":
        nt = fs.nut(d)
        m = float(nt["m"])
        Ah, Ih = _hexagon(float(nt["s"]))
        Ai, Ii = _circle(d)
        z0 = z["nut"]
        body("nut", "nut", [_prism(Ah, Ih, z0, z0 + m), _prism(Ai, Ii, z0, z0 + m, -1.0)])
    return out


def face_alpha(ctx: Context, selection: str) -> np.ndarray:
    """alpha of the part material at every node of a face selection (order of `ctx.nodes_of`): the rigid bearing face
    expands with the part under it."""
    tris = ctx.faces(selection)
    parts = ctx.mesh.tri_parts[ctx._sel[selection], 0]
    a_part = np.array([ctx.project.material_of(n).alpha for n in ctx.mesh.part_names])
    a = np.zeros(len(ctx.mesh.nodes))
    a[tris] = a_part[parts][:, None]
    return a[ctx.nodes_of(selection)]


def face_centroid(nodes: np.ndarray, tris: np.ndarray) -> np.ndarray:
    """Area centroid of curved tri6 faces (6-point rule)."""
    x, a = integrate.face_geometry(nodes, tris)
    w = np.linalg.norm(a, axis=2)
    return (x * w[:, :, None]).sum(axis=(0, 1)) / w.sum()


@feature("bolt", "connection", "Bolt (FE, preload)")
class Bolt(Feature):
    """Bolt between two bearing faces: a beam with the VDI 2230 stiffness between two rigid faces, optional preload."""

    head: str = field(help="Selection of the head bearing face")
    nut: str = field(help="Selection of the nut bearing face (tapped: the engaged thread face)")
    d: float = field(unit="mm", min=0.0, help="Nominal thread diameter")
    pitch: float | None = field(None, unit="mm", help="None = ISO 261 coarse")
    bolt_class: str = field("8.8", help="ISO 898-1 / ISO 3506-1 class")
    head_type: str = field("hex", choices=("hex", "socket"))
    connection: str = field("nut", choices=("nut", "tapped"))
    shank: list[tuple[float, float]] = field(default_factory=list, unit="mm",
                                             help="Unthreaded pieces inside the grip [(length, diameter)]")
    preload: float | None = field(None, unit="N", min=0.0, help="Preload F_V in the preload case (None = no preload)")
    preload_case: str = field(PRELOAD_CASE, help="Name of the preload case the analysis adds")
    name: str = field("", help="Name in the results (empty = Bolt <n>)")
    density: float = field(STEEL_DENSITY, unit="t/mm^3", min=0.0, help="Density of the bolt, head, nut and washers")
    alpha: float | None = field(None, unit="1/K", help="Thermal expansion of the bolt (None = of the class: steel "
                                "11.5e-6, stainless A2 / A4 16e-6)")
    fittings: bool = field(True, help="Mass of the head, the nut and the washers on the bearing faces")
    washer_head: bool = field(False, help="ISO 7089 washer under the head (mass only)")
    washer_nut: bool = field(False, help="ISO 7089 washer under the nut (mass only)")
    clamp_min: float = field(0.0, unit="N", min=0.0, help="Required residual clamp force F_K,req at the joint interface "
                             "(sealing, no separation; 0 = only F_K > 0)")
    slip_F_Q: float | None = field(None, unit="N", min=0.0, help="Transverse load of the bolt for the slip requirement "
                                   "F_K >= F_Q / (mu_T q_F) (None = no slip check)")
    mu_T: float | None = field(None, min=0.0, help="Friction coefficient of the joint interface (slip requirement)")
    q_F: float = field(1.0, min=1.0, help="Number of force-transmitting interfaces (slip requirement)")
    k_peak: float = field(1.0, min=0.0, help="Clamp separation check: F_K,static - k x amplitude (harmonic, response "
                          "spectrum peak) >= F_K,req")
    k_random: float = field(3.0, min=0.0, help="Clamp separation check of random vibration: F_K,static - k x RMS >= F_K,req")
    clamp_phi: float | None = field(None, help="Load factor Phi of VDI 2230 (for example Phi_n of bolt_joint) for a second "
                                    "estimate F_K,VDI = F_V - (1 - Phi) F_A (None = only Phi from the FE)")

    def validate(self) -> None:
        if self.head == self.nut:
            raise SchemaError(f"bolt: the head and the nut face must be different selections ({self.head!r})")
        if self.connection == "tapped" and self.washer_nut:
            raise SchemaError("bolt: a tapped joint has no nut, so no washer under the nut")
        if self.slip_F_Q and not self.mu_T:
            raise SchemaError("bolt: slip_F_Q needs the friction coefficient mu_T > 0")

    def discretize(self, ctx: Context) -> None:
        b = ctx.constraint_builder()
        name = self.name or f"Bolt {len(b.beams) + 1}"
        nodes = ctx.mesh.nodes
        pa, pb = face_centroid(nodes, ctx.faces(self.head)), face_centroid(nodes, ctx.faces(self.nut))
        L = float(np.linalg.norm(pb - pa))
        if L < 1e-6 * max(self.d, 1.0):
            raise DiscretizationError(f"{name}: the head and the nut faces have the same centroid (no grip length)")
        try:
            th = fs.thread(self.d, self.pitch)
            mat = fs.strength_class(self.bolt_class, self.d)
            E_M = mat.E
            if self.connection == "tapped":
                part = ctx.mesh.part_names[int(ctx.mesh.tri_parts[ctx._sel[self.nut][0], 0])]
                E_M = ctx.project.material_of(part).E
            l_SK = fs.head(self.d, self.head_type)["l_SK"]
            delta = sum(bolt_compliance(th, mat.E, E_M, L, l_SK, self.shank, self.connection == "tapped").values())
        except (fs.FastenerError, SchemaError) as e:
            raise DiscretizationError(f"{name}: {e}") from None
        E = mat.E
        G = E / (2.0 * (1.0 + 0.3))
        A = L / (E * delta)
        I = A * A / (4.0 * np.pi)                                      # pi d_eq^4 / 64 with pi d_eq^2 / 4 = A
        from feab.kernel.constraints import axes, rigid_mass, to_global
        R = axes(pb - pa)
        K = to_global(beam_k(L, E, G, A, I, I, 2.0 * I, SHEAR_COEFFICIENT * A, SHEAR_COEFFICIENT * A)[0], R)
        l_free = L - sum(ln for ln, _ in self.shank)
        A_m = (sum(ln * np.pi / 4 * dd * dd for ln, dd in self.shank) + max(l_free, 0.0) * th.As) / L
        Ml, KGl = beam_mass_and_kg(L, E, G, A, A_m, self.density)
        M = to_global(Ml, R)
        e = R[0]
        m_shank = self.density * A_m * L
        masses = {"shank": m_shank, "head": 0.0, "nut": 0.0, "washer": 0.0}
        moment = m_shank * 0.5 * (pa + pb)                             # first moment of the mass (CG)
        if self.fittings:
            try:
                pieces = fitting_pieces(self.d, self.head_type, self.connection, self.washer_head, self.washer_nut,
                                        self.density)
            except fs.FastenerError as ex:
                raise DiscretizationError(f"{name}: {ex} (set fittings false to leave out the head and nut mass)") from None
            for side, p0, out, sl in (("head", pa, -e, slice(0, 6)), ("nut", pb, e, slice(6, 12))):
                for what, m, z, Ja, Jt in pieces[side]:
                    r = z * out
                    J = R.T @ np.diag([Ja, Jt, Jt]) @ R
                    M[sl, sl] += rigid_mass(m, r, J)
                    masses[what] += m
                    moment = moment + m * (p0 + r)
        alpha = mat.alpha if self.alpha is None else float(self.alpha)
        ia = b.rigid_body(ctx.nodes_of(self.head), pa, f"{name} head", alpha=face_alpha(ctx, self.head))
        ib = b.rigid_body(ctx.nodes_of(self.nut), pb, f"{name} nut", alpha=face_alpha(ctx, self.nut))
        total = float(sum(masses.values()))
        b.beam(ia, ib, K, R, E * A / L, self.preload, M=M, KG=to_global(KGl, R),
               thermal={"alpha_L": alpha * L, "nodes": np.concatenate([ctx.nodes_of(self.head), ctx.nodes_of(self.nut)])},
               name=name, d=self.d, bolt_class=mat.name, L_mm=L, A_eq_mm2=A, A_s_mm2=th.As, A_mass_mm2=A_m,
               mass_t=total, shank_mass_t=m_shank, head_mass_t=masses["head"], nut_mass_t=masses["nut"],
               washer_mass_t=masses["washer"], cg_mm=[float(v) for v in moment / total] if total > 0 else
               [float(v) for v in 0.5 * (pa + pb)], alpha_1_K=alpha,
               delta_S_mm_N=delta, axis=[float(v) for v in R[0]], head_point=[float(v) for v in pa],
               nut_point=[float(v) for v in pb], preload_N=self.preload, preload_case=self.preload_case,
               clamp_min=self.clamp_min, slip_F_Q=self.slip_F_Q, mu_T=self.mu_T, q_F=self.q_F, k_peak=self.k_peak,
               k_random=self.k_random, clamp_phi=self.clamp_phi)

    @classmethod
    def finalize(cls, ctx: Context, analysis, arrays: dict, info: dict) -> None:
        """After the constraints are in `arrays`: the interface regions of the clamp force F_K (`feab/post/bolt_clamp.py`) for
        the analysis types that report it."""
        from feab.post import bolt_clamp
        if "constraints" in info and analysis.type in bolt_clamp.TYPES:
            carr, cinfo = bolt_clamp.regions(ctx, analysis, info["constraints"]["beams"])
            arrays.update(carr)
            info["constraints"]["clamp"] = cinfo
