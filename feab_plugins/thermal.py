"""Boundary conditions and loads of heat analyses, and the temperature loads of structural analyses.

Heat: prescribed temperature, convection and radiation change the matrix, so they are boundary conditions ("support" domain);
heat flux, heat flow and heat generation are loads of a case. Units: degC, W, W/m^2, W/(m^2 K).
Structural: a uniform temperature, a temperature given as an expression of the node position, or the temperature field
of a heat analysis (the link between analyses).

Time curves: the `curve` of these features (the schema and the shapes of `feab_plugins.structural.Curve`, one
implementation in `feab.analyses._dynamics.curve_factor`) acts only in the time integrations (transient_heat; transient
and explicit_dynamics for the temperature loads). A heat load is a(t) times its value; a prescribed, convection or
radiation ambient temperature is value * a(t) (a table with value 1 gives the temperatures in degC). The other analyses
use factor 1.
"""
from __future__ import annotations

import numpy as np

from feab.discrete import SHELL_SIDES, W, W_M2, Context, DiscretizationError, shared_faces, shell_part_ids
from feab.kernel import integrate
from feab.kernel.expression import ExpressionError, compile_expression, node_field
from feab.model.schema import Feature, SchemaError, Vec3, feature, field
from feab_plugins.common import Curve, curve_json

HEAT_CURVE_HELP = ("Load-time curve of transient_heat: the load acts as a(t) times its value (none = full value from t = 0); "
                   "the steady heat analysis uses factor 1")
T_CURVE_HELP = ("Temperature-time curve of transient_heat: the temperature is the given value times the curve (none = constant); a "
                "table with value 1 gives the temperatures in degC; the steady heat analysis uses factor 1")
AMBIENT_CURVE_HELP = "Temperature-time curve of transient_heat: the ambient temperature is multiplied by it (none = constant)"
SIDE_HELP = "Shell parts: the side of the surface normal (top), the other side (bottom) or both; solids have one side"
SIDES_HELP = ("Shell parts: top (the side of the surface normal), bottom (the other side), both. One per selection (one value = all, "
              "empty = top); solids have one side")
STRUCT_CURVE_HELP = ("Temperature-time curve of the transient dynamic analyses: the change is a(t) (T - T_ref) (none = full "
                     "change from t = 0); the other analyses use factor 1")


def check_sides(kind: str, sides: list[str], selections: list[str]) -> None:
    if len(sides) not in (0, 1, len(selections)):
        raise SchemaError(f"{kind}: give no side, one side or one per selection")
    if bad := [s for s in sides if s not in SHELL_SIDES]:
        raise SchemaError(f"{kind}: unknown side {bad[0]!r} (top, bottom or both)")


def _sided(ctx: Context, selections: list[str], sides: list[str]) -> list[tuple[str, np.ndarray]]:
    """(selection, its faces on its side) of a list of selections; one side for all skips the selections of solids."""
    if len(sides) == 1 and len(selections) > 1:
        thin = shell_part_ids(ctx.mesh)
        sides = [sides[0] if np.isin(ctx.mesh.tri_parts[ctx.face_index(s), 0], thin).any() else "top" for s in selections]
    return [(s, ctx.sided_faces(s, side)) for s, side in zip(selections, sides or ["top"] * len(selections))]


@feature("temperature", "support", "Prescribed temperature", physics="thermal")
class Temperature(Feature):
    """The selected faces have a given temperature (from t = 0 in a transient analysis; with a curve the value follows it)."""

    selection: str = field(help="Selection of faces (on shell parts also an edge: a plane through it, or curves)")
    value: float = field(unit="degC", help="Temperature of the faces.")
    curve: Curve | None = field(None, help=T_CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        ctx.fix(self.selection, ctx.rule_nodes(self.selection), values=(self.value,), curve=curve_json(self.curve))


@feature("convection", "support", "Convection", physics="thermal")
class Convection(Feature):
    """Heat exchange h (T_ambient - T) on the selected faces."""

    selection: str = field(help="Selection of faces")
    h: float = field(unit="W/(m^2 K)", min=0.0, help="Film coefficient")
    ambient: float = field(unit="degC", help="Ambient temperature")
    curve: Curve | None = field(None, help=AMBIENT_CURVE_HELP)
    side: str = field("top", choices=SHELL_SIDES, help=SIDE_HELP)

    def discretize(self, ctx: Context) -> None:
        ctx.add_film(self.selection, ctx.sided_faces(self.selection, self.side), self.h * W_M2, self.ambient,
                     curve=curve_json(self.curve))


@feature("contact_conductance", "support", "Thermal contact conductance", physics="thermal")
class ContactConductance(Feature):
    """Heat flow h (T_slave - T_master) per area across the gap of two faces that share no mesh node (parts meshed apart,
    the meshes need not match): bolted or pressed joints, thermal pads, an interface resistance R = 1 / h."""

    slave: str = field(help="Selection of the slave faces (every point of them is projected onto the master faces)")
    master: str = field(help="Selection of the master faces")
    h: float = field(unit="W/(m^2 K)", min=0.0, help="Contact conductance (= 1 / the contact resistance per area)")
    name: str = field("", help="Name (empty = 'slave - master')")

    def validate(self) -> None:
        if self.slave == self.master:
            raise SchemaError("contact_conductance: the slave and the master selections must differ")
        if not self.h > 0:
            raise SchemaError("contact_conductance: h must be positive")

    def discretize(self, ctx: Context) -> None:
        ctx.add_conductance(self.name or f"{self.slave} - {self.master}", ctx.faces(self.slave), ctx.faces(self.master),
                            self.h * W_M2)


def absorbing_faces(ctx: Context, kind: str, selections: list[str], sides: list[str], *values: list[float]) -> tuple:
    """(faces, selection index of every face, one array per list of `values`: its value of every face) of a load on several
    selections; a list with one value is for all; two selections with a common face are refused."""
    groups = _sided(ctx, selections, sides)
    for i, (sa, ta) in enumerate(groups):
        for sb, tb in groups[i + 1:]:
            if shared_faces(ta, tb):
                raise DiscretizationError(f"{kind}: the selections {sa!r} and {sb!r} share faces; every face must be in one selection only")
    group = np.concatenate([np.full(len(t), i) for i, (_, t) in enumerate(groups)])
    return (np.concatenate([t for _, t in groups]), group,
            *(np.asarray(v * len(groups) if len(v) == 1 else v, float)[group] for v in values))


@feature("radiation", "support", "Radiation to the ambient", physics="thermal")
class Radiation(Feature):
    """Radiation exchange eps sigma (T_ambient^4 - T^4) (absolute temperatures) between the selected faces and a large
    ambient (sink) that they see completely. No radiation between the faces of the model: for that use
    cavity_radiation (view factors)."""

    selection: str = field(help="Selection of faces")
    emissivity: float = field(unit="-", min=0.0, max=1.0, help="Emissivity of the faces (grey, diffuse)")
    ambient: float = field(unit="degC", help="Ambient (sink) temperature")
    curve: Curve | None = field(None, help=AMBIENT_CURVE_HELP)
    side: str = field("top", choices=SHELL_SIDES, help=SIDE_HELP)

    def discretize(self, ctx: Context) -> None:
        ctx.add_radiation(self.selection, ctx.sided_faces(self.selection, self.side), self.emissivity, self.ambient,
                          curve=curve_json(self.curve))


@feature("cavity_radiation", "support", "Radiation between faces (cavity)", physics="thermal")
class CavityRadiation(Feature):
    """Grey diffuse radiation between the selected faces of one enclosure: view factors with shadowing by the faces of the
    enclosure, radiosity (net radiation) method. Closed: the faces see only each other; open: the rest goes to space at
    space_temperature. The face normals of the mesh point out of the material, i.e. into the cavity. Every face that can
    block the view must be in the enclosure. In transient_heat a curve multiplies the space
    temperature."""

    selections: list[str] = field(help="Selections of faces of the enclosure")
    emissivity: list[float] = field(unit="-", help="Emissivity per selection (one value = all); grey, diffuse")
    closed: bool = field(False, help="On: a closed enclosure (row sums of the view factors made 1); off: open to space")
    space_temperature: float = field(-270.15, unit="degC", help="Space (sink) temperature of an open enclosure (-270.15 = 3 K)")
    patch_size: float = field(0.0, unit="mm", min=0.0, help="Size of the radiation patches (0 = one patch per mesh face)")
    max_patches: int = field(4000, min=1, help="Largest number of patches (dense matrices of np^2 values)")
    rays: int = field(16, min=0, help="Rays per patch pair for the shadowing (0 = no shadowing)")
    curve: Curve | None = field(None, help="Temperature-time curve of transient_heat: the space temperature is "
                                           "multiplied by it (none = constant); the steady heat analysis uses factor 1")
    sides: list[str] = field(default_factory=list, choices=SHELL_SIDES, help=SIDES_HELP)

    def validate(self) -> None:
        check_sides("cavity_radiation", self.sides, self.selections)
        if not self.selections:
            raise SchemaError("cavity_radiation: no selection")
        if len(self.emissivity) not in (1, len(self.selections)):
            raise SchemaError("cavity_radiation: give one emissivity or one per selection")
        if any(not 0.0 <= e <= 1.0 for e in self.emissivity):
            raise SchemaError("cavity_radiation: the emissivity must be between 0 and 1")
        if len(set(self.selections)) != len(self.selections):
            raise SchemaError("cavity_radiation: a selection is given twice")

    def discretize(self, ctx: Context) -> None:
        eps = self.emissivity * len(self.selections) if len(self.emissivity) == 1 else self.emissivity
        surfaces = [(s, t, e) for (s, t), e in zip(_sided(ctx, self.selections, self.sides), eps)]
        ctx.add_cavity("cavity " + ", ".join(self.selections), surfaces, closed=self.closed,
                       space_temperature=self.space_temperature, patch_size=self.patch_size, max_patches=self.max_patches,
                       rays=self.rays, obstruction=self.rays > 0, curve=curve_json(self.curve))


@feature("heat_flux", "load", "Heat flux", physics="thermal")
class HeatFlux(Feature):
    """Uniform heat flux into the body through the selected faces."""

    selection: str = field(help="Selection of faces")
    q: float = field(unit="W/m^2", help="Positive = into the body")
    curve: Curve | None = field(None, help=HEAT_CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        ctx.add_load(integrate.face_scalar(ctx.mesh.nodes, ctx.faces(self.selection), self.q * W_M2), self.selection,
                     curve=curve_json(self.curve))


@feature("heat_flow", "load", "Heat flow", physics="thermal")
class HeatFlow(Feature):
    """Total heat flow into the body, spread over the selected faces in proportion to their area."""

    selection: str = field(help="Selection of faces")
    P: float = field(unit="W", help="Positive = into the body")
    curve: Curve | None = field(None, help=HEAT_CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        tris = ctx.faces(self.selection)
        area = integrate.face_area(ctx.mesh.nodes, tris)
        ctx.add_load(integrate.face_scalar(ctx.mesh.nodes, tris, self.P * W / area), self.selection, curve=curve_json(self.curve))


@feature("heat_generation", "load", "Heat generation", physics="thermal")
class HeatGeneration(Feature):
    """Total power generated uniformly in the volume of parts (all parts when none is given)."""

    P: float = field(unit="W", help="Total power")
    parts: list[str] = field(default_factory=list, help="Parts (empty = all)")
    curve: Curve | None = field(None, help=HEAT_CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        label = "generation " + (", ".join(self.parts) if self.parts else "(all parts)")
        nodes = ctx.mesh.nodes
        tets = ctx.mesh.tets[ctx.elements_of(self.parts)]
        V = integrate.tet_volumes(nodes, tets).sum()
        thin = np.zeros(len(nodes))                                    # t int N dA of the shell parts
        if ctx.shells is not None:
            on = np.isin(ctx.shells.part, [ctx.mesh.part_index(p) for p in self.parts]) if self.parts else slice(None)
            thin = integrate.face_scalar(nodes, ctx.shells.tris[on], ctx.shells.t[on])
            V = V + thin.sum()
        q = self.P * W / V
        ctx.add_load(integrate.volume_scalar(nodes, tets, np.full(len(tets), q)) + q * thin, label, curve=curve_json(self.curve))


@feature("solar_load", "load", "Sunlight (solar band)", physics="thermal")
class SolarLoad(Feature):
    """Sunlight absorbed by the selected faces: a parallel beam of the flux S in a direction, alpha S cos(theta) on every
    lit point, with shadows of all outer faces of the model and (optionally) diffuse reflections between the selected
    faces. alpha is the SOLAR absorptivity; the infrared emissivity is given in `radiation` or cavity_radiation: together a
    two-band (solar + infrared) radiation model. Not included: albedo and infrared of a planet."""

    selections: list[str] = field(help="Selections of faces that absorb (and reflect) sunlight; the other faces only cast shadows")
    absorptivity: list[float] = field(unit="-", help="Solar absorptivity alpha per selection (one value = all)")
    direction: Vec3 = field(help="Direction in which the light travels (from the Sun to the model)")
    flux: float = field(1361.0, unit="W/m^2", min=0.0, help="Flux on a plane normal to the beam (1361 = mean at the Earth)")
    sides: list[str] = field(default_factory=list, choices=SHELL_SIDES, help=SIDES_HELP)
    shadows: bool = field(True, help="True: the outer faces of the model shade each other")
    reflections: bool = field(False, help="True: diffuse reflections (1 - alpha) between the selected faces, the rest to space")
    divisions: int = field(2, min=1, max=16, help="Shadow test points: 6 n^2 per face")
    patch_size: float = field(0.0, unit="mm", min=0.0, help="Reflections: size of the patches (0 = one patch per mesh face)")
    max_patches: int = field(4000, min=1, help="Reflections: largest number of patches (dense matrices of np^2 values)")
    rays: int = field(16, min=0, help="Reflections: rays per patch pair for the shadowing (0 = no shadowing)")
    curve: Curve | None = field(None, help=HEAT_CURVE_HELP)

    def validate(self) -> None:
        check_sides("solar_load", self.sides, self.selections)
        if not self.selections:
            raise SchemaError("solar_load: no selection")
        if len(set(self.selections)) != len(self.selections):
            raise SchemaError("solar_load: a selection is given twice")
        if len(self.absorptivity) not in (1, len(self.selections)):
            raise SchemaError("solar_load: give one absorptivity or one per selection")
        if any(not 0.0 <= a <= 1.0 for a in self.absorptivity):
            raise SchemaError("solar_load: the absorptivity must be between 0 and 1")
        if not any(self.direction):
            raise SchemaError("solar_load: the direction must not be zero")

    def discretize(self, ctx: Context) -> None:
        from feab.kernel import cavity, solar
        nodes, mesh = ctx.mesh.nodes, ctx.mesh
        tris, group, alpha = absorbing_faces(ctx, "solar_load", self.selections, self.sides, self.absorptivity)
        to_sun = -np.asarray(self.direction, float) / np.linalg.norm(self.direction)
        S = self.flux * W_M2
        outer = mesh.tris[mesh.tri_parts[:, 1] < 0] if self.shadows else None
        fe, E = solar.direct(nodes, tris, to_sun, outer, self.divisions)
        fe, E = S * fe, S * E
        row = {"case": ctx.case + 1, "incident_W": float(E.sum()) / W, "absorbed_direct_W": float(alpha @ E) / W}
        fe = alpha[:, None] * fe
        if self.reflections and (alpha < 1.0).any():
            key = ("solar", tris.tobytes(), group.tobytes(), alpha.tobytes(), self.patch_size, self.rays)
            try:
                if key not in ctx.memo:
                    ctx.memo[key] = solar.Reflections(nodes, tris, group, alpha, patch_size=self.patch_size,
                                                      max_patches=self.max_patches, rays=self.rays)
            except cavity.ViewFactorError as e:
                raise DiscretizationError(f"solar_load: {e}") from None
            H, lost = ctx.memo[key].solve(E)
            unit = solar.face_weights(nodes, tris)
            fe = fe + (alpha * H)[:, None] * unit
            row.update(absorbed_reflected_W=float((alpha * H) @ unit.sum(axis=1)) / W, reflected_to_space_W=lost / W,
                       patches=ctx.memo[key].stats["patches"])
        else:
            row.update(absorbed_reflected_W=0.0, reflected_to_space_W=float((1.0 - alpha) @ E) / W)
        ctx.reports.setdefault("solar", []).append(row)
        if self.flux > 0 and not E.any():
            ctx.note("solar_load: the light does not reach any selected face (it comes from behind them or they are in the "
                     "shade); check the direction and, on shells, the side")
        for i, s in enumerate(self.selections):
            on = group == i
            f = np.bincount(tris[on].ravel(), fe[on].ravel(), minlength=len(nodes))
            ctx.add_load(f, f"solar {s}", curve=curve_json(self.curve))


@feature("uniform_temperature", "load", "Uniform temperature")
class UniformTemperature(Feature):
    """All parts (or the given ones) at one temperature; strain alpha (T - T_ref)."""

    T: float = field(unit="degC", help="Temperature of the parts.")
    T_ref: float = field(20.0, unit="degC", help="Temperature without thermal strain")
    parts: list[str] = field(default_factory=list, help="Parts (empty = all)")
    curve: Curve | None = field(None, help=STRUCT_CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        dT = np.zeros(len(ctx.mesh.nodes))
        dT[ctx.part_nodes(self.parts)] = self.T - self.T_ref
        ctx.add_temperature_change(dT, curve=curve_json(self.curve), T_ref=self.T_ref)

    apply_shell = discretize


@feature("temperature_expression", "load", "Temperature as a function of position")
class TemperatureExpression(Feature):
    """Nodal temperature T = expression of the node position (x, y, z [mm], r = sqrt(x^2 + y^2)) of all parts or the given
    ones, e.g. "100 + 2*x" or "(r + z) / 1000"; strain alpha (T - T_ref), like uniform_temperature. The expression takes
    numbers, x y z r, pi e, + - * / ** %, comparisons and the functions sqrt exp log log10 sin cos tan asin acos atan atan2
    sinh cosh tanh abs hypot min max floor ceil sign where (no other code is run)."""

    expression: str = field(help="T [degC] as an expression of x, y, z, r [mm] of the node (r = sqrt(x^2 + y^2)), e.g. "
                                 "100 + 2*x")
    T_ref: float = field(20.0, unit="degC", help="Temperature without thermal strain")
    parts: list[str] = field(default_factory=list, help="Parts (empty = all)")
    curve: Curve | None = field(None, help=STRUCT_CURVE_HELP)

    def validate(self) -> None:
        try:
            compile_expression(self.expression)
        except ExpressionError as e:
            raise SchemaError(f"temperature_expression: {e}") from None

    def discretize(self, ctx: Context) -> None:
        on = ctx.part_nodes(self.parts)
        try:
            T = node_field(self.expression, ctx.mesh.nodes[on])
        except ExpressionError as err:
            raise DiscretizationError(f"temperature_expression: {err}") from None
        dT = np.zeros(len(ctx.mesh.nodes))
        dT[on] = T - self.T_ref
        ctx.add_temperature_change(dT, curve=curve_json(self.curve), T_ref=self.T_ref)

    apply_shell = discretize


@feature("temperature_field", "load", "Temperature from a heat analysis")
class TemperatureField(Feature):
    """Nodal temperatures of a case of a (transient) heat analysis (interpolated from another mesh); strain alpha (T - T_ref).

    In `transient` / explicit_dynamics the change acts from t = 0, times a(t) with a `curve`; with `follow_source_time` it
    follows the history of a transient heat source: at every structural time the temperature of the source at that time
    (linear between its output frames, the last frame after its end). The other analyses use the temperature at `time`
    (with follow_source_time: the end of the source)."""

    source: str = field(help="Heat analysis")
    case: str = field("", help="Its load case (empty = the only one)")
    time: float | None = field(None, unit="s", min=0.0, help="Time of a transient analysis (empty = the end)")
    T_ref: float = field(20.0, unit="degC", help="Temperature without thermal strain")
    curve: Curve | None = field(None, help=STRUCT_CURVE_HELP)
    follow_source_time: bool = field(False, help="transient / explicit_dynamics: the temperature of a transient heat source "
                                                 "at each time (all its frames stay in memory)")

    def validate(self) -> None:
        if self.follow_source_time and (self.curve is not None or self.time is not None):
            raise SchemaError("temperature_field: follow_source_time excludes a curve and a time")

    def sources(self) -> list[str]:
        return [self.source]

    def discretize(self, ctx: Context) -> None:
        res = ctx.input(self.source)
        try:
            T = res.temperature(self.case, self.time)
            k = res.case(self.case)
        except (KeyError, ValueError) as e:
            raise DiscretizationError(f"temperature from {self.source!r}: {e}") from None
        T = ctx.on_mesh(T)                       # a heat result without the extra nodes of opened weld roots
        if len(T) != len(ctx.mesh.nodes):
            raise DiscretizationError(f"the results of {self.source!r} belong to another mesh")
        follow = None
        if self.follow_source_time:
            times = np.asarray(res.times, float)
            if len(times) < 2:
                raise DiscretizationError(f"temperature from {self.source!r}: follow_source_time needs a transient heat analysis "
                                          "(more than one output time)")
            follow = (times, ctx.on_mesh(res.T[:, :, k]) - self.T_ref)
        ctx.add_temperature_change(T - self.T_ref, curve=curve_json(self.curve), follow=follow, T_ref=self.T_ref)

    apply_shell = discretize
