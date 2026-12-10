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

from feab.discrete import W, W_M2, Context, DiscretizationError
from feab.kernel import integrate
from feab.kernel.expression import ExpressionError, compile_expression, node_field
from feab.model.schema import Feature, SchemaError, feature, field
from feab_plugins.common import Curve, curve_json

HEAT_CURVE_HELP = ("Load-time curve of transient_heat: the load acts as a(t) times its value (none = full value from t = 0); "
                   "the steady heat analysis uses factor 1")
T_CURVE_HELP = ("Temperature-time curve of transient_heat: the temperature is value * a(t) (none = constant); a table with "
                "value 1 gives the temperatures in degC; the steady heat analysis uses factor 1")
AMBIENT_CURVE_HELP = "Temperature-time curve of transient_heat: the ambient is ambient * a(t) (none = constant)"
STRUCT_CURVE_HELP = ("Temperature-time curve of transient / explicit_dynamics: the change is a(t) (T - T_ref) (none = full "
                     "change from t = 0); the other analyses use factor 1")


@feature("temperature", "support", "Prescribed temperature", physics="thermal")
class Temperature(Feature):
    """The selected faces have a given temperature (from t = 0 in a transient analysis; with a curve value * a(t))."""

    selection: str = field(help="Selection of faces")
    value: float = field(unit="degC")
    curve: Curve | None = field(None, help=T_CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        ctx.fix(self.selection, ctx.nodes_of(self.selection), values=(self.value,), curve=curve_json(self.curve))


@feature("convection", "support", "Convection", physics="thermal")
class Convection(Feature):
    """Heat exchange h (T_ambient - T) on the selected faces."""

    selection: str = field(help="Selection of faces")
    h: float = field(unit="W/(m^2 K)", min=0.0, help="Film coefficient")
    ambient: float = field(unit="degC", help="Ambient temperature")
    curve: Curve | None = field(None, help=AMBIENT_CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        ctx.add_film(self.selection, ctx.faces(self.selection), self.h * W_M2, self.ambient, curve=curve_json(self.curve))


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


@feature("radiation", "support", "Radiation to the ambient", physics="thermal")
class Radiation(Feature):
    """Radiation exchange eps sigma (T_ambient^4 - T^4) (absolute temperatures) between the selected faces and a large
    ambient (sink) that they see completely. No radiation between the faces of the model: for that use
    cavity_radiation (view factors)."""

    selection: str = field(help="Selection of faces")
    emissivity: float = field(unit="-", min=0.0, max=1.0, help="Emissivity of the faces (grey, diffuse)")
    ambient: float = field(unit="degC", help="Ambient (sink) temperature")
    curve: Curve | None = field(None, help=AMBIENT_CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        ctx.add_radiation(self.selection, ctx.faces(self.selection), self.emissivity, self.ambient, curve=curve_json(self.curve))


@feature("cavity_radiation", "support", "Radiation between faces (cavity)", physics="thermal")
class CavityRadiation(Feature):
    """Grey diffuse radiation between the selected faces of one enclosure: view factors with shadowing by the faces of the
    enclosure, radiosity (net radiation) method. Closed: the faces see only each other; open: the rest goes to space at
    space_temperature. The face normals of the mesh point out of the material, i.e. into the cavity. Every face that can
    block the view must be in the enclosure. With a curve the space temperature of transient_heat is
    space_temperature * a(t)."""

    selections: list[str] = field(help="Selections of faces of the enclosure")
    emissivity: list[float] = field(unit="-", help="Emissivity per selection (one value = all); grey, diffuse")
    closed: bool = field(False, help="True: a closed enclosure (row sums of the view factors made 1); False: open to space")
    space_temperature: float = field(-270.15, unit="degC", help="Space (sink) temperature of an open enclosure (-270.15 = 3 K)")
    patch_size: float = field(0.0, unit="mm", min=0.0, help="Size of the radiation patches (0 = one patch per mesh face)")
    max_patches: int = field(4000, min=1, help="Largest number of patches (dense matrices of np^2 values)")
    rays: int = field(16, min=0, help="Rays per patch pair for the shadowing (0 = no shadowing)")
    curve: Curve | None = field(None, help="Temperature-time curve of transient_heat: the space temperature is "
                                           "space_temperature * a(t) (none = constant); the steady heat analysis uses factor 1")

    def validate(self) -> None:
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
        surfaces = [(s, ctx.faces(s), e) for s, e in zip(self.selections, eps)]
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
        el = ctx.elements_of(self.parts)
        tets = ctx.mesh.tets[el]
        V = integrate.tet_volumes(ctx.mesh.nodes, tets).sum()
        q = np.full(len(el), self.P * W / V)
        label = "generation " + (", ".join(self.parts) if self.parts else "(all parts)")
        ctx.add_load(integrate.volume_scalar(ctx.mesh.nodes, tets, q), label, curve=curve_json(self.curve))


@feature("uniform_temperature", "load", "Uniform temperature")
class UniformTemperature(Feature):
    """All parts (or the given ones) at one temperature; strain alpha (T - T_ref)."""

    T: float = field(unit="degC")
    T_ref: float = field(20.0, unit="degC", help="Temperature without thermal strain")
    parts: list[str] = field(default_factory=list, help="Parts (empty = all)")
    curve: Curve | None = field(None, help=STRUCT_CURVE_HELP)

    def discretize(self, ctx: Context) -> None:
        dT = np.zeros(len(ctx.mesh.nodes))
        e = ctx.mesh.elements[ctx.elements_of(self.parts)]             # a hex mesh: -1 = padding
        dT[np.unique(e[e >= 0])] = self.T - self.T_ref
        ctx.add_temperature_change(dT, curve=curve_json(self.curve), T_ref=self.T_ref)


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
        e = ctx.mesh.elements[ctx.elements_of(self.parts)]             # a hex mesh: -1 = padding
        on = np.unique(e[e >= 0])
        try:
            T = node_field(self.expression, ctx.mesh.nodes[on])
        except ExpressionError as err:
            raise DiscretizationError(f"temperature_expression: {err}") from None
        dT = np.zeros(len(ctx.mesh.nodes))
        dT[on] = T - self.T_ref
        ctx.add_temperature_change(dT, curve=curve_json(self.curve), T_ref=self.T_ref)


@feature("temperature_field", "load", "Temperature from a heat analysis")
class TemperatureField(Feature):
    """Nodal temperatures of a case of a (transient) heat analysis on the same mesh; strain alpha (T - T_ref).

    In transient / explicit_dynamics the change acts from t = 0, times a(t) with a `curve`; with `follow_source_time` it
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
