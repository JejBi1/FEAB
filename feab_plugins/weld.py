"""FE weld: a line with a throat thickness a on the contact of two conforming parts (no weld body, no weld mesh).

The weld root is open by default (`open_root`): before the other features are discretized, the contact of the two parts
stays bonded only in a strip along each weld line (width = `width`, else the leg sqrt 2 a of a fillet weld; a butt weld
without `width` bonds the whole contact). The other contact nodes get copies for the elements of the attached part A
(`feab.mesh.split`, rule `weld_assessment.ROOT_RULE`), so the load goes from A into B only through the weld strips.
`open_root` False keeps the whole contact bonded (the earlier model). The feature checks the weld lines at the
discretization (each line must lie on the edge of the contact of the two parts), and the session command
`assess_welds` evaluates the weld from the forces of the bonded strips (`feab/post/weld_assessment.py`).
"""
from __future__ import annotations

from dataclasses import dataclass

from feab.analytic.welds import FatigueSettings
from feab.discrete import Context, DiscretizationError
from feab.model.schema import Feature, SchemaError, feature, field


@dataclass
class WeldHotSpot:
    """IIW structural hot-spot stress at the toes of a fillet weld (type "a", surface extrapolation)."""
    detail: str = field("load_carrying", choices=("load_carrying", "non_load_carrying"),
                        help="FAT 90 load-carrying / FAT 100 non-load-carrying fillet weld (IIW hot-spot table)")
    fat: float | None = field(None, unit="MPa", min=0.0, help="Hot-spot FAT (None = 90 / 100 by the detail)")
    plates: str = field("both", choices=("both", "base", "attached"), help="Toes to assess: on part B, on part A, or both")
    t_base: float | None = field(None, unit="mm", min=0.0, help="Thickness of part B at the toe (None = ray through the mesh)")
    t_attached: float | None = field(None, unit="mm", min=0.0,
                                     help="Thickness of part A at the toe (None = ray through the mesh)")
    leg: float | None = field(None, unit="mm", min=0.0, help="Weld leg on the plate (None = sqrt 2 a, equal legs)")
    points: str = field("auto", choices=("auto", "fine", "coarse"),
                        help="fine 0.4t / 1.0t, coarse 0.5t / 1.5t, auto = fine when the element size h <= 0.6 t")
    thickness_exponent: float | None = field(None, min=0.0,
                                             help="n of (25 / t)^n for t > 25 mm (None = 0.3 IIW, 0.2 EN 1993-1-9)")


@dataclass
class WeldFatigue(FatigueSettings):
    """S-N fatigue of the weld: the stresses of each assessed load case are the stress range (spectrum), or the
    differences of pairs of cases (pairs)."""
    spectrum: list[tuple[float, float]] = field(default_factory=list,
                                                help="[(fraction of the case range, cycles)]: range = case - zero")
    pairs: list[tuple[str, str, float]] = field(default_factory=list,
                                                help="[(case_a, case_b, cycles)]: range = case_a - case_b ('' = zero)")
    hot_spot: WeldHotSpot | None = None

    def validate(self) -> None:
        # no spectrum and no pairs is allowed here: the pairs can come from the command assess_welds (checked there)
        if any(not n > 0 for _, _, n in self.pairs):
            raise SchemaError("weld fatigue: the cycles of a pair must be positive")
        if any(not a for a, _, _ in self.pairs):
            raise SchemaError("weld fatigue: case_a of a pair is required")


@feature("weld", "connection", "Weld (FE line with a throat a)")
class Weld(Feature):
    """Fillet or butt weld along a line on the edge of the contact of two parts; assessed by `assess_welds`."""

    SPLITS_MESH = True                    # `feab.discrete.build` calls split_pieces before the other features

    parts: tuple[str, str] = field(help="(attached part A, base part B): the forces are those of B on A")
    a: float = field(unit="mm", min=0.0, help="Throat thickness (butt weld: the thickness of the joint)")
    lines: list[list[tuple[float, float, float]]] = field(default_factory=list, unit="mm",
                                                          help="Weld lines as polylines [[x, y, z], ...]")
    edges: list[tuple[str, str]] = field(default_factory=list,
                                         help="Weld lines as the common edge of two face selections [(face A, face B)]")
    type: str = field("fillet", choices=("fillet", "butt"),
                      help="fillet = equal legs, throat at 45 deg (a double fillet = two lines); butt = full penetration")
    segments: int = field(10, min=1, help="Segments per line")
    width: float | None = field(None, unit="mm", min=0.0,
                                help="Strip of the contact within this distance of the line (None: open root = the leg "
                                     "sqrt 2 a of a fillet, the whole contact of a butt weld; bonded root = the whole cell)")
    open_root: bool = field(True, help="Open the weld root: the contact is bonded only in the strips of the weld lines "
                                       "(False = the whole contact stays bonded)")
    tolerance: float | None = field(None, unit="mm", min=0.0,
                                    help="Distance of a line from the contact edge (None = half the element size)")
    fu: float | None = field(None, unit="MPa", min=0.0, help="None = the lower Rm of the two parts")
    fy: float | None = field(None, unit="MPa", min=0.0, help="None = the lower Re of the two parts")
    filler: str = field("", help="Filler metal name (empty = matching)")
    beta_w: float | None = field(None, min=0.0, help="None = EN 1993-1-8 table 4.1 by fy")
    gamma_M2: float = field(1.25, min=0.0)
    gamma_M0: float = field(1.0, min=0.0, help="Butt weld (the weaker part)")
    base_material: str = field("steel", choices=("steel", "other"), help="other = rows informative")
    fatigue: WeldFatigue | None = None
    name: str = field("", help="Name in the results (empty = Weld <n>)")

    def validate(self) -> None:
        if self.parts[0] == self.parts[1]:
            raise SchemaError(f"weld: the two parts must be different ({self.parts[0]!r})")
        if not self.lines and not self.edges:
            raise SchemaError("weld: give the weld line(s) as points (lines) or as the edge of two faces (edges)")
        if self.a <= 0:
            raise SchemaError("weld: the throat a must be positive")
        if any(len(ln) < 2 for ln in self.lines):
            raise SchemaError("weld: a line needs at least two points")

    def discretize(self, ctx: Context) -> None:
        from feab.post.weld_assessment import WeldError, weld_geometry
        try:
            weld_geometry(ctx, self, self.name or "weld")
        except WeldError as e:
            raise DiscretizationError(str(e)) from None

    @classmethod
    def split_pieces(cls, ctx: Context, feats: list) -> tuple[list, list[dict]]:
        """Nodes of part A to copy so that only the weld strips stay bonded (all welds of the model at once)."""
        from feab.post.weld_assessment import WeldError, open_root_pieces
        try:
            return open_root_pieces(ctx, feats)
        except WeldError as e:
            raise DiscretizationError(str(e)) from None
