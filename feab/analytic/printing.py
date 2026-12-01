"""Equivalent material of an FDM (fused deposition) printed part: perimeter walls of the solid filament, an infill of a
relative density and a pattern, and the weaker bond across the layers (build direction z).

Smeared model (an estimate for the design of printed parts, not a homogenization):
- infill stiffness E_inf = C E rho^n (Gibson-Ashby form) with the pattern factors (C, n) in the layer plane and along z;
- solid share of the section phi = min(1, 2 n_walls w / T) (perimeters on both sides of a wall of thickness T);
- in the layer plane E_xy = E (phi + (1 - phi) C_xy rho^n_xy) (walls and infill in parallel);
- along the build direction E_z = k_z E (phi + (1 - phi) C_z rho^n_z), k_z = the interlayer stiffness factor;
- strengths X = Rm (phi + (1 - phi) rho^n_xy) in the plane, Z = k_zs Rm (phi + (1 - phi) rho^n_z) across the layers;
- density rho_eff = rho_filament (phi + (1 - phi) rho); Poisson's ratios the filament's, G = E / (2 (1 + nu)) per plane.
The result `material` holds the fields of an orthotropic material (axis 3 = the build direction): `add_material(name,
**material, orientation=<a coordinate system whose z is the build direction>)`.
"""
from __future__ import annotations

from feab.analytic.checks import check_item
from feab.analytic.registry import calculator
from feab.model.schema import field as sfield

# pattern -> ((C_xy, n_xy), (C_z, n_z)); estimates of the Gibson-Ashby form (not verified against tests of the pattern)
PATTERNS = {"rectilinear": ((0.5, 1.0), (1.0, 1.0)), "grid": ((0.5, 1.0), (1.0, 1.0)), "triangles": ((1 / 3, 1.0), (1.0, 1.0)),
            "gyroid": ((1.0, 2.0), (1.0, 2.0)), "honeycomb": ((1.5, 3.0), (1.0, 1.0))}


def fdm_properties(E: float, nu: float, rho: float, Rm: float, infill: float, pattern: str, walls: int, line_width: float,
                   T: float, k_z: float = 0.75, k_zs: float = 0.5) -> dict:
    (cxy, nxy), (cz, nz) = PATTERNS[pattern]
    phi = min(1.0, 2 * walls * line_width / T)
    rel_xy = phi + (1 - phi) * cxy * infill ** nxy
    rel_z = phi + (1 - phi) * cz * infill ** nz
    Exy, Ez = E * rel_xy, k_z * E * rel_z
    mat = {"model": "orthotropic", "E": Exy, "E2": Exy, "E3": Ez, "nu": nu, "nu13": nu, "nu23": nu,
           "G12": Exy / (2 * (1 + nu)), "G13": Ez / (2 * (1 + nu)), "G23": Ez / (2 * (1 + nu)),
           "rho": rho * (phi + (1 - phi) * infill)}
    X = Rm * (phi + (1 - phi) * infill ** nxy)
    Z = k_zs * Rm * (phi + (1 - phi) * infill ** nz)
    if Rm > 0:
        mat["Rm"] = min(X, Z)
    return {"solid_share": phi, "E_xy": Exy, "E_z": Ez, "strength_xy": X, "strength_z": Z, "density": mat["rho"],
            "material": mat}


@calculator("fdm_print", "3D printed part (FDM): equivalent orthotropic material")
class FdmPrintCalc:
    """Equivalent stiffness, strength and density of an FDM printed wall of thickness T: perimeters, infill density and
    pattern, the weaker bond across the layers; the result `material` is ready for add_material (orthotropic, axis 3 =
    the build direction)."""
    E: float = sfield(unit="MPa", min=0.0, help="filament modulus (e.g. PLA 3500, PETG 2100, ABS 2200)")
    T: float = sfield(unit="mm", min=0.0, help="thickness of the wall / part section")
    nu: float = sfield(0.35, min=0.0, max=0.49)
    rho: float = sfield(1.24e-9, unit="t/mm^3", min=0.0, help="filament density")
    Rm: float = sfield(0.0, unit="MPa", min=0.0, help="filament tensile strength (0 = not given)")
    infill: float = sfield(0.2, min=0.0, max=1.0, help="relative infill density")
    pattern: str = sfield("grid", choices=tuple(PATTERNS))
    walls: int = sfield(2, min=0, help="number of perimeters")
    line_width: float = sfield(0.45, unit="mm", min=0.0, help="extrusion width")
    k_z: float = sfield(0.75, min=0.0, max=1.0, help="stiffness across the layers / in the plane (estimate)")
    k_zs: float = sfield(0.5, min=0.0, max=1.0, help="strength across the layers / in the plane (estimate)")

    def run(self) -> dict:
        r = fdm_properties(self.E, self.nu, self.rho, self.Rm, self.infill, self.pattern, self.walls, self.line_width,
                           self.T, self.k_z, self.k_zs)
        full = fdm_properties(self.E, self.nu, self.rho, self.Rm, 1.0, "rectilinear", 0, self.line_width, self.T, 1.0, 1.0)
        warns = ["estimate: the infill factors of the pattern and the layer factors are typical values, not tests of "
                 "your printer and material; the strength across the layers governs a part loaded along z"]
        if r["solid_share"] >= 1.0:
            warns.append("the perimeters fill the whole thickness: the infill does not matter for this wall")
        checks = [check_item("full rectilinear infill, no layer factor: E_z / E - 1", full["E_z"] / self.E - 1, 1e-12)]
        return {"results": r, "units": {"E_xy": "MPa", "E_z": "MPa", "strength_xy": "MPa", "strength_z": "MPa",
                                        "density": "t/mm^3", "solid_share": "-"},
                "method": ["phi = min(1, 2 walls w / T)", "E_xy = E (phi + (1 - phi) C_xy rho^n_xy)",
                           "E_z = k_z E (phi + (1 - phi) C_z rho^n_z)", "X = Rm (phi + (1 - phi) rho^n_xy), Z = k_zs Rm (...)"],
                "validity": {"theory": "smeared estimate (walls and infill in parallel, Gibson-Ashby infill); not for "
                                       "local stresses at the infill cells or the seams"}, "warnings": warns,
                "self_check": checks}
