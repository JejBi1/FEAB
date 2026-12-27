"""What a form shows first and what waits under "Advanced settings" (`feab.ui.forms.SchemaForm`): the fields that everybody sets
stay in sight, those with a good default for the usual task are one click away.

The key of a form: the kind of a support, load, connection ("bolt"), "settings.<analysis type>", "calc.<calculator>",
"tool.<command>", "mesh", "material", "geometry", "selection". A field that is in no list of its form is always in sight, so a new
field cannot get lost; a required field never belongs here. An optional module brings ADVANCED in its window module."""
from __future__ import annotations

from collections.abc import Iterable

from feab import modules

# key -> names of the fields, or groups (title, names[, hint]) for a long form
ADVANCED: dict[str, tuple] = {
    # ---- the model
    "mesh": (
        ("Finer mesh in places", ("face_sizes", "spheres", "part_sizes", "min_size"),
         "Smaller elements only where the stress concentrates: holes, fillets, notches. The rest keeps the element size above."),
        ("Shape of the elements", ("element", "hex_full_integration", "second_order_linear"), "The default (tet10) fits every solid."),
        ("Part of the model and cracks", ("parts", "geometry", "imprints", "cracks"),
         "Only for special tasks: a mesh of a detail, a load on a part of a face, fracture mechanics."),
        ("Mesher (for experts)", ("algorithm", "algorithm_2d", "threads", "high_order_optimize"),
         "Leave these settings as they are. Change them only when the meshing fails or takes too long.")),
    "material": (
        ("Thermal", ("alpha", "k", "cp")),
        ("Fatigue S-N curve", ("fatigue_SD", "fatigue_ND", "fatigue_k", "fatigue_k2")),
        ("Fatigue strain-life", ("en_sigma_f", "en_b", "en_eps_f", "en_c", "en_K", "en_n", "en_tau_f", "en_b0", "en_gamma_f", "en_c0",
                                 "en_k_fs", "en_sigma_y", "en_bm_s")),
        ("Plasticity", ("plastic_Et", "plastic_curve", "plastic_hardening", "plastic_kinematic_share")),
        ("Hyperelasticity", ("hyperelastic", "hyper_C10", "hyper_C01", "hyper_C20", "hyper_C30", "hyper_mu", "hyper_alpha", "hyper_D1")),
        ("Creep", ("creep_A", "creep_n", "creep_m")),
        ("Orthotropic", ("model", "E2", "E3", "nu13", "nu23", "G12", "G13", "G23", "k2", "k3", "orientation")),
        ("Ply strength", ("ply_Xt", "ply_Xc", "ply_Yt", "ply_Yc", "ply_S")),
        ("Temperature dependence", ("temperature_table",))),
    "selection": ("plane", "box", "sphere"),
    # ---- analyses
    "settings.static": ("equilibrium_tol",),
    "settings.transient_heat": ("theta", "max_substeps"),
    "settings.transient": ("alpha",),
    "settings.explicit_dynamics": ("max_substeps",),
    "settings.modal": ("base_case", "include_preload", "material_temperature"),
    "settings.harmonic": ("spacing", "method", "eta", "rayleigh_a", "rayleigh_b", "base_case"),
    "settings.random_vibration": ("spacing", "eta", "rayleigh_a", "rayleigh_b", "base_case"),
    "settings.response_spectrum": ("base_case",),
    "settings.frame_static": ("samples",),
    "settings.frame_modal": ("segments",),
    "settings.frame_buckling": ("segments", "torsion"),
    "settings.buckling": ("include_preload",),
    "settings.model_check": ("mass_tol", "cutoff_Hz"),
    "settings.nonlinear_static": (
        ("Load steps", ("sequence", "output_times", "initial_increment", "min_increment", "max_increment", "max_increments"),
         "Smaller increments help a calculation that does not converge."),
        ("Limit load and imperfection", ("limit_load", "imperfection_mode", "imperfection_amplitude")),
        ("Creep", ("creep_time", "creep_tol", "creep_max_increment")),
        ("Accuracy and speed", ("residual_tol", "equilibrium_tol", "rigid_faces", "threads"))),
    "settings.nonlinear_dynamic": (
        ("Increments", ("fixed_increments", "min_increment", "max_increment", "max_increments"),
         "Smaller increments help a calculation that does not converge."),
        ("Accuracy and speed", ("alpha", "residual_tol", "threads"))),
    "settings.shell_static": ("equilibrium_tol", "threads", "keep_files", "solver", "joint", "material_temperature"),
    "settings.shell_modal": ("threads", "keep_files", "solver", "joint", "material_temperature"),
    "settings.twod_static": ("equilibrium_tol", "threads", "keep_files", "solver"),
    "settings.twod_modal": ("threads", "keep_files", "solver", "material_temperature"),
    "settings.topology": ("penalty", "move", "tolerance", "x_min"),
    "settings.arc_length": ("max_steps", "max_iterations", "desired_iterations", "tolerance", "saved_states"),
    # ---- supports, loads, connections
    **dict.fromkeys(("force", "acceleration", "base_acceleration_history", "temperature", "heat_flux", "heat_flow", "heat_generation",
                     "uniform_temperature", "temperature_expression"), ("curve",)),
    "pressure": ("gradient", "origin", "curve"),
    "convection": ("side", "curve"),
    "radiation": ("side", "curve"),
    "contact_conductance": ("name",),
    "cavity_radiation": ("sides", "patch_size", "max_patches", "rays", "curve"),
    "solar_load": ("sides", "reflections", "divisions", "patch_size", "max_patches", "rays", "curve"),
    "temperature_field": ("follow_source_time", "curve"),
    "rotation": ("angular_acceleration",),
    "hydrostatic_pressure": ("gravity", "surface_pressure"),
    "point_mass": ("inertia", "behavior"),
    "remote_force": ("behavior", "csys", "curve"),
    "frame_support": ("springs",),
    "bolt": (
        ("Shape and mass of the bolt", ("pitch", "shank", "washer_head", "washer_nut", "fittings", "density", "alpha")),
        ("Checks of the joint", ("clamp_min", "slip_F_Q", "mu_T", "q_F", "k_peak", "k_random", "clamp_phi"),
         "Limits that the bolt assessment checks after the calculation."),
        ("Preload case", ("preload_case",))),
    "contact": ("stiffness", "name"),
    "compression_only_support": ("stiffness", "name"),
    "tied": ("tolerance", "name"),
    "weld": (
        ("Root and contact of the weld", ("segments", "width", "tolerance", "open_root", "root_contact", "root_mu", "root_stiffness")),
        ("Strength and factors", ("fu", "fy", "filler", "beta_w", "gamma_M2", "gamma_M0", "base_material"),
         "Empty strengths come from the materials of the two parts."),
        ("Fatigue", ("fatigue",))),
    "probe": ("location", "tolerance"),
    # ---- calculators
    "calc.section": ("density",),
    "calc.beam": ("axis", "settlement", "shear", "G", "nu", "A_s", "points", "diagram"),
    "calc.continuous_beam": ("axis", "settlement", "points", "diagram"),
    "calc.curved_beam": ("radial",),
    "calc.column": (
        ("Buckling mode and partial factor", ("axis", "beta", "gamma_M1")),
        ("Shear deformation", ("shear", "G", "nu", "A_s")),
        ("Tetmajer", ("tetmajer", "tet_a", "tet_b", "tet_c", "lambda_p", "sigma_p", "lambda_0"))),
    "calc.ring": ("axis", "axial", "shear", "A", "A_s", "G", "nu"),
    "calc.bolt_joint": (
        ("Dimensions of the joint", ("pitch", "d_W", "d_W_nut", "d_h", "D_A", "shank")),
        ("Materials and thread", ("bolt_material", "E_M", "p_G", "rolled", "nut_class", "nut_style", "m_engaged", "Rm_M", "Rm_max",
                                  "tau_ratio_M")),
        ("Friction and tightening", ("mu_G", "mu_K", "q_F", "nu", "f_Z", "roughness")),
        ("More loads", ("F_A_min", "M_b", "F_K_req", "dT", "load_introduction", "load_introduction_table")),
        ("Safety factors and Eurocode", ("S_G_min", "S_D_min", "en1993"))),
    "calc.bolt_group": ("centre", "d_h", "head", "en1993"),
    "calc.weld": ("ref", "beta_w", "gamma_M2", "filler", "base_material", "fatigue"),
    "calc.damping": (),
    "calc.plate": (
        ("Position of the load", ("q_from", "q_to", "rings", "load_radius", "x0", "y0", "u", "v")),
        ("Material and list of points", ("nu", "rho", "points"))),
    "calc.natural_frequency": ("nu", "mass_per_length", "tip_mass", "tip_inertia", "f_required"),
    "calc.torsion_section": ("terms",),
    "calc.beam_torsion": ("axis", "nu", "G", "criterion", "points", "diagram"),
    # ---- tools
    "tool.error_estimate": ("top",),
    "tool.convergence": ("ratio", "refine"),
    "tool.hotspots": ("radius", "largest", "parts", "exclude", "exclude_distance"),
    "tool.steel_check": ("gamma_M0", "gamma_M1"),
    "tool.en1990_combinations": ("gamma_G_sup", "gamma_G_inf", "gamma_Q"),
    "tool.set_case_category": ("exclusive",),
    "tool.envelope": ("top",),
    "tool.path_results": ("points",),
    "tool.refine_hot_spots": ("radius", "size"),
    "tool.adapt_mesh": ("spheres", "factor"),
}

# a line above the first fields
HINTS = {"mesh": "Smaller elements give a more accurate result and a longer calculation. For a first run take 1/3 to 1/2 of the "
                 "thinnest wall.",
         "csys": "Click a flat face, a hole, an edge or a point in the model (Shift adds more), then the button. The first face or "
                 "edge gives the z axis, the next one the x axis, a point the origin."}

# fields that count only with some values of another field: hidden otherwise, unless they hold a value of their own.
# hex20 is a structured mesh: the settings of the free tetrahedral mesh do nothing there, or the mesher refuses them.
SHOWN_IF: dict[str, dict[str, tuple[str, tuple]]] = {
    "mesh": {"hex_full_integration": ("element", ("hex20",)),
             **{k: ("element", ("tet10",)) for k in ("curvature_elements", "min_size", "face_sizes", "spheres", "imprints", "algorithm",
                                                     "algorithm_2d", "high_order_optimize")}},
    "geometry": {"path": ("kind", ("step", "mesh")), "feature_angle": ("kind", ("mesh",)), "boxes": ("kind", ("boxes",)),
                 "display_quality": ("kind", ("step",)), "min_feature": ("kind", ("step",))},
}

# keys of the forms whose advanced part the user left open: it opens again with the next form of that kind (until the program ends)
OPENED: set[str] = set()


def groups_of(key: str, basic: Iterable[str] = ()) -> list[tuple[str, list[str], str]] | None:
    """The advanced fields of a form as [(title, names, hint)], one group without a title for a short list; None = the form is not
    listed. `basic` = fields that matter here, so they stay in sight."""
    found = ADVANCED.get(key)
    if found is None:
        found = modules.advanced().get(key)
    if found is None:
        return None
    if found and isinstance(found[0], str):
        found = (("", found),)
    out = []
    for title, names, *hint in found:
        if names := [n for n in names if n not in basic]:
            out.append((title, names, hint[0] if hint else ""))
    return out
