"""What the settings of the analysis types mean and their units: `analysis_types` gives them to the forms of the window and to
the MCP clients (`settings_help`, `settings_units`).

`HELP` has one text per setting name; an analysis type where the setting means something else gives its own text in
SETTINGS_HELP (and its unit in SETTINGS_UNITS), as every type of an optional module does. Every setting needs a text
(`tests/test_ui_labels.py`); its Czech translation is in `feab/ui/data/cs.json`."""
from __future__ import annotations

_THREADS = "Number of CPU threads of CalculiX. 0 = half of the processor cores."
_YES = "1 = yes, 0 = no."

HELP: dict[str, str] = {
    "equilibrium_tol": "Largest allowed imbalance between the loads and the reactions, relative to their sum. A larger one is an "
                       "error and gives no result; the message names the nodes with the largest residual.",
    "residual_tol": "When the Newton iteration of CalculiX counts as converged: the largest residual force relative to the "
                    "mean force. Smaller = more accurate and slower.",
    "end_time": "Time at the end of the analysis; it starts at t = 0.",
    "dt": "Time between two steps. The end time must be a whole number of steps.",
    "frames": "How many evenly spaced states of the whole model are saved for the pictures and the animation.",
    "max_substeps": "Safety limit: the explicit method splits every time step into shorter stable ones; more of them than this is "
                    "an error (use a coarser mesh or the implicit method).",
    "rayleigh_a": "Rayleigh damping C = a M + b K: the part proportional to the mass. It damps the low frequencies most.",
    "rayleigh_b": "Rayleigh damping C = a M + b K: the part proportional to the stiffness. It damps the high frequencies most.",
    "alpha": "Numerical damping of the time integration (HHT), from -1/3 to 0. 0 = none; a negative value damps the highest "
             "frequencies of the mesh.",
    "modes": "How many of the lowest modes are calculated. The rigid-body modes of a free body come in addition.",
    "base_case": "Name of the load case of the linked static analysis that gives the prestressed state. Empty = its only load case.",
    "include_preload": "The state of the linked static analysis contains the preload of the bolts. " + _YES,
    "material_temperature": "Temperature of all parts for the materials that depend on temperature. It gives no thermal strain. "
                            "Empty = the constants of the material.",
    "points": "Number of frequencies between the lowest and the highest one.",
    "spacing": "Logarithmic: the same number of frequencies per octave. Linear: the same distance in Hz.",
    "damping": "Damping of every mode as a ratio to the critical damping, for example 0.02 = 2 %.",
    "eta": "Structural damping: the loss factor of the stiffness K (1 + i η). At a resonance it equals twice the damping ratio.",
    "segments": "Elements on every straight member. More of them give more accurate higher modes.",
    "min_increment": "Smallest increment as a fraction of a step (the time of a step is 1). A calculation that needs a smaller one stops.",
    "max_increment": "Largest increment as a fraction of a step (the time of a step is 1).",
    "max_increments": "Largest number of increments in one step. A step that needs more stops with an error.",
    "plasticity": "Materials with a yield strength or a hardening curve yield. 0 = every material stays elastic.",
    "nlgeom": "Large displacements and rotations (NLGEOM): the equilibrium holds on the deformed shape. " + _YES + " Hyperelastic "
              "materials and kinematic hardening switch it on themselves.",
    "threads": _THREADS,
    "keep_files": "The input and result files of CalculiX stay on the disk after the calculation. " + _YES,
    "beams": "The members of the frame model join the shells and solids as beams. " + _YES,
    "solver": "FEAB = the solver of this program. CalculiX = an independent program, for example to check the result.",
    "joint": "Connection of the shells and beams to a solid. Hinge: the solid does not hold their rotation. Rigid: the rotation is tied "
             "to the solid (solver FEAB only).",
    "failure_criterion": "Criterion that decides which ply of a layered shell fails first.",
    "kind": "Axisymmetric: a body of revolution, x = the radius, y = the axis. Plane stress: a thin plate. Plane strain: a long body "
            "that cannot extend along its length.",
    "thickness": "Thickness of the plane model out of the plane x-y. An axisymmetric model does not use it.",
}

UNITS: dict[str, str] = {
    "end_time": "s", "dt": "s", "time_step": "s", "output_interval": "s", "rayleigh_a": "1/s", "rayleigh_b": "s",
    "initial_temperature": "degC", "material_temperature": "degC", "T_ref": "degC", "f_min": "Hz", "f_max": "Hz", "cutoff_Hz": "Hz",
    "target_mass": "t", "target_cg_x": "mm", "target_cg_y": "mm", "target_cg_z": "mm", "cg_tol": "mm", "thickness": "mm",
    "imperfection_amplitude": "mm", "creep_time": "s", "filter_radius": "mm", "max_displacement": "mm",
}

# the settings whose meaning belongs to one analysis type (the type's own SETTINGS_HELP goes before these)
OF_TYPE: dict[str, dict[str, str]] = {
    "transient_heat": {
        "theta": "1 = implicit, backward Euler (safe choice). 0.5 = Crank-Nicolson: more accurate, but it can oscillate after a "
                 "sudden change. 0 = explicit: no equations are solved, short steps.",
        "initial_temperature": "Temperature of the whole model at t = 0.",
    },
    "explicit_dynamics": {
        "dt": "Time between two saved points of the history. The program splits it into shorter stable steps by itself.",
    },
    "modal": {
        "base_case": "Prestressed vibration: the load case of the linked static analysis whose stress changes the stiffness. Empty = "
                     "its only load case. Without the link the setting has no effect.",
    },
    "buckling": {
        "modes": "How many of the lowest load factors and buckling shapes are calculated.",
        "base_case": "Load case of the linked static analysis whose loads the load factor multiplies. Empty = its only load case.",
        "include_preload": "The preload of the bolts is a constant part of the state, the load factor multiplies only the load case. "
                           "0 = the load case alone.",
    },
    "harmonic": {
        "f_min": "Start of the frequency range.",
        "f_max": "End of the frequency range.",
        "method": "Mode superposition: fast, from the linked modal analysis. Direct: the full equations at every frequency; exact, "
                  "slower, and it knows only the structural and Rayleigh damping.",
        "base_case": "Models with bolts: the load case of the linked static analysis the response is added to. Empty = the preload alone.",
    },
    "random_vibration": {
        "f_min": "Start of the frequency range. 0 = the first frequency of the PSD table.",
        "f_max": "End of the frequency range. 0 = the last frequency of the PSD table.",
        "points": "Number of frequencies of the basic grid. More points are added around every natural frequency.",
        "base_case": "Models with bolts: the load case of the linked static analysis the response is added to. Empty = the preload alone.",
    },
    "response_spectrum": {
        "combination": "How the peaks of the modes are combined. SRSS: the root of the sum of the squares, for well separated modes. CQC: "
                       "also for modes with close frequencies.",
        "damping": "Damping ratio for the combination CQC. The shock spectrum already contains the damping of the response.",
        "base_case": "Models with bolts: the load case of the linked static analysis the response is added to. Empty = the preload alone.",
    },
    "frame_static": {
        "samples": "Number of points on every member where the internal forces and the deflection are drawn.",
    },
    "frame_buckling": {
        "modes": "How many of the lowest load factors and buckling shapes are calculated.",
        "segments": "Elements on every straight member. More of them give a more accurate load factor.",
        "torsion": "Also the effect of the axial force on the torsion of a member (St. Venant). " + _YES,
    },
    "model_check": {
        "free_modes": "How many elastic modes of the unsupported model are calculated besides the 6 rigid-body ones.",
        "target_mass": "Expected mass of the model (1 kg = 0.001 t). 0 = not checked.",
        "mass_tol": "Allowed relative difference from the target mass, for example 0.01 = 1 %.",
        "target_cg_x": "Expected x coordinate of the centre of gravity. Checked only with a tolerance above 0.",
        "target_cg_y": "Expected y coordinate of the centre of gravity. Checked only with a tolerance above 0.",
        "target_cg_z": "Expected z coordinate of the centre of gravity. Checked only with a tolerance above 0.",
        "cg_tol": "Allowed distance of the centre of gravity from the target. 0 = not checked.",
        "cutoff_Hz": "Highest frequency of the load analysis. The linked modal analysis must reach 1.5 times as high. 0 = not checked.",
    },
    "nonlinear_static": {
        "imperfection_mode": "Number of the mode of the linked buckling or modal analysis that gives the shape of the imperfection.",
        "imperfection_amplitude": "The nodes are moved by the shape of the mode; this is the largest movement. 0 = the perfect geometry.",
        "creep_time": "After every step the loads stay for this time and the materials creep. 0 = no creep.",
        "creep_tol": "Largest difference of the creep strain within one increment. Smaller = more accurate and slower.",
        "creep_max_increment": "Largest increment of the creep as a fraction of the creep time.",
    },
    "nonlinear_dynamic": {
        "time_step": "First time increment; with fixed increments every one.",
        "output_interval": "Time between two saved states. 0 = every increment.",
        "fixed_increments": "1 = every increment has the length of the time step. 0 = the program chooses the length by the convergence.",
        "min_increment": "Smallest time increment [s]. 0 = a thousandth of the time step.",
        "max_increment": "Largest time increment [s]. 0 = the time step.",
        "max_increments": "Largest number of increments of the calculation. More of them stop it.",
    },
    "twod_static": {
        "T_ref": "Temperature without thermal strain; a temperature load is a change from it.",
    },
    "topology": {
        "volume_fraction": "Part of the volume that stays, for example 0.4 = 40 % of the material.",
        "penalty": "How strongly intermediate densities are suppressed. 3 is the usual value.",
        "filter_radius": "Smallest size of the details; it removes the checkerboard pattern. 0 = 1.5 times the element size.",
        "iterations": "Largest number of iterations.",
        "move": "Largest change of the density of an element in one iteration.",
        "tolerance": "The optimization ends when the density of no element changes by more than this.",
        "x_min": "Density of an empty element. It must be above 0, else the stiffness matrix would be singular.",
        "keep_boundary": "Elements at the supports and at the loads stay full. " + _YES,
    },
    "arc_length": {
        "initial_increment": "Load factor of the first step. The length of the next steps follows from the convergence.",
        "load_factor_max": "The calculation ends when the load reaches this multiple of the load case.",
        "max_steps": "The calculation ends after this number of steps.",
        "max_iterations": "Largest number of iterations of one step. A step that needs more is repeated with half the length.",
        "desired_iterations": "The length of the steps adapts so that a step takes about this number of iterations.",
        "tolerance": "When a step counts as converged: the largest residual force relative to the load.",
        "max_displacement": "The calculation ends when a displacement exceeds this value. 0 = no limit.",
        "saved_states": "Largest number of saved states. The first, the last and the limit points are always saved.",
    },
}


# the settings that are only on or off: a number 1 or 0 in the project and in the commands, a check box in the forms
SWITCHES = frozenset({"include_preload", "torsion", "plasticity", "nlgeom", "limit_load", "fixed_increments", "keep_files", "beams", "keep_boundary"})


def switches_of(module) -> list[str]:
    """The on/off settings of an analysis type: those of this file and its own ones (SWITCHES)."""
    own = SWITCHES | set(getattr(module, "SWITCHES", ()))
    return [k for k in module.SETTINGS if k in own]


def of_type(kind: str, module) -> tuple[dict[str, str], dict[str, str]]:
    """(help texts, units) of the settings of an analysis type: its own ones, else those of this file."""
    own = {**HELP, **OF_TYPE.get(kind, {}), **getattr(module, "SETTINGS_HELP", {})}
    units = {**UNITS, **getattr(module, "SETTINGS_UNITS", {})}
    return ({k: own[k] for k in module.SETTINGS if k in own}, {k: units[k] for k in module.SETTINGS if k in units})
