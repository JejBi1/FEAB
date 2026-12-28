"""Analysis types. Each module declares PHYSICS, SETTINGS (name -> default, None = required), Results and
`solve(dm, budget_gb=, precision=, threads=)` that runs inside the compute worker process. EXCITATIONS (optional,
default none) = the base excitation features (sine_base, random_base, shock_base, base_acceleration_history) that the
type uses; the session refuses an excitation feature in an analysis type that does not declare it. SETTINGS_HELP and
SETTINGS_UNITS (name -> text, unit) explain the settings that `_settings_help` does not (see `settings_texts`).

Time integration exists in both forms: implicit (one factorization, any step: `transient_heat` theta >= 0.5,
`transient`) and explicit (no factorization, step below the stability limit: `transient_heat` theta = 0,
`explicit_dynamics`).

Frame types (`frame_static`, `frame_modal`, `frame_buckling`) need no mesh: they declare SOLVES_PROJECT = True and
`solve_project(project, analysis, settings, inputs, budget_gb=)`, run in the main process on the frame model.

An optional module (`feab.modules`) brings types of its own with the same interface; its GROUP = (key, title) names the group
of the picker, NO_LOADS = True says that the type needs no load."""
from feab import discrete, modules
from feab.analyses import (explicit_dynamics, frame_buckling, frame_modal, frame_static, harmonic, heat, modal, random_vibration,
                           response_spectrum, static, transient, transient_heat)
from feab.analyses import buckling
from feab.analyses import model_check
from feab.analyses import nonlinear_static
from feab.analyses import nonlinear_dynamic
from feab.analyses import shell_modal, shell_static
from feab.analyses import twod_modal, twod_static
from feab.analyses import topology
from feab.analyses import arc_length
from feab.analyses import _settings_help

TYPES = {"static": static, "heat": heat, "transient_heat": transient_heat, "transient": transient,
         "explicit_dynamics": explicit_dynamics, "modal": modal, "harmonic": harmonic, "random_vibration": random_vibration,
         "response_spectrum": response_spectrum, "frame_static": frame_static, "frame_modal": frame_modal,
         "frame_buckling": frame_buckling, "buckling": buckling,
         "model_check": model_check,
         "nonlinear_static": nonlinear_static, "nonlinear_dynamic": nonlinear_dynamic, "shell_static": shell_static, "shell_modal": shell_modal,
         "twod_static": twod_static, "twod_modal": twod_modal, "topology": topology,
         "arc_length": arc_length}
_ADDED = {k: m for k, m in modules.analysis_modules().items() if k not in TYPES}        # a module cannot replace an own type
TYPES.update(_ADDED)


def temperature_coverage(project, a) -> str | None:
    """None when analysis `a` evaluates its temperature-dependent materials at a known temperature, else why not (the
    check_setup warning; `_temperature.coverage`)."""
    from feab.analyses._temperature import coverage
    return coverage(project, a)


def settings_texts(kind: str) -> tuple[dict[str, str], dict[str, str]]:
    """(what the settings of an analysis type mean, their units): {setting: text}, {setting: unit}."""
    return _settings_help.of_type(kind, TYPES[kind])


def switches_of(module) -> list[str]:
    """The settings of an analysis type that are only on (1) or off (0)."""
    return _settings_help.switches_of(module)


def capabilities_of(kind: str) -> frozenset[str]:
    """What an analysis type takes from the discretization (`feab.discrete.build`): "constraints" (constraint equations between
    nodes: bolts), "probes", "hex20" (a hex20 / wedge15 mesh: the types that run in CalculiX), "temperature_field" (evaluates
    temperature-dependent materials on the temperature field of its loads) and "temperature_own" (handles the temperature
    tables itself: no warning of `feab.discrete.build`), "contacts" (contact pairs, compression-only supports: the CalculiX
    nonlinear types), "varying_mass" (the design changes the mass: no loads by the mass), "case_values" (the value of a held DOF per load case: the step-wise nonlinear static)."""
    mod = TYPES.get(kind)
    return frozenset(name for name, flag in (("constraints", "CONSTRAINTS"), ("probes", "PROBES"), ("hex20", "HEX20"),
                                             ("contacts", "CONTACTS"), ("case_values", "CASE_VALUES"),
                                             ("temperature_field", "TEMPERATURE_FIELD"), ("temperature_own", "TEMPERATURE_OWN"),
                                             ("varying_mass", "VARYING_MASS"))
                     if getattr(mod, flag, False))


discrete.CAPABILITIES.update({kind: capabilities_of(kind) for kind in TYPES})      # `feab.discrete` knows no analysis type

# groups of the "add analysis" picker (the window translates the titles)
GROUPS = {"statics_heat": ("Statics and heat", ("static", "heat", "transient_heat", "buckling", "nonlinear_static",
                                                "arc_length", "topology")),
          "dynamics": ("Dynamics and vibration", ("modal", "harmonic", "random_vibration", "response_spectrum", "transient",
                                                  "explicit_dynamics", "nonlinear_dynamic")),
          "frames": ("Frames and bars", ("frame_static", "frame_modal", "frame_buckling")),
          "shells": ("Shells", ("shell_static", "shell_modal")),
          "twod": ("2D sections", ("twod_static", "twod_modal")),
          "checks": ("Model checks", ("model_check",))}
for _kind, _mod in _ADDED.items():
    _key, _title = getattr(_mod, "GROUP", ("other", "Other"))
    GROUPS[_key] = (GROUPS.get(_key, (_title, ()))[0], (*GROUPS.get(_key, (_title, ()))[1], _kind))


def excitations_of(kind: str) -> frozenset[str]:
    """Base excitation features that an analysis type uses (empty for most types)."""
    return frozenset(getattr(TYPES.get(kind), "EXCITATIONS", ()))


def excitation_kinds() -> frozenset[str]:
    """Every base excitation feature that some analysis type uses."""
    return frozenset().union(*(excitations_of(k) for k in TYPES))


def users_of(excitation: str) -> list[str]:
    """Analysis types that use an excitation feature."""
    return [k for k in TYPES if excitation in excitations_of(k)]


def physics_of(project, a) -> str:
    """The physics of an analysis: that of its type, "shell" for a response analysis on a `shell_modal` basis."""
    mod = TYPES.get(a.type)
    src = a.links.get(getattr(mod, "SHELL_BASIS", ""))
    if src is not None and any(x.name == src and x.type == "shell_modal" for x in project.analyses):
        return "shell"
    return getattr(mod, "PHYSICS", "structural")


def group_of(kind: str) -> str:
    return next((g for g, (_, kinds) in GROUPS.items() if kind in kinds), "other")
