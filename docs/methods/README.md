# FEAB method documentation / Dokumentace metod FEAB

[English](#english) · [Česky](#česky)

## English

What each solver, analysis type and calculator of FEAB does, why, and with which limits. How to use the program:
[user guide](../guide/README.md). An entry has the name that the program uses in commands and in the project file.

| Topic | Entries |
|---|---|
| [Statics, heat, topology](en/analyses_statics.md) | [static](en/analyses_statics.md#static) · [heat](en/analyses_statics.md#heat) · [transient_heat](en/analyses_statics.md#transient_heat) · [topology](en/analyses_statics.md#topology) |
| [Vibration, response in time, model check](en/analyses_dynamics.md) | [modal](en/analyses_dynamics.md#modal) · [harmonic](en/analyses_dynamics.md#harmonic) · [random_vibration](en/analyses_dynamics.md#random_vibration) · [response_spectrum](en/analyses_dynamics.md#response_spectrum) · [transient](en/analyses_dynamics.md#transient) · [explicit_dynamics](en/analyses_dynamics.md#explicit_dynamics) · [model_check](en/analyses_dynamics.md#model_check) · [probes](en/analyses_dynamics.md#probes) |
| [Frames](en/analyses_frames.md) | [frame_static](en/analyses_frames.md#frame_static) · [frame_modal](en/analyses_frames.md#frame_modal) · [frame_buckling](en/analyses_frames.md#frame_buckling) |
| [Buckling and nonlinear analyses](en/analyses_nonlinear.md) | [buckling](en/analyses_nonlinear.md#buckling) · [nonlinear_static](en/analyses_nonlinear.md#nonlinear_static) · [nonlinear_dynamic](en/analyses_nonlinear.md#nonlinear_dynamic) · [arc_length](en/analyses_nonlinear.md#arc_length) |
| [Shells, shells with solids and beams](en/shells.md) | [shell_static](en/shells.md#shell_static) · [shell_modal](en/shells.md#shell_modal) · [shell_layup](en/shells.md#shell_layup) · [mixed_model](en/shells.md#mixed_model) · [mixed_model_beams](en/shells.md#mixed_model_beams) · [shell_heat](en/shells.md#shell_heat) · [shell_response](en/shells.md#shell_response) · [mixed_model_own](en/shells.md#mixed_model_own) |
| [2D sections](en/twod.md) | [twod_static](en/twod.md#twod_static) · [twod_modal](en/twod.md#twod_modal) |
| [Supports and loads](en/loads.md) | [remote_force](en/loads.md#remote_force) · [remote_support](en/loads.md#remote_support) · [cylindrical_support](en/loads.md#cylindrical_support) · [elastic_support](en/loads.md#elastic_support) · [compression_only_support](en/loads.md#compression_only_support) · [point_mass](en/loads.md#point_mass) · [surface_mass](en/loads.md#surface_mass) · [rotation](en/loads.md#rotation) · [hydrostatic_pressure](en/loads.md#hydrostatic_pressure) · [pressure](en/loads.md#pressure) · [bearing_load](en/loads.md#bearing_load) · [force](en/loads.md#force) · [cyclic_symmetry](en/loads.md#cyclic_symmetry) |
| [Bolts, tied meshes, welds in the mesh](en/connections.md) | [bolt](en/connections.md#bolt) · [bolt_assessment](en/connections.md#bolt_assessment) · [bolt_clamp](en/connections.md#bolt_clamp) · [tied](en/connections.md#tied) · [weld](en/connections.md#weld) |
| [Links between analyses](en/links.md) | [temperature_field](en/links.md#temperature_field) · [basis](en/links.md#basis) · [supports_inheritance](en/links.md#supports_inheritance) · [base_state](en/links.md#base_state) · [named_meshes](en/links.md#named_meshes) · [mesh_transfer](en/links.md#mesh_transfer) |
| [Work with results](en/results.md) | [combinations](en/results.md#combinations) · [envelope](en/results.md#envelope) · [path_results](en/results.md#path_results) · [section_force](en/results.md#section_force) · [error_estimate](en/results.md#error_estimate) · [submodel_boundary](en/results.md#submodel_boundary) · [plasticity_assessment](en/results.md#plasticity_assessment) · [sine_assessment](en/results.md#sine_assessment) · [steel_check](en/results.md#steel_check) |
| [Calculators: sections, beams, columns](en/analytic_members.md) | [section](en/analytic_members.md#section) · [profile_data](en/analytic_members.md#profile_data) · [shear_areas](en/analytic_members.md#shear_areas) · [torsion_section](en/analytic_members.md#torsion_section) · [beam](en/analytic_members.md#beam) · [continuous_beam](en/analytic_members.md#continuous_beam) · [curved_beam](en/analytic_members.md#curved_beam) · [beam_torsion](en/analytic_members.md#beam_torsion) · [column](en/analytic_members.md#column) · [ring](en/analytic_members.md#ring) · [natural_frequency](en/analytic_members.md#natural_frequency) · [damping](en/analytic_members.md#damping) |
| [Calculators: bolts, welds, plates](en/analytic_joints.md) | [bolt_joint](en/analytic_joints.md#bolt_joint) · [bolt_group](en/analytic_joints.md#bolt_group) · [fastener_data](en/analytic_joints.md#fastener_data) · [weld](en/analytic_joints.md#weld) · [plate](en/analytic_joints.md#plate) |
| [Inside the solver: elements, loads, mass, checks](en/kernel.md) | [tet10](en/kernel.md#tet10) · [hex20](en/kernel.md#hex20) · [orthotropic_material](en/kernel.md#orthotropic_material) · [temperature_dependent_material](en/kernel.md#temperature_dependent_material) · [constraint_elimination](en/kernel.md#constraint_elimination) · [rigid_body_elimination](en/kernel.md#rigid_body_elimination) · [load_integration](en/kernel.md#load_integration) · [recovery](en/kernel.md#recovery) · [heat_conduction](en/kernel.md#heat_conduction) · [convection_film](en/kernel.md#convection_film) · [contact_conductance](en/kernel.md#contact_conductance) · [radiation_film](en/kernel.md#radiation_film) · [cavity_radiation](en/kernel.md#cavity_radiation) · [solar_load](en/kernel.md#solar_load) · [thermal_strain](en/kernel.md#thermal_strain) · [mass](en/kernel.md#mass) · [element_blocks](en/kernel.md#element_blocks) · [memory_plan_precision](en/kernel.md#memory_plan_precision) · [equilibrium_checks](en/kernel.md#equilibrium_checks) · [mesh_convergence](en/kernel.md#mesh_convergence) · [mesh_quality](en/kernel.md#mesh_quality) |
| [Solvers and the mesher](en/solvers.md) | [rslab](en/solvers.md#rslab) · [superlu](en/solvers.md#superlu) · [arpack](en/solvers.md#arpack) · [lapack](en/solvers.md#lapack) · [calculix](en/solvers.md#calculix) · [gmsh](en/solvers.md#gmsh) · [local_refinement](en/solvers.md#local_refinement) |

Every entry has the same subsections:

| Subsection | Content |
|---|---|
| Purpose | What the method calculates and for which task. |
| Method | The equations. |
| Why this option | The alternatives and why FEAB does not use them. |
| Internal procedure | Defaults, assumptions, limits, tolerances; what the user does not see. |
| Checks | The self-checks of the program and the limits at which it stops. |
| Validation | The tests that prove the method, with their tolerances. |
| Sources | Papers, standards, books, software documents. |

- A source marked "(not verified)" was not confirmed by a search; all others were compared with a bibliographic record or the page
  of the publisher.
- Units: mm, N, t, s, MPa; heat in degC, W, W/m^2, W/(m K), J/(kg K).

## Česky

Co dělá každý řešič, typ analýzy a kalkulátor FEABu, proč a v jakých mezích. Jak program používat:
[uživatelská příručka](../guide/README.md). Heslo má název, který program používá v příkazech a v souboru projektu.

| Téma | Hesla |
|---|---|
| [Statika, teplo, topologie](cs/analyses_statics.md) | [static](cs/analyses_statics.md#static) · [heat](cs/analyses_statics.md#heat) · [transient_heat](cs/analyses_statics.md#transient_heat) · [topology](cs/analyses_statics.md#topology) |
| [Kmitání, odezva v čase, kontrola modelu](cs/analyses_dynamics.md) | [modal](cs/analyses_dynamics.md#modal) · [harmonic](cs/analyses_dynamics.md#harmonic) · [random_vibration](cs/analyses_dynamics.md#random_vibration) · [response_spectrum](cs/analyses_dynamics.md#response_spectrum) · [transient](cs/analyses_dynamics.md#transient) · [explicit_dynamics](cs/analyses_dynamics.md#explicit_dynamics) · [model_check](cs/analyses_dynamics.md#model_check) · [probes](cs/analyses_dynamics.md#probes) |
| [Rámy](cs/analyses_frames.md) | [frame_static](cs/analyses_frames.md#frame_static) · [frame_modal](cs/analyses_frames.md#frame_modal) · [frame_buckling](cs/analyses_frames.md#frame_buckling) |
| [Vzpěr a nelineární výpočty](cs/analyses_nonlinear.md) | [buckling](cs/analyses_nonlinear.md#buckling) · [nonlinear_static](cs/analyses_nonlinear.md#nonlinear_static) · [nonlinear_dynamic](cs/analyses_nonlinear.md#nonlinear_dynamic) · [arc_length](cs/analyses_nonlinear.md#arc_length) |
| [Skořepiny, skořepiny s tělesy a nosníky](cs/shells.md) | [shell_static](cs/shells.md#shell_static) · [shell_modal](cs/shells.md#shell_modal) · [shell_layup](cs/shells.md#shell_layup) · [mixed_model](cs/shells.md#mixed_model) · [mixed_model_beams](cs/shells.md#mixed_model_beams) · [shell_heat](cs/shells.md#shell_heat) · [shell_response](cs/shells.md#shell_response) · [mixed_model_own](cs/shells.md#mixed_model_own) |
| [2D řezy](cs/twod.md) | [twod_static](cs/twod.md#twod_static) · [twod_modal](cs/twod.md#twod_modal) |
| [Podpory a zatížení](cs/loads.md) | [remote_force](cs/loads.md#remote_force) · [remote_support](cs/loads.md#remote_support) · [cylindrical_support](cs/loads.md#cylindrical_support) · [elastic_support](cs/loads.md#elastic_support) · [compression_only_support](cs/loads.md#compression_only_support) · [point_mass](cs/loads.md#point_mass) · [surface_mass](cs/loads.md#surface_mass) · [rotation](cs/loads.md#rotation) · [hydrostatic_pressure](cs/loads.md#hydrostatic_pressure) · [pressure](cs/loads.md#pressure) · [bearing_load](cs/loads.md#bearing_load) · [force](cs/loads.md#force) · [cyclic_symmetry](cs/loads.md#cyclic_symmetry) |
| [Šrouby, svázané sítě, svary v síti](cs/connections.md) | [bolt](cs/connections.md#bolt) · [bolt_assessment](cs/connections.md#bolt_assessment) · [bolt_clamp](cs/connections.md#bolt_clamp) · [tied](cs/connections.md#tied) · [weld](cs/connections.md#weld) |
| [Vazby mezi analýzami](cs/links.md) | [temperature_field](cs/links.md#temperature_field) · [basis](cs/links.md#basis) · [supports_inheritance](cs/links.md#supports_inheritance) · [base_state](cs/links.md#base_state) · [named_meshes](cs/links.md#named_meshes) · [mesh_transfer](cs/links.md#mesh_transfer) |
| [Práce s výsledky](cs/results.md) | [combinations](cs/results.md#combinations) · [envelope](cs/results.md#envelope) · [path_results](cs/results.md#path_results) · [section_force](cs/results.md#section_force) · [error_estimate](cs/results.md#error_estimate) · [submodel_boundary](cs/results.md#submodel_boundary) · [plasticity_assessment](cs/results.md#plasticity_assessment) · [sine_assessment](cs/results.md#sine_assessment) · [steel_check](cs/results.md#steel_check) |
| [Kalkulátory: průřezy, nosníky, pruty](cs/analytic_members.md) | [section](cs/analytic_members.md#section) · [profile_data](cs/analytic_members.md#profile_data) · [shear_areas](cs/analytic_members.md#shear_areas) · [torsion_section](cs/analytic_members.md#torsion_section) · [beam](cs/analytic_members.md#beam) · [continuous_beam](cs/analytic_members.md#continuous_beam) · [curved_beam](cs/analytic_members.md#curved_beam) · [beam_torsion](cs/analytic_members.md#beam_torsion) · [column](cs/analytic_members.md#column) · [ring](cs/analytic_members.md#ring) · [natural_frequency](cs/analytic_members.md#natural_frequency) · [damping](cs/analytic_members.md#damping) |
| [Kalkulátory: šrouby, svary, desky](cs/analytic_joints.md) | [bolt_joint](cs/analytic_joints.md#bolt_joint) · [bolt_group](cs/analytic_joints.md#bolt_group) · [fastener_data](cs/analytic_joints.md#fastener_data) · [weld](cs/analytic_joints.md#weld) · [plate](cs/analytic_joints.md#plate) |
| [Uvnitř řešiče: prvky, zatížení, hmotnost, kontroly](cs/kernel.md) | [tet10](cs/kernel.md#tet10) · [hex20](cs/kernel.md#hex20) · [orthotropic_material](cs/kernel.md#orthotropic_material) · [temperature_dependent_material](cs/kernel.md#temperature_dependent_material) · [constraint_elimination](cs/kernel.md#constraint_elimination) · [rigid_body_elimination](cs/kernel.md#rigid_body_elimination) · [load_integration](cs/kernel.md#load_integration) · [recovery](cs/kernel.md#recovery) · [heat_conduction](cs/kernel.md#heat_conduction) · [convection_film](cs/kernel.md#convection_film) · [contact_conductance](cs/kernel.md#contact_conductance) · [radiation_film](cs/kernel.md#radiation_film) · [cavity_radiation](cs/kernel.md#cavity_radiation) · [solar_load](cs/kernel.md#solar_load) · [thermal_strain](cs/kernel.md#thermal_strain) · [mass](cs/kernel.md#mass) · [element_blocks](cs/kernel.md#element_blocks) · [memory_plan_precision](cs/kernel.md#memory_plan_precision) · [equilibrium_checks](cs/kernel.md#equilibrium_checks) · [mesh_convergence](cs/kernel.md#mesh_convergence) · [mesh_quality](cs/kernel.md#mesh_quality) |
| [Řešiče a síťovač](cs/solvers.md) | [rslab](cs/solvers.md#rslab) · [superlu](cs/solvers.md#superlu) · [arpack](cs/solvers.md#arpack) · [lapack](cs/solvers.md#lapack) · [calculix](cs/solvers.md#calculix) · [gmsh](cs/solvers.md#gmsh) · [local_refinement](cs/solvers.md#local_refinement) |

Každé heslo má stejné pododdíly:

| Pododdíl | Obsah |
|---|---|
| Účel | Co metoda počítá a pro jakou úlohu. |
| Metoda | Rovnice. |
| Proč tato volba | Jiné možnosti a proč je FEAB nepoužívá. |
| Vnitřní postup | Výchozí hodnoty, předpoklady, meze, tolerance; co uživatel nevidí. |
| Kontroly | Vlastní kontroly programu a meze, při kterých se zastaví. |
| Ověření | Testy, které metodu dokazují, s tolerancemi. |
| Zdroje | Články, normy, knihy, dokumenty programů. |

- Zdroj označený „(neověřeno)“ se vyhledáním nepotvrdil; ostatní byly porovnány s bibliografickým záznamem nebo se stránkou
  vydavatele.
- Jednotky: mm, N, t, s, MPa; teplo v °C, W, W/m^2, W/(m K), J/(kg K).

## For authors / Pro autory

- Both languages have the same files, entries, subsections and facts. When the code changes a number that an entry quotes, change
  the entry in both languages. `tests/test_docs.py` guards the structure, the links and this index.
- One fact has one place; other places link to it. The present state only: the history is in git.
- Short sentences (at most 25 words), one topic each, active voice, one word for one meaning; three or more items make a list or a
  table. The English follows ASD-STE100, the Czech the same rules.
