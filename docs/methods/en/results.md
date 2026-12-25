# Result post-processing

What to do with the result of a solved analysis:

| Task | Entry | Needs |
|---|---|---|
| Load cases together, with factors or by EN 1990 | [combinations](#combinations) | `static`, `shell_static` |
| Which case governs where | [envelope](#envelope) | static result |
| Values along a line, membrane and bending stress of a wall | [path_results](#path_results) | tet10 mesh |
| Force and moment through a cut | [section_force](#section_force) | `static`, tet10 |
| Is the mesh fine enough, and where not | [error_estimate](#error_estimate) | `static`, tet10 |
| A detail with a finer mesh | [submodel_boundary](#submodel_boundary) | static result of the whole |
| Strain in a notch above the yield stress | [plasticity_assessment](#plasticity_assessment) | static result |
| Resonances and notching of a sine test | [sine_assessment](#sine_assessment) | `harmonic` with probes |
| Steel frame members by EN 1993-1-1 | [steel_check](#steel_check) | `frame_static` |

Except `combinations` and `submodel_boundary` (a support) the names are session commands. Code: `feab/post/`,
`feab/app/combine.py`, `feab/app/evaluate.py`, `feab_plugins/submodel.py`. The crack assessment `crack_assessment` is in the
module [feab-fracture](../../../modules/feab-fracture/docs/assessment_en.md).

## combinations

### Purpose
Combinations of the load cases of a linear static analysis (`static`, `shell_static`): your own with a factor per case, or
those of EN 1990 from the action category of every case.

### Method
| Command | Use |
|---|---|
| `add_combination` | your own combination: name, {case: factor}, `kind` |
| `set_case_category` | the action of a case: permanent, variable or accidental; `psi_class`; `exclusive` group |
| `en1990_combinations` | makes the combinations of the chosen `sets` |
| `remove_combination` | removes one, or all without a name |

Superposition with the factors w_c:
```
U = sum w_c U_c,   S = sum w_c S_c,   dT = sum w_c dT_c
```
The reactions sum in the same way; von Mises comes from the combined tensor S. The combinations follow the cases in the
result, so every tool takes them (fields, overview, hot spots, report, fatigue).

Actions of EN 1990: permanent G, variable Q, accidental A_d. Variable cases of one `exclusive` group never act together.
One combination is made per leading variable action Q_1; Q_i are the others.

| Set | Expression | Combination |
|---|---|---|
| `uls` | 6.10 (default) | gamma_G G + gamma_Q Q_1 + gamma_Q psi0,i Q_i |
| `uls`, `expression` 6.10ab | 6.10a | gamma_G G + gamma_Q psi0 sum Q |
| | 6.10b | xi gamma_G,sup G + gamma_Q Q_1 + gamma_Q psi0 Q_i |
| `accidental` | 6.11b | G + A_d + psi1,1 (or psi2,1) Q_1 + psi2,i Q_i |
| `characteristic` | 6.14b | G + Q_1 + psi0 Q_i |
| `frequent` | 6.15b | G + psi1 Q_1 + psi2 Q_i |
| `quasi_permanent` | 6.16b | G + psi2 sum Q |

- `sets` takes all of them except `accidental` by default.
- ULS: all G with gamma_G,sup = 1.35, or all with gamma_G,inf = 1.0; also G alone. Further defaults: gamma_Q 1.5, xi 0.85.
- `psi_class` = A to H, snow, snow_high, wind, temperature (Table A1.1), or three numbers psi0, psi1, psi2.
- `accidental_psi` chooses psi1 (default) or psi2 for Q_1.

### Why this option
- The results of a linear analysis superpose exactly; solving a combination would give the same field.
- Every variable action is taken as unfavourable. Combinations without it exist too: every variable action leads once
  and G alone is made.
- Favourable permanent parts (gamma_G,inf on some G, gamma_G,sup on others) are not generated. Split such a case in two, or
  add the combination yourself.

### Internal procedure
- Combinations are stored in `Analysis.combinations`. Generated ones carry their kind (ULS, ULS accidental, SLS characteristic,
  SLS frequent, SLS quasi-permanent); `replace` drops only those.
- Factors equal to 0 are left out; equal combinations are generated once; more than 2000 are refused.
- The bolt forces and the clamp report are not combined: they stay those of the cases.
- `shell_static` (own solver): the displacements are superposed first. The stresses of both faces, the ply failure, the
  member forces and the reaction moments are therefore those of the combined loads.

### Checks
Refused (`DiscretizationError`, `CommandError`, `CombinationError`):
- another analysis type, or `shell_static` with `solver` = calculix;
- an unknown case, no factor, the name of a case or of another combination;
- a psi class that is neither in the table nor three numbers in 0 ... 1.

### Validation
- `tests/test_combinations.py`: U, S, von Mises and reactions are the superposition; the factors of all expressions,
  6.10a and 6.10b, accidental, exclusive groups; the commands in a session.
- `tests/test_shell_own.py`: a layup plate with a rib, the combination equals a case with the scaled loads (stresses 1e-8,
  first-ply reserve factor 1e-6).

### Sources
1. EN 1990:2002 + A1:2005 Eurocode - Basis of structural design, 6.4.3, 6.5.3, Table A1.1, A1.2(B). (not verified)

## envelope

### Purpose
The largest (or smallest) value of a nodal field over cases or combinations, and which case governs where.

### Method
Per node e = max_c v_c (or min); the governing case = argmax. `over` = combinations, cases or all; `kind` takes only the
combinations of one kind.

### Why this option
A design check reads the envelope of one field: von Mises, a component, |U|. An envelope of all tensor components would mix
cases and is not a stress state.

### Internal procedure
Returns the extreme, its node and point, the governing case, and the cases that govern most nodes (`top`, default 5).

### Checks
Not a static result, an unknown field, no case to envelope: `CommandError`.

### Validation
`tests/test_combinations.py`, `test_session_generates_combinations_and_the_envelope_names_the_governing_case`.

### Sources
1. EN 1990:2002, 6.4.3 (the design value from the critical combination). (not verified)

## path_results

### Purpose
Nodal fields on a straight line through the model (along a wall, a ligament). A static stress result is also linearized:
membrane, bending and peak stress of a stress classification line (pressure vessels: ASME VIII-2 Annex 5-A, EN 13445-3
Annex C).

### Method
n equally spaced points from A to B (`points`, default 41). Each is located in its tet10 element; the shape functions
interpolate the nodal fields. Linearization of every tensor component sigma(s), s in [0, t]:
```
sigma_m    = 1/t int sigma ds
sigma_b    = 6/t^2 int sigma (t/2 - s) ds        at s = 0; - sigma_b at s = t
sigma_p(s) = sigma(s) - sigma_m - sigma_b (1 - 2 s/t)
```
The integrals use the composite Simpson rule (exact for a quadratic stress). Equivalent stresses (von Mises and Tresca)
at both ends: membrane, membrane + bending, total, peak.

### Why this option
- The codes linearize the components and take the equivalent of the linearized tensor. A linearized equivalent stress does
  not belong to a tensor.
- The nodal stresses are the averaged recovery of FEAB. A line through few elements gives a coarse profile: use 3 or more
  elements over the thickness.

### Internal procedure
- Bending is computed for all six components. Some versions of the codes leave out the through-thickness shear terms: read
  the component values when it matters.
- Order of the stress components: xx, yy, zz, xy, xz, yz (also in the field names Sxz and Syz).

### Checks
`CommandError`:
- a point farther outside the mesh than `tolerance` (default 5 % of the element size); the message gives the point;
- start equal to end, or fewer than 3 points.

### Validation
`tests/test_path.py`:
- a linear field has no peak, a quadratic one its exact mean and peak;
- thick tube against Lame: hoop membrane p a / (b - a) to 0.5 %, bending to 2 %;
- the order of the shear fields; a path outside the mesh is refused.

### Sources
1. ASME Boiler and Pressure Vessel Code, Section VIII Division 2, Annex 5-A (Linearization of stress results). (not verified)
2. EN 13445-3:2021, Annex C (stress categorization). (not verified)

## section_force

### Purpose
The force and the moment through a cut of the model: a plane, or the interface of parts. Uses: the internal forces of a
shaft, a lug or a bolted flange, the load path of a structure, the check of a submodel cut.

### Method
- Positive side E+ = the elements with the centroid on the normal side of the plane (within `parts`, when given). Without a
  plane: the elements of `parts`.
- Cut nodes = the nodes that E+ shares with the rest.
- f+ = the internal nodal forces of E+ alone at the cut nodes, thermal strain included.

The force of the negative side on the positive one:
```
T = sum f+
M = sum (x - p) x f+
N = - T . n        (tension positive),   torsion M . n
```
The result also has the shear force and the bending moment.

### Why this option
- The element nodal forces keep E+ in exact equilibrium for any mesh. A plane between element faces gives a jagged cut,
  still exact.
- An integral of the nodal stresses would carry the error of the stress recovery.

### Internal procedure
- **Surface springs, rigid faces and FE bolts that cross the cut are not counted**: they are not element forces.
- A load or support on cut nodes is split between the sides as the element forces split it.

### Checks
A cut with no element on one side or with no shared node: `CommandError`.

### Validation
`tests/test_section.py`:
- a cantilever cut gives the shear P and the moment P (L - z) to 1e-9;
- the interface of two parts equals the plane cut;
- a heated bar between rollers carries - E alpha dT A to 1e-9, also with a temperature-dependent stiffness.

### Sources
1. K. J. Bathe: Finite Element Procedures, 2nd edition, 2014 (element nodal point forces). (not verified)

## error_estimate

### Purpose
An estimate of the discretization error of a linear static result in the energy norm, for the model and per element. It
shows where to refine and gives a number for the report next to the GCI of the
[mesh convergence](kernel.md#mesh_convergence).

### Method
Zienkiewicz-Zhu, integrated with the 4-point rule:
```
||e||_e^2 = int (sigma* - sigma_h)^T C^-1 (sigma* - sigma_h) dV
||u||_e^2 = int sigma_h^T C^-1 sigma_h dV
eta   = sqrt(sum ||e||^2 / (sum ||u||^2 + sum ||e||^2))
eta_e = ||e||_e / sqrt(total / m)
```
- sigma_h = C (B u - alpha dT) at the 4 Gauss points;
- sigma* = the recovered nodal stresses, interpolated with the shape functions;
- eta = the relative error of the model, eta_e = the indicator of an element (1 = an even share of m elements).

### Why this option
- Extrapolation and nodal averaging are the recovery of the original ZZ estimator. Superconvergent patch recovery (SPR) would
  be sharper but needs patches per node.
- The FE solution minimizes the energy norm. A singularity shows as a large eta_e that refinement does not lower.

### Internal procedure
- Elements in blocks of 20000, no matrix.
- Output: eta per case, the elements with the largest eta_e (`top`, default 10: centroid, part), the number of elements
  above 2.

### Checks
Not a `static` analysis, an unknown case: `CommandError`.

### Validation
`tests/test_error_estimate.py`:
- the Gauss stresses equal the kernel recovery;
- uniform tension has eta < 1e-9;
- eta of a cantilever falls with each of three refinements; the command ranks the clamped end first.

### Sources
1. O. C. Zienkiewicz, J. Z. Zhu: A simple error estimator and adaptive procedure for practical engineering analysis.
   Int. J. Numer. Methods Eng. 24 (1987) 337-357. (not verified)

## submodel_boundary

### Purpose
A detailed model of a region (a fillet, a weld toe, a hole). The displacements of a coarse global model drive its cut faces.

### Method
1. Make a named mesh for the detail: a finer mesh, a mesh of some parts (`MeshSettings.parts`), or a mesh of its own
   geometry (`MeshSettings.geometry`).
2. Add a static analysis on this mesh and the support `submodel_boundary` on its cut faces. `source` = the global analysis,
   `case` = one case or combination of it (empty = the only one).
3. Give the loads inside the submodel (pressure, gravity, temperature) in its own load case.
4. Compare the reaction of the cut with [section_force](#section_force) of the global model.

The session moves the global displacements onto the submodel nodes with the tet10 shape functions of the global mesh
([links: mesh_transfer](links.md#mesh_transfer)). Every node of the cut faces gets its own value.

**The cut must lie far from the detail** (St. Venant).

### Why this option
- Cut faces driven by displacements are the classical submodelling (cut-boundary interpolation). Cut faces driven by forces
  need an extra support against rigid motion.
- FEAB has one set of prescribed values for all load cases. One case per analysis keeps the solver unchanged.

### Internal procedure
`parts`: the mesher meshes all parts and keeps the elements of the given ones; the former interfaces become outer faces.

### Checks
- A source that is not a static result, an unknown case, results that do not match the nodes: `DiscretizationError`.
- The transfer refuses a source with FE bolts or opened contacts on another mesh, and a node farther than 0.5 of the element
  size from the global mesh.

### Validation
`tests/test_submodel.py`:
- on the same nodes U and S equal the global solution, the cut reaction equals the global section force;
- a finer submodel changes the stress at the root and keeps the force of the cut;
- a mesh of some parts only (slow, Gmsh).

### Sources
1. A. K. Cormier, B. R. Smallwood, G. B. Sinclair, G. Meda: Aggressive submodelling of stress concentrations.
   Int. J. Numer. Methods Eng. 46 (1999) 889-909. (not verified)

## plasticity_assessment

### Purpose
The local elastic-plastic stress and strain at the stress peaks of a linear result above the yield stress (notches, fillets).
A quick check before [nonlinear_static](analyses_nonlinear.md#nonlinear_static), and the strain for a strain limit.

### Method
Curve of the material, eps_p piecewise linear:
```
eps(s) = s / E + eps_p(s)
```
- bilinear from `Re` and `plastic_Et`, H = E Et / (E - Et);
- or the table `plastic_curve`, the last slope continued. It replaces `Re`: its first stress is the yield, as in
  `nonlinear_static`.

Local stress s from the elastic von Mises stress e:
```
Neuber:  s eps(s) = e^2 / E
Glinka:  s^2 / (2E) + int s d eps_p = e^2 / (2E)
```
On a perfectly plastic plateau s = the plateau stress and the rule gives the strain.

Parameters:
- `n` (5): peaks per case, at least `radius` apart (default 5 % of the model size);
- `strain_limit`: the allowed total strain, compared with the Neuber strain;
- `plastic_zone_limit` (5 %): a larger share of nodes above the yield stress in a part gives a warning.

### Why this option
- For a local plastic zone the two rules bracket the strain: Neuber above, Glinka below.
- The uniaxial curve with the equivalent stress is the simplest multiaxial use (Hoffmann-Seeger without the stress ratio).
- `nonlinear_static` uses the same material data, so the two can be compared.

### Internal procedure
- The equations are solved by bisection (s <= e).
- A node of an interface is judged once per part, with the stress and the material of the part.
- Temperature-dependent materials: E, Re and Rm at the temperature of the node.
- A local stress above Rm is flagged.

### Checks
- **A warning about the plastic zone means that the rules do not apply**: use `nonlinear_static`.
- A material without Re and `plastic_curve`, a curve that does not rise, Et >= E: reported per node.
- Not a static result: `CommandError`.

### Validation
`tests/test_plasticity_assessment.py`: the bilinear closed forms of both rules to 1e-9; the perfectly plastic strains. A table
equals the bilinear curve and replaces Re; the command runs on a yielding cantilever.

### Sources
1. H. Neuber: Theory of stress concentration for shear-strained prismatical bodies with arbitrary nonlinear stress-strain
   law. J. Appl. Mech. 28 (1961) 544-550. (not verified)
2. K. Molski, G. Glinka: A method of elastic-plastic stress and strain calculation at a notch root. Mater. Sci. Eng. 50
   (1981) 93-100. (not verified)

## sine_assessment

### Purpose
Sine vibration of a spacecraft or unit at a probe (the seat of a unit, an interface):
- the resonance search of a low-level sine run;
- the response against the qualification level of the unit or an allowable;
- the primary notching: the input that keeps the response at this limit.

### Method
The response is a probe quantity of a harmonic analysis with a sine base input (`input_g`): `key` = acc_g (default), u_mm,
von_mises_MPa or S_MPa. `component` takes one component; empty = the magnitude of the resultant sqrt(sum |a_c|^2).
```
H(f)          = |response(f)| / input(f)
Q             = f0 / (f2 - f1)
margin        = 20 log10(limit / response)  dB
factor        = min(1, limit / response)
notched input = input x factor
```
- Resonances f0 = the local maxima of H above `min_amplification` (default 1.5).
- f1, f2 = the half-power points H = H(f0) / sqrt 2 on both sides, linear between the frequency points.
- `limit` = a number, or a table over the frequency, interpolated log-log.
- The response is linear in the input, so the notched response is min(response, limit).
- The result lists the notch bands with their depth and the notched input.

### Why this option
- The probe curves hold the complex response at every frequency: no new solve is needed.
- Primary notching on a response limit is the usual practice of sine tests (ECSS-E-HB-32-26). The notched profile can be
  compared with that of the test house or of a commercial solver.
- The magnitude of the resultant is an upper bound of every direction; a component gives the value of the test axis.

### Internal procedure
- Module `feab/post/sine.py`. One case per call, by default the first.
- Without `input_g` (a force excitation) the response itself is H.
- A peak at the end of the frequency range is flagged (`at_range_end`): the resonance is not resolved.
- A peak that does not fall to half power on both sides has no Q.

### Checks
Not a harmonic result with probes; an unknown probe, quantity, component or case; a negative limit: `CommandError`.

### Validation
`tests/test_sine.py`:

| Case | Quantity | Limit |
|---|---|---|
| closed form of a single-DOF system | frequency of the peak | 1e-3 |
| | amplification 1 / (2 zeta) | 2e-3 |
| | Q = 1 / (2 zeta) | 2 % |
| cantilever, 0.5 g sine base | first bending resonance | 2e-3 |
| | Q = 1 / (2 zeta) | 5 % |

- Notching: the notched response <= the limit, the depth = 20 log10(limit / peak), the input unchanged outside the band.
- Cantilever with a limit of 1/4 of the peak: margin -12.04 dB, one band around the resonance, factor 0.25, notched input
  0.125 g at the peak. A stress limit table gives no notch.

### Sources
1. ECSS-E-HB-32-26A: Spacecraft mechanical loads analysis handbook. ESA-ESTEC, 2013 (sine test, notching). (not verified)
2. NASA-HDBK-7004C: Force limited vibration testing. NASA, 2012. (not verified)
3. W. T. Thomson, M. D. Dahleh: Theory of Vibration with Applications. Prentice Hall, 1998 (half-power bandwidth).

## steel_check

### Purpose
Member checks of a steel frame in the form of EN 1993-1-1 from a solved [frame_static](analyses_frames.md#frame_static)
analysis. Per member and load case: section class, cross-section resistance, flexural buckling, lateral-torsional buckling
and their interaction.

### Method
Parameters:
- `buckling` = {member: {ky, kz, k_LT}}: effective length factors k, default 1;
- `restrained`: members with a continuous lateral restraint (no lateral-torsional buckling);
- `gamma_M0`, `gamma_M1`: partial factors, default 1.0.

Design values of a member and case:
- N_Ed = the largest compression and the largest tension along the member;
- M_y,Ed, M_z,Ed = the largest |M|; V_y,Ed, V_z,Ed = the largest |V| of each direction;
- psi = the smaller end moment over the larger one, with its sign; none when the largest moment lies in the span.

Section class (Table 5.2), eps = sqrt(235 / fy):

| Section | Limits of class 1 / 2 / 3 |
|---|---|
| I, flange outstand | 9 / 10 / 14 eps |
| I, web in bending | 72 / 83 / 124 eps |
| I, web under compression | 33 / 38 / 42 eps |
| RHS walls | c = b - 3 t |
| CHS, d / t | 50 / 70 / 90 eps^2 |
| other shapes | class 3 is assumed |

Class 4: the effective section of I and RHS (EN 1993-1-5, 4.4); other shapes do not pass. An I section in weak axis
bending: the outstand with the largest compression at its free edge, k = 0.57 - 0.21 psi + 0.07 psi^2.

Cross-section (6.2):
```
N_Rk    = A fy
M_Rk    = W_pl fy (class 1, 2),   W_el fy (class 3)
V_pl,Rd = A_v fy / (sqrt 3 gamma_M0)
N / N_Rd + M_y / M_y,Rd + M_z / M_z,Rd <= 1        (6.2.1(7))
V / V_pl,Rd <= 1                                   with A_v of each direction
```
- The sum is checked for compression and for tension (N_Rd = A fy / gamma_M0).
- Above V_pl,Rd / 2 the moment resistance is multiplied by 1 - (2 V / V_pl,Rd - 1)^2 (6.2.8). It is taken for the whole
  section: on the safe side.

Flexural buckling (6.3.1): chi of the curve of Table 6.2, L_cr = k L.

Lateral-torsional buckling of I sections (6.3.2.2), curve of Table 6.4:
```
M_cr = C1 pi^2 E I_z / (k L)^2 sqrt(I_w / I_z + (k L)^2 G I_t / (pi^2 E I_z))
C1   = 1.88 - 1.40 psi + 0.52 psi^2 <= 2.70        1.0 with the largest moment in the span
```
Closed and solid sections and restrained members have chi_LT = 1.

Interaction (6.3.3, Annex B): equations 6.61 and 6.62 with
```
C_m = 0.6 + 0.4 psi >= 0.4                         1.0 with the largest moment in the span
```
k by Table B.1 (not susceptible to torsional deformation) or Table B.2.

### Why this option
- The frame result and the sections (Wpl, Wel, Iw, It, dimensions) have all the data: no other model is needed.
- 6.2.1(7) is the conservative linear sum. The plastic interaction 6.2.9 would give more for class 1 and 2.
- C1 from the end moments and C_m = 1 for span moments are the usual simplifications, on the safe side for loads in the
  span.

### Internal procedure
Module `feab/post/steel_check.py`; chi is that of the column calculator. fy = Re of the section material,
G = E / (2 (1 + nu)).

Not covered:
- curved members (a note instead of a check); class 4 of other shapes than I and RHS;
- the net section at holes in tension; the fy reduction of thick parts (t > 40 mm);
- torsion; local load introduction; shear buckling of slender webs;
- lateral-torsional buckling of mono-symmetric sections (z_j).

### Checks
A material without Re, or not a frame result: `CommandError`.

### Validation
`tests/test_steel_check.py`:

| Case | Result | Limit |
|---|---|---|
| IPE 200, L = 3 m, 100 kN | class 1, curves a / b; chi_z of the column calculator | 1e-9 |
| | 6.62 = N / N_b,Rd | 1e-6 |
| IPE 200, L = 4 m, end moments 20 kNm | psi = 1, M_cr by hand | 1e-6 |
| | chi_LT of curve a | 1e-9 |
| effective section of class 4 (EN 1993-1-5) by hand | A_eff, N_Rk, M_Rk | 1e-9 |
| tie | utilization by the tension | 1e-6 |

- A restrained beam has chi_LT = 1 and a smaller 6.61.
- IPE 200 is class 1. A slender welded I is class 4 (web) and is checked with its effective section. CHS 100 x 1.6 is class 2
  in S235; in S355 it is class 4 and does not pass.
- Tension 0.8 with bending 0.5 gives 1.3. V_z goes against A_v,z, V_y against A_v,y. At V = 0.75 V_pl,Rd the moment
  resistance falls to 3/4.
- Slender flange in weak axis bending: k by hand.

### Sources
1. EN 1993-1-1:2005 Eurocode 3: Design of steel structures - General rules and rules for buildings (Tables 5.2, 6.1, 6.2,
   6.4, 6.3.1, 6.3.2.2, 6.3.3, Annex B). (not verified against the text: the Annex B factors are from the literature)
2. ECCS: Rules for Member Stability in EN 1993-1-1, Background documentation and design guidelines. ECCS No. 119, 2006.
   (not verified)
3. C1 approximation 1.88 - 1.40 psi + 0.52 psi^2: e.g. SN003 (Access Steel), NCCI: Elastic critical moment for LTB.
   (not verified)
