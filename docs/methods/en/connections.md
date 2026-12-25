# Connections

A connection joins parts of the mesh with a model of its own. It changes the model of the whole analysis.

| Connection | Use it for | Model |
|---|---|---|
| [bolt](#bolt) | a bolt with its preload | a beam between two rigid bearing faces |
| [weld](#weld) | a fillet or butt weld | a line with a throat a; the parts are bonded only in a strip along the line |
| [tied](#tied) | parts meshed apart, glued | constraint equations between two faces |
| `contact` | parts that can open and slide | a contact pair, see [nonlinear_static](analyses_nonlinear.md#nonlinear_static) |
| `point_mass`, `surface_mass` | mass without geometry | see [point_mass](loads.md#point_mass) and [surface_mass](loads.md#surface_mass) |

- The connections of an analysis are in its list `connections` (command `add_connection`), not among its supports. A connection
  that code puts among the supports is an error.
- An analysis with a connection needs a tet10 mesh. A hex20 mesh is refused.
- Older project files can have connections among the supports. The command `open` moves them and gives a note for each analysis.
  The next `save` writes the new layout.

After the solution, [bolt_assessment](#bolt_assessment) and [bolt_clamp](#bolt_clamp) check the bolts, and `assess_welds` checks
the welds.

## bolt

### Purpose
The FE bolt gives the forces of a bolt in a solid model: axial force, shear force and bending moment of the shank, with and
without the preload. The clamped parts get the preload as a load on their bearing faces.

| Analysis type | Bolt result |
|---|---|
| `static` | forces of the preload case and of each load case |
| `modal`, `buckling`, `model_check` | stiffness and mass of the bolt, and the effect of the preload |
| `harmonic`, `random_vibration`, `response_spectrum` | amplitude, RMS or peak of the bolt forces |
| `transient`, `explicit_dynamics` | total bolt forces at every step |
| `nonlinear_static`, `nonlinear_dynamic` | total bolt forces; with a contact the joint can open |

### Method
Model:
- The bearing faces of the head and of the nut are rigid bodies ([rigid_body_elimination](kernel.md#rigid_body_elimination)). The
  reference point p of a face is its area centroid.
- One exact Timoshenko beam element joins the two reference points. Its axis e goes from the head to the nut. Its length L is the
  grip.

| Field | Default | Meaning |
|---|---|---|
| `head`, `nut` | required | bearing face of the head; bearing face of the nut, or the face of the engaged thread |
| `d`, `pitch` | required; ISO 261 coarse | thread size in mm |
| `bolt_class` | 8.8 | strength class of ISO 898-1 [3] or ISO 3506-1 |
| `head_type` | `hex` | `hex` or `socket` |
| `connection` | `nut` | `nut` or `tapped`; for `tapped`, E_M is the E of the part with the thread |
| `shank` | empty | unthreaded pieces [(length, diameter)] |
| `preload` | none | F_V in N; without it there is no preload case |
| `preload_case` | Bolt preload | name of the preload case |
| `density` | 7.85e-9 t/mm^3 | density of the shank and the fittings |
| `alpha` | by the class | thermal expansion, 1/K |
| `fittings` | on | mass of the head, the nut and the washers |
| `washer_head`, `washer_nut` | off | a washer under the head or the nut (mass only) |
| `clamp_min`, `slip_F_Q`, `mu_T`, `q_F`, `k_peak`, `k_random`, `clamp_phi` | | check of the clamp force, see [bolt_clamp](#bolt_clamp) |
| `name` | Bolt n | name in the results |

Stiffness of the beam:

```
A_eq = L / (E delta_S)
I = A_eq^2 / (4 pi) = pi d_eq^4 / 64       J = 2 I       shear area = 0.9 A_eq       nu = 0.3
```

- delta_S = the compliance of VDI 2230 Part 1, 5.1.1 [1] with l_K = L. It has the parts head, shank pieces, free thread, engaged
  thread and nut.
- d_eq = the diameter of a round section with the area A_eq.

Preload, an initial elongation g of the beam:

```
N = k (e . (u_b - u_a) - g)          k = E A_eq / L
load of the elongation = k g B       B = (-e, 0, e, 0)
N_i = sum_j C_ij g_j                 N = F_V  gives  C g = F_V
```

- u_a and u_b are the displacements of the reference points at the head and at the nut.
- C_ij is the axial force of bolt i when bolt j gets an elongation of 1 mm (unit state).

The preload case is the last case. It has the preload alone: no external load and no prescribed displacement. **The load cases do
not include the preload. The state of a joint under a load is the sum preload case + load case.** The linear model keeps the
clamped parts bonded: there is no separation and no friction.

Results of `static` in `info["bolts"]`:

| Field | Content |
|---|---|
| `preload_case` | name of the preload case |
| `gaps_mm` | g per bolt |
| `thermal_elongation_mm` | g_th per bolt and case |
| `forces` | per bolt and case, of the case alone, in N and N mm |
| `clamp` | see [bolt_clamp](#bolt_clamp) |

- `forces` has `F_axial` (tension > 0), `F_shear`, `M_bending` (the larger of the two ends), `M_torsion`, `M_ends` (moment vectors
  at the ends) and `F_clamp`.
- For a hand check, [bolt_joint](analytic_joints.md#bolt_joint) can take `F_axial` of a load case as Phi F_A, `F_shear` as F_Q and
  `M_bending` as M_b.

Temperature change of a load case:

```
g_th = alpha_bolt L dT_mean
u = u_ref + theta x (x - p) + alpha_part dT_face (x - p)
```

- g_th is an initial elongation, so `F_axial` of the case includes the thermal change.
- dT_mean = the mean temperature change of the nodes of both bearing faces, as in FEA Studio [2].
- The second line lets each rigid face expand with the part under it.
- alpha_bolt is the field `alpha`, or the typical value of the class [8, 9]: steel 11.5e-6 1/K, stainless A2 / A4 16e-6 1/K.
- The preload case has no temperature change.

Mass:

```
shank:    A_m = (sum pi d_i^2 / 4 l_i + A_s l_free) / L        I_m = A_m^2 / (4 pi)
fitting:  m A^T A + diag(0, J_cg)                              A = [I, -[r]x]
```

- The shank in the grip has the consistent Timoshenko mass of its metal area A_m. The unthreaded pieces have d_i and l_i, the
  threaded rest l_free has the stress area A_s. The shape functions are those of the stiffness.
- The head, the nut and the washers are rigid masses on the two rigid faces, with r = the offset of the centre of gravity from p.

| Fitting | Shape |
|---|---|
| hexagon head, ISO 4014 / 4017 [4] | hexagon prism s x k |
| socket head, ISO 4762 [5] | cylinder dk x k minus the hexagon socket s x 0.5 k |
| nut, ISO 4032 [6] | hexagon prism s x m minus the hole of diameter d |
| washer, ISO 7089 [7] | annulus d1 / d2 x h, between the face and the head or the nut |

- Not modelled: chamfers, the washer face of the head and the thread teeth (a few per cent of the mass). The shank outside the
  grip is also not in the model (the end beyond the nut, the thread in a tapped hole).
- A washer adds mass only: its compliance is not in delta_S. Model a washer that must be in the grip as a part.
- `info["constraints"]["beams"]` gives `mass_t` (all), `shank_mass_t`, `head_mass_t`, `nut_mass_t`, `washer_mass_t` and the centre
  of gravity `cg_mm`.

Eigen analyses:
- The preload does not change K. Only `buckling` and the prestressed `modal` use it: the axial force N_b of the static base state
  gives the geometric stiffness N_b K_G,b.
- With the setting `include_preload` 1 (default) the state of the joint is preload case + load case. In `buckling` the preload is
  a constant part: `(K + K_G,preload + lambda K_G,load) phi = 0`.
- `model_check`: the mass properties and the 1 g load include the mass of the bolts.

Response analyses:
- The response is a linear perturbation about the static state of the bolt. That state is the linked static analysis
  ([base_state](links.md#base_state): preload case + the setting `base_case`), or F_V.
- Total axial force = static force +/- the dynamic amplitude (3 sigma for random vibration).
- An analysis without its own supports takes the supports of its modal basis, and its connections when it has none.

Time integrations (`transient`, `explicit_dynamics`): the start is the static preload state at rest. The preload stays on every
case, and the bolt forces of every step are totals.

Nonlinear types:
- A preload step comes first (N = F_V, no other load). Then the elongation g is locked, so the forces are totals.
- With large displacements (NLGEOM) the rigid faces and the bolts stay linear: small rotations only, with a warning.
- In `nonlinear_dynamic` the bolts are springs without mass.

### Why this option
- One exact beam element is exact for forces at its ends. A chain of beam elements is not necessary.
- Rigid bearing faces are the assumption of VDI 2230 [1]. They spread the bolt force like the head and the nut.
- The initial elongation keeps the matrix of the continuous bolt (symmetric positive definite). A gap DOF that is free in the
  preload case and fixed in the load cases needs two factorizations.
- The VDI compliance gives the axial stiffness of the real bolt with its head and nut. The stress area A_s alone gives a stiffer
  bolt.
- The mass does not use A_eq, because A_eq also contains the compliance of the head and the nut. A_s is the area of the mean of
  the pitch and the minor diameter, a good value for the metal of the thread.
- An M10 head and nut weigh 2.3 times the shank in a 20 mm grip. Without them the natural frequencies are too high and the weight
  is too low. Their centre of gravity is outside the face, so they also add the rotary inertia m r^2.
- The dynamics is a perturbation because the model is linear and bonded: the preload does not change K, except in a prestressed
  modal basis.
- A rigid face that does not expand holds the surface of a heated part in its plane. For a bolt and plates of the same alpha this
  gave a false bolt force of 7.6 % of k g_th (measured).
- With the expansion of the faces the free thermal expansion is stress free. The force change is then that of VDI 2230 5.4.2.3 [1]
  with the compliances of the model.

### Internal procedure
Module `feab_plugins/bolt.py`; the solution of the static analysis is in `feab/analyses/static.py`.

1. Each bolt gives two rigid bodies and one beam to the constraint elimination u = T w + c. The beam has its stiffness, its mass
   and its K_G for 1 N of tension (no torsion term).
2. `static` factorizes T^T K T once. It solves the load cases and one unit state per preloaded bolt, and calculates g = C^-1 F_V.
3. The right-hand side of a load case also has these terms:

   | Term | Source |
   |---|---|
   | T^T F_th | thermal strain of the tet10 elements |
   | k g_th B | thermal elongation of the bolt |
   | -T^T K c_case | expansion of the rigid faces, c_case = alpha_part dT_face (x - p); same 4-point rule as K |
   | M_b (a, 0, a, 0) | mass of the bolt under an acceleration a |

4. The displacements are u = T w + c + c_case, the stresses D (eps - alpha dT) with the elastic matrix D. The beam forces use g_th
   of the case.
5. Under gravity the reactions carry the total weight with the bolts. The equilibrium residual includes the loads on the bolts.
6. Eigen analyses: the same T reduces the mass and the K_G of the mesh. The blocks of the bolt go on the DOFs of its two faces.
   The rigid faces have no mass of their own, only the mesh mass of their nodes.
7. Response analyses: the mode shapes of the basis go back to the reduced unknowns (least squares of the rigid faces). The static
   correction and the modal stresses use the same reduced system.
8. The section forces of a bolt are N, V_y, V_z, T, M_y and M_z at both ends, and the clamp force. The command
   `bolt_curves(analysis, bolt, case)` returns the stored values as JSON.
9. `explicit_dynamics`: the lumped mass has one 12 x 12 block per bolt (its two rigid faces and its beam mass), inverted exactly.
   The stability limit uses M_L^-1/2 K M_L^-1/2.
10. A free body in `modal` whose modes fail the residual check is solved again with the shift s x 100, at most twice
    (`info["shift_retries"]`). Heavy masses on rigid faces make K + s M near singular on the rigid motions. Measured on the free
    bolted plates: residual 1.6e-5 at s = 1e-6 min K_ii / M_ii, and 7e-10 at 1e-4.

### Checks
FEAB refuses:
- the same selection for the head and the nut, or two faces with the same centroid;
- a node in two rigid bodies, or a node of a rigid face that a support also holds;
- an analysis type without constraint elimination (heat, frame, shell, 2D, `fatigue`, `topology`, `arc_length`);
- a washer under the nut of a tapped joint, and a fitting size that is not in the tables (set `fittings` false);
- two preloaded bolts with different preload cases, or a preload case with the name of a load case;
- C that is not symmetric or not negative definite: a bolt is the only connection of a part;
- a base state (`buckling`, prestressed `modal`, response) or a modal basis with other bolts than the analysis;
- a temperature change with bolts in the time integrations and in the nonlinear types;
- load cases with different temperature fields, when a material depends on the temperature;
- an acceleration load with bolts in the nonlinear types, and an initial velocity with preloaded bolts in `nonlinear_dynamic`;
- an entry of the reduced mass or K_G outside the pattern of T^T K T.

A total axial force below zero gives a warning: the joint opens and the bonded model is not valid. The equilibrium check includes
the bolt forces; the scale for the preload case is the sum of F_V.

### Validation
`tests/test_fe_bolt.py`, the M10 8.8 case has two bonded plates and F_V = 10 kN:

| Case | Deviation |
|---|---|
| Beam element: EA/L, GJ/L, deflection of a cantilever, rigid motions | 1e-12 |
| Preload by unit states against the gap DOF formulation of CalculiX (dense); N = F_V | 1e-10 |
| M10 8.8, preload: N = F_V, clamp force = F_V | 1e-9 |
| M10 8.8, F_A = 4 kN: 0 < Phi < 1, clamp force = F_V - (1 - Phi) F_A | 1e-9 |

`tests/test_fe_bolt_eigen.py`:

| Case | Deviation |
|---|---|
| Bolt mass: translation rho A_m L, rotation about the axis rho J_m L; K_G energy of a rigid rotation N L theta^2 | 1e-12 |
| Two plates, M10: reduced K and M against the dense T^T K T, T^T M T | 1e-12 |
| The same: 8 frequencies against scipy `eigh`; Gamma and the total mass against the dense reduction | 1e-8 |
| Free assembly: total mass = mesh + rho A_s L + head + nut; 6 rigid modes | 1e-12 |
| Prestressed `modal`, `include_preload` 0 and a zero load case = plain `modal` | bit for bit |
| The same with the preload: small change of the frequencies, N = F_V | below 1 % |
| Column 20 x 10 x 200 of two bonded parts with an M8 across it: lambda against the column without the bolt | +1.6 % (rigid faces), limit 3 % |
| The same: effect of the preload on lambda | -0.16 % |
| The same: reduced K_G of the load and of the preload; lambda, against the dense reference | 1e-12; 1e-8 |

See also [model_check](analyses_dynamics.md#model_check) of the bolted assembly.

`tests/test_fe_bolt_connections.py`:

| Case | Deviation |
|---|---|
| Mass and centre of gravity of head, nut, washer and socket head against the ISO dimensions | 1e-12 |
| Total mass in `modal`, M10 with two washers = mesh + the hand sum of the bolt | 1e-12 |
| Reactions under 1 g and under a side acceleration = the total mass with the bolt; equilibrium | 1e-9 |
| Steel plates and an M10 8.8, both alpha 11.5e-6, +100 K, free expansion: g_th = alpha L dT | 1e-12 |
| The same: change of the bolt force (k g_th = 8.1 kN); von Mises; equilibrium | 1e-10 N; 2e-11 MPa; 1e-13 |
| AlMg3 plates (alpha 23e-6) and a steel bolt, +80 K: force change against VDI 2230 5.4.2.3 [1], 5678 N | 1e-14 |

- The last case uses -(alpha_S - alpha_P) L dT / (delta_S + delta_P). Here delta_S + delta_P = -g / F_V of the same model, and
  delta_P / delta_S = 0.15.
- The VDI cone value of delta_P is not compared. The plates 40 x 40 x 20 with a 20 x 20 face are not a VDI geometry.
- The rigid mass block has the translation m and the rotation J + m r^2.

`tests/test_fe_bolt_dynamics.py` tests the response analyses and the time integrations with the bolt; the numbers are in
[analyses: dynamics](analyses_dynamics.md):
- modal = direct, quasi-static limit = static bolt force, random PSD = harmonic transfer, SRS = hand combination;
- preload only = at rest, a step load settles to the static force, explicit = implicit.

FEA Studio measured the same model against CalculiX (U1 beam, same mesh): axial force to 0.0011 %, shear and bending to 0.12 %.
These are local notes, not a publication.

### Sources
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015.
2. FEA Studio project notes (`CLAUDE.md`, F13 step 1b part 2: bolts and welds on the linear path; `fea_core/joints/own.py`); not a publication.
3. ISO 898-1:2013 Mechanical properties of fasteners made of carbon steel and alloy steel - Part 1: Bolts, screws and studs.
4. ISO 4014:2022 / ISO 4017:2022 Fasteners - Hexagon head bolts / screws - Product grades A and B (dimensions s, k).
5. ISO 4762:2004 Hexagon socket head cap screws (dimensions dk, k, s; socket depth t_min = 0.5 d).
6. ISO 4032:2012 Hexagon regular nuts (style 1) - Product grades A and B (dimension m).
7. ISO 7089:2000 Plain washers - Normal series - Product grade A (dimensions d1, d2, h).
8. EN 1993-1-1:2005 Eurocode 3 - Design of steel structures - Part 1-1, 3.2.6: alpha = 12e-6 1/K for structural steel
   (the class table of FEAB uses the typical 11.5e-6 1/K of quenched and tempered bolt steel). (not verified)
9. EN 1993-1-4:2006 Eurocode 3 - Part 1-4: Stainless steels, table 2.3: alpha = 16e-6 1/K for austenitic grades
   1.4301 / 1.4401 (20 ... 100 degC). (not verified)

## bolt_assessment

### Purpose
The command `assess_bolts` checks every FE bolt of a static analysis with the calculator
[bolt_joint](analytic_joints.md#bolt_joint) (VDI 2230 Part 1, optional EN 1993-1-8). You do not type the data of the joint again:

| Data | Source |
|---|---|
| d, pitch, class, head type, connection, shank, preload F_V | the bolt feature |
| clamped layers, bearing diameter d_W, hole diameter d_h | the mesh |
| F_A, F_SA, F_Q and M_b of each case | the FE results |

The command is `assess_bolts(analysis, cases, per_bolt, preload_meaning, pairs, **overrides)`. It solves the analysis when
necessary.

| Argument | Meaning |
|---|---|
| `cases` | names with commas; empty = all cases with the preload case |
| `per_bolt` | {bolt name: fields of `bolt_joint`} |
| `preload_meaning` | what F_V of the model means, see below; default `after_settlement` |
| `pairs` | load cycles [[case_a, case_b, cycles]]; case_b "" = zero |
| other fields | any field of `bolt_joint` for all bolts, except F_A, F_Q and M_b |

### Method
Forces through the joint plane. The joint plane is the interface between two consecutive clamped parts along the bolt axis e (from
the head to the nut). The forces act on the head-side part:

```
F_t    = F_bolt + F_int
F_bolt = sum (F_all - F_ext)     over the nodes of the head bearing face
F_int  = sum of the nodal forces of the head-side elements at the interface nodes of the bolt cell

F_A = F_t . e      F_SA = F_bolt . e      F_PA = F_A - F_SA      F_Q = |F_t - (F_t . e) e|
```

- F_all = internal nodal forces of all elements, F_ext = external loads. F_bolt is the force of the bolt on the face, so F_SA is
  equal to `F_axial` of the FE bolt.
- With several planes, F_A comes from the plane with the largest F_A, and F_Q is the largest over the planes.
- M_b is `M_bending` of the FE bolt.
- Every case is assessed alone: its loads are the change under the load. In the preload case F_A = 0 and F_SA = F_axial - F_V = 0.

Load factor:

```
Phi_FE = F_SA / F_A        n_FE = Phi_FE / Phi_K        F_S,max = F_M,max + F_SA
```

- Phi_K is that of VDI 2230 [1]. The calculator gets n_FE, thus its F_SA = n_FE Phi_K F_A and its F_PA are the FE values.
- Each case has an information line with Phi_FE, Phi_K (n = 1) and n_FE. With a given n it also has Phi_n = n Phi_K.
- For the VDI split give `n`, `load_introduction_table`, or `load_introduction` "classic". Then the FE values are only reported.

Preload:

| `preload_meaning` | F_V of the model is | F_M,min | F_M,max |
|---|---|---|---|
| `after_settlement` (default) | the smallest preload after the embedding loss F_Z | F_V + F_Z | alpha_A F_M,min |
| `assembly_max` | the largest assembly preload | F_V / alpha_A | F_V |
| `assembly_mean` | the mean of the two assembly preloads | F_M,max / alpha_A | 2 alpha_A F_V / (1 + alpha_A) |

- The first row is the chain R1 / R2 of VDI 2230 [1]. F_Z does not depend on the preload.
- The overrides `preload` and `preload_value` replace the rule. Without an FE preload the calculator uses F_M,zul.

Fatigue. Without `pairs` the range of each case is case - zero (row `fatigue` of the calculator, or `fe_fatigue`). With `pairs`
the row `fatigue_pairs` checks D <= 1:

```
sigma_a = |F_SA(a) - F_SA(b)| / (2 A_s) + |M_b(a) - M_b(b)| / (2 W_s)
D = sum n / N(S_D sigma_a)
sigma_ASV = 0.85 (150 / d + 45)   at N_D = 2e6
```

- A_s and W_s are the stress area of the bolt and its section modulus. S_D is the field `S_D_min` (default 1.2).
- The moment range is the difference of the vectors `M_ends`, at the end where it is larger. The preload case has no moment.
- The S-N curve has the slope k = 3 above sigma_ASV and k2 = 5 below (VDI 2230 R9 [1], Haibach).
- A thread rolled after the heat treatment (`rolled` "after") has the limit of the mean force of each pair.

### Why this option
- The calculator needs the external axial load F_A of the joint, and the FE bolt gives only its own part F_SA. The force through
  the joint plane gives F_A from the same results. FEA Studio [2] uses the same mapping.
- The FE split of F_A includes the real load introduction, the stiffness of the parts and the position of the load. The VDI table
  of n is only an estimate.
- After settlement is the default because the FE model carries the preload that remains in service, F_V = F_M - F_Z. The
  calculator needs F_M,min for the clamp force and F_M,max for the working stress. The other meanings are for a model whose F_V is
  the tightening force.
- A bolt that cycles between two load states (operation and standstill) has the range between them, not that of each one against
  zero. The results are linear, so the difference of two cases is this range.

### Internal procedure
Module `feab/post/bolt_assessment.py`. It builds the discrete model again, because it needs the loads F_ext.

1. Clamped layers: 4 lines parallel to the axis at the mean radius of the head face nodes, with 200 samples per line. The
   boundaries are found by bisection to 1e-9 L. The thickness is the mean of the lines; E and alpha come from the material of the
   part. In a tapped joint the last part is the threaded part (E_M), not a layer.
2. d_h and d_W: when no node of the bearing face is nearer to the axis than 0.4 d, the face is an annulus. Then d_h = 2 r_min and
   d_W = sqrt(4 A / pi + d_h^2). Otherwise they come from the ISO tables; the origin of each value is in the output.
3. Bolt cell: each interface node goes to the nearest bolt axis that crosses this pair of parts. A node at the same distance from
   k axes counts 1/k in each cell.
4. Special situations, with scale = max(F_V, |F_axial|, sum |F_bolt|, 1 N):

   | Situation | What the command does |
   |---|---|
   | F_A at most 1e-6 x scale | F_A = 0 |
   | F_A = 0 and F_SA above 1e-4 x scale (temperature, bending, prying) | `fe_working_stress`, `fe_fatigue` and `fe_clamp_force` use the FE values and count |
   | no joint plane (only with the override `layers`) | F_A is unknown and set to 0, F_Q = `F_shear`; `clamp_force` and `slip` are informative, `fe_working_stress` and `fe_fatigue` count |
   | n_FE outside 0 ... 1 | used as it is, with a warning |
   | F_Q above 1 % of the largest bolt force in a case | embedding values with transverse load for all cases |

   ```
   fe_fatigue:      S_D (|F_SA| / (2 A_s) + M_b / (2 W_s)) <= fatigue limit
   fe_clamp_force:  F_Kerf + F_PA + F_Z <= F_M,min
   ```

5. Pairs: F_SA is the FE value, or n Phi_K F_A with a given n. The output gives dF_SA, sigma_a, S_D sigma_a, N and n / N of each
   pair, and D.
6. The utilization of a bolt is the largest of its cases and of `fatigue_pairs`. A table bolt x case gives the governing rows.
7. Output per bolt: the input with its origins, the geometry and `preload` (F_V, F_Z, alpha_A, F_M,max, F_M,min, rule). Per case:
   the FE values, the calculator result and F_S,max.

### Checks
FEAB refuses:
- an analysis that is not static or has no FE bolts;
- an unknown case, bolt, field or `preload_meaning`, and F_A, F_Q or M_b in the overrides;
- lines along the axis that cross different parts, or no part: give the override `layers`;
- a pair that is not [case_a, case_b, cycles], has no case_a or a case that is unknown or not assessed, or has cycles <= 0;
- assessed cases with different temperature fields when a material depends on the temperature.

Self-checks, added to those of the calculator:

| Check | Tolerance |
|---|---|
| F_bolt . e = F_axial of the FE bolt | 1e-6 x scale |
| F_A of the preload case through the plane = 0 | 1e-6 x scale |
| Working stress of the calculator = the FE route | 1e-9 |
| F_M,min of the calculator = the preload rule | 1e-9 x F_M,max |

Warnings:
- the sum of the layers differs from the FE grip by more than 1 %, or there is a gap along the axis;
- no FE preload, or `preload` / `preload_value` in the overrides (F_M then does not use the FE preload).

The row `fatigue_pairs` counts only for steel bolts of ISO 898-1.

### Validation
`tests/test_bolt_assessment.py`: two bonded steel plates 40 x 40 x 10, M10 8.8, F_V = 10 kN. The top face has F_A = 4 kN and F_Q =
500 N.

| Case | Deviation |
|---|---|
| F_A = 4 kN and F_Q = 500 N through the plane | 1e-9 |
| F_SA and F_PA of the calculator = the FE values | 1e-9 |
| F_S,max = F_M,max + F_SA; working stress against the hand calculation of VDI 2230 R8 | 1e-12 |
| `after_settlement`: F_Z = 3213 N, F_M,min = 13 213 N, F_M,max = 1.6 F_M,min = 21 142 N | 1e-12 |
| Pairs: Tension - zero, 1e5 cycles, and Tension - preload case, 3e6 cycles; S_D = 40 so that the range reaches the curve: D against the hand sum | 1e-12 |
| Temperature case, bolt alpha 2.4e-5 1/K, steel plates, +50 K: F_A = 0, the bolt force falls, F_PA = -F_SA, `fe_clamp_force` counts | 1e-9 |

- Measured Phi_FE = 0.0102, Phi_K = 0.176, n_FE = 0.058: the load acts on the whole top face, far from the bolt.
- In the pairs case the axial part alone gives D = 0.0025.
- `assembly_max` gives F_M,max = F_V, `assembly_mean` gives (F_M,max + F_M,min) / 2 = F_V. `alpha_A` = 1.4 changes only F_M,max,
  and a given `preload_value` is kept.
- In the preload case F_axial = F_V, F_A = 0 and F_S,max = F_M,max. A given n gives F_SA = n Phi_K F_A.

### Sources
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015. Load factor Phi_n = n Phi_K, F_SA = Phi_n F_A, F_PA = (1 - Phi_n) F_A, F_S,max; R1 / R2 (F_M,min = F_Kerf + F_PA + F_Z + dF_Vth, F_M,max = alpha_A F_M,min), R9 (sigma_ASV, S-N curve of the bolt).
2. FEA Studio (local reference implementation): `fea_core/joints/evaluate.py` (`step_forces`), `fea_core/joints/assess.py` (`bolt_case_forces`, `case_forces`); not a publication.

## bolt_clamp

### Purpose
The clamp force F_K is the compressive force that the clamped parts transmit through the joint plane near the bolt. FEAB
calculates it in `static`, `harmonic`, `random_vibration`, `response_spectrum`, `transient` and `explicit_dynamics`. No command is
necessary: the values and warnings are in the results. FEAB checks:
- separation: F_K below zero;
- a required clamp force, for sealing or against slip;
- opening of the bonded interface (static only).

Fields of the bolt for these checks:

| Field | Default | Meaning |
|---|---|---|
| `clamp_min` | 0 | required clamp force in N, for example for sealing |
| `slip_F_Q`, `mu_T` | none | transverse force to carry by friction, and the friction coefficient |
| `q_F` | 1 | number of friction interfaces |
| `k_peak` | 1 | factor of the amplitude in `harmonic` and of the peak in `response_spectrum`; 0 = the static clamp force alone |
| `k_random` | 3 | factor of the RMS (1 sigma) in `random_vibration`; 0 as above |
| `clamp_phi` | none | a given load factor, for example Phi_n of [bolt_joint](analytic_joints.md#bolt_joint) |

### Method
The joint plane and the bolt cell are those of [bolt_assessment](#bolt_assessment). One bolt takes the whole interface of the
pair.

```
F_K = -e . sum s_i (K_u u)_i          over the cell nodes i
F_A = dN - dF_K                       Phi_FE = dN / F_A
F_K,VDI = F_V - (1 - Phi) F_A
F_K,req = max(clamp_min, slip_F_Q / (mu_T q_F))
```

- K_u u = the nodal forces of the elements of the head-side part, thus the force of the nut-side part on it.
- e = the axis from the head to the nut, s_i = the share of the node in the cell. F_K > 0 is compression.
- The part of this force normal to e is the shear of the interface, F_Q,int.
- The second line is the equilibrium N = F_A + F_K of the head-side part; N is the axial force of the bolt. dN and dF_K are the
  values of the load case alone.
- F_K,VDI is the estimate of VDI 2230 [1] with Phi = Phi_FE, and also with `clamp_phi`. The results give both and the difference
  to the FE value.
- F_K,req is also that of VDI 2230 [1]: F_KQ = F_Q / (q_F mu_T).

Opening indicator (static): sigma_nn = n . S n of the nodal stresses on the interface faces of the cell. n is the outward normal
of the head-side part. The indicator gives the area with sigma_nn > 0 and the tensile force, the integral of max(sigma_nn, 0).

Dynamics:

```
F_K = w . u          w = K_u z          z = -e s_i on the cell nodes
F_K,static - k x amplitude >= F_K,req
```

- F_K is linear in the displacements. So it superposes like the other section forces of the bolt: complex amplitude, PSD and RMS,
  combined peak, or total history.
- k is `k_peak` or `k_random`. The time integrations check the minimum of the total history.
- F_K,static comes from the linked static analysis (`base_state`: preload case + `base_case`), or it is F_V.

### Why this option
- A bolted joint of a satellite structure must stay closed under the launch loads. VDI 2230 gives the residual clamp force from
  F_V, F_A and Phi [1]. The FE model gives F_A and its split without a second model.
- The nodal forces give the transmitted force exactly, because they are the equilibrium of the FE model. The integral of the nodal
  stresses is 1.5 ... 2.4 % from it (measured), because these stresses are averages of elements. It is used only for the opening
  indicator.
- The same cell as in `bolt_assessment` [2] gives the same force in both. The equal split of the boundary nodes gives two equal
  bolts equal cells.
- A linear function of u needs no new solution in the dynamics.
- k is a setting because a project can ask for another level. The usual choice for launch loads is 3 sigma of random vibration.

### Internal procedure
Module `feab/post/bolt_clamp.py`; peaks of the dynamics in `feab/post/bolt_dynamics.py`.

1. The model has for every bolt the joint planes, the cell nodes with their shares, and the interface faces. An interface face
   belongs to the cell of its centroid. `info["constraints"]["clamp"]` lists the planes.
2. `static` reports every plane; the thermal strain is included. The dynamics and `F_clamp` in `forces` use the plane nearest to
   the head.
3. Results:

   | Analysis | Values |
   |---|---|
   | `static`, `info["bolts"]["clamp"]` | F_K,req; per plane `preload_F_K`, `preload_F_A` |
   | the same per state (preload case + load case) | `F_K`, `F_K_case`, `F_Q_interface`, `F_axial_state`, `F_A`, `Phi_FE`, `F_K_VDI`, `F_K_FE_minus_VDI`, estimate with `clamp_phi`, opening indicator, margin F_K - F_K,req |
   | `harmonic` | `F_clamp_amplitude`, `F_clamp_at_Hz` |
   | `random_vibration` | `F_clamp_rms`, `F_clamp_3sigma`, `F_clamp_k_sigma` |
   | `response_spectrum` | `F_clamp_peak` |
   | these three | `static_F_clamp`, `k`, `F_clamp_min`, `F_clamp_max`, `F_K_req`, `clamp_margin` |
   | `transient`, `explicit_dynamics` | `F_clamp_min` and its time, `F_clamp_max`, `F_clamp_start`, `F_clamp_final` |

4. The command `bolt_curves` gives the curve of the component `F_clamp`.

### Checks
Warnings:
- F_K < 0, or F_K,static - k x amplitude < 0: the joint separates. **The linear results are not valid there, because the bonded
  interface still holds the parts together.**
- 0 <= F_K < F_K,req: below the required value; the text says "slip" when the slip requirement governs.
- The tensile force over the cell is above 1 % of the compressive force. The real joint opens there, a bonded one cannot; the
  warning gives the fraction of the area.
- No joint plane (the lines along the axis cross different parts, or only one part): there is no check for this bolt. `F_clamp` is
  then 0, and the peaks have no clamp values.

In the preload state the opened area is usually outside the pressure cone. The bonded parts are then stiffer than the real joint,
and Phi_FE is too small.

FEAB refuses `slip_F_Q` without `mu_T` > 0.

### Validation
`tests/test_fe_bolt_clamp.py`: the plates and the bolt of [bolt_assessment](#bolt_assessment), static F_A = 4 kN on the top face.

| Case | Value | Deviation |
|---|---|---|
| Static, F_K of the case against the internal force of the P1 elements at the interface | | 1e-16 |
| Preload alone: F_K = F_V | 10 kN | 1e-14 |
| N = F_A + F_K | | 1e-12 |
| F_A through the plane | 4000 N | 1e-9 |
| F_K = F_V - (1 - Phi_FE) F_A, Phi_FE = 0.0102 | 6040.9 N | 1e-10 N |
| Integral of sigma_nn against F_K; the same for the preload | | 2.4 %; 1.5 % |
| Two bolts on one interface: sum of the clamp forces = 2 F_V | | 1e-9 |
| The same: each bolt F_V (the box mesh is not mirror symmetric) | | 1.6e-4 |
| Linear function against the static F_clamp | | 1e-8 |
| Harmonic 0.5 Hz (f1 = 20.7 kHz) against the static F_clamp, axial load 1 kN | 989.6 N | 1e-10 |
| The same, side load 500 N | 0.14 N | 1e-8 |
| Random: F_clamp_rms against the integral of the PSD | 147.0 N | 1e-12 |
| Transient, preload only: F_clamp = F_V at every step | 10 kN | 8e-15 |
| Transient, damped step load settles to F_V + the static F_clamp | | 1.4e-7 |

- Tension acts over 41 % of the interface under F_A, and over 18 % under the preload alone.
- `clamp_min` = 7 kN gives a negative margin and a warning. Slip 1 kN with mu_T = 0.1 gives F_K,req = 10 kN. F_A = 2 MN gives F_K
  < 0 and the separation warning.
- F_clamp_k_sigma = 3 RMS. In the response spectrum F_clamp_peak is the combined value of the array, and `k_peak` = 2 with
  `clamp_min` = F_V gives the warning.

### Sources
1. VDI 2230 Blatt 1:2015-11 Systematic calculation of highly stressed bolted joints - Joints with one cylindrical bolt. VDI / Beuth (DIN Media), 2015. Residual clamp load F_KR = F_V - F_PA with F_PA = (1 - Phi_n) F_A; minimum clamp load against slip F_KQ = F_Q,max / (q_F mu_T,min). The numbers of the equations and steps are not verified. (not verified)
2. FEA Studio (local reference implementation): `fea_core/joints/evaluate.py` (`step_forces`: force through the joint plane, bolt cell by the nearest axis); not a publication.
3. NASA-STD-5020B (2021) Requirements for Threaded Fastening Systems in Spaceflight Hardware: separation (gapping) of preloaded joints under the limit loads as a design check. (not verified)

## tied

### Purpose
`tied` glues two parts that are meshed apart, with meshes that do not match on the interface. Examples: a unit on a panel, an
insert in a sandwich, a bracket on a frame, parts meshed one by one. It is the counterpart of the Nastran glue (BSURF / BGSET) and
of the Abaqus *TIE.

### Method

| Field | Default | Meaning |
|---|---|---|
| `slave` | required | selection of the faces with the finer mesh |
| `master` | required | selection of the faces of the other part |
| `tolerance` | 0 = half of the mean master edge | search distance in mm |
| `name` | slave - master | name in the messages |

Every slave node is projected onto the master tri6 faces: the nearest point of the curved face, by Gauss-Newton. Within the search
distance its displacement follows the master face at this point:

```
u_s = sum N_i(r, s) u_i
```

This is one equation per component, eliminated like the rigid faces (u = T w + c,
[constraint_elimination](kernel.md#constraint_elimination)). A gap within the search distance is bridged rigidly, without an
initial stress.

Not tied, with a note in the warnings:
- nodes farther from the master than the search distance;
- nodes that both faces share (already joined);
- slave DOFs that a support holds or another feature ties.

### Why this option
- The equations need no new unknowns and keep K symmetric positive definite. Every structural analysis with constraint equations
  takes them. `nonlinear_static` writes them into the CalculiX deck as *EQUATION.
- The tie holds a linear displacement field exactly. Its force transfer is not variationally consistent, because it is not a
  mortar method. So on non-matching meshes the patch test is passed only in the limit.
- The stiffness error of a uniaxial bar falls like 1 / n with the mesh, and the stress disturbance stays at the interface nodes.
- A mortar tie with tri6 faces needs dual shape functions, because the corner integrals of tri6 vanish. It is not in FEAB.
- The finer mesh belongs on the slave side: the coarse master face then carries the fine one. The other way round, master nodes
  between the slave nodes are not held, and the error is about 4 x larger.

### Internal procedure
Module `feab_plugins/tied.py`; the projection is in `feab/kernel/surface.py`.

### Checks
FEAB refuses:
- the same selection twice;
- no slave node within the search distance, or every slave node shared with the master;
- a master node that is itself tied (a chain of ties).

### Validation
`tests/test_tied.py`:

| Case | Deviation | Limit |
|---|---|---|
| Matching meshes tied: uniform stress | | 1e-9 |
| Interface 2 x 2 against 3 x 3 elements, refined together: stiffness of the bar | 0.24 %, 0.12 %, 0.08 % | |
| The same with the coarse mesh as slave | about 4 x larger | |
| The same: stress 2.5 mm from the interface; at the interface | uniform to 1.5 %; +-10 % | |
| Glued cantilever against one piece: tip deflection and the first frequency | | 2 % |
| The same model in the CalculiX deck (*EQUATION) against the own static | | 2e-6 |

A gap of 4 mm beyond the search distance is refused, and bridged with a larger `tolerance`.

### Sources
1. MSC Nastran Quick Reference Guide: BSURF, BGSET, BCTABLE (glued contact). (not verified)
2. T. A. Laursen: Computational Contact and Impact Mechanics. Springer, 2002 (node-to-segment and mortar coupling, the
   patch test).
3. B. I. Wohlmuth: A mortar finite element method using dual spaces for the Lagrange multiplier. SIAM J. Numer. Anal. 38
   (2000) 989-1012.

## weld

### Purpose
The FE weld gives the stresses in the throat of a weld in a solid model. The weld is a line with a throat a: there is no weld body
and no weld mesh. The command `assess_welds(analysis, cases, pairs)` checks each weld of a static analysis by segments:
- the static strength by EN 1993-1-8;
- optional: the fatigue of the throat (weld root), and of the plate at the weld toe (structural hot-spot stress).

It solves the analysis when necessary. `cases` = names with commas, empty = all. For a weld calculated by hand use the calculator
[weld](analytic_joints.md#weld).

### Method
The two parts must be meshed conforming: they share the nodes of their contact face.

| Field | Default | Meaning |
|---|---|---|
| `parts` | required | (A, B): A = the attached part, for example the web; B = the base part, for example the flange |
| `a` | required | throat in mm; for a butt weld the thickness of the joint |
| `lines`, `edges` | one is required | polylines [[x, y, z], ...], or the common edge of two face selections (side of the web, top of the flange) |
| `type` | `fillet` | `fillet`: equal legs, throat at 45 deg; `butt`: full penetration |
| `segments` | 10 | segments of each line |
| `width` | none | width of the bonded strip; none = the leg z = sqrt 2 a of a fillet weld, the full contact of a butt weld |
| `open_root` | true | the contact is bonded only in the strips |
| `root_contact` | true | contact pair on the open root in the nonlinear types |
| `root_mu`, `root_stiffness` | 0, 0 | friction of this contact (0 = none), and its stiffness (0 = 10 x the smallest E per mm) |
| `tolerance` | half the mean element edge of the contact | distance of the line from the edge of the contact |
| `fu`, `fy` | the lower Rm, Re of the parts | strength in MPa |
| `filler`, `beta_w` | matching; table 4.1 by the yield strength | filler metal; correlation factor |
| `gamma_M2`, `gamma_M0` | 1.25; 1.0 | partial factors |
| `base_material` | `steel` | `other`: the rows are informative |
| `fatigue` | none | settings of the fatigue check, see below |
| `name` | Weld n | name in the results |

A weld line lies on the edge of the contact face. A double fillet weld is two lines, one on each side.

Open root (`open_root` true):
- The contact stays bonded only in a strip along each weld line. The other nodes of the contact get copies for the elements of A.
  Thus the load goes from A into B only through the strips.
- A contact face is bonded when its centroid is within the strip width of a weld line of the pair (round ends). A face with a side
  on the line is also bonded.
- All nodes of the bonded faces stay shared, also those on the root line (the inner edge of the strip). All other contact nodes
  get a copy, also on the perimeter of the contact and beyond the ends of the strips. A node that a third part uses gets no copy.
- A butt weld without `width` bonds the full contact, so it has no open root.
- When the strips of the two lines of a narrow part overlap (web thickness <= 2 z), the full contact stays bonded.

With `open_root` false the contact stays bonded over its full area.

Contact of the open root (`root_contact`):

| Analysis | Faces of the open root |
|---|---|
| `nonlinear_static`, `nonlinear_dynamic` | a penalty contact pair: they press on each other in compression and open freely in tension |
| all linear types, or `root_contact` false | no contact: they can pass through each other, and the strips carry all of the compression |

- The pair is the same as that of the connection `contact`: pressure p = K x overclosure, Coulomb friction.
- The slave faces belong to A, the master faces to B. There is one pair per part pair, `Root A - B`. With several welds on this
  part pair, the first weld gives `root_mu` and `root_stiffness`.
- The connection `contact` with `parts` (A, B) opens a full contact face with the same node copy, for the elements of B.

Force of the weld. Each contact node goes to the nearest weld line of all the welds of the part pair (weld cell). Two lines at the
same distance share it equally. The internal nodal forces of the elements of A at these nodes are the force of B on A. FEAB sums
them per segment, as in [bolt_assessment](#bolt_assessment) and in FEA Studio [3]. The axes of a segment are:
- e: along the line;
- n: normal of the contact, out of A into B;
- o: in the contact plane, perpendicular to the line, from the inner part of the contact to the line (the side of a fillet weld).

```
f_n = F . n / L_s        f_o = F . o / L_s        f_l = F . e / L_s        [N/mm]
```

L_s is the length of the segment. The force of a node is spread over the segments by the length that its contact faces take on the
line. With the bonded root, `width` keeps only the nodes within this distance of the line.

Stresses in the throat:

| | Fillet weld | Butt weld |
|---|---|---|
| sigma_perp | (f_n + f_o) / (sqrt 2 a) | f_n / a |
| tau_perp | (f_n - f_o) / (sqrt 2 a) | f_o / a |
| tau_par | f_l / a | f_l / a |

Bending of the throat, from the moment m of the nodal forces about the centre line of the cell (r = position from this line):

```
m = sum (r x F) . e / L_s          sigma_bend = 6 |m| / a^2
```

- It counts for a butt weld and for a joint with one open fillet line, because nothing else carries the moment there. Then the
  checks use |sigma_perp| + sigma_bend, and a range is |d sigma_perp| + |d sigma_bend|. EN 1993-1-8 4.12 asks to avoid such a
  joint.
- Several lines carry the moment as a couple of their f_n. The rest in a strip is only listed (`m_N_mm_mm`).

Static checks of each segment, EN 1993-1-8 [1]:

| Weld | Check | Clause |
|---|---|---|
| fillet | sqrt(sigma_perp^2 + 3 (tau_perp^2 + tau_par^2)) <= f_u / (beta_w gamma_M2) | 4.5.3.2, table 4.1 |
| fillet | sigma_perp <= 0.9 f_u / gamma_M2 | 4.5.3.2 |
| butt | the same equivalent stress <= f_y / gamma_M0 | 4.7.1, resistance of the weaker part |

- A weaker filler (`filler`) decreases f_u (4.2).
- When a material depends on the temperature, f_u and f_y are the smallest Rm(T) and Re(T) on the weld lines in the assessed
  cases.
- The factor beta_w belongs to the grade, so it follows the yield strength at 20 degC.

Fatigue of the throat (field `fatigue`). Give one of the two:
- `spectrum` [(fraction, cycles)]: the range of each case is case - zero, multiplied by the fractions;
- `pairs` [(case_a, case_b, cycles)], case_b "" = zero: the range is the difference of the throat stresses of the two cases. The
  argument `pairs` of the command replaces these pairs.

```
Delta sigma_w = sqrt(sigma_perp^2 + tau_perp^2)          Delta tau_w = |tau_par|          D = D_sigma + D_tau
```

The curves are those of the calculator [weld](analytic_joints.md#weld): FAT curves of EN 1993-1-9 or IIW [2]. The IIW constant
amplitude check, eq. (4.2), takes one pair.

Hot-spot stress at the toe (`fatigue.hot_spot`, fillet welds only), IIW type "a" [4, 5]:

```
sigma_hs = 1.67 s(0.4 t) - 0.67 s(1.0 t)      fine points
sigma_hs = 1.5 s(0.5 t) - 0.5 s(1.5 t)        coarse points
FAT x (25 / t)^n                              for t > 25 mm
```

| Quantity | How FEAB gets it |
|---|---|
| toe on B | the point of the weld line moved by the leg z along o (field `leg`, default sqrt 2 a) |
| toe on A | the same point moved by z along -n; the free face of A is assumed normal to the contact (T- and cruciform joints) |
| t | thickness of the plate at the toe: a ray through the part (on B along n, on A along -o), or `t_base`, `t_attached` |
| s | normal stress in the direction u away from the weld, s = u . sigma . u, at the given distance from the toe |
| sigma | nodal stresses of that part only, interpolated by the tet10 shape functions, 1e-3 t below the surface |

| Field of `hot_spot` | Default | Meaning |
|---|---|---|
| `detail` | `load_carrying` | FAT 90; `non_load_carrying`: FAT 100 |
| `fat` | by `detail` | a given FAT |
| `plates` | `both` | `both`, `base` (B) or `attached` (A) |
| `points` | `auto` | `fine`, `coarse`; `auto` = fine when the mean element edge h at the points is <= 0.6 t |
| `thickness_exponent` | 0.3 IIW, 0.2 EN 1993-1-9 | n of the thickness correction |

The damage uses the normal stress curve (m = 3) of the chosen code. It is the row `hot_spot_fatigue` with a spectrum, or the toe
part of the pair sum.

### Why this option
- A weld body needs a weld solid in the CAD model and a fine mesh of it. A line with a throat needs neither.
- The force through all the welds of a part pair is exact (statics of part A). The strips give it without a contact analysis and
  without a new mesh: only the discrete model has the copies.
- The default strip is the leg z, the width of a real fillet weld on the plate. A narrower strip is set in `width`.
- FEA Studio [3] found that shared nodes outside the weld carry load past it: 11.9 kN instead of 20 kN went through the weld. Thus
  every contact node that is not on a bonded face gets a copy.
- The internal nodal forces of one part are exact ([recovery](kernel.md#recovery), the same rule as K). They do not need the
  stresses at the nodes.
- The in-plane force f_o under tension of a T-joint is the interaction of the strip and the flange. It stays with the open root
  and with nu = 0 (see Validation).
- The IIW hot-spot stress is the standard method for the toe of a fillet weld in a shell or solid model [4, 5]. It needs only the
  surface stresses of the plate. FEA Studio [3] uses the same points and weights.
- The hot-spot stress uses the nodal stresses of one part. An average across the contact mixes the stresses of the two plates.

Limitations (key `limitation` of the result):
- The strip is not a weld body. The stiffness of the weld profile is not in the model, and the strip lies inside the contact; a
  real fillet weld is beside it.
- In a linear analysis the open root transfers no pressure. Under compression this is conservative for the weld.
- **The hot-spot stress has only the effect of the attached part, not the stiffening by the weld profile. It can be lower than
  with a modelled weld (unsafe side).** Check a critical toe with a model of the weld body.

### Internal procedure
Modules `feab_plugins/weld.py` (feature) and `feab/post/weld_assessment.py` (strip rule and assessment).

1. Copy of the nodes: it comes before all other features, for the welds of the analysis and of all analyses that it takes results
   from. Linked analyses thus have the same nodes.
2. `info["open_root"]` gives per part pair the contact area, the bonded area, the strip widths and the number of copies. The
   display and the probes map every copy back to its original node. Nodal values of the unsplit mesh (temperatures of a heat
   analysis without welds) are put on the split mesh.
3. Check of the line at each solution: 10 points on each span must be within `tolerance` of a node of the contact edge.
4. `edges`: the common nodes of the two selections are joined into an open or closed polyline.
5. Assessment: n is the area-weighted normal of the nodes of the segment. o goes from their weighted centroid to the line.
6. Output per weld: `root` (open or bonded), `strip_width_mm`, strengths and resistances. Per case it has the table of the
   segments, the governing segment, the force of the weld and its share of the contact force. `fatigue_pairs` and `hot_spot` give
   the ranges, FAT and D. The utilization of the weld is the largest of the cases and of the pairs.
7. Root contact: the results have the contact fields (pressure, opening, slip, status) at the copied nodes. `info["contacts"]` has
   the force of the pair, `info["weld_root_contact"]` its parts and welds.
8. The root line belongs to both faces of the pair. The contact force there cancels in the model, but CalculiX counts it in the
   pair force CF. CF is thus a little larger than the force through the open root (1.7 % on the coarse mesh of the validation).

### Checks
FEAB refuses:
- the same part twice, no line and no edge, a <= 0, a line with fewer than two points;
- an unknown part, parts without a common face, `edges` that give a branched edge or more than one piece;
- a line that is not on the edge of the contact (for example above it on the web, or through its inner part);
- a fillet line with its cell on both sides of the line, a line without a cell node, strips without a contact face;
- welds of one part pair with the parts in the other order or with different `open_root`;
- a weld and a `contact` on the same part pair;
- no strength (no `fu` / `fy` and no Rm / Re), an unknown filler;
- fatigue settings without a spectrum and without pairs; IIW constant amplitude with more than one pair;
- a pair with an unknown case, without case_a or with cycles <= 0;
- in `assess_welds`: an analysis that is not static, an unknown case, cases with different temperature fields when a material
  depends on the temperature.

Self-checks per weld and case:

| Check | Tolerance |
|---|---|
| Sum of the segment forces = the force of the weld cells | 1e-9 x scale |
| Force of the weld = the force through the full contact (one weld on the pair, and no `width` or an open root) | 1e-9 |
| Equilibrium of part A: contact force + external loads and reactions on its other nodes = 0 (not when A touches other parts) | 1e-6 x scale |

Warnings:
- a fillet weld with a < 3 mm (4.5.2); a joint with one fillet line only (4.12);
- a base material that is not steel: the rows are informative;
- a butt weld whose a x length is more than 1.1 x its contact area: a is too large and the stresses are too low;
- bonded root: a strip (`width`) with less than 99 % of the contact force, so the weld stresses are too low;
- not assessed: a pair with a case outside `cases`, and pairs of the command for a weld without fatigue settings;
- hot-spot not assessed: a butt weld, no thickness (the ray does not leave the part), a reference point outside the part.

### Validation
`tests/test_fe_weld.py` (case W1 of FEA Studio [3]): T-joint, flange 40 x 100 x 10, web 10 x 100 x 30, S235, bottom clamped. The
two fillet welds have a = 5 and L = 100. The strips (leg 7.07 mm) cover the 10 mm web, so both roots give the same numbers.

| Case | Deviation |
|---|---|
| F = 10 kN along the weld: the two welds carry F; mean tau_par = F / (2 a L) = 10 MPa | 1e-9 |
| F = 20 kN across: throat stresses against `welds.throat` and the hand formula sigma_perp = tau_perp = f / (sqrt 2 a) | 1e-14 |
| The same: (sigma_perp + tau_perp) / 2 = f_n / (sqrt 2 a) | 1e-9 |
| Sum of the two welds = the contact force; = -F | 1e-9; 1e-7 |
| Equilibrium of part A | below 2e-10 N |
| `edges` against the same line in `lines` | 1e-9 |
| Fatigue rows against `welds.damage` | 1e-12 |

- Each weld carries about half of the 10 kN: 4992 and 5008 N, because the mesh is not mirror symmetric.
- Under 20 kN: f_n = 100.4 and 99.6 N/mm, f_o = 15.4 N/mm, governing utilization 0.097 (directional method).
- Bonded root: a strip of 3 mm carries 44 % of the contact force and gives the warning.

`tests/test_revision_model.py`, butt weld in a cantilever 40 x 10 of two parts: M = 125 N m at the weld gives 187.5 MPa. A tension
of 60 kN gives 150 MPa (both with the limit 5 %).

`tests/test_fe_weld_root.py`, open root: flange 60 x 100 x 10, web 20 x 100 x 30, element 2.5 x 10 x 5 mm. The fillet welds a = 3
(leg 4.24 mm) are at x = 20 and x = 40.

| Line forces, N/mm | Open root | Bonded root |
|---|---|---|
| Shear 10 kN along the welds: f_l at the ends | 21.5 | 18.9 |
| Tension 20 kN: f_n | 100.0 | 100.1 |
| Tension 20 kN: f_o; with nu = 0 | 16.0; 13.6 | 11.2; 8.9 |
| Lateral 5 kN: f_n (the strips have a larger lever) | 94.1 | 101.7 |

- Under shear the two curves of f_l differ by at most 3.3 N/mm (limit 3.5) at a peak of 62 N/mm.
- Bonded area 1000 of 2000 mm^2 (two strips of 5 mm). 147 nodes are copied, all in the open middle (25 < x < 35).
- The forces of the web elements at the copies are below 1e-9 F: the load goes only through the strips. With the bonded root 41 %
  of the tension goes through the middle half of the contact.
- Both roots: the welds carry the shear and the mean tau_par = F / (2 a L) to 1e-9, and the tension to 1e-6. The self-checks pass.
- `open_root` false gives the displacements of the model without welds, bit for bit.
- No mechanism: there is no rigid mode, and the natural frequencies are 0.9 ... 7 % lower than with the bonded root. The total
  mass is the same to 1e-12.
- The split model in CalculiX: displacements 2.3e-7, von Mises 1.0e-5, reactions 1.1e-8.
- The Nastran export writes each copy as its own GRID. The comparison must match by GRID id, because the coordinates coincide.
- A linked `fatigue` analysis gets the same split mesh. A butt weld without `width` copies no node.

`tests/test_fe_weld_root_contact.py`, root contact, table for `nonlinear_static`: flange 60 x 20 x 10, web 20 x 20 x 30, element 5 x 10 x
5 mm. One fillet weld a = 3 is at x = 20 (bonded x 20 ... 25, open x 25 ... 40). The web top is pushed and pulled by 20 kN.

| Case | Without root contact | With root contact |
|---|---|---|
| Push: penetration of the copied nodes | 0.210 mm | 5.6e-5 mm = p / K (p max 85 MPa, K = 2.1e6 MPa/mm) |
| Push: largest displacement | 0.346 mm | 0.009 mm |
| Pull: displacements | reference | the same (difference 0); contact pressure and pair force 0 |

- Push: 13 847 N at the copies + 6153 N through the strip = 20 kN to 1e-5. The pair force CF = 14 082 N is 1.7 % above the force
  at the copies (the shared root line). The tangential force is 0.09 N.
- The pair has 12 slave and 12 master faces. A `static` analysis gets no pair.
- `nonlinear_dynamic` writes the same pair. The push as a ramp over 0.4 ms, held for 0.1 ms, ends at the static pair force
  (2 %) with the penalty overclosure only.

`tests/test_weld_hot_spot.py`:

| Case | Deviation |
|---|---|
| T-joint, damage of a pair against `welds.damage` of the hand differences | 1e-12 |
| Pair Tension - zero, 1e6 cycles = the spectrum row of the case | 1e-12 |
| Linear field sigma_xx = 30 + 2 x (box 60 x 20 x 10): sigma_hs for the fine and the coarse points; sigma_zz does not enter | 1e-12 |
| Thickness correction (25 / t)^n | 1e-15 |
| Plate with an attachment (below): damage against `welds.damage`, IIW, FAT 100 | 1e-12 |

- Plate 200 x 40 x 10, S355, axial force 20 kN (nominal 50 MPa), clamped end. A transverse attachment 10 x 40 x 30 has two fillet
  welds a = 5. The toe is at x = 95 - 5 sqrt 2; the ray gives t = 10 for the plate and for the attachment.
- Measured sigma_hs / sigma_nom = 0.995 ... 1.003; with half the element size and with an attachment 40 mm long 0.994 ... 1.006.
  The plausible range is 0.98 ... 1.3. The value is low because the load is axial and the weld profile is not modelled.
- A given t = 40 mm gives FAT 90 (25 / 40)^0.3 and the points at 0.4 t and 1.0 t. Pairs of the command replace those of the weld.

### Sources
1. EN 1993-1-8:2005 Eurocode 3 - Design of steel structures - Part 1-8: Design of joints, 4.5 (fillet welds: 4.5.3.2
   directional method, table 4.1 beta_w), 4.7.1 (full penetration butt welds), 4.2 (filler metal).
2. Hobbacher A.: Recommendations for Fatigue Design of Welded Joints and Components, IIW-1823-07 (ex doc.
   XIII-2151r4-07 / XV-1254r4-07), December 2008, sections 3.2 and 4.3; EN 1993-1-9:2005, 7.1 and table 8.5.
3. FEA Studio (local reference implementation): `fea_core/joints/evaluate.py` (weld segments along the root line,
   sigma_perp, tau_perp, tau_par), `fea_core/joints/fem.py` (`open_weld_roots`), `fea_core/joints/assess.py`
   (`assess_weld`), verification case W1 (`verification/joint_cases.py`); not a publication. Hot-spot: `_toe_points`,
   `toe_hotspot`, `fat_toe` with the thickness correction.
4. Hobbacher A.: Recommendations for Fatigue Design of Welded Joints and Components, IIW-1823-07, December 2008,
   section 3.3.3 (structural hot-spot stress, surface extrapolation type "a": 0.4 t / 1.0 t with 1.67 / -0.67, coarse
   mesh 0.5 t / 1.5 t with 1.5 / -0.5), table {3.3}-1 (FAT 90 load-carrying, FAT 100 non-load-carrying fillet welds),
   section 3.5 (thickness correction, n = 0.3 for the toe of transverse fillet welds). The exact section and table
   numbers are not verified against the text.
5. Niemi E., Fricke W., Maddox S. J.: Fatigue Analysis of Welded Components - Designer's Guide to the Structural
   Hot-Spot Stress Approach. IIW / Woodhead 2006; 2nd edition: Structural Hot-Spot Stress Approach to Fatigue Analysis
   of Welded Components, Springer 2018. (not verified)
6. EN 1993-1-9:2005, annex B (hot-spot categories 100 and 90) and table 8.5 (thickness reduction (25 / t)^0.2).
   (not verified)
