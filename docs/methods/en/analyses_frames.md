# Analyses: frames

Frames and trusses made of nodes, members and sections, without a mesh: statics, natural frequencies and linear buckling.
What a default "required" means: [analyses: statics](analyses_statics.md).

## frame_static

### Purpose
Node displacements, reactions, diagrams of N, V, T and M, and the extreme normal stress of frames and trusses.

### Method
The exact spatial Timoshenko beam element [1]; local x = member axis, y and z = principal axes of the section:

```
axial EA/L      torsion GJ/L (J = Saint-Venant constant)
bending in the planes xy and xz, each with   phi = 12 EI / (G A_s L^2)
```

- One element per straight member is exact for nodal loads, linear distributed loads and temperature.
- Equivalent loads of a linear q: integral N^T q dx with the Timoshenko shape functions (3 Gauss points, exact to degree 5).
- Hinges (released end forces): static condensation K* = K_rr - K_rc K_cc^-1 K_cr.
- Diagrams follow analytically from the end forces: N and V quadratic, M cubic, displacements to degree 5. They are sampled
  uniformly and at every V = 0.

### Why this option
- The exact element needs no subdivision: the system is small and the diagrams are exact.
- Shear deformation is included by default (`Frame.shear`); A_s = infinity gives the Euler-Bernoulli beam.

### Internal procedure
- Setting: `samples` 21 per member; at most 11 above 150 members and 7 above 600.
- Section axes: without `up`, z follows the global Z. A member within 18 degrees of the vertical (|x_z| >= 0.95) takes the
  global X. **The section turns when a member passes this limit: give `up` for inclined columns.**
- Shear areas: [shear_areas](analytic_members.md#shear_areas) [2]. Shear centre = centroid, no warping.
- Arcs: chords of at most `arc_angle` (default 2 degrees), at least 8 (error O(h^2)).
- A torque released at the end of an arc is condensed in the end chord, although it changes along the arc. The largest torque
  of a quarter circle is off by 8 % with chords of 2 degrees and by 2 % with 0.5 degrees.
- Straight members without torsion (truss, released torsion) get J = 0. A spring stops the spin of their interior nodes
  about the member axis; it does not change the solution.
- Temperature: axial strain alpha dT, curvature alpha dT_g / h (h = depth of the section outline).
- One rslab factorization in float64 for all cases, refinement to 1e-14 (at most 5 steps).

### Checks
- Balance of forces and moments with the exactly integrated loads: an imbalance above 1e-6 is an error. The scale is at
  least 1e-9 max(EA), the force of a strain 1e-9. The nodal residual is reported (`node_residual`).
- Mechanism: error with its node. Three inverse iterations on K + 1e-8 diag(K) find the largest free motion.
- A node that nothing holds, a load on a node without a member, released forces that exclude each other: error with the name.

### Validation
| Case (`tests/test_frame_cases.py`) | Limit |
|---|---|
| F1 cantilever with shear and torsion; F2 simple beam | 1e-9 |
| F3 portal frame (slope-deflection) | 1e-5 |
| F4 quarter arc against Castigliano | 2e-4 (chords 0.5 degree), 2e-3 (2 degrees) |
| F5 truss; F6 Gerber beam; F10 rotated section, rotational spring; F11 node equilibrium in space | 1e-10 |
| F14 temperature | 1e-12 |

`tests/test_frame.py`: stiffness = strain energy (1e-11), rigid-body null space, hinge (3qL/8 to 1e-12), mechanism message.

### Sources
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, New York, 1968 (Dover reprint 1985).
2. G. R. Cowper: The shear coefficient in Timoshenko's beam theory. Journal of Applied Mechanics 33 (2), 335-340, 1966.
3. W. C. Young, R. G. Budynas, A. M. Sadegh: Roark's Formulas for Stress and Strain, 8th edition. McGraw-Hill, 2012.

## frame_modal

### Purpose
Natural frequencies and mode shapes of a frame.

### Method
K phi = lambda M phi with the consistent Timoshenko mass [1]: translation rho A, rotary inertia rho I, torsion rho (I_y + I_z).
4 Gauss points integrate it exactly to degree 7. One element is not exact for the mass (error O(h^2)), so straight members are
divided into `segments` elements.

### Why this option
The eigensolver of `modal` proves by the Sturm count that no mode is missing ([solvers: arpack](solvers.md#arpack)) [2].

### Internal procedure
- Settings: `modes` 10, `segments` 8. Dense LAPACK up to 900 free DOFs, ARPACK above.
- Participation, effective masses, total mass and the rule for rigid modes: as in [modal](analyses_dynamics.md#modal).
- A frame without supports and springs is a free body: 6 more modes, shift 1e-6 min(K_ii / M_ii). The scale of the rigid
  modes, max(K_ii / M_ii), leaves out the springs against the spin.

### Checks
- Residual of every elastic pair, completeness by the Sturm count.
- A mechanism of a held frame (with its node), a section material without density: error.

### Validation
| Case | Limit |
|---|---|
| F7 simple beam: bending modes 1, 2, 3 (weak axis); strong axis; torsion | 1e-4, 1e-3, 5e-3; 5e-4; 3e-3 |
| F12 torsion: error with 8 elements / error with 16 | 4.0 +- 5 % (order two) |
| Timoshenko frequency of a simple beam (`tests/test_frame.py`) | 2e-4 |

F7 and F12: `tests/test_frame_cases.py`.

### Sources
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968.
2. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide. SIAM, 1998.

## frame_buckling

### Purpose
Linear buckling: the load factors of one reference load case and the buckling shapes.
**No imperfections, plasticity, warping or lateral-torsional modes: check the members by EN 1993-1-1, 6.3 [3] as well.**

### Method
```
(K + lambda K_G) phi = 0        K_G = integral N(x) N_v'^T N_v' dx      N > 0 in tension
```

- K_G [1] uses the Timoshenko functions (3 Gauss points), which include the Engesser shear correction [2].
- K_G of a compressed member is negative. FEAB solves B phi = nu K phi, B = -K_G, lambda = 1/nu, the largest nu first.
- The Sturm count of K + sigma K_G gives the number of load factors in (0, sigma).

### Why this option
- The own geometric stiffness with the shared eigensolver gives a proved set of the lowest load factors.
- MYSTRAN is not used as a check: it did not converge for spatial frames with bending-torsion modes.

### Internal procedure
- Settings: `modes` 4, `segments` 8, `torsion` 0 (1 adds the term N (I_y + I_z) / (A L) to the Saint-Venant torsion).
- Exactly one load case, the reference load; its statics run first.
- Dense LAPACK up to 900 free DOFs, ARPACK above.
- Only lambda > 0 is reported; lambda < 0 means a reversed load. Shapes have max |translation| = 1.

### Checks
- No member in compression (N < -1e-12 max |N|), no positive load factor: error.
- Residual of every pair.

### Validation
| Case (`tests/test_frame_cases.py`) | Limit |
|---|---|
| F13 Euler, beta = 1 (4 / 8 elements) and beta = 2 (2 / 4 elements) | 1e-3 / 1e-4 |
| F13 Euler, beta = 0.699 (20.19 EI/L^2) | 5e-4 |
| F9, F13 with the Engesser correction | 2e-4 |

### Sources
1. J. S. Przemieniecki: Theory of Matrix Structural Analysis. McGraw-Hill, 1968 (geometric stiffness).
2. S. P. Timoshenko, J. M. Gere: Theory of Elastic Stability, 2nd edition. McGraw-Hill, 1961 (section 2.17, effect of the shearing force on the critical load).
3. EN 1993-1-1:2005 Eurocode 3: Design of steel structures - Part 1-1: General rules and rules for buildings, clause 6.3.
