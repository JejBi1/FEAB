# stress_intensity: J and K of a meshed crack

## Purpose
The J-integral and the stress intensity factors K_I, K_II, K_III along a straight crack front that is part of the mesh of a
solved static analysis. A crack that is not meshed is assessed by `crack_assessment` ([assessment_en.md](assessment_en.md)).

## Use
`stress_intensity(analysis, start, end, direction, case="", points=11, radius=0, contours=5)`; MCP `feab_stress_intensity`; in
the window Tools > Assessments.

- Geometry: a seam of the mesh (mesh setting `cracks`, recommended), a thin slit with a sharp tip, or half of the body cut at the symmetry plane (support on the ligament only). The
  half is recognized: J and K_I are doubled, K_II = K_III = 0.
- `start`, `end`: the ends of the front, on an edge of the geometry. `direction`: the direction of crack growth.
- `radius`: the outermost contour (0 = 5 element lengths at the front); the contours lie between half the radius and the radius.
- Mesh: refine it at the front (refinement spheres along it); the positions may not be closer than the element length.
- Result per position: J [N/mm], K_I, K_II, K_III and K_J = sqrt(E' J) [MPa sqrt(m)] as means of the contours, and the spread
  of J. 1 MPa sqrt(m) = 31.62 MPa sqrt(mm).

## Method
Axes: x1 growth, x2 normal of the crack, x3 tangent of the front. Domain integral [1, 2] with the nodal weight q = q_r(r) q_s(s):

- J int q_s ds = int_V (sigma_ij u_j,1 - W delta_1i) q,i dV
- the interaction integral [3] with the plane strain Williams field of each mode (K = 1); K_I = E' I / 2, K_II = E' I / 2,
  K_III = mu I, E' = E / (1 - nu^2). On the end faces of the body int n_i sigma^a_ij u_j,1 q dA is subtracted: the auxiliary
  field, unlike the body, is not free of traction there.

The integrand is assembled once into a nodal vector (the Gauss points of the stiffness); each contour and position is a dot
product.

## Limits
- `static` on a tet10 mesh only, linear isotropic material, one material in the domain, a straight front.
- Thermal strains in the case: an error. A load inside the domain (pressure on the faces, body force): a warning, its work is missing.
- The domain may not reach another surface (notch root, hole, back face): an error.
- No contact of the crack faces; K_I < 0 gives a warning.
- At a free surface the singularity is not exactly r^-0.5; K at the end points is a conventional value.

## Verification
- `test_williams_gradient_...`: the derivatives of the fields numerically, free crack faces, 1 / sqrt(2 pi r) on the ligament.
- `test_mixed_mode_of_a_given_field`: given K_I, K_II, K_III come back within 3 % on every contour.
- `test_edge_crack_in_tension_against_tada`: edge crack a/W = 0.5 [4]: 2.4 to 3.2 % low with elements of a/10, 1.3 to 1.7 % with a/20.
- `test_seam_with_quarter_points_against_tada`: the whole plate with a seam, elements of a/5: 1.0 % off with quarter points,
  4.8 % without.
- CT specimen W = 40, B = 10, a = 15 mm, 1000 N against Abaqus (contour integral, C3D20R), `vypocty/CT_vzorek`: K_I at
  mid-thickness 115.3 against 115.2 MPa sqrt(mm), at the surface 101.2 against 98.7 (seam, quarter points, elements of 0.2 mm).

## References
1. F. Z. Li, C. F. Shih, A. Needleman: A comparison of methods for calculating energy release rates. Eng. Fract. Mech. 21 (1985).
2. C. F. Shih, B. Moran, T. Nakamura: Energy release rate along a three-dimensional crack front in a thermally stressed body.
   Int. J. Fracture 30 (1986).
3. J. F. Yau, S. S. Wang, H. T. Corten: A mixed-mode crack analysis of isotropic solids using conservation laws of
   elasticity. J. Appl. Mech. 47 (1980).
4. H. Tada, P. C. Paris, G. R. Irwin: The Stress Analysis of Cracks Handbook, 3rd ed., ASME 2000.
