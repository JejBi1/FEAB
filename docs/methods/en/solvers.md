# Solvers and the mesher

| Task | Program | Where it runs |
|---|---|---|
| Linear systems: statics, heat, implicit time steps, direct harmonic response | [rslab](#rslab) (without it [SuperLU](#superlu)) | compute worker of FEAB |
| Natural frequencies, buckling | [ARPACK](#arpack); small problems [LAPACK](#lapack) | compute worker of FEAB |
| Nonlinear analyses, hex20 meshes, cross-check of the linear results | [CalculiX](#calculix) | separate program |
| Mesh | [Gmsh](#gmsh), [local_refinement](#local_refinement) | child process |

- All of them are open and may be distributed with GPL-3.0-or-later. FEAB does not use Intel MKL.
- FEAB has no equation solver and no eigensolver of its own. Its own code is the assembly, the time integration, the analytic
  formulas and the connection to these programs.

## rslab

### Purpose
rslab solves the sparse linear systems of all linear analyses:
- statics, heat, implicit time steps, the static correction of the response analyses;
- the shift-invert operator of the eigensolver;
- the frequency sweep of the direct harmonic method.

It also gives the inertia of a factor (the numbers of positive, negative and zero pivots) for the Sturm count.

### Method
rslab factors a symmetric matrix as P A P^T = L D L^T with Bunch-Kaufman pivoting (1 x 1 and 2 x 2 blocks) [2]. The same path works for
complex symmetric matrices (A = A^T, not Hermitian). A solve is two triangular solves and one block-diagonal solve for
each right-hand side.

### Why this option

| Alternative | Why FEAB does not use it |
|---|---|
| MUMPS | The licence CeCILL-C, which the FSF lists as incompatible with the GNU GPL [3]. |
| HSL MA57 / MA97, Pardiso, Intel MKL | They cannot be redistributed with FEAB. |
| CHOLMOD | Positive definite matrices only: no inertia, so no Sturm count. |
| hypre BoomerAMG (iterative) | On thin parts 13-14 times slower than the direct solver, 200-330 PCG iterations, needs MS-MPI [4]. |
| Block low-rank factorization (BLR) | No memory gain in the same measurements [4]. |

rslab has the MIT licence, a Windows wheel, the inertia and a memory plan before the factorization [1].

### Internal procedure
1. The symbolic analysis runs once. It gives the memory plan for float64 and float32.
2. FEAB selects the precision, see [memory_plan_precision](kernel.md#memory_plan_precision).
3. One factor serves all load cases.
4. The inertia is checked. A float64 factor with negative, zero or perturbed pivots stops the solve: "the stiffness matrix is not positive
   definite ... a free body or a mechanism?".
5. Each solution is refined in float64 to a backward error of at most 1e-12.

When float32 is not good enough (wrong inertia, or the refinement does not converge to an estimated relative error of 1e-8), FEAB
makes the factor again in float64. When float64 does not fit the budget, the error gives both memory numbers.

Several factors of the same pattern reuse the symbolic analysis:
- the Newton iterations of radiation in `heat` and `transient_heat`;
- the Sturm count of the eigensolver;
- the frequency sweep: one complex128 factor for each frequency, at most 20 refinement steps.

Reuse between analyses:
- The compute worker keeps the stiffness, the consistent mass and the symbolic analysis. The key is a SHA-256 digest of all inputs.
- A static and a modal analysis with the same supports on the same mesh so assemble and analyse K once. The result lists what
  was reused (`reused`); it is the same bit for bit.
- There is one value of each kind, in at most half of the free memory. A changed model never holds two matrices.

What the user does not see:
- The memory budget is 80 % of the free RAM, unless `set_memory_budget` sets it.
- rslab ends its process when an allocation fails. So the meshed analyses run in the compute worker: the session survives and starts
  a new worker for the next solve.

### Checks

| Check | Result |
|---|---|
| Not even float32 fits the memory budget | error before the factorization (`MemoryPlanError`) |
| Inertia other than (n, 0, 0), or a perturbed pivot | float32: repeated in float64; float64: error |
| Backward error between 1e-12 and 1e-8 after the refinement | warning |
| Backward error above 1e-8 | error "the system is nearly singular" |

The warnings are in the results of the analysis (`info["warnings"]`) and in the checks of its project card.

### Validation

| Case | Deviation or result | Test |
|---|---|---|
| Uniform tension | displacements 1e-9, reaction 1e-10 | `tests/test_static.py` |
| Body without supports, indefinite matrix | refused | `tests/test_static.py`, `tests/test_solver.py` |
| New values on the same pattern | 1e-12 | `tests/test_solver.py` |
| Matrix that is rank-deficient in float32 | repeated in float64 | `tests/test_solver.py` |
| Shift-invert path against dense LAPACK | 1e-8 | `tests/test_modal.py` |
| Complex sweep against modal superposition | 1e-7 | `tests/test_response.py` |
| Reuse between analyses, a killed worker | bit for bit; started again | `tests/test_kernel_cache.py`, `tests/test_session.py` |

Effect of the reuse, cantilever 200 x 20 x 10 mm, static with 2 load cases and modal with 10 modes in one session: 22 137 nodes 18.0 -> 12.1 s,
84 007 nodes 58.4 -> 52.0 s, peak memory unchanged (0.75 and 2.76 GB).

### Sources
1. rslab, Python bindings of a pure-Rust sparse direct solver, MIT licence, version 1.14.0. https://github.com/milanofthe/rslab and https://pypi.org/project/rslab/
2. J. R. Bunch, L. Kaufman: Some stable methods for calculating inertia and solving symmetric linear systems. Mathematics of Computation 31 (137), 163-179, 1977.
3. Free Software Foundation: Various licenses and comments about them (CeCILL-C entry). https://www.gnu.org/licenses/license-list.en.html (not verified)
4. FEA Studio project notes (`CLAUDE.md`, F13 and the hypre measurements); local measurements, not a publication.

## superlu

### Purpose
SciPy SuperLU solves the linear systems when rslab is not installed. It is a fallback only.

### Method
Sparse LU factorization with partial pivoting of the full symmetric matrix [1].

### Why this option
SuperLU is part of every SciPy wheel, so FEAB always has a working solver. It is slower, uses more memory than rslab, and gives no
memory plan and no inertia.

### Internal procedure
- FEAB takes it when `import rslab` fails. It works in float64 without a memory plan.
- Without the inertia there is no Sturm count: a modal or buckling analysis above the dense limit (see [lapack](#lapack)) fails.

### Checks
A singular matrix stops the factorization: "is the body held against every rigid motion?".

### Validation
No FEAB test runs without rslab. The fallback is not tested.

### Sources
1. SciPy documentation, `scipy.sparse.linalg.splu`. https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.splu.html (not verified)

## arpack

### Purpose
ARPACK calculates the lowest eigenpairs of large problems: natural frequencies and buckling load factors of solids, shells, 2D
sections and frames. The basis of the response analyses comes from it.

### Method
The problem K phi = lambda B phi is transformed, so that the lowest lambda become the largest nu [2]:

```
B phi = nu A phi      A = K + s B (positive definite)      lambda = 1 / nu - s
```

- ARPACK runs the implicitly restarted Lanczos method [1]. One rslab factor of A applies A^-1.
- Natural frequencies (B = M, positive definite): shift-invert mode with the inner product of B.
- Buckling (B = -K_G, indefinite): the operator A^-1 B with the inner product of A.
- The Sturm count proves that no mode is missing [3, 4]: the number of negative pivots of K - sigma B equals the number of
  eigenvalues below sigma.

### Why this option
- ARPACK is in every SciPy wheel and has a BSD-type licence (licence text of ARPACK-ng not verified).
- In FEA Studio this path was 1.4 to 10 times faster than the ARPACK of CalculiX, and more accurate: frequency deviation 7e-10
  against 1.6e-4 from a dense reference [6].
- PRIMME needs an MKL build on Windows, SLEPc has no Windows build, FEAST needs a contour driver of our own.

### Internal procedure
- Shift: s = 1e-9 min(K_ii / M_ii); a free or prestressed body 1e-6 min(K_ii / M_ii); buckling s = 0.
- ARPACK works to machine precision (tol = 0) [5] from a fixed start vector, with min(n - 1, max(2k + 1, k + 20)) Lanczos vectors for k modes.
- Buckling keeps the positive load factors only (nu > 1e-14 max |nu|).
- Bound of the Sturm count:

```
sigma = max(lambda_k (1 + 1e-7), lambda_k + floor)      floor = 64 eps max(K_ii / B_ii)
```

- When the count finds more eigenvalues than ARPACK (a repeated one is missing), ARPACK runs again with count + 2 vectors, at most 4 attempts.
- When sigma is too near to an eigenvalue for the factorization, it moves up by max(1e-6 |sigma|, floor), at most 8 times.
- Two factors are never in memory at the same time.
- Matrix products from 20 000 rows run in parallel. The result does not depend on the number of threads.

### Checks
- The Sturm count is below the number found: error "spurious eigenvalues". Incomplete after 4 attempts: error.
- Every pair must meet one of these limits:

```
||K phi - lambda B phi|| / max(||K phi||, |lambda| ||B phi||) <= 1e-8
||K phi - lambda B phi|| / ((||K||_1 + |lambda| ||B||_1) ||phi||) <= 1e-12
```

- A near-zero mode (lambda < 1e-8 max(K_ii / M_ii), a rigid motion that the supports left) is judged by the second limit only: its
  relative residual has no meaning. The solve is then repeated with the larger shift 1e-6 (`info["zero_modes_shift"]`), because
  with the small shift the factor is nearly singular.

### Validation

| Case | Deviation | Test |
|---|---|---|
| About 2 300 free DOFs against dense LAPACK | 1e-8 (measured 6e-10), sums of effective masses 1e-7 | `tests/test_modal.py` |
| Repeated pair of a cantilever, beam theory | both modes found, 2e-3 | `tests/test_modal.py` |
| Frames: every repeated pair, modal and buckling | 1e-8 against dense, pairs 1e-10 | `tests/test_frame_session.py` |
| A pair cut by the requested number of modes | completed by the Sturm count | `tests/test_frame_session.py` |
| Parallel product, 1 and 4 threads | bit for bit as SciPy | `tests/test_spmv.py` |

Time of 10 modes with 84 007 nodes (250 512 free DOFs): 36.6 s, peak memory 2.75 GB. The two factors take 9 s each. The frequencies differ
from FEA Studio on the same mesh by 7.8e-11.

### Sources
1. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide: Solution of Large-Scale Eigenvalue Problems with Implicitly Restarted Arnoldi Methods. SIAM, Philadelphia, 1998. ISBN 978-0-89871-407-4.
2. T. Ericsson, A. Ruhe: The spectral transformation Lanczos method for the numerical solution of large sparse generalized symmetric eigenvalue problems. Mathematics of Computation 35 (152), 1251-1268, 1980.
3. R. G. Grimes, J. G. Lewis, H. D. Simon: A shifted block Lanczos algorithm for solving sparse symmetric generalized eigenproblems. SIAM Journal on Matrix Analysis and Applications 15 (1), 228-272, 1994.
4. K. J. Bathe: Finite Element Procedures, 2nd edition. K. J. Bathe, Watertown MA, 2014 (Sturm sequence check). (edition not verified)
5. SciPy documentation, `scipy.sparse.linalg.eigsh`. https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html
6. FEA Studio project notes (`CLAUDE.md`, F14 S0); local measurements, not a publication.

## lapack

### Purpose
Dense LAPACK solves small eigenproblems completely: up to 600 free DOFs of a solid, up to 900 of a frame.

### Method
`scipy.linalg.eigh` solves the symmetric-definite problem K phi = lambda B phi [1, 2]. For buckling it solves the transformed problem of
[arpack](#arpack) and keeps nu > 0.

### Why this option
A dense solution gives all eigenvalues by construction, so it needs no Sturm count. For small problems it is faster than a factor and
Lanczos iterations.

### Internal procedure
The result says "dense LAPACK (complete)" and "sturm": "not needed".

### Checks
The residual of every pair, as for [arpack](#arpack).

### Validation
- `tests/test_modal.py` uses the dense path as the reference of the sparse one.
- `tests/test_frame.py` runs the dense path of the frame types against the beam theory.

### Sources
1. SciPy documentation, `scipy.linalg.eigh`. https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eigh.html (not verified)
2. E. Anderson et al.: LAPACK Users' Guide, 3rd edition. SIAM, 1999. (not verified)

## calculix

### Purpose
- CalculiX solves the nonlinear analyses [nonlinear_static](analyses_nonlinear.md#nonlinear_static) and
  [nonlinear_dynamic](analyses_nonlinear.md#nonlinear_dynamic), and all analyses on hex20 meshes.
- Shells and 2D sections use it with the setting `solver` calculix.
- It checks the linear static and modal results of FEAB independently: the command `cross_check(analysis)` solves the same model in
  CalculiX and reports the differences.

### Method
CalculiX is a finite element program with an input format close to Abaqus [1, 2]. Its element C3D10 has the same 4 integration points as the
tet10 of FEAB. Its nodal stresses come from the same extrapolation and the same average [2]. So the results compare node for node.

FEAB writes from its own model:
- nodes and elements (the node order of tet10 is that of C3D10);
- one *MATERIAL for each material and density: *ELASTIC (isotropic, by temperature, or `TYPE=ANISO`), *DENSITY, *EXPANSION;
- the constrained DOFs as *BOUNDARY with their values;
- the loads as *CLOAD from the consistent nodal forces of FEAB: both solvers have the same load vector;
- the temperature change of every load case as *TEMPERATURE;
- one independent *STATIC step for each load case, or one *FREQUENCY step. The equation solver is SPOOLES.

FEAB reads U and RF from the .dat file (7 significant digits), nodal stresses and mode shapes from the .frd file (6 digits). Reaction of a
support = RF - F on its DOFs.

### Why this option
- An independent program finds errors that a self-check cannot find, for example a wrong element formula that is still in equilibrium.
- CalculiX is GPL-2.0-only and FEAB is GPL-3.0-or-later, so FEAB must not link CalculiX code [3]. FEAB writes a text file, starts ccx as a
  separate process and reads its output. It holds no CalculiX source file (`test_no_calculix_source_in_feab`).
- code_aster is the only open alternative with the same scope, but it is Linux-first and heavy.
- Nothing linear moves into CalculiX: its SPOOLES solver stopped above about 584 000 equations in FEA Studio.

### Internal procedure
Where FEAB finds ccx, in this order:
1. the environment variable `FEAB_CCX`;
2. `tools/calculix` in the FEAB folder or in an installed FEA Studio (`ccx_spooles`);
3. `ccx_2.23` or `ccx` in PATH: absolute entries only, never the working folder.

- Names from the project go only into comments and the title, as one ASCII line that cannot start a card. Sets and materials have
  numbered names. Numbers have 13 significant digits.
- ccx runs without a window, with a time limit and a cancel check. SPOOLES gets more than one thread only in the FEA Studio build, which
  prints that its multi-threaded factorization was checked.
- The work folder is removed after the run (`keep_files` keeps it).

### Checks
- A run fails when the exit code is not 0, the output has `*ERROR`, or "Job finished" is missing. The message has the end of the log.
- The number of result blocks must fit the load cases or modes.
- The linear deck refuses constraint equations between nodes (FE bolts, rigid faces, supports in local axes), surface springs, point and
  surface masses, and thermal models. `cross_check` also refuses a prestressed modal analysis.

Default limits of `cross_check`, by the number of digits in the output files:

| Quantity | Limit | Relative to |
|---|---|---|
| Displacement | 1e-5 | the largest own value |
| Von Mises stress | 1e-4 | the largest own value |
| Reactions | 1e-5 | the largest support resultant or the total load; a self-equilibrated case: 1 % of the sum of the reactions |
| Frequency | 1e-4 | the own frequency |
| MAC of the shapes | 0.999 | |

The elastic modes are paired in order, without the rigid modes. A cluster of equal frequencies is compared as a subspace.

### Validation
`tests/test_calculix.py` with CalculiX 2.23 on structured tet10 meshes, largest relative differences:

| Case | U | Von Mises | Reactions |
|---|---|---|---|
| Cantilever 10 x 10 x 100 mm, tip force, pressure, gravity | 3e-7 | 8e-6 | 1.7e-6 |
| Prescribed displacement and 120 degC | 3e-7 | 5e-6 | 5e-8 |
| Temperature field of a heat analysis, 20 / 220 degC | 5e-8 | 4e-6 | |

- The equilibrium of CalculiX on the cantilever: 1e-9 to 6e-9.
- Natural frequencies of the cantilever, 6 modes: bending pair 7e-7, higher modes 4e-5 (the accuracy of CalculiX), MAC > 0.99999.
- Names with a new line or '*', and the .frd columns that touch: tested without ccx.

### Sources
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, Chichester, 2004. ISBN 978-0-470-85752-6.
2. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (sections "Ten-node tetrahedral element (C3D10)", "*NODE PRINT", "*FREQUENCY", "Results format"). https://www.dhondt.de/ccx_2.23.pdf
3. Debian copyright file of calculix-ccx (GPL-2.0 without "or later"). https://metadata.ftp-master.debian.org/changelogs/main/c/calculix-ccx/stable_copyright (not verified)

## gmsh

### Purpose
Gmsh makes the mesh of the geometry (a STEP file or boxes):
- tet10, quadratic tetrahedra with tri6 on the faces (default);
- hex20, structured hexahedra and wedges, setting `element` ([kernel: hex20](kernel.md#hex20));
- tri6 surface meshes of shells and 2D sections.

It also imprints curves on faces and makes the seam of a crack.

### Method
- The geometry goes into the OpenCASCADE kernel of Gmsh [1]. Several volumes are fragmented together, so touching parts share their nodes.
- A nut on a bolt of the same diameter: OpenCASCADE can give one of them a second, false solid with a face of zero area. FEAB leaves it
  out when the other pieces make up the whole volume of the part (relative difference at most 1e-6).
- The 3D algorithm is HXT [2]. When it fails, Delaunay follows. When the surface mesh crosses itself, the named faces get elements of
  half the size, down to 1/32 of `size`, also below `min_size`. The other faces keep `min_size`.
- Solids that overlap: the common volume becomes a part. When the join leaves a face without an area, the error names the face and the part.
- The mid-side nodes lie on the curved geometry.

### Why this option
- Gmsh is open (GPL), has a Python interface and its own OpenCASCADE.
- HXT is fast. FEAB runs it in one thread, so the same input gives the same mesh. Only the edges are divided on up to 8 cores: each edge
  is divided alone, so the mesh does not depend on the number of cores (`tests/test_loading.py`).
- Netgen (LGPL) is an alternative; FEAB does not use it.

### Internal procedure
Gmsh runs in a child process, never in the session. The mesh key is a SHA-256 digest of the geometry, the settings and the STEP file.

The face numbers of an assembly depend on how its solids are joined (`numbering` of the geometry, set by FEAB). 1 is the way of the
older projects: the time grows with the square of the number of faces. 2 is the way of a new geometry: 7,500 faces are joined in
seconds. The faces and the parts are the same, only the numbers differ, so a project whose selections hold face numbers keeps 1.

| Setting of a mesh | Default | Meaning |
|---|---|---|
| `size`, `min_size` | 5 mm, 0 | largest and smallest element size |
| `part_sizes` | none | size of a part |
| `algorithm` | 10 | 3D algorithm: 1 Delaunay, 4 Frontal, 10 HXT |
| `algorithm_2d` | 6 | 2D algorithm: 1 MeshAdapt, 5 Delaunay, 6 Frontal, 8 Frontal-Quads |
| `threads` | 1 | more threads are faster, but the mesh is not repeatable |
| `curvature_elements` | 0 (off) | elements on a full circle |
| `second_order_linear` | false | true = straight edges |
| `high_order_optimize` | 0 (off) | optimizer of the curved elements |
| `spheres`, `face_sizes` | none | see [local_refinement](#local_refinement) |
| `parts` | all | mesh of these parts only |
| `imprints`, `cracks` | none | see below |

Imprints: a circle (`face`, `center`, `radius`), or a rectangle (`face`, `lo`, `hi`) on a face normal to a global axis. The mesh follows the
curve and the face keeps its number. A selection with a `sphere` or `box` rule then takes the patch, so a load patch needs no change of
the CAD model.

Cracks (`start`, `end`, `direction`, `length`, `midside`): the plane strip of `length` behind the straight front becomes a seam.
- The geometry must have faces there: split the body along the plane of the crack.
- The nodes on the strip are doubled, except on the front. The seam becomes two outer faces with one face number.
- `midside` 0.25 moves the mid-side nodes at the front to the quarter points (strains like 1 / sqrt(r) [4, 5]); 0.5 = no shift.
- The mesh quality check accepts det J = 0 at the front corners of these meshes only.

Another geometry (`replace_geometry`): the faces of the old and the new model are matched, and the face numbers in selections and imprints
follow.
- A match needs the nearest centroid within 5 % of the model size, the normal within about 25 degrees and an area ratio of at most 2.
- Faces without a match are removed and reported. A selection that lost every face selects nothing.
- Curve and point numbers do not follow.
- A file changed in place: the setup check reports `geometry_changed` until `replace_geometry` runs with the same file. The comparison
  needs the preview of the former content in the work folder or in the [store of the window](../../guide/en/09_window.md#opening-again).
  Without it the answer says that the numbers cannot be verified.

### Checks
- Another element type than the one asked for, no solid, or a surface triangle without a tetrahedron: error.
- A mesh with 2 million nodes or more is refused.
- Coordinates must be finite, indices and part numbers valid.
- The assembly stops on an inverted or degenerate element, see [kernel: tet10](kernel.md#tet10).

### Validation
- `tests/test_session.py` (slow): a cantilever meshed with Gmsh, tip deflection to 2 %. The fast tests use a structured mesh without Gmsh.
- `tests/test_imprint.py`: the patch of a circle r = 5 mm has the area pi r^2 to 1e-3 (without the imprint more than 5 % off), a
  rectangle to 1e-9; the face number does not change.
- `tests/test_crack_mesh.py`: doubled nodes, the front, the normals, the quarter points, the refusals. Accuracy of K:
  [feab-fracture](../../../modules/feab-fracture/docs/en.md).
- `tests/test_replace_geometry.py`: faces that move, disappear, turn round or grow 5 times; a file written over with another order of
  the bodies.

### Sources
1. C. Geuzaine, J.-F. Remacle: Gmsh: A 3-D finite element mesh generator with built-in pre- and post-processing facilities. International Journal for Numerical Methods in Engineering 79 (11), 1309-1331, 2009.
2. C. Marot, J. Pellerin, J.-F. Remacle: One machine, one minute, three billion tetrahedra. International Journal for Numerical Methods in Engineering, 2019, doi:10.1002/nme.5987. (volume and pages not verified)
3. Gmsh reference manual. https://gmsh.info/doc/texinfo/gmsh.html
4. R. D. Henshell, K. G. Shaw: Crack tip finite elements are unnecessary. International Journal for Numerical Methods in Engineering 9, 495-507, 1975.
5. R. S. Barsoum: On the use of isoparametric finite elements in linear fracture mechanics. International Journal for Numerical Methods in Engineering 10, 25-37, 1976.

## local_refinement

### Purpose
Smaller elements in chosen regions of a mesh: in spheres, on the faces of selections, and at the stress peaks of a static result.

### Method
Gmsh size fields [1] give the element size. The smallest value wins; the global `size` stays the upper limit.

| Setting | Fields | Size |
|---|---|---|
| `spheres` | `center`, `radius`, `size`, `transition` | `size` inside, then growth to the global size over `transition` |
| `face_sizes` | `selection`, `size`, `transition` | `size` on the faces, then growth to the global size at the distance `transition` |

### Why this option
- The fields refine the mesh without a change of the geometry.
- A smooth growth keeps the quality; a jump from fine to coarse makes flat tetrahedra.
- An edge has no size of its own: refine the faces next to it, or use a sphere.

### Internal procedure
- Default `transition` = (global size - local size) / 0.4: the size grows by 0.4 mm on 1 mm.
- A face belongs to a selection when every node of its first, coarse mesh meets the rules of the selection.
- The command `refine_hot_spots` puts spheres on the `count` (3) nodes with the highest von Mises stress of a static result, at least
  `radius` apart (default 2 x the global size), with `size` (default a quarter of the global size).

**`refine_hot_spots` does not leave out singularities**: peaks at support edges, point loads and re-entrant edges grow with every
refinement. Check them with [mesh_convergence](kernel.md#mesh_convergence).

### Checks
- The selection of a face size has no face of the geometry: meshing error.
- An unknown selection: the mesh has the state `input_missing`.

### Validation
`tests/test_meshes.py`:
- Box 40 x 20 x 20 mm, global size 5 mm, sphere radius 4 mm with size 1 mm, face size 1.5 mm. Median edge length 1.40 mm in the sphere,
  1.84 mm at the face, 4.13 mm far away, 5.28 mm without refinement. A second meshing gives the same nodes.
- `refine_hot_spots` on a cantilever: the spheres lie at the clamped end, the new mesh has more than 1.5 times the elements.

### Sources
1. Gmsh reference manual, section "Specifying mesh element sizes" and the field list (Ball, Distance, Threshold, Min). https://gmsh.info/doc/texinfo/gmsh.html
