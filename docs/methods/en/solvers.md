# Solvers and the mesher

FEAB uses only open solvers that are redistributable with GPL-3.0-or-later.
FEAB does not use Intel MKL.
FEAB has no self-written equation solver and no self-written eigensolver.
Its own code is the assembly, the time integration, the analytic formulas and the glue to the solvers.

The solver set has three parts:
- rslab for linear systems (real and complex, LDL^T and LU),
- ARPACK through SciPy for eigenvalues (and LAPACK through SciPy for small dense problems),
- CalculiX as a separate program: the nonlinear analyses, hex20 meshes, and the cross-check of the linear static and
  modal solutions.

Gmsh makes the mesh in a child process.

## rslab

### Purpose
rslab solves the sparse linear systems of all linear analyses: statics, heat, implicit time steps, the static correction
of the response analyses, the shift-invert operator of the eigen driver and the frequency sweep of the direct harmonic method.
It also gives the inertia of a factor (the numbers of positive, negative and zero pivots) for the Sturm count.

### Method
rslab factors a symmetric matrix A as P A P^T = L D L^T with Bunch-Kaufman pivoting (1 x 1 and 2 x 2 pivot blocks) [2].
The same path works for complex symmetric matrices (A = A^T, not Hermitian).
A solve is two triangular solves and one block-diagonal solve per right-hand side.

### Why this option
- rslab is MIT-licensed, has a Windows wheel and gives the inertia and a memory plan before the factorization [1].
- MUMPS has the CeCILL-C licence, which the FSF lists as incompatible with the GNU GPL. FEAB cannot ship it.
- HSL MA57 / MA97 and Pardiso cannot be redistributed. Intel MKL is excluded by the owner.
- CHOLMOD is for positive definite matrices only: it gives no inertia, so no Sturm count.
- hypre BoomerAMG (iterative) was measured in the sister project FEA Studio: on thin parts it was 13-14 times slower
  than the direct solver and needed 200-330 PCG iterations and MS-MPI. The FEAB specification excludes the iterative path.
- A block low-rank (BLR) factorization gave no memory gain in the same measurements.
- SciPy SuperLU stays only as a fallback (see `superlu`).

### Internal procedure
`feab.kernel.solver.Factorization` does these steps:
1. It receives the upper triangle of the free DOFs in CSR. This is the lower triangle in CSC, so rslab reads it without a copy.
2. It runs the symbolic analysis once (`rslab.analyze(..., path="ldlt")`).
3. It reads the memory plan for float64 and float32 (`memory_plan(...)["peak_bytes"]`) for the number of right-hand sides.
4. It selects the precision (see [kernel: memory_plan_precision](kernel.md#memory_plan_precision)).
5. It factors once. All load cases use this one factor.
6. It reads the inertia. A float64 factor with negative pivots, zero pivots or perturbed pivots stops the solve with the
   message "the stiffness matrix is not positive definite ... a free body or a mechanism?".
   A float32 factor that the engine refuses (bad inertia, perturbed pivots or "rank-deficient") is not an error yet:
   when the float64 plan fits the budget, the factor is made again in float64 (the rule of FEA Studio).
   `plan.retried_float64` is then true and `Factorization.warnings` has a note. When float64 does not fit, the
   `SolverError` gives the two memory numbers.
7. Each solve refines the solution in float64 until the backward error is at most 1e-12 (see `memory_plan_precision`).
   When the refinement limit stops it between 1e-12 and 1e-8, the solve is accepted and its info has a `warning`
   (also in `Factorization.warnings`). Above 1e-8 the solve is an error.
   A float32 factor must in addition make the refinement converge (estimated relative error of X at most 1e-8);
   otherwise the factor is repeated in float64 (when it fits the budget, else `SolverError`) and the solve starts again.

`Factorization.refactor(data)` factors new values on the same pattern. It keeps the symbolic analysis, the memory plan
and the precision, and it applies the same inertia check and the same float32 retry.
The old factor is released before the new one is made.
The radiation Newton iterations of `heat` and `transient_heat` use it (`feab.analyses.heat.TangentSolver`):
the first tangent is analysed and factored, every later tangent is only factored again.

`Factorization.inertia_of` factors another matrix with the same pattern and reuses the symbolic analysis.
The eigen driver uses it for the Sturm count. It works only with the rslab engine.

`SymmetricSweep` makes one symbolic analysis for a whole frequency sweep and one numeric complex128 factor per frequency.
Its memory plan is checked once, before the first factor.
Its refinement uses an approximate norm (twice the largest row sum of the upper triangle) and at most 20 refinement steps.

Reuse between analyses (`feab.kernel.cache`):
1. The session keeps one compute worker process for all its solves. It starts the worker at the first mesh, so the
   imports of the worker (about 2 s) run during the meshing.
2. In the worker, the stiffness of `assemble`, the consistent mass and the symbolic analysis of `Factorization` are kept.
   The key is a SHA-256 digest of the inputs: nodes, elements, materials, constrained DOFs and prescribed values (for the
   symbolic analysis: the pattern and the thread count).
3. An analysis with the same key uses the kept value. A static and a modal analysis with the same supports on the same
   mesh thus assemble K and analyse its pattern once.
4. There is one value per kind. A new key removes the old value before the new one is made: a changed model never holds
   two matrices.
5. At the end of a job, the kinds that the job did not use are removed.
6. Each reuse first checks the digest of the kept value. A caller that wrote into the shared arrays causes a new
   assembly, not a wrong result.
7. The result info lists the reused kinds (`reused`). The results are the same bit for bit.

What the user does not see:
- The budget is 80 % of the free RAM (`default_budget_gb`) unless the session sets it (`set_memory_budget`).
- rslab ends the process when an allocation fails. For this reason the meshed analyses run in the compute worker process
  (`feab.analyses.worker`). The session survives such a failure and starts a new worker for the next solve.
- The matrices stay in the worker between the solves. The main process has no matrix and no numba.
- The factor of a float32 plan is accepted only with a correct inertia. A refused float32 factor is repeated in float64
  when the float64 plan fits; only a float64 failure gives the message "a free body or a mechanism".

### Checks
- Memory plan before the factorization: `MemoryPlanError` when even float32 does not fit the budget.
- Inertia of every factor (also after `refactor`): (n, 0, 0) and no perturbed pivot, else `SolverError`
  (float32: first the repeat in float64).
- Backward error after the refinement: above 1e-8 is an error ("the system is nearly singular");
  between the tolerance and 1e-8 a warning in the solve info. float32: the refinement must converge, else float64.
- The warnings of every factorization and sweep (float32 repeated in float64, an accepted backward error) reach the
  results of every analysis: `info["warnings"]`, prefixed with the factorization ("stiffness factor: ..."), and the
  checks of its project card (`tests/test_solver_warnings.py`).

### Validation
- `tests/test_static.py::test_uniform_tension_is_exact`: displacements to rtol 1e-9, reaction to 1e-10.
- `tests/test_static.py::test_free_body_is_refused`: a body without supports is refused.
- `tests/test_solver.py`: `refactor` keeps the symbolic analysis and solves the new values to 1e-12, an indefinite refactor
  is refused, a float32 factor of a matrix that is rank-deficient in float32 is repeated in float64 (also through
  `refactor` and the "auto" precision with a budget between the two plans), a backward error above the tolerance gives the warning.
- `tests/test_kernel_cache.py`: reuse by content, one value per kind, a written value is made again, no reuse outside the worker.
- `tests/test_session.py::test_one_worker_shares_the_stiffness_between_analyses` (slow): the modal job reuses K and the
  symbolic analysis of the static job, its frequencies equal the in-process ones bit for bit, a killed worker is started again.
- Measured 29. 11. 2026 (cantilever 200 x 20 x 10 mm, static with 2 load cases + modal with 10 modes in one session,
  wall time and peak memory of the process tree, a shared machine): 22 137 nodes 18.0 / 18.7 -> 12.1 / 13.4 s; 84 007 nodes 58.4 / 59.1 -> 52.0 / 53.5 s (the modal job: K and the
  symbolic analysis reused, 3.7 + 2.2 s; the first solve: the worker imports during the meshing, about 2 s); peak memory
  unchanged (0.73-0.75 GB, 2.74-2.76 GB); displacements and frequencies equal bit for bit.
- `tests/test_radiation.py`: the radiation Newton iterations through `refactor` (1D balance to 1e-6, energy balance).
- `tests/test_modal.py::test_sparse_path_equals_the_dense_solution`: the rslab shift-invert path equals dense LAPACK to rtol 1e-8.
- `tests/test_response.py::test_modal_superposition_equals_the_direct_solution`: the complex sweep equals modal superposition to rtol 1e-7.

### Sources
1. rslab, Python bindings of a pure-Rust sparse direct solver, MIT licence, version 1.14.0. https://github.com/milanofthe/rslab and https://pypi.org/project/rslab/
2. J. R. Bunch, L. Kaufman: Some stable methods for calculating inertia and solving symmetric linear systems. Mathematics of Computation 31 (137), 163-179, 1977.
3. Free Software Foundation: Various licenses and comments about them (CeCILL-C entry). https://www.gnu.org/licenses/license-list.en.html (not verified)
4. FEA Studio project notes (`CLAUDE.md`, F13 and the hypre measurements); local measurements, not a publication.

## superlu

### Purpose
SciPy SuperLU solves the linear systems when rslab is not installed. It is a fallback only.

### Method
Sparse LU factorization with partial pivoting of the full symmetric matrix, built from the upper triangle [1].

### Why this option
SuperLU is part of every SciPy wheel, so FEAB always has a working solver.
It is slower and uses more memory than rslab, and it gives no memory plan and no inertia.

### Internal procedure
- `Factorization` selects the engine `scipy-splu` when `import rslab` fails.
- There is no memory plan and no refinement; the plan records precision float64.
- `inertia_of` raises `SolverError` with this engine. Thus the Sturm count is not possible:
  a modal or buckling analysis above the dense limit (600 free DOFs for solids, 900 for frames) fails without rslab.
- `SymmetricSweep` makes a new SuperLU factor per frequency.

### Checks
A singular matrix stops the factorization with "is the body held against every rigid motion?".

### Validation
No FEAB test runs without rslab. The fallback is not tested.

### Sources
1. SciPy documentation, `scipy.sparse.linalg.splu`. https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.splu.html (not verified)

## arpack

### Purpose
ARPACK calculates the lowest eigenpairs of large problems: natural frequencies (`modal`, `frame_modal`) and
buckling load factors (`frame_buckling`). The basis of the response analyses comes from it.

### Method
The pencil K phi = lambda B phi is transformed into B phi = nu A phi with A = K + s B positive definite and lambda = 1/nu - s.
The largest nu are the lowest lambda. This is the spectral transformation of Ericsson and Ruhe [2].
ARPACK runs the implicitly restarted Lanczos method [1]. When B is positive definite (natural frequencies), it uses
the shift-invert mode: the operator (K - sigma B)^-1 B with sigma = -s and the B inner product, which needs only
products with B. When B is indefinite (buckling, B = -K_G), it uses the operator A^-1 B with the A inner product.
One rslab factor of A applies A^-1.

Completeness comes from the Sturm count [3, 4]: the number of negative pivots of the LDL^T factor of K - sigma B
equals the number of eigenvalues below sigma (Sylvester's law of inertia).

### Why this option
- ARPACK is in every SciPy wheel for Windows and has a BSD-type licence (licence text of ARPACK-ng not verified).
- In FEA Studio the same path was 1.4 to 10 times faster than the ARPACK of CalculiX and more accurate
  (frequency deviation 7e-10 against 1.6e-4 from a dense reference).
- PRIMME needs an MKL build on Windows; SLEPc has no Windows build; FEAST needs a self-written contour driver.
- The eigensolver alone does not prove that no mode is missing. The Sturm count does.

### Internal procedure
`feab.analyses._eigen.lowest` and `_sparse`:
1. Shift s: natural frequencies s = 1e-9 min(K_ii / M_ii); a free body uses 1e-6 min(K_ii / M_ii) (`SHIFT_REL`, `SHIFT_REL_FREE`).
   Buckling uses s = 0 because K is positive definite.
2. One rslab factor of A = K + s B in float64.
3. B positive definite: `scipy.sparse.linalg.eigsh(K, k, M=B, sigma=-s, OPinv=A^-1, which="LM", v0, ncv, tol=0)`;
   B indefinite: `eigsh(B, k, M=A, Minv=A^-1, which="LA", v0, ncv, tol=0)`. Each A^-1 is one solve with the factor,
   without refinement: the float64 factor is accurate, and every returned pair is checked by its residual (see Checks).
   The start vector comes from a fixed seed (1). `ncv = min(n - 1, max(2k + 1, k + 20))`. tol = 0 means machine precision [5].
4. Only nu > 1e-14 max|nu| are kept (positive load factors for buckling).
5. Sturm bound sigma = max(lambda_k (1 + 1e-7), lambda_k + floor), floor = 64 eps scale, scale = max(K_ii / B_ii).
6. Before the count the numeric factor of A is freed (the symbolic analysis stays), so two factors are never in
   memory at the same time; a repeated ARPACK run factors A again.
   The negative pivots of K - sigma B must equal the number of eigenvalues found below sigma.
   When the count is larger (a repeated or clustered eigenvalue is missing), ARPACK runs again with k = count + 2 vectors.
   At most 4 attempts.
7. When rslab refuses K - sigma B or perturbs a pivot (sigma near an eigenvalue), sigma moves up by max(1e-6 |sigma|, floor),
   at most 8 times.

8. Products with K, M and B of 20 000 rows or more use a parallel numba kernel (`feab.kernel.spmv`): row-parallel
   over the upper triangle U and its transpose (made once), each row summed in a fixed order, so the result does not
   depend on the number of threads and equals the SciPy product bit for bit.

The info of a result records the method, the shift, the number of solves, the Sturm bound and the attempts.

### Checks
- Sturm count below the number found: error "spurious eigenvalues".
- Incomplete after 4 attempts: `EigenError`.
- Every pair: relative residual ||K phi - lambda B phi|| / max(||K phi||, |lambda| ||B phi||) <= 1e-8 (`RES_TOL`),
  or backward error ||r|| / ((||K||_1 + |lambda| ||B||_1) ||phi||) <= 1e-12 (`BACKWARD_TOL`).
- A near-zero mode (lambda < 1e-6 of the scale, a rigid motion left by the supports) has a meaningless relative
  residual, so it is judged by the backward error alone. When a supported body has such modes, the solve is repeated
  with the free-body shift (1e-6 instead of 1e-9 of min(Kii / Mii), `info["zero_modes_shift"]`): with the small shift
  the factor is nearly singular and the residuals of the elastic pairs grow to about eps lambda / shift. A wrong pair
  still fails.

### Validation
- `tests/test_modal.py::test_sparse_path_equals_the_dense_solution`: about 2 300 free DOFs, eigenvalues equal LAPACK to rtol 1e-8 (measured 6e-10), sums of effective masses to rtol 1e-7.
- `tests/test_modal.py::test_cantilever_against_beam_theory_and_the_repeated_pair`: both modes of a repeated pair are found (rel 2e-3).
- `tests/test_frame_session.py::test_sparse_modal_finds_both_modes_of_every_repeated_pair`, `test_sparse_buckling_finds_both_loads_of_every_repeated_pair`: equal to dense to rtol 1e-8, pairs to 1e-10.
- `tests/test_frame_session.py::test_a_pair_cut_by_the_mode_count_is_found_by_the_sturm_count`: a pair cut by the requested count is completed.
- `tests/test_spmv.py`: the parallel product equals the SciPy product bit for bit, for 1 and 4 threads and for 1 and 3 columns.
- Measured 29. 11. 2026 (cantilever 200 x 20 x 10 mm, 84 007 nodes, 250 512 free DOFs, 10 modes, default threads, a shared machine):
  modal 44.5 -> 36.6 s, peak memory of the process tree 4.29 -> 2.75 GB; frequencies unchanged (FEA Studio on the same
  mesh: 7.8e-11). Most of the rest is the two rslab factors (9 s each).

### Sources
1. R. B. Lehoucq, D. C. Sorensen, C. Yang: ARPACK Users' Guide: Solution of Large-Scale Eigenvalue Problems with Implicitly Restarted Arnoldi Methods. SIAM, Philadelphia, 1998. ISBN 978-0-89871-407-4.
2. T. Ericsson, A. Ruhe: The spectral transformation Lanczos method for the numerical solution of large sparse generalized symmetric eigenvalue problems. Mathematics of Computation 35 (152), 1251-1268, 1980.
3. R. G. Grimes, J. G. Lewis, H. D. Simon: A shifted block Lanczos algorithm for solving sparse symmetric generalized eigenproblems. SIAM Journal on Matrix Analysis and Applications 15 (1), 228-272, 1994.
4. K. J. Bathe: Finite Element Procedures, 2nd edition. K. J. Bathe, Watertown MA, 2014 (Sturm sequence check). (edition not verified)
5. SciPy documentation, `scipy.sparse.linalg.eigsh`. https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html
6. FEA Studio project notes (`CLAUDE.md`, F14 S0); local measurements, not a publication.

## lapack

### Purpose
Dense LAPACK solves small eigenproblems completely: up to 600 free DOFs for solids (`modal.DENSE_LIMIT`)
and up to 900 for frames (`frame_modal`, `frame_buckling`).

### Method
`scipy.linalg.eigh(K, B, subset_by_index=[0, k - 1])` solves the symmetric-definite generalized problem [1].
For buckling (B = -K_G indefinite) FEAB solves B phi = nu (K + s B) phi with `eigh` and keeps nu > 0, lambda = 1/nu - s.

### Why this option
A dense solution gives all eigenvalues by construction, so it needs no Sturm count.
For small problems it is faster than a factor plus Lanczos iterations.

### Internal procedure
- The sparse matrices are expanded to dense arrays (K @ I).
- The result info says "dense LAPACK (complete)", "sturm": "not needed".
- The same residual check as for ARPACK follows.

### Checks
Residual of every pair (see `arpack`).

### Validation
`tests/test_modal.py::test_sparse_path_equals_the_dense_solution` uses the dense path as the reference.
`tests/test_frame.py::test_modal_simply_supported_timoshenko_and_buckling_euler` runs the dense path of the frame types.

### Sources
1. SciPy documentation, `scipy.linalg.eigh`. https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eigh.html (not verified)
2. E. Anderson et al.: LAPACK Users' Guide, 3rd edition. SIAM, 1999. (not verified)

## calculix

### Purpose
CalculiX is the solver for nonlinear analyses: `nonlinear_static` ([analyses: nonlinear_static](analyses_nonlinear.md#nonlinear_static):
plasticity, NLGEOM, load steps, contact) and `nonlinear_dynamic`, and for hex20 meshes. Shells and 2D sections use it
with the setting `solver` calculix.
It is also the independent cross-check of the own linear static and modal solutions:
the session command `cross_check(analysis)` solves the same discrete model in CalculiX and reports the differences.

### Method
CalculiX is a finite element program with an input format close to Abaqus [1, 2].
Its C3D10 element uses the same 4 integration points as the FEAB tet10 element.
Its nodal stresses come from the same extrapolation of the Gauss point stresses to the corners and the same average over the elements [2].
Thus the results can be compared node for node.

What FEAB sends (module `feab/backends/calculix/deck.py`), all from the one DiscreteModel:
- the nodes and the C3D10 elements (the FEAB tet10 node order is the C3D10 order; numbers start at 1),
- one *MATERIAL per material and density: isotropic *ELASTIC (E and nu recovered from the 6 x 6 matrix), *DENSITY, *EXPANSION,
- the constrained DOFs as *BOUNDARY with their prescribed values,
- the loads as *CLOAD from the FEAB consistent nodal forces, so both solvers have the same load vector,
- the temperature change T - T_ref of every load case as *TEMPERATURE (initial temperature 0, *EXPANSION ZERO=0),
- one *STATIC step per load case (OP=NEW: the steps are independent), or one *FREQUENCY step. The equation solver is SPOOLES.

What FEAB reads (module `frd.py`): U and RF from *NODE PRINT in the .dat file (7 significant digits),
the nodal stresses from the .frd file (6 significant digits), the eigenvalue table from the .dat file
and the mass-normalized mode shapes from the .frd file.
Reaction of a support = RF - F on its DOFs. RF is K u in all nodes.

### Why this option
- The owner decided to keep CalculiX for the nonlinear work and not to add another finite element program.
- An independent program finds errors that a self-check cannot find (for example a wrong element formula that is still in equilibrium).
- CalculiX is GPL-2.0-only. FEAB is GPL-3.0-or-later, so FEAB must not link CalculiX code [3].
  FEAB imports and links no CalculiX code and holds no CalculiX source file (test `test_no_calculix_source_in_feab`).
  FEAB writes a text input file, starts the ccx executable as a separate process and reads its output files.
- code_aster is the only open alternative with the same scope, but it is Linux-first and heavy.
- Nothing linear moves into CalculiX: its SPOOLES equation solver stopped above about 584 000 equations in FEA Studio.

### Internal procedure
1. `run.find_ccx`: the environment variable FEAB_CCX, else the FEA Studio build `tools/calculix/**/ccx_spooles[.exe]`
   in the FEAB folder or in an installed FEA Studio, else `ccx_2.23` or `ccx` in PATH (`feab.backends.which`: absolute
   PATH entries only, never the working folder; on Windows `.exe` and `.com` only).
2. `deck.write_deck` writes the deck in a work folder. User text (titles, names) goes only into comment lines and the title
   line of `*HEADING`; sets and materials get numbered names. The text is ASCII, one line, no '*' at its start, also after blanks (` *INCLUDE` would be a card). Numbers have 13 significant digits in at most 20 characters (ccx reads 20 characters).
3. `run.run_ccx` runs `ccx -i feab` without a window, with a time limit and a cancel check, and writes the output to `feab.log`.
   OMP_NUM_THREADS, CCX_NPROC_STIFFNESS and CCX_NPROC_RESULTS get the thread count.
   SPOOLES gets more than one thread only when `ccx -v` prints the two markers of the checked multi-threaded factorization of the FEA Studio build.
4. The readers cut the .frd values by their fixed 12-character columns (numbers can touch). The width of the node number comes from the line length.
5. `check.compare_static` / `compare_modal` give the largest relative differences. The work folder is removed (`keep_files` keeps it).

### Checks
- A CalculiX run fails with the tail of its log when the exit code is not 0, when the output has `*ERROR`, or when "Job finished" is missing.
- The number of result blocks must be the number of load cases (or of the eigenvalues).
- The CalculiX equilibrium is reported with the same measure as the own check (RF - F on the free DOFs).
- The deck refuses what it cannot write yet: anisotropic materials, constraint equations between nodes (bolts), thermal models, prestressed modal analysis.
- Precision limits: U and RF have 7 significant digits, stresses have 6. Thus the default verdict limits are
  U 1e-5, von Mises 1e-4 (both relative to the largest own value), reactions 1e-5 (relative to the largest support resultant or the total load;
  a self-equilibrated case is judged on 1 % of the sum of |reaction| over the constrained DOFs), frequency 1e-4, MAC 0.999.
- Modal: the elastic modes are paired in order; the rigid modes of a free body are left out on both sides
  (CalculiX leaves the negative eigenvalues out of its table). A cluster of equal frequencies is compared as a subspace.

### Validation
`tests/test_calculix.py` with the FEA Studio build `ccx_spooles.exe` (CalculiX 2.23), structured tet10 meshes:
- cantilever box 10 x 10 x 100 mm, tip force, pressure, gravity: U 7e-8 ... 3e-7, von Mises 8e-6, reactions 1.7e-6, CalculiX equilibrium 1e-9 ... 6e-9;
- fixed end + prescribed displacement + uniform temperature 120 degC: U 3e-7, von Mises 5e-6, reactions 5e-8;
- temperature field of a heat analysis (20 / 220 degC) through the session: U 5e-8, von Mises 4e-6;
- natural frequencies of the cantilever, 6 modes: bending pair 5e-7 / 7e-7, higher modes up to 4e-5 (the accuracy of the CalculiX eigenvalues), MAC > 0.99999;
- the deck sanitising (newline and '*' in names) and the .frd column reader without ccx.

### Sources
1. G. Dhondt: The Finite Element Method for Three-Dimensional Thermomechanical Applications. Wiley, Chichester, 2004. ISBN 978-0-470-85752-6.
2. G. Dhondt: CalculiX CrunchiX User's Manual, version 2.23 (sections "Ten-node tetrahedral element (C3D10)", "*NODE PRINT", "*FREQUENCY", "Results format"). https://www.dhondt.de/ccx_2.23.pdf
3. Debian copyright file of calculix-ccx (GPL-2.0 without "or later"). https://metadata.ftp-master.debian.org/changelogs/main/c/calculix-ccx/stable_copyright (not verified)

## gmsh

### Purpose
Gmsh makes the quadratic tetrahedral mesh (tet10) of the geometry and the quadratic surface triangles (tri6) of its faces.
The setting `element` hex20 gives a structured mesh of hexahedra and wedges (`kernel.md#hex20`).

### Method
The geometry (a STEP file or boxes) goes into the OpenCASCADE kernel of Gmsh [1].
Several volumes are fragmented together (`occ.fragment`), so touching parts share their nodes: the assembly mesh is conforming.
The 3D algorithm is HXT [2] (`Mesh.Algorithm3D` 10) with Delaunay (1) as the fallback.

### Why this option
- Gmsh is open (GPL), scriptable from Python and carries its own OpenCASCADE.
- HXT is fast and parallel; FEAB uses one thread so that the same input gives the same mesh.
- Netgen is an alternative under LGPL; it is not used now.

### Internal procedure
`feab.mesh.worker` runs as a child process (`python -m feab.mesh.worker job.json`). Gmsh never lives in the session.
Settings:
- `General.NumThreads` 1 (repeatable mesh), `Mesh.ElementOrder` 2, `Mesh.SecondOrderLinear` 0 (mid-side nodes on the curved geometry),
  `Mesh.HighOrderOptimize` 0.
- `Mesh.MeshSizeMax` = setting `size` (default 5 mm), optional `min_size`, sizes per part on the boundary points of the part.
- When HXT fails, the worker clears the mesh and uses Delaunay.
- The tet10 node order is changed from Gmsh to CalculiX C3D10: mid-side nodes 8 and 9 swap (`GMSH_TO_CCX`).
- The surface triangles are oriented with the normal out of their first element; the part on each side is recorded.
- A mesh with 2 million nodes or more is refused (the face keys would overflow).
- The mesh key is a SHA-256 of the geometry, the settings and the STEP bytes.

- Imprints (`MeshSettings.imprints`: a circle {face, center, radius} about the face normal at the centre, or a rectangle
  {face, lo, hi} on a face normal to a global axis): the curves are embedded in the face (`gmsh.model.mesh.embed`), so
  the mesh follows them and the face keeps its number; a selection with a `sphere` or `box` rule then takes the patch
  (load or support patch without editing the CAD). The rules plane / box / sphere are evaluated in one place,
  `feab/mesh/rules.py`, for the mesher and for `feab.discrete.point_rules`.
- Cracks (`MeshSettings.cracks`: {start, end, direction, length, midside}, `feab/mesh/crack.py`): the plane strip of `length`
  behind the straight front `start` - `end` becomes a seam. The geometry must have faces there (split the body along the crack
  plane). The nodes on the strip are doubled except on the front, the interface turns into two outer faces with one face
  number. The mid-side nodes of the element edges that start at the front move to `midside` of the edge: 0.25 = quarter points,
  strains like 1 / sqrt(r) [4, 5]; 0.5 = no shift. Tetrahedra touch the front with their own edge or corner, so there are no
  collapsed faces with nodes to tie. det J = 0 at the front corners is accepted by the mesh quality check for these meshes only.
- Geometry replacement (`replace_geometry`): the face tables of the old and the new preview are matched
  (`match_faces`: the nearest centroid within 5 % of the model size, normal within about 25 deg, area within a factor
  2, a face claimed twice goes to the nearer); the face numbers of the selections and imprints are mapped, the
  faces without a match are removed and reported. Curve and point numbers are not remapped. A selection that lost every
  face gets the number 0, which no geometry has: it selects nothing, while an empty list would mean all outer faces and the
  load would go onto the whole part.
- A file written over in place: the project keeps the content of the file that the face numbers belong to
  (`Project.faces_key`;
  selections and imprints whose faces were chosen on another geometry have their own key in `Project.faces_keys`). `replace_geometry` with the same file compares it with the preview of the former content while that
  is in the working folder; without it the answer says that the numbers cannot be verified. Until then the setup check
  reports `geometry_changed`.
### Checks
- An element type other than the one asked for: exit code 3. No solid: exit code 2.
- A surface triangle that belongs to no tetrahedron: error.
- `Mesh.check`: finite coordinates, valid indices, part numbers.
- The assembly stops on an inverted or degenerate element (smallest det J <= 0), see [kernel: tet10](kernel.md#tet10).

### Validation
`tests/test_session.py` (marked slow) meshes a cantilever with Gmsh and checks the tip deflection to 2 %.
The fast tests use `tests/helpers.box_mesh` (a structured tet10 mesh without Gmsh).

- `tests/test_imprint.py`: a circle r = 5 on a cube face: mesh nodes on the circle, the patch area pi r^2 to 1e-3 (without
  the imprint > 5 % off), the face number unchanged; a rectangle patch area exact to 1e-9.
- `tests/test_crack_mesh.py`: the seam doubles the nodes of the strip and keeps the front, both faces point outward, the mid-side
  nodes sit at 1/4, the refusals. Accuracy of K: `modules/feab-fracture`.
- `tests/test_replace_geometry.py`: a selection and an imprint follow the top face of a box that is renumbered and
  made taller; a face that is gone empties its selection; `match_faces` refuses a flipped normal and a 5 x area;
  a STEP file written over in place with another order of the bodies; a selection without faces selects nothing.
### Sources
1. C. Geuzaine, J.-F. Remacle: Gmsh: A 3-D finite element mesh generator with built-in pre- and post-processing facilities. International Journal for Numerical Methods in Engineering 79 (11), 1309-1331, 2009.
2. C. Marot, J. Pellerin, J.-F. Remacle: One machine, one minute, three billion tetrahedra. International Journal for Numerical Methods in Engineering, 2019, doi:10.1002/nme.5987. (volume and pages not verified)
3. Gmsh reference manual. https://gmsh.info/doc/texinfo/gmsh.html
4. R. D. Henshell, K. G. Shaw: Crack tip finite elements are unnecessary. International Journal for Numerical Methods in Engineering 9, 495-507, 1975.
5. R. S. Barsoum: On the use of isoparametric finite elements in linear fracture mechanics. International Journal for Numerical Methods in Engineering 10, 25-37, 1976.

## local_refinement

### Purpose
Local refinement makes the elements smaller in chosen regions of a mesh: in spheres, on the faces of selections, and at the stress peaks of a static result.

### Method
Gmsh size fields [1] give the background element size:
- a sphere {center, radius, size, transition}: field `Ball` (VIn = size inside, VOut = the global size, Thickness = transition);
- a face size {selection, size, transition}: field `Distance` (SurfacesList = the geometry faces of the selection, Sampling 100)
  and field `Threshold` (SizeMin = size at distance 0, SizeMax = global size at distance `transition`);
- field `Min` of all of them is the background mesh. The global `size` still caps the elements (`Mesh.MeshSizeMax`).

### Why this option
- Gmsh fields refine the mesh without a change of the geometry. The same fields serve spheres and faces.
- A smooth growth (transition) keeps the element quality; a jump from fine to coarse makes flat tetrahedra.
- Edges are not addressable: a selection holds faces only. A refinement on an edge is a face size on the faces next to it, or a sphere.

### Internal procedure
- Default transition = (global size - local size) / 0.4 (`worker.GROWTH`): the size grows by 0.4 mm per mm.
- The geometry faces of a selection: the worker meshes the surfaces at the global size first, applies the rules of
  `resolve_selection` to the nodes of each surface (outer faces only, face numbers, parts, plane, box: every node must
  satisfy), clears the mesh and then meshes with the fields. The surfaces found are in the mesh info (`refinement`).
- Without refinements no field is made: the mesh is the same as before.
- One thread (`General.NumThreads` 1): the same settings give the same mesh.
- `refine_hot_spots(analysis, count, radius, size, case, mesh, replace)`: the `count` nodes with the highest von Mises stress
  of a static result, at least `radius` apart (default 2 x global size), get spheres of `size` (default global size / 4).
  FEAB has no singularity classification, so peaks at support edges, point loads and re-entrant edges are NOT excluded.
  Check them with [kernel: mesh_convergence](kernel.md#mesh_convergence).

### Checks
- A face refinement whose selection has no geometry face: meshing error.
- An unknown selection in a face refinement: the mesh state is input_missing.

### Validation
- `tests/test_meshes.py::test_refinement_sphere_and_face_size_reduce_the_elements`: box 40 x 20 x 20 mm, global size 5 mm,
  sphere radius 4 mm size 1 mm, face size 1.5 mm on x = 40. Median mean edge length: 1.40 mm in the sphere, 1.84 mm at the
  face, 4.13 mm far away, 5.28 mm in the unrefined mesh. A second meshing gives the same nodes.
- `tests/test_meshes.py::test_convergence_flags_the_clamped_edge_and_hot_spot_refinement`: the hot-spot spheres lie at the clamped end; the new mesh has more than 1.5 times the elements.

### Sources
1. Gmsh reference manual, section "Specifying mesh element sizes" and the field list (Ball, Distance, Threshold, Min). https://gmsh.info/doc/texinfo/gmsh.html
