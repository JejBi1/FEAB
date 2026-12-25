# 7. Solving on another computer

[Guide contents](../README.md) · Previous: [6. Automation: MCP server and command line](06_automation.md) · Next: [8. Tools: help for each window](08_tools.md)

A model that does not fit in the memory of your computer is prepared at home in the window, solved on a stronger
machine (a school server, a cluster) and its results are opened at home again. The server needs only the
command line, no window.

## What decides the speed

FEAB solves with a direct solver on the processor. **Memory (RAM)** decides most, then the number of cores. A graphics
card does not help. How much memory a solve needs is in the memory plan of the solve output (the message "the
factorization needs ... GB").

| Machine | Memory | Note |
|---|---|---|
| School server over SSH | depends on the server | a solve runs until it ends |
| MetaCentrum (CESNET) | nodes with hundreds of GB | free for students and staff of Czech universities; jobs through a PBS queue |

## Steps

![Remote solve client-server diagram](../images/en/sketch_remote.png)

1. **At home: pack.** In the window **File > Pack for Another Computer...**. It writes `project.feabpack.zip`: the
   project and its STEP files (also those of named meshes) with relative paths. The project at home is not changed.
   Without the window: `python -I -m feab pack project.feab.json`.
2. **On the server: solve.**

   ```
   python -I -m feab run project.feabpack.zip --save-results
   ```

   - The ZIP is unpacked into the folder `project/` beside it. When another version of the project is there, `project_2/`
     is used.
   - FEAB solves every analysis (`--analysis Name` picks one) and writes `project/project.feabres`: a ZIP with the meshes
     and the results.
   - When one analysis fails, the others are still solved and stored. The exit code is then 1 and the error is in the
     JSON output.
   - `--memory-gb 40` caps the memory of the solver. On a cluster give the memory of the job.
3. **At home: open.** Put `project.feabres` beside `project.feab.json`. The window loads it when the project opens and
   switches to the **Results** phase. Another results file: **File > Load Results...**. From Python
   `s.run("load_results")`, an assistant `feab_load_results`.

**File > Save Results...** stores the results of the open session (command `save_results`, up-to-date analyses only).

## Checks when loading

- **Version.** Both computers need the same version of the code that computes. `python -I -m feab version` prints the
  version and the digest of that code. Differences only in the window, the report, MCP or the command line do not matter.
  FEAB refuses a file of another version, because its results could have another layout. The window asks whether to load it
  anyway; the command has `other_version=true`.
- **Inputs.** A result is taken only when it belongs to the open project: the mesh (its settings and the content of the
  STEP file, not where it lies), the materials, the selections, the analysis and the analyses it takes inputs from.
  Results of a project changed since packing are not loaded; the window lists them as "not taken". The memory of the
  solver (`--memory-gb`) does not change the results.
- **Mesh.** The mesh of the server is loaded with the results. Gmsh on another computer may number the same mesh
  differently, and the results belong to the mesh they were solved on.

## Installing on Linux

Install FEAB on the server by [chapter 1](01_install.md#linux-from-the-zip). No administrator rights are needed. The script
needs Python 3.11 or newer; on MetaCentrum `module add python/3.11...`, or Miniforge in the home folder.
[CalculiX](01_install.md#calculix) is needed only for nonlinear statics, nonlinear dynamics, hex20 meshes and shells with
`solver` = `calculix`.

Threads: FEAB takes the cores the job was given (the affinity mask of the process), not all cores of the node. The
variables `NUMBA_NUM_THREADS` and `OMP_NUM_THREADS` take precedence.

## A cluster with a job queue

Queue scripts are in `examples/remote/`:

- `feab_pbs.sh` (PBS, MetaCentrum): `qsub -v PACK=/storage/.../project.feabpack.zip feab_pbs.sh`
- `feab_slurm.sh` (SLURM): `sbatch --export=ALL,PACK=$HOME/feab/project.feabpack.zip feab_slurm.sh`

1. Copy the script out of `examples/remote`: an update of FEAB replaces the files there.
2. Set the cores, the memory and the time in the header of the copy.
3. When FEAB is not in `~/FEAB`, set the variable `FEAB` to its folder (the ZIP installation with `.venv`, or the folder of
   the Linux setup).
4. Submit it with the command above. The results `project.feabres` (named after the ZIP) and the output `feab_run.json`
   come beside the ZIP.

The script solves in a new private folder (`mktemp -d`) on the local scratch of the node with 85 % of the memory of the job.
Python runs isolated (`-I`), so files of other users on the node take no part.

## Typical mistakes

- "another version" when loading: the server has another FEAB version. Install the package of the same commit there.
- Every result "not taken": the project at home changed after packing (a load, the mesh, a material). Pack and solve
  again.
- "the factorization needs ... GB, the budget is ... GB": the job has too little memory. Ask for more (`mem=` in PBS,
  `--mem` in SLURM) or use larger elements.
