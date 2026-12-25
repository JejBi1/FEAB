# 1. Install and start

[Guide contents](../README.md) · Next: [2. First analysis](02_first_analysis.md)

## What you need

- Windows 10 or 11, or Linux (x86-64: a desktop, a school server, a cluster). No administrator rights.
- Python 3.11 or newer. When it is missing, the installer offers Python 3.12 through `winget`.
- CalculiX (`ccx`) for what CalculiX solves: nonlinear statics (`nonlinear_static`), hex20 meshes, the cross-check,
  and shells or 2D sections with the setting `solver` = `calculix`. Linear statics, heat, modal, the responses, buckling,
  frames, shells and 2D sections (default `solver` = `feab`) and topology run on the own FEAB kernel without CalculiX.

## Install from FEAB-Setup.exe (Windows, offline)

1. Run `FEAB-Setup-<version>.exe`. The setup carries its own Python 3.11 and all libraries (the window, the MCP server,
   the direct solver rslab), so it needs neither Python nor internet. No administrator rights either: FEAB goes into
   `%LOCALAPPDATA%\Programs\FEAB`. The first dialog offers an installation for all users.
2. Start FEAB with the **FEAB** shortcut on the desktop or in the Start menu (the setup can leave out the desktop one). The install folder has the launchers `FEAB.bat` (window),
   `FEAB MCP.bat` (MCP server), `FEAB CLI.bat` (command line, for example `"FEAB CLI.bat" run project.feab.json`)
   and `FEAB shell.bat`.
3. Uninstall: **Settings > Apps > FEAB**. It removes the folders `python`, `feab`, `feab_plugins` and `modules` (your
   own plugins there too) and the files that the setups of FEAB installed, also those you changed; your other files in
   the folder and your projects outside it stay.
4. Update: a new setup installs over the old one and replaces the folders `python`, `feab`, `feab_plugins` and
   `modules`: keep a copy of your own plugins elsewhere and put it back into `feab_plugins` after the update, keep your
   other files outside these folders (install again an optional module that you added to `python`). It also replaces the
   other files it installed (the examples, the docs), those you changed too: save a changed one under another name. The
   setup installs only into a new folder, into a folder without the files and folders of FEAB (and without the
   uninstaller of another program), or over a FEAB that a setup installed, not over a FEAB from the ZIP or a git clone.

`python installer\build_exe.py` (needs Inno Setup 6) builds the setup into `dist\FEAB-Setup-<version>-<commit>.exe`.
It holds the FEAB files that git tracks (`--include-untracked` adds new files). The libraries have the versions of the
development `.venv`. Of the optional modules (`modules/`) the setup
installs `feab-fracture` (cracks), `feab-space` (spacecraft: orbital heating, GMAT, ECSS margins), `feab-fatigue` (fatigue) and
`feab-machine` (calculators of machine parts), not the Nastran and Ansys cross-checks; `--modules` chooses others.
**Tools > Optional modules** switches a module off (from the next start).

## Install from the ZIP

1. Unpack FEAB into the folder where it stays, in your user folder (for example `%LOCALAPPDATA%\Programs\FEAB`). The
   installation puts everything into this folder. Do not use a new folder in the root of a drive: other users of the
   computer can change the files there, and their code then runs as you. The installer warns about a folder outside
   your user folder.
2. Double-click `Install FEAB.bat`.
3. Wait until the script writes `FEAB is installed`. The script:
   - finds Python (the `py` launcher, `python` on PATH, or the usual user folders),
   - makes the virtual environment `.venv` in the FEAB folder,
   - installs FEAB with the window and the MCP server, then the direct solver rslab (`--extras ui,mcp,direct`; when
     rslab cannot be installed FEAB solves with SciPy and the installer says so),
   - installs the tested versions of the libraries (`.github/constraints.txt`); a Python that has no package of such
     a version (a newer Python) gets the newest versions, with a warning,
   - writes the launchers `FEAB.bat` (window), `FEAB MCP.bat` (MCP server), `FEAB shell.bat` (a console in the environment)
     and shortcuts in the Start menu and on the desktop,
   - checks that Gmsh starts and prints the solver and which CalculiX and MYSTRAN it found.
4. The optional modules `feab-fracture`, `feab-space`, `feab-fatigue` and `feab-machine` are installed too. More of them (the Nastran
   and Ansys cross-checks): `"Install FEAB.bat" --modules nastran,ansys`. Without the default ones: `--modules none`; one alone:
   `--modules none,fatigue`.

`python installer\install.py --dry-run` prints the plan and changes nothing.
Uninstall: `Uninstall FEAB.bat` removes `.venv`, the launchers and the shortcuts. The FEAB files and your projects stay.

## Installation on Linux from one file (no internet)

1. Run `sh FEAB-Setup-<version>-<commit>-linux-x86_64.run`. The file holds its own Python 3.11, all libraries and the modules
   `feab-fracture`, `feab-space`, `feab-fatigue` and `feab-machine`; it needs no Python, internet or admin rights. FEAB goes to `~/.local/share/FEAB`; `--target FOLDER` picks
   another folder. Install a new release over the old one the same way; it replaces the folders `python`, `feab`,
   `feab_plugins` and `modules` (put a copy of your own plugins back into `feab_plugins` after it) and the other
   files it installed, those you changed too (save a changed example or queue script under another name).
2. Start FEAB from the applications menu or with `~/.local/share/FEAB/feab-ui`; `feab-cli` is the command line, `feab-mcp` the
   MCP server.
3. When the system lacks libraries for the window or Gmsh, the setup lists them with the `apt` command (exit code 2).
4. Removal: the same file with `--uninstall`. It removes the folders `python`, `feab`, `feab_plugins` and `modules`
   (your own plugins there too) and the files that the setups of FEAB installed, also those you changed; your other
   files in the folder stay.

`python installer/build_linux.py` (on Windows through WSL) builds the file into `dist/`.

## Installation on Linux from the ZIP

1. Unpack the package ZIP (`unzip FEAB-<version>.zip`), for example in your home folder.
2. Run `bash FEAB/installer/install_linux.sh`. The script:
   - finds Python 3.11 or newer (`python3.13` ... `python3`, or `FEAB_PYTHON=/path/python`),
   - makes `.venv` in the FEAB folder; a Python without `ensurepip` (Debian and Ubuntu without `python3-venv`) gets pip
     from bootstrap.pypa.io (one pip release, checked by its SHA-256), so no administrator is needed,
   - installs FEAB with the window only where a display is (a server or a cluster gets `--extras mcp,direct`), in the
     tested versions of the libraries as on Windows,
   - writes the launchers `feab-cli` (command line), `feab-ui` (window), `feab-mcp` (MCP server) and, with the window,
     a menu entry,
   - checks that Gmsh starts. Gmsh needs a few X and OpenGL libraries (`libGLU`, `libXcursor`, `libXft`,
     `libXinerama`); when they are missing the script says so (exit code 2). Ask the administrator for them
     (`apt install libglu1-mesa libxcursor1 libxft2 libxinerama1`) or use a conda Python with conda-forge `gmsh`.
3. Test: `FEAB/feab-cli version`. Solving on a server: [7. Solving on another computer](07_remote.md).

Uninstall: `bash FEAB/installer/install_linux.sh --uninstall`. CalculiX on Linux: `conda install -c conda-forge
calculix`, the package `calculix-ccx`, or `FEAB_CCX`.

## Where FEAB looks for CalculiX

Search order (`feab/backends/calculix/run.py`):

1. the environment variable `FEAB_CCX` = the full path to a `ccx` (any build),
2. `tools/calculix/**/ccx_spooles.exe` (also `ccx_pastix`, `ccx_2.23`) in the FEAB folder and in an installed
   FEA Studio (`%LOCALAPPDATA%\Programs\FEA Studio`),
3. `ccx_2.23` or `ccx` on PATH: only folders given by a full path, never the working folder; on Windows only `.exe` (and `.com`).

The FEAB package does not contain CalculiX (GPL). On Windows, the installer (`FEAB-Setup.exe` and `Install FEAB.bat` / `--calculix`) can optionally download it from `dhondt.de` into `tools\calculix`; offline or with another build, set `FEAB_CCX` or copy `ccx` into `tools\calculix`.

## First start

![Start page after launch](../images/en/window_start.png)

1. Run `FEAB.bat` or the FEAB shortcut on the desktop or in the Start menu.
2. The window is in English. Czech: **View > Language > Čeština**. The language applies from the next start.
   For one start: `FEAB.bat --lang cs` or the variable `FEAB_LANG=cs`.
3. An empty window starts with the **Start page**:
   - **New project**, **Open project...**, **Import STEP...**,
   - **Recent** projects,
   - **Examples: open one, it is solved at once**: cantilever, heated plate, L-bracket with modes, portal frame with the
     EN 1993-1-1 checks, a limit point by arc length, fatigue of a cantilever.
4. Click an example card. FEAB opens a copy of the example and solves it. The window goes to the **Results** phase.
5. **File > Start page** brings the start page back.

## The window in short

| Part | Where | Use |
|---|---|---|
| Phase bar | top | **Analysis Schematic**, **Model**, **Assembly**, **Setup**, **Results**; on the right **Calculators** |
| Ribbon | under the phase bar | the buttons of the phase in groups (for example MESH, ANALYSIS, ASSESS) |
| Model tree | right, panel **Model** | geometry, parts, materials, selections, meshes, analyses; right click = menu |
| Inspector | right | the form of the selected item, button **Apply** |
| Results | bottom | tables **Extremes**, **Reactions**, **Safety**, **Modes**, **Warnings**; tab **Plots** |
| Result display | beside the view, Results phase only | field, case, deformation, colour scale, legend |
| View header | above the 3D view | **Faces / Edges / Points**, **Selection from the picked**, colouring, **Edges**, **Setup**, **Fit**, **Probe**, **Measure**, **Section**, **Compare** |

Meshing and solving run in the background. The progress and the cancel button are in the status bar.
The tree, the inspector and the file commands are locked while a job runs.

## Typical mistakes

- **The example is gone after the window closes.** The copy of an example is in a temporary working folder that FEAB
  deletes when it closes. To keep it, use **File > Save As...**.
- **The language change "does not work".** The language applies from the next start.
- **The installer finds no Python.** The Microsoft Store alias (`WindowsApps\python.exe`) does not count. Install Python
  from python.org with "Add python.exe to PATH" ticked, or accept the `winget` offer.
- **A nonlinear analysis reports that ccx is missing.** See [Where FEAB looks for CalculiX](#where-feab-looks-for-calculix).
- **Solver messages are in English in the Czech window.** This is intended: messages of the engine (command errors,
  items of the setup check) stay in English.
