# 1. Install and start

[Guide contents](../README.md) · Next: [2. First analysis](02_first_analysis.md)

## Which installation

| Computer | What you run | Internet |
|---|---|---|
| Windows 10 or 11 | [`FEAB-Setup-<version>-<commit>.exe`](#windows-the-setup) | not needed |
| Windows, from the ZIP or a git clone | [`Install FEAB.bat`](#windows-from-the-zip) | needed |
| Linux x86-64 with glibc 2.34 or newer | [`FEAB-Setup-<version>-<commit>-linux-x86_64.run`](#linux-the-setup) | not needed |
| Linux, from the ZIP or a git clone | [`install_linux.sh`](#linux-from-the-zip) | needed |

No installation needs administrator rights. The setups hold their own Python and all libraries. The installation from the
ZIP needs Python 3.11 or newer.

Most analyses run without another program. Only these need CalculiX: nonlinear analyses, hex20 meshes, the cross-check, and
shells or 2D sections with the setting `solver` = `calculix`. See [CalculiX](#calculix).

## Windows: the setup

1. Run `FEAB-Setup-<version>-<commit>.exe`. FEAB goes into `%LOCALAPPDATA%\Programs\FEAB`. The first dialog offers an
   installation for all users.
2. Start FEAB with the **FEAB** shortcut on the desktop or in the Start menu.

The install folder also has `FEAB CLI.bat` (command line, for example `"FEAB CLI.bat" run project.feab.json`),
`FEAB MCP.bat` (MCP server for an AI assistant) and `FEAB shell.bat` (a console in the FEAB environment).

## Windows: from the ZIP

1. Unpack FEAB into your user folder, for example `%LOCALAPPDATA%\Programs\FEAB`. FEAB stays in this folder. Do not use a
   new folder in the root of a drive: other users of the computer can change the files there, and their code then runs
   as you.
2. Double-click `Install FEAB.bat`.
3. Wait for the message `FEAB is installed`.

The script finds Python, or offers Python 3.12 through `winget`. It installs FEAB with the tested versions of the libraries
into `.venv` in the FEAB folder and makes the launchers and shortcuts. At the end it prints the solver and the CalculiX it
found. Read its warnings:

- Without the direct solver rslab, FEAB solves with SciPy, which is slower.
- A very new Python can have no package of a tested version. It then gets the newest version.

`python installer\install.py --dry-run` prints the plan and changes nothing.

## Linux: the setup

1. Run `sh FEAB-Setup-<version>-<commit>-linux-x86_64.run`. FEAB goes into `~/.local/share/FEAB`; `--target FOLDER`
   chooses another folder.
2. Start FEAB from the applications menu or with `~/.local/share/FEAB/feab-ui`. The command line is `feab-cli`, the MCP
   server `feab-mcp`.

When the system lacks a library for the window or Gmsh, the setup prints the `apt` command that installs it (exit code 2).

## Linux: from the ZIP

1. Unpack the ZIP, for example in your home folder: `unzip FEAB-<version>.zip`.
2. Run `bash FEAB/installer/install_linux.sh`.
3. Test it: `FEAB/feab-cli version`.

The script makes `.venv` in the FEAB folder and the launchers `feab-cli`, `feab-ui` and `feab-mcp`. Good to know:

- To use another Python, set `FEAB_PYTHON=/path/python`. A Python without `ensurepip` (Debian, Ubuntu) gets pip from
  bootstrap.pypa.io, checked by its SHA-256.
- A computer without a display (a server, a cluster) gets FEAB without the window.
- Gmsh needs `libGLU`, `libXcursor`, `libXft` and `libXinerama`. When they are missing (exit code 2), ask the administrator
  for `apt install libglu1-mesa libxcursor1 libxft2 libxinerama1`, or use a conda Python with `gmsh` from conda-forge.

To solve on a server, read [7. Solving on another computer](07_remote.md).

## Optional modules

Every installation adds `feab-fracture` (cracks), `feab-fatigue` (fatigue), `feab-machine` (calculators of machine parts) and
`feab-space` (spacecraft). The cross-checks with Nastran and Ansys are not installed.

- The install scripts take other modules: `"Install FEAB.bat" --modules nastran,ansys`. Without the default ones:
  `--modules none`; one alone: `--modules none,fatigue`.
- **Tools > Optional modules** switches a module off. It applies from the next start.

## Update and removal

**Update:** run the new setup over the old installation. It replaces the folders `python`, `feab`, `feab_plugins` and
`modules` and all the files it installed, also those you changed. Before the update:

- copy your own plugins from `feab_plugins` to another folder, and put them back after it,
- save a changed example or queue script under another name.

After the update install again a module that you added to `python`. The Windows setup does not install over a FEAB from the
ZIP or a git clone; choose another folder.

**Removal:**

| Installed with | Remove with | Stays |
|---|---|---|
| Windows setup | **Settings > Apps > FEAB** | your projects and other files, but not your own plugins |
| Linux setup | the same file with `--uninstall` | your projects and other files, but not your own plugins |
| `Install FEAB.bat` | `Uninstall FEAB.bat` | the FEAB files and your projects |
| `install_linux.sh` | `bash FEAB/installer/install_linux.sh --uninstall` | the FEAB files and your projects |

Only the Windows setup also deletes the stored pictures and meshes of your models. Otherwise delete that folder yourself:
`~/.cache/FEAB/models` on Linux, `%LOCALAPPDATA%\FEAB\models` on Windows ([chapter 9](09_window.md)).

## CalculiX

FEAB does not contain CalculiX, because its license is the GPL-2.0. On Windows, the setup and
`"Install FEAB.bat" --calculix` can download it from `dhondt.de`. On Linux use `conda install -c conda-forge calculix` or
the package `calculix-ccx`.

FEAB looks for `ccx` in this order:

1. the environment variable `FEAB_CCX` with the full path of any build,
2. `tools/calculix` in the FEAB folder and in an installed FEA Studio (`%LOCALAPPDATA%\Programs\FEA Studio`):
   `ccx_spooles`, `ccx_pastix` or `ccx_2.23`,
3. `ccx_2.23` or `ccx` on PATH, never in the working folder.

## First start

![Start page after launch](../images/en/window_start.png)

1. Start FEAB. The **Start page** opens.
2. For Czech choose **View > Language > Čeština** and start FEAB again. For one start only: `FEAB.bat --lang cs`.
3. Click an example: a cantilever, a heated plate, an L-bracket, a portal frame, a limit point or fatigue. FEAB opens a copy
   and solves it. The window goes to the **Results** phase.
4. To return, choose **File > Start page**.

[Chapter 9](09_window.md) describes the parts of the window. Now calculate [your first part](02_first_analysis.md).

## Typical mistakes

- **The example is gone after the window closes.** FEAB deletes the copy. To keep it, use **File > Save As...**.
- **The language did not change.** Start FEAB again.
- **The installer finds no Python.** The alias of the Microsoft Store does not count. Install Python from python.org with
  "Add python.exe to PATH" ticked, or accept the `winget` offer.
- **A nonlinear analysis reports that ccx is missing.** See [CalculiX](#calculix).
- **Some messages are in English in the Czech window.** The messages of other programs (Gmsh, CalculiX) and the names of
  the commands have no translation.
