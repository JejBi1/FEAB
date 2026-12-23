# Security Policy

## Supported Versions

FEAB is in development. Security fixes go to the `main` branch only; older versions and releases are not patched. Use
`main` or the newest release.

## Reporting a Vulnerability

Do not open a public issue, pull request or discussion for a security problem. Report it privately on GitHub: the
**Security** tab of this repository, then **Report a vulnerability**
(<https://github.com/JejBi1/FEAB/security/advisories/new>). Only you and the maintainers see the report. If the button
is missing, open an issue that only asks for a private way to report, with no details.

Test only on your own computer, your own files and your own FEAB server, never on systems or data of others. Please keep
the problem private until a fix is on `main`.

Please include:

- the FEAB version or commit, the operating system and how FEAB was installed (setup, ZIP, source);
- the steps, or a small file that shows the problem (a project, a geometry, a ZIP, a results file, an MCP request);
- what an attacker gains: runs a program, writes or reads a file beyond the limits below, crashes or hangs FEAB.

We answer in the thread of the report. We try to fix a confirmed problem on `main` and say in the thread when the fix is
there. When a release follows, its notes name the fix.

## Scope

FEAB treats these as untrusted input, so a problem with them is in scope:

- project files (`.json`), project ZIPs (made by `feab pack` or `feab_pack_project`, read by `feab run x.zip`) and results
  files (`.feabres`);
- geometry and mesh files (STEP, IGES, BREP, STL, MSH, BDF, NAS, UNV, VTK, INP), CalculiX results and their map read by
  `import_calculix`, and the files read by the modules that come with FEAB (GMAT reports, Nastran OP2 files, Ansys
  result files);
- text in these files (names of parts, materials, cases) that reaches the window, a report (HTML, PDF, DOCX), an export
  (CSV, VTU, solver deck) or an AI agent through the MCP server. Text that only persuades an agent to use the tools
  within their limits is not a FEAB problem; a tool that then writes outside its allowed folders, writes another file
  type or starts a program is;
- the MCP server over stdio and HTTP (token, TLS, Host and Origin checks);
- the built-in features in `feab_plugins/` and the modules in `modules/` of this repository;
- the installers and setups (`Install FEAB.bat`, `installer/install_linux.sh`, `FEAB-Setup-*.exe`, `FEAB-Setup-*.run`),
  the launchers and shortcuts they write (`FEAB.bat`, `FEAB MCP.bat`, `FEAB CLI.bat`, `FEAB shell.bat`, `feab-cli`,
  `feab-ui`, `feab-mcp`, the menu entry `feab.desktop`), the versions of Python and of the libraries that the setups
  ship, and the HPC job scripts in `examples/remote/`.

Out of scope:

- problems of Gmsh, CalculiX, MYSTRAN, Python or another library itself: report them to that project. Tell us when FEAB
  uses one in an unsafe way, or when a FEAB setup ships a version with a known vulnerability;
- a trusted MCP client that asks for something harmful: the tools act for the client that started the server (stdio) or
  that holds its token (HTTP). They read the files the client names and start calculations; this is by design;
- adding code: a Python file put into `feab_plugins/`, or a module installed into the FEAB environment, runs with the
  rights of the user;
- settings that the documentation warns about: `--no-token`, `--insecure-http` without a TLS proxy, `--allow-dir` of a
  wide folder, the Python of FEAB started without `-I`, a FEAB folder that other users can change;
- wrong numbers in results: these are bugs, open a normal issue.

## How FEAB Protects the User

- The MCP tools write the files a client asks for only into the project folder, the work folder, the folder the server
  was started in and the folders allowed by `--allow-dir` or `FEAB_MCP_ALLOW_DIRS`. The project and start folders do not
  count when they are the root of a drive, the home folder, or a folder of the system or of the program; only
  `feab_save` without a path writes the open project file back where it lies. Each command writes only its own file
  types, also in the window and on the command line. Temporary files and caches go to the work folder, the temporary
  folder of the system or the cache folder of the user; a file being written is first written beside it under a name
  ending in `.part` or `.tmp` and then renamed.
- The MCP server refuses network (UNC) and device paths in every argument; a network or device path of a geometry is
  refused everywhere.
- FEAB gives Gmsh no script. CAD files (STEP, IGES, BREP) go to the OpenCASCADE reader. A mesh file goes to Gmsh only
  with a known mesh extension (an MSH file must begin with its header), as a copy alone in a private folder, so an
  option file beside it is not read. INP files are read by FEAB itself.
- A project ZIP (`feab run x.zip`) is checked before anything is unpacked: entry names, the number and size of the
  entries, the packing method and one project file at the top. Its files are unpacked into a folder next to it and
  never run. A results file (`.feabres`) is checked before it is loaded: sizes, packing and arrays of plain numbers only
  (no Python objects).
- Names from files are shown as plain text. Solver decks never use them as identifiers (sets, materials and steps get
  numbered names); a deck holds a name only as one line of ASCII text in a comment or a title line, so it cannot start
  a card or a command.
- Child processes (the compute worker, the mesher, CalculiX, git) start in a folder of their own (the work folder of
  FEAB, a temporary run folder, the folder of the program), not in the folder of a project or the current folder;
  Python children do not import files from the current folder. They are not sandboxed: they run with the rights of the
  user.

The details are in [docs/mcp/en.md](docs/mcp/en.md#security).
