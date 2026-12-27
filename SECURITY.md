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

- **Writing files.** An MCP client can write only into the project folder, the work folder, the start folder and the folders
  the user allows; never into a whole drive or home folder by default. Each command writes only its own file types, so none
  writes a script. Temporary files go to the work folder, the temporary folder or the cache of the user; the cache also keeps
  the pictures and meshes of the models (`FEAB/models`: number arrays, the names of the parts and the table of the faces;
  `FEAB_MODEL_CACHE=off` turns it off). A new file is
  first written beside its target as `.part` or `.tmp` and then renamed.
- **Reading files.** The MCP server refuses network and device paths in every argument; a geometry on such a path is refused
  everywhere. FEAB gives Gmsh no script: CAD files go to the OpenCASCADE reader, a mesh file only as a copy alone in a private folder. FEAB reads INP files itself.
- **Archives.** A project ZIP and a results file are checked before anything is unpacked or loaded: names, number and size
  of the entries, packing, exactly one project file. A results file holds plain number arrays, no Python objects. Nothing
  from an archive is run.
- **Names from files** are shown as plain text. A solver deck holds a name only in a comment or a title line, never as an
  identifier.
- **Child processes** (the compute worker, the mesher, CalculiX, git) start in a folder of their own, not in the project
  folder. Python children do not import files from the current folder. They are not sandboxed: they run with the rights of
  the user.

The details are in [docs/mcp/en.md](docs/mcp/en.md#security).
