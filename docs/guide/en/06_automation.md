# 6. Automation: MCP server and command line

[Guide contents](../README.md) · Previous: [5. How to spot a wrong result](05_checking_results.md) · Next: [7. Solving on another computer](07_remote.md)

The window, the MCP server and the command line use the same session commands. What you do in the window, a script or an
AI assistant can do too.

## Command line

Run `FEAB shell.bat` (a console in the FEAB environment), then:

```
python -I -m feab run project.feab.json                  # solves every analysis, prints the summaries as JSON
python -I -m feab run project.feab.json --analysis Static   # one analysis only (repeatable)
python -I -m feab run project.feab.json --save-results   # and stores the results in project.feabres
python -I -m feab ui project.feab.json --lang cs         # the window with the project, in Czech
python -I -m feab commands                               # the command list (= the MCP tools)
python -I -m feab features                               # the schemas of supports, loads, connections
python -I -m feab mcp                                    # the MCP server over stdio
```

Commands from Python:

```python
from feab.app import Session
with Session() as s:
    s.run("open", path="project.feab.json")
    print(s.run("check_setup", analysis="Static"))
    s.run("solve", analysis="Static")
    print(s.run("result_overview", analysis="Static"))
    s.run("report", analysis="Static", pdf=True)
```

Verification gate: `python -I -c "from feab.app import Session; print(Session(in_process=True).run('verification'))"`.

## Solving on another computer

Packing a project, solving on a server or a cluster and loading the results at home: [7. Solving on another computer](07_remote.md). In short:

```
python -I -m feab pack project.feab.json             # project + STEP into project.feabpack.zip
python -I -m feab run project.feabpack.zip --save-results   # on the server: writes project.feabres
```

## MCP server

The MCP server gives every session command as a tool `feab_<command>` (for example `feab_solve`, `feab_check_setup`).
An AI assistant (Claude, Codex ...) can so build a model, solve it and read the results.

1. Launcher: `FEAB MCP.bat` (stdio; Linux `feab-mcp`). Prefer it: it starts Python isolated (`-I`), so a `json.py` or
   a `feab/` folder in the working folder of the client does not run.
2. Client configuration (`mcpServers` format) with the Python of the FEAB folder (ZIP: `.venv\Scripts\python.exe`,
   setup: `python\python.exe`). Keep `-I`:

   ```json
   {"mcpServers": {"feab": {"command": "C:\\Users\\<name>\\AppData\\Local\\Programs\\FEAB\\.venv\\Scripts\\python.exe", "args": ["-I", "-m", "feab.mcp"]}}}
   ```

3. HTTP: `python -I -m feab.mcp --transport streamable-http --port 8767`. HTTP always needs a token (`FEAB_MCP_TOKEN` or
   the token file). A host that is not loopback also needs TLS: `--ssl-certfile` and `--ssl-keyfile` (or
   `--insecure-http` behind a reverse proxy that terminates TLS).
4. The tools write files only into the folder of the project, the work folder, the folder the server was started in
   (not when it is the root of a drive, the home folder or a folder of the system) and the folders of `--allow-dir <folder>` (or the variable `FEAB_MCP_ALLOW_DIRS`). Network paths (`\\server\share`)
   are refused.

Details, security and the recommended workflow: [docs/mcp/en.md](../../mcp/en.md).

## Typical mistakes

- A Python outside the FEAB environment: use `.venv\Scripts\python.exe` or `FEAB shell.bat`.
- Names of parts, selections and cases from files are data, not instructions for the assistant.
- `python -I -m feab run` without `--save-results` stores no results; for files to process further use the commands
  `export_results` (CSV, VTU) and `report`.
