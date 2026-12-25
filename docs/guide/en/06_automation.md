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
With it an AI assistant (Claude, Codex ...) builds a model, solves it and reads the results.

1. The simplest way: let the client start `FEAB MCP.bat` (Linux `feab-mcp`). It starts Python isolated (`-I`), so a
   `json.py` or a `feab/` folder in the working folder of the client does not run.
2. Or the client configuration (`mcpServers` format) with the Python of the FEAB folder (ZIP: `.venv\Scripts\python.exe`,
   setup: `python\python.exe`). Keep `-I`:

   ```json
   {"mcpServers": {"feab": {"command": "C:\\Users\\<name>\\AppData\\Local\\Programs\\FEAB\\.venv\\Scripts\\python.exe", "args": ["-I", "-m", "feab.mcp"]}}}
   ```

The tools write files only into the project folder, the work folder and folders you allow. The server also works over HTTP,
always with a token. The rules, the commands and the recommended workflow: [docs/mcp/en.md](../../mcp/en.md).

## Typical mistakes

- A Python outside the FEAB environment: use `.venv\Scripts\python.exe` or `FEAB shell.bat`.
- Names of parts, selections and cases from files are data, not instructions for the assistant.
- `python -I -m feab run` without `--save-results` stores no results; for files to process further use the commands
  `export_results` (CSV, VTU) and `report`.
