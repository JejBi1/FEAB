@echo off
rem FEAB installation: a virtual environment .venv in this folder, the window and the MCP server, launchers.
rem Options are passed on, e.g.  "Install FEAB.bat" --modules nastran   (installer\install.py --help)
set "PYTHONHOME="
set "PYTHONPATH="
cd /d "%~dp0"
set "PY="
for %%P in (py.exe python.exe) do if not defined PY where %%P >nul 2>nul && set "PY=%%P"
if not defined PY (
  echo Python 3.11 or newer was not found. Install it from https://www.python.org and run this again.
  pause
  exit /b 1
)
if /i "%PY%"=="py.exe" (set "PY=py -3") 
%PY% installer\install.py %*
pause
