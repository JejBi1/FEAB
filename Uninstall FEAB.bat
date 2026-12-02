@echo off
rem Removes what "Install FEAB.bat" made: the .venv folder, the launchers and the Start menu shortcuts.
rem The FEAB files, your projects and the results stay. The Python of the environment (home in .venv\pyvenv.cfg)
rem runs it, so the environment itself can be deleted.
setlocal
set "PYTHONHOME="
set "PYTHONPATH="
cd /d "%~dp0"
choice /c YN /m "Remove the FEAB environment (.venv), the launchers and the Start menu shortcuts"
if errorlevel 2 exit /b 0
set "PY="
if exist ".venv\pyvenv.cfg" for /f "tokens=1,* delims== " %%A in (.venv\pyvenv.cfg) do if /i "%%A"=="home" call :try "%%B\python.exe"
call :try py -3
call :try python
if not defined PY (
  echo Python 3.11 or newer was not found: delete the .venv folder and the FEAB*.bat launchers by hand.
  pause
  exit /b 1
)
%PY% installer\install.py --uninstall
pause
exit /b 0

:try
if defined PY exit /b 0
%* -c "import sys; sys.exit(0 if sys.version_info >= (3, 11) else 1)" >nul 2>nul && set "PY=%*"
exit /b 0
