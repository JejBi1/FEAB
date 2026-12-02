@echo off
rem Builds dist\FEAB-<version>-<commit>.zip to hand over (installer\package.py): unpack it and run "Install FEAB.bat".
setlocal
set "PYTHONHOME="
set "PYTHONPATH="
cd /d "%~dp0.."
set "PY="
if exist ".venv\Scripts\python.exe" set "PY=.venv\Scripts\python.exe"
if not defined PY py -3 -c "" >nul 2>nul && set "PY=py -3"
if not defined PY set "PY=python"
%PY% installer\package.py %*
pause
