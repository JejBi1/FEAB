@echo off
rem FEAB installation: a virtual environment .venv in this folder, the window and the MCP server, launchers, Start menu.
rem Options are passed on, e.g.  "Install FEAB.bat" --modules nastran   (installer\install.py --help)
rem Python 3.11 or newer: py launcher, python on PATH or the usual user folders; the Microsoft Store alias of python.exe
rem (WindowsApps) does not count. Without one, Python 3.12 can be installed for this user by winget.
setlocal
set "PYTHONHOME="
set "PYTHONPATH="
cd /d "%~dp0"
set "PY="
call :try py -3.13
call :try py -3.12
call :try py -3.11
call :try python
call :try "%LOCALAPPDATA%\Programs\Python\Python313\python.exe"
call :try "%LOCALAPPDATA%\Programs\Python\Python312\python.exe"
call :try "%LOCALAPPDATA%\Programs\Python\Python311\python.exe"
if not defined PY call :winget
if not defined PY (
  echo.
  echo Python 3.11 or newer was not found. Install it from https://www.python.org/downloads/
  echo ^(tick "Add python.exe to PATH"^) and run this file again.
  pause
  exit /b 1
)
echo Python: %PY%
%PY% installer\install.py %*
set "RC=%ERRORLEVEL%"
echo.
if "%RC%"=="0" (echo FEAB is installed: start it with FEAB.bat or from the Start menu.) else (echo The installation failed ^(code %RC%^).)
pause
exit /b %RC%

:try
rem %* = a Python command; it is taken when it runs and is 3.11 or newer
if defined PY exit /b 0
%* -c "import sys; sys.exit(0 if sys.version_info >= (3, 11) else 1)" >nul 2>nul && set "PY=%*"
exit /b 0

:winget
where winget >nul 2>nul || exit /b 0
echo Python 3.11 or newer was not found.
choice /c YN /m "Install Python 3.12 for this user with winget"
if errorlevel 2 exit /b 0
winget install -e --id Python.Python.3.12 --scope user --accept-package-agreements --accept-source-agreements
call :try "%LOCALAPPDATA%\Programs\Python\Python312\python.exe"
exit /b 0
