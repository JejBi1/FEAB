; Inno Setup 6 script of the offline FEAB installer. Built by installer/build_exe.py, which passes:
;   AppVersion, AppNumVersion, AppCommit, SourceDir (the staged FEAB folder with python\), RootDir, OutputDir, OutputBase
; Installs for the current user without admin rights (%LOCALAPPDATA%\Programs\FEAB); the dialog offers all users.
; Python starts with -I (isolated): not the working folder, the user site-packages or the PYTHON* variables; FEAB is
; found through python\Lib\site-packages\feab.pth.

#ifndef AppVersion
  #error Build with installer/build_exe.py
#endif

#define AppName "FEAB"

[Setup]
AppId={{AE116740-5786-493D-8FD5-246388A7DF63}
AppName={#AppName}
AppVersion={#AppVersion} ({#AppCommit})
AppVerName={#AppName} {#AppVersion}
AppPublisher=FEAB
VersionInfoVersion={#AppNumVersion}
VersionInfoProductVersion={#AppNumVersion}
DefaultDirName={autopf}\{#AppName}
DefaultGroupName={#AppName}
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
MinVersion=10.0
LicenseFile={#RootDir}\LICENSE
SetupIconFile={#RootDir}\feab\ui\data\app.ico
UninstallDisplayIcon={app}\feab\ui\data\app.ico
UninstallDisplayName={#AppName} {#AppVersion}
OutputDir={#OutputDir}
OutputBaseFilename={#OutputBase}
Compression=lzma2/ultra64
SolidCompression=yes
LZMANumBlockThreads=4
LZMAUseSeparateProcess=yes
WizardStyle=modern
ShowLanguageDialog=auto
CloseApplications=yes

[Languages]
Name: "cs"; MessagesFile: "compiler:Languages\Czech.isl"
Name: "en"; MessagesFile: "compiler:Default.isl"

[CustomMessages]
cs.DesktopIcon=Zástupce na ploše
en.DesktopIcon=Desktop shortcut
cs.Docs=Průvodce FEAB
en.Docs=FEAB guide
cs.Shell=FEAB příkazová řádka
en.Shell=FEAB command line
cs.Launch=Spustit FEAB
en.Launch=Start FEAB
cs.DownloadCalculix=Stáhnout CalculiX 2.23 (GPL, ~59 MB, vyžaduje internet)
en.DownloadCalculix=Download CalculiX 2.23 (GPL, ~59 MB, requires internet)
cs.DownloadingCalculix=Stahuji CalculiX 2.23 z dhondt.de...
en.DownloadingCalculix=Downloading CalculiX 2.23 from dhondt.de...

[Tasks]
Name: "desktopicon"; Description: "{cm:DesktopIcon}"
Name: "calculix"; Description: "{cm:DownloadCalculix}"; Flags: unchecked

[InstallDelete]
; an update replaces the runtime and the code completely (no stale libraries or modules of the previous version)
Type: filesandordirs; Name: "{app}\python"
Type: filesandordirs; Name: "{app}\feab"
Type: filesandordirs; Name: "{app}\feab_plugins"
Type: filesandordirs; Name: "{app}\modules"

[Files]
Source: "{#SourceDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{autoprograms}\{#AppName}\{#AppName}"; Filename: "{app}\python\pythonw.exe"; Parameters: "-I -m feab.ui"; WorkingDir: "{app}"; IconFilename: "{app}\feab\ui\data\app.ico"; AppUserModelID: "FEAB.FEAB"
Name: "{autoprograms}\{#AppName}\{cm:Shell}"; Filename: "{app}\FEAB shell.bat"; WorkingDir: "{userdocs}"; IconFilename: "{app}\feab\ui\data\app.ico"
Name: "{autoprograms}\{#AppName}\{cm:Docs}"; Filename: "{app}\docs\guide\README.md"
Name: "{autodesktop}\{#AppName}"; Filename: "{app}\python\pythonw.exe"; Parameters: "-I -m feab.ui"; WorkingDir: "{app}"; IconFilename: "{app}\feab\ui\data\app.ico"; AppUserModelID: "FEAB.FEAB"; Tasks: desktopicon

[Run]
Filename: "{app}\python\python.exe"; Parameters: "-I ""{app}\installer\install.py"" --calculix-only --target ""{app}"""; WorkingDir: "{app}"; StatusMsg: "{cm:DownloadingCalculix}"; Tasks: calculix; Flags: waituntilterminated
Filename: "{app}\python\pythonw.exe"; Parameters: "-I -m feab.ui"; WorkingDir: "{app}"; Description: "{cm:Launch}"; Flags: nowait postinstall skipifsilent

[UninstallDelete]
; caches written while FEAB runs (the .pyc of the setup are removed with the files); the user's projects are elsewhere
Type: filesandordirs; Name: "{app}\python"
Type: filesandordirs; Name: "{app}\feab"
Type: filesandordirs; Name: "{app}\feab_plugins"
Type: filesandordirs; Name: "{app}\modules"
Type: files; Name: "{app}\tools\calculix\ccx_2.23.exe"
Type: dirifempty; Name: "{app}\tools\calculix"
Type: dirifempty; Name: "{app}\tools"
Type: dirifempty; Name: "{app}"
