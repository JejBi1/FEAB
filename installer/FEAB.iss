; Inno Setup 6 script of the offline FEAB installer. Built by installer/build_exe.py, which passes:
;   AppVersion, AppNumVersion, AppCommit, SourceDir (the staged FEAB folder with python\), RootDir, OutputDir, OutputBase,
;   TopNames (the names of the staged folder, lower case, as |name|name|: the setup refuses a folder that holds one)
; Installs for the current user without admin rights (%LOCALAPPDATA%\Programs\FEAB); the dialog offers all users.
; Python starts with -I (isolated): not the working folder, the user site-packages or the PYTHON* variables; FEAB is
; found through python\Lib\site-packages\feab.pth.

#ifndef AppVersion
  #error Build with installer/build_exe.py
#endif
#ifndef TopNames
  #error Build with installer/build_exe.py
#endif

#define AppName "FEAB"
#define AppGuid "AE116740-5786-493D-8FD5-246388A7DF63"
; written into the install folder while the files are installed, removed at the end: a first installation that was
; killed (no uninstall log yet) is still FEAB's when the setup runs again
#define Mark "FEAB-SETUP-INCOMPLETE.txt"

[Setup]
AppId={{{#AppGuid}}
AppName={#AppName}
AppVersion={#AppVersion} ({#AppCommit})
AppVerName={#AppName} {#AppVersion}
AppPublisher=FEAB
VersionInfoVersion={#AppNumVersion}
VersionInfoProductVersion={#AppNumVersion}
DefaultDirName={autopf}\{#AppName}
; the folder page is skipped for an update by ShouldSkipPage below, only while the previous folder can take FEAB
DisableDirPage=no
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
cs.NotFeabFolder=Složka %1 už obsahuje soubory nebo složky, které by FEAB přepsal (například docs nebo python), a není to instalace FEAB. Vyberte prázdnou nebo novou složku.
en.NotFeabFolder=The folder %1 already holds files or folders that FEAB would overwrite (such as docs or python) and is not a FEAB installation. Choose an empty or new folder.

[Tasks]
Name: "desktopicon"; Description: "{cm:DesktopIcon}"
Name: "calculix"; Description: "{cm:DownloadCalculix}"; Flags: unchecked

[Dirs]
; the install folder is there by now (a new one: Setup made it, and the folders above it that were missing, and logged
; them, so that its uninstall removes them when empty; not the folders that an earlier run, killed, made): WriteMark
; (below) writes the mark into it before the files
Name: "{app}"; AfterInstall: WriteMark

[InstallDelete]
; an update replaces the runtime and the code completely (no stale libraries or modules of the previous version);
; only in a FEAB installation: the folders of another folder are never deleted
Type: filesandordirs; Name: "{app}\python"; Check: IsFeabFolder
Type: filesandordirs; Name: "{app}\feab"; Check: IsFeabFolder
Type: filesandordirs; Name: "{app}\feab_plugins"; Check: IsFeabFolder
Type: filesandordirs; Name: "{app}\modules"; Check: IsFeabFolder

[Files]
Source: "{#SourceDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs
#ifdef FailAfterMark
; only in a test build (build_exe.py never defines it): a name that Windows refuses, so that the installation fails
Source: "{#SourceDir}\feab\__init__.py"; DestDir: "{app}"; DestName: "fail?.txt"
#endif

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
; the mark of an update that was cancelled or failed (see CurStepChanged)
Type: files; Name: "{app}\{#Mark}"
; the pictures and meshes of the models that the window keeps (feab.mesh.store), up to 2 GB; nothing else of that folder
Type: files; Name: "{localappdata}\FEAB\models\*.npz"
Type: dirifempty; Name: "{localappdata}\FEAB\models"
Type: dirifempty; Name: "{app}\tools\calculix"
Type: dirifempty; Name: "{app}\tools"
Type: dirifempty; Name: "{app}"

[Code]
// The setup writes the names of its folder and deletes python\, feab\, feab_plugins\ and modules\ there (update,
// uninstall): it installs only into a folder that holds none of those names or into a FEAB installation, so the files
// and folders of another folder (Documents, a source folder of FEAB) stay. A folder that an uninstall left with the
// user's files (tools\, projects) takes FEAB again.

// a file of this setup (its AppId is in it): the uninstall log, or the mark of an installation that did not finish
function HoldsFeabId(const Dir, Name: String): Boolean;
var
  S: AnsiString;
begin
  Result := LoadStringFromFile(AddBackslash(Dir) + Name, S) and (Pos('{#AppGuid}', S) > 0);
end;

// the uninstall log of this setup (its AppId is in the header), not of another program
function FeabUninstallLog(const Dir: String): Boolean;
begin
  Result := HoldsFeabId(Dir, 'unins000.dat');
end;

// a FEAB installation of a setup: FEAB with its own Python, the registered folder of this setup with its uninstall
// log (also after an update that was cut off and took python\ and feab\ with it), or a first installation that was
// killed before it wrote its uninstall log (its mark); never a source folder (git)
function IsFeabInstallation(const Dir: String): Boolean;
begin
  Result := not DirExists(AddBackslash(Dir) + '.git') and
    ((FileExists(AddBackslash(Dir) + 'feab\__init__.py') and FileExists(AddBackslash(Dir) + 'python\python.exe')) or
     ((WizardForm.PrevAppDir <> '') and
      (CompareText(RemoveBackslashUnlessRoot(WizardForm.PrevAppDir), RemoveBackslashUnlessRoot(Dir)) = 0) and
      FeabUninstallLog(Dir)) or
     HoldsFeabId(Dir, '{#Mark}'));
end;

var
  UpdatesFeab: Boolean;    // set by PrepareToInstall, before [InstallDelete]: its first row removes python\ itself
  KeepsIdentity: Boolean;  // the registered folder with its uninstall log: FEAB's also without python\, feab\, the mark

// the Check of [InstallDelete], asked for every row after the rows before it
function IsFeabFolder: Boolean;
begin
  Result := UpdatesFeab;
end;

// a name that the setup writes there (TopNames: the top level of the staged folder) or that its uninstall deletes
// (also the CalculiX that the setup downloads), or the uninstaller of a program
function HoldsFeabNames(const Dir: String): Boolean;
var
  Rec: TFindRec;
  N: String;
begin
  Result := FileExists(AddBackslash(Dir) + 'tools\calculix\ccx_2.23.exe');
  if Result then
    Exit;
  if FindFirst(AddBackslash(Dir) + '*', Rec) then
  try
    repeat
      N := Lowercase(Rec.Name);
      if (N <> '.') and (N <> '..') and ((Pos('|' + N + '|', '|python|feab|feab_plugins|modules{#TopNames}') > 0) or (Pos('unins', N) = 1)) then
      begin
        Result := True;
        Break;
      end;
    until not FindNext(Rec);
  finally
    FindClose(Rec);
  end;
end;

function FolderTakesFeab(const Dir: String): Boolean;
begin
  Result := not DirExists(Dir) or IsFeabInstallation(Dir) or not HoldsFeabNames(Dir);
end;

// an update skips the folder page, but not when the previous folder can no longer take FEAB (emptied and filled with
// other files): the user chooses another folder there instead of meeting the refusal of PrepareToInstall; and not for
// another folder (/DIR= of a silent update): the checks of the page (no root of a drive ...) apply to it
function ShouldSkipPage(PageID: Integer): Boolean;
begin
  Result := (PageID = wpSelectDir) and (WizardForm.PrevAppDir <> '') and
    (CompareText(RemoveBackslashUnlessRoot(WizardDirValue), RemoveBackslashUnlessRoot(WizardForm.PrevAppDir)) = 0) and
    FolderTakesFeab(WizardForm.PrevAppDir);
end;

// the folder page: the user can choose another folder at once
function NextButtonClick(CurPageID: Integer): Boolean;
begin
  Result := True;
  if (CurPageID = wpSelectDir) and not FolderTakesFeab(WizardDirValue) then
  begin
    SuppressibleMsgBox(FmtMessage(CustomMessage('NotFeabFolder'), [WizardDirValue]), mbError, MB_OK, IDOK);
    Result := False;
  end;
end;

// before anything is installed, always: also when the folder page is skipped (a previous installation, /DIR= of a
// silent installation); a silent Setup then ends with the message in its log
function PrepareToInstall(var NeedsRestart: Boolean): String;
begin
  Result := '';
  UpdatesFeab := IsFeabInstallation(ExpandConstant('{app}'));
  KeepsIdentity := (WizardForm.PrevAppDir <> '') and
    (CompareText(RemoveBackslashUnlessRoot(WizardForm.PrevAppDir), RemoveBackslashUnlessRoot(ExpandConstant('{app}'))) = 0) and
    FeabUninstallLog(ExpandConstant('{app}'));
  if not FolderTakesFeab(ExpandConstant('{app}')) then
    Result := FmtMessage(CustomMessage('NotFeabFolder'), [ExpandConstant('{app}')]);
end;

var
  MarkWritten: Boolean;
  MadeFrom: String;        // the highest folder of {app} that the setup made ('' when {app} was there)

procedure SaveMark;
begin
  MarkWritten := SaveStringToFile(AddBackslash(ExpandConstant('{app}')) + '{#Mark}',
    '{#AppGuid}' + #13#10 + 'FEAB Setup did not finish installing here. Run it again for this folder.' + #13#10, False);
  if MarkWritten then
    Log('FEAB: the mark is written')
  else
    Log('FEAB: the mark could not be written');
end;

// [Dirs]: the install folder is there (a new folder: made by Setup, which logs it and its parents for the uninstall)
procedure WriteMark;
begin
  if not MarkWritten then
    SaveMark;
end;

// the mark while the files are installed: gone when the installation finished, left when it was killed, and when an
// update of a folder other than the registered one was cancelled or failed ([InstallDelete] has removed python\,
// feab\ ... then: the folder stays FEAB's)
procedure CurStepChanged(CurStep: TSetupStep);
var
  App, D: String;
begin
  App := ExpandConstant('{app}');
  if CurStep = ssInstall then
  begin
    MadeFrom := '';
    D := RemoveBackslashUnlessRoot(App);
    while (D <> '') and not DirExists(D) do
    begin
      MadeFrom := D;
      if CompareText(ExtractFileDir(D), D) = 0 then
        Break;
      D := ExtractFileDir(D);
    end;
    Log('FEAB: the folders that the setup makes start at "' + MadeFrom + '"');
    // a folder that is there (an update): the mark before [InstallDelete]; a new folder gets it from WriteMark
    if DirExists(App) then
      SaveMark;
  end
  else if (CurStep = ssPostInstall) and MarkWritten then
  begin
    DeleteFile(AddBackslash(App) + '{#Mark}');
    MarkWritten := False;
  end;
end;

// a cancelled first installation (rolled back): its mark goes, and the folders that the setup made for it, when empty;
// a cancelled update of the registered folder: its mark goes too (while it stays the registered folder of this install
// mode its uninstall log keeps it FEAB's; a setup with /DIR= of another folder, or in the other install mode, refuses
// it then, and nothing is deleted; the uninstaller of an older setup would leave the mark)
procedure DeinitializeSetup;
var
  D: String;
begin
  if MarkWritten and (not UpdatesFeab or KeepsIdentity) then
  begin
    Log('FEAB: an installation that did not finish, a first one or of the registered folder: its mark goes');
    DeleteFile(AddBackslash(ExpandConstant('{app}')) + '{#Mark}');
    if MadeFrom <> '' then
    begin
      D := RemoveBackslashUnlessRoot(ExpandConstant('{app}'));
      while RemoveDir(D) and (CompareText(D, MadeFrom) <> 0) do
        D := ExtractFileDir(D);
    end;
  end;
end;

const
  FeabDirectory = $10;     // FILE_ATTRIBUTE_DIRECTORY
  FeabReparsePoint = $400; // FILE_ATTRIBUTE_REPARSE_POINT: a link or a junction, never followed

// the folders below Dir (not links), then Dir: each removed when empty (RemoveDir never removes a file)
procedure RemoveEmptyFolders(const Dir: String);
var
  Rec: TFindRec;
  Subs: TArrayOfString;
  I: Integer;
begin
  if FindFirst(AddBackslash(Dir) + '*', Rec) then
  try
    repeat
      if (Rec.Name <> '.') and (Rec.Name <> '..') and ((Rec.Attributes and FeabDirectory) <> 0) and
         ((Rec.Attributes and FeabReparsePoint) = 0) then
      begin
        SetArrayLength(Subs, GetArrayLength(Subs) + 1);
        Subs[GetArrayLength(Subs) - 1] := AddBackslash(Dir) + Rec.Name;
      end;
    until not FindNext(Rec);
  finally
    FindClose(Rec);
  end;
  for I := 0 to GetArrayLength(Subs) - 1 do
    RemoveEmptyFolders(Subs[I]);
  RemoveDir(Dir);
end;

// after the uninstall: the folders of FEAB (TopNames) that this installation found there (a run over a killed first
// installation, an update) are not in its log; they go when no file is left in them, then the install folder
procedure CurUninstallStepChanged(CurUninstallStep: TUninstallStep);
var
  App: String;
  Rec: TFindRec;
  Names: TArrayOfString;
  I: Integer;
begin
  if CurUninstallStep <> usPostUninstall then
    Exit;
  App := ExpandConstant('{app}');
  if FindFirst(AddBackslash(App) + '*', Rec) then
  try
    repeat
      if ((Rec.Attributes and FeabDirectory) <> 0) and ((Rec.Attributes and FeabReparsePoint) = 0) and
         (Pos('|' + Lowercase(Rec.Name) + '|', '|python|feab|feab_plugins|modules{#TopNames}') > 0) then
      begin
        SetArrayLength(Names, GetArrayLength(Names) + 1);
        Names[GetArrayLength(Names) - 1] := AddBackslash(App) + Rec.Name;
      end;
    until not FindNext(Rec);
  finally
    FindClose(Rec);
  end;
  for I := 0 to GetArrayLength(Names) - 1 do
  begin
    Log('FEAB: removing the empty folders of ' + Names[I]);
    RemoveEmptyFolders(Names[I]);
  end;
  RemoveDir(App);
end;
