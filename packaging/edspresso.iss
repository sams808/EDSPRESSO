; Inno Setup 6 script for EDSPRESSO: wraps the PyInstaller folder dist\EDSPRESSO into
; dist\EDSPRESSO-<version>-windows-x64-setup.exe (Start-menu entry, optional desktop shortcut, optional .edaxh5 file
; association, uninstaller). Compile after PyInstaller, from the repository root:
;
;     ISCC.exe /DMyAppVersion=<version> packaging\edspresso.iss
;
; packaging\build_win.bat does the whole chain and takes the version from packaging\specutil.py, so this file never
; carries a version number: compiling without /DMyAppVersion stops with an error.
;
; Per-user by default: no administrator rights needed on a lab or university computer (the app goes to
; %LOCALAPPDATA%\Programs\EDSPRESSO). The wizard offers an all-users install when the account can elevate.
; Silent install for IT:
;     EDSPRESSO-<version>-windows-x64-setup.exe /VERYSILENT /SUPPRESSMSGBOXES /NORESTART /CURRENTUSER [/TASKS="desktopicon,assoc"]
; The user's settings (%APPDATA%\edspresso: window state, plot style, oxide valences) and every data folder are never
; touched by the installer or the uninstaller.

#ifndef MyAppVersion
  #error Pass the version: ISCC /DMyAppVersion=<x.y.z> packaging\edspresso.iss (packaging\build_win.bat does)
#endif
#define MyAppName "EDSPRESSO"
#define MyAppPublisher "Sami Soudani, Washington State University"
#define MyAppURL "https://github.com/sams808/EDSPRESSO"
#define MyAppExeName "EDSPRESSO.exe"
#define MyProgId "EDSPRESSO.edaxh5"
#ifndef SourceDir
  #define SourceDir "..\dist\EDSPRESSO"
#endif
#ifndef OutputDir
  #define OutputDir "..\dist"
#endif

[Setup]
; the AppId is EDSPRESSO's own and never changes: a newer setup finds and upgrades the installed copy
AppId={{64078C50-C1A6-42F1-96ED-15BF04100B16}
AppName={#MyAppName}
AppVersion={#MyAppVersion}
AppVerName={#MyAppName} {#MyAppVersion}
AppPublisher={#MyAppPublisher}
AppPublisherURL={#MyAppURL}
AppSupportURL={#MyAppURL}/issues
AppUpdatesURL={#MyAppURL}/releases
AppComments=Browse, process and export EDAX APEX .edaxh5 SEM-EDS projects. Raw files are opened read-only.
DefaultDirName={autopf}\{#MyAppName}
DefaultGroupName={#MyAppName}
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=commandline dialog
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
MinVersion=10.0.17763
OutputDir={#OutputDir}
OutputBaseFilename={#MyAppName}-{#MyAppVersion}-windows-x64-setup
UninstallDisplayIcon={app}\{#MyAppExeName}
UninstallDisplayName={#MyAppName} {#MyAppVersion}
Compression=lzma2/max
SolidCompression=yes
WizardStyle=modern
CloseApplications=yes
RestartApplications=no
ChangesAssociations=yes
; upgrades: same AppId, so the setup keeps the installed folder, privileges and tasks, closes a running EDSPRESSO and
; replaces the files ([InstallDelete] wipes the previous _internal first)
UsePreviousAppDir=yes
UsePreviousPrivileges=yes
UsePreviousTasks=yes
VersionInfoVersion={#MyAppVersion}
VersionInfoProductName={#MyAppName}
VersionInfoCompany={#MyAppPublisher}
SetupIconFile=..\branding\edspresso.ico
LicenseFile=..\LICENSE

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"
Name: "assoc"; Description: "Open .edaxh5 files with EDSPRESSO (double-click in Explorer)"; GroupDescription: "Explorer:"; Flags: unchecked

[InstallDelete]
; the previous version's runtime
Type: filesandordirs; Name: "{app}\_internal"

[Files]
; dist\EDSPRESSO holds EDSPRESSO.exe, edspresso-cli.exe, _internal\ and LICENSE, THIRD_PARTY_LICENSES.txt, LICENSES\
Source: "{#SourceDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{group}\{#MyAppName}"; Filename: "{app}\{#MyAppExeName}"; WorkingDir: "{userdocs}"; Comment: "EDAX APEX .edaxh5 SEM-EDS browser and exporter"
Name: "{group}\{cm:UninstallProgram,{#MyAppName}}"; Filename: "{uninstallexe}"
Name: "{autodesktop}\{#MyAppName}"; Filename: "{app}\{#MyAppExeName}"; WorkingDir: "{userdocs}"; Tasks: desktopicon

[Registry]
; .edaxh5 -> EDSPRESSO (task 'assoc', unchecked by default). HKA is HKCU for the default per-user install and HKLM for
; an all-users install. The ProgID becomes the extension's default (a choice the user made in Explorer still wins) and
; joins its 'Open with' list; the ProgID carries the open command. The uninstaller removes all of it.
Root: HKA; Subkey: "Software\Classes\.edaxh5"; ValueType: string; ValueName: ""; ValueData: "{#MyProgId}"; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\.edaxh5\OpenWithProgids"; ValueType: string; ValueName: "{#MyProgId}"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\{#MyProgId}"; ValueType: string; ValueName: ""; ValueData: "EDAX APEX project"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\{#MyProgId}\DefaultIcon"; ValueType: string; ValueName: ""; ValueData: "{app}\{#MyAppExeName},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\{#MyProgId}\shell\open\command"; ValueType: string; ValueName: ""; ValueData: """{app}\{#MyAppExeName}"" ""%1"""; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Applications\{#MyAppExeName}\SupportedTypes"; ValueType: string; ValueName: ".edaxh5"; ValueData: ""; Flags: uninsdeletekey; Tasks: assoc

[Run]
Filename: "{app}\{#MyAppExeName}"; Description: "{cm:LaunchProgram,{#StringChange(MyAppName, '&', '&&')}}"; Flags: nowait postinstall skipifsilent

[UninstallDelete]
Type: filesandordirs; Name: "{app}\_internal"
