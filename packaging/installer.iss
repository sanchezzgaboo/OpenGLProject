; Install wizard for Windows, made with Inno Setup 6 (https://jrsoftware.org/isinfo.php)
; It installs only for the current user, so it does not ask for an administrator.
#define Name "OpenGL Grapher"
#define Version "1.0.0"

[Setup]
AppId={{6E0B7C52-3C1D-4B52-9B1A-0D3C5B7E1F42}
AppName={#Name}
AppVersion={#Version}
AppVerName={#Name} {#Version}
AppPublisher=sanchezzgaboo
AppPublisherURL=https://github.com/sanchezzgaboo/OpenGLProject
DefaultDirName={autopf}\{#Name}
DefaultGroupName={#Name}
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
MinVersion=10.0
OutputDir=..\dist
OutputBaseFilename=OpenGLGrapher-Setup-{#Version}
SetupIconFile=icon.ico
UninstallDisplayIcon={app}\OpenGLGrapher.exe
WizardStyle=modern
Compression=lzma2/max
SolidCompression=yes
ChangesAssociations=yes
CloseApplications=yes

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"
Name: "spanish"; MessagesFile: "compiler:Languages\Spanish.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"
Name: "openfiles"; Description: "{cm:AssocFileExtension,{#Name},.graph}"

[Files]
Source: "..\dist\OpenGLGrapher.exe"; DestDir: "{app}"; Flags: ignoreversion
Source: "..\examples\*"; DestDir: "{app}\examples"; Flags: ignoreversion recursesubdirs createallsubdirs
Source: "THIRD_PARTY.txt"; DestDir: "{app}"; Flags: ignoreversion

[Registry]
Root: HKA; Subkey: "Software\Classes\.graph\OpenWithProgids"; ValueType: string; ValueName: "OpenGLGrapher.graph"; ValueData: ""; Flags: uninsdeletevalue; Tasks: openfiles
Root: HKA; Subkey: "Software\Classes\OpenGLGrapher.graph"; ValueType: string; ValueName: ""; ValueData: "Graph of {#Name}"; Flags: uninsdeletekey; Tasks: openfiles
Root: HKA; Subkey: "Software\Classes\OpenGLGrapher.graph\DefaultIcon"; ValueType: string; ValueName: ""; ValueData: "{app}\OpenGLGrapher.exe,0"; Tasks: openfiles
Root: HKA; Subkey: "Software\Classes\OpenGLGrapher.graph\shell\open\command"; ValueType: string; ValueName: ""; ValueData: """{app}\OpenGLGrapher.exe"" ""%1"""; Tasks: openfiles

[Icons]
Name: "{autoprograms}\{#Name}"; Filename: "{app}\OpenGLGrapher.exe"
Name: "{autodesktop}\{#Name}"; Filename: "{app}\OpenGLGrapher.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\OpenGLGrapher.exe"; Description: "{cm:LaunchProgram,{#Name}}"; Flags: nowait postinstall skipifsilent
