# Builds SolverStudio.exe (native launcher) and copies it to the Desktop.
#   powershell -ExecutionPolicy Bypass -File packaging\build_launcher.ps1
$ErrorActionPreference = "Stop"
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$home_ = Split-Path -Parent $here
$csc = "C:\Windows\Microsoft.NET\Framework64\v4.0.30319\csc.exe"
$src = Join-Path $here "launcher_build.cs"
(Get-Content (Join-Path $here "launcher.cs") -Raw).Replace("__SOLVERSTUDIO_HOME__", $home_) | Set-Content $src -Encoding UTF8
$out = Join-Path $here "SolverStudio.exe"
$ico = Join-Path $home_ "impactstudio\gui\impactstudio.ico"
$args_ = @("/nologo", "/target:winexe", "/optimize+", "/platform:x64", "/out:$out",
           "/r:System.Windows.Forms.dll", "/r:System.Management.dll", "/r:System.Core.dll")
if (Test-Path $ico) { $args_ += "/win32icon:$ico" }
& $csc @args_ $src
if ($LASTEXITCODE -ne 0) { throw "csc failed" }
Remove-Item $src
$desk = [Environment]::GetFolderPath("Desktop")
Copy-Item $out (Join-Path $desk "SolverStudio.exe") -Force
"built $out -> $(Join-Path $desk 'SolverStudio.exe') ($([int]((Get-Item $out).Length / 1KB)) KB), home $home_"
