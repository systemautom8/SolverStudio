# Packs the all-in-one program file for a GitHub release:
#   SolverStudio-AllInOne.zip  - the program file, the third-party notices and a short read-me (stored, not compressed
#                                again: the program file is compressed inside already)
#   SHA256SUMS.txt             - checksums of the ZIP and of the program file
#
#   powershell -ExecutionPolicy Bypass -File packaging\release_zip.ps1 -Exe <SolverStudio-AllInOne.exe> -OutDir <folder>
param([Parameter(Mandatory = $true)][string]$Exe, [Parameter(Mandatory = $true)][string]$OutDir)
$ErrorActionPreference = "Stop"
$repo = Split-Path -Parent $PSScriptRoot
$seven = "C:\Program Files\7-Zip\7z.exe"
if (-not (Test-Path $seven)) { throw "7-Zip is needed (C:\Program Files\7-Zip\7z.exe)" }
$Exe = (Resolve-Path $Exe).Path
if ((Split-Path -Leaf $Exe) -ne "SolverStudio-AllInOne.exe") { throw "expected SolverStudio-AllInOne.exe, got $Exe" }
New-Item -ItemType Directory -Force $OutDir | Out-Null
$OutDir = (Resolve-Path $OutDir).Path
$work = Join-Path $OutDir "_zip"
if (Test-Path $work) { Remove-Item $work -Recurse -Force }
New-Item -ItemType Directory -Force $work | Out-Null

# the notices, written from each package's own metadata as the build writes them
& "$repo\.venv\Scripts\python.exe" "$repo\packaging\third_party_notices.py" "$work\THIRD_PARTY_NOTICES.md"
if ($LASTEXITCODE -ne 0) { throw "third-party notices could not be written" }
@"
SolverStudio - all-in-one program for Windows 10 / 11 (64-bit)

1. Double-click SolverStudio-AllInOne.exe. Nothing else to install: it carries its own Python, every
   package and the Windows solvers (SU2, OpenRadioss / OpenCourant, Elmer, DualSPHysics, scikit-fem, Kratos, Gmsh and
   SolverStudio's own solvers).
2. Windows SmartScreen may say "Windows protected your PC" (the file is not code-signed):
   click More info -> Run anyway.
3. The first start unpacks the program to %LOCALAPPDATA%\SolverStudio\pkg\ (a few minutes, about 5 GB of
   disk); later starts are instant. Then File > New Study.

More solvers (CalculiX, FEniCSx, OpenFOAM, BattMo, ...): in the program, Help > Install the Windows solver
pack (no administrator rights).
Source, documentation and every benchmark: https://github.com/systemautom8/SolverStudio
SolverStudio is free software under the GNU General Public License, version 3 or (at your option) any later
version (GPL-3.0-or-later), with NO WARRANTY: see LICENSE (in this ZIP). Source code: the address above.
Third-party software and licences: THIRD_PARTY_NOTICES.md (in this ZIP).
"@ | Set-Content -Encoding ascii "$work\README.txt"

$zip = Join-Path $OutDir "SolverStudio-AllInOne.zip"
if (Test-Path $zip) { Remove-Item $zip -Force }
Copy-Item "$repo\LICENSE" "$work\LICENSE"
& $seven a -tzip -mx=0 -bso0 -bsp0 $zip $Exe "$work\THIRD_PARTY_NOTICES.md" "$work\README.txt" "$work\LICENSE" | Out-Null
if ($LASTEXITCODE -ne 0) { throw "7-Zip failed ($LASTEXITCODE)" }
# check: the archive tests clean and holds exactly the four files, the program file at its full size
& $seven t -bso0 -bsp0 $zip | Out-Null
if ($LASTEXITCODE -ne 0) { throw "the ZIP does not test clean ($LASTEXITCODE)" }
$list = & $seven l -slt $zip
$names = @($list | Where-Object { $_ -match '^Path = ' } | ForEach-Object { $_.Substring(7) }) | Where-Object { $_ -ne $zip }
$sizes = @($list | Where-Object { $_ -match '^Size = ' } | ForEach-Object { [int64]$_.Substring(7) })
$want = @("SolverStudio-AllInOne.exe", "THIRD_PARTY_NOTICES.md", "README.txt", "LICENSE")
if (@(Compare-Object ($names | Sort-Object) ($want | Sort-Object)).Count -ne 0) { throw "unexpected ZIP contents: $($names -join ', ')" }
$exeSize = (Get-Item $Exe).Length
if (-not ($sizes -contains $exeSize)) { throw "the program file in the ZIP does not have its full size ($exeSize bytes)" }

$lines = foreach ($f in $zip, $Exe) { "{0}  {1}" -f (Get-FileHash -Algorithm SHA256 $f).Hash.ToLower(), (Split-Path -Leaf $f) }
$lines | Set-Content -Encoding ascii (Join-Path $OutDir "SHA256SUMS.txt")
Copy-Item "$work\THIRD_PARTY_NOTICES.md" (Join-Path $OutDir "THIRD_PARTY_NOTICES.md") -Force
Remove-Item $work -Recurse -Force
Write-Host ("{0}  ({1:N0} MB: {2})" -f $zip, ((Get-Item $zip).Length / 1MB), ($names -join ", "))
$lines | ForEach-Object { Write-Host $_ }
