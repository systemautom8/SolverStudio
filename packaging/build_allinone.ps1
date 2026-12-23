# Builds SolverStudio-AllInOne.exe: one file with the program, its own Python (every package) and the solvers that
# run natively on Windows (SU2, OpenRadioss / OpenCourant; Kratos, scikit-fem, Gmsh, VTK ... are Python packages).
# What it cannot contain: the Linux solvers that run under WSL (OpenFOAM, CalculiX, FEniCSx, LIGGGHTS, Yade,
# DualSPHysics, PySPH, Meep ...) - a Windows program file is limited to 4 GB. Those ship as a second file, the
# solver pack (packaging\build_solverpack.sh -> SolverStudio-SolverPack.tar.xz), which the program imports into WSL
# when it lies next to the .exe (Help > Install the solver pack).
#
#   powershell -ExecutionPolicy Bypass -File packaging\build_allinone.ps1 [-Out <path>] [-Keep]
param([string]$Out = "$env:USERPROFILE\Desktop\SolverStudio-AllInOne.exe", [switch]$Keep)
$ErrorActionPreference = "Stop"
$repo = Split-Path -Parent $PSScriptRoot
$stage = Join-Path $repo "packaging\_stage"
$zip = Join-Path $repo "packaging\_payload.zip"
$stub = Join-Path $repo "packaging\_allinone_stub.exe"
$seven = "C:\Program Files\7-Zip\7z.exe"
if (-not (Test-Path $seven)) { throw "7-Zip is needed to build (C:\Program Files\7-Zip\7z.exe)" }
$cfg = Get-Content (Join-Path $repo ".venv\pyvenv.cfg") | Where-Object { $_ -match '^home\s*=' }
$pyhome = ($cfg -split '=', 2)[1].Trim()
if (-not (Test-Path (Join-Path $pyhome "python.exe"))) { throw "base Python not found: $pyhome" }
$su2 = Join-Path $env:USERPROFILE "SU2"
$oc = Join-Path $env:USERPROFILE "OpenCourant\OpenCourant"

Write-Host "staging in $stage"
if (Test-Path $stage) { Remove-Item $stage -Recurse -Force }
New-Item -ItemType Directory -Force $stage | Out-Null
function Copy-Tree($src, $dst, $xd, $xf) {
    $a = @($src, $dst, "/E", "/NFL", "/NDL", "/NJH", "/NJS", "/NP", "/MT:8", "/R:1", "/W:1")
    if ($xd) { $a += "/XD"; $a += $xd }
    if ($xf) { $a += "/XF"; $a += $xf }
    & robocopy @a | Out-Null
    if ($LASTEXITCODE -ge 8) { throw "copy failed: $src -> $dst (robocopy $LASTEXITCODE)" }
}
# 1. Python itself (without its own site-packages, tests and documentation)
Copy-Tree $pyhome "$stage\python" @("__pycache__", "site-packages", "test", "tests", "Doc", "idlelib", "turtledemo", "Scripts") @("*.pyc")
# 2. every package of the program's environment
# (left out: pip, debugpy, and the PyMuPDF family - AGPL, only a development tool, nothing in the program imports it)
Copy-Tree "$repo\.venv\Lib\site-packages" "$stage\python\Lib\site-packages" @("__pycache__", "pip", "debugpy", "fitz", "pymupdf*") @("*.pyc")
# 3. the program
New-Item -ItemType Directory -Force "$stage\app" | Out-Null
foreach ($p in "solverstudio", "flowstudio", "impactstudio") { Copy-Tree "$repo\$p" "$stage\app\$p" @("__pycache__") @("*.pyc") }
Copy-Item "$repo\README.md" "$stage\app\README.md"
Copy-Item "$repo\LICENSE" "$stage\app\LICENSE"                 # SolverStudio: GPL-3.0-or-later
# third-party licences: the notices (from each package's own metadata, packaging\third_party_notices.py) and the
# licence texts of the solvers (SU2 LGPL-2.1, OpenCourant AGPL-3.0 + its COPYRIGHT; Elmer keeps its own license_texts)
& "$repo\.venv\Scripts\python.exe" "$repo\packaging\third_party_notices.py" "$stage\app\THIRD_PARTY_NOTICES.md"
if ($LASTEXITCODE -ne 0) { throw "third-party notices could not be written" }
Copy-Tree "$repo\packaging\licenses" "$stage\app\licenses" @() @()
# 4. Windows-native solvers
if (Test-Path $su2) { Copy-Tree $su2 "$stage\solvers\SU2" @() @("*.zip", "*.tar.gz") }
if (Test-Path "$oc\exec\starter_win64.exe") { Copy-Tree $oc "$stage\solvers\OpenCourant" @() @() }
# Elmer (official CSC Windows build, no GUI / no MPI); its Fortran compiler for user functions is not needed
$elmer = Get-ChildItem "$env:USERPROFILE\ElmerFEM" -Directory -ErrorAction SilentlyContinue | Where-Object { Test-Path "$($_.FullName)\bin\ElmerSolver.exe" } | Select-Object -First 1
if ($elmer) { Copy-Tree $elmer.FullName "$stage\solvers\Elmer" @("stripped_gfortran") @() }
else { throw "Elmer not found under $env:USERPROFILE\ElmerFEM" }

# DualSPHysics (unofficial build, packaging/build_dualsphysics.py): the 3-D free-surface study's GPU / CPU solver
$dsph = Join-Path $env:LOCALAPPDATA "SolverStudio\build\dualsphysics_out\bin"
if (-not (Test-Path (Join-Path $dsph "DualSPHysics6.0CPU_win64.exe"))) { throw "DualSPHysics not built: run packaging\build_dualsphysics.py" }
Copy-Tree $dsph "$stage\solvers\DualSPHysics" @() @()

# the ENDF/B-VIII.0 subset (public domain) for the radiation study: the solver pack's installer copies it from here
$nuc = Join-Path $env:LOCALAPPDATA "SolverStudio\native\nucdata\endfb-viii.0-hdf5"
if (-not (Test-Path (Join-Path $nuc "cross_sections.xml"))) { throw "ENDF subset not found: $nuc" }
Copy-Tree $nuc "$stage\solvers\nucdata\endfb-viii.0-hdf5" @() @()

# paths must stay short enough for Windows after unpacking under %LOCALAPPDATA%\SolverStudio\pkg\<id>\
$long = Get-ChildItem $stage -Recurse -File | Where-Object { ($_.FullName.Length - $stage.Length) -gt 190 } | Select-Object -First 3
if ($long) { throw "path too long for unpacking: $($long[0].FullName.Substring($stage.Length))" }
$size = (Get-ChildItem $stage -Recurse -File | Measure-Object Length -Sum).Sum
Write-Host ("staged {0:N0} MB in {1:N0} files" -f ($size / 1MB), (Get-ChildItem $stage -Recurse -File).Count)

# smoke test of the staged copy with ITS OWN Python, before packing
$env:SOLVERSTUDIO_BUNDLE = $stage; $env:PYTHONNOUSERSITE = "1"; $env:PYTHONPATH = "$stage\app"
$chk = & "$stage\python\python.exe" -c "import sys, solverstudio, flowstudio, impactstudio, PySide6, vtk, gmsh, skfem, KratosMultiphysics, pyvista, scipy; from solverstudio.modules.cfd import su2; from impactstudio import solver; from solverstudio.modules.structural.run_elmer import find_elmer; print('OK', sys.prefix, su2.find_su2(), solver.find_install(), find_elmer())" 2>&1
Remove-Item Env:SOLVERSTUDIO_BUNDLE, Env:PYTHONNOUSERSITE, Env:PYTHONPATH
Write-Host "staged copy: $chk"
if ("$chk" -notmatch "^OK " -or "$chk" -notmatch [regex]::Escape($stage)) { throw "the staged copy does not run on its own: $chk" }

Write-Host "compressing..."
if (Test-Path $zip) { Remove-Item $zip -Force }
Push-Location $stage
& $seven a -tzip -mm=Deflate -mx=5 -mmt=on -bso0 -bsp0 $zip * | Out-Null
Pop-Location
if ($LASTEXITCODE -ne 0) { throw "7-Zip failed ($LASTEXITCODE)" }
$zlen = (Get-Item $zip).Length
Write-Host ("payload {0:N0} MB" -f ($zlen / 1MB))
if ($zlen -gt 3900MB) { throw "payload too large for a single .exe (4 GB limit of Windows program files)" }

$csc = Get-ChildItem "C:\Windows\Microsoft.NET\Framework64\v4*\csc.exe" | Select-Object -Last 1
& $csc.FullName /nologo /target:winexe /optimize+ /out:$stub /r:System.Windows.Forms.dll /r:System.Drawing.dll `
    /r:System.IO.Compression.dll /r:System.IO.Compression.FileSystem.dll "$PSScriptRoot\allinone.cs"
if ($LASTEXITCODE -ne 0) { throw "csc failed" }

$id = (Get-Date -Format "yyyyMMddHHmm").PadRight(16)
$tmp = "$Out.building"
Copy-Item $stub $tmp -Force
$o = [IO.File]::Open($tmp, "Append", "Write")
$i = [IO.File]::OpenRead($zip)
$i.CopyTo($o, 4MB)
$i.Close()
$tr = New-Object byte[] 32
[Text.Encoding]::ASCII.GetBytes($id).CopyTo($tr, 0)
[BitConverter]::GetBytes([int64]$zlen).CopyTo($tr, 16)
[Text.Encoding]::ASCII.GetBytes("SSPAYLD1").CopyTo($tr, 24)
$o.Write($tr, 0, 32)
$o.Close()
if (Test-Path $Out) { Remove-Item $Out -Force }
Move-Item $tmp $Out
Remove-Item $zip, $stub -Force
if (-not $Keep) { Remove-Item $stage -Recurse -Force }
Write-Host ("built {0}  ({1:N0} MB, build id {2})" -f $Out, ((Get-Item $Out).Length / 1MB), $id.Trim())
