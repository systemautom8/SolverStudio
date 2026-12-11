"""Flow benchmark F4: lid-driven square cavity, Re = 100, on the flow solver SolverStudio now uses (OpenFOAM v2412).

Why this case: it is convection + recirculation with no inlet, the kind of flow where OpenFOAM 13 was found to be
wrong on this PC (2026-12-06: centreline velocity up to 0.055 off Ghia's table, u_min +7 %, same grid and settings).
v2412 on the identical grid and settings (measured 2026-12-07): max difference 0.0048, u_min within 0.2 %.

L = 0.1 m, lid speed 1 m/s, nu = 1e-3 m^2/s -> Re = 100. 128 x 128 uniform cells, central differencing, SIMPLEC.
References: Ghia, Ghia & Shin, J. Comput. Phys. 48 (1982) Table I (u on the vertical centreline, 129 x 129 grid);
Botella & Peyret, Computers & Fluids 27 (1998): spectral minimum u = -0.2140424.
Checks: |u - Ghia| < 0.01 at the 15 interior table points; u_min within 1 % of Botella & Peyret.
"""
import os
import re
import subprocess
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from flowstudio import foam  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "flow_cavity")
GHIA = [(0.9766, 0.84123), (0.9688, 0.78871), (0.9609, 0.73722), (0.9531, 0.68717), (0.8516, 0.23151),
        (0.7344, 0.00332), (0.6172, -0.13641), (0.5000, -0.20581), (0.4531, -0.21090), (0.2813, -0.15662),
        (0.1719, -0.10150), (0.1016, -0.06434), (0.0703, -0.04775), (0.0625, -0.04192), (0.0547, -0.03717)]
U_MIN_BP = -0.2140424
N = 128

SCRIPT = r"""#!/bin/bash
export CONDA_PREFIX="__ENV__"; export PATH="$CONDA_PREFIX/bin:/usr/bin:/bin"
source "$CONDA_PREFIX/etc/conda/activate.d/openfoam_activate.sh"
T="$HOME/.flowstudio/runs/bench_cavity"; rm -rf "$T"; mkdir -p "$T/system" "$T/constant" "$T/0"; cd "$T" || exit 3
H() { printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"; }
{ H dictionary blockMeshDict; cat <<'EOF'
convertToMeters 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (__N__ __N__ 1) simpleGrading (1 1 1) );
boundary
(
    movingWall   { type wall;  faces ( (3 7 6 2) ); }
    fixedWalls   { type wall;  faces ( (0 4 7 3) (2 6 5 1) (1 5 4 0) ); }
    frontAndBack { type empty; faces ( (0 3 2 1) (4 5 6 7) ); }
);
EOF
} > system/blockMeshDict
{ H dictionary controlDict; cat <<'EOF'
application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 6000; deltaT 1;
writeControl timeStep; writeInterval 6000; purgeWrite 1; writeFormat ascii; writePrecision 10; timeFormat general;
runTimeModifiable false;
EOF
} > system/controlDict
{ H dictionary fvSchemes; cat <<'EOF'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
} > system/fvSchemes
{ H dictionary fvSolution; cat <<'EOF'
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-10; relTol 0.01; }
    U { solver smoothSolver; smoother GaussSeidel; tolerance 1e-11; relTol 0.1; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; pRefCell 0; pRefValue 0; residualControl { p 1e-9; U 1e-10; } }
relaxationFactors { equations { U 0.9; } }
EOF
} > system/fvSolution
{ H dictionary transportProperties; echo 'transportModel Newtonian; nu 0.001;'; } > constant/transportProperties
{ H dictionary turbulenceProperties; echo 'simulationType laminar;'; } > constant/turbulenceProperties
{ H volVectorField U; cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    movingWall   { type fixedValue; value uniform (1 0 0); }
    fixedWalls   { type noSlip; }
    frontAndBack { type empty; }
}
EOF
} > 0/U
{ H volScalarField p; cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    movingWall   { type zeroGradient; }
    fixedWalls   { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
} > 0/p
blockMesh > log.bm 2>&1 || { echo "##FAILED blockMesh"; tail -5 log.bm; exit 4; }
simpleFoam > log.run 2>&1 || { echo "##FAILED simpleFoam"; tail -15 log.run; exit 5; }
grep -E "^Build|SIMPLE solution converged" log.run
t=$(ls -d [0-9]* | sort -g | tail -1)
cp "$t/U" "__W__/U" && cp log.run "__W__/log.run" && echo "##DONE $t"
"""


def centre_u(path, n):
    raw = open(path, "rb").read()
    i = raw.index(b"internalField")
    m = re.search(rb"nonuniform List<vector>\s*(\d+)\s*\(", raw[i:])
    cnt = int(m.group(1))
    a = np.array(re.findall(rb"\(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\)", raw[i + m.end():])[:cnt], float)
    assert cnt == n * n and len(a) == cnt, (cnt, len(a))
    u = a[:, 0].reshape(n, n)                               # [row along y, column along x]
    return (np.arange(n) + 0.5) / n, 0.5 * (u[:, n // 2 - 1] + u[:, n // 2])


def main():
    inst = foam.find_install()
    env = foam.esi_env(inst)
    if not env:
        print("OpenFOAM v2412 is not installed (conda create -n of2412 -c conda-forge openfoam=2412) - cannot run")
        print("SOME FAIL")
        return 1
    os.makedirs(OUT, exist_ok=True)
    for f in ("U", "log.run"):
        if os.path.exists(os.path.join(OUT, f)):
            os.remove(os.path.join(OUT, f))
    sh = os.path.join(OUT, "run.sh")
    with open(sh, "w", encoding="ascii", newline="\n") as fh:
        fh.write(SCRIPT.replace("__ENV__", env).replace("__N__", str(N)).replace("__W__", foam.wsl_path(OUT)))
    r = subprocess.run(["wsl.exe", "-d", inst["distro"], "--exec", "bash", foam.wsl_path(sh)], capture_output=True,
                       text=True, errors="replace", timeout=3000, creationflags=foam.NOWIN)
    print(r.stdout.strip())
    if "##DONE" not in r.stdout:
        print(r.stderr[-800:])
        print("SOME FAIL")
        return 1
    converged = "SIMPLE solution converged" in r.stdout
    y, uc = centre_u(os.path.join(OUT, "U"), N)
    worst = max(abs(float(np.interp(yy, y, uc)) - uu) for yy, uu in GHIA)
    # minimum of the parabola through the three lowest cell values (cell centres straddle the true minimum)
    k = int(np.argmin(uc))
    c = np.polyfit(y[k - 1:k + 2], uc[k - 1:k + 2], 2)
    umin = float(np.polyval(c, -c[1] / (2 * c[0])))
    e = (umin - U_MIN_BP) / U_MIN_BP * 100
    ok = converged and worst < 0.01 and abs(e) < 1.0
    print(f"F4 cavity Re 100, {N} x {N}: max |u - Ghia| over {len(GHIA)} points {worst:.4f} (limit 0.01); "
          f"u_min {umin:.5f} (Botella & Peyret {U_MIN_BP:.5f}, {e:+.2f} %); converged {converged}  "
          f"{'PASS' if ok else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
