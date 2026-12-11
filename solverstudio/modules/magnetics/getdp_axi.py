"""GetDP: axisymmetric magnetostatics (vector potential A_phi) - runs INSIDE WSL with python3 (calls getdp).
    python3 getdp_axi.py job.json out.json      (cwd contains mesh.msh; x = r, y = z, metres)
"""
import json
import math
import subprocess
import sys

job = json.load(open(sys.argv[1]))
r1, r2, h, NI = job["r1"], job["r2"], job["h"], job["NI"]
J = NI / ((r2 - r1) * h)
has_core = job.get("core_r", 0) > 0 and job.get("core_h", 0) > 0
zp = job["z_probe"]
eps = 1e-6 * max(r2, h)        # just off the axis (the field is evaluated inside the first element)
PRO = f"""
Group {{
  Coil = Region[2]; Air = Region[3]; {'Core = Region[1];' if has_core else 'Core = Region[{}];'}
  Outer = Region[10]; Axis = Region[11];
  Vol_Mag = Region[{{Air, Coil, Core}}];
}}
Function {{
  mu0 = 4.e-7 * Pi;
  nu[Region[{{Air, Coil}}]] = 1. / mu0;
  {'nu[Core] = 1. / (' + repr(float(job.get('mu_r', 1.0))) + ' * mu0);' if has_core else ''}
  js[Coil] = Vector[0, 0, {J!r}];
}}
Jacobian {{ {{ Name Vol; Case {{ {{ Region All; Jacobian VolAxiSqu; }} }} }} }}
Integration {{ {{ Name I1; Case {{ {{ Type Gauss; Case {{ {{ GeoElement Triangle; NumberOfPoints 7; }} }} }} }} }} }}
Constraint {{ {{ Name a; Case {{ {{ Region Outer; Value 0.; }} {{ Region Axis; Value 0.; }} }} }} }}
FunctionSpace {{
  {{ Name Hcurl_a; Type Form1P;
    BasisFunction {{
      {{ Name se; NameOfCoef ae; Function BF_PerpendicularEdge; Support Vol_Mag; Entity NodesOf[All]; }}
    }}
    Constraint {{
      {{ NameOfCoef ae; EntityType NodesOf; NameOfConstraint a; }}
    }}
  }}
}}
Formulation {{
  {{ Name MagSta_a; Type FemEquation;
    Quantity {{ {{ Name a; Type Local; NameOfSpace Hcurl_a; }} }}
    Equation {{
      Galerkin {{ [ nu[] * Dof{{d a}}, {{d a}} ]; In Vol_Mag; Jacobian Vol; Integration I1; }}
      Galerkin {{ [ -js[], {{a}} ]; In Coil; Jacobian Vol; Integration I1; }}
    }}
  }}
}}
Resolution {{ {{ Name MagSta; System {{ {{ Name A; NameOfFormulation MagSta_a; }} }}
  Operation {{ Generate[A]; Solve[A]; SaveSolution[A]; }} }} }}
PostProcessing {{
  {{ Name pp; NameOfFormulation MagSta_a;
    Quantity {{
      {{ Name b; Value {{ Term {{ [ {{d a}} ]; In Vol_Mag; Jacobian Vol; }} }} }}
      {{ Name W; Value {{ Integral {{ [ 0.5 * nu[] * SquNorm[{{d a}}] ]; In Vol_Mag; Jacobian Vol; Integration I1; }} }} }}
    }}
  }}
}}
PostOperation {{
  {{ Name out; NameOfPostProcessing pp;
    Operation {{
      Print[ b, OnPoint {{{eps}, 0, 0}}, Format Table, File "b0.txt" ];
      Print[ b, OnPoint {{{eps}, {zp!r}, 0}}, Format Table, File "bz.txt" ];
      Print[ W[Vol_Mag], OnGlobal, Format Table, File "W.txt" ];
    }}
  }}
}}
"""
open("coil.pro", "w").write(PRO)
p = subprocess.run(["getdp", "coil.pro", "-msh", "mesh.msh", "-solve", "MagSta", "-pos", "out", "-v", "2"],
                   capture_output=True, text=True)
if p.returncode != 0:
    sys.stderr.write(p.stdout[-3000:] + p.stderr[-3000:])
    raise SystemExit(p.returncode)


def last_numbers(path):
    return [float(x) for x in open(path).read().split()]


b0 = last_numbers("b0.txt")[-3:]
bz = last_numbers("bz.txt")[-3:]
W = last_numbers("W.txt")[-1]
# GetDP's axisymmetric integrals are per radian: energy of the full device = 2 pi x the integral
# (checked against the FEniCSx energy, which integrates 2 pi r explicitly)
json.dump({"B0": abs(b0[1]), "Bz": abs(bz[1]), "W": 2 * math.pi * W, "W_raw": W, "b0_vec": b0, "bz_vec": bz},
          open(sys.argv[2], "w"))
print("done", b0, bz, W)
