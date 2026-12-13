"""DEM benchmark D1: Hertz head-on impact of two equal spheres, on the two engines the program runs
(solverstudio/modules/dem/run_dem.engines(): LAMMPS + Kratos DEM from the Windows solver pack, else LIGGGHTS + Yade in
WSL; `python tests/bench_dem.py LIGGGHTS,Yade` picks the engines by name).

(The sphere-on-wall version is not used: Yade's wall contact uses an effective radius R/2, i.e. it
behaves like sphere-sphere, so it differs from Hertz-on-a-plane by design - contact time +14.5 %,
force -13 % - while LIGGGHTS matches Hertz-on-a-plane. Noted in README.)

Spheres R = 5 mm, rho = 2500 kg/m^3, E = 1e7 Pa (soft, as usual in DEM), nu = 0.3; sphere B hits
sphere A (at rest) at 1 m/s, no gravity, no friction.
Hertz:  1/E* = 2 (1 - nu^2) / E,  R* = R/2,  m* = m/2
        contact time  t_c = 2.868 (m*^2 / (R* E*^2 v))^(1/5)
        max force     F_max = (4/3) E* R*^(1/2) d_max^(3/2),  d_max = (15 m* v^2 / (16 E* R*^(1/2)))^(2/5)
Momentum + restitution: v_A = (1 + e)/2 v, v_B = (1 - e)/2 v.
Case a: e = 1 (no damping): v_A = 1, v_B = 0.   Case b: e = 0.5: v_A = 0.75, v_B = 0.25.
Checks: contact time and max force within 2 % (e = 1), final velocities within 1 % of v (both).
"""
import math
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import json  # noqa: E402

import numpy as np  # noqa: E402

from solverstudio.core import native, wsl  # noqa: E402
from solverstudio.modules.dem import run_dem  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "dem")
R, RHO, E, NU, V = 0.005, 2500.0, 1.0e7, 0.3, 1.0
M = RHO * 4 / 3 * math.pi * R ** 3 / 2          # m* = m/2
RS = R / 2                                       # R* = R/2
ES = E / (2 * (1 - NU ** 2))
TC = 2.868 * (M ** 2 / (RS * ES ** 2 * V)) ** 0.2
DMAX = (15 * M * V ** 2 / (16 * ES * math.sqrt(RS))) ** 0.4
FMAX = 4 / 3 * ES * math.sqrt(RS) * DMAX ** 1.5
DT = TC / 2000
TEND = 3 * TC

LIGGGHTS = """atom_style granular
atom_modify map array
boundary f f f
newton off
communicate single vel yes
units si
region dom block -0.02 0.02 -0.02 0.02 -0.001 0.04 units box
create_box 1 dom
neighbor 0.001 bin
neigh_modify delay 0
fix m1 all property/global youngsModulus peratomtype {E}
fix m2 all property/global poissonsRatio peratomtype {NU}
fix m3 all property/global coefficientRestitution peratomtypepair 1 {e}
fix m4 all property/global coefficientFriction peratomtypepair 1 0.0
pair_style gran model hertz tangential history
pair_coeff * *
timestep {dt}
create_atoms 1 single 0 0 0.01 units box
create_atoms 1 single 0 0 {z0} units box
set atom * diameter {d} density {rho}
set atom 2 vz {vz}
fix integr all nve/sphere
variable t equal time
variable va equal vz[1]
variable vb equal vz[2]
variable fa equal fz[1]
fix out all print 10 "${{t}} ${{va}} ${{vb}} ${{fa}}" file trace.txt screen no title none
run {steps}
"""

YADE = """
from yade import O, utils
from yade.wrapper import *
mat = O.materials.append(FrictMat(young={E}, poisson={NU}, density={rho}, frictionAngle=0.0))
a = O.bodies.append(utils.sphere((0, 0, 0.01), {r}, material=mat))
s = O.bodies.append(utils.sphere((0, 0, {z0}), {r}, material=mat))
O.bodies[s].state.vel = (0, 0, {vz})
O.engines = [ForceResetter(),
             InsertionSortCollider([Bo1_Sphere_Aabb()]),
             InteractionLoop([Ig2_Sphere_Sphere_ScGeom()],
                             [Ip2_FrictMat_FrictMat_MindlinPhys(en={e}, es={e})],
                             [Law2_ScGeom_MindlinPhys_Mindlin()]),
             NewtonIntegrator(damping=0.0, gravity=(0, 0, 0))]
O.dt = {dt}
f = open("trace.txt", "w")
for i in range({steps}):
    O.step()
    if i % 10 == 0:
        f.write("%.12e %.12e %.12e %.12e\\n" % (O.time, O.bodies[a].state.vel[2], O.bodies[s].state.vel[2],
                                                  O.forces.f(a)[2]))
f.close()
"""


# LAMMPS (Windows solver pack): the program's own contact law (run_dem.LAMMPS) - pair granular hertz/material, Mindlin
# tangential (no friction here), damping coeff_restitution
LAMMPS = """units si
atom_style sphere
atom_modify map array
boundary f f f
newton off
comm_modify vel yes
region dom block -0.02 0.02 -0.02 0.02 -0.001 0.04 units box
create_box 1 dom
neighbor 0.001 bin
neigh_modify delay 0
pair_style granular
pair_coeff * * hertz/material {E} {e} {NU} tangential mindlin NULL 1.0 0.0 damping coeff_restitution
timestep {dt}
create_atoms 1 single 0 0 0.01 units box
create_atoms 1 single 0 0 {z0} units box
set atom * diameter {d}
set atom * density {rho}
set atom 2 vz {vz}
fix integr all nve/sphere
variable t equal time
variable va equal vz[1]
variable vb equal vz[2]
variable fa equal fz[1]
fix out all print 10 "${{t}} ${{va}} ${{vb}} ${{fa}}" file trace.txt screen no title none
run {steps}
"""


def analyse(path):
    rows = [[float(x) for x in l.split()] for l in open(path) if len(l.split()) == 4]
    t = [r[0] for r in rows]
    f = [abs(r[3]) for r in rows]
    on = [ti for ti, fi in zip(t, f) if fi > 1e-9 * FMAX]
    tc = (max(on) - min(on)) if on else 0.0
    return tc, max(f), rows[-1][1], rows[-1][2]


def run(engine, e, tag):
    d = os.path.join(OUT, f"{run_dem.FOLDER.get(engine, engine)}_{tag}")
    os.makedirs(d, exist_ok=True)
    z0 = 0.01 + 2 * R + 0.2 * R  # sphere B starts just above sphere A
    steps = int(TEND / DT)
    if engine == "LAMMPS":
        open(os.path.join(d, "in.impact"), "w").write(LAMMPS.format(E=E, NU=NU, e=e, dt=DT, z0=z0, d=2 * R, rho=RHO,
                                                                   vz=-V, steps=steps))
        r = native.run([run_dem.lammps_exe(), "-in", "in.impact", "-log", "log.txt", "-screen", "none", "-nocite"],
                       cwd=d, timeout=1800)
        if r.returncode != 0:
            raise RuntimeError("LAMMPS failed: " + open(os.path.join(d, "log.txt"), errors="replace").read()[-1500:])
        return analyse(os.path.join(d, "trace.txt"))
    if engine == "Kratos DEM":
        # the program's own Kratos runner (modules/dem/kratos_dem.py) with two particles, no walls, no gravity
        np.save(os.path.join(d, "pos0.npy"), np.array([[0.0, 0.0, 0.01], [0.0, 0.0, z0]]))
        np.save(os.path.join(d, "rad.npy"), np.array([R, R]))
        np.save(os.path.join(d, "box.npy"), np.array([-0.02, -0.02, -0.001, 0.02, 0.02, 0.04]))
        open(os.path.join(d, "walls.stl"), "w").write("solid walls\nendsolid walls\n")
        job = {"E": E, "nu": NU, "rho": RHO, "e": e, "mu": 0.0, "ew": e, "muw": 0.0, "dt": DT, "g": [0.0, 0.0, 0.0],
               "every": steps, "steps": steps, "threads": 1, "vel0": [[0, 0, 0], [0, 0, -V]], "trace_every": 10}
        json.dump(job, open(os.path.join(d, "job.json"), "w"))
        script = os.path.join(os.path.dirname(os.path.abspath(run_dem.__file__)), "kratos_dem.py")
        r = native.run_python(script, ["job.json"], cwd=d, timeout=3600)
        open(os.path.join(d, "log.txt"), "w", errors="replace").write(r.stdout + r.stderr)
        if r.returncode != 0:
            raise RuntimeError("Kratos DEM failed: " + (r.stdout + r.stderr)[-1500:])
        return analyse(os.path.join(d, "trace.txt"))
    distro = wsl.distro_for("liggghts")
    if engine == "LIGGGHTS":
        open(os.path.join(d, "in.impact"), "w").write(LIGGGHTS.format(E=E, NU=NU, e=e, dt=DT, z0=z0, d=2 * R, rho=RHO,
                                                                     vz=-V, steps=steps))
        cmd = f"cd '{wsl.path(d)}' && liggghts -in in.impact > log.txt 2>&1; echo rc=$?"
    else:
        open(os.path.join(d, "impact.py"), "w").write(YADE.format(E=E, NU=NU, e=e, dt=DT, z0=z0, r=R, rho=RHO,
                                                                 vz=-V, steps=steps))
        cmd = f"cd '{wsl.path(d)}' && yade -n -x impact.py > log.txt 2>&1; echo rc=$?"
    r = wsl.run(distro, cmd, timeout=1800)
    if "rc=0" not in r.stdout:
        raise RuntimeError(f"{engine} failed: " + open(os.path.join(d, "log.txt"), errors="replace").read()[-1500:])
    return analyse(os.path.join(d, "trace.txt"))


def main():
    ok = True
    engines = sys.argv[1].split(",") if len(sys.argv) > 1 else run_dem.engines()
    print(f"engines: {', '.join(engines)} ({run_dem.engines_text(engines)})")
    if len(engines) < 2:
        print("FAIL: two DEM engines are needed for the cross-check")
        return 1
    print(f"theory: contact time {TC * 1e3:.5f} ms, max force {FMAX:.5f} N")
    for e, tag in ((1.0, "elastic"), (0.5, "e05")):
        for eng in engines:
            tc, fm, va, vb = run(eng, e, tag)
            et = (tc - TC) / TC * 100
            ef = (fm - FMAX) / FMAX * 100
            ea = (abs(va) - (1 + e) / 2 * V) / V * 100
            eb = (abs(vb) - (1 - e) / 2 * V) / V * 100
            vout = va
            ev = max(abs(ea), abs(eb))
            good = ev < 1 and (abs(et) < 2 and abs(ef) < 2 if e == 1.0 else True)
            ok &= good
            print(f"e={e:<4} {eng:10s} contact {tc * 1e3:.5f} ms ({et:+.2f} %)  Fmax {fm:.5f} N ({ef:+.2f} %)  "
                  f"v_A {abs(va):.5f} v_B {abs(vb):.5f} m/s (worst {ev:.2f} % of v)  {'PASS' if good else 'FAIL'}"
                  + ("" if e == 1.0 else "  [damped: only the exit velocities are checked - contact time and peak force"
                     " depend on each engine's damping law (vs the elastic theory above) and are NOT cross-checked]"))
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
