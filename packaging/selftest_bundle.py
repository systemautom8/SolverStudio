"""Self-test of an unpacked all-in-one package, run with the package's OWN Python and with WSL switched off
(SOLVERSTUDIO_NO_WSL=1), i.e. as on a PC that has nothing installed:

    <pkg>\\python\\python.exe packaging\\selftest_bundle.py <pkg> <scratch folder> [<Windows solver pack folder>]

Checks: nothing is imported from outside the package; the mesher runs; a static cantilever is solved by the two
Windows-native structural solvers (Kratos, scikit-fem, Elmer), agrees with beam theory and is VERIFIED; a frequency study
likewise; SU2 and OpenRadioss are found inside the package and start; the lists of solvers that the program offers
without WSL; the main window opens. Exit code 0 = all passed.

With a Windows solver pack (third argument; packaging/build_windows_pack.py) the package is tested as on a clean PC
that has the pack next to the program: no other pack is looked at (SOLVERSTUDIO_NATIVE_PACK points at it); the static
cantilever then runs on five solvers (CalculiX and FEniCSx from the pack); buckling on FEniCSx + scikit-fem, a monopole
on NEC-2 + the own wire method of moments, a wall on openEMS + the own 1-D FDTD, a coil on FEniCSx + scikit-fem - each
VERIFIED and against its exact answer; a pipe flow is meshed and solved by the pack's OpenFOAM for Windows (one
process) and matches Hagen-Poiseuille (pressure gradient, centreline velocity, mass balance); the solver table shows no
solver running in WSL."""
import os
import subprocess
import sys
import time

pkg, scratch = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
pack = os.path.abspath(sys.argv[3]) if len(sys.argv) > 3 else ""
os.environ["SOLVERSTUDIO_BUNDLE"] = pkg
os.environ["SOLVERSTUDIO_NO_WSL"] = "1"
os.environ["PYTHONNOUSERSITE"] = "1"
os.environ["SOLVERSTUDIO_NO_PACK_PROMPT"] = "1"
os.environ["PYTHONPATH"] = os.path.join(pkg, "app")
if pack:
    os.environ["SOLVERSTUDIO_NATIVE_PACK"] = pack
else:
    os.environ["SOLVERSTUDIO_NO_NATIVE"] = "1"         # the package alone: no Windows solver pack, as on a bare PC
sys.path.insert(0, os.path.join(pkg, "app"))
ok = True


def check(name, good, text=""):
    global ok
    ok &= bool(good)
    print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)


import numpy as np  # noqa: E402
import solverstudio  # noqa: E402
import PySide6  # noqa: E402
import vtk  # noqa: E402
import KratosMultiphysics  # noqa: E402,F401
import skfem  # noqa: E402
from solverstudio.core import mesher, materials, wsl  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402
from solverstudio.modules.cfd import su2  # noqa: E402
from impactstudio import solver as isolver  # noqa: E402

PKG = os.path.join(os.path.abspath(pkg), "").lower()        # with the separator: a sibling "pkg2" is not inside
inside = lambda m: os.path.abspath(m.__file__).lower().startswith(PKG)  # noqa: E731


def under(path, root):
    """path lies inside the folder root (a sibling "pkg2" of "pkg" does not - review 2026-12-24: the checks below
    compared without the separator)."""
    return bool(path) and os.path.normcase(os.path.abspath(path)).startswith(
        os.path.normcase(os.path.join(os.path.abspath(root), "")))


check("running the package's own Python", os.path.abspath(sys.executable).lower().startswith(PKG), sys.executable)
check("everything is loaded from inside the package", all(inside(m) for m in (np, solverstudio, PySide6, vtk, skfem)),
      ", ".join(os.path.relpath(os.path.dirname(m.__file__), pkg) for m in (np, solverstudio, PySide6, vtk, skfem)))
check("WSL is switched off for this test", wsl.distros() == [] and not wsl.has("ccx"))

geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
m = mesher.run_mesher(geo, "mesh2", 2.5, 0.4, os.path.join(scratch, "mesh"))
check("mesher (child process of the package's Python)", len(m.tets) > 500, m.summary())
steel = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
st = model.StructStudy(name="selftest", type="static", material=steel,
                       fixtures=[model.Fixture("fixed", [m.find_face([0, 0, 0])])],
                       loads=[model.Load("force", [m.find_face([0, 0, 100])], 100.0, [0, -1, 0])])
names = solvers.available_for(st)
from solverstudio.core import native  # noqa: E402
want = ["Kratos", "scikit-fem", "CalculiX", "FEniCSx", "Elmer"] if pack else ["Kratos", "scikit-fem", "Elmer"]
check("structural solvers offered without WSL", names == want, str(names))
if pack:
    check("the Windows solver pack is the one given (nothing else looked at)",
          os.path.normcase(native.root() or "") == os.path.normcase(pack),
          f"{native.root()}: " + ", ".join(f"{k} {v.get('version', '')}" for k, v in
                                           (native.manifest().get("components") or {}).items()))
from solverstudio.modules.structural.run_elmer import find_elmer  # noqa: E402
check("Elmer inside the package", under(find_elmer(), pkg), str(find_elmer()))
from solverstudio.modules.sph3d import dsph  # noqa: E402
from solverstudio.modules.sph3d.model import Sph3dStudy  # noqa: E402
check("DualSPHysics inside the package", under(dsph.home(), pkg), str(dsph.home()))
_t = 50.0
_parts = [{"kind": "box", "p0": [-_t, -_t, -_t], "size": [300, 300, _t], "name": "Floor"},
          {"kind": "box", "p0": [-_t, -_t, 0], "size": [_t, 300, 200], "name": "W0"},
          {"kind": "box", "p0": [200, -_t, 0], "size": [_t, 300, 200], "name": "W1"},
          {"kind": "box", "p0": [0, -_t, 0], "size": [200, _t, 200], "name": "W2"},
          {"kind": "box", "p0": [0, 200, 0], "size": [200, _t, 200], "name": "W3"},
          {"kind": "box", "p0": [0, 0, 0], "size": [200, 200, 80], "name": "Water"}]
_tess = mesher.run_mesher({"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": False,
                           "dims": {"parts": _parts}}, "tess", 10.0, 0.3, os.path.join(scratch, "sph3d_tess"))
_st = Sph3dStudy(name="selftest", dp=12.0, t_end=0.1, out_dt=0.05, gpu=False)
for _b, _n in zip(_tess.bodies, _tess.body_names):
    _st.bodies[str(_b)] = {"role": "fluid" if _n == "Water" else "wall"}
_r = dsph.run(_st, _tess, os.path.join(scratch, "sph3d"))
check("3-D free surface on DualSPHysics (processor build) from the package", len(_r["t"]) >= 2 and _r["n_fluid"] > 500,
      f"{_r['n_fluid']} particles, {len(_r['t'])} frames, {_r['seconds']:.0f} s")
res = [solvers.run(n, st, m, os.path.join(scratch, n)) for n in names]
status, _n, rows, worst = solvers.verdict(st, res)
tip = [float(np.abs(r.disp[:, 1]).max()) for r in res]
exact = 100.0 * 100.0 ** 3 / (3 * 200000.0 * 10.0 ** 4 / 12) + 100.0 * 100.0 * 1.2 / (200000.0 / 2.6 * 100.0)   # + shear
check(f"static cantilever on all {len(names)}, against beam theory",
      status == "verified" and all(abs(t - exact) / exact < 0.01 for t in tip),
      f"{status}, tip " + " / ".join(f"{t:.5f}" for t in tip) + f" mm (beam theory with shear {exact:.5f}), solvers differ {worst * 100:.2g} %")
sf = model.StructStudy(name="selftest f", type="frequency", material=steel, n_modes=3,
                       fixtures=[model.Fixture("fixed", [m.find_face([0, 0, 0])])])
rf = [solvers.run(n, sf, m, os.path.join(scratch, "f_" + n)) for n in solvers.available_for(sf)]
sv = solvers.verdict(sf, rf)
f1 = 1.875104 ** 2 / (2 * np.pi * 0.1 ** 2) * np.sqrt(200e9 * (0.01 ** 4 / 12) / (7850 * 0.01 ** 2))
check(f"frequency study on all {len(rf)}", sv[0] == "verified" and len(rf) == len(want)
      and all(abs(r.freqs[0] - f1) / f1 < 0.02 for r in rf),           # every solver's mode 1 (2026-12-13: only the first)
      f"{sv[0]}, mode 1 " + " / ".join(f"{r.freqs[0]:.1f}" for r in rf) + f" Hz (Euler-Bernoulli {f1:.1f})")
if pack:
    import math  # noqa: E402
    from solverstudio.modules.systems import domains as D  # noqa: E402
    from solverstudio.core import solver_table  # noqa: E402
    sb = model.StructStudy(name="selftest b", type="buckling", material=steel, n_buckling=2,
                           fixtures=[model.Fixture("fixed", [m.find_face([0, 0, 0])])],
                           loads=[model.Load("force", [m.find_face([0, 0, 100])], 1000.0, [0, 0, -1])])
    rb = [solvers.run(n, sb, m, os.path.join(scratch, "b_" + n)) for n in solvers.available_for(sb)]
    Pe = math.pi ** 2 * 200000.0 * (10.0 ** 4 / 12) / (4 * 100.0 ** 2)
    fac = Pe / (1 + Pe / (5 / 6 * 200000.0 / 2.6 * 100.0)) / 1000.0
    vb = solvers.verdict(sb, rb)[0]
    check("buckling on FEniCSx (pack) + scikit-fem, against Euler with shear",
          vb == "verified" and [r.solver.split()[0] for r in rb] == ["scikit-fem", "FEniCSx"]
          and all(abs(r.factors[0] - fac) / fac < 0.02 for r in rb),
          f"{vb}, " + " / ".join(f"{r.solver} {r.factors[0]:.3f}" for r in rb) + f" (theory {fac:.3f})")

    def dom(label, key, p, refs):
        stt, rs, _rows = D.run(key, p)
        # every counted solver must give every checked output (a solver that found no resonance has no f_res: it was
        # skipped, and with none giving it the check passed on nothing - review 2026-12-24)
        good = stt == "verified" and not any("error" in r for r in rs) and all(
            k in r and abs(r[k] - v) <= t * abs(v) for k, (v, t) in refs.items() for r in rs if "_advisory" not in r)
        check(label, good, f"{stt}: " + "; ".join(r["name"] + " " + ", ".join(f"{k} {r[k]:.5g}" for k in refs if k in r)
                                                  for r in rs if "error" not in r)
              + "; " + "; ".join(r["name"] + ": " + r["error"][:200] for r in rs if "error" in r))
    pm = dict(D.defaults("antenna"), kind="monopole", h_m=0.25, radius_mm=10.0)
    dom("monopole on NEC-2 (pack) + the own wire method of moments", "antenna", pm,
        {"f_res": (299.792458 / 0.5 * 0.465, 0.055)})
    pw = dict(D.defaults("rf_wall"), material="Concrete", freq_GHz=2.4, thickness_cm=20.0)
    ew = D.rf_exact(pw)
    dom("wall on openEMS (pack) + the own 1-D FDTD, against the exact slab", "rf_wall", pw,
        {"T": (ew["T"], 0.02), "R": (ew["R"], 0.03)})
    pg = D.defaults("magnetics")
    eg = D.mag_exact(pg)
    dom("coil on FEniCSx (pack) + scikit-fem, against the exact solenoid field", "magnetics", pg,
        {"B0": (eg["B0"], 0.01), "Bz": (eg["Bz"], 0.01)})
    if native.has("openfoam"):
        # Flow: D 10 mm, L 200 mm, rho 1000, mu 0.01, U 0.05 m/s (Re 50; tests/verify_flow_pipe.py) - developed flow
        # dp/dz = 32 mu U / D^2 = 160 Pa/m, centreline 2 U; one solver against the exact answer of every output
        from flowstudio import model as fmodel, fluids as ffluids, pipeline as fpipe, results as fres, foam  # noqa: E402
        inst = foam.find_install(refresh=True)
        fs = fmodel.Study(name="pipe", type="internal")
        fs.geometry = fmodel.Geometry(kind="cylinder", dims={"r": 5, "h": 200})
        fs.fluid = ffluids.Fluid("test", 1000.0, 0.01).to_dict()
        fs.mesh.level = 4
        fs.solve.max_iterations = 2000
        fs.solve.convergence = 1e-5
        fwd = os.path.join(scratch, "flow pipe")                    # a folder name with a space, as users have
        ft = fpipe.tessellate(fs, fwd)
        fs.boundaries = [fmodel.Boundary("inlet_velocity", [ft.find_face([0, 0, 0])], 0.05, "Inlet"),
                         fmodel.Boundary("outlet_pressure", [ft.find_face([0, 0, 200])], 0.0, "Outlet")]
        t0 = time.time()
        _pl, fr, fjob = fpipe.run_blocking(fs, fwd, log=lambda t: None, tess=ft)
        good, text = False, str(fr.get("msg"))
        if fr.get("ok"):
            rr = fres.Results(fwd, fs)
            g = (rr.section_average("p", [0, 0, 80], [0, 0, 1]) - rr.section_average("p", [0, 0, 180], [0, 0, 1])) / 0.1
            uc = float(rr.probe("U", [0, 0, 150])[2])
            qi, qo = abs(rr.flow_rate("bc0")), abs(rr.flow_rate("bc1"))
            good = abs(g - 160) / 160 < 0.05 and abs(uc - 0.1) / 0.1 < 0.05 and abs(qo - qi) / qi < 0.005
            text = (f"dp/dz {g:.2f} Pa/m (exact 160.00), centreline {uc:.4f} m/s (exact 0.1000), out - in "
                    f"{(qo - qi) / qi * 100:+.3f} %; {rr.n_cells:,} cells, {time.time() - t0:.0f} s; {foam.describe(inst)}")
        check("pipe flow on OpenFOAM for Windows (pack), against Hagen-Poiseuille",
              good and bool(inst) and inst.get("native") and fjob.ranks == 1 and under(inst["bin"], pack), text)
    if native.has("battmo"):
        # battery: PyBaMM (inside the package) + BattMo.jl (the pack's Julia), C/20 to 2.5 V: the 5.0 Ah nominal (B7)
        dom("battery on PyBaMM (package) + BattMo.jl (pack), C/20, against the 5.0 Ah nominal", "battery",
            dict(D.defaults("battery"), C_rate=0.05), {"capacity_Ah": (5.0, 0.03)})
    trows = solver_table.rows()
    check("solver table: nothing runs in WSL", not any(w == solver_table.WSL for _n, _u, w in trows),
          ", ".join(n for n, _u, w in trows if w.startswith(solver_table.PACK)))

exe = su2.find_su2()
r = subprocess.run([exe, "-h"], capture_output=True, text=True, timeout=120) if exe else None
check("SU2 inside the package starts", under(exe, pkg) and r is not None and "SU2" in (r.stdout + r.stderr), str(exe))
root = isolver.find_install()
check("OpenRadioss inside the package", under(root, pkg)
      and os.path.getsize(os.path.join(root, "exec", "engine_win64.exe")) > 1e6, str(root))
table = {t: solvers.available_for(model.StructStudy(type=t, material=steel)) for t in model.STUDY_TYPES}
two = [t for t, v in table.items() if len(v) >= 2]
one = [t for t, v in table.items() if len(v) == 1]
none = [t for t, v in table.items() if not v]
print(f"    without WSL - cross-checked by two solvers: {', '.join(two)}")
print(f"    without WSL - one solver only (shown as not cross-checked): {', '.join(one) or '-'}")
print(f"    without WSL - not available: {', '.join(none) or '-'}")
check("study types listed", len(two) >= 2)

# illumination: both light tracers (numba, and Mitsuba in worker processes) from inside the package, no WSL.
# A 1000 lm point 1 m above a 2 x 2 m black plate puts exactly 1000 / 6 lm on it (one sixth of the sphere).
from solverstudio.modules.optics import illum_model as IM, illum_scene as IS, illum_trace as IT  # noqa: E402
from solverstudio.modules.optics import illum_mitsuba as IMI  # noqa: E402
check("Mitsuba inside the package", IMI.available() and IMI.version() != "", IMI.version())
tb = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 2000, "y": 2000, "z": 10}, "scale_to_mm": 1.0},
                       "tess", 1.0, 0.3, os.path.join(scratch, "illum"))
top = tb.find_face([0, 0, 10])
ist = IM.IllumStudy(name="selftest light", sources=[IM.LightSource("Bulb", "point", 1000.0, [], [0, 0, 1010])],
                    targets=[IM.Target("Plate", [top])], cells=20)
isc = IS.build(tb.nodes, tb.tris, tb.tri_face, tb.face_body, tb.bodies, ist, tb.body_names)
try:            # a package without Mitsuba has failed the check above; the rest of the test still runs
    ra = IT.run(isc, 4_000_000, record_paths=0)
    rb = IMI.run(isc, 1_600_000, workdir=scratch)
    iv = IM.verdict(isc, [ra, rb])
    check("illumination: both light tracers vs the exact 1000/6 lm", iv[0] == "verified" and all(
          abs(r.target_flux[0] - 1000 / 6) / (1000 / 6) < 0.015 for r in (ra, rb)),
          f"{iv[0]}, {ra.target_flux[0]:.3f} / {rb.target_flux[0]:.3f} lm (exact {1000 / 6:.3f}), Mitsuba in "
          f"{rb.processes} worker process(es)")
except Exception as e:  # noqa: BLE001
    check("illumination: both light tracers vs the exact 1000/6 lm", False, f"{type(e).__name__}: {str(e)[:200]}")

# the window (as the launcher starts it). A program that cannot start shows a message box titled "SolverStudio" too,
# and it counted as the main window (review 2026-12-24): that start-up failure always writes a report first - into a
# folder of this test's own here - and the box is far lower than the main window
reports = os.path.join(scratch, "start_reports")
os.makedirs(reports, exist_ok=True)
p = subprocess.Popen([os.path.join(pkg, "python", "pythonw.exe"), "-m", "solverstudio"], cwd=os.path.join(pkg, "app"),
                     env=dict(os.environ, SOLVERSTUDIO_REPORTS=reports))
import ctypes  # noqa: E402
from ctypes import wintypes  # noqa: E402
found, failed, t0 = False, [], time.time()
while time.time() - t0 < 90 and not found and not failed and p.poll() is None:
    time.sleep(2)
    titles = []

    def cb(h, _l):
        pid = ctypes.c_ulong()
        ctypes.windll.user32.GetWindowThreadProcessId(h, ctypes.byref(pid))
        if pid.value == p.pid and ctypes.windll.user32.IsWindowVisible(h):
            b = ctypes.create_unicode_buffer(256)
            ctypes.windll.user32.GetWindowTextW(h, b, 256)
            rc = wintypes.RECT()
            ctypes.windll.user32.GetWindowRect(h, ctypes.byref(rc))
            titles.append((b.value, rc.bottom - rc.top))
        return True
    ctypes.windll.user32.EnumWindows(ctypes.WINFUNCTYPE(ctypes.c_bool, ctypes.c_void_p, ctypes.c_void_p)(cb), 0)
    failed = sorted(os.listdir(reports))
    found = not failed and any(t.startswith("SolverStudio") and hgt >= 300 for t, hgt in titles)
why = ""
if failed:
    with open(os.path.join(reports, failed[0]), encoding="utf-8", errors="replace") as fh:
        why = "; it reported an error: " + " | ".join(fh.read().splitlines()[:3])[:300]
check("the main window opens from the package", found, f"after {time.time() - t0:.0f} s{why}")
p.terminate()
print("ALL PASS" if ok else "SOME FAIL")
sys.exit(0 if ok else 1)
