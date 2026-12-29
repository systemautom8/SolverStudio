"""Close-out C1 (no WSL dependency): every study type on a PC without WSL. WSL is hidden for the whole run
(SOLVERSTUDIO_NO_WSL=1, set here); the solvers come from SolverStudio itself and the Windows solver pack
(core/native.py). One small case with an exact (or published) answer per study type; each must be VERIFIED by two
independent solvers - or by one solver matching the exact answer of every scored output, where the study allows
that (domains.run) - and match the answer.

    python tests/bench_no_wsl.py [study keys ...]        (no arguments: all)

Prints "SKIPPED: ..." when this PC has no Windows solver pack. The structural cases check that CalculiX and FEniCSx
really ran from the pack ("Windows"), and that nothing in WSL was asked (wsl.distros() is empty).
"""
import math
import os
import sys
import time

os.environ["SOLVERSTUDIO_NO_WSL"] = "1"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

from solverstudio.core import mesher, materials, native, wsl, solverpack  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402
from solverstudio.modules.systems import domains as D  # noqa: E402

OUT = os.path.join(HERE, "_out", "no_wsl")
STEEL = materials.Material("bench steel", 7850, 200.0, 0.3, 250, 400, 0.1).to_dict()
RESULTS = []                                            # (study key, ok, text)


def record(key, ok, text):
    RESULTS.append((key, bool(ok), text))
    print(f"[{key}] {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    return ok


_MESH = {}


def beam():
    """10 x 10 x 100 mm cantilever (P2 tets, 2.5 mm) shared by the structural cases."""
    if "beam" not in _MESH:
        _MESH["beam"] = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100},
                                           "scale_to_mm": 1.0}, "mesh2", 2.5, 0.5, os.path.join(OUT, "beam"))
    return _MESH["beam"]


def struct(key, st, m, value, exact, tol, need=("CalculiX", "FEniCSx"), what=""):
    """Run a structural study on every solver it offers; each solver's value(r) within tol of exact; the verdict
    VERIFIED; the solvers named in `need` among them and running on Windows."""
    names = solvers.available_for(st)
    res, vals = [], {}
    for n in names:
        r = solvers.run(n, st, m, os.path.join(OUT, f"{key}_{n}"))
        if st.type == "fatigue":      # the program's own stress for every solver, as its run does before the verdict
            from solverstudio.modules.structural import stress       # (Elmer alone returns one of its own)
            r.vm = stress.study_stress(st, m, r.disp)[0]
        res.append(r)
        vals[n] = float(value(r))
    status = solvers.verdict(st, res)[0] if len(res) >= 2 else "single"
    errs = {n: abs(v - exact) / abs(exact) for n, v in vals.items()}
    where = {n: solvers.where(n) for n in names}
    missing = [n for n in need if n not in names or where.get(n) != "Windows"]
    ok = status == "verified" and max(errs.values(), default=1) <= tol and not missing
    txt = (f"{what}: " + ", ".join(f"{n} {v:.6g}" for n, v in vals.items()) + f" (exact {exact:.6g}, worst "
           f"{max(errs.values(), default=float('nan')) * 100:.3f} %, tol {tol * 100:g} %); verdict {status}"
           + (f"; missing on Windows: {missing}" if missing else ""))
    return record(key, ok, txt)


# ----------------------------------------------------------------------------------------------- structural types
def c_static():
    m = beam()
    root, tip = m.find_face([0, 0, 0]), m.find_face([0, 0, 100])
    E, nu, L, b = 200000.0, 0.3, 100.0, 10.0
    d = 100 * L ** 3 / (3 * E * b ** 4 / 12) + 100 * L / (5 / 6 * E / (2 * (1 + nu)) * b * b)
    st = model.StructStudy(name="nw static", type="static", material=STEEL, fixtures=[model.Fixture("fixed", [root])],
                           loads=[model.Load("force", [tip], 100.0, [0, -1, 0])])
    tipn = m.face_nodes([tip])
    # -0.8 % from beam theory: the solid's clamped root (every solver gives 0.19996 mm on this mesh)
    return struct("static", st, m, lambda r: -r.disp[tipn, 1].mean(), d, 0.02, what="cantilever tip (mm)")


def c_frequency():
    m = beam()
    st = model.StructStudy(name="nw freq", type="frequency", material=STEEL, n_modes=2,
                           fixtures=[model.Fixture("fixed", [m.find_face([0, 0, 0])])])
    f1 = 1.8751 ** 2 / (2 * math.pi) * math.sqrt(200000.0 * 10 ** 4 / 12 / (7850e-12 * 100 * 100 ** 4))
    return struct("frequency", st, m, lambda r: r.freqs[0], f1, 0.02, what="first bending frequency (Hz)")


def c_buckling():
    m = beam()
    E, G, I, L, b = 200000.0, 200000.0 / 2.6, 10 ** 4 / 12, 100.0, 10.0
    Pe = math.pi ** 2 * E * I / (4 * L ** 2)
    fac = Pe / (1 + Pe / (5 / 6 * G * b * b)) / 1000.0
    st = model.StructStudy(name="nw buck", type="buckling", material=STEEL, n_buckling=2,
                           fixtures=[model.Fixture("fixed", [m.find_face([0, 0, 0])])],
                           loads=[model.Load("force", [m.find_face([0, 0, 100])], 1000.0, [0, 0, -1])])
    return struct("buckling", st, m, lambda r: r.factors[0], fac, 0.02, need=("FEniCSx",),
                  what="load factor (Euler with shear)")


def c_thermal():
    m = beam()
    st = model.StructStudy(name="nw thermal", type="thermal", material=STEEL, conductivity=50.0,
                           loads=[model.Load("temperature", [m.find_face([0, 0, 0])], 100.0),
                                  model.Load("temperature", [m.find_face([0, 0, 100])], 0.0)])
    return struct("thermal", st, m, lambda r: r.heat, 5.0, 1e-3, what="heat flow k A dT / L (W)")


def c_electric():
    m = beam()
    R = 0.1 / (5.8e7 * 1e-4)
    st = model.StructStudy(name="nw elec", type="electric", material=STEEL, elec_mode="dc", sigma=5.8e7,
                           loads=[model.Load("voltage", [m.find_face([0, 0, 0])], 0.0),
                                  model.Load("voltage", [m.find_face([0, 0, 100])], 1.0)])
    return struct("electric", st, m, lambda r: model.key_outputs(st, r)["resistance (ohm)"], R, 5e-3,
                  what="copper bar resistance (ohm)")


def c_nonlinear():
    m = beam()
    root, tip = m.find_face([0, 0, 0]), m.find_face([0, 0, 100])
    H = 200000 * 2000 / (200000 - 2000)
    st = model.StructStudy(name="nw nl", type="nonlinear", material=STEEL, plastic=True, yield_mpa=250,
                           tangent_mpa=2000, nlgeom=False, increments=10,
                           fixtures=[model.Fixture("fix_z", [root]), model.Fixture("fix_x", [m.find_face([-5, 0, 50])]),
                                     model.Fixture("fix_y", [m.find_face([0, -5, 50])])],
                           loads=[model.Load("force", [tip], 30000.0, [0, 0, 1])])
    tipn = m.face_nodes([tip])
    return struct("nonlinear", st, m, lambda r: r.disp[tipn, 2].mean(), 100 * (300 / 200000 + 50 / H), 0.01,
                  what="bar past yield, end displacement (mm)")


def c_fatigue():
    from solverstudio.modules.structural import fatigue
    m = beam()
    mat = materials.Material("bench steel", 7850, 200.0, 0.3, 300, 500, 0.1, 0.3, "Steel").to_dict()   # S_ut 500
    st = model.StructStudy(name="nw fat", type="fatigue", material=mat, load_ratio=-1.0,
                           sn_custom={"N1": 1e3, "S1": 450.0, "N2": 1e6, "S2": 250.0, "endurance": True,
                                      "material": "bench steel", "uts": 500.0},
                           fixtures=[model.Fixture("fix_z", [m.find_face([0, 0, 0])]),
                                     model.Fixture("fix_x", [m.find_face([-5, 0, 50])]),
                                     model.Fixture("fix_y", [m.find_face([0, -5, 50])])],
                           loads=[model.Load("force", [m.find_face([0, 0, 100])], 350.0 * 100.0, [0, 0, 1])])
    b = math.log10(250 / 450) / 3                    # own points (1e3, 450 MPa), (1e6, 250 MPa) - bench_fatigue F2
    Nh = (350.0 / (450 / 1e3 ** b)) ** (1 / b)

    def life(r):
        return float(fatigue.study_life(r.vm, st)[0].min())
    return struct("fatigue", st, m, life, Nh, 0.01, what="life at 350 MPa, R = -1 (cycles)")


def c_composite():
    from solverstudio.modules.structural import ortho
    m = beam()
    o = dict(ortho.PRESETS["CFRP UD (T300/epoxy-like)"], dir1=[0, 0, 1], dir2=[1, 0, 0])
    tip = m.find_face([0, 0, 100])
    st = model.StructStudy(name="nw comp", type="static", material=materials.Material("cfrp", 1600, 135.0, 0.3, 0, 0,
                                                                                      0).to_dict(), ortho=o,
                           fixtures=[model.Fixture("fix_z", [m.find_face([0, 0, 0])]),
                                     model.Fixture("fix_x", [m.find_face([-5, 0, 50])]),
                                     model.Fixture("fix_y", [m.find_face([0, -5, 50])])],
                           loads=[model.Load("force", [tip], 100 * 100.0, [0, 0, 1])])
    tipn = m.face_nodes([tip])
    return struct("composite", st, m, lambda r: r.disp[tipn, 2].mean(), 100 * 100 / 135000, 5e-3, need=("CalculiX",),
                  what="CFRP bar along the fibres, end displacement (mm)")


def c_acoustic():
    t = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 20, "y": 20, "z": 500}, "scale_to_mm": 1.0},
                          "mesh2", 10.0, 0.5, os.path.join(OUT, "tube"))
    air = materials.Material("air", 1.204, 1e-6, 0.3, 0, 0, 0).to_dict()
    st = model.StructStudy(name="nw acou", type="acoustic", material=air, n_modes=3,
                           fixtures=[model.Fixture("open", [t.find_face([0, 0, 500])])])
    c = st.sound_speed * 1000.0
    return struct("acoustic", st, t, lambda r: r.freqs[0], c / (4 * 500.0), 5e-3, need=("FEniCSx",),
                  what="closed-open tube, first mode c / 4L (Hz)")


def c_acoustic_harm():
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 20, "y": 20, "z": 500}, "scale_to_mm": 1.0},
                          "mesh2", 8.0, 0.5, os.path.join(OUT, "duct"))
    air = materials.Material("air", 1.204, 1e-6, 0.3, 0, 0, 0).to_dict()
    st = model.StructStudy(name="nw ah", type="acoustic_harm", material=air,
                           fixtures=[model.Fixture("absorbing", [m.find_face([0, 0, 500])])],
                           loads=[model.Load("velocity", [m.find_face([0, 0, 0])], 0.001)], probe=[0.0, 0.0, 250.0],
                           f_start=500.0, f_end=500.0, n_freq=1, sound_speed=343.0, fluid_density=1.204)
    return struct("acoustic_harm", st, m, lambda r: r.pprobe[0], 1.204 * 343.0 * 0.001, 0.01, need=("FEniCSx",),
                  what="anechoic duct, |p| = rho c v0 (Pa)")


def c_em_cavity():
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 22.86, "y": 10.16, "z": 30.0}, "scale_to_mm": 1.0},
                          "mesh2", 2.5, 0.5, os.path.join(OUT, "cav"))
    st = model.StructStudy(name="nw cav", type="em_cavity", n_modes=2,
                           material=materials.Material("vac", 1, 1, 0.3, 0, 0, 0).to_dict())
    C = 299792458.0e3
    f101 = C / 2 * math.sqrt((1 / 22.86) ** 2 + (1 / 30.0) ** 2) / 1e9
    return struct("em_cavity", st, m, lambda r: r.freqs[0] / 1e9, f101, 0.015, need=("FEniCSx",),
                  what="WR-90 cavity TE101 (GHz)")


def c_piezo():
    from solverstudio.modules.structural import piezo
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 2}, "scale_to_mm": 1.0},
                          "mesh2", 1.0, 0.5, os.path.join(OUT, "pzt"))
    f = m.find_face
    pz = dict(piezo.PRESETS[piezo.DEFAULT])
    d33 = piezo.d_matrix(pz)[2, 2]
    st = model.StructStudy(name="nw pz", type="piezo", material=materials.Material("pzt", 7500, 60.0, 0.3, 0, 0,
                                                                                    0).to_dict(),
                           piezo=pz, pz_dir=[0, 0, 1],
                           fixtures=[model.Fixture("fix_z", [f([0, 0, 0])]), model.Fixture("fix_x", [f([-5, 0, 1])]),
                                     model.Fixture("fix_y", [f([0, -5, 1])])],
                           loads=[model.Load("voltage", [f([0, 0, 0])], 0.0), model.Load("voltage", [f([0, 0, 2])], 100.0)])
    top = m.face_nodes([f([0, 0, 2])])
    return struct("piezo", st, m, lambda r: abs(r.disp[top, 2].mean()), d33 * 100 * 1e3, 2e-3, need=("FEniCSx",),
                  what="actuator stroke d33 V (mm)")


def c_thermal_stress():
    m = beam()
    f = m.find_face
    st = model.StructStudy(name="nw ts", type="thermal_stress", material=STEEL, alpha=1.2e-5, t_ref=20.0,
                           t_uniform=120.0,
                           fixtures=[model.Fixture("fix_z", [f([0, 0, 0])]), model.Fixture("fix_x", [f([-5, 0, 50])]),
                                     model.Fixture("fix_y", [f([0, -5, 50])])])
    tipn = m.face_nodes([f([0, 0, 100])])
    return struct("thermal_stress", st, m, lambda r: r.disp[tipn, 2].mean(), 1.2e-5 * 100 * 100.0, 5e-3,
                  what="free thermal expansion alpha dT L (mm)")


def c_by_module(key, modname, fn, *a, **kw):
    """A study type whose small exact case already exists in another benchmark (it prints its own numbers)."""
    import importlib
    t0 = time.time()
    mod = importlib.import_module(modname)
    ret = getattr(mod, fn)(*a, **kw)
    ok = ret is True or ret == 0
    return record(key, ok, f"{modname}.{fn}{tuple(a) if a else '()'} ({time.time() - t0:.0f} s)")


# ----------------------------------------------------------------------------------------------- system domains
def domain(key, p, refs, need_names=(), allowed=("verified",), absent=()):
    """D.run on the domain; every solver's value within its tolerance of the reference; the verdict as allowed.
    absent: solvers that are not installed on this PC - their "not installed" row is expected, not an error."""
    st, res, rows = D.run(key, p)
    names = [r["name"] for r in res if "error" not in r and "_advisory" not in r]
    errs = [r["name"] + ": " + r["error"][:200] for r in res if "error" in r and r["name"] not in absent]
    bad = []
    for k, (ref, tol) in refs.items():
        for r in res:
            if "_advisory" in r or "error" in r or r.get(k) is None:
                continue
            if abs(r[k] - ref) > tol * abs(ref):
                bad.append(f"{r['name']} {k} {r[k]:.6g} vs {ref:.6g}")
    miss = [n for n in need_names if not any(n in x for x in names)]
    ok = st in allowed and not bad and not errs and not miss
    vals = "; ".join(f"{r['name']}: " + ", ".join(f"{k} {r[k]:.6g}" for k in refs if r.get(k) is not None)
                     for r in res if "error" not in r)
    return record(key, ok, f"{vals} | reference " + ", ".join(f"{k} {v[0]:.6g}" for k, v in refs.items()) +
                  f" | verdict {st}" + (f" | off: {bad}" if bad else "") + (f" | errors: {errs}" if errs else "")
                  + (f" | missing: {miss}" if miss else ""))


def c_antenna():
    p = dict(D.defaults("antenna"), kind="loop", loop_d_mm=30.0, loop_wire_mm=0.5, f_start_MHz=200.0, f_end_MHz=400.0)
    ok1 = domain("antenna", p, {"Rrad_mid": (D.ant_exact(p)["Rrad_mid"], 0.005)}, need_names=("NEC-2",))
    p = dict(D.defaults("antenna"), kind="monopole", h_m=0.25, radius_mm=10.0)
    lam = 299.792458 / (2 * p["h_m"]) * 0.465                          # MHz, L / lambda 0.44 .. 0.49 for a fat wire
    ok2 = domain("antenna", p, {"f_res": (lam, 0.055)}, need_names=("NEC-2", "Wire method of moments"))
    return ok1 and ok2


def c_rf_wall():
    p = dict(D.defaults("rf_wall"), material="Concrete", freq_GHz=2.4, thickness_cm=20.0)
    ex = D.rf_exact(p)
    return domain("rf_wall", p, {"T": (ex["T"], 0.02), "R": (ex["R"], 0.03)}, need_names=("openEMS", "Own FDTD"))


def c_magnetics():
    p = D.defaults("magnetics")
    ex = D.mag_exact(p)
    return domain("magnetics", p, {"B0": (ex["B0"], 0.01), "Bz": (ex["Bz"], 0.01)}, need_names=("FEniCSx", "scikit-fem"))


def c_rotor():
    p = D.defaults("rotor")
    ex = D.rotor_exact(p)
    return domain("rotor", p, {"f1": (ex["f1"], 1e-3), "f2": (ex["f2"], 1e-3)})


def c_multibody():
    p = dict(D.defaults("multibody"), theta0_deg=60)
    return domain("multibody", p, {"period": (D.mb_exact(p)["period"], 5e-4)})


def c_combustion():
    p = dict(D.defaults("combustion"), flame_speed=0)
    return domain("combustion", p, {"Tad": (2225.5, 1e-3)})


def c_battery():
    # PyBaMM (built in) + BattMo.jl (the Windows solver pack's Julia): VERIFIED without WSL; without BattMo in the
    # pack the study is PyBaMM's alone - not cross-checked (2026-12-14, B7)
    from solverstudio.modules.systems import battmo_jl
    p = dict(D.defaults("battery"), C_rate=0.05)
    if battmo_jl.available():
        return domain("battery", p, {"capacity_Ah": (5.0, 0.03)}, need_names=("PyBaMM DFN", "BattMo"))
    return domain("battery", p, {"capacity_Ah": (5.0, 0.03)}, allowed=("single",), absent=("BattMo",))


def c_optimise():
    p = D.defaults("optimise")
    ex = D.opt_exact(p)
    return domain("optimise", p, {"area": (ex["area"], 1e-3)})


def c_illumination():
    from solverstudio.modules.optics import illum_model as IM, illum_scene as IS, illum_trace as IT
    from solverstudio.modules.optics import illum_mitsuba as IMI
    tb = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 2000, "y": 2000, "z": 10}, "scale_to_mm": 1.0},
                           "tess", 1.0, 0.3, os.path.join(OUT, "illum"))
    ist = IM.IllumStudy(name="nw light", sources=[IM.LightSource("Bulb", "point", 1000.0, [], [0, 0, 1010])],
                        targets=[IM.Target("Plate", [tb.find_face([0, 0, 10])])], cells=20)
    isc = IS.build(tb.nodes, tb.tris, tb.tri_face, tb.face_body, tb.bodies, ist, tb.body_names)
    ra = IT.run(isc, 4_000_000, record_paths=0)
    rb = IMI.run(isc, 1_600_000, workdir=OUT)
    v = IM.verdict(isc, [ra, rb])[0]
    ok = v == "verified" and all(abs(r.target_flux[0] - 1000 / 6) / (1000 / 6) < 0.015 for r in (ra, rb))
    return record("illumination", ok, f"point lamp over a plate: {ra.target_flux[0]:.3f} / {rb.target_flux[0]:.3f} lm "
                                      f"(exact {1000 / 6:.3f}); verdict {v}")


# ------------------------------------------------------------------------------- study types of the other C1 tracks
EXTRA = {}       # key -> function; filled below by the flow / granular / free-surface / radiation cases


def c_sph():
    """Dam break (1 x 2 m column): SPlisHSPlasH (pack) + SolverStudio SPH agree on the surge front (S1) and both follow
    Martin & Moyce (1952) Table 2 within 10 % (S2) - tests/bench_sph.py with the engines the plan picks."""
    from solverstudio.modules.sph import core as sph_core
    names = sph_core.plan()
    ok = c_by_module("sph", "bench_sph", "main")
    return record("sph", ok and len(names) >= 2 and not any(n in sph_core.WSL_ENGINES for n in names),
                  f"engines without WSL: {', '.join(names)}")


EXTRA["sph"] = c_sph


def c_radiation():
    """Gamma beam, 1 MeV through 2 cm iron: Geant4 (pack) + SolverStudio MC (own photon Monte Carlo on the pack's
    ENDF/B-VIII.0 data) VERIFIED, both uncollided fractions within 3 % of exp(-mu t). Neutrons: OpenMC exists for
    Linux only, so without WSL a neutron study runs on Geant4 alone - it must say so (status 'single' and the note),
    and its uncollided transmission must still match exp(-Sigma_t x) of the data Geant4 loads (G4NDL)."""
    p = dict(D.defaults("radiation"), thickness_cm=2.0, particles=40000)
    ok1 = domain("radiation", p, {"uncollided": (D.rad_exact(p)["uncollided"], 0.03)},
                 need_names=("Geant4", "SolverStudio MC"))
    pn = dict(D.defaults("radiation"), ptype="neutron", material="water", thickness_cm=10.0, n_particles=3000)
    st, res, rows = D.run("radiation", pn)
    note = D.rad_without_wsl_note(pn)
    lay = D.rad_layers(pn)
    xs = D.rad_xs("neutron", D.rad_energy(pn), [m for m, _ in lay])
    g4 = math.exp(-sum(xs[m]["g4ndl"] * t for m, t in lay))
    r = next((x for x in res if "Geant4" in x["name"] and "error" not in x), None)
    good = st == "single" and "OpenMC" in note and r is not None and abs(r["uncollided"] - g4) <= max(
        0.03 * g4, 3 * r["_sd"]["uncollided"])
    ok2 = record("radiation", good, f"neutrons without WSL: verdict {st} (Geant4 alone, as it must say: "
                                    f"'{note[:70]}...'); uncollided {r['uncollided'] if r else float('nan'):.5f} "
                                    f"vs exp(-Sigma_t x) {g4:.5f} (G4NDL)")
    return ok1 and ok2


EXTRA["radiation"] = c_radiation


def c_dem():
    """Granular: two equal spheres collide head-on (tests/bench_dem.py D1) on the engines the program picks without WSL -
    LAMMPS (pack) + Kratos DEM (pack): contact time and peak force against Hertz, exit velocities exact (e = 1 and 0.5)."""
    from solverstudio.modules.dem import run_dem
    names = run_dem.engines()
    argv, sys.argv = sys.argv, sys.argv[:1]          # bench_dem reads its engine list from argv[1]
    try:
        ok = c_by_module("dem", "bench_dem", "main")
    finally:
        sys.argv = argv
    return record("dem", ok and len(names) >= 2 and all(n in run_dem.NATIVE_ENGINES for n in names),
                  f"engines without WSL: {run_dem.engines_text(names)}")


EXTRA["dem"] = c_dem


def c_flow():
    """Flow: sphere at Re 100 (the case of tests/verify_flow_sphere.py and tests/bench_su2.py) - OpenFOAM v2412 for
    Windows from the pack meshes and solves (one process), SU2 solves the same study on its own body-fitted mesh (the
    332,000 tetrahedra of bench_su2.py; the Flow tab's cross-check mesh is finer, 1.5 million - too large for this
    quick pass), and the application's cross-check (cfd/crosscheck.compare, 5 %) compares the drag. Published drag
    coefficient: Clift, Grace & Weber's correlation 24 / Re (1 + 0.15 Re^0.687) = 1.0917 (Johnson & Patel 1999:
    1.08-1.09). OpenFOAM within 5 % (verify_flow_sphere.py's tolerance), SU2 within 2 % (bench_su2.py's), verdict
    VERIFIED."""
    from flowstudio import model as fm, fluids, pipeline, results, foam
    from solverstudio.modules.cfd import su2, crosscheck
    inst = foam.find_install(refresh=True)
    if not inst or not inst.get("native"):
        return record("flow", False, "OpenFOAM for Windows is not in the Windows solver pack")
    if not su2.find_su2():
        return record("flow", False, "SU2 is not installed")
    D, U, rho, mu = 0.020, 0.05, 1000.0, 0.01
    st = fm.Study(name="sphere", type="external")
    st.geometry = fm.Geometry(kind="sphere", dims={"r": 10})
    st.fluid = fluids.Fluid("test", rho, mu).to_dict()
    st.external = fm.ExternalFlow(direction=[1, 0, 0], speed=U, upstream=3, downstream=8, sides=5)
    st.mesh.level = 5
    st.solve.max_iterations = 3000
    wd = os.path.join(OUT, "flow_sphere")
    t0 = time.time()
    pl, res, job = pipeline.run_blocking(st, wd, log=lambda t: None)
    if not res.get("ok"):
        return record("flow", False, f"OpenFOAM run did not finish: {res.get('msg')}")
    t_of = time.time() - t0
    r = results.Results(wd, st)
    sd = os.path.join(wd, "su2")
    su2.make_mesh(st, pl, sd)
    su2.write_cfg(st, pl, sd, iters=3000)
    t_su2 = su2.run(sd, threads=8)
    status, rows, worst = crosscheck.compare(st, r, sd, pl)
    cd = {k: (a, b) for k, a, b, _ in rows}.get("Drag coefficient", (float("nan"), float("nan")))
    q = 0.5 * rho * U ** 2 * math.pi * D ** 2 / 4
    cd_of = {k: v for k, v, _ in r.goal_table(pl)}["Drag force"] / q          # on the exact frontal area
    ref = 24 / 100 * (1 + 0.15 * 100 ** 0.687)
    e_of, e_su2 = (cd_of - ref) / ref, (cd[1] - ref) / ref
    ok = (status == "verified" and abs(e_of) < 0.05 and abs(e_su2) < 0.02 and job.native and job.ranks == 1
          and "wsl" not in foam.describe(inst).lower())
    return record("flow", ok, f"sphere Re 100, drag coefficient: {job.solver_name} for Windows {cd_of:.4f} "
                              f"({e_of * 100:+.2f} %, {r.n_cells:,} cells, one process, {t_of:.0f} s), SU2 {cd[1]:.4f} "
                              f"({e_su2 * 100:+.2f} %, {t_su2:.0f} s); published {ref:.4f}; cross-check {status}, "
                              f"largest difference {worst * 100:.2f} %")


EXTRA["flow"] = c_flow


def cases():
    c = [("static", c_static), ("frequency", c_frequency), ("buckling", c_buckling), ("thermal", c_thermal),
         ("electric", c_electric), ("nonlinear", c_nonlinear), ("fatigue", c_fatigue), ("composite", c_composite),
         ("acoustic", c_acoustic), ("acoustic_harm", c_acoustic_harm), ("em_cavity", c_em_cavity),
         ("piezo", c_piezo), ("thermal_stress", c_thermal_stress),
         ("dynamic", lambda: c_by_module("dynamic", "bench_dynamic", "main", ["DY2"])),
         ("harmonic", lambda: c_by_module("harmonic", "bench_harmonic", "case_sdof")),
         ("contact", lambda: c_by_module("contact", "bench_contact", "c1")),
         ("creep", lambda: c_by_module("creep", "bench_creep", "cr1")),
         ("prestress_frequency", lambda: c_by_module("prestress_frequency", "bench_coupled", "prestressed_frequency")),
         ("impact", lambda: c_by_module("impact", "bench_impact", "main")),
         ("optics", lambda: c_by_module("optics", "bench_optics", "main")),
         ("magnet", lambda: c_by_module("magnet", "bench_magnet", "main")),
         ("corrosion", lambda: c_by_module("corrosion", "bench_corrosion", "main")),
         ("illumination", c_illumination),
         ("antenna", c_antenna), ("rf_wall", c_rf_wall), ("magnetics", c_magnetics), ("rotor", c_rotor),
         ("multibody", c_multibody), ("combustion", c_combustion), ("battery", c_battery), ("optimise", c_optimise)]
    return c + list(EXTRA.items())


def main(want=None):
    if not native.root():
        print("SKIPPED: no Windows solver pack on this PC (packaging/build_windows_pack.py)")
        return 0
    t00 = time.time()
    print(f"Windows solver pack: {native.root()}")
    record("no WSL", wsl.distros() == [] and not wsl.has("ccx") and not solverpack.wsl_ready()[0],
           "WSL hidden: no distros, no ccx, wsl_ready() False")
    for key, fn in cases():
        if want and key not in want:
            continue
        t0 = time.time()
        try:
            fn()
        except Exception as e:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            record(key, False, f"{type(e).__name__}: {e}")
        print(f"      ({time.time() - t0:.0f} s)", flush=True)
    bad = [k for k, ok, _ in RESULTS if not ok]
    print(f"\n{len(RESULTS) - len(bad)} of {len(RESULTS)} checks passed in {(time.time() - t00) / 60:.1f} min"
          + (f"; failed: {', '.join(bad)}" if bad else ""))
    print("ALL PASS" if not bad else "SOME FAIL")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
