"""The turbulence models of a liquid-flow study against formulas and measurements, through the program's own path.

pipe   A quarter of a smooth round pipe between two Ideal walls (D = 20 mm, 50 D long, water, uniform inflow), Reynolds number
       10,000, 50,000 and 200,000. Reference for the pressure gradient between 30 D and 45 D: Colebrook's formula for a smooth
       pipe, 1/sqrt(f) = -4.0 log10(4.67 / (Re sqrt(f))) + 2.28 (f: Fanning), dp/dz = 2 f rho U^2 / D: F. A. Morrison, "Data
       Correlation for Friction Factor in Smooth Pipes", Michigan Technological University 2013, equation 1 (fitted there to
       Nikuradse's measurements of 1933), https://pages.mtu.edu/~fmorriso/DataCorrelationForSmoothPipes2013.pdf
       Limit 10 % for every model where the first cell lies in the range of the wall law (y+ 30 to 300), as in
       verify_flow_turbpipe.py since 2026-12-07: the formula itself "is an accepted design formula for turbulent pipe friction
       within an accuracy of +-15 %" (NPTEL, Viscous Incompressible Flow, module 5 lecture 5, after White 2003,
       https://archive.nptel.ac.in/content/storage2/courses/101103004/module5/lec5/5.html); a model may not use it up.
       Between two meshes that both lie in that range at most 5 % (what the window's mesh check accepts). Outside the range the
       error is reported and the study has to say so by itself (checks.run_notes): that is judged.
step   Water behind a backward-facing step, height H = 12.7 mm in a channel of 8 H, Reynolds number 36,000 on H, walls from
       110 H ahead of the step: the experiment of D. M. Driver and H. L. Seegmiller, "Features of a Reattaching Turbulent Shear Layer
       in Divergent Channel Flow", AIAA Journal 23 (1985). The flow comes back to the wall at x / H = 6.26 +- 0.10: read in
       J. R. DeBonis, "A Large-Eddy Simulation of Turbulent Flow over a Backward Facing Step", NASA Glenn, table 4 (geometry and
       conditions: pages 2, 3 and 7), https://ntrs.nasa.gov/citations/20210023786, and in the Turbulence Modeling Resource,
       https://tmbwg.github.io/turbmodels/backstep_val.html
       NASA's own runs of the same models: k-epsilon 5.30, SST 6.43 (NPARC archive,
       https://www.grc.nasa.gov/www/wind/valid/backstep/backstep01/backstep01.html), Spalart-Allmaras 6.1 and SST 6.50
       (.../backstep_val_sa.html, .../backstep_val_sst.html of the Resource).
       Limit 10 % of the measured length for SST and Spalart-Allmaras (NASA's differ from it by 2.7 to 3.8 %; the wall law and cells
       of a tenth of the step cost more than their resolved layers), 20 % for the two k-epsilon models (NASA's own is 15 %
       short: a property of the model that the window has to state).
inlet  Pipe at Re 50,000 with 1 % and 10 % turbulence in the incoming flow instead of the program's 5 %: the developed gradient may
       not change by more than 1 % (it does not depend on how the flow came in; the entrance does, which is reported).
Limits written on 2026-12-25 before the first run.

    python tests/bench_flow_turbulent.py [pipe] [step] [inlet] [models=kOmegaSST,...] [re=10000,50000] [cells=10,14,20]
"""
import json
import math
import os
import shutil
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "tests")]
import numpy as np  # noqa: E402
from bench_flow_mesh import flat, foam_slope, quarter  # noqa: E402
from flowstudio import case as fcase, checks, fluids, model, pipeline, results  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "flow_turbulent")
RHO, MU, D, H = 1000.0, 0.001, 20.0, 12.7
MEASURED, EPS_MODELS = 6.26, ("kEpsilon", "realizableKE")
NASA = {"kEpsilon": 5.30, "kOmegaSST": 6.43, "SpalartAllmaras": 6.1}
MAKE = r'''
import sys, gmsh
path, h, b = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])       # step height, thickness of the slice
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); occ = gmsh.model.occ
v = occ.addBox(-110 * h, 0, 0, 110 * h, 8 * h, b); w = occ.addBox(0, -h, 0, 40 * h, 9 * h, b)
occ.fuse([(3, v)], [(3, w)]); occ.synchronize(); gmsh.write(path); gmsh.finalize()
'''
rows, bad = [], []


def colebrook(re):
    """Fanning friction factor of a smooth pipe (Morrison 2013, equation 1 without roughness)."""
    x = 14.0                                        # 1 / sqrt(f)
    for _ in range(60):
        x = -4.0 * math.log10(4.67 * x / re) + 2.28
    return 1.0 / x ** 2


def say(name, ok, text, **more):
    """ok: True, False or None (reported, not judged)."""
    rows.append(dict(name=name, ok=ok, text=text, **more))
    if ok is False:
        bad.append(name)
    print(f"  {'    ' if ok is None else 'pass' if ok else 'FAIL'}  {name}: {text}", flush=True)


def slab(thick):
    path = os.path.join(OUT, f"step_{thick:.4g}.step")
    if not os.path.isfile(path):
        os.makedirs(OUT, exist_ok=True)
        p = subprocess.run([sys.executable, "-c", MAKE, path, repr(H), repr(thick)], capture_output=True, text=True, timeout=600)
        assert os.path.isfile(path), p.stderr[-800:]
    return path


def solve(st, t, wd):
    t0 = time.time()
    pl, res, _job = pipeline.run_blocking(st, wd, tess=t, log=lambda s: None)
    if not res.get("ok"):
        raise RuntimeError("the run failed: " + str(res.get("msg"))[:300])
    r = results.Results(wd, st)
    y = checks.yplus(wd) or {}
    lo, hi, mean = next(iter(y.values())) if y else (float("nan"),) * 3
    return pl, r, mean, f"{r.n_cells:,} cells, {time.time() - t0:.0f} s, y+ {lo:.0f} to {hi:.0f}, mean {mean:.0f} {r.unsettled}"


def pipe_study(re, tm, n, length=50.0, name=""):
    st, t, wd = quarter("round", D, length * D, os.path.join(OUT, f"pipe_{tm}_{re:g}_{n}{name}"), D / n, re * MU / RHO / (D * 1e-3),
                        fluids.Fluid("Water", RHO, MU))
    st.solve.turbulence, st.solve.turbulence_model, st.solve.max_iterations = "turbulent", tm, 3000
    return st, t, wd


def gradient(r, a, b):
    """Pa/m between a and b diameters behind the inlet, a line through all cells there."""
    return foam_slope(r, 2, a * D, b * D)


def pipe(models, res, cells):
    for re in res:
        u = re * MU / RHO / (D * 1e-3)
        ref = 2.0 * colebrook(re) * RHO * u ** 2 / (D * 1e-3)
        print(f"pipe, Re {re:,.0f}: Colebrook {ref:.5g} Pa/m", flush=True)
        for tm in models:
            inside = {}
            for n in cells:
                name = f"pipe Re {re:,.0f} {tm} {n} cells"
                try:
                    st, t, wd = pipe_study(re, tm, n)
                    _pl, r, y, text = solve(st, t, wd)
                    g, early = gradient(r, 30, 45), gradient(r, 20, 30)
                except Exception as e:  # noqa: BLE001 - counted, the next case still runs
                    say(name, False, f"{type(e).__name__}: {e}"[:400])
                    continue
                e = g / ref - 1
                ok = abs(e) <= 0.10 if 30 <= y <= 300 else None
                say(name, ok, f"{g:.5g} Pa/m, {e * 100:+.1f} % (20 to 30 D: {early / ref * 100 - 100:+.1f} %); {text}", error=e, y=y)
                if ok is None:
                    notes = " ".join(checks.read_notes(wd))
                    say(name + ", note", "y+" in notes, notes[:300] or "(the study says nothing about y+)")
                else:
                    inside[n] = g
                keep_small(wd)
            if len(inside) > 1:
                v = list(inside.values())
                d = max(v) / min(v) - 1
                say(f"pipe Re {re:,.0f} {tm} between meshes", d <= 0.05, f"{d * 100:.1f} % between {sorted(inside)} cells across")


def keep_small(wd):
    """The results of one case take tens of megabytes; the numbers are printed."""
    for d in ("VTK", "native", "case", "geometry"):
        shutil.rmtree(os.path.join(wd, d), ignore_errors=True)


def step(models, cells):
    u = 36000 * MU / RHO / (H * 1e-3)
    for tm in models:
        for n in cells:
            name = f"step {tm} {n} cells per step height"
            wd = os.path.join(OUT, f"step_{tm}_{n}")
            shutil.rmtree(wd, ignore_errors=True)
            h = H / n
            try:
                st = model.Study(name="step", type="internal")
                st.geometry = model.Geometry(kind="file", path=slab(h))
                st.fluid = fluids.Fluid("Water", RHO, MU).to_dict()
                st.mesh.cell_size_mm = h
                st.solve.turbulence, st.solve.turbulence_model, st.solve.max_iterations = "turbulent", tm, 4000
                t = pipeline.tessellate(st, wd)
                # the layers on both walls (1.5 H thick, displacement an eighth of that) speed up the middle by 5 %
                st.boundaries = [model.Boundary("inlet_velocity", flat(t, 0, -110 * H), u * 0.95, "Inlet"),
                                 model.Boundary("outlet_pressure", flat(t, 0, 40 * H), 0.0, "Outlet"),
                                 model.Boundary("slip_wall", flat(t, 2, 0.0) + flat(t, 2, h), 0.0, "Sides")]
                _pl, r, y, text = solve(st, t, wd)
            except Exception as e:  # noqa: BLE001 - counted
                say(name, False, f"{type(e).__name__}: {e}"[:400])
                continue
            c, ux = np.asarray(r.mesh.cell_centers().points), np.asarray(r.mesh.cell_data["U"])[:, 0]
            near = (c[:, 1] < -H + 0.8 * h) & (c[:, 0] > 0)
            o = np.argsort(c[near, 0])
            x, v = c[near, 0][o], ux[near][o]
            k = [i for i in range(1, len(x)) if v[i - 1] < 0 <= v[i]]
            at = float("nan")
            if k:
                i = k[-1]
                at = (x[i - 1] + (x[i] - x[i - 1]) * v[i - 1] / (v[i - 1] - v[i])) / H
            mid = r.probe("U", [-4 * H, 4 * H, 0.5 * h])
            lim = 0.20 if tm in EPS_MODELS else 0.10
            e = at / MEASURED - 1
            say(name, bool(abs(e) <= lim), f"back on the wall at {at:.2f} H, measured {MEASURED} ({e * 100:+.1f} %, limit {lim * 100:.0f} %"
                + (f"; NASA with this model {NASA[tm]}" if tm in NASA else "") + f"); speed ahead of the step {float(mid[0]) / u:.3f} "
                f"of the experiment's; {text}", error=e, y=y)
            keep_small(wd)


def inlet():
    got = {}
    was = getattr(fcase, "TURB_IN", None)
    if was is None:
        return say("inlet", False, "case.TURB_IN is missing")
    try:
        for i in (0.05, 0.01, 0.10):
            fcase.TURB_IN = i
            st, t, wd = pipe_study(50000.0, "kOmegaSST", 14, name=f"_I{i:g}")
            _pl, r, _y, text = solve(st, t, wd)
            # what the entrance costs beside the developed friction over the same first 10 D
            got[i] = (gradient(r, 30, 45), gradient(r, 0, 10))
            a, b = (got[i][k] / got[0.05][k] - 1 for k in (0, 1))
            say(f"inlet with {i * 100:g} % turbulence", None if i == 0.05 else abs(a) <= 0.01,
                f"developed gradient {got[i][0]:.5g} Pa/m ({a * 100:+.2f} %), first 10 D {got[i][1]:.5g} Pa/m ({b * 100:+.1f} %); {text}")
            keep_small(wd)
    finally:
        fcase.TURB_IN = was


def main(args):
    get = lambda k, d: next((a.split("=", 1)[1].split(",") for a in args if a.startswith(k + "=")), d)  # noqa: E731
    models = get("models", list(model.TURBULENCE_MODELS))
    what = [a for a in args if a in ("pipe", "step", "inlet")] or ["pipe", "step", "inlet"]
    os.makedirs(OUT, exist_ok=True)
    for w in what:
        if w == "pipe":
            pipe(models, [float(x) for x in get("re", ["10000", "50000", "200000"])], [int(x) for x in get("cells", ["10", "14", "20"])])
        elif w == "step":
            step(models, [int(x) for x in get("cells", ["7", "10"])])
        else:
            inlet()
        with open(os.path.join(OUT, f"rows_{w}.json"), "w", encoding="utf-8") as fh:
            json.dump(rows, fh, indent=1)
    print("ALL PASS" if not bad else f"{len(bad)} FAILED: " + "; ".join(bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
