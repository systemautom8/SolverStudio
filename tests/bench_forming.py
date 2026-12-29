"""Air bending in a V-die (P4a) on CalculiX (implicit, contact elements, true tool profiles) and OpenRadioss (explicit,
HEPH solids, cylindrical rigid walls).

Sheet 0.8 mm, die opening 13.1 mm (shoulder radius 4), punch radius 3.2, plane strain, 35 mm wide. The solvers run as
the program runs them (OpenRadioss sets its own punch speed), and both are measured in the same way.

F1 elastic, 0.05 mm stroke: punch stiffness (least squares through the origin over 20-100 % of the stroke) vs the
   three-point bending of a slender beam of span W, 48 E' I / W^3 with E' = E / (1 - nu^2) - within 3 %.
   Why 3 %: the formula leaves out shear (-1.1 %), the dents at the contacts (-0.1 %) and the contact's travel down the
   shoulder, which shortens the span (+1.8 % at the full stroke). With all of them this very sheet is 0.32 % stiffer
   than the formula by this measure (fine plane-strain elastic solution with the true contact, two meshes: 0.320 and
   0.318 %, 2026-12-25). The rest is for the solvers' meshes: a contact that only feels nodes cannot travel until the
   bend reaches the next node, which costs up to 1.9 % (fully integrated solids, nodes 0.13 mm apart).
F2 the same run released: the sheet springs back flat, 180 deg within 0.05 deg.
   Why 0.05 deg: nothing yields, so the exact answer is 180; 0.05 deg is 4 % of the 1.3 deg that the sheet was bent.
   (The limit stood at 0.1 for a day because OpenRadioss read 180.063: its sheet was still swinging by +-0.074 deg, so
   the limit was loosened for a run that was not static. Put back 2026-12-25.)
F3 elastic-perfectly plastic (153 MPa), no friction, 0.8 mm: the punch force at every stroke from 0.1 to 0.8 mm vs the
   limit load of a plastic hinge under the punch, F = 2 M_p cos^2(phi) / a with M_p = (2 / sqrt 3) sigma_y b t^2 / 4
   (plane strain), phi the measured leg angle and a the leg's lever arm (limit_load) - mean and worst point within 4 %.
   Why 4 %: the formula bends the sheet in one point, a real plastic zone is spread, and each solver's contact goes from
   node to node, 1-2 % of the force at a time. Both solvers run from +1 % to -2.5 % of the formula (OpenRadioss with
   6 and with 10 layers), which leaves 1.5 % for a solver's own error; two kinds of element that bend wrongly were 7 %
   and 26 % off. Below 0.1 mm the sheet is still partly elastic.
   (The force used to be read over 0.21 ms at the end of the stroke, a fifth of the period of an 18 % rms ringing: the
   same model "passed" at +2.3 % and failed at +16.6 %, both by chance - found 2026-12-24.)
F4 DC04-like hardening 153 + 441.6 eps_p^0.416 MPa, friction 0.1, 2 mm, through the Manufacturing study (process
   'airbend'): the program's verdict VERIFIED - forces within 10 %, angles within 2 %, springback within 2 % of the
   bend (tolerances in solvers.KEY_TOL / airbend.verdict_scale)
F5 the sheet of F3 bent ten times faster by OpenRadioss: the process must refuse that answer and say why. (That F1, F3
   and F4 pass the static check is only worth something if the check stops a run that is not static.)
In F1-F3 the explicit answer must be a static one: what its force and its angle still ring, and the part of the force
that goes into accelerating the sheet, are at most a quarter of the limit they are judged by (STATIC).
Not scored: the measured air-bending test of Mandic et al. 2026 (docs/research_manufacturing.md D3) - the paper does
not give its die opening, and with the opening inferred from its force-stroke graph (13.1 mm) the model's forces at
those angles are far from the measured ones, so that inference is not usable.

    python tests/bench_forming.py                       everything, one solver after the other
    python tests/bench_forming.py F1 F3                 these cases
    python tests/bench_forming.py F4 OpenRadioss        one solver of a case (its result is saved: the other solver can
                                                        run beside it, in a process of its own)
    python tests/bench_forming.py saved                 nothing is solved: the saved results are scored, if they came
                                                        from the code as it is now (a fingerprint is saved with them)
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import pickle
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.modules.forming.vbend import VBend  # noqa: E402
from solverstudio.modules.forming import vbend_ccx, vbend_rad  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "forming")
SOLVERS = {"CalculiX": lambda p, d: vbend_ccx.run(p, d, n_inc=150),
           "OpenRadioss": lambda p, d: vbend_rad.run(p, d)}
STATIC = 0.25                                   # of a limit: what vibration and inertia may take of it
RESULTS = []


def check(case, what, vals, ref, tol, absolute=False):
    ok = True
    for s, v in vals.items():
        err = (v - ref) if absolute else (v - ref) / ref * 100
        good = abs(err) <= tol
        ok &= good
        print(f"  {case} {what:44s} {s:11s} {v:12.6g}  ref {ref:12.6g}  {err:+8.3f}{'' if absolute else ' %'}  "
              f"{'PASS' if good else 'FAIL'} (limit {tol}{'' if absolute else ' %'})", flush=True)
        RESULTS.append({"case": case, "what": what, "solver": s, "value": v, "ref": ref, "pass": bool(good)})
    return ok


def static(case, r, tol_force, tol_angle=None):
    """The explicit solver's own measure of how static its run was, against STATIC x the limits of the case (force in
    %, angle in deg)."""
    ok = True
    for s, x in r.items():
        q = x.get("quality")
        if not q:
            continue
        print(f"  {case} {s}: the stroke took {q['periods']:.0f} periods ({q['period_ms']:.4f} ms) of the slowest "
              f"vibration; kinetic / internal energy at most {q['kinetic'] * 100:.3f} %", flush=True)
        for what, v, lim, unit in (
                ("ringing of the punch force", max(q["force_ring"], q["force_ring_hold"]) * 100, tol_force, " %"),
                ("punch force the die does not carry (inertia)", q["inertia"] * 100, tol_force, " %"),
                ("ringing of the angle", max(q["angle_ring_loaded"], q["angle_ring_released"]), tol_angle, " deg")):
            if lim is None:
                continue
            good = v <= STATIC * lim
            ok &= good
            print(f"  {case} {what:44s} {s:11s} {v:12.4g}{unit}  {'PASS' if good else 'FAIL'} (limit "
                  f"{STATIC * lim:g}{unit})", flush=True)
            RESULTS.append({"case": case, "what": what, "solver": s, "value": v, "limit": STATIC * lim,
                            "pass": bool(good)})
    return ok


def _mark(solver, what, *files):
    """Which code and input a saved result came from."""
    h = hashlib.sha1(repr(what).encode())
    for f in ("forming/vbend.py", {"CalculiX": "forming/vbend_ccx.py", "OpenRadioss": "forming/vbend_rad.py"}[solver],
              *files):
        with open(os.path.join(ROOT, "solverstudio", "modules", f), "rb") as fh:
            h.update(fh.read().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def results(tag, how, mark, saved):
    """{solver: result}: solved now (how), or the saved ones. how: {solver: function(folder)}."""
    out = {}
    marks = {s: mark(s) for s in how}
    for s, f in how.items():
        d = os.path.join(OUT, tag, s)
        pkl = os.path.join(d, "result.pkl")
        if saved:
            m, r, sec, when = pickle.load(open(pkl, "rb")) if os.path.exists(pkl) else ("", None, 0, "")
            if m != marks[s]:
                raise RuntimeError(f"no saved {tag} result of {s} from this code and input: run it first")
            print(f"  {tag} {s}: result saved {when} ({sec:.0f} s)", flush=True)
        else:
            os.makedirs(d, exist_ok=True)
            t0 = time.time()
            r = f(d)
            sec = time.time() - t0
            with open(pkl, "wb") as fh:
                pickle.dump((marks[s], r, sec, time.strftime("%Y-%m-%d %H:%M")), fh)
            print(f"  {tag} {s}: solved in {sec:.0f} s", flush=True)
        out[s] = r
    return out


def solve(p, tag, solvers, saved):
    return results(tag, {s: (lambda d, s=s: SOLVERS[s](p, d)) for s in solvers}, lambda s: _mark(s, p), saved)


def f1(solvers, saved):
    p = VBend(stroke=0.05, flow=[], mu=0.0)
    r = solve(p, "F1", solvers, saved)
    k_ex = 48 * p.E / (1 - p.nu ** 2) * (p.width * p.t ** 3 / 12) / p.W ** 3
    k = {}
    for s, x in r.items():
        on = x["stroke"] >= 0.2 * p.stroke
        k[s] = float((x["force"][on] * x["stroke"][on]).sum() / (x["stroke"][on] ** 2).sum())
    ok = check("F1", "elastic punch stiffness (N/mm)", k, k_ex, 3.0)
    ok &= check("F2", "elastic sheet after release (deg)", {s: x["angle_released"] for s, x in r.items()}, 180.0,
                0.05, absolute=True)
    return static("F1", r, 3.0, 0.05) and ok


def limit_load(p, angle):
    """Punch force (N) of a rigid-plastic sheet bent to `angle` (deg): two straight legs that turn about a hinge under
    the punch. A leg's lever arm runs from its contact with the die to the edge of the hinge: the line where it touches
    the punch tip or, as long as that is farther out, half a thickness from the punch's axis. (There the punch presses
    on the middle of the hinge, on the wedge that the legs squeeze out of it; that wedge rises by t/2 x the angle, so
    the punch travels this much less than the legs' ends do: upper-bound theorem. Up to 0.65 mm of this stroke.)

    Until 2026-12-25 the lever arm was the one between the two contact lines at every stroke, which is right at the end
    of it (356 N at 0.8 mm either way) and 5 % too long at 0.1-0.2 mm: both solvers lay 4-6 % above that formula there,
    and a finer mesh did not bring them closer."""
    phi = np.radians((180.0 - angle) / 2)
    M_p = 2 / math.sqrt(3) * p.flow[0][1] * p.width * p.t ** 2 / 4
    edge = np.maximum(p.t / 2, (p.Rp + p.t / 2) * np.sin(phi))
    return 2 * M_p * np.cos(phi) ** 2 / (p.W / 2 - (p.Rd + p.t / 2) * np.sin(phi) - edge)


def f3(solvers, saved):
    p = VBend(stroke=0.8, flow=[[0.0, 153.0], [1.0, 153.0]], mu=0.0)
    r = solve(p, "F3", solvers, saved)
    ok = True
    at = np.linspace(0.1, 0.8, 71)
    for s, x in r.items():
        F = np.interp(at, x["stroke"], x["force"]) / limit_load(p, np.interp(at, x["stroke"], x["angle"]))
        w = int(np.argmax(np.abs(F - 1)))
        print(f"  F3 {s}: force / limit load at 0.1, 0.2 .. 0.8 mm: {[round(float(v), 4) for v in F[::10]]}; "
              f"{x['force'][-1]:.1f} N at the full stroke", flush=True)
        ok &= check("F3", "punch force / limit load, mean 0.1-0.8 mm", {s: float(F.mean())}, 1.0, 4.0)
        ok &= check("F3", f"the same, worst point ({at[w]:.2f} mm)", {s: float(F[w])}, 1.0, 4.0)
    return static("F3", r, 4.0) and ok


def f4(solvers, saved):
    from solverstudio.modules.structural import model as sm, solvers as sv
    st = sm.StructStudy(name="Air bending", type="manufacturing",
                        material={"E": 210.0, "nu": 0.3, "density": 7850.0, "name": "DC04-like steel"})
    st.mfg = {"process": "airbend", "airbend": {"stroke": 2.0, "mu": 0.1, "jc": [153.0, 441.6, 0.416]}}
    names = [n for n in sv.available_for(st) if n in solvers]
    print("  F4 solvers:", names, flush=True)
    r = results("F4", {n: (lambda d, n=n: sv.run(n, st, None, d)) for n in names},
                lambda s: _mark(s, (st.mfg, st.material), "manufacturing/airbend.py"), saved)
    res = list(r.values())
    for x in res:
        for note in x.notes:
            print("  F4", note, flush=True)
    status, _nm, rows, _worst = sv.verdict(st, res)
    for k, vals, sp in rows:
        print(f"  F4 {k:40s} {[round(v, 3) if v is not None else None for v in vals]}  spread "
              f"{(sp or 0) * 100:.2f} %", flush=True)
    RESULTS.append({"case": "F4", "verdict": status, "rows": [(k, vals) for k, vals, _sp in rows]})
    print(f"  F4 verdict: {status}", flush=True)
    if len(solvers) < 2:                        # one solver by itself: it gave an answer, the verdict needs both
        return len(res) == 1
    return status == "verified" and len(names) == 2


def f5(solvers, saved):
    from solverstudio.modules.manufacturing import airbend
    if "OpenRadioss" not in solvers:
        print("  F5 is about OpenRadioss only: nothing to do", flush=True)
        return True
    p = VBend(stroke=0.8, flow=[[0.0, 153.0], [1.0, 153.0]], mu=0.0)
    r = results("F5", {"OpenRadioss": lambda d: vbend_rad.run(p, d, slow=0.1)}, lambda s: _mark(s, (p, "fast")),
                saved)["OpenRadioss"]
    why, _note = airbend.not_static(r)
    print(f"  F5 {r['force'][-1]:.1f} N, largest {r['force'].max():.1f} N; the program says: {why or 'static'}",
          flush=True)
    RESULTS.append({"case": "F5", "what": "a punch ten times too fast is refused", "why": why, "pass": bool(why)})
    return bool(why)


CASES = {"F1": f1, "F3": f3, "F4": f4, "F5": f5}

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    args = sys.argv[1:]
    unknown = [a for a in args if a not in CASES and a not in SOLVERS and a != "saved"]
    if unknown:
        sys.exit(f"unknown: {' '.join(unknown)} (cases {' '.join(CASES)}, solvers {' '.join(SOLVERS)}, saved)")
    cases = [c for c in CASES if c in args] or list(CASES)
    which = [s for s in SOLVERS if s in args] or list(SOLVERS)
    bad = []
    for c in cases:
        t0 = time.time()
        try:
            ok = CASES[c](which, "saved" in args)
        except Exception as e:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            ok = False
        print(f"{c}: {'PASS' if ok else 'FAIL'} ({time.time() - t0:.0f} s)", flush=True)
        if not ok:
            bad.append(c)
    part = "" if cases == list(CASES) and len(which) == 2 else f"_{'_'.join(cases + which)}"
    with open(os.path.join(OUT, f"bench_forming{part}.json"), "w") as fh:
        json.dump(RESULTS, fh, indent=1, default=str)
    print("FAILED: " + " ".join(bad) if bad else "ALL PASS" if not part else
          f"PASS, part of the benchmark only: {' '.join(cases)} with {' and '.join(which)}")
    sys.exit(1 if bad else 0)
