"""Impact / drop / dynamic: what the window says about a run, without running a solver (faults found 2026-12-25). Each
part fails on the program as it was before that day, except where "(held before)" is said: those pin a value that was
right.

  F  the SAE J211 / ISO 6487 filter: F1 its answer to sines against the exact one of the published filter - a 2-pole
     Butterworth run forward and then backward, coefficients from wd = 2 pi CFC 2.0775, wa = tan(wd T / 2) (public
     script https://raw.githubusercontent.com/eli-sesa/11A/master/nhtsa_data_analysis.py; the same procedure, bilinear
     transform, cut-off 5/3 of the class, no phase shift: https://www.dadisp.com/cfc1.htm; both read 2026-12-25), which
     gives |H(f)| = 1 / (1 + (tan(pi f T) / tan(wd T / 2))^4) - (held before); F2 a jump in the record's first sample is
     filtered like the same jump later on (it went through unfiltered: 1.6 times the unfiltered peak in a stored drop);
     F3 a pulse too short for the filter: said, with the unfiltered value; F4 a run that ends 0.003 ms after the push,
     twice, the second time with a ripple of 0.2 % on the momentum: the filter also looks 0.5 ms ahead, so its value is
     what the last samples make of it - it is left out of table and comparison, and that is said
  C  the comparison (crosscheck.evaluate on a written pair of runs): C1 the same run twice: VERIFIED, and the banner
     names what was not compared; C2-C5 one solver's von Mises stress, velocity, acceleration or contact force 30 % off:
     DIFFERENCES (it was VERIFIED); C6 0.5 % added mass is said in the banner; C7 the part breaks in one solver and
     holds in the other: DIFFERENCES (it was VERIFIED); C8 broken pieces that fly on as debris: not cross-checked after
     the first failure, but whether and when it breaks is compared; C10 a body on the floor and one that a load pushes:
     the rebound is the speed of everything, not what the floor alone gave (DIFFERENCES for two equal runs); C11 when
     only the largest value at a single point differs, the banner says so and what to do
  R  the run's own checks: R1 energy, R2 added mass read back from the solver's MASS column, R3 a run that ends on the
     floor, R4 one that never reached it, R5 hourglass; the limits are results.ENERGY_*, HOURGLASS_MAX, MASS_* (source
     there); R6 half of a body's elements are deleted while it flies on: no force and no acceleration comes from that,
     and the window says what the numbers cover. The history is written as the solver writes it (its part momentum
     counts deleted elements, its part mass does not: measured on the stored E1 run of tests/bench_impact_b5.py and
     asked again of a new run by the case `erode` of tests/bench_impact_ref.py). Until then the acceleration was the
     slope of p / m(t): 14,390 g shown for E1 instead of 4,915 g
  S  the check solver reads the study by itself: S1 a roller on opposite and on perpendicular faces, S2 a deck writer
     that gets a curve, the drop speed or a roller wrong is not followed, S3 a force on two faces: total, direction,
     shares by area, S4 sqrt(2 g h) for the lowest point and the centroid, upright and tilted, in the deck and in the
     check solver (held before in the deck; v = sqrt(2 g d) from rest, no air:
     https://en.wikipedia.org/wiki/Equations_for_a_falling_body); S5 "Velocity at impact": that speed at the touch (held
     before), one that the last bit of the fall already exceeds is refused with the least one that works
  D  the deck: D1 a floor that cuts through the part is refused; D2 step_for_mass: the step it proposes adds the share
     asked for; D3 a "Constant" displacement is called what it is
  M  the mesh: M1 two solids with one common CAD face (a cube split in two, BREP and STEP) get their own nodes and faces
     - bodies are never bonded (they were glued together there, and a load on that face acted on both)
  B  the solver's build: B1 the one the benchmarks ran on is recognised, any other is named in the run's checks

Limits: F1 0.1 % of full scale (round-off and the settling of the first periods), F2 1 % of the peak (the record before
the jump is taken as zero, exactly what the compared record holds), S2 1e-9 and S3, S4 1e-6 relative (closed formulas;
the mesh's coordinates carry round-off), D2 5 % of the share, M1 areas 1e-6.
Usage: check_impact_results.py [F] [C] [R] [S] [D] [M] [B]     (no argument: all)
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

from impactstudio import deck, materials, mesher, model as imod, results  # noqa: E402
from solverstudio.modules.impact import crosscheck, explicit  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "check_impact_results")
crosscheck_columns = ("X-MOMENTUM", "Y-MOMENTUM", "Z-MOMENTUM")            # of everything, as the solver writes them
OK = True


def check(name, good, text=""):
    global OK
    OK &= bool(good)
    print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)


def attempt(name, fn):
    """A part that cannot even be asked (an older program has no such function) is a failure of its own, not the end."""
    try:
        fn()
    except Exception as e:  # noqa: BLE001
        check(name, False, f"{type(e).__name__}: {str(e)[:200]}")


# ---------------------------------------------------------------------------------------------- a written run
def write_run(work, t, p, mass=2.0, vm=100.0, vel=3.0, ke=None, ie=None, ext=None, hg=None, m_run=None, imp=None,
              peeq=0.0, breaks=None):
    """The two files the results are read from: a time history with one or two bodies (p: name -> (nt, 3) N s) and one
    frame with two elements. mass: of each body (kg), one value or one for each time. breaks: the time at which the
    second element is deleted."""
    os.makedirs(work, exist_ok=True)
    for f in os.listdir(work):
        os.remove(os.path.join(work, f))
    n = len(t)
    col = {"time": t, "INTERNAL ENERGY": np.zeros(n) if ie is None else ie,
           "KINETIC ENERGY": np.ones(n) if ke is None else ke,
           "MASS": np.full(n, mass * len(p) if m_run is None else m_run),
           "EXTERNAL WORK": np.zeros(n) if ext is None else ext,
           "CONTACT ENERGY": np.zeros(n), "HOURGLASS ENERGY": np.zeros(n) if hg is None else hg}
    for name, q in p.items():
        for k, c in enumerate(("XMOM", "YMOM", "ZMOM")):
            col[f"{name:40s}  {c} "] = q[:, k]
        col[f"{name:40s}  MASS "] = np.full(n, mass)
        col[f"{name:40s}  ERODED "] = np.zeros(n) if breaks is None else 1.0 * (t >= breaks)
    for k, c in enumerate(crosscheck_columns):
        col[c] = sum(q[:, k] for q in p.values())
    if imp is not None:
        for k in range(3):
            col[f"floor                                              1 rigid_floor var {k + 1}"] = imp * (k == 2)
    with open(os.path.join(work, "modelT01.csv"), "w") as fh:
        fh.write(",".join(f'"{h}"' for h in col) + "\n")
        for i in range(n):
            fh.write(",".join(f"{v[i]:.9e}" for v in col.values()) + "\n")
    vec = "\n".join(["{0:g} 0 0"] * 5) + "\n"
    with open(os.path.join(work, "modelA001.vtk"), "w") as fh:
        fh.write("# vtk DataFile Version 3.0\nvtk output\nASCII\nDATASET UNSTRUCTURED_GRID\nFIELD FieldData 1\n"
                 f"TIME 1 1 double\n{t[-1]:g}\nPOINTS 5 float\n0 0 0\n1 0 0\n0 1 0\n0 0 1\n0 0 -1\nCELLS 2 10\n"
                 "4 0 1 2 3\n4 0 2 1 4\nCELL_TYPES 2\n10\n10\nPOINT_DATA 5\nVECTORS Velocity float\n" +
                 vec.format(vel) +
                 "VECTORS Displacement float\n" + vec.format(0.5) + "VECTORS Acceleration float\n" + vec.format(1.0) +
                 "VECTORS Contact_Forces float\n" + vec.format(0.1) + "CELL_DATA 2\n" + "".join(
                     f"SCALARS {q} {ty} 1\nLOOKUP_TABLE default\n{v:g}\n{w:g}\n" for q, ty, v, w in (
                         ("PART_ID", "int", 1, 1), ("EROSION_STATUS", "int", 1, int(breaks is None)),
                         ("3DELEM_Plastic_Strain", "float", peeq, peeq), ("3DELEM_Specific_Energy", "float", 1.0, 1.0),
                         ("3DELEM_Von_Mises", "float", vm * 1e-3, vm * 1e-3))))
    return results.TimeHistory.find(work)


def pulse(t, t0, width, impulse):
    """Momentum (N s) gained in a half-sine force pulse."""
    s = np.clip((t - t0) / width, 0.0, 1.0)
    return impulse * 0.5 * (1.0 - np.cos(np.pi * s))


def pair(work, width=1.0, own_breaks=None, debris=False, **other):
    """(the check solver's answer, the folder of OpenRadioss's) of two 2 kg bodies that push each other apart with a
    half-sine force of 6 N s; `other`: what OpenRadioss is to have different; own_breaks: when one of the check solver's
    two elements is deleted."""
    t = np.linspace(0, 4.0, 1601)
    a = np.outer(pulse(t, 1.0, 1.0, 6.0), [0, 0, 1.0])
    ke = np.full(len(t), 9.0)
    r = dict(t=t, impulse=np.zeros(len(t)), v_n=np.zeros(len(t)), ke=ke, ie=0 * ke + 1.0,
             momentum=np.stack([a, -a], axis=1),
             bodies=["Left", "Right"], body_mass=np.array([2.0, 2.0]), mass=4.0, extended=True, floor=False,
             disp_peak=0.5, peeq_max=0.0, eroded=np.zeros(len(t)) if own_breaks is None else 1.0 * (t >= own_breaks),
             n_elements=2, erosion_modelled=False, debris=debris,
             v0=np.zeros(3), normal=np.array([0, 0, 1.0]), vm_max=100.0, vel_peak=3.0, vm_floor=0.2, vm_step=101.0,
             t_vm_step=2.0, energy_balance=0 * t, n_self=0, info="written pair", g_n=0.0,
             t_fail=np.array([np.nan, np.nan if own_breaks is None else own_breaks]))
    b = np.outer(pulse(t, 1.5 - width / 2, width, 6.0), [0, 0, 1.0])
    write_run(work, t, {"Left": b, "Right": -b}, ke=ke, ie=0 * ke + 1.0, **other)
    return r, work


# ---------------------------------------------------------------------------------------------- F filter
def part_f():
    dt, worst, rows = 1e-5, 0.0, []
    for cfc in (180, 600, 1000):
        wa = math.tan(2 * math.pi * cfc * 2.0775 * dt / 2)
        for rel in (0.1, 0.5, 1.0, 5 / 3, 3.0, 6.0):
            f = rel * cfc
            n = int(max(40 / f, 0.05) / dt)
            t = np.arange(n) * dt
            y = results.cfc_filter(np.sin(2 * math.pi * f * t), dt, cfc)
            mid = slice(n // 4, 3 * n // 4)
            c, s = np.cos(2 * math.pi * f * t[mid]), np.sin(2 * math.pi * f * t[mid])
            (gs, gc), *_ = np.linalg.lstsq(np.stack([s, c], axis=1), y[mid], rcond=None)
            exact = 1.0 / (1.0 + (math.tan(math.pi * f * dt) / wa) ** 4)
            worst = max(worst, abs(gs - exact), abs(gc))
            if cfc == 1000:
                rows.append(f"{f:.0f} Hz {gs:.4f} ({exact:.4f})")
    check("F1 filter on sines, gain (exact), CFC 1000", worst < 1e-3, ", ".join(rows) +
          f"; CFC 180, 600 and 1000: largest error {worst:.1e}, no phase shift")
    n0, x = 4000, np.r_[8.0, 4.0, 2.0, np.ones(1997) * 0.5]
    y, late = results.cfc_filter(x, 1e-6, 1000), results.cfc_filter(np.r_[np.zeros(n0), x], 1e-6, 1000)[n0:]
    check("F2 a jump in the first sample", abs(y.max() - late.max()) < 0.01 * late.max(),
          f"peak {y.max():.4f}, the same record with nothing before it {late.max():.4f}")
    from impactstudio.gui import results_ui
    t = np.linspace(0, 2.0, 2001)
    said = {}
    for w in (0.1, 2.0):
        p = np.outer(pulse(t, 0.0 if w > 1 else 0.5, w, 2.0), [0, 0, 1.0])
        th = write_run(os.path.join(OUT, "f3"), t, {"Part": p})
        said[w] = (results_ui.short_pulse_note(th), {r_[0]: r_[1] for r_ in results_ui.history_peaks(th)})
    exact = {w: 2.0 * math.pi / (2 * w) * 1000.0 / 2.0 / 9.80665 for w in said}          # J pi / (2 T) / m, g
    raw = {w: next(v for k, v in said[w][1].items() if "unfiltered" in k) for w in said}
    check("F3 peak g of a 0.1 ms pulse: the unfiltered value is shown and the filter's cut is said; not for 2 ms",
          "too quickly" in said[0.1][0] and not said[2.0][0] and all(abs(raw[w] / exact[w] - 1) < 0.01 for w in raw),
          "; ".join(f"{w:g} ms: exact {exact[w]:.1f} g, unfiltered {raw[w]:.1f} g, CFC 1000 "
                    f"{next((v for k, v in said[w][1].items() if 'CFC' in k), math.nan):.1f} g" for w in said))
    t = np.linspace(0, 0.028, 1001)
    p = pulse(t, 0.005, 0.02, 2.0)
    d = os.path.join(OUT, "f4")
    r, _w = pair(d)
    r = dict(r, t=t, momentum=p[:, None, None] * np.array([0, 0, 1.0]), bodies=["Part"], body_mass=np.array([2.0]),
             mass=2.0, impulse=0 * t, v_n=0 * t, ke=0 * t + 9.0, ie=0 * t + 1.0, eroded=0 * t, energy_balance=0 * t)
    th = write_run(d, t, {"Part": np.outer(p + 0.004 * np.sin(2 * math.pi * t / 0.004), [0, 0, 1.0])}, ke=0 * t + 9.0,
                   ie=0 * t + 1.0)
    filtered = [float(np.linalg.norm([results.cfc_filter(np.gradient(q / 2.0, t) / (results.G), t[1] * 1e-3, 1000)],
                                     axis=0).max()) for q in (p, p + 0.004 * np.sin(2 * math.pi * t / 0.004))]
    s, rows, _i = crosscheck.evaluate(r, d)
    shown = [q[0] for q in results_ui.history_peaks(th)]
    check("F4 a run that ends too early for the filter: its value left out and said, the forces compared",
          s == "verified" and not any("CFC" in q for q in shown + [q[0] for q in rows]) and
          "ends too early" in results_ui.short_pulse_note(th) and any(q[0].startswith("Peak force on") for q in rows),
          f"{s}; the filter would give {filtered[0]:.0f} and {filtered[1]:.0f} g; shown: " + ", ".join(shown))


# ---------------------------------------------------------------------------------------------- C comparison
def part_c():
    from impactstudio.gui.results_ui import _cross_html
    d = os.path.join(OUT, "c")
    c = crosscheck.evaluate(*pair(d))
    html = _cross_html(c)[0]
    check("C1 the same run twice: VERIFIED, and what was not compared is named", c[0] == "verified" and
          "Not compared" in html and "single points" in html.split("Not compared")[1] and
          "stress" not in html.split("Not compared")[1], f"{c[0]}; ...{html[-150:]}")
    for tag, what, kw, need in (
            ("C2", "von Mises stress 30 % higher", dict(vm=130.0), "Peak von Mises"),
            ("C3", "velocity 30 % higher", dict(vel=3.9), "Peak velocity"),
            ("C4", "the same push in 70 % of the time: acceleration", dict(width=0.7), "Peak acceleration of Left"),
            ("C5", "the same push in 70 % of the time: force", dict(width=0.7), "Peak force on Right")):
        s, rows, _i = crosscheck.evaluate(*pair(d, **kw))
        hit = [r_ for r_ in rows if r_[0].startswith(need)]
        check(f"{tag} {what}: DIFFERENCES", s == "disagree" and hit and hit[0][3] > hit[0][4],
              f"{s}; " + (f"{hit[0][0]}: {hit[0][1]:.4g} and {hit[0][2]:.4g}" if hit else "no such row: "
                          + ", ".join(r_[0] for r_ in rows)))
    s, rows, info = crosscheck.evaluate(*pair(d, m_run=4.02))
    check("C6 0.5 % added mass is said", s == "verified" and "added mass" in _cross_html((s, rows, info))[0],
          info.replace("\n", " | "))
    got = [crosscheck.evaluate(*pair(d, breaks=a, own_breaks=b))[0] for a, b in ((1.5, None), (None, 1.5), (1.5, 1.51))]
    check("C7 it breaks in one solver only: DIFFERENCES; in both at the same time: VERIFIED",
          got == ["disagree", "disagree", "verified"], ", ".join(got))
    got = [crosscheck.evaluate(*pair(d, breaks=1.5, own_breaks=b, debris=True)) for b in (1.51, 1.9, None)]
    html = _cross_html(got[0])[0]
    check("C8 with debris: not cross-checked, the time of the first failure beside it; DIFFERENCES when that is off",
          [g[0] for g in got] == ["unsupported", "disagree", "disagree"] and "First element deleted" in html and
          "debris" in html and "NOT CROSS-CHECKED" in html, ", ".join(g[0] for g in got) + f"; {got[0][2]}")
    r, work = pair(d)
    said = ["high-accuracy" in _cross_html(crosscheck.evaluate(dict(r, hq=q), work))[0] for q in (True, False)]
    check("C9 high-accuracy elements, which the check solver does not have, are said; not for standard ones",
          said == [True, False], str(said))
    # a 2 kg body falls on the floor at 2 m/s and gets 6 N s there, a load gives another 2 kg body 5 N s
    t = r["t"]
    fall, load = -4.0 + pulse(t, 1.0, 1.0, 6.0), pulse(t, 0.0, 2.0, 5.0)
    p = {"Falling": np.outer(fall, [0, 0, 1.0]), "Pushed": np.outer(load, [0, 0, 1.0])}
    r2 = dict(r, floor=True, v0=np.array([0, 0, -2.0]), impulse=fall + 4.0, v_n=(fall + load) / 4.0,
              bodies=list(p), momentum=np.stack(list(p.values()), axis=1))
    write_run(work, t, p, ke=r["ke"], ie=r["ie"], imp=fall + 4.0)
    s, rows, _i = crosscheck.evaluate(r2, work)
    back = next((q for q in rows if q[0].startswith("Rebound")), ("no rebound row", math.nan, math.nan))
    check("C10 the rebound with a second, pushed body: the speed of everything together", s == "verified" and
          abs(back[1] - 1.75) < 1e-6 and abs(back[2] - 1.75) < 1e-6, f"{s}; {back[0]} {back[1]:.4g} / {back[2]:.4g}, "
          "exact 1.75")
    said = ["single point differs" in _cross_html(crosscheck.evaluate(*pair(d, **kw)))[0]
            for kw in (dict(vm=130.0), dict(vm=130.0, vel=3.9), dict(vm=130.0, width=0.7), {})]
    check("C11 only the peak at a single point differs: said; not when a force differs too, not when all agrees",
          said == [True, True, False, False], str(said))


# ---------------------------------------------------------------------------------------------- R the run's own checks
def part_r():
    d, t = os.path.join(OUT, "r"), np.linspace(0, 1.0, 1001)
    p = {"Part": np.outer(np.ones(len(t)), [0, 0, 1.0])}
    down = pulse(t, 0.2, 0.4, 4.0)

    def bad(true=2.0, floor=False, **kw):
        return " ".join(s for ok, s in results.run_checks(write_run(d, t, p, **kw), true, floor) if not ok)
    lose = [bad(ke=1.0 - x * t) for x in (0.01, 0.08, 0.3)]
    gain = bad(ke=1.0 + 0.03 * t)
    work = bad(ke=1.0 + 0.5 * t, ext=0.5 * t)
    check("R1 energy: 1 % lost is good, 8 % is said, 30 % and 3 % out of nowhere too, work of a load is no fault",
          not lose[0] and "Energy" in lose[1] and "do not use" in lose[2] and "Energy" in gain and not work, lose[1])
    mass = [bad(m_run=2.0 * (1 + x)) for x in (0.0, 0.004, 0.02, 0.6)]
    check("R2 added mass: 0.4 % fine, 2 % said, 60 % said to be wrong",
          not mass[0] and not mass[1] and "2 %" in mass[2] and
          "60 %" in mass[3] and "wrong" in mass[3], mass[3])
    pressed = bad(floor=True, imp=np.where(t < 0.4, 0.0, (t - 0.4) * 5.0))
    away = bad(floor=True, imp=down)
    check("R3 the run ends while the part is still pressed on the floor", "still pressed" in pressed and not away,
          pressed)
    miss = bad(floor=True, imp=0 * t)
    check("R4 the part never reached the floor", "did not reach" in miss, miss)
    hg = bad(hg=0.2 * t, ke=1.0 - 0.2 * t)
    check("R5 hourglass energy 20 %", "Hourglass" in hg, hg)
    from impactstudio.gui import results_ui
    t = np.linspace(0, 4.0, 1601)
    push = {"Part": np.outer(pulse(t, 0.5, 2.0, 6.0), [0, 0, 1.0])}
    whole, half = (results_ui.history_peaks(write_run(d, t, push, mass=m)) for m in (2.0, np.where(t < 3.0, 2.0, 1.0)))
    exact = 6.0 * math.pi / (2 * 2.0) * 1000.0 / 2.0 / 9.80665                      # half sine: J pi / (2 T) / m, in g
    said = results_ui.broken_note(results.TimeHistory.find(d))
    check("R6 elements are deleted after the push: the same peaks as without", len(half) == len(whole) == 2 and all(
        abs(b[1] / a[1] - 1) < 1e-9 for a, b in zip(whole, half)) and abs(whole[0][1] / exact - 1) < 1e-3 and
        "50 % of Part" in said, f"exact {exact:.1f} g; whole {whole[0][1]:.1f} and {whole[1][1]:.1f} g, "
        f"half deleted {half[0][1]:.1f} and {half[1][1]:.1f} g; {said}")


# ---------------------------------------------------------------------------------------------- S check solver's own
# reading
def box(dims, size):
    w = os.path.join(OUT, "box_" + "_".join(f"{v:g}" for v in dims))
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": dict(zip("xyz", dims)), "scale_to_mm": 1.0}, "mesh", size,
                          0.5, w)
    P, f = m.nodes, {}
    for k in m.faces:
        c = P[np.unique(m.face_nodes([k]))]
        ax = int(np.argmin(np.ptp(c, axis=0)))
        f["xyz"[ax] + ("-" if c[0, ax] < P[:, ax].mean() else "+")] = k
    return m, f


def study(m, dims, kind="dynamic", **kw):
    st = imod.Study(name="t", type=kind)
    st.geometry = imod.Geometry(kind="box", dims=dict(zip("xyz", dims)))
    st.bodies = [imod.BodySetup(tag=m.bodies[0], name="Part",
                                material=materials.get("Rigid-ish steel (elastic)").to_dict())]
    st.run = imod.RunSettings(end_time_ms=0.1, frames=10, self_contact=False)
    for k, v in kw.items():
        setattr(st, k, v)
    return st


def part_s():
    dims = (20.0, 10.0, 40.0)
    m, f = box(dims, 5.0)
    push = [imod.Load(kind="pressure", faces=[f["z+"]], value=10.0, name="push")]

    def rollers():
        md = explicit._setup(study(m, dims, loads=push, fixtures=[
            imod.Fixture(kind="roller", faces=[f["x-"], f["x+"], f["y-"]], name="three faces")]), m)
        X = md.X
        want = np.stack([(np.abs(X[:, 0] - X[:, 0].min()) < 1e-6) | (np.abs(X[:, 0] - X[:, 0].max()) < 1e-6),
                         np.abs(X[:, 1] - X[:, 1].min()) < 1e-6, np.zeros(len(X), bool)], axis=1)
        check("S1 one roller on two opposite faces and a perpendicular one", np.array_equal(md.fix, want),
              f"{int(md.fix.sum())} held directions, {int(want.sum())} expected")
    attempt("S1 one roller on two opposite faces and a perpendicular one", rollers)

    def wrong_deck():
        """The deck writer's own helpers are made wrong for a moment; what the check solver sets up must not move."""
        st = study(m, dims, loads=[imod.Load(kind="force", faces=[f["z+"]], value=1000.0, direction=[0, 0, -1.0],
                                             curve="ramp_hold", rise_ms=0.05, name="F")],
                   fixtures=[imod.Fixture(kind="roller", faces=[f["x-"]], name="r")])
        drop = study(m, dims, "drop", drop=imod.DropSetup(height_mm=500.0))
        was = {k: getattr(deck, k) for k in ("_curve_points", "resolve_drop", "roller_axes", "_area_weights",
                                             "_face_normal")}
        try:
            deck._curve_points = lambda *a, **k: [(0.0, 0.5), (1e30, 0.5)]
            deck.resolve_drop = lambda s, me: tuple(v * 0.5 if k == 2 else v for k,
                                                    v in enumerate(was["resolve_drop"](s, me)))
            deck.roller_axes = lambda *a, **k: {1: [f["x-"]]}
            deck._face_normal = lambda *a, **k: np.array([0.0, 1.0, 0.0])
            deck._area_weights = lambda *a, **k: tuple(q * w for q, w in zip(was["_area_weights"](*a, **k), (1, 2.0)))
            md, dr = explicit._setup(st, m), explicit._setup(drop, m)
        finally:
            for k, v in was.items():
                setattr(deck, k, v)
        x = np.zeros_like(md.X)
        nodes, fvec, fn = md.forces[0]
        x[nodes] = fvec * (fn(0.025) if callable(fn) else np.interp(0.025, *fn))
        total = x.sum(axis=0) * 1000.0                      # at half the rise: half of 1000 N
        v = float(np.linalg.norm(dr.v0[0]))
        hit = math.sqrt(2 * 9.80665 * 0.5)
        gap = 0.01 + max(drop.drop.gap_mm, 0.0)
        want = math.sqrt(hit ** 2 - 2 * 9.80665 * gap * 1e-3)
        check("S2 a deck writer that is wrong is not followed", np.allclose(total, [0, 0, -500.0], atol=1e-6) and
              abs(v / want - 1) < 1e-9 and md.fix[:, 0].any() and not md.fix[:, 1].any(),
              f"force at half the rise {np.round(total, 3).tolist()} N (right: -500 along Z), drop starts at "
              f"{v:.5f} m/s "
              f"(right: {want:.5f}), roller holds X {bool(md.fix[:, 0].any())}, Y {bool(md.fix[:, 1].any())}")
    attempt("S2 a deck writer that is wrong is not followed", wrong_deck)

    def shares():
        d = np.array([1.0, 2.0, -2.0]) / 3.0
        md = explicit._setup(study(m, dims, loads=[imod.Load(kind="force", faces=[f["x+"], f["z+"]], value=900.0,
                                                             direction=list(d), name="F")]), m)
        nodes, fvec, _fn = md.forces[0]
        tot = fvec.sum(axis=0) * 1000.0
        # the moment of the shares about the origin: that of the two faces' areas (10 x 40 and 20 x 10) at their centres
        mom = np.cross(md.X[nodes], fvec).sum(axis=0) * 1000.0
        cen = md.X.min(0) + np.array(dims) / 2
        cx, cz = cen + [dims[0] / 2, 0, 0], cen + [0, 0, dims[2] / 2]
        want = np.cross((400.0 * cx + 200.0 * cz) / 600.0, 900.0 * d)
        check("S3 a slanted force on two faces: total and moment", np.allclose(tot, 900.0 * d, rtol=1e-9) and
              np.allclose(mom, want, atol=1e-6 * 900 * 40), f"{np.round(tot, 6).tolist()} N, moment "
              f"{np.round(mom, 3).tolist()} N mm, exact {np.round(want, 3).tolist()}")
    attempt("S3 a slanted force on two faces: total and moment", shares)

    def height():
        worst, rows = 0.0, []
        for gdir in ([0, 0, -1.0], [1.0, 0, -1.0]):
            for frm in ("lowest", "centroid"):
                st = study(m, dims, "drop", drop=imod.DropSetup(height_mm=300.0, height_from=frm, gravity_dir=gdir,
                                                                gap_mm=2.0))
                g = np.array(gdir) / np.linalg.norm(gdir)
                half = float(np.abs(g) @ np.array(dims)) / 2.0         # centroid above the lowest point: by symmetry
                h = 300.0 - (half if frm == "centroid" else 0.0)
                want = math.sqrt(2 * 9.80665 * h * 1e-3)
                got = []
                for v0, pt, nrm in ((lambda q: (q[2], q[0], q[1]))(deck.resolve_drop(st, m)),
                                    (lambda md: (float(np.linalg.norm(md.v0[0])), md.floor[0], md.floor[1]))(
                                        explicit._setup(st, m))):
                    gap = float(((m.nodes - pt) @ nrm).min())
                    got.append(math.sqrt(v0 ** 2 + 2 * 9.80665 * gap * 1e-3))
                worst = max(worst, max(abs(q / want - 1) for q in got))
                rows.append(f"{frm} {h:.2f} mm: {got[0]:.6f} / {got[1]:.6f} m/s (exact {want:.6f})")
        check("S4 speed at the touch, deck / check solver", worst < 1e-6, "; ".join(rows))
    attempt("S4 speed at the touch, deck / check solver", height)

    def entered():
        rows, worst = [], 0.0
        for v, gap in ((4.0, 0.0), (0.5, 5.0), (40.0, 2.0)):
            st = study(m, dims, "drop", drop=imod.DropSetup(use_velocity=True, impact_velocity=v, gap_mm=gap,
                                                            gravity_dir=[1.0, 0, -1.0]))
            pt, _n, v0, _g = deck.resolve_drop(st, m)
            md = explicit._setup(st, m)
            got = [math.sqrt(s ** 2 + 2 * 9.80665 * 1e-3 * float(((m.nodes - q) @ n).min())) for s, q, n in
                   ((v0, pt, _n), (float(np.linalg.norm(md.v0[0])), md.floor[0], md.floor[1]))]
            worst = max(worst, max(abs(q / v - 1) for q in got))
            rows.append(f"{v:g} m/s: {got[0]:.6f} / {got[1]:.6f}")
        st = study(m, dims, "drop", drop=imod.DropSetup(use_velocity=True, impact_velocity=0.2, gap_mm=5.0))
        try:
            deck.resolve_drop(st, m)
            said = ""
        except deck.DeckError as e:
            said = str(e)
        least = math.sqrt(2 * 9.80665 * 5.01e-3)
        check("S5 'Velocity at impact': the speed at the touch, deck / check solver", worst < 1e-6 and
              "too low" in said and f"{math.ceil(least * 1000) / 1000:.3f} m/s" in said, "; ".join(rows) + "; " + said)
    attempt("S5 'Velocity at impact': the speed at the touch, deck / check solver", entered)


# ---------------------------------------------------------------------------------------------- D deck
def part_d():
    dims = (20.0, 10.0, 40.0)
    m, f = box(dims, 5.0)
    zmin = float(m.nodes[:, 2].min())
    out = {}
    for name, z in (("under", zmin - 0.01), ("through", zmin + 8.0)):
        st = study(m, dims, "impact", floor=imod.Floor(enabled=True, point=[0, 0, z], normal=[0, 0, 1.0]))
        st.bodies[0].initial_velocity = [0, 0, -2.0]
        try:
            deck.write(st, m, os.path.join(OUT, "deck"))
            out[name] = ""
        except deck.DeckError as e:
            out[name] = str(e)
    check("D1 a floor through the part is refused, one under it is not", not out["under"] and "8 mm" in out["through"]
          and "cuts through" in out["through"], out["through"] or "written without a word")

    def share():
        st, rows = study(m, dims), []
        for s in (0.01, 0.10):
            st.run.mass_scaling_dt_ms = deck.step_for_mass(st, m, s)
            rows.append(deck.timestep_plan(st, m)["added_mass_frac"] / s)
        check("D2 the step proposed adds the mass asked for", all(0.95 < q <= 1.0 + 1e-9 for q in rows),
              ", ".join(f"{q:.5f}" for q in rows) + " of 1 % and 10 %")
    attempt("D2 the step proposed adds the mass asked for", share)

    def label():
        a, b = imod.curve_label("displacement", "constant"), imod.curve_label("velocity", "constant")
        pts = deck._curve_points("ramp", 0.5, 2.0)
        check("D3 a constant displacement is called a steady motion", "end of the run" in a and b == "Constant",
              f"{a!r}; "
              f"a velocity: {b!r}; the deck's curve {pts[:2]}")
    attempt("D3 a constant displacement is called a steady motion", label)


# ---------------------------------------------------------------------------------------------- M mesh, B build
def part_m():
    from solverstudio.core.runctl import run as _run
    code = ("import gmsh,sys\ngmsh.initialize()\ngmsh.option.setNumber('General.Terminal',0)\no=gmsh.model.occ\n"
            "o.addBox(0,0,0,10,10,10)\no.addBox(0,0,10,10,10,10)\no.fragment([(3,1)],[(3,2)])\no.synchronize()\n"
            "print('faces:%d;' % len(gmsh.model.getEntities(2)),flush=True)\ngmsh.write(sys.argv[1])\n"
            "gmsh.finalize()\n")
    for ext in ("brep", "step"):
        path = os.path.join(OUT, f"split.{ext}")
        q = _run([sys.executable, "-c", code, path], capture_output=True, text=True, timeout=120)
        rows, good = [], "faces:11;" in q.stdout                  # 6 + 6, one common (the STEP writer prints as well)
        rows.append(f"the file has {q.stdout.partition('faces:')[2].partition(';')[0] or '?'} faces")
        ms = {mode: mesher.run_mesher({"kind": "file", "path": path, "dims": {}, "scale_to_mm": 1.0}, mode, 5.0, 0.5,
                                      os.path.join(OUT, f"split_{ext}")) for mode in ("tess", "mesh")}
        for mode, m in ms.items():
            P, own = m.nodes, []
            for b in m.bodies:
                fc = [f for f, w in m.face_body if w == b]
                t = m.face_tris(fc)
                own.append(set(t.ravel().tolist()) | set(m.tets[m.tet_body == b].ravel().tolist()))
                c = P[t.ravel()]
                mid = 0.5 * (c.min(0) + c.max(0))
                n = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])
                out = ((P[t].mean(1) - mid) * n).sum(1)
                good &= len(fc) == 6 and abs(m.face_area(fc) - 600.0) < 6e-4 and (mode == "tess" or
                                                                                  bool((out > 0).all()))
                rows.append(f"{len(fc)} faces, {m.face_area(fc):.3f} mm2")
            both = len(own[0] & own[1])
            good &= len(m.bodies) == 2 and both == 0
            rows.append(f"{both} common nodes ({mode})")
        good &= ms["tess"].face_body.tolist() == ms["mesh"].face_body.tolist()
        check(f"M1 {ext}: two cubes with a common CAD face", good, "; ".join(rows))


def part_b():
    from types import SimpleNamespace as NS
    from impactstudio import solver
    from impactstudio.gui import results_ui
    root, other = solver.find_install(), os.path.join(OUT, "build")
    os.makedirs(os.path.join(other, "exec"), exist_ok=True)
    for n in ("starter_win64.exe", "engine_win64.exe"):
        with open(os.path.join(other, "exec", n), "wb") as fh:
            fh.write(b"another build")
    t = np.linspace(0, 1.0, 101)
    said = []
    for r_ in (root, other):
        d = os.path.join(OUT, "b")
        th = write_run(d, t, {"Part": np.outer(np.ones(len(t)), [0, 0, 1.0])})
        with open(os.path.join(d, solver.BUILD_FILE), "w", encoding="utf-8") as fh:
            fh.write('{"tested": %s}' % ("true" if solver.is_tested_build(r_) else "false"))
        win = NS(th=th, mesh=None, study=NS(type="impact", floor=NS(enabled=False)), workdir=lambda: d)
        said.append(" ".join(s for ok, s in results_ui.run_checks_of(win) if not ok))
    check("B1 the tested build is recognised, another one is named", solver.is_install(other) and
          not said[0] and "another build" in said[1], said[1])


def main(args):
    parts = {"F": part_f, "C": part_c, "R": part_r, "S": part_s, "D": part_d, "M": part_m, "B": part_b}
    os.makedirs(OUT, exist_ok=True)
    for k in [a for a in args if a in parts] or list(parts):
        attempt(k, parts[k])
    print("ALL PASS" if OK else "SOME FAIL", flush=True)
    return 0 if OK else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
