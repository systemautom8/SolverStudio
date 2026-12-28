"""Impact, drop and dynamic studies against exact answers and a published one: OpenRadioss and the check solver, each
judged by itself, through the program's own path (mesher, study, deck, solver, results reader, crosscheck.evaluate).

  pulse    a half-sine pressure pulse (100 MPa, 0.01 ms) runs down a steel bar whose long faces cannot move sideways
           (one Roller on all four) to its far end (Fix Z), where the stress doubles: von Mises stress in every element
           and frame, its peak, velocity, displacement, energies, force on the body, acceleration
  loads    all four time curves at once, two as forces and two as pressures, on a bar held by Fix X, Fix Y and Fixed:
           end displacement
  bars     two equal bars meet: force, duration, stress, momentum, energies, acceleration (unfiltered and CFC 1000)
  drop     a bar falls 1 m onto its end (drop study): height from the lowest point (the bar as an STL file in inches),
           and from the centroid with gravity at 45 degrees (STEP); speed, floor force, duration, impulse, rebound,
           stress, specific energy
  striker  a heavy block hits a bar held at its far end ("a mass on a spring-like bar"): the published table
  hertz    an elastic ball falls on the rigid floor: force, duration, rebound, peak g through the CFC 1000 filter
  tube     a thick tube under slow internal pressure: stress field and widening (pressure on curved faces)
  parts    eighteen small bodies in one study, each with a closed answer: prescribed velocity and displacement with
           every time curve, a slanted force with every time curve, pressure all round a ball, friction on the floor and
           between bodies, touching bodies that must not stick together
  turn     pressure on one arm of a free L: it turns, and the pressure turns with the face
  flight   free flight with an oblique speed and gravity along an oblique direction; an excluded body is not there
  self     the two arms of a fork hit each other: the same as one arm hitting a rigid wall in the plane of symmetry
  erode    a heavy block eats into a free column, layer by layer: what still stands must not get inside the block, and
           the momentum of both together must not change; as a control the deck of before 2026-12-24 (contact on the
           outside faces only) is run too and must fail the first of these. And what the solver's history counts once
           elements are gone: in a body's momentum every element, in its mass the standing ones - the program's
           acceleration of a body rests on that (results.TimeHistory.body_acceleration). With debris on: the particles
           carry the mass and the momentum of what broke off
  scaling  the mass the solver adds: read back from its results, against the momentum at the start of a flight with a
           known speed; never more than the plan the window shows
  frames   few saved frames miss the stress peak: said, with the value

Exact answers. Bar in uniaxial strain: modulus M = E (1 - nu) / ((1 + nu)(1 - 2 nu)), speed c = sqrt(M / rho)
(Wikipedia, "P-wave modulus", https://en.wikipedia.org/wiki/P-wave_modulus, conversion table row (E, nu)); a bar that is
free sideways with nu = 0: M = E. Stress and speed of a wave: sigma = rho c v; it comes back from a fixed end with its
sign and doubles there, from a free end with the opposite sign (the reflections as sums over images: fields() below).
Von Mises stress in uniaxial strain: sigma (1 - 2 nu) / (1 - nu). A bar that hits a rigid surface at v0 stays for
2 L / c with the force rho c v0 A = v0 sqrt(E rho) A and leaves with v0: S. Utku, "On the Impact Induced Stress Waves in
Long Bars", JPL Technical Report 32-932 (1966), pp. 4-7,
https://ntrs.nasa.gov/api/citations/19660021496/downloads/19660021496.pdf; A. Mota, D. Koliesnikova, I. Tezaur, J. Hoy,
arXiv:2311.05643 (2023), eq. 25-26, https://ar5iv.labs.arxiv.org/html/2311.05643. Two equal bars: each sees the other as
a rigid wall that it meets at v0 / 2.
Striker: A. Hamdani, P. Pankaj, "A Closed-Form Solution of Drop Test on an Elastic Bar", EasyChair Preprint 5868 (2021),
https://easychair.org/publications/preprint/H5PS: eq. 1-3, 6 (the force at the struck end is the wave going down plus
the one that went down 2 L / c before) and Table 2 (12 mm bar, 10.6 mm diameter, 531 MPa, 1310 kg/m^3, impactor 26.62 g;
at 1.40 m/s 0.545 kN, 0.253 ms). striker_exact() integrates the same equation and gives the four rows of the table
(0.544, 0.385, 0.272, 0.171 kN; 0.253 ms): checked below before anything is run.
Hertz: A. He, J. S. Wettlaufer, "Hertz beyond expectations", arXiv:1306.4952v2 (2013), eq. 1a
T = 2.8683 (M^2 / (R V E*^2))^(1/5); force F = 4/3 E* sqrt(R) d^1.5 (Wikipedia, "Contact mechanics"), so M d'' = -F(d)
gives the whole pulse. The law itself leaves out terms of the order of (contact radius / ball radius)^2 = 2 % here.
Tube: Lame, radial A - B / r^2, hoop A + B / r^2, A = p a^2 / (b^2 - a^2), B = A b^2 (Wikipedia, "Cylinder stress"),
long tube (both ends on Rollers): axial 2 nu A; the pressure rises over 22 periods of the tube's own breathing (0.036
ms), which leaves up to 0.7 % of vibration. A free fall from h: v = sqrt(2 g h) (Wikipedia, "Equations for a falling
body"). Uniform pressure on any body: stress -p everywhere, strain -p / (3 K) in every direction (it satisfies
equilibrium and the surface load by itself). Rigid motion: Newton's laws.

Limits, set on 2026-12-25 before the first run:
  3 %  displacement, speed, momentum, impulse, energy, duration - as tests/bench_impact_b5.py (2026-12-14): what the
       finest mesh here (12 to 24 elements per wave length) must reach for a number that is read off a design
  5 %  stress, force and acceleration: derivatives of the motion, one order less accurate on the same mesh; 5 % does not
       change whether a part with a usual safety factor holds. The ball too: the law itself is good to about 2 %
  1 %  the small bodies of `parts`, 0.1 % in `flight`: the exact motion is one the elements can carry exactly, only the
       time steps and the six digits of the result files stand between; friction 3 % (the bodies also vibrate)
  3 %  `turn`: both solvers put the mass into the nodes, which makes a coarse body harder to turn (by about h^2 / 10 per
       unit of mass and axis for elements of size h): this error must go away with the mesh
  0.1 % the mass read back (six digits in the file)
  10 % of an element: how far the standing part of `erode` may be inside the block. The force that a contact needs there
       (some 500 MPa on steel, 200 GPa) presses the faces 0.3 % of an element into each other; a layer that is not held
       at all goes in by whole elements. Its momentum 1 %
Every limit holds on the finest mesh; and no error may be larger there than on the coarsest one, unless it is below 1 %
(there the reading decides: frame times, element centres). "shown": printed, not judged, with the reason in the text.
Also asked of every case: the application's own verdict is VERIFIED and its checks of the run find nothing. Two
exceptions where the opposite is right (2026-12-25, after the first runs, from the exact answers): in `bars`
OpenRadioss's largest stress and speed at a single point of the contact are far off (shown with their numbers): there
DIFFERENCES is asked for, for these two rows alone and with the sentence that explains them; in `parts` one body is
pressed on the floor to the end.

Usage: bench_impact_ref.py [case ...]     (no argument: all)
"""
import math
import os
import shutil
import sys
import threading
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

from impactstudio import deck, materials, mesher, model as imod, results, solver  # noqa: E402
from solverstudio.modules.impact import crosscheck, explicit  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "impact_ref")
G0 = 9.80665
LIM, SLIM, TINY = 0.03, 0.05, 0.01
OR, CK = "OpenRadioss", "check"


# ------------------------------------------------------------------------------------------- running and judging
def metal(name, E, nu, rho):
    """An elastic material (GPa, kg/m^3)."""
    return materials.Material(name, rho, E, nu, 0.0, 0.0, 0.0, category="Test")


STEEL = metal("Benchmark steel", 210.0, 0.3, 7850.0)
STEEL0 = metal("Benchmark steel, no lateral strain", 210.0, 0.0, 7850.0)


def cad(work, name, body, ext="step"):
    """A CAD file written by gmsh in a child process; `body` uses occ = gmsh.model.occ."""
    os.makedirs(work, exist_ok=True)
    path = os.path.join(work, f"{name}.{ext}")
    code = ("import gmsh,math,sys\ngmsh.initialize()\ngmsh.option.setNumber('General.Terminal',0)\n"
            "gmsh.model.add('b')\nocc=gmsh.model.occ\n" + body +
            "\nocc.synchronize()\ngmsh.write(sys.argv[1])\ngmsh.finalize()\n")
    from solverstudio.core.runctl import run as _run
    p = _run([sys.executable, "-c", code, path], capture_output=True, text=True, timeout=300)
    if p.returncode != 0 or not os.path.exists(path):
        raise RuntimeError(f"could not write {name}: " + (p.stderr or p.stdout)[-400:])
    return path


def mesh_file(path, size, tag, curvature=12, smallest=0.5, unit=1.0):
    return mesher.run_mesher({"kind": "file", "path": path, "dims": {}, "scale_to_mm": unit}, "mesh", size, smallest,
                             os.path.join(OUT, tag, f"mesh_{size:g}"), curvature=curvature)


def stl_box(path, dims, unit):
    """A box from the origin as an STL text file of twelve triangles; unit: mm in one unit of the file."""
    P = np.array([[i, j, k] for k in (0, 1) for j in (0, 1) for i in (0, 1)]) * np.array(dims) / unit
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("solid box\n")
        for a, b, c, d in ((0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)):
            for tri in ((a, b, c), (a, c, d)):
                n = np.cross(P[tri[1]] - P[tri[0]], P[tri[2]] - P[tri[0]])
                fh.write("facet normal {:g} {:g} {:g}\nouter loop\n".format(*(n / np.linalg.norm(n))) + "".join(
                    "vertex {!r} {!r} {!r}\n".format(*P[q].tolist()) for q in tri) + "endloop\nendfacet\n")
        fh.write("endsolid box\n")
    return path


def mesh_box(x, y, z, size, tag):
    geo = {"kind": "box", "path": "", "dims": {"x": x, "y": y, "z": z}, "scale_to_mm": 1.0}
    return mesher.run_mesher(geo, "mesh", size, 0.5, os.path.join(OUT, tag, f"mesh_{size:g}"))


def flat(mesh, body, axis, sign, at=None):
    """The flat faces of a body whose outward normal is sign * axis (at: only those at this coordinate)."""
    out = []
    for f in mesh.faces:
        if mesh.body_of_face(f) != body:
            continue
        t = mesh.face_tris([f])
        P = mesh.nodes
        n = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])
        a = np.linalg.norm(n, axis=1).sum()
        if n[:, axis].sum() * sign > 0.9999 * a and (at is None or abs(P[t[0, 0], axis] - at) < 1e-4):
            out.append(f)
    if not out:
        raise RuntimeError(f"no flat face of body {body} along {'xyz'[axis]} {sign:+d}")
    return out


def long_faces(mesh, body):
    """The four faces of an upright bar that look along x and y."""
    return [f for ax in (0, 1) for s in (1, -1) for f in flat(mesh, body, ax, s)]


def centre(mesh, body):
    P = mesh.nodes[mesh.body_nodes(body)]
    return 0.5 * (P.min(0) + P.max(0))


def study(mesh, kind, mats, **kw):
    st = imod.Study(name="ref", type=kind)
    st.geometry = imod.Geometry(kind="file", path=mesh.path)
    mats = mats if isinstance(mats, dict) else {b: mats for b in mesh.bodies}
    st.bodies = [imod.BodySetup(tag=b, name=n, material=mats[b].to_dict())
                 for b, n in zip(mesh.bodies, mesh.body_names)]
    run = dict(end_time_ms=0.1, frames=40, self_contact=False, auto_mass_scaling=False, debris=False)
    run.update(kw.pop("run", {}))
    st.run = imod.RunSettings(**run)
    for k, v in kw.items():
        setattr(st, k, v)
    return st


def openradioss(st, mesh, work, threads=2, limit_s=1500, change=None):
    """change: a function on the starter deck's text (for the control runs)."""
    shutil.rmtree(work, ignore_errors=True)
    starter, _e, t_end = deck.write(st, mesh, work)
    if change:
        with open(starter, encoding="utf-8", newline="") as fh:
            old = fh.read()
        if change(old) == old:
            raise RuntimeError("the control run's change found nothing to change in the deck")
        with open(starter, "w", encoding="utf-8", newline="") as fh:
            fh.write(change(old))
    done, res = threading.Event(), {}
    job = solver.Job(solver.find_install(), work, "model", t_end, threads=threads,
                     on_done=lambda ok, msg: (res.update(ok=ok, msg=msg), done.set()))
    job.start()
    if not done.wait(limit_s):
        job.cancel()
        raise RuntimeError(f"OpenRadioss did not finish in {limit_s} s")
    if not res["ok"]:
        raise RuntimeError(res["msg"][:400])


class Pair:
    """One study solved by both, with the application's own verdict and run checks.

    judged: is the verdict judged. exact: {row of the comparison: exact value} for a study whose shown peak at a single
    point is known to be wrong on these meshes: the right verdict is then DIFFERENCES because of these rows and no
    others, with the sentence that explains such a peak - and VERIFIED as soon as they are right. says: what the run's
    checks must complain of in this study (and of nothing else)."""

    def __init__(self, case, tag, st, mesh, judged=True, exact=None, says=()):
        self.work = os.path.join(OUT, case.name, tag)
        t0 = time.time()
        openradioss(st, mesh, self.work)
        t1 = time.time()
        self.r = explicit.run(st, mesh)
        t2 = time.time()
        self.st, self.mesh = st, mesh
        self.fr, self.th = results.Frames(self.work), results.TimeHistory.find(self.work)
        self.true_mass = float(deck.element_timesteps(st, mesh)[1].sum())
        self.status, self.rows, self.info = crosscheck.evaluate(self.r, self.work)
        self.checks = results.run_checks(self.th, self.true_mass, st.type == "drop" or st.floor.enabled)
        self.t = {OR: self.th.t, CK: self.r["t"]}
        print(f"  {tag}: {len(mesh.tets)} tets, OpenRadioss {t1 - t0:.0f} s, check {t2 - t1:.0f} s; {self.status}",
              flush=True)
        for lab, va, vb, sp, tol in self.rows:
            if tol is None or sp > 0.5 * tol:
                print(f"      {lab}: {va:.5g} / {vb:.5g}, {sp * 100:.2f} % " +
                      (f"of {tol * 100:g} %" if tol else "(shown)"))
        for n in self.info.split("\n")[1:]:
            print("      note:", n)
        bad = [s for ok, s in self.checks if not ok]
        e = float(np.max(np.abs(self.r["energy_balance"]))) / float(np.max(self.r["ke"] + self.r["ie"]))
        if not judged:
            return
        over = {lab for lab, _a, _b, sp, tol in self.rows if tol and sp > tol}
        off = {lab: abs(va / exact[lab] - 1) for lab, va, _b, _s, tol in self.rows
               if exact and lab in exact and abs(va / exact[lab] - 1) > tol}
        if off:
            case.say(f"{tag}: DIFFERENCES is the right verdict, OpenRadioss is off the exact answer in " +
                     ", ".join(f"{k} by {v * 100:.0f} %" for k, v in off.items()) + "; it names these alone and "
                     "explains", self.status == "disagree" and over and over <= set(off) and "single point" in self.info,
                     "over the tolerance: " + (", ".join(sorted(over)) or "nothing"))
        else:
            case.say(f"{tag}: VERIFIED", self.status == "verified", ", ".join(sorted(over)))
        case.say(f"{tag}: the run's checks " + (f"say '{', '.join(says)}' and nothing else" if says else
                                                "find nothing") +
                 f"; the check solver's energy balance {e * 100:.2f} % (5 %)", e <= results.ENERGY_GOOD and
                 all(any(k in b for b in bad) for k in says) and all(any(k in b for k in says) for b in bad),
                 "; ".join(bad))

    def momentum(self, body):
        """{solver: (nt, 3) N s} of a body (its tag)."""
        name = self.mesh.body_names[self.mesh.bodies.index(body)]
        q = {c: crosscheck._by_name(self.th.part_series(c), name) for c in ("XMOM", "YMOM", "ZMOM")}
        return {OR: np.stack([q[c] for c in ("XMOM", "YMOM", "ZMOM")], axis=1),
                CK: self.r["momentum"][:, self.r["bodies"].index(name)]}

    def frames(self, who):
        """Yields (t ms, positions at the start, displacement, tets, von Mises MPa at `where`, where) for every frame;
        self.nb: the body (tag) of each of these nodes."""
        tags = np.array(deck.active_bodies(self.st, self.mesh))
        if who == CK:
            T = self.r["tets"]
            self.nb = np.zeros(len(self.r["nodes"]), int)
            self.nb[T.ravel()] = np.repeat(self.mesh.tet_body[np.isin(self.mesh.tet_body, tags)], 4)
            for t, u, vm, _p in self.r["frames"]:
                yield t, self.r["nodes"], u, T, vm, self.r["nodes"]
            return
        for i, f in enumerate(self.fr.files):
            d = results.read_legacy_vtk(f)
            tet = np.nonzero((d["types"] == 10) & (np.asarray(d["cell_data"]["PART_ID"]) > 0))[0]
            used, T = np.unique(d["conn"][d["offsets"][tet][:, None] + np.arange(4)], return_inverse=True)
            T = T.reshape(-1, 4)
            u = np.asarray(d["point_data"]["Displacement"], float)[used]
            X = np.asarray(d["points"], float)[used] - u
            self.nb = np.zeros(len(X), int)
            self.nb[T.ravel()] = np.repeat(tags[np.asarray(d["cell_data"]["PART_ID"], int)[tet] - 1], 4)
            self.last = d, tet, used
            yield (self.fr.times[i], X, u, T, np.asarray(d["cell_data"]["3DELEM_Von_Mises"], float)[tet] * 1000.0,
                   X[T].mean(axis=1))

    def at(self, who, t):
        """The frame nearest to the time t."""
        ts = np.array(self.fr.times if who == OR else [f[0] for f in self.r["frames"]])
        k = int(np.argmin(np.abs(ts - t)))
        for i, f in enumerate(self.frames(who)):
            if i == k:
                return f

    def drop_frames(self):
        """The frame files are large: gone when they have been read (the disk is small)."""
        for f in os.listdir(self.work):
            if f.startswith("modelA"):
                os.remove(os.path.join(self.work, f))


class Case:
    def __init__(self, name, limits):
        self.name, self.limits, self.d, self.good = name, limits, {}, True
        print(f"\n== {name}", flush=True)
        self.t0 = time.time()

    def add(self, who, what, size, got, exact, scale=None):
        ref = abs(exact) if scale is None else abs(scale)
        self.d.setdefault((what, who), []).append((size, float(got), float(exact), abs(got - exact) / ref))

    def say(self, text, good, more=""):
        self.good &= bool(good)
        print(f"  {self.name} {text}{': ' + more if more else ''}  {'PASS' if good else 'FAIL'}", flush=True)

    def close(self):
        for (what, who), v in self.d.items():
            lim = self.limits[what]
            errs = [e for *_q, e in v]
            good = lim is None or (errs[-1] <= lim and errs[-1] <= max(errs[0], 0.01))
            self.good &= good
            print(f"  {self.name} {what:46s} {who:11s} " + "  ".join(
                f"[{s:g} mm] {g_:.5g} ({e * 100:.2f} %)" for s, g_, _x, e in v) + f"  exact {v[-1][2]:.5g}  " +
                ("shown" if lim is None else f"limit {lim * 100:g} %  {'PASS' if good else 'FAIL'}"), flush=True)
        print(f"  {self.name}: {'PASS' if self.good else 'FAIL'}, {time.time() - self.t0:.0f} s", flush=True)
        return self.good


def cross_time(t, y, level):
    """First time y passes level (linear between the samples)."""
    k = int(np.argmax(y >= level))
    return float(t[k]) if k == 0 else float(np.interp(level, [y[k - 1], y[k]], [t[k - 1], t[k]]))


def blow(t, p):
    """A push seen through the momentum p it gave (N s, rising from 0): (momentum, duration, mean force in the middle
    half, N; the time of its middle). Duration: from 5 to 95 % of the momentum, over 0.9 - for a constant force its
    duration."""
    p = np.asarray(p) - p[0]
    end = float(p[-1])
    a, m, b = (cross_time(t, p, s * end) for s in (0.05, 0.5, 0.95))
    dur = (b - a) / 0.9
    q = np.interp([m - dur / 4, m + dur / 4], t, p)
    return end, dur, float(q[1] - q[0]) / (dur / 2) * 1000.0, m


def cfc(a, dt_ms, cls=1000):
    """The filter once more, from scipy's Butterworth design, on a record with zeros around it: nothing shared with
    results.cfc_filter."""
    from scipy.signal import butter, sosfilt
    sos = butter(2, 2.0775 * cls, fs=1e3 / dt_ms, output="sos")
    n = int(20 / (cls * dt_ms * 1e-3))
    x = np.concatenate([np.zeros(n), a, np.zeros(n)])
    return sosfilt(sos, sosfilt(sos, x)[::-1])[::-1][n:n + len(a)]


# ------------------------------------------------------------------------------------------- bars
def bar(m):
    """(modulus in uniaxial strain, wave speed, rho): GPa, mm/ms, kg/mm^3."""
    M, rho = m.E * (1 - m.nu) / ((1 + m.nu) * (1 - 2 * m.nu)), m.density * 1e-9
    return M, math.sqrt(M / rho), rho


def fields(z, t, g, L, c):
    """The loaded end is at z = L, the fixed one at z = 0. (sum of the waves going down, sum of those coming back) of a
    pressure history g(t): stress = -(down + back), speed = -(down - back) / (rho c)."""
    down, back = 0.0, 0.0
    for k in range(int(c * float(np.max(t)) / (2 * L)) + 2):
        down = down + (-1) ** k * g(t - ((2 * k + 1) * L - z) / c)
        back = back + (-1) ** k * g(t - ((2 * k + 1) * L + z) / c)
    return down, back


def case_pulse():
    c0 = Case("pulse", {"von Mises stress, peak (MPa)": SLIM, "von Mises stress, all elements, all frames": SLIM,
                        "velocity, peak (m/s)": LIM, "displacement along the bar, all nodes": LIM,
                        "displacement, peak (mm)": LIM, "displacement across the bar (mm)": 1e-3,
                        "kinetic energy, peak (J)": LIM, "internal energy, peak (J)": LIM,
                        "force on the bar, peak (N)": SLIM, "acceleration of the bar, peak (g)": SLIM,
                        "acceleration at the nodes, all frames": None})
    L, w, T, p0 = 100.0, 5.0, 0.01, 0.1
    A = w * w
    M, c, rho = bar(STEEL)
    k = (1 - 2 * STEEL.nu) / (1 - STEEL.nu)

    def p(s):
        return np.where((s > 0) & (s < T), p0 * np.sin(math.pi * np.clip(s, 0, T) / T), 0.0)

    def P(s):
        return p0 * T / math.pi * (1 - np.cos(math.pi * np.clip(s, 0, T) / T))

    def dp(s):
        return np.where((s > 0) & (s < T), p0 * math.pi / T * np.cos(math.pi * s / T), 0.0)
    t_end = 0.028
    print(f"  constrained modulus {M:.2f} GPa, c {c:.1f} m/s, pulse {c * T:.0f} mm long, arrives at {L / c:.5f} ms")
    zf, tf = np.linspace(0, L, 2001), np.linspace(0, t_end, 1401)
    ke, ie, umax = [], [], 0.0
    for t in tf:
        d, b = fields(zf, t, p, L, c)
        ke.append(0.5 * rho * A * np.trapezoid(((d - b) / (rho * c)) ** 2, zf))
        ie.append(0.5 * A / M * np.trapezoid((d + b) ** 2, zf))
        D, B = fields(zf, t, P, L, c)
        umax = max(umax, float(np.max(np.abs(D - B))) / (rho * c))
    mom = -A * P(tf) + 2 * A * sum((-1) ** j * P(tf - (2 * j + 1) * L / c) for j in range(2))
    for h in (2.5, 1.25):
        m = mesh_box(w, w, L, h, "pulse")
        b = m.bodies[0]
        st = study(m, "dynamic", STEEL, run=dict(end_time_ms=t_end, frames=56),
                   fixtures=[imod.Fixture("roller", long_faces(m, b), "four long faces"),
                             imod.Fixture("pin_z", flat(m, b, 2, -1), "far end")],
                   loads=[imod.Load("pressure", flat(m, b, 2, 1), p0 * 1000.0, curve="half_sine", rise_ms=T,
                                    name="pulse")])
        q = Pair(c0, f"h{h:g}", st, m)
        for who in (OR, CK):
            sq, n, uq, un, side, up = 0.0, 0, 0.0, 0, 0.0, 0.0
            aq, an, ax = 0.0, 0, 0.0
            for t, X, u, _T, vm, Y in q.frames(who):
                d, bk = fields(Y[:, 2], t, p, L, c)
                sq += float(((vm - np.abs(d + bk) * k * 1000.0) ** 2).sum())
                n += len(vm)
                D, B = fields(X[:, 2], t, P, L, c)
                uq += float(((u[:, 2] + (D - B) / (rho * c)) ** 2).sum())
                un += len(u)
                side, up = max(side, float(np.abs(u[:, :2]).max())), max(up, float(np.abs(u[:, 2]).max()))
                if who == OR:
                    acc = np.asarray(q.last[0]["point_data"]["Acceleration"], float)[q.last[2], 2]
                    d1, b1 = fields(X[:, 2], t, dp, L, c)
                    ex = -(d1 - b1) / (rho * c)
                    aq, an = aq + float(((acc - ex) ** 2).sum()), an + float((ex ** 2).sum())
                    ax = max(ax, np.abs(acc).max())
            c0.add(who, "von Mises stress, peak (MPa)", h, q.fr.peak("vm")[0] if who == OR else q.r["vm_max"],
                   2 * p0 * k * 1000)
            c0.add(who, "von Mises stress, all elements, all frames", h, math.sqrt(sq / n), 0.0, p0 * k * 1000)
            c0.add(who, "velocity, peak (m/s)", h, q.fr.peak("vel")[0] if who == OR else q.r["vel_peak"],
                   p0 / (rho * c))
            c0.add(who, "displacement along the bar, all nodes", h, math.sqrt(uq / un), 0.0, umax)
            c0.add(who, "displacement, peak (mm)", h, up, umax)
            c0.add(who, "displacement across the bar (mm)", h, side, 0.0, umax)
            KE, IE = (q.th.col("KINETIC ENERGY"), q.th.col("INTERNAL ENERGY")) if who == OR else (q.r["ke"], q.r["ie"])
            c0.add(who, "kinetic energy, peak (J)", h, KE.max(), max(ke))
            c0.add(who, "internal energy, peak (J)", h, IE.max(), max(ie))
            pz = q.momentum(b)[who][:, 2]
            f, _t, win = results.window_peak(q.t[who], pz)
            c0.add(who, "force on the bar, peak (N)", h, f, results.window_peak(tf, mom, win)[0])
            if who == OR:
                c0.add(who, "acceleration of the bar, peak (g)", h, next(iter(q.th.body_peaks().values()))[3],
                       results.window_peak(tf, mom, win)[0] / (rho * A * L) / G0)
                c0.add(who, "acceleration at the nodes, all frames", h, math.sqrt(aq / an), 0.0, 1.0)
                print(f"      largest acceleration at a node {ax / (G0 * 1e-3):.4g} g, exact "
                      f"{p0 * math.pi / T / (rho * c) / (G0 * 1e-3):.4g} g (the wave's front has a corner: a mesh "
                      "overshoots it)")
        q.drop_frames()
    return c0.close()


def curve_integral(kind, rise, t_end):
    """integral of the time curve from 0 to t, from its definition."""
    if kind == "constant":
        return lambda s: np.clip(s, 0, None)
    if kind == "ramp":
        return lambda s: np.clip(s, 0, t_end) ** 2 / (2 * t_end)
    if kind == "ramp_hold":
        return lambda s: np.where(s < rise, np.clip(s, 0, None) ** 2 / (2 * rise), s - rise / 2)
    return lambda s: rise / math.pi * (1 - np.cos(math.pi * np.clip(s, 0, rise) / rise))


def case_loads():
    c0 = Case("loads", {"end displacement, peak (mm)": LIM, "end displacement, whole history": LIM})
    L, w, t_end = 100.0, 5.0, 0.08
    M, c, rho = bar(STEEL)
    curves = [("force", "constant", 0.5), ("pressure", "ramp_hold", 0.01), ("force", "half_sine", 0.02),
              ("pressure", "ramp", 0.5)]

    def P(s):
        return 0.025 * sum(curve_integral(cv, r, t_end)(s) for _k, cv, r in curves)

    def end(t):
        d, b = fields(L, np.asarray(t, float), P, L, c)
        return (d - b) / (rho * c)
    fine = end(np.linspace(0, t_end, 4001))
    for h in (5.0, 2.5):
        m = mesh_box(w, w, L, h, "loads")
        b, top = m.bodies[0], flat(m, m.bodies[0], 2, 1)
        st = study(m, "dynamic", STEEL, run=dict(end_time_ms=t_end, frames=80), fixtures=[
            imod.Fixture("fixed", flat(m, b, 2, -1), "end"),
            imod.Fixture("pin_x", flat(m, b, 0, 1) + flat(m, b, 0, -1), "x"),
            imod.Fixture("pin_y", flat(m, b, 1, 1) + flat(m, b, 1, -1), "y")],
            loads=[imod.Load(kd, top, 0.025e3 * (w * w if kd == "force" else 1.0), direction=[0, 0, -1.0], curve=cv,
                             rise_ms=r,
                             name=f"{kd} {cv}") for kd, cv, r in curves])
        q = Pair(c0, f"h{h:g}", st, m)
        for who in (OR, CK):
            ts, us = [], []
            for t, X, u, *_r in q.frames(who):
                ts.append(t)
                us.append(-u[np.abs(X[:, 2] - L) < 1e-3, 2].mean())
            us = np.array(us)
            c0.add(who, "end displacement, peak (mm)", h, us.max(), fine.max())
            c0.add(who, "end displacement, whole history", h, float(np.sqrt(np.mean((us - end(ts)) ** 2))), 0.0,
                   fine.max())
        q.drop_frames()
    return c0.close()


def case_bars():
    c0 = Case("bars", {"force, mean of the middle half (N)": SLIM, "force, peak shown (N)": SLIM, "duration (ms)": LIM,
                       "momentum of the struck bar (N s)": LIM, "momentum left in the striker (N s)": LIM,
                       "internal energy, peak (J)": LIM, "von Mises stress at mid-contact (MPa)": SLIM,
                       "von Mises stress, peak shown (MPa)": None, "contact force at the points, sum (N)": SLIM,
                       "acceleration, unfiltered, shown (g)": SLIM, "acceleration, CFC 1000, shown (g)": SLIM})
    L, w, v0 = 50.0, 5.0, 50.0
    A = w * w
    _M, c, rho = bar(STEEL)
    k = (1 - 2 * STEEL.nu) / (1 - STEEL.nu)
    F, T, mass = rho * c * v0 / 2 * A * 1000.0, 2 * L / c, rho * A * L
    path = cad(os.path.join(OUT, "bars"), "bars",
               f"occ.addBox(0,0,0,{w},{w},{L})\nocc.addBox(0,0,{L + 0.5},{w},{w},{L})")
    for h in (2.5, 1.25):
        m = mesh_file(path, h, "bars")
        lo, up = sorted(m.bodies, key=lambda q_: centre(m, q_)[2])
        st = study(m, "impact", STEEL, run=dict(end_time_ms=0.045, frames=45, self_contact=True, contact_friction=0.0),
                   fixtures=[imod.Fixture("roller", long_faces(m, b), f"sides {b}") for b in (lo, up)])
        next(b for b in st.bodies if b.tag == lo).initial_velocity = [0, 0, v0]
        # (both bars go at v0 / 2 during the contact and one of them at v0 before and after it: no point goes faster)
        q = Pair(c0, f"h{h:g}", st, m, exact={"Peak von Mises stress (MPa)": F / A * k, "Peak velocity (m/s)": v0})
        name = m.body_names[m.bodies.index(up)]
        for who in (OR, CK):
            t, pu = q.t[who], q.momentum(up)[who][:, 2]
            end, dur, mid, tm = blow(t, pu)
            c0.add(who, "force, mean of the middle half (N)", h, mid, F)
            c0.add(who, "duration (ms)", h, dur, T)
            c0.add(who, "momentum of the struck bar (N s)", h, end, mass * v0)
            c0.add(who, "momentum left in the striker (N s)", h, q.momentum(lo)[who][-1, 2], 0.0, mass * v0)
            IE = q.th.col("INTERNAL ENERGY") if who == OR else q.r["ie"]
            c0.add(who, "internal energy, peak (J)", h, IE.max(), 0.25 * mass * v0 ** 2)
            _t, X, _u, Te, vm, Y = q.at(who, tm)
            z = X[:, 2] if who == CK else Y[:, 2]
            # the middle 60 % of the struck bar: the wave's front stands at the free end just then, give or take the
            # 3 mm that it goes in half the time between two frames
            mine = np.abs(z - L - 0.5 - L / 2) < 0.3 * L
            c0.add(who, "von Mises stress at mid-contact (MPa)", h, vm[mine].mean(), F / A * k)
            c0.add(who, "von Mises stress, peak shown (MPa)", h, q.fr.peak("vm")[0] if who == OR else q.r["vm_max"],
                   F / A * k)
            if who == OR:
                cf = np.asarray(q.last[0]["point_data"]["Contact_Forces"], float)[q.last[2], 2] * 1000.0
                c0.add(who, "contact force at the points, sum (N)", h, cf[X[:, 2] > L + 0.4].sum(), F)
            else:
                fc = q.r["contact_force"][:, q.r["bodies"].index(name), 2]
                c0.add(who, "contact force at the points, sum (N)", h,
                       fc[(t > tm - T / 4) & (t < tm + T / 4)].mean(), F)
        rows = {r_[0]: r_ for r_ in q.rows}
        tx = np.linspace(0, 0.3, 30001)
        ax = np.where((tx > 0.1) & (tx < 0.1 + T), F / mass / G0, 0.0)
        for i, who in ((1, OR), (2, CK)):
            c0.add(who, "force, peak shown (N)", h, rows[f"Peak force on {name}, all forces together (N)"][i], F)
            c0.add(who, "acceleration, CFC 1000, shown (g)", h, rows[f"Peak acceleration of {name}, CFC 1000 (g)"][i],
                   float(cfc(ax, tx[1]).max()))
        c0.add(OR, "acceleration, unfiltered, shown (g)", h, crosscheck._by_name(q.th.body_peaks(), name)[3],
               F / mass / G0)
        q.drop_frames()
    return c0.close()


def case_drop():
    c0 = Case("drop", {"speed at the touch (m/s)": 1e-3, "floor force, mean of the middle half (N)": SLIM,
                       "floor force, peak shown (N)": SLIM, "duration (ms)": LIM, "floor impulse (N s)": LIM,
                       "rebound (m/s)": LIM, "von Mises stress at mid-contact (MPa)": SLIM,
                       "specific energy (J/kg)": SLIM,
                       "acceleration, unfiltered, shown (g)": SLIM, "mass (kg)": 1e-3, "end of the run (ms)": LIM})
    L, w, H, after = 50.0, 5.0, 1000.0, 0.03
    A = w * w
    _M, c, rho = bar(STEEL0)
    v0 = math.sqrt(2 * G0 * H * 1e-3)
    F, T, mass = rho * c * v0 * A * 1000.0, 2 * L / c, rho * A * L
    print(f"  sqrt(2 g h) = {v0:.5f} m/s, force {F:.1f} N for {T:.5f} ms, stress {F / A:.2f} MPa")
    s = math.sqrt(0.5)
    tilt = cad(os.path.join(OUT, "drop"), "tilted", f"b=occ.addBox({-w / 2},{-w / 2},0,{w},{w},{L})\n"
                                                    "occ.rotate([(3,b)],0,0,0,0,1,0,math.pi/4)\n"
                                                    "occ.translate([(3,b)],7,3,20)")
    inches = stl_box(os.path.join(OUT, "drop", "upright.stl"), (w, w, L), 25.4)
    # the axis of the turned bar: (1, 0, 1) / sqrt 2; it falls along its axis on its lower end
    for case, dirn, frm in (("upright", [0, 0, -1.0], "lowest"), ("tilted", [-s, 0, -s], "centroid")):
        for h in (2.5, 1.25):
            m = mesh_file(inches, h, "drop", unit=25.4) if case == "upright" else mesh_file(tilt, h, "drop_tilted")
            st = study(m, "drop", STEEL0, run=dict(frames=60), drop=imod.DropSetup(
                height_mm=H + (L / 2 if frm == "centroid" else 0.0), height_from=frm, gravity_dir=dirn,
                time_after_impact_ms=after))
            q = Pair(c0, f"{case}_h{h:g}", st, m)
            g, b = np.array(dirn), m.bodies[0]
            ff = q.th.floor_force()
            for who in (OR, CK):
                t, pn = q.t[who], q.momentum(b)[who] @ g                              # towards the floor
                I = ff[2] if who == OR else q.r["impulse"]
                before = t < 0.5 * cross_time(t, I, 1e-3 * mass * v0)
                gap = 0.01                                                            # the last bit of the fall
                c0.add(who, "speed at the touch (m/s)", h,
                       math.sqrt((pn[before].max() / mass) ** 2 + 2 * G0 * gap * 1e-3), v0)
                end, dur, mid, tm = blow(t, I)
                c0.add(who, "floor force, mean of the middle half (N)", h, mid, F)
                c0.add(who, "floor force, peak shown (N)", h, results.window_peak(t, I)[0], F)
                c0.add(who, "duration (ms)", h, dur, T)
                c0.add(who, "floor impulse (N s)", h, end, 2 * mass * v0)
                c0.add(who, "rebound (m/s)", h, -pn[-1] / mass, v0)
                _t, X, _u, Te, vm, Y = q.at(who, tm)
                along = Y @ g - 0.5 * ((X @ g).min() + (X @ g).max())
                mid_part = np.abs(along) < 0.3 * L                          # (the wave's front stands at the free end)
                c0.add(who, "von Mises stress at mid-contact (MPa)", h, vm[mid_part].mean(), F / A)
                c0.add(who, "end of the run (ms)", h, t[-1], after + 0.01 / v0)
                if who == OR:
                    P = X[Te]
                    vol = np.abs(np.linalg.det(P[:, 1:] - P[:, :1])) / 6 * mid_part
                    d, tet, _u = q.last
                    e = np.asarray(d["cell_data"]["3DELEM_Specific_Energy"], float)[tet]
                    c0.add(who, "specific energy (J/kg)", h, (e * vol).sum() / vol.sum(), 0.5 * v0 ** 2)
                    c0.add(who, "acceleration, unfiltered, shown (g)", h, next(iter(q.th.body_peaks().values()))[3],
                           F / mass / G0)
                    c0.add(who, "mass (kg)", h, q.th.col("MASS")[0], mass)
                else:
                    c0.add(who, "mass (kg)", h, q.r["mass"], mass)
            q.drop_frames()
        # the next position starts its own row of meshes: judged there by itself
        c0.close()
        c0.d.clear()
    print(f"  drop: {'PASS' if c0.good else 'FAIL'} (both positions)", flush=True)
    return c0.good


# ------------------------------------------------------------------------------------------- a heavy striker on a bar
def striker_exact(M, rho, E, A, L, v0, n=4000):
    """M dv/dt = -F, F = rho c A [f(t) + f(t - T)], v = f(t) - f(t - T), T = 2 L / c, until F = 0 (eq. 1-3, 6 of the
    paper: f = the wave going down over rho c). Returns t (ms), F (kN), v (m/s)."""
    c = math.sqrt(E / rho)
    T = 2 * L / c
    dt, Z = T / n, rho * c * A
    f, v, F = [], [v0], []
    while True:
        i = len(f)
        old = f[i - n] if i >= n else 0.0
        f.append(v[i] + old)
        F.append(Z * (f[i] + old))
        if F[i] <= 0 and i:
            return np.arange(i + 1) * dt, np.array(F), np.array(v)
        nxt = f[i + 1 - n] if i + 1 >= n and (i + 1) % n else old          # (it jumps at whole multiples of T)
        g, e = 0.5 * (old + nxt), math.exp(-Z / M * dt)
        v.append((v[i] + 2 * g) * e - 2 * g)


def case_striker():
    c0 = Case("striker", {"force, peak (N)": SLIM, "contact time (ms)": LIM, "rebound of the striker (m/s)": LIM,
                          "momentum given back (N s)": LIM, "force at the held end, peak (N)": SLIM})
    A, L, mi = math.pi * 5.3 ** 2, 12.0, 0.02662
    soft = metal("Trabecular bone of the paper", 0.531, 0.0, 1310.0)
    for v0, want in ((1.40, 0.545), (0.99, 0.385), (0.7, 0.272), (0.44, 0.172)):
        t, F, v = striker_exact(mi, 1.31e-6, 0.531, A, L, v0)
        c0.say(f"equation against the paper's Table 2 at {v0:g} m/s: {F.max():.4f} kN ({want}), {t[-1]:.4f} ms (0.253)",
               abs(F.max() - want) <= 0.0011 and abs(t[-1] - 0.253) <= 0.0005)
    t, F, v = striker_exact(mi, 1.31e-6, 0.531, A, L, 1.40)
    mom = np.concatenate([[0], np.cumsum(0.5 * (F[1:] + F[:-1]) * np.diff(t))])
    # the wave that reaches the held end pushes there with twice its size
    n = 4000
    f = (F / (1.31e-6 * math.sqrt(0.531 / 1.31e-6) * A))
    down = np.zeros(len(f))
    for i in range(len(f)):
        down[i] = f[i] - (down[i - n] if i >= n else 0.0)
    push = 2 * down * 1.31e-6 * math.sqrt(0.531 / 1.31e-6) * A                       # kN, L / c later than `down`
    held = results.window_peak(t, np.concatenate([[0], np.cumsum(0.5 * (push[1:] + push[:-1]) * np.diff(t))]), 0.002)[0]
    a, hs = math.sqrt(A), 6.0
    heavy = metal("Striker", 0.531 * 50, 0.0, mi / (A * hs) * 1e9)
    path = cad(os.path.join(OUT, "striker"), "striker", f"occ.addBox(0,0,0,{a!r},{a!r},{L})\n"
                                                        f"occ.addBox(0,0,{L + 0.02},{a!r},{a!r},{hs})")
    for h in (1.6, 0.8):
        m = mesh_file(path, h, "striker")
        b, s = sorted(m.bodies, key=lambda q_: centre(m, q_)[2])
        st = study(m, "impact", {b: soft, s: heavy}, run=dict(end_time_ms=0.31, frames=31, self_contact=True,
                                                             contact_friction=0.0),
                   fixtures=[imod.Fixture("fixed", flat(m, b, 2, -1), "held end")])
        next(q_ for q_ in st.bodies if q_.tag == s).initial_velocity = [0, 0, -1.40]
        q = Pair(c0, f"h{h:g}", st, m)
        for who in (OR, CK):
            ts, ps = q.t[who], q.momentum(s)[who][:, 2]
            end, dur, _mid, _tm = blow(ts, ps)
            fw = results.window_peak(ts, ps, 0.002)[0]
            c0.add(who, "force, peak (N)", h, fw, results.window_peak(t, mom, 0.002)[0])
            c0.add(who, "contact time (ms)", h, dur, blow(t, mom)[1])
            c0.add(who, "rebound of the striker (m/s)", h, ps[-1] / mi, -v[-1])
            c0.add(who, "momentum given back (N s)", h, end, mom[-1])
            # what the held end carries: all outside force on the bar minus the striker's push
            pb = q.momentum(b)[who][:, 2]
            c0.add(who, "force at the held end, peak (N)", h, results.window_peak(ts, ps + pb, 0.002)[0], held)
        q.drop_frames()
    return c0.close()


# ------------------------------------------------------------------------------------------- Hertz
def hertz_exact(R, E, nu, m, v0, n=20000):
    """The ball on the rigid floor: t (ms), F (kN), approach (mm)."""
    K = 4 / 3 * E / (1 - nu ** 2) * math.sqrt(R)
    dm = (1.25 * m * v0 ** 2 / K) ** 0.4
    T = 2.94328 * dm / v0
    dt = T / n
    d, v, D, F = 0.0, v0, [0.0], [0.0]
    while True:
        a = -K * max(d, 0.0) ** 1.5 / m
        vh = v + 0.5 * dt * a
        d += dt * vh
        v = vh - 0.5 * dt * K * max(d, 0.0) ** 1.5 / m
        if d <= 0:
            break
        D.append(d)
        F.append(K * d ** 1.5)
    return np.arange(len(F)) * dt, np.array(F), np.array(D)


def case_hertz():
    c0 = Case("hertz", {"floor force, peak shown (N)": SLIM, "contact time (ms)": SLIM, "floor impulse (N s)": LIM,
                        "rebound (m/s)": LIM, "peak acceleration, CFC 1000, shown (g)": SLIM})
    R, E, nu, rho, v0 = 50.0, 0.1, 0.3, 1200.0, 1.15
    m0 = rho * 1e-9 * 4 / 3 * math.pi * R ** 3
    t, F, D = hertz_exact(R, E, nu, m0, v0)
    paper = 2.8683 * (m0 ** 2 / (R * v0 * (E / (1 - nu ** 2)) ** 2)) ** 0.2
    c0.say(f"equation against eq. 1a of the paper: contact time {t[-1]:.4f} ms ({paper:.4f}); peak force "
           f"{F.max() * 1000:.1f} N, approach {D.max():.3f} mm, contact radius {math.sqrt(R * D.max()):.2f} mm",
           abs(t[-1] / paper - 1) < 1e-3)
    mom = np.concatenate([[0], np.cumsum(0.5 * (F[1:] + F[:-1]) * np.diff(t))])
    # a quarter of the ball between two planes of symmetry: the same motion with a quarter of the elements
    # its surface is divided along a circle of 8 mm radius round the lowest point: the program's "elements per circle"
    # then makes the elements there 2.1 and 1.05 mm (contact radius 7 mm)
    r1 = 8.0
    z1 = R - math.sqrt(R * R - r1 * r1)
    path = cad(os.path.join(OUT, "hertz"), "quarter",
               f"a=occ.addPoint(0,0,0)\nb=occ.addPoint({r1},0,{z1!r})\nm=occ.addPoint({R},0,{R})\n"
               f"t=occ.addPoint(0,0,{2 * R})\nc=occ.addPoint(0,0,{R})\nl=[occ.addCircleArc(a,c,b),"
               "occ.addCircleArc(b,c,m),occ.addCircleArc(m,c,t),"
               "occ.addLine(t,a)]\ns=occ.addPlaneSurface([occ.addCurveLoop(l)])\n"
               "occ.revolve([(2,s)],0,0,0,0,0,1,math.pi/2)")
    for h, size, circle in ((2.1, 8.0, 24), (1.05, 5.0, 48)):
        m = mesh_file(path, size, "hertz", curvature=circle, smallest=0.1)
        b = m.bodies[0]
        lo = float(m.nodes[:, 2].min())
        st = study(m, "impact", metal("Soft rubber-like", E, nu, rho), run=dict(end_time_ms=3.0, frames=6),
                   fixtures=[imod.Fixture("roller", flat(m, b, 0, -1) + flat(m, b, 1, -1), "symmetry")],
                   floor=imod.Floor(enabled=True, point=[0, 0, lo - 0.01], normal=[0, 0, 1.0], friction=0.0))
        st.bodies[0].initial_velocity = [0, 0, -v0]
        q = Pair(c0, f"h{h:g}", st, m)
        ff = q.th.floor_force()
        rows = next(r_ for r_ in q.rows if r_[0].startswith("Peak acceleration of"))
        tx = np.concatenate([t, t[-1] + np.arange(1, 20000) * t[1]])
        ax = np.concatenate([F / m0 / (G0 * 1e-3), np.zeros(19999)])
        for i, who in ((1, OR), (2, CK)):
            ts, I = (ff[0], ff[2]) if who == OR else (q.r["t"], q.r["impulse"])
            f, _t, win = results.window_peak(ts, I)
            c0.add(who, "floor force, peak shown (N)", h, 4 * f, results.window_peak(t, mom, win)[0])
            end, dur, *_r = blow(ts, I)
            c0.add(who, "contact time (ms)", h, dur, blow(t, mom)[1])
            c0.add(who, "floor impulse (N s)", h, 4 * end, 2 * m0 * v0)
            c0.add(who, "rebound (m/s)", h, q.momentum(b)[who][-1, 2] / q.true_mass, v0)
            c0.add(who, "peak acceleration, CFC 1000, shown (g)", h, rows[i], float(cfc(ax, tx[1]).max()))
        q.drop_frames()
    return c0.close()


# ------------------------------------------------------------------------------------------- thick tube
def case_tube():
    c0 = Case("tube", {"von Mises stress, all elements": SLIM, "von Mises stress, peak shown (MPa)": None,
                       "widening of the bore (mm)": LIM, "widening of the outside (mm)": LIM})
    a, b, H, p = 20.0, 40.0, 5.0, 100.0
    E, nu = STEEL.E * 1000.0, STEEL.nu
    A = p * a ** 2 / (b ** 2 - a ** 2)
    B = A * b ** 2

    def mises(r):
        s, h_, z = A - B / r ** 2, A + B / r ** 2, 2 * nu * A
        return np.sqrt(0.5 * ((h_ - s) ** 2 + (s - z) ** 2 + (z - h_) ** 2))

    def u(r):
        return (1 + nu) / E * ((1 - 2 * nu) * A * r + B / r)
    path = cad(os.path.join(OUT, "tube"), "quarter", f"o=occ.addCylinder(0,0,0,0,0,{H},{b},-1,math.pi/2)\n"
                                                     f"i=occ.addCylinder(0,0,-1,0,0,{H + 2},{a},-1,math.pi/2)\n"
                                                     "occ.cut([(3,o)],[(3,i)])")
    for h in (4.0, 2.0):
        m = mesh_file(path, h, "tube", curvature=0)
        bd = m.bodies[0]
        P = m.nodes
        bore = [f for f in m.faces if np.allclose(np.hypot(*P[m.face_nodes([f])][:, :2].T), a, atol=1e-3)]
        # Rollers on the two cuts and both ends in one fixture: three directions at once
        st = study(m, "dynamic", STEEL, run=dict(end_time_ms=0.8, frames=8), fixtures=[
            imod.Fixture("roller", flat(m, bd, 0, -1) + flat(m, bd, 1, -1) + flat(m, bd, 2, 1) + flat(m, bd, 2, -1),
                         "cuts")],
            loads=[imod.Load("pressure", bore, p, curve="ramp", name="inside")])
        q = Pair(c0, f"h{h:g}", st, m)
        for who in (OR, CK):
            *_f, (t, X, uu, _T, vm, Y) = q.frames(who)
            r, now = np.hypot(X[:, 0], X[:, 1]), t / 0.8
            rad = (uu[:, 0] * X[:, 0] + uu[:, 1] * X[:, 1]) / r
            ry = np.hypot(Y[:, 0], Y[:, 1])
            # (node averages: inside)
            inner = np.ones(len(ry), bool) if who == OR else (ry > a + 0.6 * h) & (ry < b - 0.6 * h)
            ex = mises(ry[inner]) * now
            c0.add(who, "von Mises stress, all elements", h, float(np.sqrt(np.mean((vm[inner] - ex) ** 2))), 0.0,
                   float(np.sqrt(np.mean(ex ** 2))))
            c0.add(who, "von Mises stress, peak shown (MPa)", h, q.fr.peak("vm")[0] if who == OR else q.r["vm_max"],
                   mises(a))
            c0.add(who, "widening of the bore (mm)", h, rad[np.abs(r - a) < 1e-3].mean(), u(a) * now)
            c0.add(who, "widening of the outside (mm)", h, rad[np.abs(r - b) < 1e-3].mean(), u(b) * now)
        q.drop_frames()
    return c0.close()


# ------------------------------------------------------------------------------------------- small bodies
def case_parts():
    lim = {}
    curves = [("constant", 0.0), ("ramp", 0.0), ("ramp_hold", 0.1), ("half_sine", 0.15)]
    for cv, _r in curves:
        lim.update({f"velocity, {cv}: way (mm)": TINY, f"displacement, {cv}: way (mm)": TINY,
                    f"force, {cv}: momentum (N s)": TINY})
    lim.update({"ball under pressure: radius (mm)": LIM, "ball under pressure: von Mises (MPa)": LIM,
                "ball under pressure: momentum (N s)": TINY, "floor friction: speed while sliding (m/s)": LIM,
                "floor friction: way until it stands (mm)": LIM, "floor friction: speed at the end (m/s)": LIM,
                "body friction: speed while sliding (m/s)": LIM, "body friction: way until it stands (mm)": LIM,
                "body friction: speed at the end (m/s)": LIM, "touching bodies: the other one's momentum (N s)": TINY})
    c0 = Case("parts", lim)
    t_end = 0.25
    # ten-millimetre cubes on a grid 40 mm apart, everything but the two sliding ones high above the floor
    boxes = {f"{kd} {cv}": (40 * i, 60 * j, 60, 10, 10, 10)
             for j, kd in enumerate(("velocity", "displacement", "force")) for i, (cv, _r) in enumerate(curves)}
    boxes.update({"slider": (200, 0, 0, 10, 10, 10), "plate": (190, 60, 5, 60, 20, 5),
                  "rider": (195, 65, 10, 10, 10, 10),
                  "left": (200, 120, 60, 10, 10, 10), "right": (210, 120, 60, 10, 10, 10)})
    body = "\n".join(f"occ.addBox({','.join(map(str, b))})" for b in boxes.values())
    body += "\nocc.addSphere(20,200,68,8)"
    m = mesh_file(cad(os.path.join(OUT, "parts"), "parts", body), 5.0, "parts")
    at = {k: (np.array(b[:3]) + np.array(b[3:]) / 2) for k, b in boxes.items()}
    at["ball"] = np.array([20, 200, 68.0])
    tag = {k: min(m.bodies, key=lambda b: float(np.linalg.norm(centre(m, b) - x))) for k, x in at.items()}
    if len(set(tag.values())) != len(m.bodies) or len(tag) != len(m.bodies):
        raise RuntimeError("the bodies were not recognised")
    d1, d2 = np.array([1.0, 0, 1.0]) / math.sqrt(2), np.array([1.0, 2.0, -2.0]) / 3.0
    loads, val = [], {"velocity": 4.0, "displacement": 0.8, "force": 500.0}
    for kd in val:
        for cv, r in curves:
            b = tag[f"{kd} {cv}"]
            fc = flat(m, b, 2, 1) + (flat(m, b, 0, 1) if kd == "force" else [])
            loads.append(imod.Load(kd, fc, val[kd], direction=list(d1 if kd == "displacement" else d2), curve=cv,
                                   rise_ms=r,
                                   name=f"{kd} {cv}"))
    N, rise, mu_f, mu_b, vs = 1000.0, 0.05, 0.3, 0.2, 4.0
    loads += [imod.Load("pressure", [f for f in m.faces if m.body_of_face(f) == tag["ball"]], 300.0, curve="ramp",
                        name="ball"),
              imod.Load("velocity", flat(m, tag["right"], 0, 1), 2.0, direction=[1.0, 0, 0], curve="ramp_hold",
                        rise_ms=0.05,
                        name="pull")]
    loads += [imod.Load("pressure", flat(m, tag[k], 2, 1), N / 100.0, curve="ramp_hold", rise_ms=rise, name=k)
              for k in ("slider", "rider")]
    st = study(m, "impact", STEEL, loads=loads, run=dict(end_time_ms=t_end, frames=25, self_contact=True,
                                                         contact_friction=mu_b),
               fixtures=[imod.Fixture("fixed", flat(m, tag["plate"], 2, -1), "plate")],
               floor=imod.Floor(enabled=True, point=[0, 0, 0], normal=[0, 0, 1.0], friction=mu_f))
    for k in ("slider", "rider"):
        next(b for b in st.bodies if b.tag == tag[k]).initial_velocity = [vs, 0, 0]
    # (the slider is meant to be pressed on the floor to the end)
    q = Pair(c0, "all", st, m, says=("still pressed on the floor",))
    rho, m1 = STEEL.density * 1e-9, STEEL.density * 1e-9 * 1000.0
    tt = np.linspace(0, t_end, 20001)

    def slide(mu):
        """(speed at 0.12 ms, way until it stands): m dv/dt = -mu N(t), N rising to its value over `rise`."""
        n = N * 1e-3 * np.clip(tt / rise, 0, 1)
        v = np.clip(vs - mu / m1 * np.concatenate([[0], np.cumsum(0.5 * (n[1:] + n[:-1]) * np.diff(tt))]), 0, None)
        return float(np.interp(0.12, tt, v)), float(np.trapezoid(v, tt))
    K = STEEL.E * 1000 / (3 * (1 - 2 * STEEL.nu))
    for who in (OR, CK):
        *_f, (t, X, u, T, vm, Y) = q.frames(who)
        of = {k: q.nb == b for k, b in tag.items()}
        for kd in ("velocity", "displacement"):
            for cv, r in curves:
                on = of[f"{kd} {cv}"] & (X[:, 2] > 70 - 1e-3)
                d = d1 if kd == "displacement" else d2
                if kd == "velocity":
                    want = val[kd] * float(curve_integral(cv, r, t_end)(np.array(t)))
                else:
                    s = min(t, t_end)
                    want = val[kd] * {"constant": s / t_end, "ramp": s / t_end, "ramp_hold": min(s / 0.1, 1.0),
                                      "half_sine": 0.0}[cv]
                scale = val[kd] * (1.0 if kd == "displacement" else 0.1)
                c0.add(who, f"{kd}, {cv}: way (mm)", 5, float((u[on] @ d).mean()), want, max(abs(want), scale))
        for cv, r in curves:
            p = q.momentum(tag[f"force {cv}"])[who][-1]
            want = val["force"] * 1e-3 * float(curve_integral(cv, r, t_end)(np.array(q.t[who][-1]))) * d2
            c0.add(who, f"force, {cv}: momentum (N s)", 5, float(np.linalg.norm(p - want)), 0.0,
                   float(np.linalg.norm(want)))
        ball = of["ball"]
        nr = (X[ball] - at["ball"]) / np.linalg.norm(X[ball] - at["ball"], axis=1).max()     # (its surface: length 1)
        skin = np.linalg.norm(nr, axis=1) > 0.999
        c0.add(who, "ball under pressure: radius (mm)", 5,
               float(((u[ball] - u[ball].mean(0)) * nr).sum(axis=1)[skin].mean()),
               -300.0 * min(t / t_end, 1) * 8.0 / (3 * K))
        bc = np.linalg.norm(Y - at["ball"], axis=1) < 8.1
        c0.add(who, "ball under pressure: von Mises (MPa)", 5, float(vm[bc].max()), 0.0, 300.0)
        c0.add(who, "ball under pressure: momentum (N s)", 5, float(np.linalg.norm(q.momentum(tag["ball"])[who][-1])),
               0.0,
               300e-3 * math.pi * 64 * t_end / 2)
        for k, mu, nm in (("slider", mu_f, "floor"), ("rider", mu_b, "body")):
            px = q.momentum(tag[k])[who][:, 0] / m1
            v12, s = slide(mu)
            c0.add(who, f"{nm} friction: speed while sliding (m/s)", 5, float(np.interp(0.12, q.t[who], px)), v12, vs)
            c0.add(who, f"{nm} friction: way until it stands (mm)", 5, float(u[of[k], 0].mean()), s)
            c0.add(who, f"{nm} friction: speed at the end (m/s)", 5, float(px[-1]), 0.0, vs)
        c0.add(who, "touching bodies: the other one's momentum (N s)", 5,
               float(np.abs(q.momentum(tag["left"])[who]).max()), 0.0,
               m1 * 2.0)
    q.drop_frames()
    return c0.close()


def case_turn():
    c0 = Case("turn", {"angle (rad)": LIM, "way of the centre of mass, X (mm)": LIM,
                       "way of the centre of mass, Z (mm)": LIM})
    t_end, F0 = 0.25, 0.2 * 100.0
    path = cad(os.path.join(OUT, "turn"), "ell", "a=occ.addBox(0,0,0,20,10,10)\nb=occ.addBox(0,0,10,10,10,10)\n"
                                                 "occ.fuse([(3,a)],[(3,b)])")
    # the pressure's lever about the centre of mass, the moment of inertia: from the two boxes (width, centre, volume)
    boxes = ((20.0, np.array([10, 5, 5.0]), 2000.0), (10.0, np.array([5, 5, 15.0]), 1000.0))
    rho = STEEL.density * 1e-9
    cm = sum(V * c for _a, c, V in boxes) / 3000.0
    Iyy = rho * sum(V * ((a * a + 100.0) / 12 + (c - cm)[0] ** 2 + (c - cm)[2] ** 2) for a, c, V in boxes)
    tt = np.linspace(0, t_end, 20001)
    # about -y; the push goes on along the turned normal
    th = F0 * (cm[0] - 5.0) / Iyy * tt ** 3 / (6 * t_end)
    acc = F0 / (rho * 3000.0) * tt / t_end

    def twice(f):
        v = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(tt))])
        return np.concatenate([[0], np.cumsum(0.5 * (v[1:] + v[:-1]) * np.diff(tt))])
    wx, wz = twice(acc * np.sin(th)), twice(-acc * np.cos(th))
    for h in (4.0, 2.0):
        m = mesh_file(path, h, "turn")
        b = m.bodies[0]
        st = study(m, "dynamic", STEEL, run=dict(end_time_ms=t_end, frames=5),
                   loads=[imod.Load("pressure", flat(m, b, 2, 1, 20.0), 200.0, curve="ramp", name="push")])
        q = Pair(c0, f"h{h:g}", st, m)
        for who in (OR, CK):
            *_f, (t, X, u, _T, _vm, _Y) = q.frames(who)
            a0, a1 = X - X.mean(0), X + u - (X + u).mean(0)
            U, _s, Vt = np.linalg.svd(a0.T @ a1)                                      # the best rotation of the nodes
            R = (U @ Vt).T
            c0.add(who, "angle (rad)", h, math.atan2(R[2, 0], R[0, 0]), float(np.interp(t, tt, th)))
            com = X.mean(0) + u.mean(0) + R @ (cm - X.mean(0)) - cm
            end = [float(np.interp(t, tt, w_)) for w_ in (wx, wz)]
            for ax, w_, nm in ((0, end[0], "X"), (2, end[1], "Z")):
                c0.add(who, f"way of the centre of mass, {nm} (mm)", h, float(com[ax]), w_, abs(end[1]))
        q.drop_frames()
    return c0.close()


def case_flight():
    c0 = Case("flight", {"way X (mm)": 1e-3, "way Y (mm)": 1e-3, "way Z (mm)": 1e-3, "speed at the end (m/s)": 1e-3,
                         "bodies in the study": 1e-9})
    m = mesh_file(cad(os.path.join(OUT, "flight"), "two", "occ.addBox(0,0,0,10,10,10)\nocc.addBox(30,0,0,10,10,10)"),
                  5.0, "flight")
    a, b = sorted(m.bodies, key=lambda q_: centre(m, q_)[0])
    v, gd, t_end = np.array([3.0, -2.0, 5.0]), np.array([2.0, 1.0, -2.0]) / 3.0, 20.0
    st = study(m, "impact", metal("Soft foam-like", 0.05, 0.3, 1000.0),
               run=dict(end_time_ms=t_end, frames=10, gravity=True))
    st.drop.gravity_dir = list(gd * 7)
    next(q_ for q_ in st.bodies if q_.tag == a).initial_velocity = list(v)
    next(q_ for q_ in st.bodies if q_.tag == b).include = False
    q = Pair(c0, "all", st, m)
    for who in (OR, CK):
        *_f, (t, X, u, _T, _vm, _Y) = q.frames(who)
        want = v * t + 0.5 * G0 * 1e-3 * t ** 2 * gd
        for k in range(3):
            c0.add(who, f"way {'XYZ'[k]} (mm)", 5, float(u[:, k].mean()), want[k])
        p = q.momentum(a)[who][-1] / q.true_mass
        ve = v + G0 * 1e-3 * q.t[who][-1] * gd
        c0.add(who, "speed at the end (m/s)", 5, float(np.linalg.norm(p - ve)), 0.0, float(np.linalg.norm(ve)))
        c0.add(who, "bodies in the study", 5, len(q.th.part_series("XMOM")) if who == OR else len(q.r["bodies"]), 1)
    q.drop_frames()
    return c0.close()


# ------------------------------------------------------------------------------------------- a body that touches itself
def case_self():
    c0 = Case("self", {"tip, largest way inwards (mm)": LIM, "tip, whole history": SLIM,
                       "arms through each other (mm)": LIM})
    t_a, wd, La, gap, base = 4.0, 8.0, 40.0, 2.0, 8.0
    x1, x0 = gap / 2 + t_a, gap / 2
    half = (f"a=occ.addBox({x0},0,0,{t_a},{wd},{La + base})\nb=occ.addBox(0,0,0,{x0},{wd},{base})\n")
    full = half.replace("a=", "a1=").replace("b=", "b1=") + (
        f"a2=occ.addBox({-x1},0,0,{t_a},{wd},{La + base})\nb2=occ.addBox({-x0},0,0,{x0},{wd},{base})\n"
        "occ.fuse([(3,a1)],[(3,b1),(3,a2),(3,b2)])")
    work = os.path.join(OUT, "self")
    paths = {"fork": cad(work, "fork", full), "half": cad(work, "half", half + "occ.fuse([(3,a)],[(3,b)])")}
    runs, t_end = {}, 0.2
    for name in ("half", "fork", "fork_off"):
        m = mesh_file(paths[name.split("_")[0]], 2.0, "self_" + name.split("_")[0])
        b = m.bodies[0]
        loads = [imod.Load("pressure", flat(m, b, 0, s, s * x1), 40.0, curve="half_sine", rise_ms=0.02,
                           name=f"push {s}")
                 for s in ((1,) if name == "half" else (1, -1))]
        kw = {}
        if name == "half":
            kw = dict(fixtures=[imod.Fixture("roller", flat(m, b, 0, -1, 0.0), "symmetry")],
                      # (a micrometre behind the plane: the base's nodes there are held by the Roller already)
                      floor=imod.Floor(enabled=True, point=[-0.001, 0, 0], normal=[1.0, 0, 0], friction=0.0))
        st = study(m, "impact", STEEL, loads=loads, run=dict(end_time_ms=t_end, frames=100, self_contact=name == "fork",
                                                            contact_friction=0.0), **kw)
        q = Pair(c0, name, st, m)
        runs[name] = {}
        for who in (OR, CK):
            ts, ins, thr = [], [], []
            for t, X, u, *_r in q.frames(who):
                tip = (np.abs(X[:, 2] - La - base) < 1e-3)
                on = tip & (np.abs(X[:, 0] - x0) < 1e-3)
                ts.append(t)
                ins.append(-u[on, 0].mean())
                xr = X[:, 0] + u[:, 0]
                thr.append(-float(xr[(X[:, 0] > x0 - 1e-3) & (X[:, 2] > base + 1e-3)].min()))
            runs[name][who] = np.array(ts), np.array(ins), max(thr)
        q.drop_frames()
    for who in (OR, CK):
        t, want, _d = runs["half"][who]
        ts, got, deep = runs["fork"][who]
        c0.add(who, "tip, largest way inwards (mm)", 2, got.max(), want.max())
        c0.add(who, "tip, whole history", 2, float(np.sqrt(np.mean((np.interp(t, ts, got) - want) ** 2))), 0.0,
               want.max())
        c0.add(who, "arms through each other (mm)", 2, max(deep, 0.0), 0.0, gap / 2)
        off = runs["fork_off"][who][2]
        c0.say(f"{who}: switched off, the arms go through each other by {off:.2f} mm (nothing holds them)", off > 0.3)
    return c0.close()


# ------------------------------------------------------------------------------------------- the faces erosion opens
def case_erode():
    c0 = Case("erode", {"standing part inside the block, most (mm)": 0.1, "momentum of both, all frames (N s)": TINY,
                        "history: momentum of every column element (N s)": 1e-3,
                        "history: mass of the standing elements (kg)": 1e-3,
                        "elements deleted (share of the column)": None, "first deletion (ms)": None})
    w, Lc, S, hs, v0, t_end = 6.0, 20.0, 12.0, 6.0, 250.0, 0.04
    column = materials.Material("Eroding test metal", 7850.0, 200.0, 0.3, 300.0, 450.0, 0.2, 0.3)
    block = metal("Heavy hard block", 400.0, 0.3, 19000.0)
    path = cad(os.path.join(OUT, "erode"), "column", f"occ.addBox({-w / 2},{-w / 2},0,{w},{w},{Lc})\n"
               f"occ.addBox({-S / 2},{-S / 2},{Lc + 0.05},{S},{S},{hs})")
    m_block = block.density * 1e-9 * S * S * hs

    def inside(X, u, nb, T, stands):
        """How deep a corner of a standing column element is behind the block's struck face (mm)."""
        x = X + u
        face = np.nonzero((nb == b) & (np.abs(X[:, 2] - Lc - 0.05) < 1e-3))[0]
        mine = np.unique(T[stands & (nb[T[:, 0]] == a)])
        if not len(mine):
            return 0.0
        near = face[np.argmin(((x[mine][:, None, :2] - x[face][None, :, :2]) ** 2).sum(axis=2), axis=1)]
        return float(max((x[mine, 2] - x[near, 2]).max(), 0.0))
    for h in (2.0, 1.0):
        m = mesh_file(path, h, "erode")
        a, b = sorted(m.bodies, key=lambda q_: centre(m, q_)[2])
        st = study(m, "impact", {a: column, b: block}, run=dict(end_time_ms=t_end, frames=40, self_contact=True,
                                                               contact_friction=0.0))
        next(q_ for q_ in st.bodies if q_.tag == b).initial_velocity = [0, 0, -v0]
        q = Pair(c0, f"h{h:g}", st, m, judged=False)                  # (which element goes first is up to round-off)
        n_col = int(np.isin(m.tet_body, [a]).sum())

        def standing(who_frames):
            """(largest depth, largest change of the momentum of both, the column's momentum with every element and
            its standing mass in the last frame) of OpenRadioss's frames."""
            deep, drift = 0.0, 0.0
            for _t, X, u, T, _vm, _Y in who_frames:
                d, tet, used = q.last
                on = np.asarray(d["cell_data"]["EROSION_STATUS"])[tet] != 0
                deep = max(deep, inside(X, u, q.nb, T, on))
                P = X[T]
                dens = np.where(q.nb[T[:, 0]] == a, column.density, block.density) * 1e-9
                share = dens * np.abs(np.linalg.det(P[:, 1:] - P[:, :1])) / 24
                mass = np.bincount(T.ravel(), np.repeat(share, 4), len(X))
                vel = np.asarray(d["point_data"]["Velocity"], float)[used]
                drift = max(drift, float(np.linalg.norm(mass @ vel - [0, 0, -m_block * v0])))
            col = q.nb[T[:, 0]] == a
            return deep, drift, float((share[col] * vel[T[col], 2].sum(axis=1)).sum()), float(4 * share[col & on].sum())
        deep, drift, pz, left = standing(q.frames(OR))
        c0.add(OR, "history: momentum of every column element (N s)", h,
               np.interp(q.fr.times[-1], q.th.t, q.momentum(a)[OR][:, 2]), pz)
        kg = crosscheck._by_name(q.th.part_series("MASS"), m.body_names[m.bodies.index(a)])
        c0.add(OR, "history: mass of the standing elements (kg)", h, np.interp(q.fr.times[-1], q.th.t, kg), left)
        c0.add(OR, "standing part inside the block, most (mm)", h, deep, 0.0, h)
        c0.add(OR, "momentum of both, all frames (N s)", h, drift, 0.0, m_block * v0)
        c0.add(OR, "elements deleted (share of the column)", h, q.fr.broken(len(q.fr) - 1)[0] / n_col, 0.0, 1.0)
        c0.add(OR, "first deletion (ms)", h, crosscheck.radioss_first_erosion(q.work) or math.nan, 0.0, 1.0)
        deep = 0.0
        for t, X, u, T, _vm, _Y in q.frames(CK):
            deep = max(deep, inside(X, u, q.nb, T, ~(q.r["t_fail"] <= t)))
        both = q.r["momentum"].sum(axis=1)
        c0.add(CK, "standing part inside the block, most (mm)", h, deep, 0.0, h)
        c0.add(CK, "momentum of both, all frames (N s)", h,
               float(np.linalg.norm(both - [0, 0, -m_block * v0], axis=1).max()), 0.0, m_block * v0)
        c0.add(CK, "elements deleted (share of the column)", h, q.r["eroded"][-1] / n_col, 0.0, 1.0)
        c0.add(CK, "first deletion (ms)", h, float(np.nanmin(q.r["t_fail"])), 0.0, 1.0)
        c0.say(f"h{h:g}: at least two layers of elements are gone in both solvers",
               min(q.fr.broken(len(q.fr) - 1)[0], q.r["eroded"][-1]) >= 2 * h / Lc * n_col)
        if h == 2.0:
            q.drop_frames()
            q.work += "_outside_only"
            openradioss(st, m, q.work, change=lambda s_: s_.replace("/SURF/PART/ALL/9003", "/SURF/PART/EXT/9003"))
            q.fr = results.Frames(q.work)
            deep = standing(q.frames(OR))[0]
            c0.say(f"control: with the outside faces only the standing part gets {deep:.2f} mm into the block",
                   deep > 0.1 * h)
            q.drop_frames()
            # broken pieces that fly on as debris particles (the program's default): nothing gets lost with them
            first = crosscheck.radioss_first_erosion(os.path.join(OUT, "erode", f"h{h:g}"))
            q.work, st.run.debris = os.path.join(OUT, "erode", "debris"), True
            openradioss(st, m, q.work)
            th, fr = results.TimeHistory.find(q.work), results.Frames(q.work)
            pz, kg, n = th.col("Z-MOMENTUM"), th.col("MASS"), len(fr.debris(len(fr) - 1)[1])
            off = [float(np.abs(v / v[0] - 1).max()) for v in (pz, kg)]
            t1 = crosscheck.radioss_first_erosion(q.work)
            c0.say(f"with debris on, {n} particles: momentum of everything within {off[0] * 100:.3f} % (1 %), mass "
                   f"within {off[1] * 100:.4f} % (0.1 %), first deletion at {t1:.5f} ms (without debris {first:.5f})",
                   n > 0 and off[0] <= TINY and off[1] <= 1e-3 and abs(t1 / first - 1) <= 1e-3)
        q.drop_frames()
    return c0.close()


# ------------------------------------------------------------------------------------------- options
def case_scaling():
    c0 = Case("scaling", {f"{k}: mass with what was added (kg)": 1e-3 for k in ("off", "automatic", "manual")})
    # a block with a 0.4 mm notch in one corner: a few tiny elements set the time step
    path = cad(os.path.join(OUT, "scaling"), "notch",
               "a=occ.addBox(0,0,0,20,20,20)\nb=occ.addBox(19.6,19.6,19.6,1,1,1)\nocc.cut([(3,a)],[(3,b)])")
    m = mesher.run_mesher({"kind": "file", "path": path, "dims": {}, "scale_to_mm": 1.0}, "mesh", 4.0, 0.02,
                          os.path.join(OUT, "scaling", "mesh"))
    lo = float(m.nodes[:, 2].min())
    for name, kw in (("off", dict(auto_mass_scaling=False)), ("automatic", dict(auto_mass_scaling=True)),
                     ("manual", {})):
        st = study(m, "impact", STEEL, run=dict(dict(end_time_ms=0.03, frames=6), **kw),
                   floor=imod.Floor(enabled=True, point=[0, 0, lo - 0.01], normal=[0, 0, 1.0], friction=0.0))
        st.bodies[0].initial_velocity = [0, 0, -5.0]
        if name == "manual":
            st.run.mass_scaling_dt_ms = deck.step_for_mass(st, m, 0.10)
        plan = deck.timestep_plan(st, m)
        q = Pair(c0, name, st, m, judged=name != "manual")
        add = q.th.added_mass(q.true_mass)
        # (every node flies at 5 m/s until the floor is reached, 0.002 ms after the start)
        fly = np.abs(q.th.col("Z-MOMENTUM"))[q.th.t < 0.0018].max() / 5.0
        c0.add(OR, f"{name}: mass with what was added (kg)", 4, (1 + add) * q.true_mass, fly)
        print(f"      plan: {plan['mode']}, step {plan['dt_run'] * 1000:.4f} us (natural "
              f"{plan['dt_natural'] * 1000:.4f}), {plan['cycles']} steps instead of {plan['cycles_natural']}")
        c0.say(f"{name}: {add * 100:.3f} % added, the plan says at most {plan['added_mass_frac'] * 100:.3f} %",
               add <= plan["added_mass_frac"] + 1e-5)
        if name == "automatic":
            c0.say(f"automatic scaling is at work here and adds {add * 100:.3f} % (at most 0.5 %)", plan["scaled"] and
                   0 < add <= 0.00501)
        if name == "manual":
            said = " ".join(s for ok, s in q.checks if not ok)
            c0.say("a step planned for 10 % added mass: the run's own checks and the comparison say so",
                   "Added mass" in said and "wrong" in said and
                   "added mass" in q.info, said)
    return c0.close()


def case_frames():
    c0 = Case("frames", {"largest stress of any step (MPa)": SLIM, "threads 1 and 4, same results": 1e-12})
    L, w, T, p0 = 100.0, 5.0, 0.01, 0.1
    k = (1 - 2 * STEEL.nu) / (1 - STEEL.nu)
    m = mesh_box(w, w, L, 2.5, "frames")
    b = m.bodies[0]
    st = study(m, "dynamic", STEEL, run=dict(end_time_ms=0.028, frames=3),
               fixtures=[imod.Fixture("roller", flat(m, b, 0, 1) + flat(m, b, 0, -1) + flat(m, b, 1, 1) + flat(m, b, 1,
                                                                                                               -1),
                                      "sides"),
                         imod.Fixture("pin_z", flat(m, b, 2, -1), "end")],
               loads=[imod.Load("pressure", flat(m, b, 2, 1), p0 * 1000.0, curve="half_sine", rise_ms=T, name="pulse")])
    q = Pair(c0, "three", st, m)
    top = 2 * p0 * k * 1000
    c0.add(CK, "largest stress of any step (MPa)", 2.5, q.r["vm_step"], top)
    c0.say(f"3 frames show {q.fr.peak('vm')[0]:.1f} MPa of the {top:.1f} MPa that occur: said, with the value",
           q.fr.peak("vm")[0] < 0.9 * top and "Between two saved frames" in q.info, q.info.split("\n")[-1])
    was = q.th.data.copy()
    for n in (1, 4):
        work = os.path.join(OUT, "frames", f"threads{n}")
        openradioss(st, m, work, threads=n)
        d = results.TimeHistory.find(work).data
        c0.add(OR, "threads 1 and 4, same results", n, float(np.abs(d - was).max()), 0.0, float(np.abs(was).max()))
    return c0.close()


CASES = {"pulse": case_pulse, "loads": case_loads, "bars": case_bars, "drop": case_drop, "striker": case_striker,
         "hertz": case_hertz, "tube": case_tube, "parts": case_parts, "turn": case_turn, "flight": case_flight,
         "self": case_self, "erode": case_erode, "scaling": case_scaling,
         "frames": case_frames}


def main(args):
    ok = True
    for k in [a for a in args if a in CASES] or list(CASES):
        try:
            ok &= CASES[k]()
        except Exception as e:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            print(f"{k} ERROR {type(e).__name__}: {e}  FAIL", flush=True)
            ok = False
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
