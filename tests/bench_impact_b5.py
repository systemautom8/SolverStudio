"""B5: the impact cross-check solver (solverstudio.modules.impact.explicit) with fixtures, loads, contact between
parts and erosion - each case run by OpenRadioss (ImpactStudio's deck) and by the check solver, both scored against
an exact answer, and the application's comparison (crosscheck.evaluate) run on the pair.

Exact answers and sources: docs/research_impact_b5.md.

Loads and fixtures - a 10 x 10 x 100 mm elastic steel bar, fixed at z = 0, its four long faces on rollers (no motion
normal to them: uniaxial strain, so the 1-D wave answer is exact for the 3-D body, wave speed c = sqrt(M / rho),
M = E (1 - nu) / ((1 + nu)(1 - 2 nu))), loaded on its free end with a load p(t) per unit area on the deck's time
curve. The end displacement (1-D wave, fixed far end, method of characteristics):
    u(t) = -(1 / (rho c)) [P(t) + 2 sum_k>=1 (-1)^k P(t - 2kL/c)],   P(t) = integral_0^t p(s) ds
  L1 total force 10 kN (100 MPa), constant (step)       L2 pressure 100 MPa, ramp then hold (rise 0.01 ms)
  L3 total force 10 kN, half-sine pulse 0.02 ms         L4 pressure 100 MPa, linear ramp to the end of the run
  Scored per solver: RMS of (u - exact) over the frames <= 3 % of the exact peak, and the peak within 3 %;
  the fixed face and the roller faces' normal motion zero (<= 1e-6 mm).
Contact between parts - two such bars (10 x 10 x 50 mm, rollers on all long faces), 0.5 mm apart, the first at 5 m/s:
  C1 exact (equal elastic bars): after 2L/c of contact the striker is at rest and the struck bar carries all the
     momentum m v0; at mid-contact half the energy is strain energy. Scored: both final momenta within 3 % of m v0,
     peak internal energy within 5 % of KE0 / 2.
Erosion - a 10 mm cube on three symmetry rollers pulled through its top face at 10 m/s (homogeneous deformation,
the same case as tests/bench_jc_failure.py), debris off. Plastic strain at which elements are deleted:
  E1 uniaxial tension, test constants D1 0.1, D2 0.6, D3 -1.2: eps_f = 0.1 + 0.6 exp(-0.4) = 0.502
  E2 plane-strain tension (the y face on a roller too): eps_f = 0.1 + 0.6 exp(-1.2 / sqrt 3) = 0.400
  E3 uniaxial tension with the published Ti-6Al-4V set (Johnson 1985: D1 -0.09, D2 0.25, D3 -0.5, D4 0.014, D5 3.87,
     reference rate 1/s) as the deck writes it: damage integrated along the run's own strain-rate history
  Scored: OpenRadioss - the exact value inside [last frame before deletion, extrapolated next frame] widened 2 %
  (as bench_jc_failure); check solver - the median plastic strain of its deleted elements within 2 %.
  And the time of the first deletion (added 2026-12-25), exact L0 / V (exp(eps) - 1) with the total strain eps at the
  failure strain (failure_time below): 3 % in both solvers, because 2 % more strain, the limit above, is 2.5 % more time.
Every case: crosscheck.evaluate(OpenRadioss, check) must say "verified".

Usage: bench_impact_b5.py [loads] [contact] [erosion] [debris]    (no argument: loads contact erosion)
"""
import math
import os
import sys
import threading
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

from impactstudio import model as imod, mesher, deck, solver, results, materials, jc  # noqa: E402
from solverstudio.modules.impact import explicit, crosscheck  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "impact_b5")
STEEL = "Rigid-ish steel (elastic)"


def radioss(st, mesh, work, limit_s=1800):
    _s, _e, t_end = deck.write(st, mesh, work)
    done, res = threading.Event(), {}
    job = solver.Job(solver.find_install(), work, "model", t_end, threads=2,
                     on_done=lambda ok, msg: (res.update(ok=ok, msg=msg), done.set()))
    job.start()
    if not done.wait(limit_s):
        job.cancel()
        raise RuntimeError(f"OpenRadioss did not finish in {limit_s} s")
    if not res["ok"]:
        raise RuntimeError(res["msg"][:400])
    return results.Frames(work)


def box_faces(mesh):
    P = mesh.nodes
    out = {}
    for f in mesh.faces:
        b = mesh.body_of_face(f)
        nodes = np.unique(mesh.face_nodes([f]))
        c = P[nodes].mean(0)
        span = np.ptp(P[nodes], axis=0)
        ax = int(np.argmin(span))
        lo, hi = P[mesh.body_nodes(b)].min(0), P[mesh.body_nodes(b)].max(0)
        side = "lo" if abs(c[ax] - lo[ax]) < 1e-6 else "hi" if abs(c[ax] - hi[ax]) < 1e-6 else "?"
        out[(b, side, ax)] = f
    return out


def frame_disp(path):
    """(original positions, displacement) of every point of an OpenRadioss frame (numpy reader). The file holds 6
    significant digits: positions are matched to 1e-3 mm (the mesh spacing is >= 0.5 mm)."""
    d = results.read_legacy_vtk(path)
    u = np.asarray(d["point_data"]["Displacement"], float)
    return np.asarray(d["points"], float) - u, u


def verdict(name, good, text):
    print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)
    return bool(good)


def show_cross(tag, r, work):
    status, rows, info = crosscheck.evaluate(r, work)
    for lab, va, vb, sp, tol in rows:
        print(f"   {tag} {lab:44s} OpenRadioss {va:12.5g}  check {vb:12.5g}  diff {sp * 100:6.2f} % "
              f"({'tol ' + format(tol * 100, 'g') + ' %' if tol is not None else 'shown'})", flush=True)
    return verdict(f"{tag} cross-check", status == "verified", f"{status} ({info})")


# ------------------------------------------------------------------------------------------- loads and fixtures
L_BAR = 100.0


def exact_tip(t, curve, rise, t_end, p_gpa, rho, c):
    pts = np.asarray(deck._curve_points(curve, rise, t_end), float)
    s = np.linspace(0.0, float(np.max(t)) + 1e-9, 200001)
    ps = p_gpa * np.interp(s, pts[:, 0], pts[:, 1])
    Pint = np.concatenate([[0.0], np.cumsum(0.5 * (ps[1:] + ps[:-1]) * np.diff(s))])

    def P(tt):
        return np.where(tt > 0, np.interp(tt, s, Pint), 0.0)
    u = P(t)
    k = 1
    while 2 * k * L_BAR / c < float(np.max(t)) + 1e-12:
        u = u + 2 * (-1) ** k * P(t - 2 * k * L_BAR / c)
        k += 1
    return -u / (rho * c)                            # mm (load pushes towards -z)


def loads():
    work = os.path.join(OUT, "bar_mesh")
    mesh = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": L_BAR}, "scale_to_mm": 1.0},
                             "mesh", 2.5, 0.5, work)
    fc = box_faces(mesh)
    b = mesh.bodies[0]
    m = materials.get(STEEL)
    E, nu, rho = m.E, m.nu, m.density * 1e-9                       # GPa, kg/mm^3
    M = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu))
    c = math.sqrt(M / rho)                                         # mm/ms
    t_end = 0.08
    print(f"bar: {len(mesh.tets)} tets; constrained modulus {M:.2f} GPa, c {c:.0f} m/s, 2L/c {2 * L_BAR / c:.5f} ms, "
          f"static end shortening pL/M {0.1 * L_BAR / M:.5f} mm", flush=True)
    ok = True
    cases = [("L1", "force", "constant", 0.5), ("L2", "pressure", "ramp_hold", 0.01),
             ("L3", "force", "half_sine", 0.02), ("L4", "pressure", "ramp", 0.5)]
    for tag, kind, curve, rise in cases:
        st = imod.Study(name=tag, type="dynamic")
        st.geometry = imod.Geometry(kind="box", dims={"x": 10, "y": 10, "z": L_BAR})
        st.bodies = [imod.BodySetup(tag=b, name=mesh.body_names[0], material=m.to_dict())]
        st.fixtures = [imod.Fixture(kind="fixed", faces=[fc[(b, "lo", 2)]], name="fixed end")]
        st.fixtures += [imod.Fixture(kind="roller", faces=[fc[(b, s, ax)]], name=f"roller {s}{'xy'[ax]}")
                        for s in ("lo", "hi") for ax in (0, 1)]
        value = 10000.0 if kind == "force" else 100.0
        st.loads = [imod.Load(kind=kind, faces=[fc[(b, "hi", 2)]], value=value, direction=[0.0, 0.0, -1.0],
                              curve=curve, rise_ms=rise, name=f"{kind} {curve}")]
        st.run = imod.RunSettings(end_time_ms=t_end, frames=200, self_contact=False, auto_mass_scaling=False,
                                  debris=False)
        rw = os.path.join(OUT, tag.lower(), "radioss")
        t0 = time.time()
        fr = radioss(st, mesh, rw)
        t_r = time.time() - t0
        t0 = time.time()
        r = explicit.run(st, mesh)
        t_o = time.time() - t0
        X = r["nodes"]
        tip = np.abs(X[:, 2] - L_BAR) < 1e-6
        ts_o = np.array([f[0] for f in r["frames"]])
        u_o = np.array([f[1][tip, 2].mean() for f in r["frames"]])
        ts_r, u_r, fixmax_r = [], [], 0.0
        for i, fpath in enumerate(fr.files):
            X0, U = frame_disp(fpath)
            ts_r.append(fr.times[i])
            u_r.append(U[np.abs(X0[:, 2] - L_BAR) < 1e-3, 2].mean())
            fixmax_r = max(fixmax_r, float(np.abs(U[np.abs(X0[:, 2]) < 1e-3]).max()),
                           float(np.abs(U[np.abs(np.abs(X0[:, 0]) - 5) < 1e-3, 0]).max()),
                           float(np.abs(U[np.abs(np.abs(X0[:, 1]) - 5) < 1e-3, 1]).max()))
        fixmax_o = 0.0
        for f in r["frames"]:
            U = f[1]
            fixmax_o = max(fixmax_o, float(np.abs(U[np.abs(X[:, 2]) < 1e-6]).max()),
                           float(np.abs(U[np.abs(np.abs(X[:, 0]) - 5) < 1e-6, 0]).max()),
                           float(np.abs(U[np.abs(np.abs(X[:, 1]) - 5) < 1e-6, 1]).max()))
        ts_r, u_r = np.array(ts_r), np.array(u_r)
        p = 0.1
        fine = np.linspace(0, t_end, 4001)
        peak_ex = float(np.max(np.abs(exact_tip(fine, curve, rise, t_end, p, rho, c))))
        for who, ts, us, fixm, secs in (("OpenRadioss", ts_r, u_r, fixmax_r, t_r), ("check", ts_o, u_o, fixmax_o, t_o)):
            ex = exact_tip(ts, curve, rise, t_end, p, rho, c)
            rms = float(np.sqrt(np.mean((us - ex) ** 2))) / peak_ex
            pk = float(np.max(np.abs(us)))
            dpk = abs(pk / peak_ex - 1)
            ok &= verdict(f"{tag} {kind} {curve:9s} {who:11s}",
                          rms <= 0.03 and dpk <= 0.03 and fixm <= 1e-6,
                          f"end displacement peak {pk:.5f} mm (exact {peak_ex:.5f}, {dpk * 100:.2f} %), RMS error "
                          f"{rms * 100:.2f} % of the peak, fixed/roller motion {fixm:.1e} mm, {secs:.0f} s")
        ok &= show_cross(tag, r, rw)
    return ok


# ------------------------------------------------------------------------------------------- contact between parts
def two_bars_step(path):
    """A STEP file with two separate 10 x 10 x 50 mm boxes, 0.5 mm apart along z (made by gmsh in a child)."""
    code = ("import gmsh,sys\ngmsh.initialize()\ngmsh.option.setNumber('General.Terminal',0)\n"
            "gmsh.model.add('b')\ngmsh.model.occ.addBox(-5,-5,0,10,10,50)\ngmsh.model.occ.addBox(-5,-5,50.5,10,10,50)\n"
            "gmsh.model.occ.synchronize()\ngmsh.write(sys.argv[1])\ngmsh.finalize()\n")
    from solverstudio.core.runctl import run as _run
    p = _run([sys.executable, "-c", code, path], capture_output=True, text=True, timeout=300)
    if p.returncode != 0 or not os.path.exists(path):
        raise RuntimeError("could not write the two-bar STEP file: " + (p.stderr or p.stdout)[-400:])


def contact_study(mesh, v0=5.0, friction=0.2):
    fc = box_faces(mesh)
    m = materials.get(STEEL)
    zc = {bb: mesh.nodes[mesh.body_nodes(bb), 2].mean() for bb in mesh.bodies}
    striker, struck = sorted(mesh.bodies, key=lambda bb: zc[bb])
    st = imod.Study(name="two bars", type="impact")
    st.geometry = imod.Geometry(kind="file", path=mesh.path)
    names = dict(zip(mesh.bodies, mesh.body_names))
    st.bodies = [imod.BodySetup(tag=striker, name=names[striker], material=m.to_dict(), initial_velocity=[0, 0, v0]),
                 imod.BodySetup(tag=struck, name=names[struck], material=m.to_dict())]
    st.fixtures = [imod.Fixture(kind="roller", faces=[fc[(bb, s, ax)]], name=f"roller {bb} {s}{'xy'[ax]}")
                   for bb in (striker, struck) for s in ("lo", "hi") for ax in (0, 1)]
    st.run = imod.RunSettings(end_time_ms=0.15, frames=150, self_contact=True, contact_friction=friction,
                              auto_mass_scaling=False, debris=False)
    return st, striker, struck, names


def contact():
    work = os.path.join(OUT, "two_bars_mesh")
    os.makedirs(work, exist_ok=True)
    step = os.path.join(work, "two_bars.step")
    two_bars_step(step)
    mesh = mesher.run_mesher({"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}, "mesh", 2.5, 0.5, work)
    if len(mesh.bodies) != 2:
        raise RuntimeError(f"expected two bodies, got {len(mesh.bodies)}")
    st, striker, struck, names = contact_study(mesh)
    m = materials.get(STEEL)
    rho = m.density * 1e-9
    mass = rho * 10 * 10 * 50                                       # kg
    v0 = 5.0
    p0, ke0 = mass * v0, 0.5 * mass * v0 ** 2
    print(f"two bars: {len(mesh.tets)} tets, m {mass * 1000:.2f} g each, m v0 {p0:.5f} N s, KE0 {ke0:.5f} J", flush=True)
    rw = os.path.join(OUT, "c1", "radioss")
    t0 = time.time()
    radioss(st, mesh, rw)
    t_r = time.time() - t0
    t0 = time.time()
    r = explicit.run(st, mesh)
    t_o = time.time() - t0
    th = results.TimeHistory.find(rw)
    zm = th.part_series("ZMOM")
    key = {bb: next(k for k in zm if k.strip() == names[bb].strip()) for bb in (striker, struck)}
    ie_r = float(th.col("INTERNAL ENERGY").max())
    pr = {bb: float(zm[key[bb]][-1]) for bb in (striker, struck)}
    bi = {bb: r["bodies"].index(names[bb]) for bb in (striker, struck)}
    po = {bb: float(r["momentum"][-1, bi[bb], 2]) for bb in (striker, struck)}
    ie_o = float(np.max(r["ie"]))
    ok = True
    for who, p, ie, secs in (("OpenRadioss", pr, ie_r, t_r), ("check", po, ie_o, t_o)):
        d1, d2 = abs(p[striker]) / p0, abs(p[struck] / p0 - 1)
        die = abs(ie / (0.5 * ke0) - 1)
        ok &= verdict(f"C1 two-bar impact {who:11s}", d1 <= 0.03 and d2 <= 0.03 and die <= 0.05,
                      f"striker {p[striker]:.5f} N s (exact 0, {d1 * 100:.2f} % of m v0), struck {p[struck]:.5f} "
                      f"(exact {p0:.5f}, {d2 * 100:.2f} %), peak strain energy {ie:.5f} J (exact {0.5 * ke0:.5f}, "
                      f"{die * 100:.2f} %), {secs:.0f} s")
    print(f"   check: {r['info']}", flush=True)
    ok &= show_cross("C1", r, rw)
    return ok


# ------------------------------------------------------------------------------------------- erosion
D_TEST = (0.1, 0.6, -1.2, 0.0, 0.0)
D_TI = (-0.09, 0.25, -0.5, 0.014, 3.87)            # Johnson 1985 (FAA DOT/FAA/AR-00/25 Table 6), jc.FAIL
V_PULL, L0 = 10.0, 10.0


def cube_study(tag, mesh, plane, t_end, mat, frames=250, debris=False):
    fc = box_faces(mesh)
    b = mesh.bodies[0]
    st = imod.Study(name=tag, type="dynamic")
    st.geometry = imod.Geometry(kind="box", dims={"x": L0, "y": L0, "z": L0})
    st.bodies = [imod.BodySetup(tag=b, name=mesh.body_names[0], material=mat.to_dict())]
    rollers = [fc[(b, "lo", 0)], fc[(b, "lo", 1)], fc[(b, "lo", 2)]] + ([fc[(b, "hi", 1)]] if plane else [])
    st.fixtures = [imod.Fixture(kind="roller", faces=[f], name=f"roller {f}") for f in rollers]
    st.loads = [imod.Load(kind="velocity", faces=[fc[(b, "hi", 2)]], value=V_PULL, direction=[0.0, 0.0, 1.0],
                          curve="constant", name="pull")]
    st.run = imod.RunSettings(end_time_ms=t_end, frames=frames, self_contact=False, auto_mass_scaling=False,
                              debris=debris)
    return st


def exact_ti(D, eps0_s, mat):
    """E3: sum(d eps_p / eps_f) along uniaxial tension at constant end speed (as bench_jc_failure J4): L = L0 + V t,
    eps_p = ln(L / L0) - sigma / E, rate = V / L, eps_f = (D1 + D2 exp(D3 / 3)) (1 + D4 ln max(rate / ref, 1)),
    T* = 0 (the deck writes no heating for this set), floored at EPSF_MIN."""
    L = L0 + V_PULL * np.linspace(0.0, 3.0, 300001)
    q = np.linspace(0.0, 3.0, 300001)
    ep = np.interp(np.log(L / L0), q + mat.hardening().stress(q) / (mat.E * 1e3), q)       # eps = eps_p + sigma / E
    rate_s = V_PULL / L * 1e3
    ef = np.maximum((D[0] + D[1] * math.exp(D[2] / 3.0)) * (1.0 + D[3] * np.log(np.maximum(rate_s / eps0_s, 1.0))),
                    jc.epsf_min(D))
    dmg = np.cumsum(np.diff(ep, prepend=0.0) / ef)
    return float(ep[np.argmax(dmg >= 1.0)]) if dmg[-1] >= 1.0 else float("nan")


def radioss_deletion_strains(fr):
    """Per element OpenRadioss deleted: (plastic strain in its last frame in the mesh, that + its last increment)."""
    last, prev, gone = None, None, None
    for i in range(len(fr)):
        d = results.read_legacy_vtk(fr.files[i])
        cd = d["cell_data"]
        solid = np.isin(d["types"], results._SOLID_TYPES)
        if "PART_ID" in cd:
            solid &= np.asarray(cd["PART_ID"]) > 0
        pe = np.asarray(cd["3DELEM_Plastic_Strain"], float)[solid]
        on = np.asarray(cd["EROSION_STATUS"])[solid] != 0
        if last is None:
            last, prev = pe.copy(), pe.copy()
        upd = on
        prev[upd], last[upd] = last[upd], pe[upd]
        gone = ~on
    lo = last[gone]
    return lo, lo + (last[gone] - prev[gone])


def failure_time(plane, mat, eps_p):
    """When the evenly stretched cube reaches the plastic strain eps_p (ms): L0 + V t = L0 exp(eps); uniaxial tension
    eps = eps_p + s / E; plane strain eps = sqrt(3) / 2 eps_p + (1 - nu^2) 2 / sqrt(3) s / E (s: flow stress, the
    largest stress is 2 / sqrt(3) s)."""
    e = float(mat.hardening().stress(np.array([eps_p]))[0]) / (mat.E * 1e3)
    k = 2.0 / math.sqrt(3.0)
    return L0 / V_PULL * (math.exp(eps_p / k + (1 - mat.nu ** 2) * k * e if plane else eps_p + e) - 1.0)


def erosion_case(tag, plane, t_end, D, exact_fn, debris=False):
    work = os.path.join(OUT, "cube_mesh")
    mesh = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": L0, "y": L0, "z": L0}, "scale_to_mm": 1.0},
                             "mesh", 2.5, 0.5, work)
    name = f"B5 test metal ({tag})"
    jc.FAIL[name] = dict(D=D, eps0=1.0, src="B5 benchmark constants")
    # a tensile strength reached at a strain of 0.9 keeps the tension uniform (no neck) beyond the failure strains
    mat = materials.Material(name, 7850, 200.0, 0.3, 300.0, 450.0, 0.9, 1.0)
    exact = exact_fn(mat)
    st = cube_study(tag, mesh, plane, t_end, mat, debris=debris)
    rw = os.path.join(OUT, tag.lower(), "radioss")
    t0 = time.time()
    fr = radioss(st, mesh, rw)
    t_r = time.time() - t0
    first = next((i for i in range(len(fr)) if fr.broken(i)[0] > 0), None)
    ok = True
    if first is None or first < 2:
        ok &= verdict(f"{tag} OpenRadioss", False, f"no erosion seen ({fr.broken(len(fr) - 1)})")
    else:
        # first deletion (bench_jc_failure's bracket: the largest plastic strain of the last frame before it) - shown
        pe = [float(np.max(fr.values(i, "peeq")[0])) for i in (first - 2, first - 1)]
        lo1, hi1 = pe[1], 2 * pe[1] - pe[0]
        # scored as the check is: per deleted element, its plastic strain in the last frame it was in the mesh and
        # that plus its last frame-to-frame increment (the next frame extrapolated); the median of each
        lo, hi = radioss_deletion_strains(fr)
        mlo, mhi = float(np.median(lo)), float(np.median(hi))
        good = mlo * 0.98 <= exact <= mhi * 1.02
        ok &= verdict(f"{tag} OpenRadioss", good, f"median plastic strain of the {len(lo)} deleted elements between "
                      f"{mlo:.4f} and {mhi:.4f} (exact {exact:.4f}); first deletion between {lo1:.4f} and {hi1:.4f}; "
                      f"{fr.broken(len(fr) - 1)[0]} of {fr.broken(len(fr) - 1)[1]} deleted by the end, {t_r:.0f} s")
    t0 = time.time()
    r = explicit.run(st, mesh)
    t_o = time.time() - t0
    pf = r["peeq_fail"][np.isfinite(r["peeq_fail"])]
    if not len(pf):
        ok &= verdict(f"{tag} check", False, "no element deleted")
    else:
        med = float(np.median(pf))
        ok &= verdict(f"{tag} check", abs(med / exact - 1) <= 0.02,
                      f"median plastic strain of the {len(pf)} deleted elements {med:.4f} (first deletion "
                      f"{pf[np.nanargmin(r['t_fail'][np.isfinite(r['peeq_fail'])])]:.4f}, range {pf.min():.4f} .. "
                      f"{pf.max():.4f}), exact {exact:.4f} ({abs(med / exact - 1) * 100:.2f} %), {t_o:.0f} s")
    print(f"   check: {r['info']}", flush=True)
    t_ex = failure_time(plane, mat, exact)
    for who, t_f in (("OpenRadioss", crosscheck.radioss_first_erosion(rw)),
                     ("check", float(np.nanmin(r["t_fail"])) if len(pf) else None)):
        ok &= verdict(f"{tag} {who} first deletion", t_f is not None and abs(t_f / t_ex - 1) <= 0.03, "none" if t_f is
                      None else f"{t_f:.5f} ms, exact {t_ex:.5f} ms ({(t_f / t_ex - 1) * 100:+.2f} %)")
    ok &= show_cross(tag, r, rw) if not debris else True
    return ok, r, rw


def erosion():
    global V_PULL
    ok = True
    for tag, plane, t_end, D, ex in (
            ("E1", False, 0.9, D_TEST, lambda m: jc.failure_strain(D_TEST, 1 / 3)),
            ("E2", True, 0.7, D_TEST, lambda m: jc.failure_strain(D_TEST, 1 / math.sqrt(3))),
            ("E3", False, 1.0, D_TI, lambda m: exact_ti(D_TI, 1.0, m))):
        # E3 breaks at a strain of 0.13, where the waves of a sudden 10 m/s still scatter the first element 3.5 to 4 % early in
        # time (the median strain was right). Pulled at 3 m/s: a third of the waves; the exact answer takes the slower rate
        V_PULL = 3.0 if tag == "E3" else 10.0
        ok &= erosion_case(tag, plane, t_end, D, ex)[0]
    return ok


def debris():
    """Informative: the E1 bar with debris on - what the cross-check then says (debris is not modelled)."""
    _ok, r, rw = erosion_case("E1D", False, 0.9, D_TEST, lambda m: jc.failure_strain(D_TEST, 1 / 3), debris=True)
    th = results.TimeHistory.find(rw)
    ms = th.part_series("MASS")
    for k, v in ms.items():
        print(f"   OpenRadioss part '{k}': mass {v[0]:.6g} -> {v[-1]:.6g} kg", flush=True)
    status, rows, info = crosscheck.evaluate(r, rw)
    return verdict("E1D debris on: the cross-check refuses", status == "unsupported", f"{status} - {info}")


def main(args):
    cases = {"loads": loads, "contact": contact, "erosion": erosion, "debris": debris}
    pick = [a for a in args if a in cases] or ["loads", "contact", "erosion"]
    ok = True
    for k in pick:
        try:
            ok &= bool(cases[k]())
        except Exception as e:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            print(f"{k} ERROR {type(e).__name__}: {e}  FAIL", flush=True)
            ok = False
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
