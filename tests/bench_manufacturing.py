"""Manufacturing study (C5) benchmarks: casting, welding, additive manufacturing - each on scikit-fem AND FEniCSx
(two independent enthalpy solvers, modules/manufacturing/heat_*.py) against exact answers. Sources of every formula
and constant: docs/research_manufacturing.md.

Casting
  C1 two-phase Neumann solidification: a liquid bar at Ti = 1100 degC above its melting point Tm = 1000, the end
     x = 0 held at Tw = 800 from t = 0; solid front s = 2 lam sqrt(alpha t) and the temperature profile (exact)
  C2 casting poured into a MOULD body (perfect contact, the mould a body with its own properties): the three-region
     similarity solution (mould, solid shell, liquid with superheat) - front, contact temperature Tc (exact)
  C3 interface heat transfer coefficient between casting and mould (split interface): a thin casting against a
     chill held at T0 - total solidification time rho L (V/A) / (h (Tm - T0)) + superheat time (exact for Bi -> 0)
  C4 Chvorinov's rule (sanity): an aluminium cube in a silica-sand mould (1/8 model), total solidification time
     against B (V/A)^2 with the mould-controlled constant B; the last point to freeze is the centre of the cube
Welding
  W1 moving Goldak (Gaussian, c_f = c_r) source on a thick body: temperatures at points beside and below the path
     against the exact transient solution (time integral of the Gaussian heat kernel); far field vs Rosenthal
  W2 thin plate, source through the thickness: against the exact line-source solution (Rosenthal thin plate limit)
  W3 bead on plate with melting + residual stress, the two full chains compared (study verdict)
  W4 mesh convergence of the peak temperature and the fusion zone at the moving source, both solvers
Additive
  A1 layer activation: layers deposited at T_dep on an insulated bar every dt_layer - the temperature against the
     exact 1-D solution (Fourier cosine series on the growing bar)
  A2 / A4 element birth in the thermo-plastic stage: a bar built at once / a bar born against an older one (shared
     nodes), exact uniaxial answers;  A3 a wall built in 4 layers with residual stress, the two chains compared
  C5 published: Krajewski et al. 2014 Al plate in green sand (measured 186 s)
Sheet-forming springback (FEniCSx finite-strain J2 + CalculiX *PLASTIC NLGEOM, modules/manufacturing/springback*.py)
  S0 the exact reference itself (springback_exact.py, no finite elements): converged in the thickness mesh and the
     load steps; the elastic limit (M = E' t^3 kappa / 12); the classical closed form (Gardiner's R_i / R_f = 1 - 3x +
     4x^3 with the plane-strain moduli) against it - the closed form's own simplifications, printed and bounded
  S1 elastic - perfectly plastic strip of a wide sheet (E 70 GPa, nu 0.3, yield 150 MPa, t 1 mm) bent to 90 degrees
     at R = 25 mm in pure bending, released: each solver against the exact answer for EVERY scored output, and the two
     solvers against each other
  S2 the same strip with linear hardening (H = 1500 MPa)
  S3 the same material bent below first yield (10 degrees at R = 300 mm): it springs all the way back - the angle
     after release, R_i / R_f and the residual stresses near zero, scored on the bend angle, on 1 and on S; the study
     verdict (solvers.verdict) must say 'verified'
  Scored outputs and tolerances (fixed before the first run): bending moment under load 1 %; bend radius under load
  (mid-thickness) 0.5 %; bend angle after release 0.5 %; springback angle 2 %; R_i / R_f 0.5 %; residual stress at the
  outer and inner faces within 3 % of the plane-strain yield stress S = 2 sigma_y / sqrt 3. The same bands between the
  two solvers.

    python tests/bench_manufacturing.py [C1 C2 ... S0 S1 S2 S3] [scikit-fem|FEniCSx|CalculiX]
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model  # noqa: E402
from solverstudio.modules.manufacturing import process, exact  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "manufacturing")
RESULTS = {}


def report(tag, ok, text):
    print(f"{tag} {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    RESULTS.setdefault(tag.split()[0], []).append(ok)
    return ok


def metal(name, rho, k, c, L, Tm, half=0.5):
    m = materials.Material(name, rho, 100.0, 0.3, 0, 0, 0).to_dict()
    m.update(k_wmk=k, cp=c, latent_heat=L, t_solidus=Tm - half, t_liquidus=Tm + half)
    return m


def solid_vol(mesh, r, bodies, i):
    """Solid volume (mm^3) of the casting at frame i (1 - liquid fraction, element means, linear sub-tets)."""
    T4, parent, _t3, _f3 = process.linear_parts(mesh)
    sel = np.isin(np.asarray(mesh.tet_body)[parent], bodies)
    X = mesh.nodes[T4[sel]]
    vol = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6
    fl = np.asarray(r.liquid_frames[i])[T4[sel]].mean(axis=1)
    return float(((1 - fl) * vol).sum())


def runs(st, m, tag, solvers):
    out = {}
    for n in solvers:
        try:
            out[n] = process.run(n, st, m, os.path.join(OUT, tag, n.replace(" ", "_")))
            print(f"  {tag} {n}: {out[n].seconds:.1f} s; {out[n].notes[0] if out[n].notes else ''}", flush=True)
        except Exception as e:  # noqa: BLE001
            report(tag, False, f"{n} failed: {e}")
    return out


def agree(tag, vals, tol, what):
    if len(vals) >= 2:
        v = list(vals.values())
        sp = (max(v) - min(v)) / max(abs(x) for x in v)
        report(tag, sp < tol, f"solvers agree on {what} within {sp * 100:.3f} % (band {tol * 100:g} %): "
               + ", ".join(f"{k} {x:.5g}" for k, x in vals.items()))


# ------------------------------------------------------------------------------------------------------------ casting
def c1(solvers):
    """Two-phase Neumann."""
    RHO, K, C, L, TM, TI, TW = 7000.0, 50.0, 500.0, 250e3, 1000.0, 1100.0, 800.0
    geo = {"kind": "box", "path": "", "dims": {"x": 100, "y": 2, "z": 2}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", 1.0, 0.5, os.path.join(OUT, "C1", "mesh"))
    st = model.StructStudy(name="c1", type="manufacturing", material=metal("C1 metal", RHO, K, C, L, TM), quadratic=True)
    st.cp, st.conductivity, st.t_end, st.n_steps, st.t_init = C, K, 30.0, 300, TI
    st.mfg = {"process": "casting", "t_pour": TI, "t_mould": 20.0}
    st.loads = [model.Load("temperature", [m.find_face([-50, 0, 1])], TW)]
    ex = exact.neumann_two_phase(K, K, RHO, C, C, L, TM, TI, TW)
    res = runs(st, m, "C1", solvers)
    fronts = {}
    for n, r in res.items():
        errs = []
        for tq in (10.0, 20.0, 30.0):
            i = int(np.argmin(np.abs(np.asarray(r.times) - tq)))
            s_num = solid_vol(m, r, m.bodies, i) / 4.0
            s_ex = float(ex["front"](r.times[i])) * 1e3
            errs.append((r.times[i], s_num, s_ex, s_num / s_ex - 1))
        fronts[n] = errs[-1][1]
        report("C1", all(abs(e[3]) < 0.02 for e in errs), f"{n}: front " + "; ".join(
            f"t {t:g} s {a:.3f} mm (exact {b:.3f}, {e * 100:+.2f} %)" for t, a, b, e in errs) + " [band 2 %]")
        x = m.nodes[:, 0] + 50.0
        tq = r.times[-1]
        s = float(ex["front"](tq)) * 1e3
        errs = []
        for xq in (0.5 * s, 1.5 * s):
            sel = np.abs(x - xq) < 0.3
            Tn = float(np.asarray(r.frames[-1])[sel].mean())
            xm = float(x[sel].mean())
            Te = float(ex["T"](np.array([xm * 1e-3]), tq)[0])
            errs.append((xm, Tn, Te, (Tn - Te) / (TI - TW)))
        report("C1", all(abs(e[3]) < 0.01 for e in errs), f"{n}: T at 30 s " + "; ".join(
            f"x {a:.2f} mm {b:.2f} degC (exact {c_:.2f}, {e * 100:+.2f} % of Ti - Tw)" for a, b, c_, e in errs)
               + " [band 1 %]")
    agree("C1", fronts, 0.01, "the front at 30 s")


def bar_parts(parts, size, tag, split=False):
    """Bodies along x with a 1 x 1 mm cross-section, imprinted (one conformal mesh, or split interfaces)."""
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True,
           "dims": {"parts": [{"kind": "box", "p0": [x0, -0.5, -0.5], "size": [x1 - x0, 1, 1], "name": nm}
                              for nm, x0, x1 in parts]}}
    m = mesher.run_mesher(geo, "mesh2", size, 0.5, os.path.join(OUT, tag, "mesh"))
    if split:
        geo = dict(geo, split_faces=[int(f) for f, _a, _b in m.interfaces])
        m = mesher.run_mesher(geo, "mesh2", size, 0.5, os.path.join(OUT, tag, "mesh_split"))
    return m


def cast_body(m):
    return [b for b, nm in zip(m.bodies, m.body_names) if "Cast" in nm]


def c2(solvers):
    """Casting poured into a mould body, perfect contact: three-region exact solution."""
    RHO, K, C, L, TM, TP, T0 = 7000.0, 50.0, 500.0, 250e3, 1000.0, 1050.0, 20.0
    KM, RHOM, CM = 5.0, 3000.0, 800.0
    m = bar_parts([("Mould", -40, 0), ("Casting", 0, 60)], 0.6, "C2")
    mould = materials.Material("C2 mould", RHOM, 1.0, 0.3, 0, 0, 0).to_dict()
    mould.update(k_wmk=KM, cp=CM)
    cb = cast_body(m)
    st = model.StructStudy(name="c2", type="manufacturing", material=metal("C2 metal", RHO, K, C, L, TM),
                           quadratic=True)
    st.body_materials = {str(b): mould for b in m.bodies if b not in cb}
    st.cp, st.conductivity, st.t_end, st.n_steps = C, K, 20.0, 200
    st.mfg = {"process": "casting", "t_pour": TP, "t_mould": T0, "cast_bodies": cb}
    st.loads = [model.Load("temperature", [m.find_face([-40, 0, 0])], T0)]
    ex = exact.mould_casting(KM, RHOM, CM, K, K, RHO, C, C, L, TM, TP, T0)
    res = runs(st, m, "C2", solvers)
    fronts = {}
    x = m.nodes[:, 0]
    for n, r in res.items():
        errs = []
        for tq in (5.0, 10.0, 20.0):
            i = int(np.argmin(np.abs(np.asarray(r.times) - tq)))
            s_num = solid_vol(m, r, cb, i) / 1.0
            s_ex = float(ex["front"](r.times[i])) * 1e3
            errs.append((r.times[i], s_num, s_ex, s_num / s_ex - 1))
        fronts[n] = errs[-1][1]
        report("C2", all(abs(e[3]) < 0.03 for e in errs), f"{n}: shell " + "; ".join(
            f"t {t:g} s {a:.3f} mm (exact {b:.3f}, {e * 100:+.2f} %)" for t, a, b, e in errs) + " [band 3 %]")
        sel = np.abs(x) < 1e-9
        tq = r.times[-1]
        Tc = float(np.asarray(r.frames[-1])[sel].mean())
        rows = [("contact x 0", Tc, ex["Tc"])]
        for xq in (-3.0, 0.5e3 * float(ex["front"](tq))):
            s_ = np.abs(x - xq) < 0.31
            xm = float(x[s_].mean())
            rows.append((f"x {xm:.2f}", float(np.asarray(r.frames[-1])[s_].mean()),
                         float(ex["T"](np.array([xm * 1e-3]), tq)[0])))
        report("C2", all(abs(a - b) / (TP - T0) < 0.01 for _l, a, b in rows), f"{n}: T at {tq:g} s " + "; ".join(
            f"{l_} mm {a:.2f} degC (exact {b:.2f}, {(a - b) / (TP - T0) * 100:+.2f} % of Tp - T0)"
            for l_, a, b in rows) + " [band 1 %]")
    agree("C2", fronts, 0.01, "the shell at 20 s")


def c3(solvers):
    """Interface heat transfer coefficient: thin casting on a chill held at T0."""
    RHO, K, C, L, TM, TP, T0, H = 7000.0, 1000.0, 500.0, 250e3, 1000.0, 1050.0, 20.0, 1000.0
    m = bar_parts([("Chill", -5, 0), ("Casting", 0, 10)], 0.5, "C3", split=True)
    chill = materials.Material("C3 chill", 7800, 200.0, 0.3, 0, 0, 0).to_dict()
    chill.update(k_wmk=5000.0, cp=460.0)
    cb = cast_body(m)
    st = model.StructStudy(name="c3", type="manufacturing", material=metal("C3 metal", RHO, K, C, L, TM),
                           quadratic=True)
    st.body_materials = {str(b): chill for b in m.bodies if b not in cb}
    st.cp, st.conductivity, st.t_end, st.n_steps = C, K, 24.0, 240
    f = int(m.interfaces[0][0])
    from solverstudio.core.mesher import SPLIT_OFFSET
    st.mfg = {"process": "casting", "t_pour": TP, "t_mould": T0, "cast_bodies": cb, "ihtc": H}
    st.tcr = [{"a": [f], "b": [f + SPLIT_OFFSET], "h": H * 1e-6}]
    st.loads = [model.Load("temperature", [m.find_face([-5, 0, 0])], T0)]
    t1, t_ex = exact.interface_controlled(RHO, C, L, H, TM, TP, T0, 0.010)
    res = runs(st, m, "C3", solvers)
    tt = {}
    for n, r in res.items():
        t_num = r.mfg.get("t_total", float("nan"))
        tt[n] = t_num
        report("C3", abs(t_num / t_ex - 1) < 0.02, f"{n}: total solidification time {t_num:.3f} s (exact "
               f"{t_ex:.3f} s = superheat {t1:.3f} s + rho L (V/A) / (h dT); {(t_num / t_ex - 1) * 100:+.2f} %, "
               f"Biot {H * 0.01 / K:.3g}) [band 2 %]")
        # the temperature drop across the interface: the heat flux q = h (T_cast - T_chill)
        x = m.nodes[:, 0]
        i = int(np.argmin(np.abs(np.asarray(r.times) - 0.5 * t_ex)))
        Tf = np.asarray(r.frames[i])
        on_c = np.isin(np.arange(len(x)), process.body_nodes(m, cb)) & (np.abs(x) < 1e-9)
        on_m = (~np.isin(np.arange(len(x)), process.body_nodes(m, cb))) & (np.abs(x) < 1e-9)
        drop = float(Tf[on_c].mean() - Tf[on_m].mean())
        exd = TM - T0                       # during solidification: the casting at Tm, the chill at ~T0
        report("C3", abs(drop / exd - 1) < 0.02, f"{n}: drop across the interface at {r.times[i]:.2f} s "
               f"{drop:.2f} K (exact Tm - T0 = {exd:g} K for a chill held at T0, {(drop / exd - 1) * 100:+.2f} %) "
               "[band 2 %]")
    agree("C3", tt, 0.01, "the solidification time")


def pure_al():
    """Pure aluminium (docs/research_manufacturing.md E)."""
    return metal("Pure aluminium (casting test)", 2700.0, 237.0, 900.0, 3.97e5, 660.0)


def sand():
    return dict(process.MOULDS["Silica sand mould"])


def c4(solvers):
    """Chvorinov's rule on a plate of pure aluminium in a silica-sand mould (half-plate, 1-D)."""
    al, sd = pure_al(), sand()
    TP, T0 = 700.0, 20.0
    half = 6.0
    m = bar_parts([("Mould", -16, 0), ("Casting", 0, half)], 0.4, "C4")
    cb = cast_body(m)
    st = model.StructStudy(name="c4", type="manufacturing", material=al, quadratic=True)
    st.body_materials = {str(b): sd for b in m.bodies if b not in cb}
    st.cp, st.conductivity, st.t_end, st.n_steps = al["cp"], al["k_wmk"], 140.0, 280
    st.mfg = {"process": "casting", "t_pour": TP, "t_mould": T0, "cast_bodies": cb}
    st.loads = []                                       # insulated outside (the sand is deep enough)
    B = exact.chvorinov_B(sd["k_wmk"], sd["density"], sd["cp"], al["density"], al["latent_heat"], al["cp"], 660.0, TP,
                          T0)
    t_ch = B * (half * 1e-3) ** 2
    res = runs(st, m, "C4", solvers)
    tt = {}
    for n, r in res.items():
        t_num = r.mfg.get("t_total", float("nan"))
        tt[n] = t_num
        report("C4", abs(t_num / t_ch - 1) < 0.10, f"{n}: half-plate {half:g} mm solidifies in {t_num:.2f} s; "
               f"Chvorinov B (V/A)^2 = {B * 1e-6:.4g} s/mm^2 x {half:g}^2 = {t_ch:.2f} s ({(t_num / t_ch - 1) * 100:+.2f} %; "
               "Chvorinov neglects the metal's own conduction and the mould's curvature) [sanity band 10 %]")
    agree("C4", tt, 0.02, "the solidification time")


# ------------------------------------------------------------------------------------------------------------ welding
def weld_case(tag, thin, solvers):
    """Moving Gaussian ellipsoid (Goldak c_f = c_r) on a half model (y >= 0: the symmetry plane is insulated, the half
    model gets half the power), no melting (pure conduction: the exact answer is linear)."""
    RHO, K, C = 7800.0, 30.0, 500.0
    Q, V, A = 1000.0, 5.0, 3.0                         # W (full source), mm/s, mm (all three semi-axes)
    X0, X1 = 8.0, 34.0                                 # path start / end (mm)
    if thin:
        d = 2.0
        geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
            {"kind": "box", "p0": [0, 0, -d], "size": [44, 22, d], "name": "Plate"}]}}
        refine = [{"center": [x, 0, -1], "radius": 6.0, "size": 0.9} for x in np.arange(X0, X1 + 7, 3.0)]
        size = 2.5
    else:
        geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
            {"kind": "box", "p0": [0, 0, -22], "size": [44, 22, 22], "name": "Block"}]}}
        refine = [{"center": [x, 0, 0], "radius": 7.0, "size": 1.0} for x in np.arange(X0, X1 + 7, 3.0)]
        size = 5.0
    geo["refine"] = refine
    m = mesher.run_mesher(geo, "mesh2", size, 0.1, os.path.join(OUT, tag, "mesh"))
    mat = materials.Material(f"{tag} steel (no melting)", RHO, 200.0, 0.3, 0, 0, 0).to_dict()
    mat.update(k_wmk=K, cp=C)
    st = model.StructStudy(name=tag, type="manufacturing", material=mat, quadratic=True)
    st.cp, st.conductivity, st.t_init = C, K, 20.0
    t_end = (X1 - X0) / V
    st.t_end, st.n_steps = t_end, 260
    t_q = 4.0                                          # compare at 4 s: the source at x = 28
    xs = X0 + V * t_q
    pts = [[xs - 3, 3, 0], [xs - 6, 4.5, 0], [xs, 6, 0], [xs - 10, 3, 0]] if thin else \
        [[xs - 3, 3, 0], [xs, 0, -4], [xs - 6, 4.5, -2], [xs, 6, 0], [xs - 10, 3, -3]]
    st.mfg = {"process": "welding", "power": Q / 2, "speed": V, "path": [[X0, 0, 0], [X1, 0, 0]],
              "depth_dir": [0, 0, -1], "a": A, "b": 0.0 if thin else A, "cf": A, "cr": A, "ff": 1.0, "fr": 1.0,
              "probes": pts}
    st.loads = [model.Load("convection", [m.find_face([1e-3, 11, -1 if thin else -11])], 1e-9, value2=20.0)]
    res = runs(st, m, tag, solvers)
    vals = {}
    for n, r in res.items():
        mm = r.mfg
        it = int(np.argmin(np.abs(mm["probe_t"] - t_q)))
        tt = float(mm["probe_t"][it])
        Pn = m.nodes[mm["probe_nodes"]]
        ex = exact.gauss_source_T(Pn * 1e-3, tt, Q, RHO, C, K, V * 1e-3, A * 1e-3, 0.0 if thin else A * 1e-3,
                                  A * 1e-3, x0=X0 * 1e-3, thin=(d * 1e-3 if thin else None)) + 20.0
        num = mm["probe_T"][it]
        rows = [(p, a, b) for p, a, b in zip(Pn, num, ex)]
        peak = max(ex) - 20.0
        good = all(abs(a - b) / peak < 0.03 for _p, a, b in rows)
        report(tag, good, f"{n}: T at {tt:g} s (source at x {X0 + V * tt:g} mm): " + "; ".join(
            f"({p[0]:.1f}, {p[1]:.1f}, {p[2]:.1f}) {a:.1f} degC (exact {b:.1f}, {(a - b) / peak * 100:+.2f} %)"
            for p, a, b in rows) + " [band 3 % of the largest rise]")
        vals[n] = float(num[0])
    agree(tag, vals, 0.02, "the temperature at P1")
    # the reference reduces to Rosenthal: a point-like source (0.05 mm) after a long travel (quasi-steady), points
    # behind and beside it - Rosenthal's point source (thick) / line source (thin plate)
    tl = 400.0
    pr = np.array([[V * tl - 4.0, 3.0, 0.0 if thin else -1.0], [V * tl - 10.0, 2.0, 0.0 if thin else -3.0],
                   [V * tl + 1.5, 2.5, 0.0]])
    ref = exact.gauss_source_T(pr * 1e-3, tl, Q, RHO, C, K, V * 1e-3, 5e-5, 0.0 if thin else 5e-5, 5e-5,
                               thin=(d * 1e-3 if thin else None), n=8000)
    xi = (pr[:, 0] - V * tl) * 1e-3
    ros = (exact.rosenthal_thin(xi, pr[:, 1] * 1e-3, Q, K, K / RHO / C, V * 1e-3, d * 1e-3) if thin else
           exact.rosenthal_thick(xi, pr[:, 1] * 1e-3, pr[:, 2] * 1e-3, Q, K, K / RHO / C, V * 1e-3))
    e_ = np.abs(ref / ros - 1)
    report(tag, float(e_.max()) < 0.002, "the exact reference with a 0.05 mm source after 400 s vs Rosenthal's "
           f"{'line' if thin else 'point'} source: " + "; ".join(f"{a:.2f} K vs {b:.2f} K" for a, b in zip(ref, ros))
           + f" (largest {float(e_.max()) * 100:.3f} %) [band 0.2 %]")


def w1(solvers):
    weld_case("W1", False, solvers)


def w2(solvers):
    weld_case("W2", True, solvers)


# ------------------------------------------------------------------------------------------------------------ additive
def a1(solvers):
    """Layer activation: a 1 x 1 mm bar, substrate 10 mm at 20 degC, 4 layers of 1 mm deposited at 1000 degC every
    2 s on top, every face insulated; the bar's mean temperature (energy) and profile at 12 s against the exact 1-D
    cosine series."""
    RHO, K, C, T0, TD = 7800.0, 30.0, 500.0, 20.0, 1000.0
    parts = [{"kind": "box", "p0": [-0.5, -0.5, -10], "size": [1, 1, 10], "name": "Build plate"}]
    parts += [{"kind": "box", "p0": [-0.5, -0.5, float(k)], "size": [1, 1, 1], "name": "Wall"} for k in range(4)]
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "dims": {"parts": parts}}
    m = mesher.run_mesher(geo, "mesh2", 0.5, 0.5, os.path.join(OUT, "A1", "mesh"))
    mat = materials.Material("A1 metal (no melting)", RHO, 200.0, 0.3, 0, 0, 0).to_dict()
    mat.update(k_wmk=K, cp=C)
    st = model.StructStudy(name="a1", type="manufacturing", material=mat, quadratic=True)
    st.cp, st.conductivity, st.t_init, st.t_end, st.n_steps = C, K, T0, 12.0, 240
    plate = [b for b, nm in zip(m.bodies, m.body_names) if "plate" in nm.lower()]
    st.mfg = {"process": "am", "plate_bodies": plate, "layer": 1.0, "layer_time": 2.0, "t_dep": TD,
              "build_dir": [0, 0, 1], "probes": [[0, 0, -9.5], [0, 0, -3], [0, 0, 0.5], [0, 0, 3.5]]}
    nl = process.n_layers(st, m)
    alpha = K / (RHO * C) * 1e6
    f, mean_ex, L = exact.layers_1d(10.0, 1.0, nl, 2.0, T0, TD, alpha, 12.0)
    st.loads = [model.Load("convection", [m.find_face([0, 0, -10])], 1e-12, value2=T0)]
    res = runs(st, m, "A1", solvers)
    T4, parent, _t3, _f3 = process.linear_parts(m)
    X = m.nodes[T4]
    vol = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6
    vals = {}
    for n, r in res.items():
        Te = np.asarray(r.temp)[T4].mean(axis=1)
        mean = float((Te * vol).sum() / vol.sum())
        report("A1", nl == 4 and abs(mean - mean_ex) / (TD - T0) < 0.002,
               f"{n}: {nl} layers; mean temperature at 12 s {mean:.3f} degC (exact energy balance {mean_ex:.3f}, "
               f"{(mean - mean_ex) / (TD - T0) * 100:+.3f} % of T_dep - T0) [band 0.2 %]")
        Pn = m.nodes[r.mfg["probe_nodes"]]
        num = r.mfg["probe_T"][-1]
        ex = f(Pn[:, 2] + 10.0)
        good = all(abs(a - b) / (TD - T0) < 0.01 for a, b in zip(num, ex))
        report("A1", good, f"{n}: T at 12 s " + "; ".join(f"z {p[2]:+.2f} mm {a:.2f} degC (exact {b:.2f}, "
                                                           f"{(a - b) / (TD - T0) * 100:+.2f} %)"
                                                           for p, a, b in zip(Pn, num, ex)) + " [band 1 %]")
        vals[n] = float(num[-1])
        # during the build: 0.5 s after the 4th layer was laid (steep profile at the top)
        f2, _m2, L2 = exact.layers_1d(10.0, 1.0, nl, 2.0, T0, TD, alpha, 6.5)
        it = int(np.argmin(np.abs(r.mfg["probe_t"] - 6.5)))
        num2 = r.mfg["probe_T"][it]
        ex2 = f2(np.minimum(Pn[:, 2] + 10.0, L2))
        good = all(abs(a - b) / (TD - T0) < 0.02 for a, b in zip(num2, ex2))
        report("A1", good, f"{n}: T at {r.mfg['probe_t'][it]:g} s " + "; ".join(
            f"z {p[2]:+.2f} mm {a:.2f} degC (exact {b:.2f}, {(a - b) / (TD - T0) * 100:+.2f} %)"
            for p, a, b in zip(Pn, num2, ex2)) + " [band 2 %]")
    agree("A1", vals, 0.01, "the top temperature")


# ------------------------------------------------------------------------------------------------- residual stress
def m1(solvers_unused):
    """Thermo-elastic-plastic machinery: a bar held at both ends (free sideways), heated uniformly by 500 K and cooled
    back - axial stress after every step against the exact uniaxial elastic-plastic answer (yield at
    sy / (E alpha) = 104 K; residual tension after cooling), on scikit-fem and CalculiX."""
    from solverstudio.modules.manufacturing import mech
    E, NU, AL, SY, H = 200e3, 0.3, 12e-6, 250.0, 2000.0
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 4, "z": 4}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", 2.0, 0.5, os.path.join(OUT, "M1", "mesh"))
    st = model.StructStudy(name="m1", type="manufacturing", material=metal("M1", 7800, 30, 500, 2e5, 1400),
                           quadratic=True)
    st.fixtures = [model.Fixture("fix_x", [m.find_face([-10, 0, 2])]), model.Fixture("fix_x", [m.find_face([10, 0, 2])]),
                   model.Fixture("fix_y", [m.find_face([0, -2, 2])]), model.Fixture("fix_z", [m.find_face([0, 0, 0])])]
    path = [0, 100, 200, 300, 400, 500, 375, 250, 125, 0]
    frames = np.array([np.full(len(m.nodes), 20.0 + d) for d in path])
    n = len(m.tets)
    mat = dict(E=np.full(n, E), nu=np.full(n, NU), alpha=np.full(n, AL), sy=np.full(n, SY), H=np.full(n, H))
    ex = mech.uniaxial_constrained(E, AL, SY, H, path)
    mid = np.linalg.norm(m.nodes - np.array([0, 0, 2]), axis=1) < 3.0
    res = {}
    for name in ("scikit-fem", "CalculiX"):
        wd = os.path.join(OUT, "M1", name)
        try:
            jp = mech.prepare(st, m, frames, np.arange(len(path), dtype=float), np.full(n, -np.inf), wd, T_ref=20.0,
                              mat=mat)
            r = mech.run(name, jp, wd)
        except Exception as e:  # noqa: BLE001
            report("M1", False, f"{name} failed: {e}")
            continue
        sxx = float(np.asarray(r["stress"])[mid, 0].mean())
        vm = float(np.asarray(r["vm"])[mid].mean())
        res[name] = sxx
        e_ = abs(sxx - ex[-1]) / SY
        report("M1", e_ < 0.01 and abs(vm - abs(ex[-1])) / SY < 0.01,
               f"{name}: residual axial stress after heating by 500 K and cooling {sxx:.2f} MPa, von Mises {vm:.2f} "
               f"(exact {ex[-1]:.2f}; at the hottest point {ex[4]:.2f}; elastic-perfectly plastic limit +sy = {SY:g}) "
               "[band 1 % of sy]")
        Pn = m.nodes[mid]
        ux = np.asarray(r["disp"])[mid, 1]
        lat = float(np.max(np.abs(np.asarray(r["disp"])[:, 0])))
        report("M1", lat < 1e-6 * 20, f"{name}: the ends stay put (largest axial displacement {lat:.2e} mm)")
    agree("M1", res, 0.01, "the residual stress")


def a2(solvers_unused):
    """Element birth in the thermo-plastic stage: the bar of M1 (ends held, free sideways) is BUILT at t = 1 at
    T_dep = 820 degC (strain-free then) and cools to 20 degC: axial residual stress against the exact uniaxial answer
    for a temperature path 0 -> -800 K from the birth state (scikit-fem element birth vs CalculiX *MODEL CHANGE ADD)."""
    from solverstudio.modules.manufacturing import mech
    E, NU, AL, SY, H = 200e3, 0.3, 12e-6, 250.0, 2000.0
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 4, "z": 4}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", 2.0, 0.5, os.path.join(OUT, "M1", "mesh"))
    st = model.StructStudy(name="a2", type="manufacturing", material=metal("A2", 7800, 30, 500, 2e5, 1400),
                           quadratic=True)
    st.fixtures = [model.Fixture("fix_x", [m.find_face([-10, 0, 2])]), model.Fixture("fix_x", [m.find_face([10, 0, 2])]),
                   model.Fixture("fix_y", [m.find_face([0, -2, 2])]), model.Fixture("fix_z", [m.find_face([0, 0, 0])])]
    temps = [20.0, 820.0, 620.0, 420.0, 220.0, 20.0]
    frames = np.array([np.full(len(m.nodes), t) for t in temps])
    n = len(m.tets)
    mat = dict(E=np.full(n, E), nu=np.full(n, NU), alpha=np.full(n, AL), sy=np.full(n, SY), H=np.full(n, H))
    ex = mech.uniaxial_constrained(E, AL, SY, H, [0.0] + [t - 820.0 for t in temps[2:]])
    mid = np.linalg.norm(m.nodes - np.array([0, 0, 2]), axis=1) < 3.0
    res = {}
    for name in ("scikit-fem", "CalculiX"):
        wd = os.path.join(OUT, "A2", name)
        try:
            jp = mech.prepare(st, m, frames, np.arange(len(temps), dtype=float), np.full(n, 0.5), wd, T_ref=20.0,
                              mat=mat)
            r = mech.run(name, jp, wd)
        except Exception as e:  # noqa: BLE001
            report("A2", False, f"{name} failed: {e}")
            continue
        sxx = float(np.asarray(r["stress"])[mid, 0].mean())
        res[name] = sxx
        report("A2", abs(sxx - ex[-1]) / SY < 0.01, f"{name}: built at 820 degC, cooled to 20 degC: axial stress "
               f"{sxx:.2f} MPa (exact {ex[-1]:.2f}; built stress-free, so 800 K of shrinkage is held) [band 1 % of sy]")
    agree("A2", res, 0.01, "the residual stress")


def a4(solvers_unused):
    """Element birth against OLD material (shared nodes), exact: bar A (x -10..0, held at x = -10, its end x = 0 free)
    is heated from 20 to 820 degC and expands freely (stress-free); bar B (x 0..10, held at x = 10) is then BORN at
    820 degC against A's moved end, strain-free, sharing A's nodes at x = 0; both cool to 20 degC held at both ends.
    After the birth the bar is uniform, so the axial stress everywhere - next to the shared face too - is the exact
    uniaxial answer for 0 -> -800 K (as A2). This is the case that tells which element-birth treatment is right:
    an element born while its shared nodes keep an older state (temperature reference or strain) shows a stress peak
    next to x = 0."""
    from solverstudio.modules.manufacturing import mech
    E, NU, AL, SY, H = 200e3, 0.3, 12e-6, 250.0, 2000.0
    parts = [{"kind": "box", "p0": [-10, -2, 0], "size": [10, 4, 4], "name": "Old"},
             {"kind": "box", "p0": [0, -2, 0], "size": [10, 4, 4], "name": "New"}]
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "dims": {"parts": parts}}
    m = mesher.run_mesher(geo, "mesh2", 2.0, 0.5, os.path.join(OUT, "A4", "mesh"))
    st = model.StructStudy(name="a4", type="manufacturing", material=metal("A4", 7800, 30, 500, 2e5, 1400),
                           quadratic=True)
    st.fixtures = [model.Fixture("fix_x", [m.find_face([-10, 0, 2])]), model.Fixture("fix_x", [m.find_face([10, 0, 2])]),
                   model.Fixture("fix_y", [m.find_face([-5, -2, 2]), m.find_face([5, -2, 2])]),
                   model.Fixture("fix_z", [m.find_face([-5, 0, 0]), m.find_face([5, 0, 0])])]
    temps = [20.0, 820.0, 620.0, 420.0, 220.0, 20.0]
    frames = np.array([np.full(len(m.nodes), t) for t in temps])
    n = len(m.tets)
    newb = [b for b, nm in zip(m.bodies, m.body_names) if nm == "New"]
    t_on = np.where(np.isin(np.asarray(m.tet_body), newb), 0.5, -np.inf)
    mat = dict(E=np.full(n, E), nu=np.full(n, NU), alpha=np.full(n, AL), sy=np.full(n, SY), H=np.full(n, H))
    ex = mech.uniaxial_constrained(E, AL, SY, H, [0.0] + [t - 820.0 for t in temps[2:]])[-1]
    x = m.nodes[:, 0]
    res = {}
    for name in ("scikit-fem", "CalculiX"):
        wd = os.path.join(OUT, "A4", name)
        try:
            jp = mech.prepare(st, m, frames, np.arange(len(temps), dtype=float), t_on, wd, T_ref=20.0, mat=mat)
            r = mech.run(name, jp, wd)
        except Exception as e:  # noqa: BLE001
            report("A4", False, f"{name} failed: {e}")
            continue
        sxx = np.asarray(r["stress"])[:, 0]
        rows = []
        for lab, lo, hi in (("old bar x -7", -8, -6), ("x -1", -1.01, -0.99), ("shared face x 0", -0.01, 0.01),
                            ("x +1", 0.99, 1.01), ("new bar x +5", 4, 6)):
            sel = (x > lo) & (x < hi)
            rows.append((lab, float(sxx[sel].mean())))
        res[name] = rows[2][1]
        report("A4", all(abs(v - ex) / SY < 0.01 for _l, v in rows), f"{name}: axial stress after birth at 820 degC "
               "against the old bar and cooling to 20 degC: " + "; ".join(f"{l_} {v:.2f} MPa" for l_, v in rows)
               + f" (exact {ex:.2f} everywhere) [band 1 % of sy]")
    agree("A4", res, 0.01, "the stress at the shared face")


def w3(solvers):
    """Bead on plate, thermal + residual stress through the study's own path: a 316-type plate 20 x 12 x 3 mm clamped
    at one end, a Goldak source (400 W, 5 mm/s) along the middle, melting with latent heat, cooled from below; the two
    independent chains (scikit-fem heat + scikit-fem J2, FEniCSx heat + CalculiX *PLASTIC) compared output by output
    with the study verdict (3 %; frequencies none)."""
    from solverstudio.modules.structural import solvers as ssv
    ss = materials.get("AISI 316 Stainless, annealed").to_dict()
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 12, "z": 3}, "scale_to_mm": 1.0,
           "refine": [{"center": [x, 0, 3], "radius": 3.0, "size": 0.7} for x in np.arange(-8, 8.5, 1.0)]}
    m = mesher.run_mesher(geo, "mesh2", 2.0, 0.2, os.path.join(OUT, "W3", "mesh"))
    st = model.StructStudy(name="w3", type="manufacturing", material=ss, quadratic=True,
                           conductivity=float(ss.get("k_wmk") or 16.3), cp=float(ss.get("cp") or 500.0))
    st.t_init, st.t_end, st.n_steps = 20.0, 12.0, 120
    st.mfg = {"process": "welding", "power": 500.0, "speed": 5.0, "path": [[-6, 0, 3], [6, 0, 3]],
              "depth_dir": [0, 0, -1], "a": 2.5, "b": 2.5, "cf": 2.5, "cr": 5.0, "ff": 2 / 3, "fr": 4 / 3,
              "probes": [[0, 3, 3], [0, -4, 0], [9, 5, 3]], "mech": True, "mech_steps": 16}
    st.fixtures = [model.Fixture("fixed", [m.find_face([-10, 0, 1.5])])]
    st.loads = [model.Load("convection", [m.find_face([0, 0, 0])], 3000.0, value2=20.0)]
    res = runs(st, m, "W3", solvers)
    if len(res) < 2:
        report("W3", False, "needs both solvers")
        return
    status, names, rows, worst = ssv.verdict(st, list(res.values()))
    for k, v, sp in rows:
        print(f"    {k}: " + ", ".join(f"{x:.5g}" if isinstance(x, float) else str(x) for x in v) + f"  ({sp})",
              flush=True)
    report("W3", status == "verified", f"verdict {status}, largest difference {worst * 100:.2f} % over {len(rows)} "
           f"outputs ({', '.join(names)})")
    # the two thermo-plastic solvers on the SAME temperature history (scikit-fem's): their difference is then theirs
    from solverstudio.modules.manufacturing import mech
    sk = res["scikit-fem"]
    jp = os.path.join(OUT, "W3", "scikit-fem", "mech", "mfg_mech.json")
    try:
        cc = mech.run("CalculiX", jp, os.path.join(OUT, "W3", "ccx_same_T"))
    except Exception as e:  # noqa: BLE001
        report("W3", False, f"CalculiX on scikit-fem's temperatures failed: {e}")
        return
    rows = []
    for i, n_ in enumerate(sk.mfg["probe_nodes"]):
        rows.append((f"|u| P{i + 1}", float(np.linalg.norm(sk.disp[n_])), float(np.linalg.norm(cc["disp"][n_]))))
        rows.append((f"von Mises P{i + 1}", float(sk.vm[n_]), float(cc["vm"][n_])))
    rows.append(("largest |u|", float(np.linalg.norm(sk.disp, axis=1).max()),
                 float(np.linalg.norm(cc["disp"], axis=1).max())))
    worst2 = max(abs(a - b) / max(abs(a), abs(b), 1e-12) for _l, a, b in rows)
    report("W3", worst2 < 0.005, "same temperatures, scikit-fem J2 vs CalculiX *PLASTIC: " + "; ".join(
        f"{l_} {a:.5g} / {b:.5g}" for l_, a, b in rows) + f" (largest difference {worst2 * 100:.3f} %) [band 0.5 %]")


def w4(solvers):
    """Mesh convergence at the moving source (the W3 plate, source and material, a 6 mm path, thermal only): the peak
    temperature and the fusion zone (peak above the liquidus) depth and width on quadratic elements of 1.0, 0.7 and
    0.5 mm along the path (the Goldak sigma = a / sqrt 6 = 1.02 mm), time step proportional to the element size. Both
    solvers integrate the Goldak density against the test functions (Galerkin load, degree-4 rule) - each its own code
    (scikit-fem LinearForm on NumPy; UFL expression of the coordinate in DOLFINx). Checks: the solvers agree at every
    mesh (0.5 %), and the two finest meshes differ by less than 2.5 % (converged)."""
    ss = materials.get("AISI 316 Stainless, annealed").to_dict()
    rows = {}
    for h, nst in ((1.0, 12), (0.7, 17), (0.5, 24)):
        geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 12, "z": 3}, "scale_to_mm": 1.0,
               "refine": [{"center": [x, 0, 3], "radius": 2.0, "size": h} for x in np.arange(-5, 3.01, 0.5)]}
        m = mesher.run_mesher(geo, "mesh2", 2.0, 0.2, os.path.join(OUT, "W4", f"mesh{h:g}"))
        st = model.StructStudy(name="w4", type="manufacturing", material=ss, quadratic=True,
                               conductivity=float(ss.get("k_wmk") or 16.3), cp=float(ss.get("cp") or 500.0))
        st.t_init, st.t_end, st.n_steps = 20.0, 1.2, nst
        st.mfg = {"process": "welding", "power": 500.0, "speed": 5.0, "path": [[-4, 0, 3], [2, 0, 3]],
                  "depth_dir": [0, 0, -1], "a": 2.5, "b": 2.5, "cf": 2.5, "cr": 5.0, "ff": 2 / 3, "fr": 4 / 3,
                  "probes": [[0, 3, 3]], "mech": False}
        st.loads = [model.Load("convection", [m.find_face([0, 0, 0])], 3000.0, value2=20.0)]
        res = runs(st, m, f"W4_{h:g}", solvers)
        for n, r in res.items():
            k = process.key_outputs(st, r)
            rows[(n, h)] = (k["peak temperature (°C)"], k.get("fusion zone depth (mm)", float("nan")),
                            k.get("fusion zone width (mm)", float("nan")))
        print(f"  W4 h {h:g} mm ({len(m.nodes)} nodes): " + "; ".join(
            f"{n} peak {v[0]:.1f} degC, depth {v[1]:.4f}, width {v[2]:.4f} mm"
            for (n, hh), v in rows.items() if hh == h), flush=True)
        if len(res) >= 2:
            a_, b_ = (rows[(n, h)] for n in res)
            sp = max(abs(x - y) / max(abs(x), abs(y)) for x, y in zip(a_, b_))
            report("W4", sp < 0.005, f"h {h:g} mm: the two solvers agree on peak, depth, width within "
                   f"{sp * 100:.3f} % [band 0.5 %]")
    for n in solvers:
        if (n, 0.7) in rows and (n, 0.5) in rows:
            ch = [abs(x - y) / abs(y) for x, y in zip(rows[(n, 0.7)], rows[(n, 0.5)])]
            report("W4", max(ch) < 0.025, f"{n}: 0.7 -> 0.5 mm changes peak {ch[0] * 100:.2f} %, depth "
                   f"{ch[1] * 100:.2f} %, width {ch[2] * 100:.2f} % (1.0 -> 0.7: "
                   + ", ".join(f"{abs(x - y) / abs(y) * 100:.2f} %" for x, y in zip(rows[(n, 1.0)], rows[(n, 0.7)]))
                   + ") [converged: band 2.5 %]")


def a3(solvers):
    """A wall built in 4 layers on a build plate (316-type steel, layers deposited at 1300 degC every 4 s, the plate's
    bottom held at 20 degC and fixed), then cooled; thermal + residual stress through the study's own path, the two
    chains (scikit-fem + own J2, FEniCSx + CalculiX with *MODEL CHANGE) compared output by output (study verdict)."""
    from solverstudio.modules.structural import solvers as ssv
    ss = materials.get("AISI 316 Stainless, annealed").to_dict()
    parts = [{"kind": "box", "p0": [-12, -5, -4], "size": [24, 10, 4], "name": "Build plate"}]
    parts += [{"kind": "box", "p0": [-8, -1.5, 2.0 * k], "size": [16, 3, 2.0], "name": "Wall"} for k in range(4)]
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "dims": {"parts": parts}}
    m = mesher.run_mesher(geo, "mesh2", 1.5, 0.3, os.path.join(OUT, "A3", "mesh"))
    st = model.StructStudy(name="a3", type="manufacturing", material=ss, quadratic=True,
                           conductivity=float(ss.get("k_wmk") or 16.3), cp=float(ss.get("cp") or 500.0))
    st.t_init, st.t_end, st.n_steps = 20.0, 40.0, 160
    plate = [b for b, nm in zip(m.bodies, m.body_names) if "plate" in nm.lower()]
    st.mfg = {"process": "am", "plate_bodies": plate, "layer": 2.0, "layer_time": 4.0, "t_dep": 1300.0,
              "build_dir": [0, 0, 1], "probes": [[0, 0, 7.5], [7.5, 0, 1], [0, 4, 0]], "mech": True,
              "mech_steps": 40}
    bottom = m.find_face([0, 0, -4])
    st.fixtures = [model.Fixture("fixed", [bottom])]
    st.loads = [model.Load("temperature", [bottom], 20.0)]
    res = runs(st, m, "A3", solvers)
    if len(res) < 2:
        report("A3", False, "needs both solvers")
        return
    status, names, rows, worst = ssv.verdict(st, list(res.values()))
    for k, v, sp in rows:
        print(f"    {k}: " + ", ".join(f"{x:.5g}" if isinstance(x, float) else str(x) for x in v) + f"  ({sp})",
              flush=True)
    report("A3", status == "verified", f"verdict {status}, largest difference {worst * 100:.2f} % over {len(rows)} "
           f"outputs ({', '.join(names)})")


# Conductivity (W/m K) of Krajewski's own green sand against temperature (degC), read off Fig. 4 of the 2014 paper
# (their casting method; 1.6 ... 0.7 while the water evaporates, then "linearly decreases to about 0.55"); held at the
# last value above 450 degC, where the figure ends
KRAJEWSKI_K = ([32, 35, 40, 60, 80, 95, 110, 130, 200, 300, 450],
               [1.62, 1.20, 1.05, 0.92, 0.80, 0.67, 0.63, 0.585, 0.575, 0.56, 0.53])


def quartz_cp(T):
    """Specific heat of quartz (J/kg K) at T (degC): Shomate equation of the NIST WebBook (Chase 1998), 60.0843 g/mol."""
    t = (np.asarray(T, float) + 273.15) / 1000.0
    lo = -6.076591 + 251.6755 * t - 324.7964 * t ** 2 + 168.5604 * t ** 3 + 0.002548 / t ** 2          # to 847 K
    hi = 58.75340 + 10.27925 * t - 0.131384 * t ** 2 + 0.025210 * t ** 3 + 0.025601 / t ** 2
    return np.where(t <= 0.847, lo, hi) / 60.0843e-3


def equivalent_b(k, rho, cp, T_wall, T0):
    """Constant heat accumulation coefficient b (W s^0.5 / m2 K) that takes the same heat from a wall held at T_wall
    as sand whose k(T), cp(T) vary: the half space in the similarity variable e = x / (2 sqrt(t)), (k T')' =
    -2 e rho cp T', by fixed-point iteration. (Constant k, cp: returns sqrt(k rho cp).)"""
    from scipy.integrate import cumulative_trapezoid
    e = np.linspace(0.0, 6.0 * np.sqrt(1.7 / (rho * 700.0)), 40001)
    T = T0 + (T_wall - T0) * np.exp(-3.0 * e / e[-1])
    for _ in range(2000):
        g = np.exp(-cumulative_trapezoid(2 * e * rho * cp(T) / k(T), e, initial=0))
        w = cumulative_trapezoid(g / k(T), e, initial=0)
        q0 = (T0 - T_wall) / w[-1]
        new = T_wall + q0 * w
        d = float(np.abs(new - T).max())
        T = 0.5 * (T + new)
        if d < 1e-7:
            return float(-q0 / 2 * np.sqrt(np.pi) / (T_wall - T0))
    raise RuntimeError("equivalent_b did not converge")


def c5(solvers):
    """Published: Krajewski et al. 2014 (Arch. Metall. Mater. 59, 1405): pure Al plate 160 x 160 x 15.8 mm cast into
    wet green sand, 40 K superheat, mould at 32 degC; measured solidification time 186 s at the plate centre
    (thermocouple TC.C). An eighth of the plate (symmetry planes insulated) in 40 mm of sand (more than 2 sqrt(a_M t)
    = 20 mm at 200 s), perfect contact (the paper gives no interface coefficient); metal from their Table 1 (solid
    density 2660, L 398 kJ/kg, crystallisation 656.27 degC, liquid cp 1086, k 150 = mid of 125-165).
    Sand: measured density 1372 (Table 1); conductivity against temperature MEASURED on this sand (their Fig. 4);
    specific heat of quartz (NIST) - the paper does not print the one it used. The study takes constant sand
    properties, so it gets the constant pair with the same heat uptake (equivalent_b), the specific heat being the
    quartz mean from the mould's to the freezing temperature. Until 2026-12-21 this case used 0.7 W/m K, one row of
    the paper's parameter sweep (Table 2) and not a measured value, with an assumed cp of 1000: 132 s, -29 %.
    Left out: the water's evaporation (shortens the time), the casting-mould gap (lengthens it). Checks (limits as
    before): the two solvers agree; the result against the paper's formula (1) at the same data (sanity band 10 %);
    the result against the measurement (15 %). HEAVY: about 6,000 nodes, a few minutes per solver."""
    TP, T0, TM = 656.27 + 40.0, 32.0, 656.27
    al = metal("Pure Al (Krajewski 2014)", 2660.0, 150.0, 1086.0, 398e3, TM)
    b_same = equivalent_b(lambda T: np.full_like(T, 0.7), 1372.0, lambda T: np.full_like(T, 1000.0), TM, T0)
    report("C5", abs(b_same / np.sqrt(0.7 * 1372 * 1000) - 1) < 1e-3, f"equivalent sand: constant properties return "
           f"sqrt(k rho cp) ({b_same:.2f}, exact {np.sqrt(0.7 * 1372 * 1000):.2f}) [band 0.1 %]")
    b_eq = equivalent_b(lambda T: np.interp(T, *KRAJEWSKI_K), 1372.0, quartz_cp, TM, T0)
    grid = np.linspace(T0, TM, 2001)
    cp_mean = float(np.trapezoid(quartz_cp(grid), grid) / (TM - T0))
    sd = dict(process.MOULDS["Silica sand mould"], name="Green sand (Krajewski 2014)", density=1372.0,
              k_wmk=b_eq ** 2 / (1372.0 * cp_mean), cp=cp_mean)
    print(f"  C5 sand: b {b_eq:.1f} W s^0.5/m2 K from the measured k(T) and quartz cp(T); constant pair cp "
          f"{cp_mean:.0f} J/kg K, k {sd['k_wmk']:.3f} W/m K", flush=True)
    S = 40.0
    parts = [{"kind": "box", "p0": [0, 0, 0], "size": [80, 80, 7.9], "name": "Casting"},
             {"kind": "box", "p0": [80, 0, 0], "size": [S, 80 + S, 7.9 + S], "name": "Mould"},
             {"kind": "box", "p0": [0, 80, 0], "size": [80, S, 7.9 + S], "name": "Mould"},
             {"kind": "box", "p0": [0, 0, 7.9], "size": [80, 80, S], "name": "Mould"}]
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "dims": {"parts": parts}}
    m = mesher.run_mesher(geo, "mesh2", 9.0, 0.3, os.path.join(OUT, "C5", "mesh"))
    cb = cast_body(m)
    st = model.StructStudy(name="c5", type="manufacturing", material=al, quadratic=True)
    st.body_materials = {str(b): sd for b in m.bodies if b not in cb}
    st.cp, st.conductivity, st.t_end, st.n_steps = al["cp"], al["k_wmk"], 400.0, 200
    st.mfg = {"process": "casting", "t_pour": TP, "t_mould": T0, "cast_bodies": cb, "probes": [[0, 0, 0]]}
    # the paper's formula (1): sqrt(t) = sqrt(pi) M_C / (2 F_C b_M (T_cryst - T_amb)) (L_C + c_liq dT_OH), M_C / F_C =
    # rho V / A of the casting (the eighth: the plate's top and two edges cool, the symmetry planes do not)
    modulus = 80 * 80 * 7.9 / (80 * 80 + 2 * 80 * 7.9) * 1e-3
    t_eq1 = exact.chvorinov_B(sd["k_wmk"], sd["density"], sd["cp"], al["density"], al["latent_heat"], al["cp"], TM, TP,
                              T0) * modulus ** 2
    print(f"  C5 mesh: {len(m.nodes)} nodes; the paper's formula (1) at the same data: {t_eq1:.1f} s", flush=True)
    res = runs(st, m, "C5", solvers)
    tt = {}
    for n, r in res.items():
        t_num = r.mfg.get("t_total", float("nan"))
        tt[n] = t_num
        last = r.mfg.get("last_xyz", [float("nan")] * 3)
        report("C5", abs(t_num / t_eq1 - 1) < 0.10 and np.linalg.norm(last) < 12.0,
               f"{n}: solidification time {t_num:.1f} s vs the paper's formula (1) at the same data {t_eq1:.1f} s "
               f"({(t_num / t_eq1 - 1) * 100:+.1f} %; formula (1) neglects the metal's conduction and the mould's "
               f"corners), last to freeze at ({', '.join(f'{v:.1f}' for v in last)}) mm (the plate centre is "
               "(0, 0, 0), where TC.C measured) [sanity band 10 %]")
        report("C5", abs(t_num / 186.0 - 1) < 0.15,
               f"{n}: solidification time {t_num:.1f} s vs measured 186 s ({(t_num / 186 - 1) * 100:+.1f} %; sand "
               "conductivity as measured in the paper's Fig. 4, specific heat of quartz) [band 15 %]")
    agree("C5", tt, 0.03, "the solidification time")


# ------------------------------------------------------------------------------------------------ sheet springback
SB_TOL = {"M": 0.010, "R_i": 0.005, "theta_f": 0.005, "springback": 0.02, "ratio": 0.005}   # relative
SB_TOL_RES = 0.03                                                                         # x S (absolute)
SB_NAMES = {"M": "bending moment under load (N mm/mm)", "R_i": "bend radius under load (mm)",
            "theta_f": "bend angle after release (deg)", "springback": "springback angle (deg)", "ratio": "R_i / R_f",
            "res_outer": "residual stress, outer face (MPa)", "res_inner": "residual stress, inner face (MPa)"}
SB_CASE = dict(t=1.0, E=70000.0, nu=0.3, sy=150.0, angle=90.0, R=25.0, b=10.0, nt=6)


def s0(_solvers):
    """The exact reference: convergence, elastic limit, the classical closed form against it."""
    from solverstudio.modules.manufacturing import springback_exact as se
    c = SB_CASE
    for H in (0.0, 1500.0):
        k = 1.0 / c["R"]
        a = se.exact(c["t"], c["E"], c["nu"], c["sy"], H, k, n=400, steps=100)
        b = se.exact(c["t"], c["E"], c["nu"], c["sy"], H, k, n=800, steps=200)
        dev = max(abs(a[q] / b[q] - 1) for q in ("M", "R_i", "angle_ratio", "ratio"))
        dres = max(abs(a[q] - b[q]) for q in ("res_outer", "res_inner")) / (2 * c["sy"] / math.sqrt(3))
        report("S0", dev < 1e-4 and dres < 1e-4, f"H {H:g}: exact answer converged - n 400 / steps 100 against n 800 / "
               f"steps 200: largest relative change {dev:.1e}, residual stress {dres:.1e} S [band 1e-4]; the moment "
               f"left after the release {b['M_f']:.1e} N mm/mm")
        cf = se.closed_form(c["t"], c["E"], c["nu"], c["sy"], H, k)
        e_m, e_r = a["M"] / cf["M"] - 1, a["ratio"] / cf["ratio"] - 1
        mean_res = 0.5 * (a["res_inner"] - a["res_outer"])
        e_res = mean_res / (-cf["res_outer"]) - 1
        anti = 0.5 * (a["res_inner"] + a["res_outer"])
        report("S0", abs(e_m) < 0.005 and abs(e_r) < 0.003 and abs(e_res) < 0.01,
               f"H {H:g}: classical closed form (small strain, E' = E/(1-nu^2), S = 2 sy/sqrt3) vs exact: moment "
               f"{cf['M']:.5f} vs {a['M']:.5f} ({e_m * 100:+.3f} %), R_i/R_f {cf['ratio']:.6f} vs {a['ratio']:.6f} "
               f"({e_r * 100:+.3f} %), surface residual (mean of the faces) {-cf['res_outer']:.3f} vs {mean_res:.3f} MPa "
               f"({e_res * 100:+.3f} %); the faces differ by +-{anti:.3f} MPa (the curved strip: +-t/(3R) of the "
               f"unloading stress = {0.5 * c['t'] / (3 * c['R']) * 12 * a['M'] / c['t'] ** 2:.3f}) [bands 0.5 / 0.3 / 1 %]")
        if H == 0:
            g = se.gardiner(c["t"], c["E"], c["nu"], c["sy"], c["R"])
            report("S0", abs(g / cf["ratio"] - 1) < 1e-12, f"Gardiner's 4x^3 - 3x + 1 = {g:.9f} equals the closed form's "
                   f"ratio {cf['ratio']:.9f}")
    # the outputs' post-processing (springback.evaluate) on an exact uniform arc: loaded at R 25 mm, released at
    # R / 0.8319, a given residual profile - bend radius, angle after release, R_i / R_f and the face stresses must come
    # back (the only approximation: the mid line's length from its node-to-node chords, ~(h / R)^2 / 24)
    from solverstudio.modules.manufacturing import springback as sbm
    pp = dict(L=math.pi / 2 / 0.04, b=10.0, t=1.0, theta=math.pi / 2, theta_e=math.pi / 4, kappa0=0.04, nt=6)
    md = sbm.strip_mesh(pp)
    X = md["nodes"]

    def arc(k0, R0):
        phi = k0 * X[:, 0]
        r = R0 - X[:, 2]
        u = np.stack([r * np.sin(phi) - X[:, 0], np.zeros(len(X)), R0 - r * np.cos(phi) - X[:, 2]], 1)
        return u, phi

    def rotated(phi, prof):
        sg = prof(X[:, 2])
        S = np.zeros((len(X), 6))
        S[:, 0], S[:, 2], S[:, 5] = np.cos(phi) ** 2 * sg, np.sin(phi) ** 2 * sg, np.sin(phi) * np.cos(phi) * sg
        return S
    kf = 0.04 * 0.8319
    ul, phl = arc(0.04, 25.0)
    uf, phf = arc(kf, 1.0 / kf)
    o = sbm.evaluate(md, sbm.node_sets(md), pp, ul, uf, rotated(phf, lambda z: 80.0 * z / 0.5),
                     rotated(phl, lambda z: -173.0 * np.sign(z)))
    th_f = math.degrees(2 * kf * md["L2"])
    good = (abs(o["R_i"] / 25.0 - 1) < 1e-5 and abs(o["theta_f"] - th_f) < 1e-9 and abs(o["ratio"] / 0.8319 - 1) < 1e-5
            and abs(o["res_outer"] + 80.0) < 1e-9 and abs(o["res_inner"] - 80.0) < 1e-9)
    report("S0", good, f"post-processing on an exact arc: bend radius {o['R_i']:.6f} (25), angle after release "
           f"{o['theta_f']:.9f} ({th_f:.9f}), R_i/R_f {o['ratio']:.6f} (0.8319), face stresses {o['res_outer']:.9f} / "
           f"{o['res_inner']:.9f} (-80 / 80) [bands 1e-5, 1e-9]")
    # the whole strip as the results draw it: the half model's middle plane slides along x (here 3.7 mm, as the
    # chord shortens) - taken off, the half mirrored: every node of BOTH halves on its circle about the arc's centre
    # (radius R0 - z), the middle section at x = 0 (found 2026-12-14: mirrored with the slide, the halves were drawn
    # apart, joined by a stretched row of elements)
    sets_ = sbm.node_sets(md)
    os.makedirs(OUT, exist_ok=True)
    dpath, src, mir = sbm.display_mesh(md, pp, os.path.join(OUT, "S0_display.npz"))
    with np.load(dpath) as zd:
        Xd = zd["nodes"]
    xd = Xd + sbm.to_display_vec(ul + np.array([3.7, 0.0, 0.0]), src, mir, sets_["mid"])
    zc = Xd[:, 2] - pp["t"] / 2                                  # reference z of each node (mid-thickness 0)
    on_arc = np.abs(np.hypot(xd[:, 0], xd[:, 2] - (25.0 + pp["t"] / 2)) - (25.0 - zc)).max()
    mid0 = np.abs(xd[sets_["mid"], 0]).max()
    report("S0", on_arc < 1e-9 and mid0 < 1e-9 and mir.sum() > 0,
           f"the whole strip as drawn (the half's middle-plane slide of 3.7 mm taken off, mirrored, {int(mir.sum())} "
           f"mirrored nodes): every node on its arc to {on_arc:.1e} mm, the middle section at x = 0 to {mid0:.1e} mm "
           "[band 1e-9]")
    try:
        os.remove(dpath)
    except OSError:
        pass
    # elastic limit: bent below first yield (plane-strain fibre: sigma_1 = sy / sqrt(1 - nu + nu^2) when sigma_2 =
    # nu sigma_1) the moment is E' t^3 kappa / 12 and the strip springs back fully
    Ep = c["E"] / (1 - c["nu"] ** 2)
    k_el = 0.5 * 2 * c["sy"] / math.sqrt(1 - c["nu"] + c["nu"] ** 2) / (Ep * c["t"])
    a = se.exact(c["t"], c["E"], c["nu"], c["sy"], 0.0, k_el, n=200, steps=20)
    m_el = Ep * c["t"] ** 3 * k_el / 12
    report("S0", abs(a["M"] / m_el - 1) < 1e-3 and a["angle_ratio"] < 1e-6,
           f"elastic bend (kappa {k_el:.3e} /mm, half the first-yield curvature): moment {a['M']:.6f} vs E' t^3 kappa / 12 "
           f"{m_el:.6f} ({(a['M'] / m_el - 1) * 100:+.4f} %), angle left after release {a['angle_ratio']:.1e} of the "
           "bend [bands 0.1 %, 1e-6]")


# S3: a bend below first yield - 10 degrees at R 300 mm, 0.76 of the first-yield curvature (plane-strain fibre:
# sigma_1 = sy / sqrt(1 - nu + nu^2) at kappa_y = 2 sigma_1 / (E' t)); the strip springs all the way back
SB_ELASTIC = dict(SB_CASE, angle=10.0, R=300.0, nt=4)


def sb_study(H, c=None):
    c = c or SB_CASE
    mat = materials.Material("bench Al (springback)", 2700, c["E"] / 1000, c["nu"], c["sy"], c["sy"], 0.1).to_dict()
    st = model.StructStudy(name="springback", type="manufacturing", material=mat)
    L = c["R"] * math.radians(c["angle"])
    st.mfg = {"process": "springback", "sb_L": L, "sb_b": c["b"], "sb_t": c["t"], "sb_angle": c["angle"], "sb_sy": 0.0,
              "sb_H": H, "sb_nt": c["nt"], "sb_inc": 40, "sb_rel": 10}
    return st


def sb_case(tag, H, solvers, c=None, elastic=False):
    """One springback strip on both solvers, scored against the exact answer and against each other. elastic (S3):
    the angle after release, R_i / R_f and the residual stresses are near zero - scored on the bend angle, on 1 and on
    S (the same bands), and the study verdict must say 'verified' (solvers.verdict with springback.verdict_scale)."""
    from solverstudio.modules.manufacturing import springback as sbm
    from solverstudio.modules.structural import solvers as svm
    c = c or SB_CASE
    st = sb_study(H, c)
    p = sbm.params(st)
    S = 2 * p["sy"] / math.sqrt(3)
    ex = sbm.exact_reference(p)
    cf = ex["closed"]
    print(f"  {tag} exact: moment {ex['M']:.5f} N mm/mm, R_i {ex['R_i']:.5f} mm, angle after release "
          f"{ex['theta_f']:.5f} deg, springback {ex['springback']:.5f} deg, R_i/R_f {ex['ratio']:.6f}, residual stress "
          f"outer {ex['res_outer']:.3f} / inner {ex['res_inner']:.3f} MPa (classical closed form: moment {cf['M']:.5f}, "
          f"angle after release {ex['closed_theta_f']:.5f}, residual -/+ {-cf['res_outer']:.3f})", flush=True)
    names = [n for n in solvers if n in sbm.SOLVERS] or sbm.available()
    vals, results = {}, []
    for n in names:
        if n not in sbm.available():
            report(tag, False, f"{n}: not installed")
            continue
        try:
            r = sbm.run(n, st, os.path.join(OUT, tag, n))
        except Exception as e:  # noqa: BLE001
            report(tag, False, f"{n} failed: {e}")
            continue
        m = r.mfg
        vals[n] = m
        results.append(r)
        print(f"  {tag} {n}: {r.seconds:.1f} s; {r.notes[0] if r.notes else ''}", flush=True)
        for q in ("M", "R_i", "theta_f", "springback", "ratio"):
            if elastic and q == "theta_f":           # near zero: on the scale of the bend angle
                e = (m[q] - ex[q]) / c["angle"]
                report(tag, abs(e) < SB_TOL[q], f"{n}: {SB_NAMES[q]} {m[q]:.6g} vs exact {ex[q]:.6g} ({e * 100:+.4f} % "
                       f"of the bend angle) [band {SB_TOL[q] * 100:g} % of it]")
                continue
            if elastic and q == "ratio":             # near zero: on the scale of 1
                e = m[q] - ex[q]
                report(tag, abs(e) < SB_TOL[q], f"{n}: {SB_NAMES[q]} {m[q]:.6g} vs exact {ex[q]:.6g} (difference "
                       f"{e:+.2e}) [band {SB_TOL[q]:g}]")
                continue
            e = m[q] / ex[q] - 1
            report(tag, abs(e) < SB_TOL[q], f"{n}: {SB_NAMES[q]} {m[q]:.6g} vs exact {ex[q]:.6g} ({e * 100:+.3f} %) "
                   f"[band {SB_TOL[q] * 100:g} %]")
        for q in ("res_outer", "res_inner"):
            d = (m[q] - ex[q]) / S
            report(tag, abs(d) < SB_TOL_RES, f"{n}: {SB_NAMES[q]} {m[q]:.4f} vs exact {ex[q]:.4f} ({d * 100:+.2f} % of S "
                   f"{S:.2f}) [band {SB_TOL_RES * 100:g} % of S]")
        if elastic:                                  # (the closed form springs back fully: angle 0)
            print(f"  {tag} {n}: against the classical closed form (information): moment "
                  f"{(m['M'] / cf['M'] - 1) * 100:+.3f} %, angle after release {m['theta_f']:.2e} vs "
                  f"{ex['closed_theta_f']:.2e} deg", flush=True)
        else:
            print(f"  {tag} {n}: against the classical closed form (information): moment "
                  f"{(m['M'] / cf['M'] - 1) * 100:+.3f} %, angle after release "
                  f"{(m['theta_f'] / ex['closed_theta_f'] - 1) * 100:+.3f} %", flush=True)
    if len(vals) == 2:
        a, b = (vals[n] for n in vals)
        for q in ("M", "R_i", "theta_f", "springback", "ratio"):
            if elastic and q in ("theta_f", "ratio"):    # near zero: on the bend angle / on 1
                sp = abs(a[q] - b[q]) / (c["angle"] if q == "theta_f" else 1.0)
                report(tag, sp < SB_TOL[q], f"solvers agree on the {SB_NAMES[q]} within {sp * 100:.4f} % of "
                       f"{'the bend angle' if q == 'theta_f' else '1'} (band {SB_TOL[q] * 100:g} %): "
                       + ", ".join(f"{k} {v[q]:.4g}" for k, v in vals.items()))
                continue
            sp = abs(a[q] - b[q]) / max(abs(a[q]), abs(b[q]))
            report(tag, sp < SB_TOL[q], f"solvers agree on the {SB_NAMES[q]} within {sp * 100:.3f} % (band "
                   f"{SB_TOL[q] * 100:g} %): " + ", ".join(f"{k} {v[q]:.6g}" for k, v in vals.items()))
        for q in ("res_outer", "res_inner"):
            d = abs(a[q] - b[q]) / S
            report(tag, d < SB_TOL_RES, f"solvers agree on the {SB_NAMES[q]} within {d * 100:.2f} % of S (band "
                   f"{SB_TOL_RES * 100:g} %): " + ", ".join(f"{k} {v[q]:.4f}" for k, v in vals.items()))
        if elastic:
            status, _names, rows, _worst = svm.verdict(st, results)
            spreads = ", ".join(f"{k} {sp * 100:.3g} %" for k, _v, sp in rows if sp is not None)
            report(tag, status == "verified", f"study verdict '{status}' (the near-zero outputs judged on their scale, "
                   f"springback.verdict_scale): spreads {spreads}")
    elif len(names) == 2:
        report(tag, False, "only one solver gave a result: not cross-checked")


def s1(solvers):
    """Elastic - perfectly plastic strip: pure bending to 90 degrees, released."""
    sb_case("S1", 0.0, solvers)


def s2(solvers):
    """The same strip with linear hardening."""
    sb_case("S2", 1500.0, solvers)


def s3(solvers):
    """A bend below first yield (10 degrees at R 300 mm): the strip springs all the way back; the near-zero outputs
    and the study verdict (solvers.verdict)."""
    sb_case("S3", 0.0, solvers, c=SB_ELASTIC, elastic=True)


CASES = {"C1": c1, "C2": c2, "C3": c3, "C4": c4, "C5": c5, "W1": w1, "W2": w2, "A1": a1, "M1": m1, "A2": a2, "A4": a4, "W3": w3, "W4": w4, "A3": a3,
         "S0": s0, "S1": s1, "S2": s2, "S3": s3}


def main(args):
    from solverstudio.modules.manufacturing import springback as _sbm
    which = [a for a in args if a in CASES] or list(CASES)
    named = [a for a in args if a in process.SOLVERS + _sbm.SOLVERS]
    solvers = [a for a in named if a in process.SOLVERS] or [n for n in process.available()]
    sb_solvers = [a for a in named if a in _sbm.SOLVERS] or _sbm.available()     # springback: FEniCSx + CalculiX
    print(f"solvers: {solvers} (heat), {sb_solvers} (springback)", flush=True)
    for c in which:
        CASES[c](sb_solvers if c.startswith("S") else solvers)
    bad = [k for k, v in RESULTS.items() if not all(v)]
    print("ALL PASS" if not bad else f"SOME FAIL: {bad}")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
