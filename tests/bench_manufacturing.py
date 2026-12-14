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
Additive
  A1 layer activation: layers deposited at T_dep on an insulated bar every dt_layer - the temperature against the
     exact 1-D solution (Fourier cosine series on the growing bar)

    python tests/bench_manufacturing.py [C1 C2 ...] [scikit-fem|FEniCSx]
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


CASES = {"C1": c1, "C2": c2, "C3": c3, "C4": c4, "W1": w1, "W2": w2, "A1": a1}


def main(args):
    which = [a for a in args if a in CASES] or list(CASES)
    solvers = [a for a in args if a in process.SOLVERS] or [n for n in process.available()]
    print(f"solvers: {solvers}", flush=True)
    for c in which:
        CASES[c](solvers)
    bad = [k for k, v in RESULTS.items() if not all(v)]
    print("ALL PASS" if not bad else f"SOME FAIL: {bad}")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
