"""Composite damage (close-out C6): classical lamination theory, Hashin / Puck initiation, ply discount and continuum
damage, first-ply and ultimate loads - against exact answers and published data. Sources: docs/research_composite_damage.md
(section numbers below).

D1  CLT against two worked examples (research 5): METU ME451 [0/90/0] T300/5208 (E1 181, E2 10.3, G12 7.17 GPa,
    nu12 0.28, plies 5 mm): A = [1869.84, 43.45, 1012.52, 107.55] MPa m, ply stresses 97.26 / 1.313 Nx (0 deg ply)
    and -2.626 / 5.472 Nx (90 deg ply), Tsai-Wu first-ply failure Nx = 7.2766 MPa m (the app's Tsai-Wu,
    composite_failure.py, on the CLT ply stresses); MIT 3.11 two-ply 0/90 (E1 230, E2 6.6, G12 4.8 GPa, nu12 0.25,
    0.5 m plies): A11 = 0.1185e12, A12 = 0.1653e10, B11 = -0.2798e11, Ex = 39.2 GPa (all 0.1 %, Ex 0.3 %).
D2  Exact for uniform stress: first-ply and last-ply loads of [0/90]s, [+-45]s and [0/45/-45/90]s T300/BSL914C
    (WWFE, research 4a) under Nx, ply discount with Hashin and with Puck, from CLT (event by event, exact between
    failures) - and the two FE solvers on a laminate coupon (3-D plies, sides held at a uniform in-plane strain):
    every first-ply and ultimate resultant within 0.1 % of CLT. (Coupon: every node's in-plane displacement follows
    three macro strains, the through-thickness displacement is free - the uniform state CLT assumes.)
D3  WWFE-I test cases 7 and 8 (research 4b): [0/+-45/90]s AS4/3501-6, 1.1 mm, loaded along y (SR 1:0) and
    y:x = 2:1. Published test: final failure 718 / 808 MPa, initial 400 / 450 MPa; WWFE predictions 385-728 /
    320-840 (final), 15-241 / 15-256 (initial). Ply discount + Hashin, CLT and both FE solvers: final within 12 % of
    the test and inside the WWFE range, initial inside the WWFE range, the failure modes as published (initial:
    matrix of the 0 and +-45 plies; final: fibres of the 90 deg plies); the solvers within 0.1 % of CLT. (Why 12 %, which
    was not written down when it was set: about twice the scatter of a measured fibre strength, which carries the
    final failure - coefficient of variation 5.8 % for IM7/8552, Camanho et al. 2007, Table 2.)
D4  Continuum damage, closed forms (research 2, 10): single plies under one stress component, strain control,
    characteristic length Lc: the stress rises to the strength, falls linearly to zero at delta_f = 2 G / X, and the
    energy dissipated per unit volume is G / Lc (fibre tension / compression in a 0 deg ply, matrix tension /
    compression in a 90 deg ply); a crack-band case (Lc above 2 E G / X^2: the strength is lowered to
    sqrt(2 E G / Lc)). CLT and both FE solvers, peak 0.5 %, energy 1 %.
    Exponential softening (research 12a, NASA/TM-2006-214282 eqs. 33, 38, 41): the same four modes and the crack
    band case lowered / kept (keep: the full strength, then a vertical drop, energy X^2 / (2 E)): peak 0.5 %, the
    stress at twice the peak strain X exp(-A) 1 % of X, the area under the curve up to its last point 1 %.
D5  Continuum damage, load control, [0/90]s and [0/45/-45/90]s IM7-8552 with its unidirectional strengths (YT 62.3,
    SL 92.3: the matrix cracks long before the fibres fail): the first-ply and the ultimate resultant of both FE
    solvers within 0.1 % / 0.5 % of CLT: the first ply exact, the ultimate = the laminate's limit load, the first
    maximum of its strain-controlled CLT path (exact for uniform stress; load control cannot pass it).
D6  Open-hole tension, IM7-8552 [90/0/+-45]3s, d = 6 mm, w = 36 mm (Camanho, Maimi, Davila 2007, research 6, 7, 12):
    measured 438.7 MPa. Continuum damage on the laminate as a membrane (2-D, every ply in every element, P1
    triangles of 1.0 mm within 3 mm of the hole edge and in the net section |x| < 1.5 mm, growing to 2 mm over 6 mm -
    1.0 mm is the smallest size at which the 0 deg fibre damage localises into one element row, research 12f), the
    paper's exponential softening and residual thermal stress (dT -155 degC), the fracture zone at the crack band's
    lowered strength (TM eq. 41) and the coarse elements beyond at their full strength (they must stay undamaged up
    to the peak - counted), a small viscous regularisation (research 12e), both solvers, displacement control (secant
    iterations with Anderson acceleration to 1e-4, damage to 1e-3; a step that does not converge is halved from the
    last converged state up to 6 times; the ultimate = the largest converged load; the run stops when the load has
    fallen below 90 % of its peak): the far-field strength within 15 % of the test and the solvers within 3 %.
    Not in the default run - ask for it by name, `python tests/bench_composite_damage.py D6`.
D6S Size effect (research 6, Tables 7 and 8): the same coupon at d = 2, 4, 6, 8, 10 mm, w/d = 6 (OHT11, OHT10, OHT3,
    OHT6, OHT9; measured 555.7, 480.6, 438.7, 375.7, 373.7 MPa; the paper's own model 553.6, 463.0, 430.0, 415.0,
    405.6): each within 15 % of its test, the solvers within 3 %, and the strength falls as the hole grows on each
    solver (bands fixed before the first run). HEAVY: `python tests/bench_composite_damage.py D6S`.
D7  A 3-D laminate strip under displacement control through the study's own fixtures and Force faces (free edges:
    no exact answer): both solvers agree on the first-ply and the ultimate load (3 %), and the strip study is
    VERIFIED by the app's verdict.
D8  Residual thermal stress (research 12b), IM7-8552 [0/90]s, dT -155 degC: the free thermal strain and the ply
    residual stresses = the cross-ply closed form (1e-9); ply discount (Hashin, Puck) first-ply and ultimate of both
    FE solvers = CLT on the thermal + load path (0.1 %); continuum damage with exponential softening = CLT (0.1 % /
    0.5 % of the limit load); the 2-D membrane path of D6 on a uniform [90/0/+-45] strip, cured, driven displacement,
    one characteristic length: far-field stress at first failure and at the peak = CLT (0.1 % / 0.5 %).
"""
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, laminate, clt, composite_damage as cdm, solvers  # noqa: E402
from solverstudio.modules.structural import composite_failure  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "composite_damage")
MAT = materials.Material("carrier", 1600.0, 100.0, 0.3, 0, 0, 0).to_dict()
# WWFE lamina data (research 4a, "Pristine" column); E3 = E2, G13 = G12, nu13 = nu12, G23 = E2 / (2 (1 + nu23))
T300 = dict(E1=138, E2=11, E3=11, nu12=0.28, nu13=0.28, nu23=0.4, G12=5.5, G13=5.5, G23=11 / 2.8,
            Xt=1500, Xc=900, Yt=27, Yc=200, S12=80)
AS4 = dict(E1=126, E2=11, E3=11, nu12=0.28, nu13=0.28, nu23=0.4, G12=6.6, G13=6.6, G23=11 / 2.8,
           Xt=1950, Xc=1480, Yt=48, Yc=200, S12=79)
# IM7-8552 (research 6, 7): in-situ strengths of a thin embedded ply, ST from the 53 deg fracture angle
IM7 = dict(E1=171.42, E2=9.08, E3=9.08, nu12=0.32, nu13=0.32, nu23=0.45, G12=5.29, G13=5.29, G23=9.08 / 2.9,
           Xt=2326.2, Xc=1200.1, Yt=160.2, Yc=199.8, S12=130.2)
IM7_G = dict(Gft=81.5, Gfc=106.3, Gmt=0.2774, Gmc=0.7879, ST=75.3)
ok = True
ROWS = []


def check(tag, good, text):
    global ok
    ok &= bool(good)
    line = f"{tag} {text}  {'PASS' if good else 'FAIL'}"
    ROWS.append(line)
    print(line, flush=True)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def solver_names(which):
    names = [n for n in cdm.available() if not which or n in which]
    return names


def coupon(o, layup, tag, side=2.0):
    """A flat laminate coupon (side x side x thickness, linear tetrahedra - the fields are uniform), plies cut."""
    h = sum(t for t, _a in layup)
    geo = {"kind": "box", "path": "", "dims": {"x": side, "y": side, "z": h}, "scale_to_mm": 1.0}
    oo = dict(o, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[list(x) for x in layup])
    d = os.path.join(OUT, tag)
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(d, "geometry"))
    m = mesher.run_mesher(laminate.geometry_with_layup(geo, oo, tess.nodes), "mesh", max(side / 2, 2 * h / len(layup)),
                          0.4, os.path.join(d, "mesh"))
    return oo, m


def coupon_study(o, damage):
    return model.StructStudy(name="coupon", type="composite_damage", material=MAT, ortho=o, damage=damage)


# ------------------------------------------------------------------------------------------ D1
def d1():
    p = clt.ply_props(dict(E1=181, E2=10.3, nu12=0.28, G12=7.17), {})
    L = clt.Laminate(p, [(5, 0), (5, 90), (5, 0)])               # mm, MPa -> A in N/mm = MPa mm
    A = L.A() / 1000.0                                            # MPa m
    ref = [1869.842182, 43.45386666, 1012.517281, 107.55]
    got = [A[0, 0], A[0, 1], A[1, 1], A[2, 2]]
    check("D1", max(rel(g, r) for g, r in zip(got, ref)) < 1e-3,
          f"[0/90/0] A = {', '.join(f'{g:.6g}' for g in got)} MPa m (METU: {', '.join(f'{r:.6g}' for r in ref)})")
    e0 = np.linalg.solve(L.A(), [1000.0, 0, 0])                   # Nx = 1 MPa m = 1000 N/mm
    s = L.ply_stresses(e0)
    ref_s = [97.26393020, 1.313132561, -2.626265123, 5.472139550]
    got_s = [s[0, 0], s[0, 1], s[1, 0], s[1, 1]]
    check("D1", max(rel(g, r) for g, r in zip(got_s, ref_s)) < 1e-4,
          f"ply stresses per Nx: 0 deg ({got_s[0]:.6g}, {got_s[1]:.6g}), 90 deg ({got_s[2]:.6g}, {got_s[3]:.6g}) "
          f"MPa / (MPa m) (METU: 97.2639, 1.31313, -2.62627, 5.47214)")
    o = dict(Xt=1500, Xc=1500, Yt=40, Yc=246, S12=68, criterion="tsai_wu")
    sm = np.zeros((2, 3, 3))
    for k, i in ((0, 0), (1, 1)):
        sm[k, 0, 0], sm[k, 1, 1], sm[k, 0, 1] = s[i, 0], s[i, 1], s[i, 2]
        sm[k, 1, 0] = s[i, 2]
    R = composite_failure.strength_ratio(sm, o)
    check("D1", rel(R[1], 7.276559802) < 1e-4 and rel(R[0], 13.39441731) < 1e-4,
          f"Tsai-Wu first-ply failure Nx = {R[1]:.6g} MPa m in the 90 deg ply, 0 deg ply {R[0]:.6g} "
          "(METU: 7.276559802, 13.39441731)")
    p2 = clt.ply_props(dict(E1=230, E2=6.6, nu12=0.25, G12=4.8), {})       # GPa -> the GPa*1000 units cancel below
    A2, B2, D2 = clt.abd([(0.5, 0), (0.5, 90)], [clt.Q0(p2)] * 2)
    s_ = 1e6                                                               # MPa -> Pa (E given in GPa * 1000)
    abd = np.block([[A2, B2], [B2, D2]]) * s_
    Ex = 1.0 / (np.linalg.inv(abd)[0, 0] * 1.0) / 1e9
    got2 = [A2[0, 0] * s_, A2[0, 1] * s_, B2[0, 0] * s_]
    ref2 = [0.1185e12, 0.1653e10, -0.2798e11]
    check("D1", max(rel(g, r) for g, r in zip(got2, ref2)) < 1e-3 and rel(Ex, 39.2) < 3e-3,
          f"two-ply 0/90: A11 {got2[0]:.4e}, A12 {got2[1]:.4e}, B11 {got2[2]:.4e} (MIT 3.11: 0.1185e12, 0.1653e10, "
          f"-0.2798e11), Ex {Ex:.4g} GPa (39.2)")


# ------------------------------------------------------------------------------------------ D2 / D3
def fe_coupon(o, layup, damage, tag, which):
    """Run the FE solvers on a coupon -> {solver: numbers}."""
    oo, m = coupon(o, layup, tag)
    st = coupon_study(oo, damage)
    probs = cdm.issues(st, m)
    if probs:
        raise SystemExit("; ".join(probs))
    got = {}
    for name in solver_names(which):
        t = time.time()
        r = cdm.run(name, st, m, os.path.join(OUT, tag, name))
        got[name] = cdm.numbers(r)
        got[name]["s"] = time.time() - t
        got[name]["r"] = r
    return got, len(m.tets)


def d2(which):
    t = 0.125
    cases = {"[0/90]s": [(t, 0), (t, 90), (t, 90), (t, 0)], "[+-45]s": [(t, 45), (t, -45), (t, -45), (t, 45)],
             "[0/45/-45/90]s": [(t, 0), (t, 45), (t, -45), (t, 90), (t, 90), (t, -45), (t, 45), (t, 0)]}
    p = clt.ply_props(T300, {})
    for crit in ("hashin", "puck"):
        for name, lay in cases.items():
            L = clt.Laminate(p, lay)
            ev, fpf, lpf, _ = L.discount_path([1.0, 0, 0], crit)
            seq = ", ".join(f"{e[0]:.4g} ply {e[1] + 1} {clt.MODES[e[2]]}" for e in ev[:5])
            got, ne = fe_coupon(T300, lay, {"method": "discount", "criterion": crit, "control": "coupon",
                                            "N": [1.0, 0, 0]}, f"D2_{crit}_{name.strip('[]s').replace('/', '_')}",
                                which)
            for s, v in got.items():
                check("D2", rel(v["P_fpf"], fpf) < 1e-3 and rel(v["P_ult"], lpf) < 1e-3,
                      f"{crit:6s} {name:15s} {s:10s}: first ply {v['P_fpf']:.6g} N/mm (CLT {fpf:.6g}), ultimate "
                      f"{v['P_ult']:.6g} (CLT {lpf:.6g}); {ne} elements, {v['s']:.1f} s")
            print(f"     CLT events: {seq}", flush=True)
            if len(got) < 2:
                check("D2", False, f"{crit} {name}: only {list(got)} ran")


def d3(which):
    h = 1.1
    t = h / 8
    lay = [(t, 0), (t, 45), (t, -45), (t, 90), (t, 90), (t, -45), (t, 45), (t, 0)]
    p = clt.ply_props(AS4, {})
    L = clt.Laminate(p, lay)
    for tag, N, test, rng_f, test_i, rng_i in (("SR 1:0", [0.0, 1.0, 0.0], 718.0, (385, 728), 400.0, (15, 241)),
                                               ("SR 2:1", [1.0, 2.0, 0.0], 808.0, (320, 840), 450.0, (15, 256))):
        ev, fpf, lpf, _ = L.discount_path(N, "hashin")
        sy = max(N)                                       # stress along y = N_y / h
        fin, ini = lpf * sy / h, fpf * sy / h
        first = ev[0]
        last = [e for e in ev if abs(e[0] - lpf) <= 1e-9 * lpf]
        modes_ok = (lay[first[1]][1] in (0, 45, -45) and clt.MODES[first[2]] in ("mt", "mc")
                    and any(lay[e[1]][1] == 90 and clt.MODES[e[2]] == "ft" for e in last))
        check("D3", rel(fin, test) < 0.12 and rng_f[0] <= fin <= rng_f[1] and rng_i[0] <= ini <= rng_i[1] and modes_ok,
              f"{tag} CLT + Hashin, ply discount: initial {ini:.1f} MPa (test {test_i:g}, WWFE {rng_i[0]}-{rng_i[1]}), "
              f"final {fin:.1f} MPa (test {test:g}: {100 * (fin - test) / test:+.1f} %, WWFE {rng_f[0]}-{rng_f[1]}); "
              f"first: ply {first[1] + 1} ({lay[first[1]][1]:g} deg) {clt.MODE_TEXT[clt.MODES[first[2]]]}; final: "
              f"{', '.join(f'{lay[e[1]][1]:g} deg {clt.MODES[e[2]]}' for e in last)}")
        got, ne = fe_coupon(AS4, lay, {"method": "discount", "criterion": "hashin", "control": "coupon", "N": N},
                            f"D3_{tag.replace(' ', '').replace(':', '_')}", which)
        k = int(np.argmax(N))
        for s, v in got.items():
            check("D3", rel(v["P_fpf"], fpf * N[k]) < 1e-3 and rel(v["P_ult"], lpf * N[k]) < 1e-3,
                  f"{tag} {s:10s}: initial {v['P_fpf'] / h:.1f} MPa, final {v['P_ult'] / h:.1f} MPa (CLT {ini:.1f} / "
                  f"{fin:.1f}); {ne} elements")


# ------------------------------------------------------------------------------------------ D4 / D5
def closed_form(E, X, G, Lc):
    """Peak stress, strain at full damage and dissipated energy per volume of a single-component linear softening
    law with the crack band strength."""
    Xe = min(X, math.sqrt(2 * E * G / Lc))
    return Xe, 2 * G / (Xe * Lc), G / Lc


def exp_closed(E, X, G, Lc, keep=False):
    """Exponential softening of one stress component (NASA/TM-2006-214282 eqs. 33, 38, 41): the peak Xe, the strain
    at the peak e0, A, and the stress / the area under the curve (energy per volume) up to a strain e as functions.
    An element too large for its energy: strength lowered to sqrt(2 E G / Lc) and a vertical drop (A -> infinity),
    or with keep the full strength and a vertical drop (energy X^2 / (2 E) > G / Lc)."""
    snap = Lc >= 2 * E * G / X ** 2
    Xe = X if keep or not snap else math.sqrt(2 * E * G / Lc)
    e0 = Xe / E
    A = math.inf if snap else 2 * Lc * X ** 2 / (2 * E * G - Lc * X ** 2)

    def stress(e):
        return Xe * e / e0 if e <= e0 else (0.0 if snap else Xe * math.exp(-A * (e / e0 - 1)))

    def energy(e):
        if e <= e0:
            return 0.5 * Xe * e * e / e0
        return 0.5 * Xe * e0 + (0.0 if snap else Xe * e0 / A * (1 - math.exp(-A * (e / e0 - 1))))
    return Xe, e0, A, stress, energy


def d4_exponential(which):
    """D4 (exponential softening and the crack band choice): one ply, strain control, CLT and both FE solvers against
    the closed forms of exp_closed - the peak (0.5 %), the stress at twice the peak strain (1 %), the area under the
    curve up to its last point (1 %)."""
    G = dict(IM7_G)
    p = clt.ply_props(IM7, G)
    h = 0.5
    cases = [("exp. fibre tension, 0 deg", 0, +1, p["E1"], p["Xt"], G["Gft"], 0.5, False),
             ("exp. fibre compression, 0 deg", 0, -1, p["E1"], p["Xc"], G["Gfc"], 0.5, False),
             ("exp. matrix tension, 90 deg", 90, +1, p["E2"], p["Yt"], G["Gmt"], 0.1, False),
             ("exp. matrix compression, 90 deg", 90, -1, p["E2"], p["Yc"], G["Gmc"], 0.1, False),
             ("exp. crack band lowered (Lc 1 mm)", 90, +1, p["E2"], p["Yt"], G["Gmt"], 1.0, False),
             ("exp. crack band kept (Lc 1 mm)", 90, +1, p["E2"], p["Yt"], G["Gmt"], 1.0, True)]
    for name, ang, sgn, E, X, Gc, Lc, keep in cases:
        Xe, e0, A, stress, energy = exp_closed(E, X, Gc, Lc, keep)
        r_end = 1 + math.log(25) / A if math.isfinite(A) else 1.5
        x_max = sgn * r_end * e0
        L = clt.Laminate(p, [(h, ang)])
        rows, _st = L.cdm_path([sgn, 0, 0], Lc, ctrl=0, x_max=x_max, steps=2000, law="exponential", keep=keep)
        curves = {"CLT": (np.array([0.0] + [r[0] for r in rows]), np.array([0.0] + [r[1][0] / h for r in rows]))}
        got, ne = fe_coupon(IM7, [(h, ang)], dict(G, method="cdm", control="coupon", N=[sgn, 0, 0], coupon_ctrl=0,
                                                   x_max=x_max, steps=400, lc=Lc, softening="exponential",
                                                   crack_band="keep" if keep else "lower"),
                            f"D4x_{ang}_{'t' if sgn > 0 else 'c'}_{Lc:g}_{'k' if keep else 'l'}", which)
        for sname, v in got.items():
            cv = np.asarray(v["r"].cdamage["curve"], float)
            curves[sname] = (cv[:, 2], cv[:, 1] / h)
        for sname, (x, s) in curves.items():
            x, s = np.abs(x), np.abs(s)
            pk = float(s.max())
            en = float(np.trapezoid(s, x))
            en_ex = energy(float(x[-1]))
            # the stress at twice the peak strain (exact Xe exp(-A)); after a vertical drop: 0
            s2 = float(np.interp(2 * e0, x, s)) if x[-1] >= 2 * e0 else float("nan")
            s2_ex = stress(2 * e0)
            ok_s2 = (abs(s2 - s2_ex) <= 0.01 * Xe) if math.isfinite(s2) else not math.isfinite(A)
            s2_txt = (f"{s2:.5g} (exact {s2_ex:.5g})" if math.isfinite(s2)
                      else "- (a vertical drop: the run ends at 1.5 e0)")
            check("D4", rel(pk, Xe) < 5e-3 and rel(en, en_ex) < 0.01 and ok_s2,
                  f"{name:34s} {sname:10s}: peak {pk:.5g} MPa (exact {Xe:.5g}), sigma(2 e0) {s2_txt}, "
                  f"area to strain {x[-1]:.4g}: {en:.5g} mJ/mm3 (exact {en_ex:.5g}; G/Lc {Gc / Lc:.5g})")


def d4(which):
    G = dict(IM7_G)
    p = clt.ply_props(IM7, G)
    h = 0.5
    cases = [("fibre tension, 0 deg", 0, +1, p["E1"], p["Xt"], G["Gft"], 0.5),
             ("fibre compression, 0 deg", 0, -1, p["E1"], p["Xc"], G["Gfc"], 0.5),
             ("matrix tension, 90 deg", 90, +1, p["E2"], p["Yt"], G["Gmt"], 0.1),
             ("matrix compression, 90 deg", 90, -1, p["E2"], p["Yc"], G["Gmc"], 0.1),
             ("matrix tension, crack band (Lc 1 mm)", 90, +1, p["E2"], p["Yt"], G["Gmt"], 1.0)]
    for name, ang, sgn, E, X, Gc, Lc in cases:
        Xe, ef, g = closed_form(E, X, Gc, Lc)
        # the closed form ignores Poisson coupling (sigma_22 = 0 in a free ply: E_eff = E_1 or E_2 exactly)
        L = clt.Laminate(p, [(h, ang)])
        x_max = sgn * 1.05 * ef
        rows, _st = L.cdm_path([sgn, 0, 0], Lc, ctrl=0, x_max=x_max, steps=2000)
        x = np.array([0.0] + [r[0] for r in rows])
        s = np.array([0.0] + [r[1][0] / h for r in rows])
        pk, en = float(np.max(np.abs(s))), float(abs(np.trapezoid(s, x)))
        check("D4", rel(pk, Xe) < 5e-3 and rel(en, g) < 0.01,
              f"{name:38s} CLT: peak {pk:.5g} MPa (exact {Xe:.5g}), energy {en:.5g} mJ/mm3 (G/Lc {g:.5g})")
        got, ne = fe_coupon(IM7, [(h, ang)], dict(G, method="cdm", control="coupon", N=[sgn, 0, 0], coupon_ctrl=0,
                                                   x_max=x_max, steps=400, lc=Lc),
                            f"D4_{ang}_{'t' if sgn > 0 else 'c'}_{Lc:g}", which)
        for sname, v in got.items():
            cv = np.asarray(v["r"].cdamage["curve"], float)
            pk_f = float(np.max(np.abs(cv[:, 1]))) / h
            en_f = float(abs(np.trapezoid(cv[:, 1], cv[:, 2]))) / h
            check("D4", rel(pk_f, Xe) < 5e-3 and rel(en_f, g) < 0.01,
                  f"{name:38s} {sname:10s}: peak {pk_f:.5g} MPa, energy {en_f:.5g} mJ/mm3; {ne} elements, "
                  f"{v['s']:.1f} s")


def clt_limit(L, lc, law="linear", e_max=0.04, steps=4000):
    """The exact ultimate of a uniform laminate under a growing Nx (Ny = Nxy = 0) with continuum damage: the first
    maximum of Nx along the strain-controlled path (CLT; load control cannot pass it). With L.thermal the path
    starts from the free laminate at dT."""
    rows, _st = L.cdm_path([1.0, 0, 0], lc, ctrl=0, x_max=e_max, steps=steps, law=law)
    N = np.array([r[1][0] for r in rows])
    k = np.nonzero(N[1:] < N[:-1] * (1 - 1e-9))[0]
    return float(N[k[0]]) if len(k) else float(N.max())


def d4_viscous(which):
    """D4 (viscous regularisation, research 2: Abaqus d_v' = (d - d_v) / eta, backward Euler per step): one 90 deg
    IM7-8552 ply in matrix tension (Lc 0.1 mm, exponential softening), strain control, eta = 0.03 of the strain ramp.
    Exact for uniform stress: both FE solvers = CLT with the same steps and the same eta (peak 0.5 %, area 1 %);
    the rate effect: CLT's peak with eta 0.03 more than 1 % above the rate-independent peak on the same steps, and
    with eta 0.0001 equal to it (0.1 %: eta -> 0 is the rate-independent law)."""
    G = dict(IM7_G)
    p = clt.ply_props(IM7, G)
    h, lc, eta, steps = 0.5, 0.1, 0.03, 400
    Xe, e0, A, _stress, _energy = exp_closed(p["E2"], p["Yt"], G["Gmt"], lc)
    x_max = e0 * (1 + math.log(25) / A) * 1.5
    L = clt.Laminate(p, [(h, 90)])
    curves = {}
    for tag, et in (("CLT", eta), ("CLT eta 1e-4", 1e-4), ("CLT inviscid", 0.0)):
        rows, _st = L.cdm_path([1.0, 0, 0], lc, ctrl=0, x_max=x_max, steps=steps, law="exponential", visc=et)
        curves[tag] = (np.array([0.0] + [r[0] for r in rows]), np.array([0.0] + [r[1][0] / h for r in rows]))
    # a study takes a delay of 0.005 at most (composite_damage.VISC_MAX, 2026-12-25); the law is still checked at 0.03,
    # where its effect is large enough to be seen: the delay goes into the solvers' job
    own = cdm.job_for
    cdm.job_for = lambda *a: (lambda j, arr: (dict(j, visc=eta), arr))(*own(*a))
    try:
        got, ne = fe_coupon(IM7, [(h, 90)], dict(G, method="cdm", control="coupon", N=[1.0, 0, 0], coupon_ctrl=0,
                                                  x_max=x_max, steps=steps, lc=lc, softening="exponential"),
                            "D4v_90_t", which)
    finally:
        cdm.job_for = own
    xr, sr = curves["CLT"]
    pk_r = float(sr.max())
    pk_0, pk_i = float(curves["CLT eta 1e-4"][1].max()), float(curves["CLT inviscid"][1].max())
    check("D4", pk_r > pk_i * 1.01 and rel(pk_0, pk_i) < 1e-3,
          f"viscous eta {eta:g}: CLT peak {pk_r:.5g} MPa, {100 * (pk_r / pk_i - 1):.2f} % above the rate-independent "
          f"{pk_i:.5g} on the same steps (Yt {Xe:.5g}); eta 1e-4: {pk_0:.5g}")
    for sname, v in got.items():
        cv = np.asarray(v["r"].cdamage["curve"], float)
        x, s = cv[:, 2], cv[:, 1] / h
        pk = float(s.max())
        k = int(np.argmin(np.abs(xr - x[-1])))
        en, en_ref = float(np.trapezoid(s, x)), float(np.trapezoid(sr[:k + 1], xr[:k + 1]))
        check("D4", rel(pk, pk_r) < 5e-3 and rel(en, en_ref) < 0.01,
              f"viscous eta {eta:g} {sname:10s}: peak {pk:.5g} MPa (CLT {pk_r:.5g}), area to strain {x[-1]:.4g}: "
              f"{en:.5g} mJ/mm3 (CLT {en_ref:.5g}); {ne} elements")


def d5(which):
    G = dict(IM7_G)
    mat = dict(IM7, Yt=62.3, S12=92.3)               # the unidirectional (not in-situ) strengths: matrix cracks first
    p = clt.ply_props(mat, G)
    t = 0.131
    for name, lay in (("[0/90]s", [(t, 0), (t, 90), (t, 90), (t, 0)]),
                      ("[0/45/-45/90]s", [(t, 0), (t, 45), (t, -45), (t, 90), (t, 90), (t, -45), (t, 45), (t, 0)])):
        L = clt.Laminate(p, lay)
        lc = 0.1
        e1 = np.linalg.solve(L.A(), [1.0, 0, 0])
        x0 = float(np.min(clt.hashin_factor(L.ply_strains(e1) @ L.Q.T, p)))
        # the exact ultimate: the first maximum of the strain-controlled CLT path (up to 2026-12-14 the reference was
        # CLT under load control with plain secant iterations, which stopped where those iterations stopped
        # converging - 879.4 N/mm for the quasi-isotropic laminate, whose limit load is 996.6)
        ult = clt_limit(L, lc)
        got, ne = fe_coupon(mat, lay, dict(G, method="cdm", control="coupon", N=[1.0, 0, 0], lc=lc, steps=50),
                            f"D5_{len(lay)}", which)
        for s, v in got.items():
            check("D5", rel(v["P_ult"], ult) < 5e-3 and rel(v["P_fpf"], x0) < 1e-3,
                  f"{name:15s} {s:10s}: first ply {v['P_fpf']:.6g}, ultimate {v['P_ult']:.6g} N/mm (CLT {x0:.6g} / "
                  f"{ult:.6g}); {ne} elements, {v['s']:.1f} s")


def clt_cdm_load(L, N, lc, x0, steps, tol=1e-6, maxit=30, law="linear"):
    """CLT with continuum damage under load control, the FE solvers' stepping (exact for uniform stress): steps of
    x0 / steps, doubled after each converged one up to 8 x until the first failure, then halved at each failure down
    to 1e-3 x0. With a temperature change (L.thermal) the free laminate at dT comes first and the load is added to
    it (x0: the first failure on that affine path)."""
    N = np.asarray(N, float)
    n = len(L.t)
    st = clt.CDMState(n)
    eT = np.linalg.solve(L.A(), L.Nth())
    x, h = x0, x0 / steps
    e0 = eT + np.linalg.solve(L.A(), N) * x0
    h0, halved = h, False
    while h > 1e-3 * x0 and x < 20 * x0:
        xt = x + h
        e = eT + (e0 - eT) * xt / x
        good = False
        for _ in range(maxit):
            d = clt.cdm_update(st, L.ply_strains(e), L.p, lc, law=law)
            en = np.linalg.solve(L.A(d, e), xt * N + L.Nth(d, e))
            step = np.linalg.norm(en - e)
            e = en
            if step <= tol * np.linalg.norm(en):
                d2 = clt.cdm_update(st, L.ply_strains(e), L.p, lc, law=law)
                if np.abs(d2 - d).max() <= 1e-6:
                    good = True
                    break
        if good:
            x, e0 = xt, e
            clt.cdm_update(st, L.ply_strains(e0), L.p, lc, commit=True, law=law)
            if not halved:
                h = min(2 * h, 8 * h0)
        else:
            h *= 0.5
            halved = True
    return x * float(np.max(N))


# ------------------------------------------------------------------------------------------ D8
def d8(which):
    """D8 residual thermal stress (curing), exact for uniform stress. IM7-8552 with the measured expansion
    coefficients and the paper's temperature change (research 6: a11 -5.5e-6, a22 25.8e-6 / degC, dT -155 degC),
    unidirectional strengths (YT 62.3, SL 92.3: the residual transverse tension is a large part of them).
    (a) [0/90]s: the free thermal strain and the ply residual stresses = the closed form of a cross-ply of equal plies
        (eps_x = eps_y = eps_L = dT ((Q11 + Q12) a1 + (Q12 + Q22) a2) / (Q11 + 2 Q12 + Q22),
        s11 = -s22 = (Q11 + Q12) eps_L - (Q11 a1 + Q12 a2) dT; DERIVED from CLT equilibrium N = 0), 1e-9;
    (b) ply discount, Hashin and Puck: first-ply and ultimate resultants of both FE solvers on a coupon = CLT (the
        temperature change first, the load added: affine ply stresses, each failure where the path leaves the
        criterion), 0.1 %;
    (c) continuum damage, exponential softening, load control: first-ply and ultimate of both FE solvers = CLT with
        the same steps (0.5 %)."""
    G = dict(IM7_G)
    th = dict(cte1=-5.5, cte2=25.8, dT=-155.0)
    mat = dict(IM7, Yt=62.3, S12=92.3)
    p = clt.ply_props(mat, dict(G, **th))
    t = 0.131
    lay = [(t, 0), (t, 90), (t, 90), (t, 0)]
    Q = clt.Q0(p)
    Q11, Q12, Q22 = Q[0, 0], Q[0, 1], Q[1, 1]
    a1, a2, dT = p["a1"], p["a2"], th["dT"]
    eL = dT * ((Q11 + Q12) * a1 + (Q12 + Q22) * a2) / (Q11 + 2 * Q12 + Q22)
    s11 = (Q11 + Q12) * eL - (Q11 * a1 + Q12 * a2) * dT
    L = clt.Laminate(p, lay, dT=dT)
    eT = np.linalg.solve(L.A(), L.Nth())
    sp = L.ply_stresses(eT)
    check("D8", np.allclose(eT, [eL, eL, 0.0], rtol=1e-9, atol=1e-15) and np.allclose(sp[0], [s11, -s11, 0.0],
                                                                                     rtol=1e-9, atol=1e-9)
          and np.allclose(sp[1], [s11, -s11, 0.0], rtol=1e-9, atol=1e-9),
          f"[0/90]s dT {dT:g} degC: free strain {eT[0]:.6e} (closed form {eL:.6e}), ply residual stresses s11 "
          f"{sp[0, 0]:.5g} / s22 {sp[0, 1]:.5g} MPa (closed form {s11:.5g} / {-s11:.5g})")
    for crit in ("hashin", "puck"):
        ev, fpf, lpf, _ = L.discount_path([1.0, 0, 0], crit)
        _e0, fpf0, lpf0, _ = clt.Laminate(p, lay).discount_path([1.0, 0, 0], crit)
        got, ne = fe_coupon(mat, lay, dict(G, method="discount", criterion=crit, control="coupon", N=[1.0, 0, 0],
                                           **th), f"D8_{crit}", which)
        for s, v in got.items():
            check("D8", rel(v["P_fpf"], fpf) < 1e-3 and rel(v["P_ult"], lpf) < 1e-3,
                  f"{crit:6s} [0/90]s {s:10s}: first ply {v['P_fpf']:.6g} N/mm (CLT {fpf:.6g}; without dT {fpf0:.6g}), "
                  f"ultimate {v['P_ult']:.6g} (CLT {lpf:.6g}; without dT {lpf0:.6g}); {ne} elements")
        print(f"     CLT events: " + ", ".join(f"{e[0]:.4g} ply {e[1] + 1} {clt.MODES[e[2]]}" for e in ev[:5]),
              flush=True)
        if len(got) < 2:
            check("D8", False, f"{crit}: only {list(got)} ran")
    lc = 0.1
    e1 = np.linalg.solve(L.A(), [1.0, 0, 0])
    x0 = float(np.min(clt.affine_events(L.ply_strains(eT) @ Q.T, L.ply_strains(e1, False) @ Q.T, p, "hashin")))
    ult = clt_limit(L, lc, law="exponential")
    got, ne = fe_coupon(mat, lay, dict(G, method="cdm", control="coupon", N=[1.0, 0, 0], lc=lc, steps=50,
                                       softening="exponential", **th), "D8_cdm", which)
    for s, v in got.items():
        check("D8", rel(v["P_ult"], ult) < 5e-3 and rel(v["P_fpf"], x0) < 1e-3,
              f"cdm exp. [0/90]s {s:10s}: first ply {v['P_fpf']:.6g}, ultimate {v['P_ult']:.6g} N/mm (CLT {x0:.6g} / "
              f"{ult:.6g}); {ne} elements, {v['s']:.1f} s")
    d8_membrane(which)


def d8_membrane(which):
    """D8 (d): the 2-D membrane path of the open-hole runs on a uniform strip - [90/0/+-45] IM7-8552 (in-situ
    strengths, the OHT laminate), cured at dT -155 degC, the right end driven (both ends' sides free), continuum
    damage with exponential softening and one characteristic length for every element (0.15 mm): the strip stays
    uniform, so the far-field stress at first failure and at the peak = CLT on the thermal + load path (0.1 % /
    0.5 % of the strain-controlled limit load)."""
    import gmsh
    L_, W_, hm, lc = 12.0, 4.0, 0.8, 0.15
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.occ.addRectangle(-L_ / 2, -W_ / 2, 0, L_, W_)
    gmsh.model.occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMax", hm)
    gmsh.model.mesh.generate(2)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    _t, ntags = gmsh.model.mesh.getElementsByType(2)
    gmsh.finalize()
    X = xyz.reshape(-1, 3)
    idx = -np.ones(int(tags.max()) + 1, np.int64)
    idx[tags.astype(np.int64)] = np.arange(len(tags))
    T = idx[ntags.astype(np.int64).reshape(-1, 3)]
    left = np.nonzero(np.abs(X[:, 0] + L_ / 2) < 1e-9)[0]
    right = np.nonzero(np.abs(X[:, 0] - L_ / 2) < 1e-9)[0]
    corner = left[np.argmin(np.abs(X[left, 1]))]
    t_ply = 0.131 * 6
    lay = [(t_ply, 90), (t_ply, 0), (t_ply, 45), (t_ply, -45)]
    h = sum(t for t, _a in lay)
    model = dict(OHT_MODEL, crack_band="lower")
    p = clt.ply_props(IM7, dict(IM7_G, **model))
    job = {"dim": 2, "mat": p, "method": "cdm", "criterion": "hashin", "lc": lc, "plies": [list(x) for x in lay],
           "fix": [{"nodes": left.tolist(), "comps": [0]}, {"nodes": [int(corner)], "comps": [1]}],
           "loads": [], "control": {"kind": "disp", "nodes": right.tolist(), "comp": 0},
           "probe": {"nodes": right.tolist(), "dir": [1.0, 0.0, 0.0]}, "x_max": 0.03 * L_, "steps": 150,
           "drop": 0.5, "tol": 1e-6, "dtol": 1e-6}
    job.update(cdm.thermal_job(model))
    Lam = clt.Laminate(p, lay, dT=model["dT"])
    eT = np.linalg.solve(Lam.A(), Lam.Nth())
    e1 = np.linalg.solve(Lam.A(), [1.0, 0, 0])
    x0 = float(np.min(clt.affine_events(Lam.ply_strains(eT) @ Lam.Q.T, Lam.ply_strains(e1, False) @ Lam.Q.T, p,
                                        "hashin")))
    ult = clt_limit(Lam, lc, law="exponential", e_max=0.03)
    res = {}
    for name in solver_names(which):
        t0 = time.time()
        z = cdm.run_job(name, job, {"X": X, "cells": T}, os.path.join(OUT, "D8_membrane", name))
        s_f = float(z["x_fpf"]) * float(z["P1"]) / (W_ * h)
        s_u = float(np.asarray(z["peak"])[1]) / (W_ * h)
        res[name] = s_u
        check("D8", rel(s_f, x0 / h) < 1e-3 and rel(s_u, ult / h) < 5e-3,
              f"2-D membrane [90/0/+-45] strip {name:10s}: first failure {s_f:.5g} MPa (CLT {x0 / h:.5g}), peak "
              f"{s_u:.5g} MPa (CLT limit {ult / h:.5g}); {len(T)} triangles, {time.time() - t0:.0f} s")
    if len(res) < 2:
        check("D8", False, f"membrane strip: only {list(res)} ran")


# ------------------------------------------------------------------------------------------ D6
# Open-hole tension, IM7-8552 [90/0/+-45]3s, w/d = 6 (Camanho, Maimi, Davila 2007; research 6): measured remote
# strengths (Table 7) and the paper's own continuum damage model (Table 8), MPa
OHT_TEST = {2: 555.7, 4: 480.6, 6: 438.7, 8: 375.7, 10: 373.7}
OHT_PAPER = {2: 553.6, 4: 463.0, 6: 430.0, 8: 415.0, 10: 405.6}
# the bands: D6 (d 6) as it always was - 15 % against the test, the solvers within 3 %; the size-effect diameters
# d 2, 4, 8, 10 (D6S) the same 15 % / 3 %, and the strength must fall as the hole grows (2 > 4 > 6 > 8 > 10) on
# each solver. Fixed 2026-12-14 BEFORE the first run of d 2, 4, 8, 10; never to be widened.
OHT_BAND, OHT_SOLVERS = 0.15, 0.03
# the paper's model where the app has the choice (research 6, 10, 11, 12): exponential softening (TM-2006-214282
# eq. 33), residual thermal stress dT -155 degC with a11 -5.5e-6, a22 25.8e-6 / degC; in the fracture zone an
# element larger than a mode's crack band starts at the lowered strength sqrt(2 E G / Lc) (TM eq. 41, as the app
# always did) - the coarse elements beyond keep their strength (refined where cracks start, as the paper asks; they
# must stay undamaged up to the peak - counted); a small viscous regularisation so that the steps converge where a
# matrix crack pops in (the paper ran an implicit dynamic analysis there - research 12e)
OHT_MODEL = dict(softening="exponential", crack_band="lower", dT=-155.0, cte1=-5.5, cte2=25.8, visc=1e-3)
# element size of the fracture zone: the smallest that lets the 0 deg fibre damage localise into one element row
# (research 12f: the 0 deg ply's initial softening slope in the laminate, A E1 t0 / t, must exceed the stiffness of
# the rest of the laminate, 14.3-21.9 GPa -> l* >= 0.74-1.05 mm; Camanho et al.'s own OHT9 mesh has 0.83 mm rows);
# smaller elements spread the fibre damage over the matrix-cracked strip and dissipate several times G1+
OHT_H = 1.0
OHT_RES = {}                                         # d -> {solver: result} of this run (D6 and D6S share it)


def wait_memory(mb=2500, log_every=300):
    """A heavy run waits until `mb` MB of memory are available (other people's jobs share the PC)."""
    try:
        import psutil
    except ImportError:
        return
    t0 = time.time()
    while psutil.virtual_memory().available < mb * 2 ** 20:
        if int(time.time() - t0) % log_every < 5:
            print(f"     waiting for {mb} MB free memory ({psutil.virtual_memory().available / 2 ** 20:.0f} MB now)",
                  flush=True)
        time.sleep(5)


def oht_mesh(d, w, length, h_fine, h_coarse, r_fine=None, band=1.5, ramp=6.0):
    """2-D open-hole coupon (P1 triangles), length along x, the hole at the centre; nodes, triangles. Elements of
    h_fine within r_fine of the hole centre (default d / 2 + max(d / 2, 3 mm)) and in the net section |x| <= band
    across the whole width (where the crack runs), growing linearly to h_coarse over `ramp` mm."""
    import gmsh
    r_fine = d / 2 + max(d / 2, 3.0) if r_fine is None else r_fine
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    r = occ.addRectangle(-length / 2, -w / 2, 0, length, w)
    c = occ.addDisk(0, 0, 0, d / 2, d / 2)
    occ.cut([(2, r)], [(2, c)])
    # the net-section lines: not part of the plate - the size field measures the distance to them
    lines = [occ.addLine(occ.addPoint(0, s * d / 2, 0), occ.addPoint(0, s * w / 2, 0)) for s in (1, -1)]
    occ.synchronize()
    f = gmsh.model.mesh.field
    dist = f.add("Distance")
    curves = [e[1] for e in gmsh.model.getEntities(1)]
    hole = [cv for cv in curves if abs(gmsh.model.occ.getMass(1, cv) - math.pi * d) < 1e-6 * d
            or abs(gmsh.model.occ.getMass(1, cv) - math.pi * d / 2) < 1e-6 * d]
    f.setNumbers(dist, "CurvesList", hole)
    f.setNumber(dist, "Sampling", int(math.pi * d / 0.05) + 20)
    th = f.add("Threshold")
    f.setNumber(th, "InField", dist)
    f.setNumber(th, "SizeMin", h_fine)
    f.setNumber(th, "SizeMax", h_coarse)
    f.setNumber(th, "DistMin", r_fine - d / 2)
    f.setNumber(th, "DistMax", r_fine - d / 2 + ramp)
    if band is None:                                 # no net-section band: the fine disk only
        f.setAsBackgroundMesh(th)
    else:
        dl = f.add("Distance")
        f.setNumbers(dl, "CurvesList", lines)
        f.setNumber(dl, "Sampling", int((w - d) / 2 / 0.05) + 20)
        tl = f.add("Threshold")
        f.setNumber(tl, "InField", dl)
        f.setNumber(tl, "SizeMin", h_fine)
        f.setNumber(tl, "SizeMax", h_coarse)
        f.setNumber(tl, "DistMin", band)
        f.setNumber(tl, "DistMax", band + ramp)
        mn = f.add("Min")
        f.setNumbers(mn, "FieldsList", [th, tl])
        f.setAsBackgroundMesh(mn)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.model.mesh.generate(2)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    X = xyz.reshape(-1, 3)
    _t, ntags = gmsh.model.mesh.getElementsByType(2)
    gmsh.finalize()
    idx = -np.ones(int(tags.max()) + 1, np.int64)
    idx[tags.astype(np.int64)] = np.arange(len(tags))
    T = idx[ntags.astype(np.int64).reshape(-1, 3)]
    used = np.unique(T)
    remap = -np.ones(len(X), np.int64)
    remap[used] = np.arange(len(used))
    return X[used], remap[T]


def oht_job(d, model=None, h_fine=OHT_H, h_coarse=2.0, steps=60, **mesh_kw):
    """The 2-D membrane job of an open-hole tension coupon of hole diameter d (w = 6 d, length 2 w; specimen length
    not published - research 6, gap 6): [90/0/+-45]3s as one ply per orientation of 6 x 0.131 mm (in a membrane the
    order of the plies does not matter), IM7-8552 with the in-situ strengths of a thin embedded ply; the left end
    held along x (one node also along y), the right end driven along x to 1.6 % strain (beyond the failure strain
    12 900 microstrain). Continuum damage on the model of OHT_MODEL (or `model`). With the crack band "lower" only
    the fracture zone (the fine disk round the hole and the net-section band, where the crack is expected) takes
    the lowered strength of TM eq. 41; the coarse elements beyond keep theirs (they must stay undamaged up to the
    peak - counted by oht_run). -> (job, X, T, w, h)."""
    model = dict(OHT_MODEL if model is None else model)
    w = 6 * d
    length = 2 * w
    t_ply = 0.131 * 6
    lay = [(t_ply, 90), (t_ply, 0), (t_ply, 45), (t_ply, -45)]
    h = sum(t for t, _a in lay)
    X, T = oht_mesh(d, w, length, h_fine, h_coarse, **mesh_kw)
    cen = X[T[:, :3], :2].mean(axis=1)
    r_fine = mesh_kw.get("r_fine") or d / 2 + max(d / 2, 3.0)
    band = mesh_kw.get("band", 1.5)
    zone = (np.hypot(cen[:, 0], cen[:, 1]) <= r_fine) | (np.abs(cen[:, 0]) <= (band if band is not None else -1.0))
    left = np.nonzero(np.abs(X[:, 0] + length / 2) < 1e-9)[0]
    right = np.nonzero(np.abs(X[:, 0] - length / 2) < 1e-9)[0]
    corner = left[np.argmin(np.abs(X[left, 1]))]
    G = dict(IM7_G)
    p = clt.ply_props(IM7, dict(G, **model))
    u_max = 0.016 * length
    job = {"dim": 2, "mat": p, "method": "cdm", "criterion": "hashin", "lc": 0.0, "plies": [list(x) for x in lay],
           "fix": [{"nodes": left.tolist(), "comps": [0]}, {"nodes": [int(corner)], "comps": [1]}],
           "loads": [], "control": {"kind": "disp", "nodes": right.tolist(), "comp": 0},
           "probe": {"nodes": right.tolist(), "dir": [1.0, 0.0, 0.0]}, "x_max": u_max, "steps": steps, "drop": 0.9,
           "tol": 1e-4, "dtol": 1e-3, "aa": 5, "cutbacks": 6}
    job.update(cdm.thermal_job(model))
    if job["crack_band"] == "lower":
        job["_arrays"] = {"cb_lower": zone}
    return job, X, T, w, h


def oht_run(name, d, job, X, T, w, h, tag):
    """One solver on an open-hole job -> dict: strength (MPa, the largest converged load / (w h)), whether every
    step up to it converged, the damage points larger than the crack band allows that were damaged at the peak,
    iteration counts, time."""
    wait_memory()
    t0 = time.time()
    job = dict(job)
    extra = job.pop("_arrays", {})
    z = cdm.run_job(name, job, dict({"X": X, "cells": T}, **extra), os.path.join(OUT, tag, name))
    pk = np.asarray(z["peak"], float)
    bad = np.asarray(z["bad"], float)
    big = np.asarray(z["big"], bool).reshape(-1, 4)
    dpk = np.asarray(z["d_peak"], float).reshape(-1, 4)
    npl = len(job["plies"])
    far = ~np.repeat(np.asarray(extra.get("cb_lower", np.zeros(len(T), bool)), bool), npl)
    return {"strength": float(pk[1]) / (w * h), "x_peak": float(pk[0]), "to_peak": not np.any(bad <= pk[0]),
            "big_damaged": int((((dpk > 0) & big).any(axis=1) & far).sum()),
            "stats": np.asarray(z["stats"]).tolist(),
            "s": time.time() - t0, "n": len(T), "notes": [str(x) for x in z["notes"]]}


def d6(which, d=6.0):
    """D6: the d = 6 mm coupon (OHT3), both solvers: within 15 % of the test, the solvers within 3 %."""
    res = oht_case(which, d, "D6")
    if len(res) < 2:
        check("D6", False, f"OHT: only {list(res)} ran")


def oht_case(which, d, tag):
    """Run both solvers on the coupon of hole diameter d, check the band against the test and the solvers' spread."""
    d = float(d)
    if int(d) in OHT_RES:
        return OHT_RES[int(d)]
    job, X, T, w, h = oht_job(d)
    test, paper = OHT_TEST[int(d)], OHT_PAPER[int(d)]
    res = {}
    for name in solver_names(which):
        r = oht_run(name, d, job, X, T, w, h, f"{tag}_d{d:g}")
        res[name] = r
        it, cut, forced = r["stats"]
        check(tag, rel(r["strength"], test) < OHT_BAND,
              f"OHT d {d:g} mm, w {w:g} mm {name:10s}: far-field strength {r['strength']:.1f} MPa (test {test:g}: "
              f"{100 * (r['strength'] - test) / test:+.1f} %; Camanho et al. model {paper:g}); {r['n']} triangles, "
              f"{r['s']:.0f} s; every step to the peak converged: {r['to_peak']}; {it} iterations, {cut} halvings, "
              f"{forced} unconverged step(s) after the peak; coarse points beyond the fracture zone damaged at the "
              f"peak: {r['big_damaged']}")
    if len(res) >= 2:
        v = [r["strength"] for r in res.values()]
        check(tag, (max(v) - min(v)) / max(v) < OHT_SOLVERS,
              f"OHT d {d:g}: the solvers within {(max(v) - min(v)) / max(v) * 100:.2f} %")
    OHT_RES[int(d)] = res
    return res


def d6s(which):
    """D6S size effect: d = 2, 4, 6, 8, 10 mm at w/d = 6 (OHT11, OHT10, OHT3, OHT6, OHT9), each within 15 % of its
    test and the solvers within 3 %; the strength falls as the hole grows on each solver."""
    allres = {dd: oht_case(which, dd, "D6S" if dd != 6 else "D6") for dd in (2, 4, 6, 8, 10)}
    for name in solver_names(which):
        s = [allres[dd][name]["strength"] for dd in (2, 4, 6, 8, 10) if name in allres[dd]]
        if len(s) == 5:
            check("D6S", all(a > b for a, b in zip(s, s[1:])),
                  f"size effect {name:10s}: " + ", ".join(f"d {dd} {x:.1f}" for dd, x in zip((2, 4, 6, 8, 10), s))
                  + " MPa (test " + ", ".join(f"{OHT_TEST[dd]:g}" for dd in (2, 4, 6, 8, 10)) + "; paper's model "
                  + ", ".join(f"{OHT_PAPER[dd]:g}" for dd in (2, 4, 6, 8, 10)) + ")")


# ------------------------------------------------------------------------------------------ D7
def d7(which):
    t = 0.25
    lay = [(t, 0), (t, 90), (t, 90), (t, 0)]
    geo = {"kind": "box", "path": "", "dims": {"x": 12, "y": 3, "z": 1.0}, "scale_to_mm": 1.0}
    o = dict(T300, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[list(x) for x in lay])
    d = os.path.join(OUT, "D7")
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(d, "geometry"))
    m = mesher.run_mesher(laminate.geometry_with_layup(geo, o, tess.nodes), "mesh", 0.5, 0.4, os.path.join(d, "mesh"))

    def face(test):
        hit = [int(q) for q in m.faces if test(m.nodes[m.face_nodes([q])])]
        assert len(hit) == 1, hit
        return hit[0]
    lo, hi = m.nodes.min(0), m.nodes.max(0)
    x0 = face(lambda P: np.allclose(P[:, 0], lo[0]))
    x1 = face(lambda P: np.allclose(P[:, 0], hi[0]))
    y0 = face(lambda P: np.allclose(P[:, 1], lo[1]))
    z0 = face(lambda P: np.allclose(P[:, 2], lo[2]))
    st = model.StructStudy(name="strip", type="composite_damage", material=MAT, ortho=o,
                           fixtures=[model.Fixture("fix_x", [x0]), model.Fixture("fix_y", [y0]),
                                     model.Fixture("fix_z", [z0])],
                           loads=[model.Load("force", [x1], 1000.0, [1.0, 0, 0])],
                           damage={"method": "discount", "criterion": "hashin", "control": "disp", "x_max": 0.15})
    names = [n for n in solvers.available_for(st) if not which or n in which]
    res = []
    for name in names:
        t0 = time.time()
        r = solvers.run(name, st, m, os.path.join(d, name))
        res.append(r)
        v = cdm.numbers(r)
        print(f"D7 {name:10s}: first ply at {v['x_fpf']:.5g} mm / {v['P_fpf']:.5g} N, ultimate {v['P_ult']:.5g} N at "
              f"{v['U_ult']:.5g} mm; {len(m.tets)} elements, {time.time() - t0:.1f} s", flush=True)
    status, _n, rows, worst = solvers.verdict(st, res)
    check("D7", status == "verified" and len(res) >= 2,
          f"[0/90]s strip, displacement control, free edges: verdict {status}, worst spread {worst * 100:.3f} %")
    for k, v, sp in rows:
        print(f"     {k}: " + ", ".join(f"{x:.6g}" if x is not None else "-" for x in v)
              + (f"  ({sp * 100:.3f} %)" if sp is not None else ""), flush=True)


def main(which=None):
    t0 = time.time()
    parts = [a for a in (which or []) if a.startswith("D")]
    names = [a for a in (which or []) if not a.startswith("D")]
    for tag, fn in (("D1", lambda: d1()), ("D2", lambda: d2(names)), ("D3", lambda: d3(names)),
                    ("D4", lambda: (d4(names), d4_exponential(names), d4_viscous(names))), ("D5", lambda: d5(names)),
                    ("D6", lambda: d6(names)), ("D6S", lambda: d6s(names)), ("D7", lambda: d7(names)),
                    ("D8", lambda: d8(names))):
        # D6 / D6S (open-hole tension, d 6 / d 2 ... 10 mm) are heavy runs (minutes to an hour per solver as the
        # damage spreads): only when asked for by name - `python tests/bench_composite_damage.py D6` or `D6S`, with
        # the shared heavy-run lock taken first; each solver run waits for 2.5 GB of free memory
        if tag in parts or not parts and tag not in ("D6", "D6S"):
            fn()
    print(f"({time.time() - t0:.0f} s)")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
