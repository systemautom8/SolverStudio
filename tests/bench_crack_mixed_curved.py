"""Mixed mode along a curved front (B15, "twisted" fronts): an inclined penny-shaped crack in a block under uniaxial
tension, modelled in full (both crack faces free: core.mesher crack_surface "disks", Gmsh Crack plugin), K_I, K_II
and K_III along the front from the interaction integral on the curved front (mixed.disk_front,
mixed.interaction_curved: two rings extrapolated to zero size) and, as an independent estimate, from the crack-face
displacement jump (mixed.correlation per station), on two independent solvers, against the exact solution for an
infinite body.
Why two rings: the interaction integral's auxiliary fields are the plane-strain near-tip fields of a straight front.
On this front (radius 10 mm) the plain integral is path dependent - it falls in proportion to the ring's mean radius
(measured: K_II 6 % low on a ring of mean radius 1 mm, 12 % at 1.75 mm, 19 % at 2.5 mm, 25 % at 3.25 mm; K_III and
K_I about half and a quarter of that) - the missing curvature terms of the auxiliary fields. Two rings (mean radius
1 and 1.75 mm) taken linearly to zero size remove that term; both rings' own values are printed (MC0).

Crack radius a = 10 mm, normal at beta = 45 deg to the load (s = 100 MPa along z), steel E 200 GPa, nu 0.3. The
remote stress resolved on the crack plane: normal p = s cos^2(beta), shear t = s sin(beta) cos(beta), directed along
the plane's line of steepest slope (in the plane through the load axis and the crack normal). Superposed:
    K_I         = 2 p sqrt(a / pi)                                (Wikipedia "Stress intensity factor"; Saouma 4.21)
    K_II(theta) = 4 t sqrt(a / pi) cos(theta) / (2 - nu)
    K_III(theta)= 4 (1 - nu) t sqrt(a / pi) sin(theta) / (2 - nu)    (magnitudes; Lekesiz, Katsube, Rokhlin & Seghi
                  2013, eq. 27 - an isolated penny crack under a uniform shear traction - read as ratios to their
                  uniform-pressure K, which removes their units' factor: research file, "B15 implementation" B15.2)
theta = the angle round the front from the shear direction. At beta = 45 deg: K_I = s sqrt(a/pi) = 5.642 MPa sqrt(m)
all round, |K_II| up to 6.638 (theta 0 and 180 deg), |K_III| up to 4.646 (theta 90 deg). The resolution of the
remote stress is Wikipedia's slanted-crack one with alpha = 0 (K_I ~ cos^2 beta, K_II ~ sin beta cos beta).
Model: the half y >= 0 of a block 120 x 120 x 160 mm (the plane y = 0 through the load axis and the crack normal is a
symmetry plane: Roller there), bottom held (z and x), load on the top. The front is a half circle from theta = 0 to
180 deg (its ends on the symmetry plane). Stations whose integration domain reaches the symmetry plane are not
compared: there the auxiliary fields of the interaction integral do not have the plane's symmetry (a boundary term
the domain integral leaves out) - every station from 36 to 144 deg is.
Checks (tolerance 5 % of s sqrt(a / pi), the largest mode's scale):
    MC1 every solver: K_I, |K_II|, |K_III| (two rings, extrapolated) at every compared station within 5 % of the exact
        values; K_II changes sign through theta = 90 deg (cos) and K_III keeps one sign (sin)
    MC2 every solver: the crack-face jump gives K_I, |K_II|, |K_III| within 8 % at the same stations (an independent
        estimate; its error is larger, as in bench_crack_mixed)
    MC3 the solvers agree within 1 % (of s sqrt(a/pi)) at every station
"""
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, mixed  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "crack_mixed_curved")
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
E, NU, SIG = 200000.0, 0.3, 100.0
A, BETA = 10.0, 45.0
W, H = 60.0, 80.0                          # block half-sizes: x and y in -W..W (modelled y >= 0), z in -H..H
SIZE, H_TIP = 12.0, 0.5
RINGS = ((1 * H_TIP, 3 * H_TIP), (2 * H_TIP, 5 * H_TIP))   # mean radii 1 and 1.75 mm
SOLVERS = None if os.environ.get("ALL") else ("scikit-fem", "CalculiX")
TOL, TOL_JUMP, TOL_AGREE = 0.05, 0.08, 0.01
TH_MIN = 36.0                              # stations compared: theta in [TH_MIN, 180 - TH_MIN] deg


def exact(theta, a=A, beta=BETA, sig=SIG, nu=NU):
    """(K_I, K_II, K_III) in MPa sqrt(mm) at angles theta (rad) from the shear direction."""
    b = math.radians(beta)
    p, t = sig * math.cos(b) ** 2, sig * math.sin(b) * math.cos(b)
    r = math.sqrt(a / math.pi)
    th = np.asarray(theta, float)
    return (np.full_like(th, 2 * p * r), 4 * t * r * np.cos(th) / (2 - nu), 4 * (1 - nu) * t * r * np.sin(th) / (2 - nu))


def main():
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)

    b = math.radians(BETA)
    n_c = np.array([math.sin(b), 0.0, math.cos(b)])               # crack normal
    s_dir = np.array([-math.cos(b), 0.0, math.sin(b)])            # shear direction on the crack plane (y = 0 plane)
    e_y = np.array([0.0, 1.0, 0.0])
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0,
           "dims": {"parts": [{"kind": "box", "p0": [-W, 0.0, -H], "size": [2 * W, W, 2 * H]}]}}
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "geometry"))
    f = tess.find_face
    sym, bottom, top = f([0, 0, H / 2]), f([0, W / 2, -H]), f([0, W / 2, H])
    # refinement balls along the half front
    ang = np.linspace(0.0, math.pi, int(math.ceil(math.pi * A / (4 * H_TIP))) + 1)
    ring = [A * (math.cos(t) * s_dir + math.sin(t) * e_y) for t in ang]
    # fine along the front, then a grading ball (as fracture.refine_balls: a sudden jump to the part's element size
    # makes K low along a curved front)
    refine = ([{"center": [float(x) for x in p], "radius": 6 * H_TIP, "thickness": 6 * H_TIP, "size": H_TIP}
               for p in ring]
              + [{"center": [float(x) for x in p], "radius": 16 * H_TIP, "thickness": 16 * H_TIP, "size": 4 * H_TIP}
                 for p in ring])
    t0 = time.time()
    m = mesher.run_mesher(dict(geo, crack_surface={"disks": [{"center": [0, 0, 0], "normal": list(n_c),
                                                               "e1": list(s_dir), "r1": A, "r2": A}]},
                               refine=refine), "mesh2", SIZE, H_TIP / SIZE, os.path.join(OUT, "mesh"))
    fr = mixed.disk_front(m, [0, 0, 0], n_c)
    P = fr["pts"]
    rad = np.linalg.norm(P - np.outer(P @ n_c, n_c), axis=1)
    check("MC0", not fr["closed"] and abs(rad - A).max() < 1e-6 * A and np.abs(P @ n_c).max() < 1e-9 * A
          and abs(fr["length"] - math.pi * A) / (math.pi * A) < 2e-3,
          f"mesh {len(m.nodes):,} nodes, {len(m.tets):,} elements ({time.time() - t0:.0f} s); front: half circle, "
          f"{len(P)} nodes, {fr['length']:.4f} mm (pi a = {math.pi * A:.4f}), radius {rad.min():.6f}..{rad.max():.6f}")
    st = model.StructStudy(name="MC", type="static", material=MAT,
                           fixtures=[model.Fixture("fix_y", [sym]), model.Fixture("fix_z", [bottom]),
                                     model.Fixture("fix_x", [bottom])],
                           loads=[model.Load("force", [top], SIG * 2 * W * W, [0, 0, 1])])
    k0 = SIG * math.sqrt(A / math.pi)                              # MPa sqrt(mm): the scale of the errors
    names = [n for n in solvers.available_for(st) if SOLVERS is None or n in SOLVERS]
    if len(names) < 2:
        check("MC3", False, f"only {names} available - two solvers are required")
    got = {}
    for name in names:
        t1 = time.time()
        r = solvers.run(name, st, m, os.path.join(OUT, name))
        k = mixed.interaction_curved(m, r.disp, fr, E, NU, RINGS)
        c = mixed.correlation(m, r.disp, fr, [mesher.CRACK_A_TAG], [mesher.CRACK_B_TAG], E, NU, 3 * H_TIP, 8 * H_TIP,
                              stations=k["s"], width=k["width"])
        # station angles from the shear direction
        s0 = np.r_[0.0, np.cumsum(fr["seg_len"])]
        kk = np.clip(np.searchsorted(s0, k["s"], side="right") - 1, 0, len(fr["a"]) - 1)
        u = (k["s"] - s0[kk]) / fr["seg_len"][kk]
        X = fr["a"][kk] + u[:, None] * (fr["b"][kk] - fr["a"][kk])
        th = np.arctan2(X @ e_y, X @ s_dir)
        sel = (np.degrees(th) >= TH_MIN - 1e-9) & (np.degrees(th) <= 180.0 - TH_MIN + 1e-9)
        KI_x, KII_x, KIII_x = exact(th)
        eI = np.abs(k["KI"] - KI_x) / k0
        eII = np.abs(np.abs(k["KII"]) - np.abs(KII_x)) / k0
        eIII = np.abs(np.abs(k["KIII"]) - np.abs(KIII_x)) / k0
        jI = np.abs(c["at"]["KI"] - KI_x) / k0
        jII = np.abs(np.abs(c["at"]["KII"]) - np.abs(KII_x)) / k0
        jIII = np.abs(np.abs(c["at"]["KIII"]) - np.abs(KIII_x)) / k0
        ms = mixed.MPA_SQRT_M
        for i in np.nonzero(sel)[0]:
            print(f"   {name:10s} theta {np.degrees(th[i]):6.1f}: K_I {k['KI'][i] * ms:7.4f} ({KI_x[i] * ms:7.4f})  "
                  f"K_II {k['KII'][i] * ms:+8.4f} ({KII_x[i] * ms:+.4f})  K_III {k['KIII'][i] * ms:+8.4f} "
                  f"({KIII_x[i] * ms:+.4f})   jump {c['at']['KI'][i] * ms:7.4f} {c['at']['KII'][i] * ms:+8.4f} "
                  f"{c['at']['KIII'][i] * ms:+8.4f}", flush=True)
        # the plain integral on each ring (no extrapolation): its path dependence on this curved front
        plain = []
        for (ri, ro), kr in zip(RINGS, k["rings"]):
            ratio = [float(np.mean(np.abs(kr[q][sel]) / np.abs(x[sel]))) for q, x in
                     (("KI", KI_x), ("KIII", KIII_x))]
            big = sel & (np.abs(KII_x) > 0.3 * np.abs(KII_x).max())
            ratio.insert(1, float(np.mean(np.abs(kr["KII"][big]) / np.abs(KII_x[big]))))
            plain.append(f"ring {ri:g}-{ro:g} mm: K_I {ratio[0]:.3f}, |K_II| {ratio[1]:.3f}, |K_III| {ratio[2]:.3f}")
        check("MC0", True, f"{name:10s} plain interaction integral / exact, mean over the compared stations: "
                           + "; ".join(plain) + " (path dependent on a curved front - extrapolated below)")
        worst = float(max(eI[sel].max(), eII[sel].max(), eIII[sel].max()))
        sg2 = np.sign(k["KII"][sel])
        sg3 = np.sign(k["KIII"][sel])
        lo_, hi_ = th[sel] < math.radians(80), th[sel] > math.radians(100)
        signs = (len(set(sg3)) == 1 and lo_.any() and hi_.any() and len(set(sg2[lo_])) == 1
                 and len(set(sg2[hi_])) == 1 and sg2[lo_][0] != sg2[hi_][0])
        check("MC1", worst < TOL and signs,
              f"{name:10s} {int(sel.sum())} stations theta {np.degrees(th[sel]).min():.0f}..{np.degrees(th[sel]).max():.0f}"
              f" deg: largest error {worst * 100:.2f} % of s sqrt(a/pi) (K_I {eI[sel].max() * 100:.2f}, K_II "
              f"{eII[sel].max() * 100:.2f}, K_III {eIII[sel].max() * 100:.2f} %); K_II changes sign through 90 deg, "
              f"K_III keeps one: {signs} [{time.time() - t1:.0f} s]")
        wj = float(np.nanmax(np.r_[jI[sel], jII[sel], jIII[sel]]))
        check("MC2", wj < TOL_JUMP, f"{name:10s} crack-face jump: largest difference {wj * 100:.2f} % of s sqrt(a/pi)")
        got[name] = (k, sel)
    if len(got) >= 2:
        V = np.array([np.r_[k["KI"][sel], k["KII"][sel], k["KIII"][sel]] for k, sel in got.values()])
        spread = float(np.ptp(V, axis=0).max()) / k0
        check("MC3", spread < TOL_AGREE, f"the {len(got)} solvers agree within {spread * 100:.3f} % of s sqrt(a/pi)")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
