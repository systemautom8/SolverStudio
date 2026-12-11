"""Cracks with curved fronts (B15): K_I along the front of a penny-shaped and an elliptical crack against the exact
solutions, on every solver that computes K for the half (symmetry-plane) crack model.

Model: an eighth of a block (symmetry planes x = 0 and y = 0, crack plane z = 0), the crack centred at the corner and
given by its size - the app's "embedded crack" (fracture.prepare / imprint: the mesher cuts the crack plane along the
ellipse; no crack face in the CAD), so the front is a quarter of the ellipse from the major-axis end (phi = 0, on the
plane y = 0) to the minor-axis end (phi = 90 deg, on x = 0). Steel E 200 GPa, nu 0.3, tension s = 100 MPa on the top
face, rollers on the three symmetry planes; plane strain.
Exact solutions for an infinite body (docs/research_closeout_flow_fracture_battery.md section 4):
    penny, radius a                  K_I = (2 / pi) s sqrt(pi a), the same all along the front
                                     (Wikipedia "Stress intensity factor"; Saouma eq. 4.21)
    ellipse, semi-axes a <= c        K_I(phi) = s sqrt(pi a) / E(k) [(a/c)^2 cos^2 phi + sin^2 phi]^(1/4),
                                     k^2 = 1 - (a/c)^2 (Irwin 1962; NASA TM-83200 eqs. 1, 10; Saouma eq. 4.17)
                                     a/c = 0.5: E(k) = 1.2110560, K / (s sqrt(pi a)) = 0.583876 at phi = 0 (major-axis
                                     end) and 0.825726 at phi = 90 deg (minor-axis end) - checked first (CF0).
Block: half-sizes 10 x the semi-axes (penny 40 mm cube; ellipse 80 x 40 x 40 mm). Newman & Raju's finite-plate
factors (NASA TM-83200 eqs. 5-11, quoted in the research file under "B15 implementation") put the finite-block effect
at +0.11 % (penny) and +0.17 % (ellipse) - printed, small against the tolerance, which is therefore one-sided-free.
Tolerance 3 % at every station. No station is left out: both fronts end on symmetry planes, where the J-integral is as
good as inside (its virtual crack extension lies in the plane). Where a front meets a FREE surface (a surface crack)
the station within about one element of the surface is known to be poor (the corner singularity there is not the
square-root one) - that case is not part of this benchmark.
Checks, every solver:
    CF0  the exact-solution code reproduces the quoted numbers (6 digits); the cut: crack face area pi a c / 4 within
         0.1 %, every front node on the ellipse, no ligament node inside it, no crack-face node outside it
    CF1  penny a = 4 mm: K_I at EVERY station along the quarter front (both end stations, on the symmetry planes,
         included) within 3 % of the exact value, and uniform along the front within 2 %; the two J rings within
         2 %; K_I from the crack opening within 5 % of the J-based mean
    CF2  ellipse a = 4, c = 8 mm: K_I(phi) at every station within 3 % of Irwin's curve, including both axis ends
         (the end stations at phi = 0 and 90 deg); the two rings within 2 %
    CF3  per case: the solvers agree within 0.5 % at every station; the study verdict (the app's cross-check of the
         key outputs) VERIFIED
Solvers: every installed one that computes K for this model (the half-model crack: scikit-fem, CalculiX, FEniCSx,
Kratos). The default run uses scikit-fem and CalculiX; FEniCSx and Kratos solve these graded meshes (68,000 and
75,000 nodes) with direct sparse LU, which needed about 8 GB (FEniCSx, measured 2026-12-11) - they are left out of
the default run for memory and run time only (README "Added 2026-12-11" has FEniCSx on a lighter mesh). ALL=1 in the
environment runs every solver; solver names as arguments run only those (e.g. "scikit-fem CalculiX").
"""
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, fracture  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "crack_curved_front")
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
SIG = 100.0
TOL_STATION, TOL_UNIFORM, TOL_AGREE = 0.03, 0.02, 0.005


def newman_raju_block(a, c, t, b, phi):
    """Newman & Raju's finite-plate factor for an embedded elliptical crack (a <= c) in a plate of half-thickness t
    (along a) and half-width b (along c): [M1 + M2 (a/t)^2 + M3 (a/t)^4] g f_w (NASA TM-83200 eqs. 5-9, 11)."""
    r = a / c
    M2 = 0.05 / (0.11 + r ** 1.5)
    M3 = 0.29 / (0.23 + r ** 1.5)
    g = 1 - (a / t) ** 4 / (1 + 4 * r) * np.cos(phi)
    fw = (1 / math.cos(math.pi * c / (2 * b) * math.sqrt(a / t))) ** 0.5
    return (1 + M2 * (a / t) ** 2 + M3 * (a / t) ** 4) * g * fw


def main(which=None):
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)

    # ---- CF0 (a): the exact solution as coded against the numbers quoted in the research file
    s1 = math.sqrt(math.pi * 4.0)
    e0 = float(fracture.irwin_k(0.0, 4.0, 8.0, 1.0)) / s1
    e90 = float(fracture.irwin_k(math.pi / 2, 4.0, 8.0, 1.0)) / s1
    ep = float(fracture.irwin_k(0.3, 4.0, 4.0, 1.0)) / s1
    from scipy.special import ellipe
    check("CF0", abs(float(ellipe(0.75)) - 1.2110560) < 5e-8 and abs(e0 - 0.583876) < 5e-7 and abs(e90 - 0.825726) < 5e-7
          and abs(ep - 2 / math.pi) < 1e-12,
          f"Irwin K / (s sqrt(pi a)), a/c 0.5: {e0:.6f} at phi 0 (quoted 0.583876), {e90:.6f} at 90 deg (quoted "
          f"0.825726); E(k) {float(ellipe(0.75)):.7f} (1.2110560); penny {ep:.6f} (2/pi {2 / math.pi:.6f})")

    cases = [("CF1", "penny", 4.0, 4.0, (40.0, 40.0, 40.0), 4.0), ("CF2", "ellipse", 4.0, 8.0, (80.0, 40.0, 40.0), 6.0)]
    for tag, name, a, c, (X, Y, Z), size in cases:
        geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0,
               "dims": {"parts": [{"kind": "box", "p0": [0, 0, 0], "size": [X, Y, Z]}]}}
        tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, tag, "geometry"))
        f = tess.find_face
        plane, x0, y0, top = f([X / 2, Y / 2, 0]), f([0, Y / 2, Z / 2]), f([X / 2, 0, Z / 2]), f([X / 2, Y / 2, Z])
        crack = fracture.prepare(tess, {"model": "embedded", "shape": name, "plane": [plane], "center": [0, 0, 0],
                                        "dir": [1, 0, 0], "c": c, "a": a, "radius": 0.0, "state": "plane_strain"})
        st = model.StructStudy(name=tag, type="static", material=MAT, crack=crack,
                               fixtures=[model.Fixture("fix_z", [plane]), model.Fixture("fix_x", [x0]),
                                         model.Fixture("fix_y", [y0])],
                               loads=[model.Load("force", [top], SIG * X * Y, [0, 0, 1])])
        fr0 = fracture.check(st, tess)
        geo_m = dict(geo, crack_cut=fracture.imprint(crack), refine=fracture.embedded_refinement(tess, crack, fr0))
        t0 = time.time()
        m = mesher.run_mesher(geo_m, "mesh2", size, 0.4, os.path.join(OUT, tag, "mesh"))
        fc = fracture.face_crack(crack)
        g = fracture.geometry(m, fc)
        area = m.face_area(fc["faces"])
        on_ell = np.abs((g["pts"][:, 0] / c) ** 2 + (g["pts"][:, 1] / a) ** 2 - 1).max()
        Pl = m.nodes[m.face_nodes(fc["ligament"])]
        Pc = m.nodes[m.face_nodes(fc["faces"])]
        lig_in = int(((Pl[:, 0] / c) ** 2 + (Pl[:, 1] / a) ** 2 < 1 - 1e-7).sum())
        cr_out = int(((Pc[:, 0] / c) ** 2 + (Pc[:, 1] / a) ** 2 > 1 + 1e-7).sum())
        A_ex = math.pi * a * c / 4
        check("CF0", abs(area - A_ex) / A_ex < 1e-3 and on_ell < 1e-6 and lig_in == 0 and cr_out == 0,
              f"{tag} {name} cut: crack face {area:.4f} mm2 (pi a c / 4 = {A_ex:.4f}), front {len(g['pts'])} nodes "
              f"{g['length']:.4f} mm, largest |(x/c)^2 + (y/a)^2 - 1| {on_ell:.1e}, ligament nodes inside {lig_in}, "
              f"crack-face nodes outside {cr_out}; mesh {len(m.nodes):,} nodes, {len(m.tets):,} elements "
              f"({time.time() - t0:.0f} s)")
        k0 = SIG * math.sqrt(math.pi * a)
        fb = newman_raju_block(a, c, Y, X, np.array([0.0, math.pi / 2]))
        print(f"{tag} {name} a = {a:g}, c = {c:g} mm in a block {2 * X:g} x {2 * Y:g} x {2 * Z:g} mm (modelled: an "
              f"eighth): s sqrt(pi a) = {k0 * fracture.MPA_SQRT_M:.4f} MPa sqrt(m); Newman-Raju finite-block factor "
              f"{fb[0]:.5f} at phi 0, {fb[1]:.5f} at 90 deg", flush=True)
        names = [n for n in solvers.available_for(st)
                 if (n in which if which else (os.environ.get("ALL") or n in ("scikit-fem", "CalculiX")))]
        if len(names) < 2 and not which:
            check(tag, False, f"only {names} available - two solvers are required")
        got, res = {}, []
        for nm in names:
            t1 = time.time()
            r = solvers.run(nm, st, m, os.path.join(OUT, tag, nm))
            fr = fracture.evaluate(m, r.disp, st)
            r.fracture = fr
            res.append(r)
            got[nm] = fr
            phi = np.degrees(fr["phi"])
            Kx = np.asarray(fr["K_exact"])
            err = (np.asarray(fr["K"]) - Kx) / Kx
            rows = " ".join(f"{p:.1f}:{k:.4f}({e * 100:+.2f}%)" for p, k, e in zip(phi, fr["K"], err))
            print(f"{tag} {nm:10s} phi deg : K_I MPa sqrt(m) (vs exact): {rows}  [{time.time() - t1:.0f} s]", flush=True)
            good = (abs(fr["sigma_nom"] - SIG) < 1e-6 * SIG and np.all(np.abs(err) < TOL_STATION)
                    and fr["path_spread"] < 0.02)
            check(tag, good, f"{nm:10s} K_I at all {len(err)} stations within {np.abs(err).max() * 100:.2f} % of the "
                             f"exact {'value' if name == 'penny' else 'curve'} (tolerance {TOL_STATION * 100:g} %); "
                             f"nominal stress {fr['sigma_nom']:.4f} MPa; rings {fr['path_spread'] * 100:.2f} % apart")
            ends = [int(np.argmin(np.abs(phi - 0.0))), int(np.argmin(np.abs(phi - 90.0)))]
            check(tag, all(abs(phi[e] - p) < 0.5 for e, p in zip(ends, (0.0, 90.0)))
                  and all(abs(err[e]) < TOL_STATION for e in ends),
                  f"{nm:10s} axis ends: phi {phi[ends[0]]:.2f} deg K_I {fr['K'][ends[0]]:.4f} (exact "
                  f"{Kx[ends[0]]:.4f}, {err[ends[0]] * 100:+.2f} %), phi {phi[ends[1]]:.2f} deg K_I "
                  f"{fr['K'][ends[1]]:.4f} (exact {Kx[ends[1]]:.4f}, {err[ends[1]] * 100:+.2f} %)")
            if name == "penny":
                sp = (fr["K"].max() - fr["K"].min()) / fr["K"].mean()
                dk = (fr["K_opening"] - fr["K_mean"]) / fr["K_mean"]
                check(tag, sp < TOL_UNIFORM and abs(dk) < 0.05,
                      f"{nm:10s} K_I uniform along the front within {sp * 100:.2f} % (limit {TOL_UNIFORM * 100:g} %); "
                      f"from the crack opening {fr['K_opening']:.4f} ({dk * 100:+.2f} % of the J mean {fr['K_mean']:.4f})")
        if len(got) >= 2:
            K = np.array([np.asarray(v["K"]) for v in got.values()])
            spread = float((np.ptp(K, axis=0) / K.max(axis=0)).max())
            check("CF3", spread < TOL_AGREE, f"{tag} the {len(got)} solvers agree within {spread * 100:.3f} % at every "
                                             "station")
            status, vnames, vrows, worst = solvers.verdict(st, res)
            check("CF3", status == "verified", f"{tag} study verdict {status.upper()} on {vnames} (largest difference "
                                               f"{worst * 100:.3f} %; outputs: {', '.join(k for k, _v, _s in vrows)})")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
