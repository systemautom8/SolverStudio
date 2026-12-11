"""Mesh-convergence check (Richardson extrapolation + grid convergence index).

CV1 formula checks on manufactured sequences f(h) = f0 + C h^p:
    equal ratios (p = 2 and p = 1), unequal ratios (Celik's fixed-point form), exact recovery of p and f0, and the
    error band formula GCI = 1.25 |f1 - f2| / |f1| / (r^p - 1); oscillating, diverging and already-converged
    sequences are flagged and give no extrapolated value.
CV2 real study: steel cantilever 10 x 10 x 100 mm, 100 N on the tip, LINEAR (4-node) tetrahedra (CalculiX C3D4), which are far too
    stiff in bending and converge slowly - the case where a convergence check matters. CV2a: 5 / 3.33 / 2.22 mm (observed order 0.2: flagged "slowly converging", no extrapolation offered);
    CV2b: 1.8 / 1.2 / 0.8 mm (order ~1.6). Reference = the same model with 10-node tetrahedra at 2.5 mm (converged to 4 digits).
    Checks: the finest linear mesh is still several % off; the extrapolated value is closer to the reference than
    the finest mesh; the reported error band contains the true error; the summary says "not yet converged".
CV3 the same study with 10-node tetrahedra: the tip deflection is reported mesh-converged (band < 2 %) and the
    true error of the finest mesh lies inside the reported band. (Its last digits wobble instead of converging
    cleanly - the clamped edge is a singularity - so the conservative band 3 x the last change applies.)
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, convergence as cv  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "convergence")
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
GEO = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
KEY = "max displacement (mm)"


def formulas():
    ok = True
    for tag, p, hs in (("equal ratio 1.5, p 2", 2.0, [1.0, 1 / 1.5, 1 / 2.25]), ("equal ratio 2, p 1", 1.0, [1.0, 0.5, 0.25]),
                       ("unequal ratios 1.3 / 1.7, p 2", 2.0, [1.0, 1 / 1.3, 1 / 1.3 / 1.7]),
                       ("unequal ratios, p 3.2", 3.2, [1.0, 1 / 1.6, 1 / 1.6 / 1.25])):
        f0, C = 7.0, -0.8
        vals = [f0 + C * h ** p for h in hs]
        cells = [h ** -3 for h in hs]
        r = cv.richardson(vals, cells)
        r21 = hs[1] / hs[2]
        gci = 1.25 * abs(vals[2] - vals[1]) / abs(vals[2]) / (r21 ** p - 1)
        good = r["kind"] == "monotonic" and abs(r["order"] - p) < 1e-6 and abs(r["extrapolated"] - f0) < 1e-8 and \
            abs(r["gci"] - gci) < 1e-10
        ok &= good
        print(f"CV1 {tag:32s} order {r['order']:.6f}  extrapolated {r['extrapolated']:.8f} (exact {f0})  "
              f"band {r['gci'] * 100:.4f} %  {'PASS' if good else 'FAIL'}")
    for tag, vals, kind in (("oscillating", [1.0, 1.2, 1.1], "oscillating"), ("diverging", [1.0, 1.1, 1.3], "not converging"),
                            ("already converged", [2.0, 3.0, 3.0], "converged"),
                            ("same mesh three times", [1.0, 1.1, 1.15], "meshes not refined")):
        cells = [1000, 1000, 1000] if kind == "meshes not refined" else [1000, 3375, 11390]
        r = cv.richardson(vals, cells)
        good = r["kind"] == kind and (r["extrapolated"] is None or kind == "converged") and \
            (r["gci"] == 0.0 if kind == "converged" else abs(r["gci"] - 3 * abs(vals[2] - vals[1]) / abs(vals[2])) < 1e-12)
        ok &= good
        print(f"CV1 {tag:32s} flagged '{r['kind']}', band {r['gci'] * 100:.3g} %  {'PASS' if good else 'FAIL'}")
    # a very high apparent order must not shrink the band below the order-4 value
    hs = [1.0, 1 / 1.5, 1 / 2.25]
    vals = [1.0 + 0.5 * h ** 9 for h in hs]
    r = cv.richardson(vals, [h ** -3 for h in hs])
    cap = 1.25 * abs(vals[2] - vals[1]) / abs(vals[2]) / (1.5 ** 4 - 1)
    good = abs(r["order"] - 9) < 1e-5 and abs(r["gci"] - cap) < 1e-12
    ok &= good
    print(f"CV1 apparent order 9 -> band computed with order 4: {r['gci']:.3e} (expected {cap:.3e})  {'PASS' if good else 'FAIL'}")
    return ok


def study(quadratic):
    tess = mesher.run_mesher(GEO, "tess", 1.0, 0.3, os.path.join(OUT, "tess"))
    root, tip = tess.find_face([5, 5, 0]), tess.find_face([5, 5, 100])
    return model.StructStudy(type="static", material=MAT, quadratic=quadratic, fixtures=[model.Fixture("fixed", [root])],
                             loads=[model.Load("force", [tip], 100.0, [1, 0, 0])])


def real():
    ok = True
    st2 = study(True)
    mref = mesher.run_mesher(GEO, "mesh2", 2.5, 0.4, os.path.join(OUT, "ref"))
    ref = model.key_outputs(st2, solvers.run("scikit-fem", st2, mref, os.path.join(OUT, "ref_run")))[KEY]
    print(f"reference (10-node tetrahedra, 2.5 mm, {len(mref.nodes)} nodes): tip deflection {ref:.6f} mm "
          f"(beam theory with shear 0.2012 mm)")
    for tag, quad, base in (("CV2a linear tets, coarse ", False, 5.0), ("CV2b linear tets, finer  ", False, 1.8),
                            ("CV3  quadratic tets      ", True, 5.0)):
        # CalculiX for the linear cases: its C3D4 is a true linear element (scikit-fem always uses P2 displacements)
        res = cv.check(study(quad), GEO, os.path.join(OUT, f"{'quad' if quad else 'lin'}_{base}"), base,
                       solver="scikit-fem" if quad else "CalculiX")
        k, vals, r = next(x for x in res["rows"] if x[0] == KEY)
        status, text = cv.summary({"rows": [(k, vals, r)]})
        e_fine = abs(vals[-1] - ref) / ref
        e_ext = abs(r["extrapolated"] - ref) / ref if r["extrapolated"] is not None else float("nan")
        if quad:                  # converged: small band that contains the true error
            good = r["gci"] < 0.02 and e_fine <= r["gci"] and status == "converged"
        elif base == 5.0:         # far too coarse: flagged, no extrapolation offered, band contains the true error
            good = r["kind"] == "slowly converging" and r["extrapolated"] is None and e_fine > 0.10 and                 r["gci"] >= e_fine and status == "check" and "too coarse" in text
        else:                     # asymptotic range: extrapolation beats the finest mesh, band contains the true error
            good = r["kind"] == "monotonic" and r["order"] > 1.0 and e_fine > 0.02 and e_ext < 0.5 * e_fine and                 r["gci"] >= e_fine and status == "check"
        ok &= good
        print(f"{tag} cells {res['cells']}  tip {['%.5f' % v for v in vals]} mm  [{r['kind']}] order "
              f"{'-' if r['order'] is None else '%.2f' % r['order']}  extrapolated "
              f"{'none' if r['extrapolated'] is None else '%.5f' % r['extrapolated']}  true error: finest {e_fine * 100:.2f} %, "
              f"extrapolated {e_ext * 100:.2f} %; reported band {r['gci'] * 100:.2f} %  -> '{status}'  {'PASS' if good else 'FAIL'}")
        vm = next((x for x in res["rows"] if "von Mises" in x[0]), None)
        if vm:
            print(f"      max von Mises {['%.1f' % v for v in vm[1]]} MPa: {vm[2]['kind']}, band {vm[2]['gci'] * 100:.0f} %"
                  f" (the clamped edge is a stress singularity - it is expected to keep rising)")
    return ok


if __name__ == "__main__":
    ok = formulas()
    ok &= real()
    print("ALL PASS" if ok else "SOME FAIL")
    sys.exit(0 if ok else 1)
