"""Electric study benchmarks (solved by all thermal solvers through the exact conduction analogy).

V1 copper bar 10 x 10 x 100 mm, sigma 5.8e7 S/m, 1 V end to end: R = L / (sigma A) = 1.72414e-5 ohm.
V2 same bar, 1 V at one end, 1000 A into the other: potential drop = I R = 0.0172414 V.
V3 dielectric slab 100 x 100 x 2 mm, eps_r 4, 0 / 100 V on the large faces: C = eps0 eps_r A / d = 177.084 pF.
V4 SOLIDWORKS library: thermal conductivity read back for 1060 alloy (ships as 200 W/m K? - printed, must be > 0).
Tolerance 0.5 % (the fields are linear, so the elements are exact up to round-off).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "electric")
MAT = materials.Material("cu", 8900, 110.0, 0.34, 0, 0, 0).to_dict()


def main():
    ok = True
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0},
                          "mesh2", 4.0, 0.5, os.path.join(OUT, "bar"))
    a, b = m.find_face([0, 0, 0]), m.find_face([0, 0, 100])
    R = 0.1 / (5.8e7 * 1e-4)
    cases = [("V1", [model.Load("voltage", [a], 0.0), model.Load("voltage", [b], 1.0)], "resistance (ohm)", R),
             ("V2", [model.Load("voltage", [a], 0.0), model.Load("current", [b], 1000.0)], "max potential (V)", 1000 * R)]
    for tag, loads, key, exact in cases:
        st = model.StructStudy(type="electric", material=MAT, elec_mode="dc", sigma=5.8e7, loads=loads)
        res = []
        for name in solvers.available_for(st):
            r = solvers.run(name, st, m, os.path.join(OUT, f"{tag}_{name}"))
            v = model.key_outputs(st, r).get(key)
            e = (v - exact) / exact * 100 if v is not None else float("nan")
            good = v is not None and abs(e) < 0.5
            ok &= good
            res.append(r)
            print(f"{tag} {name:10s} {key} {v:.6g} (exact {exact:.6g}, {e:+.4f} %)  {'PASS' if good else 'FAIL'}")
        status, _, _ = solvers.verdict(st, res)[:3] if isinstance(solvers.verdict(st, res), tuple) else (None, 0, 0)
        print(f"{tag} verdict {status}")
        ok &= status == "verified"
    m3 = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 100, "y": 100, "z": 2}, "scale_to_mm": 1.0},
                           "mesh2", 10.0, 0.5, os.path.join(OUT, "slab"))
    lo, hi = m3.find_face([0, 0, 0]), m3.find_face([0, 0, 2])
    C = model.EPS0 * 4 * 0.01 / 0.002 * 1e12
    st = model.StructStudy(type="electric", material=MAT, elec_mode="electrostatic", eps_r=4.0,
                           loads=[model.Load("voltage", [lo], 0.0), model.Load("voltage", [hi], 100.0)])
    res = []
    for name in solvers.available_for(st):
        r = solvers.run(name, st, m3, os.path.join(OUT, f"V3_{name}"))
        v = model.key_outputs(st, r).get("capacitance (pF)")
        e = (v - C) / C * 100
        good = abs(e) < 0.5
        ok &= good
        res.append(r)
        print(f"V3 {name:10s} capacitance {v:.6g} pF (exact {C:.6g}, {e:+.4f} %)  {'PASS' if good else 'FAIL'}")
    status = solvers.verdict(st, res)[0]
    print(f"V3 verdict {status}")
    ok &= status == "verified"
    from solverstudio.core import sw_materials
    mats, _ = sw_materials.load()
    have = [x for x in mats if x.k_wmk > 0]
    al = [x for x in mats if x.name.strip().lower() == "1060 alloy"]
    print(f"V4 {len(have)} of {len(mats)} library materials carry a conductivity; 1060 alloy: "
          f"{al[0].k_wmk if al else 'not found'} W/m K  {'PASS' if have else 'FAIL'}")
    ok &= bool(have)
    ok &= magnetic()
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1




def magnetic():
    """M1 iron bar 10 x 10 x 100 mm, mu_r 2000, MMF 100 A-turns end to end:
    R = L / (mu0 mu_r A) = 0.1 / (1.25664e-6 * 2000 * 1e-4) = 397 887 A/Wb, flux = 2.51327e-4 Wb."""
    ok = True
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0},
                          "mesh2", 4.0, 0.5, os.path.join(OUT, "bar"))
    a, b = m.find_face([0, 0, 0]), m.find_face([0, 0, 100])
    Rex = 0.1 / (model.MU0 * 2000 * 1e-4)
    st = model.StructStudy(type="electric", material=MAT, elec_mode="magnetic", mu_part=2000.0,
                           loads=[model.Load("voltage", [a], 0.0), model.Load("voltage", [b], 100.0)])
    res = []
    for name in solvers.available_for(st):
        r = solvers.run(name, st, m, os.path.join(OUT, f"M1_{name}"))
        v = model.key_outputs(st, r)["reluctance (A/Wb)"]
        e = (v - Rex) / Rex * 100
        good = abs(e) < 0.5
        ok &= good
        res.append(r)
        print(f"M1 {name:10s} reluctance {v:.6g} A/Wb (exact {Rex:.6g}, {e:+.4f} %)  {'PASS' if good else 'FAIL'}")
    st_ = solvers.verdict(st, res)[0]
    print("M1 verdict", st_)
    return ok and st_ == "verified"


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "magnetic":
    sys.exit(0 if magnetic() else 1)


if __name__ == "__main__" and len(sys.argv) == 1:
    sys.exit(main())
