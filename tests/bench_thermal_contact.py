"""Thermal contact resistance between parts (close-out B17, user 2026-12-10: "thermal contact resistance"): heat
flows across the interface of two parts with a temperature drop resistance x heat flux.

  R1 two blocks 10 x 10 x 10 mm stacked, k = 50 W/(m K) each, bottom face 0 degC, top face 100 degC, sides
     insulated, contact resistance R'' = 1e-4 m^2 K/W: 1-D series resistances, exact:
        q = dT / (L1/k1 + R'' + L2/k2) = 100 / (2e-4 + 1e-4 + 2e-4) = 2e5 W/m^2 (20 W through 1 cm^2),
        temperature 40 degC just below the interface, 60 degC just above (a 20 K drop)
  R2 the same with different metals (k 200 below, 15 above - aluminium on stainless) and R'' = 5e-5 m^2 K/W:
        q = 100 / (5e-5 + 5e-5 + 6.6667e-4) = 130434.8 W/m^2; 6.5217 degC below, 13.0435 degC above (6.52 K drop)
  R3 R'' -> 0 gives the bonded answer (50 degC at the interface), R'' large insulates (the heat flow -> 0)
on every solver that takes a contact resistance (scikit-fem: its own interface term; CalculiX: *GAP CONDUCTANCE on a
tied contact pair - the formulations are independent); verdict VERIFIED. The 1-D series formula is the definition of
the contact resistance (temperature drop = R'' x heat flux; SOLIDWORKS' "distributed" thermal resistance K m^2/W).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model as sm, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "bench_thermal_contact")


def mat(k):
    return materials.Material(f"k {k}", 7850, 200.0, 0.3, 0, 0, 0, k_wmk=k).to_dict()


def case(tag, k1, k2, R, check_T=True):
    g0 = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [-5, -5, 0], "size": [10, 10, 10]}, {"kind": "box", "p0": [-5, -5, 10], "size": [10, 10, 10]}]}}
    tess = mesher.run_mesher(dict(g0, fragment=True), "tess", 1.5, 0.5, os.path.join(OUT, tag, "tess"))
    b1, b2 = tess.bodies[:2]
    iface = [int(r[0]) for r in tess.interfaces]
    st = sm.StructStudy(name=tag, type="thermal", material=mat(k1), conductivity=k1, body_materials={str(b2): mat(k2)})
    st.connections = [{"face": f, "a": int(b1), "b": int(b2), "type": "resistance", "resistance": R} for f in iface]
    st.loads = [sm.Load("temperature", [tess.find_face([0, 0, 0], body=b1)], 0.0),
                sm.Load("temperature", [tess.find_face([0, 0, 20], body=b2)], 100.0)]
    est, geo = sm.effective_study(st, g0)
    mesh = mesher.run_mesher(geo, "mesh", 1.5, 0.5, os.path.join(OUT, tag, "mesh"))
    L = 0.01
    q = 100.0 / (L / k1 + R + L / k2)
    t_below, t_above = q * L / k1, 100.0 - q * L / k2
    names = solvers.available_for(est)
    ok = len(names) >= 2
    print(f"{tag}: k {k1} / {k2} W/(m K), R'' {R:g} m^2 K/W; exact q {q:.4f} W/m^2, {t_below:.4f} degC below, "
          f"{t_above:.4f} above; solvers {names}", flush=True)
    res = []
    for nm in names:
        r = solvers.run(nm, est, mesh, os.path.join(OUT, tag, nm))
        res.append(r)
        P = mesh.nodes
        T = np.asarray(r.temp, float)
        lo = (np.abs(P[:, 2] - 10.0) < 1e-6)
        # the two sides of the interface: nodes at z = 10 of body 1 and of body 2 (split: each side has its own)
        body_nodes = {bb: np.unique(mesh.tets[mesh.tet_body == bb].ravel()) for bb in (b1, b2)}
        n1 = np.intersect1d(np.nonzero(lo)[0], body_nodes[b1])
        n2 = np.intersect1d(np.nonzero(lo)[0], body_nodes[b2])
        T1, T2 = float(T[n1].mean()), float(T[n2].mean())
        heat = abs(float(r.heat)) if getattr(r, "heat", None) is not None else float("nan")
        Q = q * 1e-4                                       # W through 1 cm^2
        good = abs(heat / Q - 1) < 0.005
        if check_T:
            good &= abs(T1 - t_below) < 0.005 * 100 and abs(T2 - t_above) < 0.005 * 100
        ok &= good
        print(f"   {nm:10s} T below {T1:.4f} (exact {t_below:.4f}), above {T2:.4f} (exact {t_above:.4f}), heat flow "
              f"{heat:.5f} W (exact {Q:.5f}, {(heat / Q - 1) * 100:+.3f} %)  {'ok' if good else 'FAIL'}", flush=True)
    status = solvers.verdict(est, res)[0] if len(res) >= 2 else "single"
    ok &= status == "verified"
    print(f"   verdict {status}", flush=True)
    print(f"{tag} {'PASS' if ok else 'FAIL'}", flush=True)
    return ok


def main():
    ok = case("R1", 50.0, 50.0, 1e-4)
    ok &= case("R2", 200.0, 15.0, 5e-5)
    ok &= case("R3a", 50.0, 50.0, 1e-9)               # ~bonded: 50 degC at the interface
    ok &= case("R3b", 50.0, 50.0, 1.0, check_T=True)  # near-insulating: q = 100 / (1.0004) W/m^2
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
