"""Verification 3: external laminar flow past a sphere, Re = 100.

D = 20 mm, rho = 1000 kg/m^3, mu = 0.01 Pa s, U = 0.05 m/s along +X  ->  Re = 100.
Reference drag coefficient: Cd = 1.09 (Clift-Grace-Weber correlation
24/Re (1 + 0.15 Re^0.687) = 1.092; Johnson & Patel 1999 simulation 1.08-1.09).
Domain: 3 D upstream, 8 D downstream, 5 D to the sides (blockage 0.6 %).
Checks: Cd within 5 %, side force ~ 0 (symmetric steady wake).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import model, fluids, pipeline, results  # noqa: E402

WORK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "flow_sphere")


def main(level=5, layers=0):
    D, U, rho, mu = 0.020, 0.05, 1000.0, 0.01
    Re = rho * U * D / mu
    st = model.Study(name="sphere", type="external")
    st.geometry = model.Geometry(kind="sphere", dims={"r": 10})
    st.fluid = fluids.Fluid("test", rho, mu).to_dict()
    st.external = model.ExternalFlow(direction=[1, 0, 0], speed=U, upstream=3, downstream=8, sides=5)
    st.mesh.level = level
    st.mesh.boundary_layers = layers
    st.solve.max_iterations = 3000
    pl, res, job = pipeline.run_blocking(st, WORK)
    if not res.get("ok"):
        print("FAIL: run did not finish")
        return 1
    r = results.Results(WORK, st)
    goals = {k: v for k, v, _ in r.goal_table(pl)}
    cd = goals["Drag coefficient Cd (frontal area)"]
    A_exact = np.pi * D ** 2 / 4 * 1e6
    cd_exact_area = goals["Drag force"] / (0.5 * rho * U ** 2 * np.pi * D ** 2 / 4)
    f = r.forces()["total"]
    cd_ref = 24 / Re * (1 + 0.15 * Re ** 0.687)
    e = (cd_exact_area - cd_ref) / cd_ref * 100
    side = float(np.hypot(f[1], f[2]) / abs(f[0]))
    print(f"cells {r.n_cells:,}   iterations {r.iterations}   Re {Re:.0f}")
    print(f"frontal area from tessellation {pl['Aref_mm2']:.2f} mm2 (exact {A_exact:.2f})")
    print(f"Cd  solver {cd_exact_area:.4f} (GUI value {cd:.4f})   reference {cd_ref:.4f}   error {e:+.1f} %")
    print(f"side force / drag {side:.4f}")
    ok = abs(e) < 5 and side < 0.02
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
