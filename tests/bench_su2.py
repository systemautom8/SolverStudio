"""SU2 benchmarks (independent second CFD solver for FlowStudio studies).

S1 sphere Re = 100 (the FlowStudio external-flow open item): D = 20 mm, rho = 1000, mu = 0.01, U = 0.05 m/s;
   domain 3 D up / 8 D down / 5 D sides (as verify_sphere). Reference Cd = 1.09 (Clift; Fornberg 1.085).
   OpenFOAM/snappy gave 1.24 on this case.
S2 laminar pipe Re = 50 (FlowStudio verify_pipe): developed dp/dz = 32 mu U / D^2 = 160 Pa/m.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import model as fm, fluids, case, pipeline  # noqa: E402
from solverstudio.modules.cfd import su2  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "su2")


def sphere(level=5):
    st = fm.Study(name="sphere", type="external")
    st.geometry = fm.Geometry(kind="sphere", dims={"r": 10})
    st.fluid = fluids.Fluid("test", 1000.0, 0.01).to_dict()
    st.external = fm.ExternalFlow(direction=[1, 0, 0], speed=0.05, upstream=3, downstream=8, sides=5)
    st.mesh.level = level
    wd = os.path.join(OUT, f"sphere_L{level}")
    surf = pipeline.surface(st, wd)
    pl = case.plan(st, surf)
    print(su2.make_mesh(st, pl, wd), flush=True)
    su2.write_cfg(st, pl, wd, iters=3000)
    t = su2.run(wd, threads=16)
    h, n = su2.history(wd)
    keys = [k for k in h if "CD" in k.upper() or "FORCE" in k.upper() or "DRAG" in k.upper()]
    print({k: h[k] for k in keys}, f"{n} iterations, {t:.0f} s")
    q = 0.5 * 1000 * 0.05 ** 2 * math.pi * 0.01 ** 2
    cd = h.get("CD", float("nan"))
    fx = h.get("FORCE_X", float("nan"))
    e = (cd - 1.087) / 1.087 * 100
    print(f"S1 SU2 Cd {cd:.4f}  (force-based {fx / q if np.isfinite(fx) else float('nan'):.4f})  reference 1.085-1.09 "
          f"(Fornberg 1988, Clift et al.), {e:+.2f} %  {'PASS' if abs(e) < 2 else 'FAIL'}")
    return cd


if __name__ == "__main__" and not (len(sys.argv) > 1 and sys.argv[1] == "pipe"):
    _cd = sphere(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
    sys.exit(0 if abs(_cd - 1.087) / 1.087 < 0.02 else 1)


def pipe(h=0.4, threads=8):        # 0.57 x OpenFOAM's cell, coarser than the window's 0.40 x; 0.6 mm gives +7.3 %
    import pyvista as pv
    st = fm.Study(name="pipe", type="internal")
    st.geometry = fm.Geometry(kind="cylinder", dims={"r": 5, "h": 200})
    st.fluid = fluids.Fluid("test", 1000.0, 0.01).to_dict()
    st.mesh.level = 4
    wd = os.path.join(OUT, f"pipe_h{h}")
    tess = pipeline.tessellate(st, wd)
    st.boundaries = [fm.Boundary("inlet_velocity", [tess.find_face([0, 0, 0])], 0.05, "Inlet"),
                     fm.Boundary("outlet_pressure", [tess.find_face([0, 0, 200])], 0.0, "Outlet")]
    surf = pipeline.surface(st, wd, tess)
    pl = case.plan(st, surf)
    print(su2.make_mesh(st, pl, wd, h_surf=h), flush=True)
    t = su2.run_calibrated(st, pl, wd, surf, threads=threads, on_line=lambda l: print(l) if "calibration" in l else None)
    h, n = su2.history(wd)
    print({k: v for k, v in h.items() if "Press" in k or "Massflow" in k}, f"{n} it, {t:.0f} s")
    g = pv.read(os.path.join(wd, "flow.vtu"))
    g.points *= 1000.0
    def sec(z):
        s = g.slice(normal=[0, 0, 1], origin=[0, 0, z]).compute_cell_sizes(length=False, volume=False)
        pc = s.point_data_to_cell_data()["Pressure"]
        return float((pc * s["Area"]).sum() / s["Area"].sum())
    dpdz = (sec(80) - sec(180)) / 0.1
    e = (dpdz - 160) / 160 * 100
    print(f"S2 SU2 developed dp/dz {dpdz:.2f} Pa/m (theory 160.00, {e:+.2f} %)  {'PASS' if abs(e) < 5 else 'FAIL'}")
    return dpdz


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "pipe":
    _g = pipe()
    sys.exit(0 if abs(_g - 160) / 160 < 0.05 else 1)
