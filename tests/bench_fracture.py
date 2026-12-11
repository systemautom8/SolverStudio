"""Fracture mechanics (structural/fracture.py): J-integral and K_I against handbook solutions.

Steel E 200 GPa, nu 0.3, remote tension 100 MPa. The crack lies in a symmetry plane; only one side is modelled.
The reference formulas were read from en.wikipedia.org/wiki/Stress_intensity_factor on 2026-12-07 (which cites
Rooke & Cartwright, Compendium of Stress Intensity Factors, HMSO 1976; Anderson, Fracture Mechanics, CRC 2005):
    FR1  centre crack 2a in a strip of width 2b under tension, plane strain (quarter model, a/b = 0.3, h/b = 2):
             K_I = s sqrt(pi a) (1 - a/(2b) + 0.326 (a/b)^2) / sqrt(1 - a/b)
    FR2  edge crack a in a strip of width b under tension, plane strain (half model, a/b = 0.3, h/b = 2):
             K_I = s sqrt(pi a) (1.122 - 0.231 (a/b) + 10.55 (a/b)^2 - 21.71 (a/b)^3 + 30.382 (a/b)^4)
             (valid for h/b >= 0.5, a/b <= 0.6)
    FR3  penny-shaped crack of radius a in a large body (eighth model, body 6 a wide and high - the finite size
         raises K by about 1 %, so the tolerance is one-sided generous):
             K_I = (2 / pi) s sqrt(pi a)        (exact for an infinite body)
Checked for every static solver: K_I from the J-integral within 2 % (FR1, FR2) / 3 % (FR3) of the formula; J on the
inner and the outer ring within 2 % of each other (path independence); K_I from the crack-face opening within 5 %
of the J-based value (independent estimate); the solvers agree within 0.5 %. FR3 also: K_I uniform along the curved
front within 3 %.
FR4  no solver: the exact plane-strain crack-tip displacement field of a given K_I is put on the FR1 mesh as nodal
     displacements - the J-integral must return K_I^2 (1 - nu^2) / E within 1 % (a test of the integration alone).
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, fracture  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "fracture")
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
E, NU, SIG = 200000.0, 0.3, 100.0


def strip(tag, a, b, h, B, size):
    """Two boxes side by side, imprinted: the bottom of the first is the crack face, of the second the ligament.
    x: 0..b (crack from x = 0 to a), y: 0..h (crack plane y = 0), z: 0..B."""
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True,
           "dims": {"parts": [{"kind": "box", "p0": [0, 0, 0], "size": [a, h, B]},
                              {"kind": "box", "p0": [a, 0, 0], "size": [b - a, h, B]}]}}
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, tag, "geometry"))
    f = tess.find_face
    crack = {"faces": [f([a / 2, 0, B / 2])], "ligament": [f([(a + b) / 2, 0, B / 2])], "radius": 0.0,
             "state": "plane_strain"}
    top = [f([a / 2, h, B / 2]), f([(a + b) / 2, h, B / 2])]
    zf = [f([a / 2, h / 2, 0]), f([(a + b) / 2, h / 2, 0]), f([a / 2, h / 2, B]), f([(a + b) / 2, h / 2, B])]
    return geo, tess, crack, top, zf, f


def mesh_with_front(geo, tess, crack, size, tag):
    g = dict(geo, refine=fracture.refinement(tess, crack))
    return mesher.run_mesher(g, "mesh2", size, 0.4, os.path.join(OUT, tag, "mesh"))


def tip_field(P, K, tip, kappa, mu):
    """Plane-strain mode-I near-tip displacements for a crack along -x from `tip`, crack plane y = 0."""
    x, y = P[:, 0] - tip[0], P[:, 1] - tip[1]
    r, th = np.hypot(x, y), np.arctan2(y, x)
    c = K / (2 * mu) * np.sqrt(r / (2 * np.pi))
    u = np.zeros_like(P)
    u[:, 0] = c * np.cos(th / 2) * (kappa - 1 + 2 * np.sin(th / 2) ** 2)
    u[:, 1] = c * np.sin(th / 2) * (kappa + 1 - 2 * np.cos(th / 2) ** 2)
    return u


def main(which=None):
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def run_case(tag, st, m, K_ref, tol, label, skip=()):
        names = [n for n in solvers.available_for(st) if (not which or n in which) and n not in skip]
        if len(names) < 2 and not which:
            check(tag, False, f"only {names} available - two solvers are required")
        got = {}
        for name in names:
            r = solvers.run(name, st, m, os.path.join(OUT, tag, name))
            fr = fracture.evaluate(m, r.disp, st)
            got[name] = fr
            e = (fr["K_mean"] - K_ref) / K_ref * 100
            dk = (fr["K_opening"] - fr["K_mean"]) / fr["K_mean"] * 100
            check(tag, abs(e) < tol and fr["path_spread"] < 0.02 and abs(dk) < 5.0,
                  f"{name:10s} K_I {fr['K_mean']:.4f} MPa sqrt(m) ({label} {K_ref:.4f}, {e:+.2f} %), J {fr['J_mean']:.5f} N/mm, "
                  f"inner ring {fr['path_spread'] * 100:.2f} % apart, from the crack opening {fr['K_opening']:.4f} ({dk:+.2f} %)")
        if len(got) >= 2:
            v = [g["K_mean"] for g in got.values()]
            check(tag, (max(v) - min(v)) / max(v) < 0.005, f"solvers agree within {(max(v) - min(v)) / max(v) * 100:.4f} %")
        return got

    # ---- FR1 centre crack (quarter model) and FR4 on its mesh
    a, b, h, B = 6.0, 20.0, 40.0, 2.0
    geo, tess, crack, top, zf, f = strip("FR1", a, b, h, B, 2.0)
    m = mesh_with_front(geo, tess, crack, 2.0, "FR1")
    g = fracture.geometry(m, crack)
    r2 = fracture.default_radius(g)
    print(f"FR1 mesh: {len(m.nodes):,} nodes, {len(m.tets):,} elements; front {g['length']:.3g} mm, crack depth "
          f"{g['depth']:.3g} mm, J rings {0.3 * r2:.3g}-{0.6 * r2:.3g} and {0.6 * r2:.3g}-{r2:.3g} mm", flush=True)
    K0 = 30.0 / fracture.MPA_SQRT_M                       # MPa sqrt(mm)
    mu = E / (2 * (1 + NU))
    u = tip_field(m.nodes, K0, np.array([a, 0.0, 0.0]), 3 - 4 * NU, mu)
    st4 = model.StructStudy(type="static", material=MAT, crack=crack)
    fr = fracture.evaluate(m, u, st4)
    Jx = K0 ** 2 * (1 - NU ** 2) / E
    check("FR4", abs(fr["J_mean"] - Jx) / Jx < 0.01 and abs(fr["J_inner"] - Jx) / Jx < 0.01
          and len(fr["J"]) == 1 and abs(fr["K_opening"] - 30.0) / 30.0 < 0.02,
          f"exact tip field of K_I = 30 MPa sqrt(m): J {fr['J_mean']:.5f} / inner ring {fr['J_inner']:.5f} N/mm (exact "
          f"{Jx:.5f}), K_I from the opening {fr['K_opening']:.3f} (front shorter than the ring: mean value only)")
    st = model.StructStudy(name="FR1", type="static", material=MAT, crack=crack,
                           fixtures=[model.Fixture("fix_y", crack["ligament"]), model.Fixture("fix_x", [f([0, h / 2, B / 2])]),
                                     model.Fixture("fix_z", zf)],
                           loads=[model.Load("force", top, SIG * b * B, [0, 1, 0])])
    al = a / b
    K1 = SIG * math.sqrt(math.pi * a) * (1 - al / 2 + 0.326 * al ** 2) / math.sqrt(1 - al) * fracture.MPA_SQRT_M
    run_case("FR1", st, m, K1, 2.0, "Rooke & Cartwright")

    # ---- FR2 edge crack (half model; the far end is kept from drifting sideways by Fixed X on the loaded face)
    geo, tess, crack, top, zf, f = strip("FR2", a, b, h, B, 2.0)
    m = mesh_with_front(geo, tess, crack, 2.0, "FR2")
    st = model.StructStudy(name="FR2", type="static", material=MAT, crack=crack,
                           fixtures=[model.Fixture("fix_y", crack["ligament"]), model.Fixture("fix_x", top),
                                     model.Fixture("fix_z", zf)],
                           loads=[model.Load("force", top, SIG * b * B, [0, 1, 0])])
    K2 = SIG * math.sqrt(math.pi * a) * (1.122 - 0.231 * al + 10.55 * al ** 2 - 21.71 * al ** 3 + 30.382 * al ** 4) \
        * fracture.MPA_SQRT_M
    run_case("FR2", st, m, K2, 2.0, "handbook polynomial")

    # ---- FR3 penny-shaped crack, eighth model (quarter of the half space above the crack plane z = 0)
    a, R = 4.0, 24.0
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True,
           "dims": {"parts": [{"kind": "cylinder", "p0": [0, 0, 0], "axis": [0, 0, R], "r": a},
                              {"kind": "box", "p0": [-R, -R, 0], "size": [2 * R, 2 * R, R]}],
                    "clip": {"p0": [0, 0, 0], "size": [R, R, R]}}}
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "FR3", "geometry"))
    f = tess.find_face
    c45 = math.cos(math.pi / 4)
    crack = {"faces": [f([0.5 * a * c45, 0.5 * a * c45, 0])], "ligament": [f([0.6 * R, 0.6 * R, 0])], "radius": 0.0,
             "state": "plane_strain"}
    m = mesh_with_front(geo, tess, crack, 3.0, "FR3")
    f = m.find_face
    on = lambda ax, val: [int(q) for q in m.faces if np.allclose(m.nodes[m.face_nodes([q])][:, ax], val, atol=1e-6)]  # noqa: E731
    st = model.StructStudy(name="FR3", type="static", material=MAT, crack=crack,
                           fixtures=[model.Fixture("fix_z", crack["ligament"]), model.Fixture("fix_x", on(0, 0.0)),
                                     model.Fixture("fix_y", on(1, 0.0))],
                           loads=[model.Load("force", on(2, R), SIG * R * R, [0, 0, 1])])
    g = fracture.geometry(m, crack)
    print(f"FR3 mesh: {len(m.nodes):,} nodes, {len(m.tets):,} elements; front {g['length']:.4g} mm (quarter circle "
          f"{math.pi * a / 2:.4g}), faces x=0 {on(0, 0.0)}, y=0 {on(1, 0.0)}, top {on(2, R)}", flush=True)
    K3 = 2 / math.pi * SIG * math.sqrt(math.pi * a) * fracture.MPA_SQRT_M
    # Kratos is left out here only for run time (12 minutes for this 53 000-node model on 2026-12-07, when it gave
    # 7.1256 like the others); it is covered by FR1 and FR2.
    got = run_case("FR3", st, m, K3, 3.0, "infinite body", skip=() if which else ("Kratos",))
    for name, fr in got.items():
        inner = fr["K"][1:-1]                              # the end stations sit on the symmetry planes (half hats)
        sp = (inner.max() - inner.min()) / inner.mean()
        check("FR3", sp < 0.03, f"{name:10s} K_I along the curved front {inner.min():.4f}..{inner.max():.4f} MPa sqrt(m) "
              f"({sp * 100:.2f} % spread over {len(inner)} stations)")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
