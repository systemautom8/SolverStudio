"""Curved targets (close-out B11, user 2026-12-10: "illumination flat targets ..."): a target that is not flat is
split into patches of its own triangles (about 1 % of its area each); both light tracers count the light landing on
each patch. Exact answers (docs/research_illumination.md sections 4, 5 and 5e):
  K1 black hollow sphere, inner radius 500 mm (icosphere, 5120 triangles), a 1000 lm point lamp off centre at
     (150, -100, 80) mm: the light on a patch = I x the solid angle of its triangles seen from the lamp, I = lumens /
     4 pi cd (BIPM: lm = cd sr, a sphere subtends 4 pi sr). The triangle solid angles (Van Oosterom - Strackee) are
     checked here against Gauss quadrature of the inverse-square law E = I cos(theta) / d^2 over every triangle.
     All the light lands on the wall: 1000 lm.
  K2 the same sphere with a matte wall of reflectance 0.8 (an integrating sphere without ports): the light landing on
     the wall in total = Phi / (1 - rho) = 5000 lm (Labsphere EQ. 9-10 with f = 0) - true of any closed enclosure.
     On a true sphere the reflected part spreads evenly (Labsphere EQ. 12: the wall radiance does not depend on where
     the light first lands): E = E_direct + Phi rho / (A (1 - rho)); reported, not checked (an icosphere is not a
     true sphere).
  K3 a solid dome, radius 300 mm, under a parallel beam straight down from an 800 x 800 mm face, 1000 lm: the light on
     a patch = E_beam x its area projected on the beam's plane, E_beam = lumens / beam area (a convex shape does not
     shade itself).
Checked for each tracer: the total on the target within max(0.5 %, 4 SE), the patch-by-patch RMS of (value - exact) /
its standard error below 1.3 (pure noise = 1; K1, K3), and the two tracers' verdict "verified". Mitsuba's side is the
light loop on Mitsuba's ray tracing (illum_jit): its plane meter cannot read a curved target.
    python tests/bench_illum_curved.py [--mitsuba=gpu|cpu]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.stdout.reconfigure(encoding="utf-8")

import illum_shapes as sh  # noqa: E402

DEVICE = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mitsuba=")), "auto")
NPHOT = 4_000_000
LAMP = np.array([150.0, -100.0, 80.0])


def quad_solid_angle(p, a, b, c, levels=2):
    """Solid angle by the inverse-square law: sum over sub-triangles of (r . n) / |r|^3 dA, 7-point Gauss rule."""
    w = np.array([0.225, 0.13239415278851, 0.13239415278851, 0.13239415278851, 0.12593918054483,
                  0.12593918054483, 0.12593918054483])
    l1 = np.array([1 / 3, 0.05971587178977, 0.47014206410511, 0.47014206410511, 0.79742698535309,
                   0.10128650732346, 0.10128650732346])
    l2 = np.array([1 / 3, 0.47014206410511, 0.05971587178977, 0.47014206410511, 0.10128650732346,
                   0.79742698535309, 0.10128650732346])
    tris = [(a, b, c)]
    for _ in range(levels):
        nxt = []
        for A, B, C in tris:
            ab, bc, ca = 0.5 * (A + B), 0.5 * (B + C), 0.5 * (C + A)
            nxt += [(A, ab, ca), (B, bc, ab), (C, ca, bc), (ab, bc, ca)]
        tris = nxt
    tot = np.zeros(len(a))
    for A, B, C in tris:
        cr = np.cross(B - A, C - A)
        area = 0.5 * np.linalg.norm(cr, axis=1)
        n = cr / (2 * area)[:, None]
        for wi, u, v in zip(w, l1, l2):
            q = (1 - u - v) * A + u * B + v * C
            r = q - p
            d = np.linalg.norm(r, axis=1)
            tot += wi * area * np.abs(np.einsum("ij,ij->i", r, n)) / d ** 3
    return tot


def check(tag, sc, tg, res, exact_cells=None, exact_total=None):
    ok = True
    for r in res:
        f, s = r.target_flux[0], r.target_se[0]
        nm = "ours" if r is res[0] else f"Mitsuba loop ({r.device})"
        line = f"   {tag} {nm}: on the target {f:.3f} +- {s:.3f} lm"
        if exact_total is not None:
            g1 = abs(f - exact_total) <= max(0.005 * exact_total, 4 * s)
            ok &= g1
            line += f" (exact {exact_total:.3f}, {(f / exact_total - 1) * 100:+.3f} %) {'ok' if g1 else 'FAIL'}"
        if exact_cells is not None:
            z = (r.maps[0].ravel() - exact_cells) / r.maps_se[0].ravel()
            rms = float(np.sqrt(np.mean(z[np.isfinite(z)] ** 2)))
            g2 = rms < 1.3
            ok &= g2
            line += f"; {tg.nu} patches, RMS z {rms:.3f} {'ok' if g2 else 'FAIL'}"
        print(line, flush=True)
    return ok


def run(sc, nphot=NPHOT):
    from solverstudio.modules.optics import illum_trace as T, illum_mitsuba as MI
    return [T.run(sc, nphot, seed=1, record_paths=0), MI.run(sc, nphot, seed=1, device=DEVICE)]


def sphere_case(tag, rho):
    from solverstudio.modules.optics import illum_model as M, illum_scene as S
    m = sh.Model()
    sh.sphere_shell(m, "Sphere", (0, 0, 0), 500.0, 520.0, level=4)
    st = M.IllumStudy(name=tag)
    st.sources = [M.LightSource("Lamp", "point", 1000.0, [], list(LAMP))]
    st.targets = [M.Target("Wall", [m.face("Sphere", "in")])]
    if rho > 0:
        st.diffuse = [M.SurfaceSet("Wall", "diffuse", [m.face("Sphere", "in")], rho, M.CUSTOM)]
    N_, Tr, F, FB, Bd, names = m.arrays()
    sc = S.build(N_, Tr, F, FB, Bd, st, names)
    return sc, sc.targets[0]


def main():
    from solverstudio.modules.optics import illum_model as M
    ok = True
    # ---- K1 black sphere
    sc, tg = sphere_case("K1", 0.0)
    assert tg.curved, "the sphere wall should be a curved target"
    P, T = sc.nodes, sc.tris[tg.tris_idx]
    a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    om = sh.tri_solid_angle(LAMP, a, b, c)
    omq = quad_solid_angle(LAMP, a, b, c)
    dq = float(np.max(np.abs(om / omq - 1)))
    g0 = dq < 1e-6 and abs(om.sum() / (4 * np.pi) - 1) < 1e-9
    ok &= g0
    print(f"   K1 triangle solid angles: largest difference from quadrature {dq:.2e}; sum / 4 pi = "
          f"{om.sum() / (4 * np.pi):.12f}  {'ok' if g0 else 'FAIL'}", flush=True)
    ex = 1000.0 / (4 * np.pi) * np.bincount(tg.tri_cell, weights=om, minlength=tg.nu)
    res = run(sc)
    ok &= check("K1", sc, tg, res, exact_cells=ex, exact_total=1000.0)
    st, _n, _r = M.verdict(sc, res)
    ok &= st == "verified"
    print(f"K1 black sphere, off-centre lamp: verdict {st}  {'PASS' if ok else 'FAIL'}", flush=True)
    # ---- K2 integrating sphere
    ok2 = True
    rho = 0.8
    sc, tg = sphere_case("K2", rho)
    res = run(sc)
    ok2 &= check("K2", sc, tg, res, exact_total=1000.0 / (1 - rho))
    true_sphere = ex + 1000.0 * rho / (1 - rho) * tg.cov.ravel() / tg.area
    for r in res:
        dev = float(np.max(np.abs(r.maps[0].ravel() / true_sphere - 1)))
        print(f"   K2 {r.solver}: largest patch difference from the true-sphere formula {dev * 100:.2f} % (info)")
    st, _n, _r = M.verdict(sc, res)
    ok2 &= st == "verified"
    print(f"K2 integrating sphere rho 0.8: verdict {st}  {'PASS' if ok2 else 'FAIL'}", flush=True)
    ok &= ok2
    # ---- K3 dome under a parallel beam
    ok3 = True
    from solverstudio.modules.optics import illum_scene as S
    m = sh.Model()
    sh.dome(m, "Dome", (0, 0, 0), 300.0)
    sh.box(m, "Panel", (-400, -400, 600), (800, 800, 20))
    st_ = M.IllumStudy(name="K3")
    st_.sources = [M.LightSource("Sun", "beam", 1000.0, [m.face("Panel", "-z")], [0, 0, 0])]
    st_.targets = [M.Target("Dome", [m.face("Dome", "dome")])]
    N_, Tr, F, FB, Bd, names = m.arrays()
    sc = S.build(N_, Tr, F, FB, Bd, st_, names)
    tg = sc.targets[0]
    P, T = sc.nodes, sc.tris[tg.tris_idx]
    a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    proj = 0.5 * np.abs(np.cross(b - a, c - a)[:, 2])
    E = 1000.0 / (800.0 * 800.0)
    ex3 = E * np.bincount(tg.tri_cell, weights=proj, minlength=tg.nu)
    res = run(sc)
    ok3 &= check("K3", sc, tg, res, exact_cells=ex3, exact_total=float(ex3.sum()))
    st, _n, _r = M.verdict(sc, res)
    ok3 &= st == "verified"
    print(f"K3 dome under a parallel beam: exact {ex3.sum():.4f} lm (pi R^2 E = {np.pi * 300 ** 2 * E:.4f} for a true "
          f"hemisphere); verdict {st}  {'PASS' if ok3 else 'FAIL'}", flush=True)
    ok &= ok3
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
