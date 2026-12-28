"""Where the stress has no finite value (structural/hotspot.py), without a solver: angles against the wedge's own equation,
edges found on small meshes, the stress read away from them.

  H1  the exponent of a corner, from the general plane solution (Kolosov / Muskhelishvili: phi = a z^lambda, psi = b z^lambda) with
      the conditions of the two faces as a 4 x 4 determinant. 270 degrees, free faces: 0.544483736782464 and 0.908529189846099
      (O. A. Gonzalez-Estrada et al., arXiv:1203.1278, 2012, section 5.2, https://arxiv.org/pdf/1203.1278, opened 2026-12-25).
      Limit 1e-9: both are roots of the same equation, only the arithmetic differs.
  H2  every angle of the table LIMIT_ANGLE: 1.5 degrees below it no root lambda < 1, 1.5 degrees above it one (Poisson's ratio 0.3)
  H3  edges on small meshes: an L-bracket's inner corner and the outline of its clamp are found, its outer edges, a hole, a symmetry
      plane, one held face in two pieces are not; a roller patch on a flat face is; the same on 27-node bricks
  H4  reading a field at given points: exact for a linear field, error falling four-fold per halving for a curved one (limit: between
      3 and 5.5)
  H5  the made-up stress r^(lambda - 1) of an inner corner on three meshes: the highest node grows by 1.5^0.4555 = 1.20 each time,
      the value read away from the corner settles within 1 % of the exact one
Limits written before the first run (2026-12-25)."""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
import tet_lattice as tl  # noqa: E402
from solverstudio.modules.structural import hotspot, model  # noqa: E402

OUT = os.path.join(HERE, "_out", "hotspot")
OK = [True]


def check(tag, good, text):
    OK[0] &= bool(good)
    print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)


# ---------------------------------------------------------------- the wedge
def wedge(lam, angle, one, two, nu=0.3):
    """Determinant of the four conditions on the faces theta = 0 and theta = angle for the exponent lam (r = 1)."""
    kappa = 3.0 - 4.0 * nu
    M = np.zeros((4, 4))
    for col, (a, b) in enumerate(((1, 0), (1j, 0), (0, 1), (0, 1j))):
        for row, (th, how) in enumerate(((0.0, one), (math.radians(angle), two))):
            z = lambda q, th=th: np.exp(1j * q * th)                      # z^q; Python's own power jumps at 180 degrees
            p1, p2 = a * lam * z(lam - 1), a * lam * (lam - 1) * z(lam - 2)
            u = kappa * a * z(lam) - z(1) * np.conj(p1) - np.conj(b * z(lam))
            u = u * z(-1)                                                # u_r + i u_theta (times 2 mu)
            s = p1 + np.conj(p1) + z(2) * (z(-1) * p2 + b * lam * z(lam - 1))                         # s_tt + i s_rt
            M[2 * row:2 * row + 2, col] = {"free": (s.real, s.imag), "normal": (u.imag, s.imag), "slide": (u.real, s.real),
                                           "clamped": (u.real, u.imag)}[how]
    return float(np.linalg.det(M))


def roots(angle, one, two, lo=0.02, hi=0.9995, n=400):
    """Real exponents between lo and hi."""
    from scipy.optimize import brentq
    x = np.linspace(lo, hi, n)
    f = [wedge(v, angle, one, two) for v in x]
    return [brentq(wedge, x[k], x[k + 1], args=(angle, one, two), xtol=1e-14) for k in range(n - 1) if f[k] * f[k + 1] < 0]


def h1():
    got = roots(270.0, "free", "free")
    want = (0.544483736782464, 0.908529189846099)
    check("H1", len(got) == 2 and max(abs(g - w) for g, w in zip(got, want)) < 1e-9,
          f"270 degrees, free faces: lambda {', '.join(f'{g:.12f}' for g in got)}; published {want}")
    c = roots(90.0, "clamped", "free")
    check("H1", len(c) == 1 and 0.6 < c[0] < 0.8, f"clamped edge, 90 degrees, nu 0.3: lambda {c[0]:.4f}: the stress grows by "
          f"{1.5 ** (1 - c[0]):.3f} each time the elements get 1.5 times smaller")


def h2():
    for (one, two), limit in hotspot.LIMIT_ANGLE.items():
        lo, hi = 20.0, 200.0
        below = [a for a in np.arange(20.0, limit - 1.5, 5.0).tolist() + [limit - 1.5] if roots(a, one, two)]
        above = roots(limit + 1.5, one, two)
        if (one, two) == ("clamped", "free"):                       # (this limit alone depends on nu)
            while hi - lo > 0.01:
                mid = 0.5 * (lo + hi)
                lo, hi = (lo, mid) if roots(mid, one, two) else (mid, hi)
            check("H2", abs(hi - limit) < 0.5, f"clamped - free, nu 0.3: no finite value from {hi:.2f} degrees on; table {limit:g}")
            continue
        check("H2", not below and above, f"{one} - {two}: none below {limit:g} degrees{f' BUT AT {below}' if below else ''}, "
              f"lambda {above[0] if above else float('nan'):.4f} just above")


# ---------------------------------------------------------------- edges on small meshes
def study(**fixtures):
    st = model.StructStudy(type="static", material={"E": 200.0, "nu": 0.3})
    st.fixtures = [model.Fixture(k, list(f)) for k, f in fixtures.items()]
    return st


def on(m, w, cause, test):
    """The flagged nodes with this cause are exactly the nodes with test(x, y, z)."""
    got = set(w["nodes"][w["node_cause"] == cause].tolist())
    want = {i for i, p in enumerate(m.nodes) if test(*p)}
    return got == want, len(got), len(want)


def bracket(n=4, quadratic=True, name="bracket"):
    x = np.linspace(0, 4, 2 * n + 1)
    m = tl.lattice(x, np.linspace(0, 2, n + 1), x, keep=lambda a, b, c: a < 2 or c < 2, quadratic=quadratic,
                   face_of=lambda c, v: 10 * (int(np.argmax(np.abs(v))) + 1) + (1 if v.max() > 0.5 else 0)
                   + (5 if (abs(c[0] - 2) < 1e-9 and abs(v[0]) > 0.5) or (abs(c[2] - 2) < 1e-9 and abs(v[2]) > 0.5) else 0))
    return tl.save(m, os.path.join(OUT, name + ".npz"))


def h3():
    e = 1e-9
    corner = lambda x, y, z: abs(x - 2) < e and abs(z - 2) < e                            # noqa: E731
    for quad in (True, False):
        m = bracket(4 if quad else 6, quad, f"bracket{quad:d}")
        w = hotspot.places(study(), m)
        good, n, want = on(m, w, hotspot.CORNER, corner)
        check("H3", good and len(w["nodes"]) == n, f"L-bracket, {'10' if quad else '4'}-node elements: {n} nodes on the inner corner "
              f"(of {want}), {len(w['nodes']) - n} elsewhere")
    m = bracket()
    ang = hotspot.edges(m)["angle"]
    check("H3", set(np.round(ang, 6)) == {90.0, 270.0}, f"angles through the material: {sorted(set(np.round(ang, 6)))} degrees")
    w = hotspot.places(study(fixed=[30]), m)                                   # face 30 = the bottom, z = 0
    good, n, want = on(m, w, hotspot.HELD, lambda x, y, z: abs(z) < e and (min(x, 4 - x) < e or min(y, 2 - y) < e))
    check("H3", good, f"bottom clamped: its outline is found ({n} of {want} nodes)")
    w = hotspot.places(study(fixed=[30], roller=[20]), m)                        # face 20 = the side y = 0 as symmetry plane
    good, n, want = on(m, w, hotspot.HELD, lambda x, y, z: abs(z) < e and (min(x, 4 - x) < e or abs(y - 2) < e))
    good2, n2, want2 = on(m, w, hotspot.CORNER, corner)
    check("H3", good and good2, f"with a symmetry plane at y = 0: only the free sides of the clamp ({n} of {want}), the inner corner "
          f"({n2} of {want2})")
    r = lambda P: np.stack([(5 + P[:, 0]) * np.cos(P[:, 1]), (5 + P[:, 0]) * np.sin(P[:, 1]), P[:, 2]], 1)      # noqa: E731
    for quad in (True, False):
        q = tl.lattice(np.linspace(0, 6, 7), np.linspace(0, math.pi / 2, 7), np.linspace(0, 2, 3), shape=r, curved=True,
                       quadratic=quad, face_of=lambda c, v: 1 if c[0] < 0.03 else 2 if c[1] < 0.03 else 3 if c[2] < 0.03 else
                       4 if c[2] > 1.97 else 5 if math.hypot(c[0], c[1]) < 8 and c[1] > c[0] else
                       6 if math.hypot(c[0], c[1]) < 8 else 7)
        q = tl.save(q, os.path.join(OUT, f"quarter{quad:d}.npz"))
        w = hotspot.places(study(fix_x=[1], fix_y=[2], fix_z=[3]), q)
        check("H3", not len(w["nodes"]), f"quarter of a plate with a hole (its face in two halves), three symmetry planes, "
              f"{'10' if quad else '4'}-node elements: {len(w['nodes'])} nodes flagged")
    # a flat plate, held square to itself on half of its lower face: the patch ends in the middle of a flat face
    side = lambda c, v: 1 if v[2] < -0.5 and c[0] < 2 else 2 if v[2] < -0.5 else 3 if v[2] > 0.5 else 4 + int(  # noqa: E731
        np.argmax(np.abs(v))) * 2 + int(v.max() > 0.5)
    p = tl.save(tl.lattice(np.linspace(0, 4, 9), np.linspace(0, 2, 5), np.linspace(0, 1, 3), face_of=side),
                os.path.join(OUT, "patch.npz"))
    w = hotspot.places(study(fix_z=[1]), p)
    good, n, want = on(p, w, hotspot.HELD, lambda x, y, z: abs(z) < e and abs(x - 2) < e)
    check("H3", good and len(w["nodes"]) == n, f"a face held on one half only: the line where the hold ends ({n} of {want} nodes)")
    w = hotspot.places(study(fix_z=[1, 2]), p)
    check("H3", not len(w["nodes"]), f"both halves held: {len(w['nodes'])} nodes flagged")
    # held along itself: no trouble at its square edges (the limits are 128.7 degrees across the edge, 90 along it), but where
    # the hold ends in the middle of the flat face
    w = hotspot.places(study(fix_x=[1, 2]), p)
    good = not len(w["nodes"])
    w = hotspot.places(study(fix_x=[1]), p)
    good2, n, want = on(p, w, hotspot.HELD, lambda x, y, z: abs(z) < e and abs(x - 2) < e)
    check("H3", good and good2, f"held along X only on a face that looks along Z: nothing at its outline, {n} of {want} nodes where "
          "the hold ends")
    h = bricks(4, 3, 4, keep=lambda x, y, z: x < 2 or z < 2)
    w = hotspot.places(study(), h)
    good, n, want = on(h, w, hotspot.CORNER, lambda x, y, z: abs(x - 2) < e and abs(z - 2) < e)
    check("H3", good and len(w["nodes"]) == n, f"the bracket on 27-node bricks: {n} of {want} nodes on the inner corner")


def bricks(nx, ny, nz, keep=lambda x, y, z: True):
    """Unit boxes as 27-node bricks, written and read as the program's own mesh file."""
    from solverstudio.core.mesher import MeshData
    ref = np.array([[i, j, k] for i in (-1, 1) for j in (-1, 1) for k in (-1, 1)]
                   + [[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if 0 in (i, j, k)], float)
    qref = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1], [0, -1], [1, 0], [0, 1], [-1, 0], [0, 0]], float)
    ids, H, Q, F = {}, [], [], []

    def node(p):
        return ids.setdefault(tuple(int(round(2 * v)) for v in p), len(ids))
    cells = [(i, j, k) for i in range(nx) for j in range(ny) for k in range(nz) if keep(i + .5, j + .5, k + .5)]
    for c in cells:
        mid = np.array(c) + 0.5
        H.append([node(mid + 0.5 * r) for r in ref])
    seen = {}
    for c in cells:
        for ax in range(3):
            for s in (-1, 1):
                seen.setdefault((ax, *(np.array(c) + 0.5 + 0.5 * s * np.eye(3)[ax])), []).append((c, s))
    for (ax, *mid), own in seen.items():
        if len(own) == 1:
            u, w = [a for a in range(3) if a != ax]
            Q.append([node(np.array(mid) + 0.5 * (r[0] * np.eye(3)[u] + r[1] * np.eye(3)[w])) for r in qref])
            F.append(1000 * (2 * ax + (own[0][1] > 0)) + int(round(2 * mid[ax])))
    P = np.array(sorted(ids, key=ids.get), float) / 2
    Q, F = np.array(Q), np.array(F)
    path = os.path.join(OUT, "bricks.npz")
    f = np.unique(F)
    np.savez_compressed(path, nodes=P, hexes=np.array(H), hex_body=np.ones(len(H), int), hex_ref=ref, quad_ref=qref, quads=Q,
                        quad_face=F, tris=np.vstack([Q[:, [0, 1, 2]], Q[:, [0, 2, 3]]]), tri_face=np.r_[F, F],
                        tets=np.zeros((0, 4), int), tet_body=np.zeros(0, int), face_body=np.stack([f, np.ones(len(f), int)], 1),
                        bodies=np.array([1]), body_names=np.array(["Body 1"]), interfaces=np.zeros((0, 3), int),
                        structured=np.array(True))
    return MeshData(path)


def h4():
    rng = np.random.default_rng(1)
    pts = rng.random((60, 3)) * [4, 2, 4]
    pts = pts[(pts[:, 0] < 1.99) | (pts[:, 2] < 1.99)]
    f = lambda P: np.sin(P[:, 0]) * np.cos(0.7 * P[:, 1]) + 0.2 * P[:, 2] ** 2                  # noqa: E731
    err = []
    for n in (2, 4, 8):
        m = bracket(n, True, f"bracket_n{n}")
        lin = m.nodes @ [1.0, -2.0, 3.0]
        d = np.abs(hotspot.sample(m, lin, pts) - pts @ [1.0, -2.0, 3.0]).max()
        err.append(float(np.sqrt(np.mean((hotspot.sample(m, f(m.nodes), pts) - f(pts)) ** 2))))
        if n == 4:
            check("H4", d < 1e-9, f"linear field: largest error {d:.1e}")
    r = [a / b for a, b in zip(err, err[1:])]
    check("H4", all(3 < x < 5.5 for x in r), f"curved field, elements halved twice: error {', '.join(f'{x:.2e}' for x in err)}, "
          f"ratios {r[0]:.2f}, {r[1]:.2f}")
    h = bricks(4, 3, 4)
    p = rng.random((40, 3)) * [4, 3, 4]
    d = np.abs(hotspot.sample(h, h.nodes @ [1.0, -2.0, 3.0], p) - p @ [1.0, -2.0, 3.0]).max()
    check("H4", d < 1e-9, f"27-node bricks, linear field: largest error {d:.1e}")


def h5():
    from solverstudio.modules.structural.convergence import richardson
    s = 1 - 0.544483736782464
    ms, vs, ws = [], [], []
    for n in (4, 6, 9):
        m = bracket(n, True, f"bracket_s{n}")
        r = np.hypot(m.nodes[:, 0] - 2, m.nodes[:, 2] - 2)
        ms.append(m)
        vs.append(100 * np.maximum(r, 0.15 * 2 / n) ** -s)                   # (a node on the corner reads about this much)
        ws.append(hotspot.places(study(), m))
    top = [hotspot.peak(study(), m, v, w) for m, v, w in zip(ms, vs, ws)]
    g = [b["value"] / a["value"] for a, b in zip(top, top[1:])]
    check("H5", all(p["cause"] == hotspot.CORNER for p in top) and max(abs(x - 1.5 ** s) for x in g) < 1e-6,
          f"the highest node sits on the inner corner and grows by {g[0]:.3f}, {g[1]:.3f} per refinement (1.5^{s:.4f} = {1.5 ** s:.3f})")
    got, at = hotspot.highest_away(ms, vs, ws, 0.5)
    r = richardson(got, [len(m.tets) for m in ms])
    exact = 100 * 0.5 ** -s
    check("H5", abs(got[-1] / exact - 1) < 0.01, f"more than 0.5 mm away: {', '.join(f'{x:.2f}' for x in got)}, exact {exact:.2f} "
          f"({(got[-1] / exact - 1) * 100:+.2f} %), {r['kind']}")
    text = hotspot.remark(study(), ms[0], vs[0])
    check("H5", "sharp inner corner" in text and "no finite value" in text and "fillet" in text, f"in words: {text}")
    flat = np.full(len(ms[0].nodes), 5.0)
    flat[int(np.argmin(np.linalg.norm(ms[0].nodes - [0, 1, 4], axis=1)))] = 6.0
    check("H5", hotspot.remark(study(), ms[0], flat) == "", "a peak on an outer edge: no remark")


if __name__ == "__main__":
    for fn in (h1, h2, h3, h4, h5):
        if len(sys.argv) < 2 or fn.__name__.upper() in sys.argv[1:]:
            fn()
    print("ALL PASS" if OK[0] else "SOME FAIL")
    sys.exit(0 if OK[0] else 1)
