"""A round hole in a wooden plate pulled along its grain: stress peak and first failure against the exact solution
(2026-12-25).

The peak at the edge of a hole is where most real parts fail, and in an orthotropic part it is not the factor 3 of a
steel plate: 5.84 for spruce pulled along the grain, and it falls to half within a tenth of the hole's radius.

[F]  U.S. Forest Products Laboratory, Report 1510, Effect of Elliptic or Circular Holes on the Stress Distribution in
     Plates of Wood or Plywood Considered as Orthotropic Materials (1944, reaffirmed 1956): peak stress S (alpha eps +
     beta eps + 1) (appendix, p. 36), elastic constants of plain-sawn Sitka spruce (table 1: E_L 1679, E_T 76, mu_LT 112
     thousand psi, sigma_LT 0.464) and the stresses along the axis across the grain at 19 distances from 1 to 10 radii
     (table 5, printed to 4 decimals). https://research.fs.usda.gov/download/treesearch/25682.pdf
[B]  V. O. Britt, Analysis of Stresses in Finite Anisotropic Panels with Centrally Located Cutouts, NASA Langley Research
     Center (N95-28286): complex potentials, a Laurent series and the outer edge met at points - the method that takes the
     solution from an endless plate to one of finite size.
     https://ntrs.nasa.gov/api/citations/19950021865/downloads/19950021865.pdf
[W]  Wood Handbook, FPL-GTR-282 (2021), tables 5-3a and 5-7: strengths of Sitka spruce.
     https://research.fs.usda.gov/download/treesearch/62244.pdf

The program solves a solid plate, not a plane one. With Poisson's ratios nu13 = nu23 = 0 (nothing pushes the plate
thicker or thinner) the plane-stress solution is the exact three-dimensional one, whatever the thickness.

Groups (arguments: any of R H A; none = all)
R  The reference by itself: class Hole for a very large plate against the peak formula and all 38 numbers of table 5
   (limit: one unit of the last printed digit); for the plate of H what more terms of its series still change (limit 0.1 %
   of the pull, a twentieth of what the program is allowed) and how well it meets its free edges.
H  A quarter of a plate 100 x 100 mm with a hole of 10 mm, 1 mm thick, on three meshes, every solver against it.
A  The same plate with the program's own adaptive refinement: the error it reports (energy norm) against the true one,
   and the peak and the first failure on the refined mesh.

Limits, set before the first run (2026-12-25 05:05):
  H  displacement 0.5 % of the largest one at every node, stresses at the named places 2 % of the exact value there and
     first-failure ratio 2 % on the finest mesh (what the program accepts between two solvers before it calls a static
     result verified), and the errors must fall from the coarsest mesh to the finest;
  A  reported error / true error between 1/2 and 2: the size of the next elements follows from its square root, so a
     factor of 2 moves them by 1.4; and the refined mesh must be closer to the exact peak than the first one. True error:
     the loads do the work l(u) on the exact and l(u_h) on the computed displacement, error^2 = (l(u) - l(u_h)) / l(u).
"""
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))
import bench_laminate_exact as ex  # noqa: E402
import bench_laminate_ref as ref  # noqa: E402
from bench_laminate_exact import exact_index, run_case  # noqa: E402
from bench_laminate_ref import STEEL  # noqa: E402
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.structural import adapt, composite_failure as cf, model, ortho, solvers, stress  # noqa: E402

OUT = ref.OUT = ex.OUT = os.path.join(ROOT, "tests", "_out", "laminate_hole")
check = ref.check
KSI = 6.894757e-3                                               # GPa
SPRUCE = dict(E1=1679 * KSI, E2=76 * KSI, E3=0.078 * 1679 * KSI, nu12=0.464, nu13=0.0, nu23=0.0, G12=112 * KSI,
              G13=0.064 * 1679 * KSI, G23=0.003 * 1679 * KSI, density=448.0)
WOOD_S = dict(Xt=59.3, Xc=38.7, Yt=2.6, Yc=4.0, S12=7.9, Zt=2.6, Zc=4.0, S13=7.9, criterion="tsai_wu")
A0, HALF, T, S = 5.0, 50.0, 1.0, 2.0                            # hole radius, half width, thickness (mm), pull (MPa)
# distance / radius: stress along the grain / S, stress across it / S on the axis across the grain ([F], table 5)
TABLE5 = """1.0 5.8439 0;1.1 2.7262 .1566;1.2 2.0069 .1522;1.3 1.6871 .1345;1.4 1.5089 .1171;1.5 1.3968 .1021;1.6 1.3205 .0895
1.7 1.2657 .0790;1.8 1.2248 .0701;1.9 1.1932 .0627;2 1.1682 .0564;3 1.0629 .0245;4 1.0335 .0137;5 1.0209 .0087
6 1.0143 .0060;7 1.0104 .0044;8 1.0079 .0034;9 1.0063 .0027;10 1.0050 .0022"""


class Hole:
    """Plane stress in the rectangle |x| < L, |y| < W with a free round hole of radius a, pulled along x by S (MPa).

    phi_k(x + mu_k y), k = 1, 2, are sums of odd powers of z_k and of 1 / zeta_k (zeta_k: the plane outside the hole mapped
    to the outside of a circle), so every term satisfies equilibrium and Hooke's law; the coefficients meet the loads on
    the hole and on the outer edge at 400 points each, in the sense of least squares."""

    def __init__(self, ply, a, L, W, S, outer=20, inner=26, m=400):
        E1, E2, G, nu = (ply[k] * 1e3 for k in ("E1", "E2", "G12", "nu12"))
        a11, a22, a12, a66 = 1 / E1, 1 / E2, -nu / 1e3 / E1, 1 / G
        q = np.roots([a11, 2 * a12 + a66, a22])                  # mu^2; both are negative numbers for wood
        if np.abs(np.imag(q)).max() > 1e-12 or (np.real(q) >= 0).any():
            raise ValueError("class Hole: this material has complex roots")
        self.b = np.sqrt(-np.real(q))
        self.mu, self.a, self.L, self.W, self.S = 1j * self.b, a, L, W, S
        self.o, self.i = 2 * np.arange(outer) + 1, 2 * np.arange(inner) + 1
        self.pq = a11 * self.mu ** 2 + a12, a12 * self.mu + a22 / self.mu
        t = (np.arange(m) + 0.5) / m
        s = np.sin(np.pi / 2 * t)                                # (closer together towards the corner)
        c, v, zero = np.cos(np.pi / 2 * t)[:, None], s[:, None], 0 * t
        h = self._rows(a * np.c_[c, v])
        r = self._rows(np.c_[zero + L, W * s])
        e = self._rows(np.c_[L * s, zero + W])
        M = np.vstack([h[0] * c + h[2] * v, h[2] * c + h[1] * v, r[0], r[2], e[1], e[2]])
        f = np.concatenate([zero, zero, zero + S, zero, zero, zero])
        d = np.abs(M).max(0)
        self.x = np.linalg.lstsq(M / d, f, rcond=1e-14)[0] / d
        self.miss = float(np.abs(M @ self.x - f).max() / S)

    def _basis(self, X):
        z = X[:, 0, None] + self.mu * X[:, 1, None]
        r = np.sqrt(z * z - self.a ** 2 * (1 - self.b ** 2) + 0j)
        r = np.where(np.abs(z + r) >= np.abs(z - r), r, -r)
        ze = ((z + r) / (self.a * (1 + self.b)))[..., None]
        R = max(self.L, self.W) * np.maximum(self.b, 1.0)[None, :, None]
        zz = z[..., None] / R
        return (np.concatenate([zz ** self.o, ze ** -self.i], 2),
                np.concatenate([self.o * zz ** (self.o - 1) / R, -self.i * ze ** -self.i / r[..., None]], 2))

    def _rows(self, X):
        d, mu = self._basis(X)[1], self.mu[None, :, None]
        return [(2 * np.real(w * d)).reshape(len(X), -1) for w in (mu ** 2, 1.0, -mu)]

    def stress(self, X):
        """(N, 3): along x, along y, shear, MPa."""
        return np.stack([m @ self.x for m in self._rows(np.asarray(X, float)[:, :2])], 1)

    def disp(self, X):
        f = self._basis(np.asarray(X, float)[:, :2])[0]
        return np.stack([(2 * np.real(w[None, :, None] * f)).reshape(len(X), -1) @ self.x for w in self.pq], 1)


class Plate3:
    """Hole as a field of the solid plate 0 < z < T."""
    layup, t = [(T, 0.0)], type("t", (), {"z": np.array([0.0, T])})

    def __init__(self, **kw):
        self.h = Hole(SPRUCE, A0, HALF, HALF, S, **kw)

    def axes(self, X):
        return np.broadcast_to(np.eye(3), (len(X), 3, 3))

    def at(self, X, k):
        s, u, o = self.h.stress(X), self.h.disp(X), np.zeros(len(X))
        return np.c_[u, o], np.c_[s[:, 0], s[:, 1], o, o, o, s[:, 2]]


def rim(z0, z1):
    """Points at which the exact field is searched for its worst one: rings around the hole, then the whole plate."""
    r, t = (q.ravel() for q in np.meshgrid(A0 * np.r_[1, 1.02, 1.05, 1.1, 1.2, 1.5, 2, 3, 5, 9], np.linspace(0, np.pi / 2, 2001),
                                           indexing="ij"))
    return np.c_[r * np.cos(t), r * np.sin(t), 0 * r]


def group_R():
    tab = np.array([[float(x) for x in row.split()] for row in TABLE5.replace("\n", ";").split(";")])
    big = Hole(SPRUCE, 1.0, 2000.0, 2000.0, 1.0)
    s = big.stress(np.c_[0 * tab[:, 0], tab[:, 0]])
    k = np.sqrt(1679 * 76) / 2 * (1 / 112 - 2 * 0.464 / 1679)
    phi, eps = np.arccosh(k), (1679 / 76) ** 0.25
    peak = 1 + eps * (np.exp(phi / 2) + np.exp(-phi / 2))
    check("R1", abs(s[0, 0] / peak - 1) < 1e-4, f"very large plate: peak {s[0, 0]:.5f} S, formula of [F] {peak:.5f} S")
    e = np.abs(s[:, :2] - tab[:, 1:]).max() / 1e-4
    check("R1", e <= 1.0, f"all {2 * len(tab)} numbers of its table 5: largest difference {e:.2f} units of the last printed digit")
    a, b = Plate3(), Plate3(outer=28, inner=34)
    X = rim(0, 0)
    d = np.abs(a.at(X, 0)[1] - b.at(X, 0)[1]).max() / S, np.abs(a.at(X, 0)[0] - b.at(X, 0)[0]).max() / np.abs(b.at(X, 0)[0]).max()
    check("R2", max(d) < 1e-3, f"plate 10 radii wide: 28 + 34 instead of 20 + 26 terms change the stress by {d[0] * 100:.3f} % of the pull "
          f"and the displacement by {d[1] * 100:.4f} %; its edges are met to {a.h.miss * 100:.3f} % of the pull")
    top = b.at(np.array([[0.0, A0, 0.0]]), 0)[1][0, 0] / S
    check("R2", abs(a.at(np.array([[0.0, A0, 0.0]]), 0)[1][0, 0] / S / top - 1) < 1e-3, f"its peak is {top:.4f} S (very large plate "
          f"{peak:.4f} S)")


def case():
    """The quarter plate: geometry, study without loads on a mesh, places."""
    o = dict(SPRUCE, **WOOD_S, dir1=[1, 0, 0], dir2=[0, 1, 0])
    step = os.path.join(OUT, "plate.step")
    if not os.path.exists(step):
        import gmsh
        os.makedirs(OUT, exist_ok=True)
        gmsh.initialize()
        gmsh.option.setNumber("General.Terminal", 0)
        occ = gmsh.model.occ
        occ.cut([(3, occ.addBox(0, 0, 0, HALF, HALF, T))], [(3, occ.addCylinder(0, 0, -T, 0, 0, 3 * T, A0))])
        occ.synchronize()
        gmsh.write(step)
        gmsh.finalize()
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}

    def study(m):
        f = {}
        for q in m.faces:
            N = m.nodes[m.face_nodes([q])]
            for name, d in (("x0", N[:, 0]), ("y0", N[:, 1]), ("z0", N[:, 2]), ("x1", N[:, 0] - HALF)):
                if np.abs(d).max() < 1e-6:
                    f[name] = int(q)
        return model.StructStudy(name="hole", type="static", material=STEEL, ortho=o, fixtures=[
            model.Fixture(f"fix_{a}", [f[a + "0"]]) for a in "xyz"],
            loads=[model.Load("force", [f["x1"]], S * HALF * T, [1.0, 0.0, 0.0])]), f["x1"]
    return geo, study


FAR = 5.0                                                       # element size away from the hole, mm


def group_H():
    geo, study = case()
    F = Plate3()

    def build(size):                                              # size: of the elements at the hole
        m = mesher.run_mesher(geo, "mesh2", FAR, size / FAR / 2, os.path.join(OUT, f"H_{size:g}", "mesh"),
                              curvature=int(round(2 * np.pi * A0 / size)))
        return study(m)[0], m
    index = exact_index(F, rim, WOOD_S)
    # where the exact field fails first, on the edge of the hole
    X = rim(0, 0)[:2001]
    s = F.at(X, 0)[1]
    w = X[int(np.argmax(ref.own_index(s, WOOD_S)))]
    places = {"peak, edge of the hole": ((0, A0, 0), 0, 0), "along the grain at 1.1 radii": ((0, 1.1 * A0, 0), 0, 0),
              "along the grain at 1.5 radii": ((0, 1.5 * A0, 0), 0, 0), "along the grain at 3 radii": ((0, 3 * A0, 0), 0, 0),
              "across the grain at 1.2 radii": ((0, 1.2 * A0, 0), 0, 1), "across the grain where it fails first": (w, 0, 1),
              "shear where it fails first": (w, 0, 5)}
    print(f"     the plate first fails at {np.degrees(np.arctan2(w[1], w[0])):.1f} degrees from the grain on the edge of the hole, at "
          f"{1 / index:.4f} times the pull of {S:g} MPa")
    run_case("H", "plate with a hole, sizes at the hole", (0.65, 0.33, 0.17), build, F, places, index)


def group_A():
    geo, study = case()
    F = Plate3()
    index = exact_index(F, rim, WOOD_S)
    y, w = np.polynomial.legendre.leggauss(40)
    y = (y + 1) * HALF / 2
    work = float(w @ F.at(np.c_[0 * y + HALF, y, 0 * y], 0)[0][:, 0]) * HALF / 2 * T * S          # of the load, exact
    m = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "tess"))
    st, x1 = study(m)
    top = F.at(np.array([[0.0, A0, 0.0]]), 0)[1][0, 0]
    seen = []
    for passes in (0, 4):
        res = adapt.refine(st, geo, os.path.join(OUT, f"A{passes}"), FAR, target=0.02, passes=passes, max_cells=60000)
        m = res["mesh"]
        r = solvers.run(res["solver"], st, m, os.path.join(OUT, f"A{passes}", "again"))
        done = 0.0                                                # (work of an even pull on 6-node triangles: their mid nodes)
        for t in face_triangles(m, x1):
            a, b, c = m.nodes[t[:3]]
            done += S * np.linalg.norm(np.cross(b - a, c - a)) / 2 * r.disp[t[3:], 0].mean()
        true = float(np.sqrt(max(1 - done / work, 0.0)))
        got = res["history"][-1]["error"]
        s = stress.nodal_stress(m.nodes, m.tets, r.disp, 1.0, 0.3, ortho.C_tensor(st.ortho))[0]
        i = int(np.argmin(((m.nodes - [0.0, A0, 0.0]) ** 2).sum(1)))
        fi = cf.failure_index(m.nodes, m.tets, r.disp, st.ortho)
        seen.append((abs(s[i, 0, 0] / top - 1), abs(index / fi.max() - 1)))
        check("A", 0.5 <= got / true <= 2.0, f"{'first mesh' if not passes else 'refined'} ({len(m.tets)} elements, {res['status']}): "
              f"reported error {got * 100:.2f} %, true error {true * 100:.2f} % (energy norm); peak {seen[-1][0] * 100:.2f} % off, first "
              f"failure {seen[-1][1] * 100:.2f} % off")
    check("A", all(b < a for a, b in zip(*seen)), "refinement brings the peak and the first failure closer: "
          + ", ".join(f"{a * 100:.2f} -> {b * 100:.2f} %" for a, b in zip(*seen)))


def face_triangles(m, face):
    """6-node triangles of a flat face, from the elements whose three corners lie on it."""
    on = np.zeros(len(m.nodes), bool)
    on[m.face_nodes([face])] = True
    mid = {frozenset(e): 4 + k for k, e in enumerate(stress._EDGES)}
    out = []
    for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
        t = m.tets[on[m.tets[:, list(f)]].all(1)]
        out.append(t[:, list(f) + [mid[frozenset(e)] for e in ((f[0], f[1]), (f[1], f[2]), (f[0], f[2]))]])
    return np.vstack(out)


GROUPS = {"R": group_R, "H": group_H, "A": group_A}

if __name__ == "__main__":
    ref.GROUPS = GROUPS
    sys.exit(ref.main(sys.argv[1:]))
