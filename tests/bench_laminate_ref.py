"""Composite parts against references that share nothing with the program (written 2026-12-25).

The older composite tests take their stiffness from the program's own functions (laminate.ply_tensors, ortho.local_C),
or compare solvers that share the mesh and those functions. Here every reference uses the stiffness written out below
(own_S6, bond) and every number has a source that was opened:

[N]  A. T. Nettles, Basic Mechanics of Laminated Composite Plates, NASA RP-1351, 1994: compliance from the engineering
     constants (eq. 5 and the text after it), stress transformation (eqs. 14, 15).
     https://ntrs.nasa.gov/api/citations/19950009349/downloads/19950009349.pdf
[K]  W. L. Ko, Stress Concentration Around a Small Circular Hole in the HiMAT Composite Plate, NASA TM-86038, 1985:
     off-axis constants (eqs. 1-5) and their printed values for +-50 and +35 degrees.
     https://ntrs.nasa.gov/api/citations/19860005880/downloads/19860005880.pdf
[W]  Wood Handbook, FPL-GTR-282, USDA Forest Products Laboratory, 2021, chapter 5: tables 5-1, 5-2 (Sitka spruce, nine
     different constants), 5-3a and 5-7 (strengths), p. 5-15 (rolling shear strength 18 to 28 % of the shear strength
     along the grain). https://research.fs.usda.gov/download/treesearch/62244.pdf
[P]  P. K. Gotsis, C. C. Chamis, L. Minnetyan, Prediction of Composite Laminate Fracture: Micromechanics and Progressive
     Fracture, NASA TM-107331, 1996, table III: plies of the World-Wide Failure Exercise (AS4/3501-6).
[M]  METU ME 451, File 7.1, "Example on failure loads of a laminate" (graphite/epoxy [0/90/0], Tsai-Wu): ply stresses
     per unit load (eqs. 8, 9) and first-failure loads 7.276559802 (90 degree ply) and 13.39441731 (0 degree ply).
     https://users.metu.edu.tr/sdag/ME451/File_7_1.pdf
[L]  S. Li, M. Xu, E. Sitnikova, The Formulation of the Quadratic Failure Criterion for Transversely Isotropic
     Materials, J. Compos. Sci. 6 (2022) 82: F12 = -sqrt(F11 F22) / 2 (eq. 6), F23 = -F22 / 2 (eq. 24), F44 = 2 (F22 -
     F23) = 3 F22, so the transverse shear strength is sqrt(Yt Yc / 3) (eq. 25), and the surface is a paraboloid that is
     open towards compression from all sides. https://www.mdpi.com/2504-477X/6/3/82

Groups (arguments: any of P S F W; none = all)
P  A block under one uniform stress, loaded by forces on its faces. The displacement is linear in x, y, z.
   P1  the nine constants, each measured from its own unit stress state (spruce: nine different values);
   P2  all six strains at once in blocks whose material axes point anywhere (30 degrees in plane, a general direction);
   P3  the same through the layup path (three plies with one angle), so the sign of the ply angle and the stacking axis
       count; P4  P2 with 4-node tetrahedra, as long as the program takes them (since 2026-12-25 it refuses them for a
       composite: tests/bench_laminate_exact.py C4 shows why).
S  A stack [0/45/-45/90/30] of five plies, 6 mm:
   S1  sheared through its thickness: u and v are linear in every ply;   S2  pressed between rigid walls: w is linear;
   S3  its own weight sideways: u and v are quadratic in every ply;
   S4  the first two thickness-shear frequencies (one-dimensional problem, transfer matrices), two meshes. Those are the
       modes in which every level moves as a whole; a mode that twists the block lies between them (73.3 kHz) and is
       told apart by its shape (the first run on 2026-12-25 compared it with the second one and failed by 3.9 %).
F  First failure of a block under a uniform stress: the published example [M], the maximum-stress rule by its definition,
   pure transverse shear, a ply turned about its own fibres [L], tension from all sides [L], strengths through the thickness.
W  A clamped-sided column under its own weight and its first two frequencies: the density is the composite's.

Limits, set before the first run (2026-12-25 01:45):
  LIN 0.01 % on displacements and constants, SIG 0.1 % on stresses and strength ratios of P, S1-S3, F, W1: the exact field
      lies in the element space (linear, or quadratic for S3 and W1 with 10-node elements), so one mesh is enough and only
      the solver tolerance and the 6 printed digits of CalculiX remain; stresses are differences of those digits over a
      few elements, which costs one digit. Anything larger is a wrong constant, direction, sign, load or density.
  FRQ 0.5 % on frequencies (half of what the program accepts between two solvers, 1 %) on the fine mesh, and the fine
      mesh may not be further off than the coarse one.
"""
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")        # small matrices: its threads only wait for each other (7 s a solve)
import numpy as np  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, ortho, laminate, stress  # noqa: E402
from solverstudio.modules.structural import composite_failure as cf  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "laminate_ref")
STEEL = materials.Material("steel", 7850.0, 210.0, 0.3, 0, 0, 0).to_dict()      # what a new study starts with
LIN, SIG, FRQ = 1e-4, 1e-3, 5e-3
G = 9.81

# [W] Sitka spruce at 12 % moisture: E_L = 1.1 x 10.8 GPa, the ratios of table 5-1, Poisson's ratios of table 5-2
# (1 = along the grain, 2 = radial, 3 = tangential)
SPRUCE = dict(E1=11.88, E2=0.078 * 11.88, E3=0.043 * 11.88, nu12=0.372, nu13=0.467, nu23=0.435,
              G12=0.064 * 11.88, G13=0.061 * 11.88, G23=0.003 * 11.88, density=448.0)
# [P] AS4/3501-6, transversely isotropic: G23 = E2 / (2 (1 + nu23)); density: a usual value for 60 % carbon fibre
AS4 = dict(E1=126.0, E2=11.0, E3=11.0, nu12=0.28, nu13=0.28, nu23=0.4, G12=6.6, G13=6.6, G23=11.0 / 2.8, density=1600.0)
AS4_S = dict(Xt=1950.0, Xc=1480.0, Yt=48.0, Yc=200.0, S12=79.0, S23=0.0, criterion="tsai_wu")
# [M] graphite/epoxy of the example
ME451 = dict(E1=181.0, E2=10.3, E3=10.3, nu12=0.28, nu13=0.28, nu23=0.4, G12=7.17, G13=7.17, G23=10.3 / 2.8)
ME451_S = dict(Xt=1500.0, Xc=1500.0, Yt=40.0, Yc=246.0, S12=68.0, S23=0.0, criterion="tsai_wu")

V = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
OK = True


def check(tag, good, text):
    global OK
    OK &= bool(good)
    print(f"{tag:4s} {text}  {'PASS' if good else 'FAIL'}", flush=True)
    return bool(good)


# ------------------------------------------------------------------------------------- the references' own mechanics
def own_S6(o):
    """Compliance in material axes, 1/MPa, order 11 22 33 23 13 12 with engineering shear [N]."""
    S = np.zeros((6, 6))
    E1, E2, E3 = o["E1"] * 1e3, o["E2"] * 1e3, o["E3"] * 1e3
    S[0, :3] = 1 / E1, -o["nu12"] / E1, -o["nu13"] / E1
    S[1, :3] = -o["nu12"] / E1, 1 / E2, -o["nu23"] / E2
    S[2, :3] = -o["nu13"] / E1, -o["nu23"] / E2, 1 / E3
    S[3, 3], S[4, 4], S[5, 5] = 1 / (o["G23"] * 1e3), 1 / (o["G13"] * 1e3), 1 / (o["G12"] * 1e3)
    return S


def bond(a):
    """6 x 6 matrix M with sigma' = M sigma for axes whose direction cosines are the rows of a; C' = M C M^T."""
    M = np.zeros((6, 6))
    for i, (p, q) in enumerate(V):
        for j, (r, s) in enumerate(V):
            M[i, j] = a[p, r] * a[q, s] + (a[p, s] * a[q, r] if r != s else 0.0)
    return M


def axes_of(d1, d2, angle=0.0):
    """Material axes as rows: 1 = d1, 2 = d2 made square to 1, 3 = 1 x 2; then a turn by angle about 3 (from 1 to 2)."""
    a1 = np.asarray(d1, float) / np.linalg.norm(d1)
    a2 = np.asarray(d2, float) - np.dot(d2, a1) * a1
    a2 /= np.linalg.norm(a2)
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    return np.array([c * a1 + s * a2, -s * a1 + c * a2, np.cross(a1, a2)])


def own_C(o, a):
    """6 x 6 stiffness in global axes, MPa: material axes = rows of a."""
    M = bond(np.asarray(a).T)                        # from material to global axes
    return M @ np.linalg.inv(own_S6(o)) @ M.T


def to6(t, shear=1.0):
    return np.array([t[i, j] * (shear if i != j else 1.0) for i, j in V])


def to33(v, shear=1.0):
    t = np.zeros((3, 3))
    for k, (i, j) in enumerate(V):
        t[i, j] = t[j, i] = v[k] / (shear if i != j else 1.0)
    return t


def own_index(s6, f):
    """1 / strength ratio of stresses (..., 6) in material axes: Tsai-Wu with nine strengths and the interaction terms of
    [L] (eqs. 6, 24): with R = 1 / x the condition a R^2 + b R = 1 reads x^2 - b x - a = 0; or the maximum-stress rule."""
    g = lambda k, d: float(f.get(k, 0) or 0) or d
    Xt, Xc, Yt, Yc, S12 = (float(f[k]) for k in ("Xt", "Xc", "Yt", "Yc", "S12"))
    Zt, Zc, S13 = g("Zt", Yt), g("Zc", Yc), g("S13", S12)
    s1, s2, s3, t23, t13, t12 = np.moveaxis(np.asarray(s6, float), -1, 0)
    if f.get("criterion") == "max_stress":           # shear across the fibres = tension of that size at 45 degrees
        S23 = g("S23", min(S12, S13, Yt, Yc, Zt, Zc))
        return np.max([s1 / Xt, -s1 / Xc, s2 / Yt, -s2 / Yc, s3 / Zt, -s3 / Zc, abs(t23) / S23, abs(t13) / S13,
                       abs(t12) / S12], axis=0)
    S23 = g("S23", min(S12, S13, np.sqrt(Yt * Yc / 3), np.sqrt(Zt * Zc / 3)))
    x, y, z = s1 / np.sqrt(Xt * Xc), s2 / np.sqrt(Yt * Yc), s3 / np.sqrt(Zt * Zc)
    a = 0.5 * ((x - y) ** 2 + (y - z) ** 2 + (z - x) ** 2) + (t23 / S23) ** 2 + (t13 / S13) ** 2 + (t12 / S12) ** 2
    b = (1 / Xt - 1 / Xc) * s1 + (1 / Yt - 1 / Yc) * s2 + (1 / Zt - 1 / Zc) * s3
    return (b + np.sqrt(b * b + 4 * a)) / 2


def own_ratio(s, f):
    """Strength ratio of one stress tensor in material axes."""
    return 1 / float(own_index(to6(np.asarray(s, float)), f))


# ------------------------------------------------------------------------------------------- the program's own path
def solve(st, m, tag, index=True):
    """Every solver the program offers for this study, the first-failure index as the window computes it, the verdict."""
    res = []
    for name in solvers.available_for(st):
        r = solvers.run(name, st, m, os.path.join(OUT, tag, name))
        res.append(r)
    if index and hasattr(cf, "add_index"):
        cf.add_index(st, m, res)
    elif index and cf.has_strengths(st.ortho):            # (the code before 2026-12-25 did this inside the window)
        for r in res:
            r.fidx = (laminate.failure_index(m, r.disp, st.ortho) if laminate.has_layup(st.ortho)
                      else cf.failure_index(m.nodes, m.tets, r.disp, st.ortho))
    status, _names, rows, _worst = solvers.verdict(st, res)
    return res, status, rows


def block_step(path, N, H):
    """STEP file of the block 0 <= N_i . x <= H_i (three pairs of parallel planes, any directions)."""
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    Ni = np.linalg.inv(N)
    P = {(a, b, c): occ.addPoint(*(Ni @ (np.array([a, b, c]) * H))) for a in (0, 1) for b in (0, 1) for c in (0, 1)}
    L = {}

    def line(u, v):
        k = (min(u, v), max(u, v))
        if k not in L:
            L[k] = occ.addLine(P[k[0]], P[k[1]])
        return L[k]
    S = []
    for i in range(3):
        j, k = [q for q in range(3) if q != i]
        for side in (0, 1):
            ring = []
            for u, v in ((0, 0), (1, 0), (1, 1), (0, 1)):
                c = [0, 0, 0]
                c[i], c[j], c[k] = side, u, v
                ring.append(tuple(c))
            S.append(occ.addPlaneSurface([occ.addCurveLoop([line(ring[q], ring[(q + 1) % 4]) for q in range(4)])]))
    occ.addVolume([occ.addSurfaceLoop(S)])
    occ.synchronize()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    gmsh.write(path)
    gmsh.finalize()


def mesh_block(gtag, N, H, size, mode="mesh2", o=None):
    """Mesh of the block through the program's mesher (cut at the ply interfaces when o has a layup) and its faces:
    faces[i][0 | 1] = the CAD faces in the plane N_i . x = 0 | H_i."""
    step = os.path.join(OUT, gtag, "block.step")
    if not os.path.exists(step):
        block_step(step, N, H)
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
    if o is not None and laminate.has_layup(o):
        tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, gtag, "geometry"))
        geo = laminate.geometry_with_layup(geo, o, tess.nodes)
    m = mesher.run_mesher(geo, mode, size, 0.4, os.path.join(OUT, gtag, "mesh"))
    faces = [[[], []] for _ in range(3)]
    for q in m.faces:
        d = m.nodes[m.face_nodes([q])] @ np.asarray(N).T
        for i in range(3):
            for side, h in ((0, 0.0), (1, H[i])):
                if np.abs(d[:, i] - h).max() < 1e-5:
                    faces[i][side].append(int(q))
    if any(not f for pair in faces for f in pair):
        raise RuntimeError(f"{gtag}: block faces not found: {faces}")
    return m, faces


def fit_strain(m, disp):
    """Strain of the linear field closest to the nodal displacements."""
    g = np.linalg.lstsq(np.c_[m.nodes, np.ones(len(m.nodes))], disp, rcond=None)[0][:3].T
    return 0.5 * (g + g.T)


def uniform_study(gtag, o, C, sig, size=5.0, H=(12.0, 10.0, 8.0), mode="mesh2", name="uniform"):
    """A block whose exact displacement is u = g x with g lower triangular: u_i = 0 on the plane g_i . x = 0, which is
    one of its faces; the tractions sigma . n of all faces are applied as forces, except the parts a fixture carries."""
    e = to33(np.linalg.solve(C, to6(np.asarray(sig, float))), 2.0)
    g = np.array([[e[0, 0], 0, 0], [2 * e[0, 1], e[1, 1], 0], [2 * e[0, 2], 2 * e[1, 2], e[2, 2]]])
    N = np.eye(3)                                             # (a row of zeros: u_i = 0 everywhere, any plane will do)
    for i in range(3):
        n = np.linalg.norm(g[i])
        if n > 1e-9 * np.abs(g).max():
            if abs(g[i, i]) < 0.05 * n:
                raise ValueError("this state needs the shear block")
            N[i] = g[i] / n * np.sign(g[i, i])
    m, faces = mesh_block(gtag, N, np.asarray(H, float), size, mode, o)
    loads = []
    for i in range(3):
        for side in (0, 1):
            t = np.asarray(sig, float) @ (N[i] if side else -N[i])
            if side == 0:
                t[i] = 0.0                                    # carried by the fixture of this face
            A = m.face_area(faces[i][side])
            if np.linalg.norm(t) > 1e-12:
                loads.append(model.Load("force", faces[i][side], float(np.linalg.norm(t) * A),
                                        (t / np.linalg.norm(t)).tolist()))
    st = model.StructStudy(name=name, type="static", material=STEEL, ortho=o, quadratic=mode == "mesh2",
                           fixtures=[model.Fixture(k, faces[i][0]) for i, k in enumerate(("fix_x", "fix_y", "fix_z"))],
                           loads=loads)
    return st, m, m.nodes @ g.T, e


def shear_study(gtag, o, i, j, tau, G_, size=5.0, H=(12.0, 10.0, 8.0), mode="mesh2", name="shear"):
    """Pure shear tau_ij of an axis-parallel box: u_i = gamma x_j, nothing else moves."""
    k = 3 - i - j
    m, faces = mesh_block(gtag, np.eye(3), np.asarray(H, float), size, mode, o)
    fx = ("fix_x", "fix_y", "fix_z")
    d = [0.0, 0.0, 0.0]
    d[i] = 1.0
    st = model.StructStudy(name=name, type="static", material=STEEL, ortho=o, quadratic=mode == "mesh2",
                           fixtures=[model.Fixture(fx[i], faces[j][0]), model.Fixture(fx[j], faces[i][0] + faces[i][1]),
                                     model.Fixture(fx[k], faces[k][0])],
                           loads=[model.Load("force", faces[j][1], tau * m.face_area(faces[j][1]), d)])
    u = np.zeros_like(m.nodes)
    u[:, i] = tau / G_ * m.nodes[:, j]
    return st, m, u


def judge(tag, st, m, u, sig, what, a=None, ratio=None):
    """Every solver against the exact field: nodal displacements, the stress the program shows, the strength ratio."""
    res, status, _rows = solve(st, m, tag)
    good, txt = len(res) >= 2, []
    for r in res:
        eu = np.abs(r.disp - u).max() / np.abs(u).max()
        if laminate.has_layup(st.ortho):
            es = max(np.abs(s - sig).max() for _i, s, _v in laminate.ply_stresses(m, r.disp, st.ortho))
        else:
            es = np.abs(stress.nodal_stress(m.nodes, m.tets, r.disp, 1.0, 0.3, ortho.C_tensor(st.ortho))[0] - sig).max()
        es /= np.abs(sig).max()
        ok = eu < LIN and es < SIG
        t = f"{r.solver} u {eu * 100:.4f} % stress {es * 100:.4f} %"
        if ratio is not None:
            R = 1 / float(np.max(r.fidx))
            ok &= abs(R / ratio - 1) < SIG
            t += f" ratio {R:.6g}"
        good &= ok
        txt.append(t)
    good &= status == "verified"
    check(tag, good, f"{what}{'' if ratio is None else f' (exact ratio {ratio:.7g})'}: " + "; ".join(txt)
          + f"; verdict {status}")
    return res


# ------------------------------------------------------------------------------------------------------- P: blocks
def group_P():
    # the reference's own rotation against [K], eqs. 1-4 with its constants 20, 1.49, 0.35 million psi and 0.3. (The first
    # run compared the numbers printed in GPa and missed them by up to 0.16 %: they are rounded, and so are the inputs. With
    # the psi values the printed moduli come out within 0.01 % and one Poisson's ratio, 0.5676, within 0.1 %.)
    EL, ET, GLT, nu = 20.0, 1.49, 0.35, 0.3
    k = dict(E1=EL, E2=ET, E3=ET, nu12=nu, nu13=nu, nu23=0.4, G12=GLT, G13=GLT, G23=ET / 2.8)
    for ang, printed in ((50, (1.0809, 1.2237, 1.2274, 0.5676)), (35, (1.3904, 1.0732, 1.0025, 0.6671))):
        S = np.linalg.inv(own_C(k, axes_of([1, 0, 0], [0, 1, 0], ang)))
        got = np.array([1e-3 / S[0, 0], 1e-3 / S[1, 1], 1e-3 / S[5, 5], -S[0, 1] / S[0, 0]])
        c4, s4 = np.cos(np.radians(ang)) ** 4, np.sin(np.radians(ang)) ** 4
        q, d, t = np.sin(np.radians(2 * ang)) ** 2, (EL / GLT - 2 * nu) / 4, 1 + 2 * nu + EL / ET - EL / GLT
        want = np.array([EL / (c4 + EL / ET * s4 + d * q), EL / (s4 + EL / ET * c4 + d * q),
                         EL / (1 + 2 * nu + EL / ET - t * (1 - q)), (nu - t * q / 4) / (c4 + EL / ET * s4 + d * q)])
        check("P0", np.abs(got / want - 1).max() < 1e-9, f"the reference's own rotation at {ang} deg against eqs. 1-4 of TM-86038: "
              f"E {got[0]:.4f} / {got[1]:.4f}, G {got[2]:.4f} million psi, nu {got[3]:.4f}, difference "
              f"{np.abs(got / want - 1).max():.0e}; its printed values are up to {np.abs(got / printed - 1).max() * 100:.2f} % off")
    o = dict(SPRUCE, dir1=[1, 0, 0], dir2=[0, 1, 0])
    C = own_C(SPRUCE, np.eye(3))
    got = {}
    for i in range(3):
        sig = np.zeros((3, 3))
        sig[i, i] = 1.0
        st, m, u, _e = uniform_study("P_box", o, C, sig, name=f"tension {i + 1}")
        for f in st.fixtures:
            f.kind = "roller"                                 # the flat faces' own fixture for a symmetry plane
        for r in judge(f"P1{'abc'[i]}", st, m, u, sig, f"spruce, 1 MPa along axis {i + 1}"):
            e = np.diag(fit_strain(m, r.disp))
            d = got.setdefault(r.solver, {})
            d[f"E{i + 1}"] = 1e-3 / e[i]
            for j in range(i + 1, 3):
                d[f"nu{i + 1}{j + 1}"] = -e[j] / e[i]
    for i, j in ((0, 1), (0, 2), (1, 2)):
        key = f"G{i + 1}{j + 1}"
        sig = np.zeros((3, 3))
        sig[i, j] = sig[j, i] = 0.5
        st, m, u = shear_study("P_box", o, i, j, 0.5, SPRUCE[key] * 1e3)
        for r in judge(f"P1{'def'[i + j - 1]}", st, m, u, sig, f"spruce, 0.5 MPa shear {i + 1}{j + 1}"):
            got[r.solver][key] = 0.5e-3 / (2 * fit_strain(m, r.disp)[i, j])
    for s, d in got.items():
        worst = max(abs(d[q] / SPRUCE[q] - 1) for q in d)
        check("P1", len(d) == 9 and worst < LIN, f"{s}: the nine constants measured from the solution "
              + " ".join(f"{q} {d[q]:.5g}" for q in sorted(d)) + f"; furthest from the table {worst * 100:.4f} %")
    eps = 1e-3 * np.array([[1.0, 0.3, 0.2], [0.3, 0.9, -0.25], [0.2, -0.25, 0.8]])
    for tag, d1, d2, what in (("P2a", [np.cos(np.radians(30)), np.sin(np.radians(30)), 0], [0, 1, 0], "30 deg in plane"),
                              ("P2b", [0.5, 0.6, 0.4], [-0.3, 0.2, 0.9], "a general direction, direction 2 typed askew")):
        o = dict(SPRUCE, dir1=list(d1), dir2=list(d2))
        C = own_C(SPRUCE, axes_of(d1, d2))
        sig = to33(C @ to6(eps, 2.0))
        st, m, u, _e = uniform_study("P_skew", o, C, sig)
        judge(tag, st, m, u, sig, f"spruce, all six strains at once, fibres in {what}")
        if tag == "P2b":
            st, m, u, _e = uniform_study("P_skew4", o, C, sig, mode="mesh")
            if solvers.available_for(st):
                judge("P4", st, m, u, sig, "the same with 4-node elements (a uniform strain is in their space too)")
    o = dict(SPRUCE, dir1=[0.5, 0.6, 0.4], dir2=[-0.3, 0.2, 0.9])
    a = axes_of(o["dir1"], o["dir2"], 40.0)
    C = own_C(SPRUCE, a)
    sig = to33(C @ to6(eps, 2.0))
    # thickness of the block along axis 3: the plies must fill it
    g = np.array([[eps[0, 0], 0, 0], [2 * eps[0, 1], eps[1, 1], 0], [2 * eps[0, 2], 2 * eps[1, 2], eps[2, 2]]])
    N = g / np.linalg.norm(g, axis=1)[:, None]
    X = np.array([[p, q, r] for p in (0, 1) for q in (0, 1) for r in (0, 1)]) * np.array([12.0, 10.0, 8.0])
    t = np.ptp(X @ np.linalg.inv(N).T @ a[2]) / 3
    st, m, u, _e = uniform_study("P_ply", dict(o, layup=[[t, 40.0]] * 3), C, sig)
    judge("P3", st, m, u, sig, f"the same as a layup of three plies [40/40/40], {t:.4g} mm each")


# ------------------------------------------------------------------------------------------------------- S: stacks
STACK = [[1.0, 0.0], [1.5, 45.0], [1.0, -45.0], [1.5, 90.0], [1.0, 30.0]]


def stack_block(tag, o, size, sides, top, loads, **kw):
    """Box 10 x 8 x 6 mm of the five plies, axis 3 = z: bottom fixed, `sides` and `top` = fixture kinds."""
    o = dict(o, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[list(p) for p in STACK])
    m, f = mesh_block(f"S_{size:g}", np.eye(3), np.array([10.0, 8.0, 6.0]), size, o=o)
    fx = [model.Fixture("fixed", f[2][0])]
    fx += [model.Fixture(k, f[0][0] + f[0][1] + f[1][0] + f[1][1]) for k in sides]
    fx += [model.Fixture(k, f[2][1]) for k in top]
    st = model.StructStudy(name=tag, material=STEEL, ortho=o, fixtures=fx, loads=loads(f[2][1]), **kw)
    return st, m


def ply_judge(tag, st, m, u, stresses, what, ratio=None):
    """As judge(), with an exact stress per ply: stresses[k](z) -> (n, 3, 3)."""
    res, status, rows = solve(st, m, tag)
    good, txt = len(res) >= 2, []
    big = max(np.abs(s(m.nodes[:, 2])).max() for s in stresses)
    for r in res:
        eu = np.abs(r.disp - u).max() / np.abs(u).max()
        es = max(np.abs(s - stresses[k](m.nodes[ids, 2])).max()
                 for k, (ids, s, _v) in enumerate(laminate.ply_stresses(m, r.disp, st.ortho))) / big
        ok = eu < LIN and es < SIG
        t = f"{r.solver} u {eu * 100:.4f} % stress {es * 100:.4f} %"
        if ratio is not None:
            R = 1 / float(np.max(r.fidx))
            ok &= abs(R / ratio - 1) < SIG
            t += f" ratio {R:.6g}"
        good &= ok
        txt.append(t)
    good &= status == "verified"
    check(tag, good, f"{what}{'' if ratio is None else f' (exact ratio {ratio:.7g})'}: " + "; ".join(txt)
          + f"; verdict {status}")
    return res


def group_S():
    z = np.r_[0.0, np.cumsum([t for t, _a in STACK])]
    H = z[-1]
    ang = [np.radians(a) for _t, a in STACK]
    G13, G23 = AS4["G13"] * 1e3, AS4["G23"] * 1e3
    # shear compliance of a ply in the global x, y directions
    Sg = [np.array([[np.cos(a) ** 2 / G13 + np.sin(a) ** 2 / G23, np.cos(a) * np.sin(a) * (1 / G13 - 1 / G23)],
                    [np.cos(a) * np.sin(a) * (1 / G13 - 1 / G23), np.sin(a) ** 2 / G13 + np.cos(a) ** 2 / G23]])
          for a in ang]

    def tau_state(tx):
        return lambda zz: np.stack([to33([0, 0, 0, 0, t, 0]) for t in np.broadcast_to(tx(zz), np.shape(zz))])

    # S1: tau_xz = 10 MPa everywhere, tau_yz = 0; every ply moves in x and y by its own compliance
    tau = 10.0
    for tag, S23 in (("S1a", 50.0), ("S1b", 0.0)):
        o = dict(AS4, **dict(AS4_S, S23=S23))
        st, m = stack_block(tag, o, 2.5, ["fix_z"], ["fix_z"],
                            lambda top: [model.Load("force", top, tau * 80.0, [1, 0, 0])], type="static")
        u = np.zeros_like(m.nodes)
        for k in range(5):
            h = np.clip(m.nodes[:, 2] - z[k], 0, z[k + 1] - z[k])
            u[:, :2] += h[:, None] * (Sg[k] @ [tau, 0])
        R = min(own_ratio(to33([0, 0, 0, -np.sin(a) * tau, np.cos(a) * tau, 0]), o) for a in ang)
        ply_judge(tag, st, m, u, [tau_state(lambda q: tau)] * 5, "[0/45/-45/90/30] sheared through the thickness, S23 "
                  + (f"given {S23:g} MPa" if S23 else "automatic"), R)
    # S2: squeezed by p = 100 MPa with the sides held: eps_z only, the same in every ply
    p = 100.0
    o = dict(AS4, **AS4_S)
    C6 = np.linalg.inv(own_S6(AS4))
    ez = -p / C6[2, 2]
    st, m = stack_block("S2", o, 2.5, ["fix_x", "fix_y"], [], lambda top: [model.Load("pressure", top, p)], type="static")
    u = np.zeros_like(m.nodes)
    u[:, 2] = ez * m.nodes[:, 2]
    sg = [to33(own_C(AS4, axes_of([1, 0, 0], [0, 1, 0], a))[:, 2] * ez) for _t, a in STACK]
    R = own_ratio(np.diag([C6[0, 2] * ez, C6[1, 2] * ez, -p]), o)
    ply_judge("S2", st, m, u, [lambda q, s=s: np.broadcast_to(s, (len(q), 3, 3)) for s in sg],
              "the same stack pressed by 100 MPa between rigid walls", R)
    # S3: its own weight in +x: tau_xz = rho g (H - z), tau_yz = 0
    w = AS4["density"] * 1e-12 * G * 1e3                       # N/mm^3
    st, m = stack_block("S3", AS4, 2.5, ["fix_z"], ["fix_z"], lambda top: [model.Load("gravity", [], G, [1, 0, 0])],
                        type="static")
    u = np.zeros_like(m.nodes)
    for k in range(5):
        a, b = z[k], np.clip(m.nodes[:, 2], z[k], z[k + 1])
        u[:, :2] += (w * (H * (b - a) - (b ** 2 - a ** 2) / 2))[:, None] * (Sg[k] @ [1.0, 0.0])
    res = ply_judge("S3", st, m, u, [tau_state(lambda q: w * (H - q))] * 5,
                    f"the stack under its own weight sideways, density {AS4['density']:g} kg/m3 (study material: steel)")
    W = w * 480.0
    check("S3", all(abs(np.linalg.norm(r.reaction) / W - 1) < SIG for r in res),
          f"weight {W * 1e3:.5g} mN, reactions " + ", ".join(f"{np.linalg.norm(r.reaction) * 1e3:.5g}" for r in res))
    # S4: thickness-shear frequencies: in a ply's own axes u1 and u2 are plain shear waves with G13 and G23
    rho = AS4["density"] * 1e-12

    def end_traction(om):
        """2 x 2: shear tractions at the free top for unit tractions at the clamped bottom."""
        T = np.eye(4)
        for (t, _a), a in zip(STACK, ang):
            Q = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
            B = np.zeros((4, 4))
            for i, g_ in enumerate((G13, G23)):
                k_ = om * np.sqrt(rho / g_)
                B[i, i] = B[2 + i, 2 + i] = np.cos(k_ * t)
                B[i, 2 + i], B[2 + i, i] = np.sin(k_ * t) / (g_ * k_), -g_ * k_ * np.sin(k_ * t)
            R4 = np.block([[Q, np.zeros((2, 2))], [np.zeros((2, 2)), Q]])
            T = R4.T @ B @ R4 @ T
        return np.linalg.det(T[2:, 2:])
    from scipy.optimize import brentq
    om = 2 * np.pi * np.linspace(1e4, 2.5e5, 4000)
    v = np.array([end_traction(x) for x in om])
    ex = [brentq(end_traction, om[i], om[i + 1]) / (2 * np.pi) for i in np.flatnonzero(v[:-1] * v[1:] < 0)[:2]]
    err = {}
    for size in (2.5, 0.8):                                    # one element through a ply, then two
        st, m = stack_block("S4", AS4, size, ["fix_z"], ["fix_z"], lambda top: [], type="frequency", n_modes=6)
        res, status, _r = solve(st, m, f"S4_{size:g}")
        got, top = {}, np.abs(m.nodes[:, 2] - H) < 1e-6
        for r in res:
            whole = [np.linalg.norm(np.asarray(q)[top][:, :2].mean(0)) / np.linalg.norm(np.asarray(q)[top], axis=1).max()
                     for q in r.modes]
            got[r.solver] = [f_ for f_, q in zip(r.freqs, whole) if q > 0.9][:2]
            err.setdefault(r.solver, []).append([f_ / e - 1 for f_, e in zip(got[r.solver] + [0.0, 0.0], ex)])
        check("S4", len(res) >= 2 and all(np.abs(err[r.solver][-1]).max() < FRQ for r in res) and status == "verified",
              f"first two thickness-shear frequencies {ex[0]:.1f}, {ex[1]:.1f} Hz, elements {size:g} mm ({len(m.tets)}): "
              + "; ".join(f"{s} " + ", ".join(f"{x:.1f}" for x in v) for s, v in got.items()) + f"; verdict {status}")
    check("S4", all(np.abs(e[1]).max() <= np.abs(e[0]).max() + 1e-6 for e in err.values()), "errors with the mesh: "
          + "; ".join(f"{s} {np.abs(e[0]).max() * 100:.4f} -> {np.abs(e[1]).max() * 100:.4f} %" for s, e in err.items()))


# ------------------------------------------------------------------------------------------------ F: first failure
def group_F():
    def box(tag, ply, strength, sig, what, want, d2=(0, 1, 0)):
        o = dict(ply, **strength, dir1=[1, 0, 0], dir2=list(d2))
        a = axes_of([1, 0, 0], d2)
        sig = np.asarray(sig, float)
        st, m, u, _e = uniform_study("P_box", o, own_C(ply, a), sig, name=tag)
        return judge(tag, st, m, u, sig, what, ratio=want)
    # the reference's own criterion against the published example first
    A, B = np.diag([-2.626265123, 5.472139550, 0.0]), np.diag([97.26393020, 1.313132561, 0.0])
    RA, RB = own_ratio(A, ME451_S), own_ratio(B, ME451_S)
    check("F0", abs(RA / 7.276559802 - 1) < 1e-8 and abs(RB / 13.39441731 - 1) < 1e-8,
          f"the reference's own Tsai-Wu ratio {RA:.9f} and {RB:.8f}; printed: 7.276559802 and 13.39441731")
    box("F1", ME451, ME451_S, A, "ME 451, 90 deg ply at Nx = 1", 7.276559802)
    box("F2", ME451, ME451_S, B, "ME 451, 0 deg ply at Nx = 1", 13.39441731)
    ms = dict(ME451_S, criterion="max_stress")
    box("F3", ME451, ms, A, "the 90 deg ply, maximum stress: 40 / 5.47214", 40 / 5.472139550)
    box("F4", ME451, ms, B, "the 0 deg ply, maximum stress: 1500 / 97.2639", 1500 / 97.26393020)
    # every strength of the maximum-stress rule and of Tsai-Wu under its own single stress, both signs (no mesh needed:
    # the same function judges the nodes of every solver)
    full = dict(Xt=1950.0, Xc=1480.0, Yt=48.0, Yc=200.0, Zt=30.0, Zc=150.0, S12=79.0, S13=60.0, S23=50.0)
    one = {"Xt": (0, 0, 1), "Xc": (0, 0, -1), "Yt": (1, 1, 1), "Yc": (1, 1, -1), "Zt": (2, 2, 1), "Zc": (2, 2, -1),
           "S23": (1, 2, 1), "S13": (0, 2, -1), "S12": (0, 1, 1)}
    for crit in ("max_stress", "tsai_wu"):
        bad = []
        for k, (i, j, sgn) in one.items():
            s = np.zeros((1, 3, 3))
            s[0, i, j] = s[0, j, i] = sgn * full[k] / 2                         # half the strength: ratio 2
            R = float(cf.strength_ratio(s, dict(full, criterion=crit))[0])
            if abs(R - 2) > 1e-9:
                bad.append(f"{k} {R:.4g}")
        check("F5", not bad, f"{crit}: a single stress of half its strength gives the ratio 2 for all nine strengths"
              + (f"; not for {', '.join(bad)}" if bad else ""))
    # pure transverse shear with a given strength
    st, m, u = shear_study("P_box", dict(AS4, **dict(AS4_S, S23=50.0), dir1=[1, 0, 0], dir2=[0, 1, 0]), 1, 2, 30.0,
                           AS4["G23"] * 1e3)
    judge("F6", st, m, u, to33([0, 0, 0, 30.0, 0, 0]), "transverse shear 30 MPa, S23 given 50 MPa", ratio=50 / 30)
    # a unidirectional ply has no preferred direction across its fibres: turning direction 2 about the fibres must not
    # change the answer [L, eq. 25]
    s = np.diag([0.0, 40.0, -40.0])
    want = np.sqrt(48.0 * 200.0 / 3) / 40
    for k, ang in enumerate((0, 45, 20)):
        a = np.radians(ang)
        box(f"F7{'abc'[k]}", AS4, AS4_S, s, f"+40 / -40 MPa across the fibres, direction 2 turned by {ang} deg", want,
            (0, np.cos(a), np.sin(a)))
    ms = dict(AS4_S, criterion="max_stress")
    got = [float(cf.strength_ratio(x[None], ms)[0]) for x in (s, to33([0, 0, 0, 40.0, 0, 0]))]
    check("F7", max(abs(r - 1.2) for r in got) < 1e-9, "the same two states by the maximum-stress rule: ratios "
          f"{got[0]:.6g} and {got[1]:.6g}, exact Yt / 40 MPa = 1.2")
    # tension from all sides, in the direction where the quadratic part of the criterion vanishes
    s = np.diag([0.5 * np.sqrt(1950.0 * 1480.0)] + [0.5 * np.sqrt(48.0 * 200.0)] * 2)
    b = (1 / 1950 - 1 / 1480) * s[0, 0] + 2 * (1 / 48 - 1 / 200) * s[1, 1]
    R = float(cf.strength_ratio(s[None], AS4_S)[0])
    check("F8", abs(R * b - 1) < 1e-9, f"tension from all sides {np.diag(s).round(1)} MPa: ratio {R:.6g}, exact 1 / b = "
          f"{1 / b:.6g}")
    box("F8", AS4, AS4_S, s, "the same state solved", 1 / b)
    # strengths through the thickness of a fabric: far below those in its plane
    z_ = dict(AS4_S, Yt=1000.0, Yc=900.0, Zt=30.0, Zc=150.0, S13=60.0, S23=60.0)
    s = np.diag([20.0, 10.0, 12.0])
    box("F9", AS4, z_, s, "12 MPa through the thickness, Zt 30 MPa", own_ratio(s, z_))
    # [W] rolling shear of spruce: the automatic S23 against the measured range
    auto = np.sqrt(2.6 * 4.0 / 3)
    r = 0.5 * float(cf.strength_ratio(to33([0, 0, 0, 0.5, 0, 0])[None],
                                      dict(Xt=59.3, Xc=38.7, Yt=2.6, Yc=4.0, S12=7.9, criterion="tsai_wu"))[0])
    check("F10", 0.18 * 7.9 <= r <= 0.28 * 7.9, f"spruce, no S23 typed: the program uses {r:.3g} MPa (sqrt(Yt Yc / 3) = "
          f"{auto:.3g}); measured rolling shear strength 18 to 28 % of 7.9 MPa = {0.18 * 7.9:.3g} to {0.28 * 7.9:.3g} MPa")


# ------------------------------------------------------------------------------------------------------- W: weight
def group_W():
    H = np.array([5.0, 5.0, 40.0])
    o = dict(AS4, dir1=[0, 0, 1], dir2=[1, 0, 0])
    C11 = np.linalg.inv(own_S6(AS4))[0, 0]
    rho = AS4["density"] * 1e-12
    w = rho * G * 1e3

    def study(size, **kw):
        m, f = mesh_block(f"W_{size:g}", np.eye(3), H, size)
        return model.StructStudy(material=STEEL, ortho=o, fixtures=[
            model.Fixture("fixed", f[2][0]), model.Fixture("fix_x", f[0][0] + f[0][1] + f[1][0] + f[1][1]),
            model.Fixture("fix_y", f[0][0] + f[0][1] + f[1][0] + f[1][1])], **kw), m
    st, m = study(4.0, type="static", loads=[model.Load("gravity", [], G, [0, 0, -1])])
    z = m.nodes[:, 2]
    u = np.zeros_like(m.nodes)
    u[:, 2] = -w * (40.0 * z - z ** 2 / 2) / C11
    res, status, _r = solve(st, m, "W1")
    W = w * 1000.0
    txt = [f"{r.solver} u {np.abs(r.disp - u).max() / np.abs(u).max() * 100:.4f} % reaction "
           f"{np.linalg.norm(r.reaction) * 1e3:.5g} mN" for r in res]
    check("W1", len(res) >= 2 and status == "verified" and all(
        np.abs(r.disp - u).max() / np.abs(u).max() < LIN and abs(np.linalg.norm(r.reaction) / W - 1) < SIG for r in res),
        f"carbon column (density 1600 typed for the composite, study material steel) under its weight {W * 1e3:.5g} mN: "
        + "; ".join(txt) + f"; verdict {status}")
    ex = [(2 * n - 1) / (4 * 0.040) * np.sqrt(C11 * 1e6 / AS4["density"]) for n in (1, 2)]
    err = {}
    for size in (5.0, 2.5):
        st, m = study(size, type="frequency", n_modes=3)
        res, status, _r = solve(st, m, f"W2_{size:g}")
        for r in res:
            err.setdefault(r.solver, []).append(max(abs(r.freqs[i] / ex[i] - 1) for i in (0, 1)))
        check("W2", len(res) >= 2 and status == "verified" and all(err[r.solver][-1] < FRQ for r in res),
              f"its first two frequencies {ex[0]:.0f}, {ex[1]:.0f} Hz, elements {size:g} mm: " + "; ".join(
                  f"{r.solver} {r.freqs[0]:.0f}, {r.freqs[1]:.0f}" for r in res) + f"; verdict {status}")
    check("W2", all(e[1] <= e[0] + 1e-6 for e in err.values()), "errors with the mesh: " + "; ".join(
        f"{s} {e[0] * 100:.4f} -> {e[1] * 100:.4f} %" for s, e in err.items()))


GROUPS = {"P": group_P, "S": group_S, "F": group_F, "W": group_W}


def main(argv):
    for g in argv or list(GROUPS):
        t = time.time()
        try:
            GROUPS[g]()
        except Exception as e:  # noqa: BLE001 - one broken group must not hide the others
            import traceback
            traceback.print_exc()
            check(g, False, f"stopped: {type(e).__name__}: {e}")
        print(f"     group {g}: {time.time() - t:.0f} s", flush=True)
    print("ALL PASS" if OK else "SOME FAIL")
    return 0 if OK else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
