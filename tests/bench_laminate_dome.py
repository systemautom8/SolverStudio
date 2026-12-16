"""Laminates laid on ellipsoidal and torispherical domes (close-out B16; structural/laminate.py layup_kind "ellipsoid" /
"torisphere"): thin-shell theory and the three laminate solvers (CalculiX, scikit-fem, FEniCSx).

Model: a quarter of the dome (90 deg sector, symmetry rollers on x = 0 and y = 0), base plane on a roller (z fixed:
the meridian is vertical there, as membrane theory's support), internal pressure p = 1 MPa on the inner surface, a
polar opening of radius 5 mm whose edge face (cut along the normal, so its own normal is the meridian) is pulled by
the uniform stress that carries the closed crown's axial force p pi rho_o^2. Layup [0/90/0] of 0.3 mm plies
(meridian / hoop / meridian), CFRP UD preset. Quadratic tetrahedra of 0.9 mm (about 60 k unknowns: the cheap end of
what the three solvers need - a light run).

References. Shell theory WITH bending: the Reissner-Meissner equations of a laminated thin shell of revolution, solved
here by finite differences (shell()), plies by classical lamination theory. Membrane theory (Jawad,
research_composite_damage.md 8) is printed beside it: N_phi = p r2 / 2, N_theta = p r2 (1 - r2 / (2 r1)). It was the
reference until 2026-12-15 and is wrong by up to 6 % in the thin torisphere's crown, where the knuckle's bending has not
died out.

Two cases. LIGHT (default, about a minute per solver): a = 20 mm, plies 0.3 mm (R / t 22-44), 0.9 mm elements, shell
theory reported; THIN (`python tests/bench_laminate_dome.py thin`, a heavy run): every length x 3 except the plies,
0.2 mm (R / t 100-180), 1.2 mm elements, shell theory scored. `thin saved` scores the last thin run's results again.
DM0  the shell reference's own base reaction against p pi a^2 / 4.
DM1  ellipsoidal 2:1 head (inner a, b = a / 2), three stations of the meridian: N_phi within 1 %, N_theta and the plies'
     mean stresses within 3 % of the meridional scale. Both cases: the hoop resultant falls towards the equator.
DM2  torispherical head a, R = 1.8 a (0.9 D), r = 0.34 a (0.17 D), the "ASME 2:1 equivalent" head of research 8: the same
     limits in the crown and in the middle of the knuckle; the knuckle's hoop resultant is compressive (both cases).
DM3  both cases: the base reaction equals p pi a^2 / 4 (0.5 %, every solver); the three solvers within 1 % of each
     other on every compared resultant; the local axes (normal = the profile's normal, hoop around the axis, every
     element inside its ply's band).
"""
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, ortho, laminate, clt  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "laminate_dome")
MAT = materials.Material("carrier", 1600.0, 135.0, 0.3, 0, 0, 0).to_dict()
UD = dict(ortho.PRESETS["CFRP UD (T300/epoxy-like)"])
P = 1.0
T = 0.9
LAY = [(0.3, 0.0), (0.3, 90.0), (0.3, 0.0)]
RHO_OPEN = 5.0
ok = True


def check(tag, good, text):
    global ok
    ok &= bool(good)
    print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)


def make_step(o, path):
    """Quarter dome: the (rho, z) region between the inner profile and its offset by T, from the polar opening (cut
    along the normal) to the base plane, revolved by 90 deg about z."""
    import gmsh
    Pp, N = laminate.dome_profile(o, 4001)
    i0 = int(np.argmin(np.abs(Pp[:, 0] - RHO_OPEN)))
    idx = np.unique(np.r_[np.linspace(i0, len(Pp) - 1, 300).astype(int), len(Pp) - 1])
    inner = Pp[idx]
    outer = Pp[idx] + T * N[idx]
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    pi_ = [occ.addPoint(r, 0, z) for r, z in inner]
    po_ = [occ.addPoint(r, 0, z) for r, z in outer]
    ci = occ.addSpline(pi_)
    co = occ.addSpline(po_)
    l_top = occ.addLine(pi_[0], po_[0])
    l_bot = occ.addLine(pi_[-1], po_[-1])
    loop = occ.addCurveLoop([ci, l_bot, -co, -l_top])
    s = occ.addPlaneSurface([loop])
    occ.revolve([(2, s)], 0, 0, 0, 0, 0, 1, math.pi / 2)
    occ.remove([(2, s)], recursive=True)
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def build(o, tag, size=None):
    size = size or CASE["size"]
    os.makedirs(os.path.join(OUT, tag), exist_ok=True)
    step = os.path.join(OUT, tag, "dome.step")
    make_step(o, step)
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, tag, "geometry"))
    m = mesher.run_mesher(laminate.geometry_with_layup(geo, o, tess.nodes), "mesh2", size, 0.4,
                          os.path.join(OUT, tag, "mesh"))

    def where(test):
        hit = [int(q) for q in m.faces if test(m.nodes[m.face_nodes([q])])]
        if len(hit) != 1:
            raise RuntimeError(f"face lookup found {hit}")
        return hit[0]
    dd = laminate.dome_coords(o, m.nodes)[0]
    faces = dict(x0=where(lambda X: np.allclose(X[:, 0], 0.0, atol=1e-6)),
                 y0=where(lambda X: np.allclose(X[:, 1], 0.0, atol=1e-6)),
                 z0=where(lambda X: np.allclose(X[:, 2], 0.0, atol=1e-6)),
                 inner=where(lambda X: np.all(laminate.dome_coords(o, X)[0] < 1e-3)))
    # the opening's edge face: the remaining face whose points all lie at the smallest rho
    rest = [int(q) for q in m.faces if int(q) not in faces.values()]
    rho = lambda X: np.hypot(X[:, 0], X[:, 1])  # noqa: E731
    faces["open"] = min(rest, key=lambda q: rho(m.nodes[m.face_nodes([q])]).max())
    # the opening's face is cut along the normal, so its own normal is the meridian: a uniform pull sigma on it
    # carries the closed crown's axial force p pi rho_i^2 / 4 (quarter): sigma sin(phi) t rho_mid pi / 2
    Pp, Nn = laminate.dome_profile(o)
    j = int(np.argmin(np.abs(Pp[:, 0] - RHO_OPEN)))
    rho_i, sphi = Pp[j, 0], Nn[j, 0]
    sig_open = P * rho_i ** 2 / (2 * sphi * T * (rho_i + 0.5 * T * sphi))
    st = model.StructStudy(name=tag, type="static", material=MAT, ortho=o,
                           fixtures=[model.Fixture("fix_x", [faces["x0"]]), model.Fixture("fix_y", [faces["y0"]]),
                                     model.Fixture("fix_z", [faces["z0"]])],
                           loads=[model.Load("pressure", [faces["inner"]], P),
                                  model.Load("pressure", [faces["open"]], -sig_open)])
    return st, m, tess, dd


# 4-point rule and 10-node tetrahedron (gmsh node order), for the volume integrals below
_GP = np.full((4, 4), 0.1381966011250105) + np.eye(4) * (0.5854101966249685 - 0.1381966011250105)
_EDGES = [(0, 1), (1, 2), (0, 2), (0, 3), (2, 3), (1, 3)]
_GL = np.array([[-1.0, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]])


def resultants(o, m, disp, stations, straight=False):
    """Through-the-wall resultants around each station by volume integration at the elements' own integration points
    (all azimuths; weight = a hat of half-width BAND in the inner radius): N = T int w sigma dV / int w dV. Averaged
    NODAL stresses near one normal line, used here until 2026-12-15, read N_phi 1.3-1.6 % high on all three solvers
    alike. The strain and stress are the solver's own: its element shape (straight = the edges' midpoints, scikit-fem's
    geometry; CalculiX and FEniCSx use the curved 10-node one) and its stiffness, one tensor per element. Returns per
    station (N_phi, N_theta, mean meridional stress of each ply, mean hoop stress of each ply)."""
    t = m.tets
    edges = min((_EDGES, _EDGES[:4] + [(1, 3), (2, 3)]), key=lambda E: np.abs(
        m.nodes[t[:, 4:]] - 0.5 * np.stack([m.nodes[t[:, a]] + m.nodes[t[:, c]] for a, c in E], 1)).max())
    nk = len(LAY)
    acc = np.zeros((len(stations), nk, 3))
    xe, ue, Ce = m.nodes[t], disp[t], laminate.element_tensors(m, o)
    if straight:
        xe = xe.copy()
        xe[:, 4:] = 0.5 * np.stack([xe[:, a] + xe[:, c] for a, c in edges], 1)
    for L in _GP:
        N = np.array([L[a] * (2 * L[a] - 1) for a in range(4)] + [4 * L[a] * L[c] for a, c in edges])
        G = np.array([(4 * L[a] - 1) * _GL[a] for a in range(4)]
                     + [4 * (L[a] * _GL[c] + L[c] * _GL[a]) for a, c in edges])
        J = np.einsum("eai,aj->eij", xe, G)
        dv = np.abs(np.linalg.det(J))
        H = np.einsum("eai,eaj->eij", ue, np.einsum("aj,eji->eai", G, np.linalg.inv(J)))
        eps = 0.5 * (H + H.transpose(0, 2, 1))
        x = np.einsum("a,eai->ei", N, xe)
        d, nr, hp, mr = laminate.dome_coords(o, x)
        rin = np.hypot(x[:, 0], x[:, 1]) - d * np.hypot(nr[:, 0], nr[:, 1])     # inner point of the same normal
        for k in range(nk):
            for q, rho in enumerate(stations):
                e = np.where((m.tet_ply == k) & (np.abs(rin - rho) < BAND))[0]
                sig = np.einsum("nijkl,nkl->nij", Ce[e], eps[e])
                w = hat(rin[e], rho) * dv[e]
                acc[q, k] += [(w * np.einsum("ni,nij,nj->n", mr[e], sig, mr[e])).sum(),
                              (w * np.einsum("ni,nij,nj->n", hp[e], sig, hp[e])).sum(), w.sum()]
    out = []
    for a in acc:
        if a[:, 2].min() <= 0:
            raise RuntimeError("no elements at the station")
        Np, Nt = T * a[:, :2].sum(0) / a[:, 2].sum()
        out.append((float(Np), float(Nt), (a[:, 0] / a[:, 2]).tolist(), (a[:, 1] / a[:, 2]).tolist()))
    return out


def hat(rin, rho):
    return np.maximum(0.0, 1.0 - np.abs(rin - rho) / BAND)


def shell(o, n=12000):
    """Reference: the linear Reissner-Meissner equations of an axisymmetric orthotropic thin shell WITH bending on the
    dome's mid-surface (written for this benchmark; no finite-element code in common with the solvers). Unknowns along
    the arc: u_rho, u_z, rotation, rho H, rho V, rho M; A and D of the symmetric layup from classical lamination
    theory; pressure on the inner surface; opening: the closed crown's axial force along the meridian, no moment; base:
    u_z = 0, no rotation, no radial force. Midpoint differences on n intervals (n 3000 and 12000 agree to 5 digits)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    Pp, Nn = laminate.dome_profile(o, 40001)
    i0 = int(np.argmin(np.abs(Pp[:, 0] - RHO_OPEN)))
    Pi, nn = Pp[i0:], Nn[i0:]
    X = Pi + 0.5 * T * nn
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(X, axis=0).T))]
    si = np.r_[0, np.cumsum(np.hypot(*np.diff(Pi, axis=0).T))]
    S = np.linspace(0, s[-1], n + 1)
    h, mid = S[1], 0.5 * (S[1:] + S[:-1])
    r, rin, nr, nz = (np.interp(mid, s, v) for v in (X[:, 0], Pi[:, 0], nn[:, 0], nn[:, 1]))
    ca, sa = nz, -nr                                                    # the meridian's direction, pole to base
    q = P * rin / r * np.diff(np.interp(S, s, si)) / h                  # inner surface's pressure per mid-surface area
    pr = clt.ply_props(UD, {})
    Q = [clt.qbar(clt.Q0(pr), ang) for _t, ang in LAY]
    z = np.cumsum([0.0] + [t for t, _a in LAY]) - 0.5 * T
    A = sum(Qk * (z[k + 1] - z[k]) for k, Qk in enumerate(Q))
    D = sum(Qk * (z[k + 1] ** 3 - z[k] ** 3) / 3 for k, Qk in enumerate(Q))

    def row(**kw):
        v = np.zeros((n, 6))
        for key, val in kw.items():
            v[:, int(key[1])] = val
        return v
    es = row(y3=ca / r / A[0, 0], y4=sa / r / A[0, 0], y0=-A[0, 1] / A[0, 0] / r)
    et, kt = row(y0=1 / r), row(y2=ca / r)
    ks = row(y5=1 / r / D[0, 0], y2=-D[0, 1] / D[0, 0] * ca / r)
    Nt, Mt, be = A[0, 1] * es + A[1, 1] * et, D[0, 1] * ks + D[1, 1] * kt, row(y2=1.0)
    K = np.stack([es * ca[:, None] - be * sa[:, None], es * sa[:, None] + be * ca[:, None], ks, Nt, 0 * es,
                  Mt * ca[:, None] + row(y3=sa, y4=-ca)], 1)
    F = np.zeros(6 * n + 6)
    F[3:6 * n:6], F[4:6 * n:6] = -r * q * nr, -r * q * nz
    e = np.arange(n)
    ii, jj, vv = [], [], []
    for a in range(6):
        for c in range(6):
            ii += [6 * e + a] * 2
            jj += [6 * e + c, 6 * e + 6 + c]
            vv += [-(a == c) / h - K[:, a, c] / 2, (a == c) / h - K[:, a, c] / 2]
    pull = P * Pi[0, 0] ** 2 / (2 * nn[0, 0])
    for k, (dof, at, val) in enumerate([(3, 0, pull * nn[0, 1]), (4, 0, -pull * nn[0, 0]), (5, 0, 0.0), (1, n, 0.0),
                                        (2, n, 0.0), (3, n, 0.0)]):
        ii.append([6 * n + k])
        jj.append([6 * at + dof])
        vv.append([1.0])
        F[6 * n + k] = val
    y = spsolve(coo_matrix((np.concatenate(vv), (np.concatenate(ii), np.concatenate(jj)))).tocsc(), F).reshape(-1, 6)
    ym = 0.5 * (y[1:] + y[:-1])
    es, et, ks, kt = (np.einsum("ni,ni->n", v, ym) for v in (es, et, ks, kt))
    # z outward, d(normal)/ds = -(d angle/ds) tangent: the strain at height z is e - z k
    plies = [Q[k][:2, :2] @ np.array([es - zm * ks, et - zm * kt]) for k, zm in enumerate(0.5 * (z[1:] + z[:-1]))]
    return dict(rin=rin, r=r, Np=A[0, 0] * es + A[0, 1] * et, Nt=A[0, 1] * es + A[1, 1] * et, plies=plies,
                base=abs(y[-1, 4]) * math.pi / 2)


def shell_at(sh, rho):
    """The shell reference averaged with the same weight as resultants(): (N_phi, N_theta, ply s_phi, ply s_theta)."""
    w = hat(sh["rin"], rho) * sh["r"]
    av = lambda v: float((w * v).sum() / w.sum())  # noqa: E731
    return av(sh["Np"]), av(sh["Nt"]), [av(p[0]) for p in sh["plies"]], [av(p[1]) for p in sh["plies"]]


def station(o, rho):
    Pp, Nn = laminate.dome_profile(o)
    j = int(np.argmin(np.abs(Pp[:, 0] - rho)))
    return Pp[j], Nn[j]


def membrane(o, q, n2):
    """Thin-shell membrane resultants at the mid-surface point of the station (q, n2: the inner surface's point and
    normal in (rho, z)): r1 of the mid-surface = r1 of the inner surface + T / 2 (parallel curve), r2 = rho / sin phi."""
    r1, _r2 = laminate.dome_radii(o, q[None, :])
    r1m = float(r1[0]) + 0.5 * T
    r2m = (q[0] + 0.5 * T * n2[0]) / n2[0]
    return P * r2m / 2, P * r2m * (1 - r2m / (2 * r1m))


def run_dome(o, tag, stations, which):
    t0 = time.time()
    st, m, tess, dd = build(o, tag)
    tb = laminate.stack(o, m.nodes)[1]
    cen = m.nodes[m.tets[:, :4]].mean(axis=1)
    dc, nrm, hoop, mer = laminate.dome_coords(o, cen)
    inside = all(np.all((dc[m.tet_ply == k] > tb[k] - 1e-3) & (dc[m.tet_ply == k] < tb[k + 1] + 1e-3))
                 for k in range(len(LAY)))
    zax = np.array([0, 0, 1.0])
    ortho_ok = (np.allclose(np.einsum("ni,ni->n", nrm, hoop), 0, atol=1e-9)
                and np.allclose(np.einsum("ni,i->n", hoop, zax), 0, atol=1e-9))
    check("DM3", inside and ortho_ok, f"{tag}: {len(m.nodes):,} nodes, {len(m.tets):,} elements, plies "
          f"{np.bincount(m.tet_ply).tolist()}; every element inside its ply's band, axes orthonormal "
          f"({time.time() - t0:.0f} s to mesh)")
    names = [n for n in solvers.available_for(st) if not which or n in which]
    got = {}
    for name in names:
        t1 = time.time()
        if SAVED:                                       # score an earlier run's displacements again, nothing solved
            z = np.load(os.path.join(OUT, tag, name, "result.npz"), allow_pickle=True)
            if not np.allclose(z["nodes"], m.nodes):
                raise RuntimeError(f"{tag} {name}: the saved result belongs to another mesh")
            disp, reaction = z["disp"], z["reaction"]
        else:
            r = solvers.run(name, st, m, os.path.join(OUT, tag, name))
            disp, reaction = r.disp, r.reaction
        got[name] = resultants(o, m, disp, stations, straight=name == "scikit-fem")
        REACT[(tag, name)] = float(reaction[2]) if reaction is not None else float("nan")
        print(f"     {name}: {time.time() - t1:.0f} s", flush=True)
    return got, names


LIGHT = dict(a=20.0, b=10.0, R=36.0, r=6.8, ply=0.3, size=0.9, open=5.0, st_e=[10.0, 13.0, 16.0], st_c=9.0, band=1.0)
THIN = dict(a=60.0, b=30.0, R=108.0, r=20.4, ply=0.2, size=1.2, open=12.0, st_e=[30.0, 38.0, 46.0], st_c=25.0, band=2.0)
CASE = dict(LIGHT)
BAND = 1.0
SAVED = False
REACT = {}


def configure(case):
    global T, LAY, RHO_OPEN, BAND
    CASE.clear()
    CASE.update(case)
    t = case["ply"]
    LAY = [(t, 0.0), (t, 90.0), (t, 0.0)]
    T = 3 * t
    RHO_OPEN = case["open"]
    BAND = case["band"]


def main(which=None):
    which = list(which or [])
    global SAVED
    thin, SAVED = "thin" in which, "saved" in which
    which = [w for w in which if w not in ("thin", "saved")]
    configure(THIN if thin else LIGHT)
    a, b_, R, r_ = CASE["a"], CASE["b"], CASE["R"], CASE["r"]
    tag_ = "thin " if thin else ""
    # shell theory is scored on the thin case (R / t 100-180); the light case (R / t 22-44: the thin-shell error is a
    # few per cent) checks equilibrium and the solvers' agreement and reports the comparison
    tol_m = 0.03 if thin else None

    def score(tag, good, text):
        if tol_m is None:
            print(f"{tag} (light case, reported) {text}", flush=True)
        else:
            check(tag, good, text)
    def compare(tag, what, row, ref, mem):
        (Np, Nt, sm, sh), (rp, rt, r0, r9) = row, ref
        # hoop and ply stresses are judged on the meridional scale (the hoop resultant passes through zero on a 2:1
        # head); each ply's mean stress includes the bending
        e_p, e_t = (Np - rp) / rp, (Nt - rt) / rp
        scale = max(abs(x) for x in r0 + r9)
        e_s = max(abs(x - y) for x, y in zip([sm[0], sm[2], sh[1]], [r0[0], r0[2], r9[1]])) / scale
        tm = tol_m or 0.0
        score(tag, abs(e_p) < 0.01 and abs(e_t) < tm and e_s < tm,
              f"{what}: N_phi {Np:.4f} (shell theory {rp:.4f}, {e_p * 100:+.2f} %; membrane {mem[0]:.4f}), N_theta "
              f"{Nt:.4f} (shell theory {rt:.4f}, {e_t * 100:+.2f} % of N_phi; membrane {mem[1]:.4f}), 0 deg plies s_phi "
              f"{sm[0]:.2f} / {sm[2]:.2f} ({r0[0]:.2f} / {r0[2]:.2f}), 90 deg ply s_theta {sh[1]:.2f} ({r9[1]:.2f}) MPa, "
              f"worst ply {e_s * 100:.2f} %")

    oe = dict(UD, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[list(x) for x in LAY], layup_kind="ellipsoid",
              axis_point=[0, 0, 0], axis_dir=[0, 0, 1], dome={"a": a, "b": b_})
    st_e = CASE["st_e"]
    got, names = run_dome(oe, tag_ + "ellipsoid", st_e, which)
    sh_e = shell(oe)
    for name, rows in got.items():
        rz = -REACT[(tag_ + "ellipsoid", name)]
        rex = P * math.pi * a * a / 4
        check("DM3", abs(rz - rex) / rex < 5e-3, f"{tag_}ellipsoid {name:10s}: base reaction {rz:.4f} N (p pi a^2 / 4 = "
              f"{rex:.4f})")
        for rho, row in zip(st_e, rows):
            compare("DM1", f"{tag_}ellipsoid {name:10s} rho {rho:g}", row, shell_at(sh_e, rho), membrane(oe, *station(
                oe, rho)))
        nt = [row[1] for row in rows]
        check("DM1", nt[0] > nt[-1], f"{tag_}ellipsoid {name}: hoop resultant falls towards the equator "
              f"({', '.join(f'{x:.3f}' for x in nt)} N/mm)")
    agree(tag_ + "ellipsoid", got)
    ot = dict(oe, layup_kind="torisphere", dome={"a": a, "R": R, "r": r_})
    zc = -math.sqrt((R - r_) ** 2 - (a - r_) ** 2)
    beta = math.atan2(a - r_, -zc)
    rho_k = (a - r_) + r_ * math.sin(0.5 * (beta + math.pi / 2))
    st_t = [CASE["st_c"], rho_k]
    got, names = run_dome(ot, tag_ + "torisphere", st_t, which)
    sh_t = shell(ot)
    for what, ref in ((tag_ + "ellipsoid", sh_e), (tag_ + "torisphere", sh_t)):
        rex = P * math.pi * a * a / 4
        check("DM0", abs(ref["base"] - rex) / rex < 1e-3, f"{what}: the shell reference's own base reaction "
              f"{ref['base']:.4f} N (p pi a^2 / 4 = {rex:.4f})")
    for name, rows in got.items():
        rz = -REACT[(tag_ + "torisphere", name)]
        rex = P * math.pi * a * a / 4
        check("DM3", abs(rz - rex) / rex < 5e-3, f"{tag_}torisphere {name:10s}: base reaction {rz:.4f} N "
              f"(p pi a^2 / 4 = {rex:.4f})")
        for where, rho, row in zip(("crown", "knuckle"), st_t, rows):
            compare("DM2", f"{tag_}torisphere {where} {name:10s}", row, shell_at(sh_t, rho),
                    membrane(ot, *station(ot, rho)))
        check("DM2", rows[1][1] < 0, f"{tag_}torisphere {name}: the knuckle's hoop resultant is compressive "
              f"({rows[1][1]:.4f} N/mm)")
    agree(tag_ + "torisphere", got)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


def agree(tag, got):
    """The solvers' spread on N_phi and N_theta at every station, judged on the station's N_phi (N_theta passes
    through zero on a 2:1 head)."""
    if len(got) < 3:
        check("DM3", False, f"{tag}: only {list(got)} offered for a dome layup (three expected)")
        return
    vals = np.array([[x for row in rows for x in row[:2]] for rows in got.values()])
    scale = np.repeat(np.abs(vals[:, 0::2]).max(0), 2)
    sp = float(((vals.max(0) - vals.min(0)) / np.maximum(scale, 1e-9)).max())
    check("DM3", sp < 0.01, f"{tag}: {len(got)} solvers agree on every resultant within {sp * 100:.3f} % of N_phi")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
