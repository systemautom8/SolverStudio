"""Laminates laid on ellipsoidal and torispherical domes (close-out B16; structural/laminate.py layup_kind "ellipsoid" /
"torisphere"): thin-shell membrane theory and the three laminate solvers (CalculiX, scikit-fem, FEniCSx).

Model: a quarter of the dome (90 deg sector, symmetry rollers on x = 0 and y = 0), base plane on a roller (z fixed:
the meridian is vertical there, as membrane theory's support), internal pressure p = 1 MPa on the inner surface, a
polar opening of radius 5 mm whose edge face (cut along the normal) carries the axial force p pi rho_o^2 that a closed
crown would transmit. Layup [0/90/0] of 0.2 mm plies (meridian / hoop / meridian), CFRP UD preset. Linear tetrahedra
(the membrane state needs no bending accuracy), element size 0.4 mm.

Membrane theory (Jawad, research_composite_damage.md 8): N_phi = p r2 / 2, N_theta = p r2 (1 - r2 / (2 r1)), r1 the
meridional radius of curvature, r2 the distance along the normal to the axis; ellipsoid r1 = a^2 b^2 / s^1.5,
r2 = a^2 / s^0.5, s = a^2 sin^2 phi + b^2 cos^2 phi; torisphere: crown r1 = r2 = R (N = p R / 2), knuckle r1 = r.
The laminate's ply stresses follow from classical lamination theory: eps = A^-1 N, sigma_k = Qbar_k eps.

DM1  ellipsoid a = 20, b = 10 (2:1 head; inner surface), wall 0.6: at three stations of the meridian (inner radius
     12, 15, 18 mm, azimuth 45 deg) the FE resultants through the wall against membrane theory:
     N_phi exactly from statics (the cap's axial equilibrium, any wall thickness: int sigma_phi rho ds = p rho_i^2 /
     (2 sin phi)) within 1 %; N_theta from the thin-shell formula (mid-surface radii) within 4 % (t / r2 = 0.6 / 20
     to 0.6 / 28: the thin-shell error is of that order); the 0 deg plies' meridional and the 90 deg ply's hoop stress
     against CLT within 4 %; the hoop resultant turns compressive towards the equator (a/b = 2 > sqrt 2, research 8).
DM2  torisphere a = 20, R = 36 (0.9 D), r = 6.8 (0.17 D) (the "ASME 2:1 equivalent" head of research 8): in the crown
     (inner radius 9 mm) N_phi = N_theta = p R / 2 (2 %, the crown is a sphere) and the ply stresses (CLT, 4 %); in the
     knuckle (its middle) the hoop resultant is compressive as membrane theory says (bending is strong there: the
     value is reported, not scored).
DM3  both domes: the three solvers within 1 % of each other on every compared resultant; the local axes are checked
     (normal = the profile's normal, hoop around the axis, every element inside its ply's band).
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
T = 0.6
LAY = [(0.2, 0.0), (0.2, 90.0), (0.2, 0.0)]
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


def build(o, tag, size=0.4):
    os.makedirs(os.path.join(OUT, tag), exist_ok=True)
    step = os.path.join(OUT, tag, "dome.step")
    make_step(o, step)
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, tag, "geometry"))
    m = mesher.run_mesher(laminate.geometry_with_layup(geo, o, tess.nodes), "mesh", size, 0.4,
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
    st = model.StructStudy(name=tag, type="static", material=MAT, ortho=o, quadratic=False,
                           fixtures=[model.Fixture("fix_x", [faces["x0"]]), model.Fixture("fix_y", [faces["y0"]]),
                                     model.Fixture("fix_z", [faces["z0"]])],
                           loads=[model.Load("pressure", [faces["inner"]], P),
                                  model.Load("force", [faces["open"]], P * math.pi * RHO_OPEN ** 2 / 4.0,
                                             [0.0, 0.0, 1.0])])
    return st, m, tess, dd


def resultants(o, m, disp, rho_i, az=45.0, band=0.45):
    """Through-the-wall resultants at the station whose inner point has radius rho_i (azimuth az): per ply the mean
    meridional / hoop stress of its nodes near the normal line; returns (N_phi, N_theta, W = int sigma_phi rho ds,
    meridional stress of each ply, hoop stress of each ply, inner point info)."""
    Pp, Nn = laminate.dome_profile(o)
    j = int(np.argmin(np.abs(Pp[:, 0] - rho_i)))
    q, n2 = Pp[j], Nn[j]
    c, s = math.cos(math.radians(az)), math.sin(math.radians(az))
    tb = laminate.stack(o, m.nodes)[1]
    Nphi = Nth = W = 0.0
    sm, sh = [], []
    for k, (ids, sig, _v) in enumerate(laminate.ply_stresses(m, disp, o)):
        X = m.nodes[ids]
        rho = np.hypot(X[:, 0], X[:, 1])
        zz = X[:, 2]
        d2 = np.stack([rho - q[0], zz - q[1]], 1)
        along = d2 @ n2
        perp = np.abs(d2 @ np.array([-n2[1], n2[0]]))
        azd = np.abs(np.degrees(np.arctan2(X[:, 1], X[:, 0])) - az) * math.pi / 180 * rho
        sel = (perp < band) & (azd < band) & (along > tb[k] - 1e-6) & (along < tb[k + 1] + 1e-6)
        if sel.sum() < 3:
            raise RuntimeError(f"too few nodes at the station (ply {k + 1}: {int(sel.sum())})")
        _d, nr, hp, mr = laminate.dome_coords(o, X[sel])
        sp = float(np.einsum("ni,nij,nj->n", mr, sig[sel], mr).mean())
        st_ = float(np.einsum("ni,nij,nj->n", hp, sig[sel], hp).mean())
        tk = tb[k + 1] - tb[k]
        Nphi += sp * tk
        Nth += st_ * tk
        W += sp * tk * (q[0] + n2[0] * 0.5 * (tb[k] + tb[k + 1]))
        sm.append(sp)
        sh.append(st_)
    return Nphi, Nth, W, sm, sh, (q, n2)


def membrane(o, q, n2):
    """Thin-shell membrane resultants at the mid-surface point of the station (q, n2: the inner surface's point and
    normal in (rho, z)): r1 of the mid-surface = r1 of the inner surface + T / 2 (parallel curve), r2 = rho / sin phi."""
    r1, _r2 = laminate.dome_radii(o, q[None, :])
    r1m = float(r1[0]) + 0.5 * T
    r2m = (q[0] + 0.5 * T * n2[0]) / n2[0]
    return P * r2m / 2, P * r2m * (1 - r2m / (2 * r1m))


def clt_plies(Nphi, Nth):
    p = clt.ply_props(UD, {})
    L = clt.Laminate(p, LAY)                          # x = meridian, y = hoop
    e0 = np.linalg.solve(L.A(), [Nphi, Nth, 0.0])
    s = L.ply_stresses(e0)
    return [s[0, 0], s[2, 0]], s[1, 0]                # 0 deg plies: s11 = meridional; 90 deg ply: s11 = hoop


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
        r = solvers.run(name, st, m, os.path.join(OUT, tag, name))
        got[name] = [resultants(o, m, r.disp, rho) for rho in stations]
        print(f"     {name}: {time.time() - t1:.0f} s", flush=True)
    return got, names


def main(which=None):
    which = which or []
    # DM1 ellipsoid
    oe = dict(UD, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[list(x) for x in LAY], layup_kind="ellipsoid",
              axis_point=[0, 0, 0], axis_dir=[0, 0, 1], dome={"a": 20.0, "b": 10.0})
    st_e = [12.0, 15.0, 18.0]
    got, names = run_dome(oe, "ellipsoid", st_e, which)
    for name, rows in got.items():
        for rho, (Np, Nt, W, sm, sh, (q, n2)) in zip(st_e, rows):
            Wex = P * q[0] ** 2 / (2 * n2[0])
            mp, mt = membrane(oe, q, n2)
            c0, c90 = clt_plies(mp, mt)
            e_w, e_t = (W - Wex) / Wex, (Nt - mt) / abs(mt) if abs(mt) > 1e-3 else 0.0
            e_s0 = max(abs(sm[0] - c0[0]), abs(sm[2] - c0[1])) / max(abs(c0[0]), 1e-9)
            e_s9 = abs(sh[1] - c90) / max(abs(c90), 1e-9)
            check("DM1", abs(e_w) < 0.01 and abs(e_t) < 0.04 and e_s0 < 0.04 and e_s9 < 0.04,
                  f"ellipsoid {name:10s} rho {rho:g}: int s_phi rho ds {W:.4f} (statics {Wex:.4f}, {e_w * 100:+.2f} %), "
                  f"N_phi {Np:.4f} (membrane {mp:.4f}), N_theta {Nt:.4f} (membrane {mt:.4f}, {e_t * 100:+.2f} %), "
                  f"0 deg ply s_phi {sm[0]:.2f}/{sm[2]:.2f} (CLT {c0[0]:.2f}/{c0[1]:.2f}), 90 deg ply s_theta "
                  f"{sh[1]:.2f} (CLT {c90:.2f}) MPa")
        nt = [row[1] for row in rows]
        check("DM1", nt[0] > nt[-1], f"ellipsoid {name}: hoop resultant falls towards the equator "
              f"({', '.join(f'{x:.3f}' for x in nt)} N/mm)")
    agree("ellipsoid", got)
    # DM2 torisphere
    ot = dict(oe, layup_kind="torisphere", dome={"a": 20.0, "R": 36.0, "r": 6.8})
    zc = -math.sqrt((36 - 6.8) ** 2 - (20 - 6.8) ** 2)
    beta = math.atan2(20 - 6.8, -zc)
    rho_k = (20 - 6.8) + 6.8 * math.sin(0.5 * (beta + math.pi / 2))
    st_t = [9.0, rho_k]
    got, names = run_dome(ot, "torisphere", st_t, which)
    for name, rows in got.items():
        (Np, Nt, W, sm, sh, (q, n2)), kn = rows
        mc = P * 36.0 / 2 * (1 + 0.5 * T / 36.0)        # mid-surface crown radius
        c0, c90 = clt_plies(mc, mc)
        e1, e2 = (Np - mc) / mc, (Nt - mc) / mc
        e_s = max(abs(sm[0] - c0[0]) / c0[0], abs(sh[1] - c90) / c90)
        check("DM2", abs(e1) < 0.02 and abs(e2) < 0.02 and e_s < 0.04,
              f"torisphere crown {name:10s}: N_phi {Np:.4f}, N_theta {Nt:.4f} (membrane p R / 2 = {mc:.4f}: "
              f"{e1 * 100:+.2f} / {e2 * 100:+.2f} %), ply stresses vs CLT {e_s * 100:.2f} %")
        mp, mt = membrane(ot, kn[5][0], kn[5][1])
        check("DM2", kn[1] < 0 and mt < 0, f"torisphere knuckle {name:10s}: N_theta {kn[1]:.4f} N/mm (membrane "
              f"{mt:.4f}: compressive in both; N_phi {kn[0]:.4f}, membrane {mp:.4f}; bending is strong here)")
    agree("torisphere", got)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


def agree(tag, got):
    if len(got) < 3:
        check("DM3", False, f"{tag}: only {list(got)} offered for a dome layup (three expected)")
        return
    vals = np.array([[x for row in rows for x in row[:2]] for rows in got.values()])
    ref = np.abs(vals).max(0)
    sp = float(((vals.max(0) - vals.min(0)) / np.maximum(ref, 1e-9)).max())
    check("DM3", sp < 0.01, f"{tag}: {len(got)} solvers agree on every resultant within {sp * 100:.3f} %")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
