"""Laminates laid on a sphere (structural/laminate.py, layup_kind "sphere"): octant of a hollow sphere, inner radius
10 mm, wall 3 mm, internal pressure 10 MPa, the three cut planes on symmetry rollers.

LS1  exact: a material that is transversely isotropic about the RADIAL direction (E_t = 60 GPa in every tangent
     direction, E_r = 9 GPa, nu_tt = 0.05, nu_tr = 0.3, G_tr = 3.5 GPa), three plies [0/45/90] of 1 mm (the angle
     does not matter for such a material - the plies still cut the mesh). Spherically symmetric:
         u = A r^k1 + B r^k2,  k^2 + k - 2 (C_tt + C_tp - C_rt) / C_rr = 0,
         sigma_r = C_rr u' + 2 C_rt u / r,  sigma_t = C_rt u' + (C_tt + C_tp) u / r,
     sigma_r(a) = -p, sigma_r(b) = 0 (stiffnesses taken by hand from the 6 x 6 matrix, not from the module).
     Pole axis (1, -1, 0): it misses the octant, and the answer must not depend on it.
     Checked for every solver: radial displacement at the bore and the outside and the hoop stress at mid-wall
     within 1.5 %; the solvers within 0.5 % of each other.
LS2  [0/90/0] CFRP UD (meridian / hoop / meridian), 1 mm each: no exact solution - the three solvers must agree
     within 1 % on the largest displacement and the largest ply von Mises stress (CalculiX takes each element's axes
     at its centroid, scikit-fem and FEniCSx at every integration point - the agreement shows that is fine at this
     mesh size).
LS3  the local axes: on the equator they are the cylinder's (radial, hoop, axial); a part reaching the pole axis is
     refused with a plain message; every element lies within its ply's radii.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, ortho, laminate  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "laminate_sphere")
MAT = materials.Material("carrier", 1600.0, 60.0, 0.3, 0, 0, 0).to_dict()
RI, WALL, P = 10.0, 3.0, 10.0
TI = dict(E1=60, E2=60, E3=9, nu12=0.05, nu13=0.3, nu23=0.3, G12=60 / (2 * 1.05), G13=3.5, G23=3.5)
UD = dict(ortho.PRESETS["CFRP UD (T300/epoxy-like)"])
POLE = [1.0, -1.0, 0.0]


def make_step(path):
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    a = occ.addSphere(0, 0, 0, RI + WALL)
    b = occ.addSphere(0, 0, 0, RI)
    c = occ.addBox(0, 0, 0, 2 * (RI + WALL), 2 * (RI + WALL), 2 * (RI + WALL))
    t, _ = occ.cut([(3, a)], [(3, b)])
    occ.intersect(t, [(3, c)])
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def exact_sphere(p):
    C6 = ortho.local_C(TI)                       # material 3 = radial
    crr, crt, ctt, ctp = C6[2, 2], C6[0, 2], C6[0, 0], C6[0, 1]
    q = 2 * (ctt + ctp - crt) / crr
    k1, k2 = (-1 + math.sqrt(1 + 4 * q)) / 2, (-1 - math.sqrt(1 + 4 * q)) / 2
    a, b = RI, RI + WALL

    def sr(k, r):
        return (crr * k + 2 * crt) * r ** (k - 1)
    A, B = np.linalg.solve([[sr(k1, a), sr(k2, a)], [sr(k1, b), sr(k2, b)]], [-p, 0.0])

    def at(r):
        u = A * r ** k1 + B * r ** k2
        du = A * k1 * r ** (k1 - 1) + B * k2 * r ** (k2 - 1)
        return u, crr * du + 2 * crt * u / r, crt * du + (ctt + ctp) * u / r
    return at


def model_for(mat, layup, tag, size):
    os.makedirs(OUT, exist_ok=True)
    step = os.path.join(OUT, "octant.step")
    if not os.path.exists(step):
        make_step(step)
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
    o = dict(mat, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[list(x) for x in layup], layup_kind="sphere",
             axis_point=[0, 0, 0], axis_dir=POLE)
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, tag, "geometry"))
    m = mesher.run_mesher(laminate.geometry_with_layup(geo, o, tess.nodes), "mesh2", size, 0.4,
                          os.path.join(OUT, tag, "mesh"))
    # faces told apart by their nodes (a centroid test picks the outer sphere for a point on the inner one)
    def where(test):
        hit = [int(q) for q in m.faces if test(m.nodes[m.face_nodes([q])])]
        if len(hit) != 1:
            raise RuntimeError(f"face lookup found {hit}")
        return hit[0]
    faces = dict(bore=where(lambda X: np.allclose(np.linalg.norm(X, axis=1), RI, atol=1e-3)),
                 x0=where(lambda X: np.allclose(X[:, 0], 0.0, atol=1e-6)),
                 y0=where(lambda X: np.allclose(X[:, 1], 0.0, atol=1e-6)),
                 z0=where(lambda X: np.allclose(X[:, 2], 0.0, atol=1e-6)))
    st = model.StructStudy(name=tag, type="static", material=MAT, ortho=o,
                           fixtures=[model.Fixture("fix_x", [faces["x0"]]), model.Fixture("fix_y", [faces["y0"]]),
                                     model.Fixture("fix_z", [faces["z0"]])],
                           loads=[model.Load("pressure", [faces["bore"]], P)])
    return st, m, tess, faces


def main(which=None):
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)

    # LS3: local axes
    oc = dict(UD, layup=[[1, 0]], layup_kind="cylinder", axis_point=[0, 0, 0], axis_dir=[0, 0, 1])
    os_ = dict(oc, layup_kind="sphere")
    X = np.array([[11.0, 2.0, 0.0], [-3.0, 12.0, 0.0]])
    fc, fs = laminate.cyl_frames(oc, X), laminate.cyl_frames(os_, X)
    same = all(np.allclose(np.broadcast_to(a, b.shape), b) for a, b in zip(fc[1:], fs[1:]))
    try:
        laminate.stack(dict(os_, layup=[[3.0, 0]]), np.array([[0, 0, 10.0], [0, 0, 13.0], [5, 0, 11.0]]))
        refused = False
    except ValueError as e:
        refused = "pole" in str(e)
    check("LS3", same and refused, "on the equator the sphere's axes equal the cylinder's; a part on the pole axis is "
                                   "refused")

    # LS1 exact
    st, m, tess, faces = model_for(TI, [(1.0, 0), (1.0, 45), (1.0, 90)], "LS1", 0.6)
    _n, rb = laminate.stack(st.ortho, tess.nodes)
    rr = np.linalg.norm(m.nodes[m.tets[:, :4]], axis=2)
    inside = all(np.all((rr[m.tet_ply == k] > rb[k] - 1e-3) & (rr[m.tet_ply == k] < rb[k + 1] + 1e-3)) for k in range(3))
    check("LS3", inside and np.allclose(rb, [10, 11, 12, 13], atol=1e-3),
          f"{len(m.nodes):,} nodes, elements per ply {np.bincount(m.tet_ply).tolist()}, every element inside its ply's radii")
    at = exact_sphere(P)
    R = np.linalg.norm(m.nodes, axis=1)
    rh = m.nodes / R[:, None]
    names = [n for n in solvers.available_for(st) if not which or n in which]
    if len(names) < 2:
        check("LS1", False, f"only {names} offered for a spherical layup")
    vals = {}
    for name in names:
        r = solvers.run(name, st, m, os.path.join(OUT, "LS1", name))
        ur = np.einsum("ni,ni->n", r.disp, rh)
        ub, uo = float(ur[np.abs(R - RI) < 1e-3].mean()), float(ur[np.abs(R - RI - WALL) < 1e-3].mean())
        # hoop stress at mid-wall from the plies' stresses (radius 11.5 mm: middle of ply 2)
        sig = None
        for ids, s, _v in laminate.ply_stresses(m, r.disp, st.ortho):
            sel = np.abs(R[ids] - 11.5) < 0.35
            if sel.any():
                n_ = rh[ids][sel]
                tdir = np.cross(n_, np.array([0.0, 0.0, 1.0]))
                ok_ = np.linalg.norm(tdir, axis=1) > 0.3
                tdir = tdir[ok_] / np.linalg.norm(tdir[ok_], axis=1)[:, None]
                sig = float(np.einsum("ni,nij,nj->n", tdir, s[sel][ok_], tdir).mean())
        ex = [at(RI)[0], at(RI + WALL)[0], at(11.5)[2]]
        got = [ub, uo, sig]
        err = [(g - e) / e * 100 for g, e in zip(got, ex)]
        vals[name] = got
        check("LS1", max(abs(e) for e in err) < 1.5,
              f"{name:10s} u bore {ub:.6f} (exact {ex[0]:.6f}, {err[0]:+.2f} %), u outside {uo:.6f} ({ex[1]:.6f}, "
              f"{err[1]:+.2f} %), hoop stress at r 11.5 {sig:.3f} MPa ({ex[2]:.3f}, {err[2]:+.2f} %)")
    if len(vals) >= 2:
        arr = np.array(list(vals.values()))
        sp = float((np.abs(arr.max(0) - arr.min(0)) / np.abs(arr).max(0)).max())
        check("LS1", sp < 0.005, f"solvers agree within {sp * 100:.3f} %")

    # LS2 [0/90/0] CFRP
    st, m, tess, faces = model_for(UD, [(1.0, 0), (1.0, 90), (1.0, 0)], "LS2", 0.6)
    names = [n for n in solvers.available_for(st) if not which or n in which]
    got = {}
    for name in names:
        r = solvers.run(name, st, m, os.path.join(OUT, "LS2", name))
        dmax = float(np.linalg.norm(r.disp, axis=1).max())
        vm = float(laminate.nodal_von_mises(m, r.disp, st.ortho).max())
        got[name] = (dmax, vm)
        print(f"LS2 {name:10s} largest displacement {dmax:.6f} mm, largest ply von Mises {vm:.3f} MPa", flush=True)
    if len(got) >= 2:
        a = np.array(list(got.values()))
        sp = (a.max(0) - a.min(0)) / a.max(0)
        check("LS2", len(got) >= 3 and sp[0] < 0.01 and sp[1] < 0.01,
              f"{len(got)} solvers: displacement within {sp[0] * 100:.3f} %, ply von Mises within {sp[1] * 100:.3f} %")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
