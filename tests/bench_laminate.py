"""Layered laminates (structural/laminate.py): exact 3-D elasticity solutions and consistency checks.

Material: the CFRP UD preset (E1 135, E2 = E3 10, G12 = G13 5, G23 3.45 GPa, nu12 = nu13 0.3, nu23 0.45), density
1600 kg/m3.

LM1-LM3  Cylindrical bending of a simply supported cross-ply strip under uniform pressure, plane strain across the
         width (Pagano's problem, J. Composite Materials 3 (1969) 398). The reference is NOT a table from memory: the
         3-D elasticity equations of each ply are integrated exactly here (state vector u, w, tau_xz, sigma_z with a
         matrix exponential per ply, continuity at the interfaces, tractions on both surfaces; the uniform load as
         its Fourier sine series) in 100-digit arithmetic - see exact_strip(). FE model: half the span (support at
         one end: w = 0 on the end face; symmetry at the other; both sides held in y), pressure on the top face.
             LM1  [0/90/0], span / thickness = 4     LM2  [90/0], span / thickness = 4
             LM3  [0/90/0], span / thickness = 10
         Checked per solver against the exact solution (tolerance 2 %): deflection at mid-thickness, the bending
         stress sigma_x inside the lowest and the highest ply, the transverse shear tau_xz at mid-thickness at the
         quarter span; and the solvers among themselves (0.5 %).
LM4      The same strip as a frequency study: lowest natural frequency against the exact plane-strain value (the
         same integration with the inertia terms; the frequency where the boundary-value problem becomes singular).
LM5      Thin limit: for span / thickness = 100 the exact solution must reproduce classical lamination theory,
         w = 5 q L^4 / (384 D11) with the plane-strain bending stiffness (a check of exact_strip itself, no solver).
LM6      Rotation: a one-ply layup at 30 deg must give the same result as the homogeneous orthotropic part with its
         fibre direction turned by 30 deg (same mesh; difference < 1e-6), and a [30/30/30] layup on the sliced mesh
         the same as the homogeneous part on that mesh.
LM7      Angle-ply plate [45/-45/-45/45], clamped at one end, pressure on top: no exact solution - the three solvers
         must agree (static: tip deflection and largest ply stress, 0.5 %; frequency: first three modes, 0.5 %), and
         the element-wise ply stresses must jump at the +45/-45 interfaces.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, ortho, laminate  # noqa: E402
from solverstudio.modules.structural.stress import _dN10  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "laminate")
UD = dict(ortho.PRESETS["CFRP UD (T300/epoxy-like)"])
RHO = 1600.0
MAT = materials.Material("carrier", RHO, 135.0, 0.3, 0, 0, 0).to_dict()
Q = 1.0            # MPa


# ------------------------------------------------------------------------------------------ exact solution
def _layer_matrix(C, p, rho_w2=0.0):
    """d/dz [U, W, T, S] = A [U, W, T, S] for u = U cos(px), w = W sin(px), tau_xz = T cos(px), sigma_z = S sin(px)
    in a layer with stiffness tensor C (global axes; x-z plane strain). rho_w2 = density x omega^2 (free vibration)."""
    import mpmath as mp
    C11, C13, C33, C55 = (mp.mpf(float(C[0, 0, 0, 0])), mp.mpf(float(C[0, 0, 2, 2])), mp.mpf(float(C[2, 2, 2, 2])),
                          mp.mpf(float(C[0, 2, 0, 2])))
    return mp.matrix([[0, -p, 1 / C55, 0],
                      [C13 * p / C33, 0, 0, 1 / C33],
                      [(C11 - C13 ** 2 / C33) * p ** 2 - rho_w2, 0, 0, -C13 * p / C33],
                      [0, -rho_w2, p, 0]]), (C11, C13, C33, C55)


def exact_strip(layup, L, q, points, n_max=81):
    """Uniform pressure q on the top face (z = h) of a simply supported strip (x = 0 and x = L), plies listed from
    z = 0. points: list of (x, z). Returns per point dict(u, w, sx, sz, txz)."""
    import mpmath as mp
    mp.mp.dps = 100
    Cs = laminate.ply_tensors(dict(UD, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=layup))
    th = [mp.mpf(t) for t, _a in layup]
    zb = [mp.mpf(0)]
    for t in th:
        zb.append(zb[-1] + t)
    out = [dict(u=mp.mpf(0), w=mp.mpf(0), sx=mp.mpf(0), sz=mp.mpf(0), txz=mp.mpf(0)) for _ in points]
    for n in range(1, n_max + 1, 2):
        p = n * mp.pi / mp.mpf(L)
        qn = 4 * mp.mpf(q) / (n * mp.pi)
        mats = [_layer_matrix(C, p) for C in Cs]
        T = mp.eye(4)
        for (A, _c), t in zip(mats, th):
            T = mp.expm(A * t) * T
        # bottom state [U0, W0, 0, 0] -> top: T = 0, S = -qn
        M = mp.matrix([[T[2, 0], T[2, 1]], [T[3, 0], T[3, 1]]])
        U0, W0 = mp.lu_solve(M, mp.matrix([0, -qn]))
        y0 = mp.matrix([U0, W0, 0, 0])
        for i, (x, z) in enumerate(points):
            z = mp.mpf(z)
            y = y0
            for k, ((A, c), t) in enumerate(zip(mats, th)):
                if z <= zb[k + 1] or k == len(th) - 1:
                    y = mp.expm(A * (z - zb[k])) * y
                    C11, C13, C33, C55 = c
                    break
                y = mp.expm(A * t) * y
            U, W, Tt, S = y
            dW = (S + C13 * p * U) / C33
            sn, cs = mp.sin(p * x), mp.cos(p * x)
            out[i]["u"] += U * cs
            out[i]["w"] += W * sn
            out[i]["sx"] += (-C11 * p * U + C13 * dW) * sn
            out[i]["sz"] += S * sn
            out[i]["txz"] += Tt * cs
    return [{k: float(v) for k, v in o.items()} for o in out]


def exact_frequency(layup, L, rho):
    """Lowest natural frequency (Hz) of the n = 1 plane-strain mode of the simply supported strip. rho in t/mm^3."""
    import mpmath as mp
    mp.mp.dps = 60
    Cs = laminate.ply_tensors(dict(UD, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=layup))
    p = mp.pi / mp.mpf(L)

    def det(w):
        T = mp.eye(4)
        for C, (t, _a) in zip(Cs, layup):
            T = mp.expm(_layer_matrix(C, p, mp.mpf(rho) * w ** 2)[0] * mp.mpf(t)) * T
        return T[2, 0] * T[3, 1] - T[2, 1] * T[3, 0]
    # bracket the first sign change upward from a low frequency, then bisect
    w0 = mp.mpf(1)
    f0 = det(w0)
    w1 = w0
    for _ in range(4000):
        w1 = w1 * mp.mpf("1.01") + 50
        if det(w1) * f0 < 0:
            break
        w0 = w1
    return float(mp.findroot(det, (w0, w1), solver="anderson") / (2 * mp.pi))


def clt_deflection(layup, L, q):
    """Classical lamination theory, cylindrical bending, plane strain: w_max = 5 q L^4 / (384 D*), with
    D* = D11 - B11^2 / A11 (reduced stiffness when the laminate is unsymmetric). Per unit width."""
    Cs = laminate.ply_tensors(dict(UD, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=layup))
    h = sum(t for t, _a in layup)
    A = B = D = 0.0
    z0 = -h / 2
    for C, (t, _a) in zip(Cs, layup):
        Qb = C[0, 0, 0, 0] - C[0, 0, 2, 2] ** 2 / C[2, 2, 2, 2]          # sigma_z = 0, eps_y = 0
        z1 = z0 + t
        A += Qb * (z1 - z0)
        B += Qb * (z1 ** 2 - z0 ** 2) / 2
        D += Qb * (z1 ** 3 - z0 ** 3) / 3
        z0 = z1
    return 5 * q * L ** 4 / (384 * (D - B * B / A))


# ------------------------------------------------------------------------------------------ FE evaluation
class Field:
    """Evaluate a 10-node tetrahedral displacement field and its element-level stress at arbitrary points."""

    def __init__(self, mesh, disp, o):
        from scipy.spatial import cKDTree
        self.m, self.u = mesh, np.asarray(disp, float)
        self.cyl = o if laminate.is_cyl(o) else None
        self.C = laminate.element_tensors(mesh, o) if laminate.has_layup(o) else None
        self.C1 = None if laminate.has_layup(o) else ortho.C_tensor(o)
        self.tree = cKDTree(mesh.nodes[mesh.tets[:, :4]].mean(axis=1))

    def at(self, pt):
        m = self.m
        pt = np.asarray(pt, float)
        _d, cand = self.tree.query(pt, k=min(60, len(m.tets)))
        for e in np.atleast_1d(cand):
            X = m.nodes[m.tets[e, :4]]
            rst = np.linalg.solve((X[1:] - X[0]).T, pt - X[0])
            if rst.min() > -1e-9 and rst.sum() < 1 + 1e-9:
                break
        else:
            raise RuntimeError(f"point {pt} is not inside the mesh")
        r, s, t = rst
        Lb = np.array([1 - r - s - t, r, s, t])
        N = np.r_[Lb * (2 * Lb - 1), [4 * Lb[a] * Lb[b] for a, b in ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))]]
        Xe, Ue = m.nodes[m.tets[e]], self.u[m.tets[e]]
        dN = _dN10(r, s, t)
        J = np.einsum("ia,ib->ab", Xe, dN)
        dNx = dN @ np.linalg.inv(J)
        G = np.einsum("ia,ib->ab", Ue, dNx)
        eps = 0.5 * (G + G.T)
        C = self.C[e] if self.C is not None else self.C1
        if self.cyl is not None:                    # wound on a cylinder: the ply's stiffness AT this point
            C = laminate.tensors_at(self.cyl, laminate.plies(self.cyl)[int(m.tet_ply[e])][1], pt)[0]
        return N @ Ue, np.einsum("ijkl,kl->ij", C, eps), int(e)


def strip(layup, S, size, tag):
    h = sum(t for t, _a in layup)
    L = S * h
    a, b = L / 2, 2.0
    geo = {"kind": "box", "path": "", "dims": {"x": a, "y": b, "z": h}, "scale_to_mm": 1.0}
    o = dict(UD, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[list(x) for x in layup])
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, tag, "geometry"))
    m = mesher.run_mesher(laminate.geometry_with_layup(geo, o, tess.nodes), "mesh2", size, 0.4, os.path.join(OUT, tag, "mesh"))
    f = m.find_face
    fx = [model.Fixture("fix_z", [f([-a / 2, 0, h / 2])]), model.Fixture("fix_x", [f([a / 2, 0, h / 2])]),
          model.Fixture("fix_y", [f([0, -b / 2, h / 2]), f([0, b / 2, h / 2])])]
    st = model.StructStudy(name=tag, type="static", material=MAT, ortho=o, fixtures=fx,
                           loads=[model.Load("pressure", [f([0, 0, h])], Q)])
    return st, m, L, h, a


def main(which=None):
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)

    # ---- LM5: the exact solution against classical lamination theory in the thin limit
    for lay in ([(1.0, 0), (1.0, 90), (1.0, 0)], [(1.5, 90), (1.5, 0)]):
        h = sum(t for t, _a in lay)
        L = 100 * h
        w = -exact_strip(lay, L, Q, [(L / 2, h / 2)], n_max=21)[0]["w"]
        wc = clt_deflection(lay, L, Q)
        check("LM5", abs(w - wc) / wc < 0.005, f"{'/'.join(str(int(a)) for _t, a in lay):8s} span/thickness 100: exact "
              f"elasticity deflection {w:.5g} mm, classical lamination theory {wc:.5g} mm ({(w - wc) / wc * 100:+.3f} %)")

    # ---- LM1-LM3 static, LM4 frequency
    cases = (("LM1", [(1.0, 0), (1.0, 90), (1.0, 0)], 4, 0.30), ("LM2", [(1.5, 90), (1.5, 0)], 4, 0.22),
             ("LM3", [(1.0, 0), (1.0, 90), (1.0, 0)], 10, 0.40))
    for tag, lay, S, size in cases:
        st, m, L, h, a = strip(lay, S, size, tag)
        names = [n for n in solvers.available_for(st) if not which or n in which]
        if len(names) < 2 and not which:
            check(tag, False, f"only {names} available - two solvers are required")
        # points in Pagano's coordinates (x from the support); model x = xp - a/2
        zl, zh = 0.5 * lay[0][0], h - 0.5 * lay[-1][0]
        pts = [(L / 2 - 0.4, h / 2), (L / 2 - 0.4, zl), (L / 2 - 0.4, zh), (L / 4, h / 2 + (0.0 if len(lay) % 2 else 0.5 * lay[-1][0]))]
        ex = exact_strip(lay, L, Q, pts)
        ref = dict(w=ex[0]["w"], sx_low=ex[1]["sx"], sx_high=ex[2]["sx"], txz=ex[3]["txz"])
        print(f"{tag} [{'/'.join(str(int(a_)) for _t, a_ in lay)}] span/thickness {S}: {len(m.nodes):,} nodes, "
              f"{len(m.tets):,} elements, plies {np.bincount(m.tet_ply).tolist()}; exact w {ref['w']:.6g} mm, "
              f"sigma_x {ref['sx_low']:.5g} / {ref['sx_high']:.5g} MPa, tau_xz {ref['txz']:.5g} MPa", flush=True)
        got = {}
        for name in names:
            r = solvers.run(name, st, m, os.path.join(OUT, f"{tag}_{name}"))
            F = Field(m, r.disp, st.ortho)
            v = {}
            (u0, _s0, _e), (_u1, s1, _e1), (_u2, s2, _e2), (_u3, s3, _e3) = [F.at([x - a / 2, 0.0, z]) for x, z in pts]
            v = dict(w=u0[2], sx_low=s1[0, 0], sx_high=s2[0, 0], txz=s3[0, 2])
            got[name] = v
            errs = {k: (v[k] - ref[k]) / ref[k] * 100 for k in ref}
            check(tag, max(abs(e) for e in errs.values()) < 2.0,
                  f"{name:10s} w {v['w']:.6g} ({errs['w']:+.2f} %), sigma_x {v['sx_low']:.5g} ({errs['sx_low']:+.2f} %) / "
                  f"{v['sx_high']:.5g} ({errs['sx_high']:+.2f} %), tau_xz {v['txz']:.5g} ({errs['txz']:+.2f} %)")
        if len(got) >= 2:
            sp = max((max(g[k] for g in got.values()) - min(g[k] for g in got.values())) / abs(ref[k]) for k in ref)
            check(tag, sp < 0.005, f"solvers agree within {sp * 100:.3f} % on all four values")
        if tag == "LM1":
            import copy
            sf = copy.deepcopy(st)
            sf.type, sf.loads, sf.n_modes = "frequency", [], 3
            fex = exact_frequency(lay, L, RHO * 1e-12)
            fr = {}
            for name in [n for n in solvers.available_for(sf) if not which or n in which]:
                r = solvers.run(name, sf, m, os.path.join(OUT, f"LM4_{name}"))
                fr[name] = float(r.freqs[0])
                e = (fr[name] - fex) / fex * 100
                check("LM4", abs(e) < 1.0, f"{name:10s} first natural frequency {fr[name]:.2f} Hz (exact {fex:.2f} Hz, {e:+.3f} %)")
            if len(fr) >= 2:
                sp = (max(fr.values()) - min(fr.values())) / fex
                check("LM4", sp < 0.005, f"solvers agree within {sp * 100:.4f} %")

    # ---- LM6 rotation consistency
    geo = {"kind": "box", "path": "", "dims": {"x": 30, "y": 8, "z": 3}, "scale_to_mm": 1.0}
    base = dict(UD, dir1=[1, 0, 0], dir2=[0, 1, 0])
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "LM6", "geometry"))
    th = math.radians(30)
    hom = dict(base, dir1=[math.cos(th), math.sin(th), 0], dir2=[-math.sin(th), math.cos(th), 0])
    for label, lay in (("one ply at 30 deg", [[3.0, 30]]), ("[30/30/30] on the sliced mesh", [[1.0, 30]] * 3)):
        o = dict(base, layup=lay)
        m = mesher.run_mesher(laminate.geometry_with_layup(geo, o, tess.nodes), "mesh2", 1.0, 0.4,
                              os.path.join(OUT, "LM6", f"mesh{len(lay)}"))
        f = m.find_face
        kw = dict(type="static", material=MAT, fixtures=[model.Fixture("fixed", [f([-15, 0, 1.5])])],
                  loads=[model.Load("pressure", [f([0, 0, 3])], 0.05)])
        worst = 0.0
        for name in [n for n in solvers.available_for(model.StructStudy(ortho=o, **kw)) if not which or n in which]:
            ra = solvers.run(name, model.StructStudy(ortho=o, **kw), m, os.path.join(OUT, "LM6", f"lay{len(lay)}_{name}"))
            rb = solvers.run(name, model.StructStudy(ortho=hom, **kw), m, os.path.join(OUT, "LM6", f"hom{len(lay)}_{name}"))
            d = float(np.abs(ra.disp - rb.disp).max() / np.abs(rb.disp).max())
            worst = max(worst, d)
            print(f"    {name:10s} largest displacement difference {d:.2e} (tip {np.abs(rb.disp).max():.5g} mm)")
        check("LM6", worst < 1e-6, f"{label} = homogeneous part with the fibre turned 30 deg: largest difference {worst:.1e}")

    # ---- LM7 angle-ply plate, solvers against each other
    geo = {"kind": "box", "path": "", "dims": {"x": 40, "y": 12, "z": 2}, "scale_to_mm": 1.0}
    o = dict(base, layup=[[0.5, 45], [0.5, -45], [0.5, -45], [0.5, 45]])
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "LM7", "geometry"))
    m = mesher.run_mesher(laminate.geometry_with_layup(geo, o, tess.nodes), "mesh2", 0.8, 0.4, os.path.join(OUT, "LM7", "mesh"))
    f = m.find_face
    st = model.StructStudy(name="LM7", type="static", material=MAT, ortho=o, fixtures=[model.Fixture("fixed", [f([-20, 0, 1])])],
                           loads=[model.Load("pressure", [f([0, 0, 2])], 0.02)])
    tip, smax, fr = {}, {}, {}
    for name in [n for n in solvers.available_for(st) if not which or n in which]:
        r = solvers.run(name, st, m, os.path.join(OUT, "LM7", name))
        tip[name] = float(np.abs(r.disp[:, 2]).max())
        smax[name] = float(laminate.nodal_von_mises(m, r.disp, o).max())
        if name == list(tip)[0]:
            F = Field(m, r.disp, o)
            (_u, sa, ea), (_u2, sb, eb) = F.at([-5.0, 0.0, 0.5 - 0.05]), F.at([-5.0, 0.0, 0.5 + 0.05])
            jump = abs(sa[0, 1] - sb[0, 1]) / max(abs(sa[0, 1]), abs(sb[0, 1]))
            check("LM7", m.tet_ply[ea] == 0 and m.tet_ply[eb] == 1 and jump > 0.5,
                  f"in-plane shear stress just below / above the +45/-45 interface: {sa[0, 1]:.4g} / {sb[0, 1]:.4g} MPa "
                  f"(plies {m.tet_ply[ea] + 1} and {m.tet_ply[eb] + 1}) - it jumps, as it must")
    import copy
    sf = copy.deepcopy(st)
    sf.type, sf.loads, sf.n_modes = "frequency", [], 3
    for name in [n for n in solvers.available_for(sf) if not which or n in which]:
        fr[name] = [float(x) for x in solvers.run(name, sf, m, os.path.join(OUT, "LM7", "f_" + name)).freqs[:3]]
    for name in tip:
        print(f"    {name:10s} tip deflection {tip[name]:.6g} mm, largest ply von Mises {smax[name]:.5g} MPa, "
              f"modes {', '.join(f'{x:.2f}' for x in fr.get(name, []))} Hz")
    if len(tip) >= 2:
        sp = lambda d: (max(d.values()) - min(d.values())) / max(d.values())  # noqa: E731
        spf = max((max(v[i] for v in fr.values()) - min(v[i] for v in fr.values())) / max(v[i] for v in fr.values())
                  for i in range(3))
        check("LM7", sp(tip) < 0.005 and sp(smax) < 0.005 and spf < 0.005 and len(fr) >= 2,
              f"[45/-45/-45/45] plate: {len(tip)} solvers agree within {sp(tip) * 100:.3f} % (deflection), "
              f"{sp(smax) * 100:.3f} % (stress), {spf * 100:.3f} % (frequencies, {len(fr)} solvers)")
    elif not which:
        check("LM7", False, "two solvers are required")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
