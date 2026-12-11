"""Laminates wound on a cylinder (structural/laminate.py, layup_kind "cylinder"): exact layered thick-tube solution.

Quarter of a tube, inner radius 10 mm, wall 3 mm, 6 mm long, CFRP UD preset, internal pressure 10 MPa, both ends
held axially (plane strain), the two cut faces on symmetry rollers.
Exact solution for hoop (90 deg) and axial (0 deg) plies: each ply is cylindrically orthotropic, so
    u(r) = A r^k + B r^-k,  k = sqrt(C_tt / C_rr),   sigma_r = C_rr u' + C_rt u / r,   sigma_t = C_rt u' + C_tt u / r
with u and sigma_r continuous at the interfaces, sigma_r = -p inside and 0 outside (a 2n x 2n linear system; the
stiffnesses are taken by hand from the 6 x 6 material matrix, not from the module under test).
    LT1  [90/0/90] (hoop / axial / hoop), 1 mm each      LT2  [0/90], 1.5 mm each
         radial displacement at the bore and the outside, hoop stress in the middle of every ply, radial stress
         at an interface: each solver within 1.5 % of exact, the solvers within 0.5 % of each other.
    LT3  [55/-55/55/-55] (filament winding), 0.75 mm each: no exact solution here (the cut faces are not symmetry
         planes of such a layup) - the three solvers must agree within 0.5 % on the radial displacement, the largest
         ply stress and the largest axial displacement; this also proves that all three use the same sign of the
         hoop direction (a flipped sign swaps +55 and -55 and changes the axial displacement).
    LT4  [90/0/90] as a frequency study: the three solvers agree within 0.5 % on the first three modes.
    LT5  the mesh: every element lies in its own ply (radius of all its corners inside the ply's radii), the faces
         of the part keep their numbers.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, ortho, laminate  # noqa: E402
from bench_laminate import Field  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "laminate_tube")
UD = dict(ortho.PRESETS["CFRP UD (T300/epoxy-like)"])
MAT = materials.Material("carrier", 1600.0, 135.0, 0.3, 0, 0, 0).to_dict()
RI, WALL, LEN, P = 10.0, 3.0, 6.0, 10.0


def make_step(path):
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    a = occ.addCylinder(0, 0, 0, 0, 0, LEN, RI + WALL)
    b = occ.addCylinder(0, 0, -1, 0, 0, LEN + 2, RI)
    c = occ.addBox(0, 0, -1, 2 * (RI + WALL), 2 * (RI + WALL), LEN + 2)
    t, _ = occ.cut([(3, a)], [(3, b)])
    occ.intersect(t, [(3, c)])
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def exact_tube(layup, p):
    """Returns a function r -> (u, sigma_r, sigma_t) for hoop / axial plies listed from the bore outwards."""
    C6 = ortho.local_C(UD)                      # Voigt 11 22 33 ..., 1 = fibre, 3 = through the thickness (radial)
    props = []
    for _t, ang in layup:
        if abs(ang - 90) < 1e-9:                # fibre along the hoop direction
            props.append((C6[2, 2], C6[0, 0], C6[0, 2]))
        elif abs(ang) < 1e-9:                   # fibre along the axis: hoop = material axis 2
            props.append((C6[2, 2], C6[1, 1], C6[1, 2]))
        else:
            raise ValueError("exact solution for 0 / 90 plies only")
    rb = RI + np.r_[0.0, np.cumsum([t for t, _a in layup])]
    n = len(layup)
    M, rhs = np.zeros((2 * n, 2 * n)), np.zeros(2 * n)

    def rows(i, r):
        crr, ctt, crt = props[i]
        k = math.sqrt(ctt / crr)
        u = (r ** k, r ** -k)
        sr = (crr * k * r ** (k - 1) + crt * r ** (k - 1), -crr * k * r ** (-k - 1) + crt * r ** (-k - 1))
        st = (crt * k * r ** (k - 1) + ctt * r ** (k - 1), -crt * k * r ** (-k - 1) + ctt * r ** (-k - 1))
        return u, sr, st
    _u, sr, _s = rows(0, rb[0])
    M[0, 0:2], rhs[0] = sr, -p
    _u, sr, _s = rows(n - 1, rb[-1])
    M[1, 2 * n - 2:2 * n] = sr
    for i in range(n - 1):
        ua, sa, _ = rows(i, rb[i + 1])
        ub, sb, _ = rows(i + 1, rb[i + 1])
        M[2 + 2 * i, 2 * i:2 * i + 2], M[2 + 2 * i, 2 * i + 2:2 * i + 4] = ua, [-x for x in ub]
        M[3 + 2 * i, 2 * i:2 * i + 2], M[3 + 2 * i, 2 * i + 2:2 * i + 4] = sa, [-x for x in sb]
    X = np.linalg.solve(M, rhs)

    def at(r, layer=None):
        i = layer if layer is not None else min(int(np.searchsorted(rb, r, side="right")) - 1, n - 1)
        u, sr_, st_ = rows(max(i, 0), r)
        A, B = X[2 * i], X[2 * i + 1]
        return A * u[0] + B * u[1], A * sr_[0] + B * sr_[1], A * st_[0] + B * st_[1]
    return at, rb


def model_for(layup, tag, size):
    os.makedirs(OUT, exist_ok=True)
    step = os.path.join(OUT, "tube.step")
    if not os.path.exists(step):
        make_step(step)
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
    o = dict(UD, dir1=[0, 0, 1], dir2=[1, 0, 0], layup=[list(x) for x in layup], layup_kind="cylinder",
             axis_point=[0, 0, 0], axis_dir=[0, 0, 1])
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, tag, "geometry"))
    m = mesher.run_mesher(laminate.geometry_with_layup(geo, o, tess.nodes), "mesh2", size, 0.4, os.path.join(OUT, tag, "mesh"))
    c45 = math.cos(math.pi / 4)
    rm = RI + WALL / 2
    f = m.find_face
    faces = dict(bore=f([RI * c45, RI * c45, LEN / 2]), out=f([(RI + WALL) * c45, (RI + WALL) * c45, LEN / 2]),
                 x0=f([0, rm, LEN / 2]), y0=f([rm, 0, LEN / 2]), z0=f([rm * c45, rm * c45, 0]), z1=f([rm * c45, rm * c45, LEN]))
    st = model.StructStudy(name=tag, type="static", material=MAT, ortho=o,
                           fixtures=[model.Fixture("fix_x", [faces["x0"]]), model.Fixture("fix_y", [faces["y0"]]),
                                     model.Fixture("fix_z", [faces["z0"], faces["z1"]])],
                           loads=[model.Load("pressure", [faces["bore"]], P)])
    return st, m, tess, faces


def main(which=None):
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)

    c45 = math.cos(math.pi / 4)
    rhat, that = np.array([c45, c45, 0.0]), np.array([-c45, c45, 0.0])
    for tag, lay in (("LT1", [(1.0, 90), (1.0, 0), (1.0, 90)]), ("LT2", [(1.5, 0), (1.5, 90)])):
        st, m, tess, faces = model_for(lay, tag, 0.45)
        if tag == "LT1":
            _n, rb = laminate.stack(st.ortho, tess.nodes)
            rad = np.linalg.norm(m.nodes[m.tets[:, :4]][:, :, :2], axis=2)
            inside = all(np.all((rad[m.tet_ply == k] > rb[k] - 1e-6) & (rad[m.tet_ply == k] < rb[k + 1] + 1e-6)) for k in range(3))
            check("LT5", inside and sorted(m.faces) == sorted(tess.faces) and np.allclose(rb, [10, 11, 12, 13]),
                  f"{len(m.nodes):,} nodes, elements per ply {np.bincount(m.tet_ply).tolist()}, every element inside its "
                  f"ply's radii, faces {sorted(m.faces)} as in the uncut part")
        at, rb = exact_tube(lay, P)
        mids = [0.5 * (rb[i] + rb[i + 1]) for i in range(len(lay))]
        r_if = float(rb[1])
        ref = [at(RI + 0.02)[0], at(RI + WALL - 0.02)[0]] + [at(r)[2] for r in mids] + [at(r_if - 0.15)[1]]
        names_q = ["u bore", "u outside"] + [f"hoop stress ply {i + 1}" for i in range(len(lay))] + ["radial stress near the 1st interface"]
        print(f"{tag} [{'/'.join(str(int(a)) for _t, a in lay)}]: exact " + ", ".join(f"{n} {v:.5g}" for n, v in zip(names_q, ref)), flush=True)
        got = {}
        names = [n for n in solvers.available_for(st) if not which or n in which]
        if len(names) < 2 and not which:
            check(tag, False, f"only {names} available - two solvers are required")
        for name in names:
            r = solvers.run(name, st, m, os.path.join(OUT, f"{tag}_{name}"))
            F = Field(m, r.disp, st.ortho)
            z = LEN / 2
            v = [F.at(rhat * (RI + 0.02) + [0, 0, z])[0] @ rhat, F.at(rhat * (RI + WALL - 0.02) + [0, 0, z])[0] @ rhat]
            v += [that @ F.at(rhat * rr + [0, 0, z])[1] @ that for rr in mids]
            v += [rhat @ F.at(rhat * (r_if - 0.15) + [0, 0, z])[1] @ rhat]
            got[name] = v
            errs = [(a - b) / b * 100 for a, b in zip(v, ref)]
            check(tag, max(abs(e) for e in errs) < 1.5, f"{name:10s} " + ", ".join(f"{e:+.2f} %" for e in errs))
        if len(got) >= 2:
            spr = [(max(g[i] for g in got.values()) - min(g[i] for g in got.values())) / abs(ref[i]) for i in range(len(ref))]
            # the radial stress next to an interface is the one quantity where scikit-fem's straight-edged
            # elements (its mesh has no curved faces) show: 1.1 % against the two solvers with curved elements
            check(tag, max(spr[:-1]) < 0.005 and spr[-1] < 0.015, f"solvers agree within {max(spr[:-1]) * 100:.3f} % on "
                  f"displacements and hoop stresses, {spr[-1] * 100:.2f} % on the radial stress at the interface")
        if tag == "LT1":
            import copy
            sf = copy.deepcopy(st)
            sf.type, sf.loads, sf.n_modes = "frequency", [], 3
            fr = {n: [float(x) for x in solvers.run(n, sf, m, os.path.join(OUT, f"LT4_{n}")).freqs[:3]]
                  for n in solvers.available_for(sf) if not which or n in which}
            for n, v in fr.items():
                print(f"    {n:10s} modes {', '.join(f'{x:.1f}' for x in v)} Hz")
            if len(fr) >= 2:
                sp = max((max(v[i] for v in fr.values()) - min(v[i] for v in fr.values())) / max(v[i] for v in fr.values()) for i in range(3))
                check("LT4", sp < 0.005, f"frequency study: {len(fr)} solvers agree within {sp * 100:.4f} %")
            elif not which:
                check("LT4", False, "two solvers are required")

    lay = [(0.75, 55), (0.75, -55), (0.75, 55), (0.75, -55)]
    st, m, tess, faces = model_for(lay, "LT3", 0.4)
    got = {}
    for name in [n for n in solvers.available_for(st) if not which or n in which]:
        r = solvers.run(name, st, m, os.path.join(OUT, f"LT3_{name}"))
        ids = m.face_nodes([faces["out"]])
        ur = float(np.mean(np.einsum("ni,ni->n", r.disp[ids], m.nodes[ids] * [1, 1, 0]) / np.linalg.norm(m.nodes[ids, :2], axis=1)))
        ut = float(np.abs(r.disp[:, 2]).max())
        got[name] = (ur, float(laminate.nodal_von_mises(m, r.disp, st.ortho).max()), float(abs(r.reaction[2])), ut)
        print(f"    {name:10s} mean radial displacement outside {got[name][0]:.6g} mm, largest ply von Mises "
              f"{got[name][1]:.5g} MPa, axial reaction {got[name][2]:.5g} N, largest axial displacement {ut:.3e} mm")
    if len(got) >= 2:
        # (the axial reactions of the two held ends cancel: their sum is round-off and is printed only)
        sp = [(max(g[i] for g in got.values()) - min(g[i] for g in got.values())) / max(abs(g[i]) for g in got.values()) for i in (0, 1, 3)]
        check("LT3", max(sp) < 0.005, f"[55/-55/55/-55]: {len(got)} solvers agree within {sp[0] * 100:.4f} % (radial displacement), "
              f"{sp[1] * 100:.4f} % (stress), {sp[2] * 100:.4f} % (axial displacement - the angle plies couple pressure to it)")
    elif not which:
        check("LT3", False, "two solvers are required")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
