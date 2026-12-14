"""Two-way coupled electric current + heat + structure in one study (close-out C4): scikit-fem (own staggered
iteration) and Elmer (StatCurrentSolver + HeatSolver + StressSolver in its own coupled iteration) against exact and
published answers. Sources: docs/research_coupled_twoway.md.

Bar 2 x 2 x 100 mm along z, copper-like: rho0 = 1/5.8e7 ohm m at T0 = 20 C, beta = 0.0039 /K, k = 400 W/mK. Ends at
20 C (unless said), sides insulated.
W1 current-driven (current I into z = L, 0 V at z = 0), m L = 2:  k T'' + J^2 rho0 (1 + beta (T - T0)) = 0 ->
   T - T0 = (1/beta) [cos(m (z - L/2)) / cos(m L/2) - 1],  m^2 = J^2 rho0 beta / k   (derivation in the research
   note); voltage J rho0 (2/m) tan(m L/2); power = I x voltage. Tolerance 0.1 %.
W2 thermal runaway: m L = 1.05 pi -> both solvers must report NOT converged (no steady state), verdict
   'unconverged'; m L = 0.9 pi still converges (Picard contracts by (m L / pi)^2 per iteration) - within 0.1 %.
W3 voltage-driven (U across the ends; the current falls as the wire heats): m L / 2 = atan(U sqrt(beta / (rho0 k)) / 2)
   (closed form) - checked against the integral form J int rho(T(z; J)) dz = U solved by quadrature to 1e-9.
W4 over time, insulated everywhere, current-driven: rho c dT/dt = J^2 rho0 (1 + beta (T - T0)) ->
   T = T0 + (1/beta) [exp(beta rho0 J^2 t / (rho c)) - 1] (Guillet & Delamarre eq. 34 with Cp constant; copper
   values of their Table I: rho 1.724e-8, alpha 0.00393, Cp 393, D 8920, J = 1e9 A/m^2). Backward Euler: the exact
   discrete answer within 1e-5, the continuous one within 1 %.
K1 U-shaped conductor (genuinely 3-D current), both legs' end faces the electrodes at T0, every other face insulated,
   rho(T) AND k(T) linear: Kohlrausch's relation (Falcon et al. eq. 3) int_T0^T k rho dT = (phi - phi1)(phi2 - phi)/2
   at EVERY point, so k0 rho0 [th + (b + g) th^2/2 + b g th^3/3] = U^2 / 8 at the hottest point. Tolerance 0.3 %.
C1 bar with E(T), alpha(T) (tables), held axially at both ends, uniform 300 C: sigma_zz = -E(T) eps_th(T),
   eps_th = int_Tref^T alpha dT (total / secant form, what both solvers implement); lateral growth (1 + nu) eps_th.
   The incremental form -int E alpha dT is printed for comparison (it is a different, path-dependent law).
C2 W1 with E(T), alpha(T), free to expand: end displacement = int_0^L eps_th(T(z)) dz (1-D; 0.5 %).
C3 deformed shape fed back: bar held at a uniform 300 C on every face, U across, free to expand, eps_th = 1 %: the
   expanded bar conducts I = U A (1 + eps) / (rho(T) L) (length x (1+eps), section x (1+eps)^2) - 0.05 %; without
   the feedback I = U A / (rho L).
P1 published: ANSYS VM119 (Rohsenow & Choi ex. 6.5): wire r 0.375 in, R 0.0001 ohm/ft, k 13 Btu/hr-ft-F, h 5
   Btu/hr-ft2-F, ambient 70 F, I 1000 A: centerline 419.9 F, surface 417.9 F (targets). Within 0.5 % of the rise.
Every case: the two solvers within 2 % on every output (verdict 'verified'), except W2 above.
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, multiphysics as mp  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "coupled_twoway")
CU = materials.Material("copper-like", 8960, 120.0, 0.34, 0, 0, 0).to_dict()
K, RHO0, BETA, L, T0 = 400.0, 1 / 5.8e7, 0.0039, 0.1, 20.0
ALL_OK = [True]


def check(tag, ok, txt=""):
    ALL_OK[0] &= bool(ok)
    print(f"{tag}: {txt}  {'PASS' if ok else 'FAIL'}", flush=True)


def bar(size=2.0):
    return mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 2, "y": 2, "z": 100}, "scale_to_mm": 1.0},
                             "mesh2", size, 0.5, os.path.join(OUT, "bar"))


def solve_all(tag, st, m):
    names = solvers.available_for(st)
    res = []
    for n in names:
        t0 = time.time()
        r = solvers.run(n, st, m, os.path.join(OUT, f"{tag}_{n.replace(' ', '_')}"))
        res.append(r)
        c = r.coupling or {}
        print(f"  {tag} {n:10s} {time.time() - t0:6.1f} s, {'converged' if c.get('converged') else 'NOT converged'} "
              f"in {c.get('iterations')} iterations {c.get('message', '')}", flush=True)
    v = solvers.verdict(st, res)
    if v[0] != "verified":
        for k_, vals_, sp_ in v[2]:
            print(f"    {k_}: {vals_} spread {sp_}")
    return res, v


def rel(a, b):
    return abs(a - b) / abs(b)


def wire_study(m, loads, **kw):
    f = m.find_face
    fx = [model.Fixture("fix_z", [f([0, 0, 0])]), model.Fixture("fix_x", [f([-1, 0, 50])]),
          model.Fixture("fix_y", [f([0, -1, 50])])]
    cp = dict({"rho_beta": BETA, "t0": T0}, **kw.pop("coupling", {}))
    return model.StructStudy(type="thermal_stress", material=CU, alpha=1.7e-5, t_ref=T0, sigma=1 / RHO0,
                             conductivity=K, fixtures=kw.pop("fixtures", fx), loads=loads, coupling=cp, **kw)


def w_exact(mL, z):
    return T0 + (1 / BETA) * (np.cos(mL / L * (z - L / 2)) / np.cos(mL / 2) - 1)


def case_w1(m):
    f = m.find_face
    z0, z1 = f([0, 0, 0]), f([0, 0, 100])
    out = {}
    for tag, mL in (("W1", 2.0), ("W2b", 0.9 * np.pi), ("W2", 1.05 * np.pi)):
        J = (mL / L) / np.sqrt(RHO0 * BETA / K)
        I = J * 4e-6
        st = wire_study(m, [model.Load("voltage", [z0], 0.0), model.Load("current", [z1], I),
                            model.Load("temperature", [z0], T0), model.Load("temperature", [z1], T0)])
        res, v = solve_all(tag, st, m)
        if tag == "W2":
            nc = [not (r.coupling or {}).get("converged", True) for r in res]
            check("W2 runaway m L = 1.05 pi", len(res) == 2 and all(nc) and v[0] == "unconverged",
                  f"converged {[not x for x in nc]}, verdict {v[0]}: " +
                  " | ".join(f"{r.solver.split(' ')[0]}: {r.coupling.get('message')}" for r in res))
            continue
        U = J * RHO0 * 2 / (mL / L) * np.tan(mL / 2)
        ex = {"T max (C)": w_exact(mL, L / 2), "voltage (V)": U, "power (W)": U * I}
        zz = m.nodes[:, 2] * 1e-3
        for r in res:
            got = {"T max (C)": float(r.temp.max()), "voltage (V)": float(np.ptp(r.volt)), "power (W)": r.joule_w}
            prof = float(np.max(np.abs(r.temp - w_exact(mL, zz)))) / (ex["T max (C)"] - T0)
            ok = all(rel(got[k], ex[k]) < 1e-3 for k in ex) and prof < 1e-3 and rel(r.current_a, I) < 1e-6
            check(f"{tag} m L = {mL:.4g} {r.solver.split(' ')[0]}", ok,
                  "  ".join(f"{k} {got[k]:.7g} (exact {ex[k]:.7g}, {(got[k] / ex[k] - 1) * 100:+.4f} %)" for k in ex)
                  + f"  profile {prof * 100:.4f} %  iterations {r.coupling['iterations']}")
        check(f"{tag} verdict", v[0] == "verified" and len(res) == 2, f"{v[0]}, worst {v[3] * 100:.4f} %")
        out[tag] = res
    return out


def case_w3(m):
    from scipy.integrate import quad
    from scipy.optimize import brentq
    f = m.find_face
    z0, z1 = f([0, 0, 0]), f([0, 0, 100])
    U = 0.4
    mh = np.arctan(U * np.sqrt(BETA / (RHO0 * K)) / 2)            # m L / 2
    mL = 2 * mh
    J = (mL / L) / np.sqrt(RHO0 * BETA / K)

    def volt(Jx):                                                 # integral form, quadrature
        mx = Jx * np.sqrt(RHO0 * BETA / K)
        return Jx * quad(lambda z: RHO0 * (1 + BETA * (w_exact(mx * L, z) - T0)), 0, L, epsabs=1e-15,
                         epsrel=1e-13)[0] - U
    Jq = brentq(volt, 0.5 * J, min(1.5 * J, 0.999 * np.pi / L / np.sqrt(RHO0 * BETA / K)), xtol=1e-12, rtol=1e-14)
    check("W3 closed form vs quadrature", rel(Jq, J) < 1e-9, f"J {J:.12g} vs {Jq:.12g} A/m^2 ({rel(Jq, J):.2e})")
    st = wire_study(m, [model.Load("voltage", [z0], 0.0), model.Load("voltage", [z1], U),
                        model.Load("temperature", [z0], T0), model.Load("temperature", [z1], T0)])
    res, v = solve_all("W3", st, m)
    I0 = U / (RHO0 * L / 4e-6)
    ex = {"T max (C)": w_exact(mL, L / 2), "current (A)": Jq * 4e-6, "power (W)": U * Jq * 4e-6}
    for r in res:
        got = {"T max (C)": float(r.temp.max()), "current (A)": r.current_a, "power (W)": r.joule_w}
        check(f"W3 U = {U} V {r.solver.split(' ')[0]}", all(rel(got[k], ex[k]) < 1e-3 for k in ex),
              "  ".join(f"{k} {got[k]:.7g} (exact {ex[k]:.7g})" for k in ex) + f"  (cold current {I0:.5g} A)")
    check("W3 verdict", v[0] == "verified", f"{v[0]}, worst {v[3] * 100:.4f} %")


def case_w4(m):
    f = m.find_face
    z0, z1 = f([0, 0, 0]), f([0, 0, 100])
    rho, a_, cp, D, J = 1.724e-8, 0.00393, 393.0, 8920.0, 1e9          # Guillet & Delamarre Table I
    mat = materials.Material("copper G&D", D, 120.0, 0.34, 0, 0, 0).to_dict()
    n, t_end = 60, 0.03                    # small: each solver well under 2 minutes (a light run)
    st = model.StructStudy(type="thermal_stress", material=mat, alpha=1.7e-5, t_ref=T0, sigma=1 / rho,
                           conductivity=400.0, transient=True, t_end=t_end, n_steps=n, t_init=T0, cp=cp,
                           fixtures=[model.Fixture("fix_z", [z0]), model.Fixture("fix_x", [f([-1, 0, 50])]),
                                     model.Fixture("fix_y", [f([0, -1, 50])])],
                           loads=[model.Load("voltage", [z0], 0.0), model.Load("current", [z1], J * 4e-6)],
                           coupling={"rho_beta": a_, "t0": T0})
    res, v = solve_all("W4", st, m)
    k_ = a_ * rho * J ** 2 / (D * cp)                                  # 1/s
    exact = T0 + (np.exp(k_ * t_end) - 1) / a_
    dt = t_end / n
    th = 0.0                                                           # backward Euler: th+ = (th + k dt / a)/(1 - k dt)
    for _ in range(n):
        th = (th + k_ * dt / a_) / (1 - k_ * dt)
    disc = T0 + th
    for r in res:
        Tm = float(np.mean(r.temp))
        spread = float(np.ptp(r.temp))
        uz = float(r.disp[m.face_nodes([z1]), 2].mean())
        uz_ex = 1.7e-5 * (Tm - T0) * 100.0                 # quasi-static free expansion at the end time
        check(f"W4 end displacement {r.solver.split(' ')[0]}", rel(uz, uz_ex) < 1e-3,
              f"{uz:.6f} mm (alpha dT L = {uz_ex:.6f}: quasi-static, no inertia)")
        check(f"W4 adiabatic copper {r.solver.split(' ')[0]}", rel(Tm - T0, disc - T0) < 1e-5 and
              rel(Tm - T0, exact - T0) < 0.01 and spread < 1e-6 * Tm,
              f"T({t_end * 1e3:g} ms) {Tm:.6f} C: backward Euler exact {disc:.6f} ({rel(Tm - T0, disc - T0):.1e}), continuous "
              f"{exact:.4f} ({(Tm - exact) / (exact - T0) * 100:+.3f} %), spread {spread:.2e} K")
    check("W4 verdict", v[0] == "verified", f"{v[0]}, worst {v[3] * 100:.4f} %")


def u_shape():
    import gmsh
    path = os.path.join(OUT, "u_shape.step")
    if not os.path.exists(path):
        os.makedirs(OUT, exist_ok=True)
        gmsh.initialize()
        gmsh.option.setNumber("General.Terminal", 0)
        o = gmsh.model.occ
        a = o.addBox(0, 0, 0, 4, 40, 2)
        b = o.addBox(10, 0, 0, 4, 40, 2)
        c = o.addBox(0, 40, 0, 14, 6, 2)
        o.fuse([(3, a)], [(3, b), (3, c)])
        o.synchronize()
        gmsh.write(path)
        gmsh.finalize()
    return mesher.run_mesher({"kind": "file", "path": path, "scale_to_mm": 1.0}, "mesh2", 1.0, 0.5,
                             os.path.join(OUT, "u_mesh"))


def case_k1():
    m = u_shape()
    f = m.find_face
    e1, e2 = f([2, 0, 1]), f([12, 0, 1])
    U, g = 0.12, 0.002
    st = model.StructStudy(type="thermal_stress", material=CU, alpha=1.7e-5, t_ref=T0, sigma=1 / RHO0,
                           conductivity=K, fixtures=[model.Fixture("fixed", [e1, e2])],
                           loads=[model.Load("voltage", [e1], 0.0), model.Load("voltage", [e2], U),
                                  model.Load("temperature", [e1], T0), model.Load("temperature", [e2], T0)],
                           coupling={"rho_beta": BETA, "k_beta": g, "t0": T0})
    res, v = solve_all("K1", st, m)

    def lhs(th):            # int_0^th k rho dT, SI
        return K * RHO0 * (th + (BETA + g) * th ** 2 / 2 + BETA * g * th ** 3 / 3)
    from scipy.optimize import brentq
    thm = brentq(lambda th: lhs(th) - U ** 2 / 8, 0, 5000)
    for r in res:
        th = r.temp - T0
        phi = r.volt
        pointwise = np.max(np.abs(lhs(th) - phi * (U - phi) / 2)) / (U ** 2 / 8)
        check(f"K1 U-shape Kohlrausch {r.solver.split(' ')[0]}", rel(r.temp.max() - T0, thm) < 3e-3 and pointwise < 3e-3,
              f"T max {r.temp.max():.5f} C (exact {T0 + thm:.5f}, {(r.temp.max() - T0 - thm) / thm * 100:+.4f} % of the "
              f"rise); int k rho dT vs phi (U - phi)/2 at every node: worst {pointwise * 100:.4f} % of U^2/8")
    check("K1 verdict", v[0] == "verified", f"{v[0]}, worst {v[3] * 100:.4f} %")


ETAB = [[20.0, 200.0], [300.0, 180.0], [600.0, 150.0]]
ATAB = [[20.0, 12e-6], [300.0, 14e-6], [600.0, 15e-6]]


def case_c1(m):
    f = m.find_face
    z0, z1, xm, ym, xp = f([0, 0, 0]), f([0, 0, 100]), f([-1, 0, 50]), f([0, -1, 50]), f([1, 0, 50])
    T1, nu = 300.0, 0.3
    steel = materials.Material("steel E(T)", 7850, 200.0, nu, 0, 0, 0).to_dict()
    st = model.StructStudy(type="thermal_stress", material=steel, alpha=1.2e-5, t_ref=20.0, t_uniform=T1,
                           fixtures=[model.Fixture("fix_z", [z0, z1]), model.Fixture("fix_x", [xm]),
                                     model.Fixture("fix_y", [ym])], loads=[],
                           coupling={"E_table": ETAB, "alpha_table": ATAB, "t0": 20.0})
    res, v = solve_all("C1", st, m)
    c = mp.settings(st)
    eth = float(mp.eps_th(c, 0, 20.0, T1))
    sig = -float(mp.E_of(c, 0, T1)) * 1000 * eth
    from scipy.integrate import quad
    incr = -quad(lambda t: float(mp.E_of(c, 0, t)) * 1000 * float(np.interp(t, *np.array(ATAB).T)), 20, T1)[0]
    ux = 2.0 * (1 + nu) * eth
    for r in res:
        vm_mid = float(np.median(r.vm))
        uxg = float(r.disp[m.face_nodes([xp]), 0].mean())
        check(f"C1 E(T) alpha(T) held bar {r.solver.split(' ')[0]}", rel(vm_mid, -sig) < 5e-3 and rel(uxg, ux) < 5e-3,
              f"|sigma_zz| {vm_mid:.3f} MPa (exact E(T) eps_th = {-sig:.3f}; incremental -int E alpha dT would be "
              f"{-incr:.3f}), lateral {uxg:.6f} mm (exact {ux:.6f})")
    check("C1 verdict", v[0] == "verified", f"{v[0]}, worst {v[3] * 100:.4f} %")


def case_c2(m):
    from scipy.integrate import quad
    f = m.find_face
    z0, z1 = f([0, 0, 0]), f([0, 0, 100])
    mL = 2.0
    I = (mL / L) / np.sqrt(RHO0 * BETA / K) * 4e-6
    st = wire_study(m, [model.Load("voltage", [z0], 0.0), model.Load("current", [z1], I),
                        model.Load("temperature", [z0], T0), model.Load("temperature", [z1], T0)],
                    coupling={"E_table": ETAB, "alpha_table": ATAB})
    res, v = solve_all("C2", st, m)
    c = mp.settings(st)
    ex = quad(lambda z: float(mp.eps_th(c, 0, T0, w_exact(mL, z))), 0, L)[0] * 1000.0      # mm
    for r in res:
        uz = float(r.disp[m.face_nodes([z1]), 2].mean())
        check(f"C2 wire with E(T) alpha(T), free {r.solver.split(' ')[0]}", rel(uz, ex) < 5e-3,
              f"end displacement {uz:.6f} mm (1-D exact {ex:.6f}, {(uz / ex - 1) * 100:+.3f} %)")
    check("C2 verdict", v[0] == "verified", f"{v[0]}, worst {v[3] * 100:.4f} %")


def case_c3(m):
    f = m.find_face
    z0, z1 = f([0, 0, 0]), f([0, 0, 100])
    every = sorted(m.faces)
    T1, U = 300.0, 0.01
    atab = [[0.0, 0.01 / 280.0], [1000.0, 0.01 / 280.0]]               # eps_th(300 C) = 1 % (verification value)
    res_all = {}
    for deform in (False, True):
        st = wire_study(m, [model.Load("voltage", [z0], 0.0), model.Load("voltage", [z1], U),
                            model.Load("temperature", every, T1)],
                        coupling={"alpha_table": atab, "deform": deform, "on": True})
        res, v = solve_all("C3" + ("d" if deform else "n"), st, m)
        eps = 0.01
        rho_T = RHO0 * (1 + BETA * (T1 - T0))
        ex = U * 4e-6 * ((1 + eps) if deform else 1.0) / (rho_T * L)
        for r in res:
            check(f"C3 deformed shape {'fed back' if deform else 'not fed back'} {r.solver.split(' ')[0]}",
                  rel(r.current_a, ex) < 5e-4, f"current {r.current_a:.6f} A (exact {ex:.6f}, "
                  f"{(r.current_a / ex - 1) * 100:+.4f} %), iterations {r.coupling['iterations']}")
        check(f"C3 verdict ({'fed back' if deform else 'not fed back'})", v[0] == "verified",
              f"{v[0]}, worst {v[3] * 100:.4f} %")
        res_all[deform] = res


def case_p1():
    # ANSYS VM119 / Rohsenow & Choi ex. 6.5 (constants quoted in docs/research_coupled_twoway.md section 3)
    ft, inch = 0.3048, 0.0254
    k = 13 * 1.730735                                                  # Btu/hr-ft-F -> W/m K
    h = 5 * 5.678263                                                   # Btu/hr-ft2-F -> W/m2 K
    r0 = 0.375 * inch
    Rl = 0.0001 / ft                                                   # ohm/m
    sigma = 1 / (Rl * np.pi * r0 ** 2)
    Ta = (70 - 32) / 1.8
    # a quarter of the wire, 5 mm long: the cut planes are insulated for both current and heat (symmetry) - a
    # quarter of the current, the same temperatures (radial problem)
    R = r0 * 1000
    m = mesher.run_mesher({"kind": "parts", "path": "", "scale_to_mm": 1.0,
                           "dims": {"parts": [{"kind": "cylinder", "p0": [0, 0, 0], "axis": [0, 0, 5.0], "r": R}],
                                    "clip": {"p0": [0, 0, 0], "size": [2 * R, 2 * R, 5.0]}}},
                          "mesh2", 1.2, 0.5, os.path.join(OUT, "vm119"))
    f = m.find_face
    c45 = R / np.sqrt(2)
    e0, e1, side = f([R / 3, R / 3, 0]), f([R / 3, R / 3, 5]), f([c45, c45, 2.5])
    st = model.StructStudy(type="thermal_stress", material=CU, alpha=1.7e-5, t_ref=Ta, sigma=sigma, conductivity=k,
                           fixtures=[model.Fixture("fixed", [e0])],
                           loads=[model.Load("voltage", [e0], 0.0), model.Load("current", [e1], 250.0),
                                  model.Load("convection", [side], h, value2=Ta)],
                           coupling={"on": True, "t0": Ta})
    res, v = solve_all("P1", st, m)
    tc, ts = 419.9, 417.9                                              # targets, F
    for r in res:
        P = m.nodes
        rr = np.hypot(P[:, 0], P[:, 1])
        Tc = float(r.temp[rr < 1e-6].mean()) * 1.8 + 32 if (rr < 1e-6).any() else float(r.temp.max()) * 1.8 + 32
        Ts = float(r.temp[rr > r0 * 1000 - 1e-6].mean()) * 1.8 + 32
        ok = abs(Tc - tc) < 0.005 * (tc - 70) and abs(Ts - ts) < 0.005 * (ts - 70)
        check(f"P1 VM119 wire {r.solver.split(' ')[0]}", ok,
              f"centre {Tc:.2f} F (target 419.9), surface {Ts:.2f} F (target 417.9), heat {r.joule_w:.4f} W "
              f"(I^2 R / 4 = {1e6 * Rl * 0.005 / 4:.4f} W for the quarter, 5 mm)")
    check("P1 verdict", v[0] == "verified", f"{v[0]}, worst {v[3] * 100:.4f} %")


if __name__ == "__main__":
    which = sys.argv[1:] or ["w", "w3", "w4", "k1", "c1", "c2", "c3", "p1"]
    print("two-way solvers:", mp.available())
    if len(mp.available()) < 2:
        print("needs scikit-fem and Elmer")
        sys.exit(1)
    mb = bar()
    print("bar mesh:", mb.summary())
    t_all = time.time()
    for w in which:
        {"w": lambda: case_w1(mb), "w3": lambda: case_w3(mb), "w4": lambda: case_w4(mb), "k1": case_k1,
         "c1": lambda: case_c1(mb), "c2": lambda: case_c2(mb), "c3": lambda: case_c3(mb), "p1": case_p1}[w]()
    print(f"total {time.time() - t_all:.0f} s")
    print("ALL PASS" if ALL_OK[0] else "SOME FAIL")
    sys.exit(0 if ALL_OK[0] else 1)
