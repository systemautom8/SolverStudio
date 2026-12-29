"""Electronic thermals (close-out C8) against exact answers, on every conduction solver (scikit-fem, CalculiX, Elmer;
the same grid, each its own assembly and solve). Sources: docs/research_electronics_thermal.md.

  E1 layered board, 7 layers (4 copper 35 um at 30 / 90 / 90 / 30 % coverage, FR-4 between): heat flow through
     and along the board with both ends held - exact series / parallel resistances (closed.stack); the layers meshed
     one by one, and the board as one orthotropic body with the stack's effective conductivities
  E2 straight aluminium fin 40 x 20 x 2 mm, h = 50 W/(m^2 K), base 100 degC in 25 degC air: tip temperature and fin
     heat rate vs 1-D fin theory (adiabatic tip: efficiency tanh(mL)/mL; convective tip: the cosh / sinh form)
  E3 spreading resistance of a 10 x 10 mm source on a 50 x 50 x 3 mm aluminium plate cooled by h = 500 W/(m^2 K)
     underneath, centred and off-centre: mean and centre source temperature vs the exact flux-channel series
     (Muzychka, Culham, Yovanovich); the Song-Lee-Au closed form shown for information
  E4 two-resistor package: (a) on a board on a cold plate, case to air; (b) with an interface pad and a heat sink -
     junction, case and board temperatures vs the network solved exactly (1-D: footprint = board)
  E5 the film-coefficient loop: a uniformly heated copper block in still air (vertical and horizontal), natural
     convection + radiation from the correlations, and in forced flow - the block's mean temperature vs the scalar
     heat balance P = sum_faces (h_conv(T) + h_rad(T)) A (T - Ta) solved directly (the block is isothermal to 1e-4)
  E6 the study itself (Electronics cooling, default board with every layer meshed: two components, one two-resistor
     package under a finned heat sink, natural convection + radiation) on the three solvers: verdict VERIFIED, energy
     balance (the heat into held edges from the solved field, since 2026-12-25), the two-resistor network identity at
     every solver's answer; and a variant (the board as one body, standing, forced air, edges held)
  E7 conjugate natural convection: de Vahl Davis' differentially heated square cavity, Ra 1e3 - 1e6, Pr 0.71, mean
     Nusselt number 1.118 / 2.243 / 4.519 / 8.800 (research section 10) on OpenFOAM chtMultiRegionSimpleFoam
     (Boussinesq equation of state) and Elmer (FlowSolve + HeatSolver, Boussinesq; the steady state by pseudo time
     steps - only a converged Elmer solution is scored: change of velocity and temperature per step < 1e-8), 2 % band
  E8 a 40 x 30 mm board with a 1 W package in a closed box of air (walls at 25 degC), the air solved: OpenFOAM and
     Elmer agree on the package, case, board and highest temperature rises (5 %); OpenFOAM's heat into the air = 1 W
     (Elmer stops with an error, scored FAIL, when its pseudo time steps do not converge). The conjugate grid has at
     least 8 cells through the board and the package (cht.CONJ_Z_CELLS; with 2 the two codes' discretisations sat
     7 - 9 % apart on the package, research section 15)
     (E7, E8 are heavy - run them alone: python tests/bench_electronics_thermal.py E7 E8)

    python tests/bench_electronics_thermal.py [E1 E2 ...]
"""
from __future__ import annotations

import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.modules.electronics import closed, model as M, solve as S  # noqa: E402
from solverstudio.modules.electronics.grid import Grid, Box  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "bench_electronics_thermal")
FAIL = []


def solvers():
    out = ["skfem"]
    from solverstudio.modules.structural import run_calculix, run_elmer
    if run_calculix.available():
        out.append("ccx")
    if run_elmer.available():
        out.append("elmer")
    return out


def check(tag, val, ref, tol, unit=""):
    rel = abs(val - ref) / max(abs(ref), 1e-300)
    ok = rel <= tol
    print(f"  {tag}: {val:.7g} {unit} vs exact {ref:.7g} ({100 * (val / ref - 1):+.4f} %, limit {100 * tol:g} %) "
          f"{'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        FAIL.append(tag)
    return ok


def grad_flux(g, T, kd, cells, axis):
    """Heat flow (W) along an axis through a slab of cells, from each cell's mean gradient (exact for a field that is
    linear along the axis): sum k dT/dx V / (slab length)."""
    off = {0: [(0, 1), (3, 2), (4, 5), (7, 6)], 1: [(0, 3), (1, 2), (4, 7), (5, 6)], 2: [(0, 4), (1, 5), (2, 6), (3, 7)]}
    H = g.hexes[cells]
    dT = np.mean([T[H[:, b]] - T[H[:, a]] for a, b in off[axis]], axis=0) / g.cell_size[cells, axis]
    V = g.volume[cells]
    lo = min(g.nodes[H.ravel(), axis])
    hi = max(g.nodes[H.ravel(), axis])
    return float(-np.sum(kd[cells, axis] * dT * V) / (hi - lo))


# ============================================================================== E1
def e1():
    print("E1 layered board: series / parallel conduction, exact", flush=True)
    layers = M.DEFAULT_LAYERS
    kcu, kd_ = 391.0, (0.4, 0.4)
    kin, kth, t, per = closed.stack(layers, kcu, kd_)
    print(f"  stack: {len(layers)} layers, {t:.4f} mm, k in-plane {kin:.5f} W/(m K), through {kth:.5f} W/(m K)")
    Lx, Ly = 20.0, 10.0
    for mode in ("layers", "orthotropic"):
        if mode == "layers":
            bx, z = [], 0.0
            for i, (ti, kxy, kz) in enumerate(per):
                bx.append(Box(i, (0, 0, z - ti), (Lx, Ly, z)))
                z -= ti
            kb = {i: (kxy, kxy, kz) for i, (_, kxy, kz) in enumerate(per)}
            nmin = {i: (1, 1, 1) for i in range(len(per))}
        else:
            bx = [Box(0, (0, 0, -t), (Lx, Ly, 0))]
            kb = {0: (kin, kin, kth)}
            nmin = {0: (1, 1, 4)}
        g = Grid(bx, h=(1.0, 1.0, 10.0), nmin=nmin)
        kd = np.array([kb[int(b)] for b in g.body], float) * 1e-3
        q = np.zeros(len(g.hexes))
        ec, es = g.exposed()
        thick = int(np.argmax([p_[0] for p_ in per])) if mode == "layers" else 0
        mid = np.nonzero(g.body == thick)[0]
        for direction, (s0, s1), A, L_, kex in (("through", (4, 5), Lx * Ly, t, kth),
                                                ("along x", (0, 1), Ly * t, Lx, kin)):
            held = [{"cells": ec[es == s0], "sides": es[es == s0], "T": [0.0]},
                    {"cells": ec[es == s1], "sides": es[es == s1], "T": [100.0]}]
            exact = 100.0 * A * kex * 1e-3 / L_                       # W (k in W/(mm K))
            for s in solvers():
                T = S.LIN[s](g, kd, q, [], held, [1.0], os.path.join(OUT, "E1", mode, s))[0]
                if direction == "through":
                    # the thickest layer: its own k dT/dz times the area (the same flux crosses every layer)
                    Q = -grad_flux(g, T, kd, mid, 2)
                else:
                    Q = -grad_flux(g, T, kd, np.arange(len(g.hexes)), 0)
                check(f"E1 {mode} {direction} {s}", Q, exact, 1e-5, "W")


# ============================================================================== E2
def fin_problem(tip):
    L, w, t, k, h = 40.0, 20.0, 2.0, 200.0, 50.0
    g = Grid([Box(0, (0, 0, 0), (L, w, t))], h=(0.25, 5.0, 1.0))
    kd = np.full((len(g.hexes), 3), k * 1e-3)
    ec, es = g.exposed()
    air = []
    for s in (1, 2, 3, 4, 5):
        if s == 1 and tip == "adiabatic":
            continue
        air.append({"cells": ec[es == s], "sides": es[es == s], "role": "fin", "facing": "vertical", "L_mm": 1.0,
                    "Lflow_mm": 1.0, "eps": 0.0})
    held = [{"cells": ec[es == 0], "sides": es[es == 0], "T": 100.0}]
    prob = {"grid": g, "kdiag": kd, "q": np.zeros(len(g.hexes)), "air": air, "links": [], "held": held,
            "unknowns": [], "cooling": {"mode": "fixed", "h_fixed": h, "Ta": 25.0, "radiation": False}}
    return prob, (ec[es == 1], es[es == 1]), (L, w, t, k, h)


def e2():
    print("E2 straight fin with convection, exact 1-D fin theory", flush=True)
    for tip in ("adiabatic", "convective"):
        prob, tipf, (L, w, t, k, h) = fin_problem(tip)
        ex = closed.fin(h, k, t, w, L, tip=tip)
        print(f"  {tip} tip: mL = {ex['mL']:.5f}, theta_tip/theta_b = {ex['tip_ratio']:.6f}, eta = {ex['eta']:.6f}"
              + (f" (= tanh(mL)/mL {ex['eta_tanh']:.6f})" if tip == "adiabatic" else
                 f" (tanh(m Lc)/m Lc with Lc = L + t/2: "
                 f"{closed.fin(h, k, t, w, L + t / 2, 'adiabatic')['eta_tanh']:.6f}, for information)"))
        for s in solvers():
            r = S.run(prob, s, os.path.join(OUT, "E2", tip), log=lambda *_: None)
            It, At = prob["grid"].face_integral(r["T"], *tipf)
            Q = sum(r["flows"].values()) - r["flows"].get("held", 0.0)
            check(f"E2 {tip} tip temperature {s}", It / At, 25.0 + 75.0 * ex["tip_ratio"], 2e-4, "degC")
            check(f"E2 {tip} fin heat rate {s}", Q, 75.0 * ex["q_per_K"], 1e-3, "W")
            check(f"E2 {tip} fin efficiency {s}", Q / (h * ex["Af_m2"] * 75.0), ex["eta"], 1e-3)


# ============================================================================== E3
def e3():
    print("E3 spreading resistance of a square source on a plate, exact flux-channel series", flush=True)
    a, c, t, k, h, W = 50.0, 10.0, 3.0, 200.0, 500.0, 10.0
    for tag, (xc, yc) in (("centred", (25.0, 25.0)), ("off-centre", (15.0, 32.0))):
        ex = closed.spreading_exact(a * 1e-3, a * 1e-3, c * 1e-3, c * 1e-3, t * 1e-3, k, h, xc * 1e-3, yc * 1e-3,
                                    terms=1500)
        box_src = ((xc - c / 2, xc + c / 2), (yc - c / 2, yc + c / 2))
        g = Grid([Box(0, (0, 0, 0), (a, a, t))], h=(0.5, 0.5, 0.5),
                 extra=[[xc - c / 2, xc, xc + c / 2], [yc - c / 2, yc, yc + c / 2], []])
        kd = np.full((len(g.hexes), 3), k * 1e-3)
        ec, es = g.exposed()
        src = g.faces_on([0], 5, t, box_src)
        air = [{"cells": ec[es == 4], "sides": es[es == 4], "role": "plate", "facing": "down", "L_mm": 1.0,
                "Lflow_mm": 1.0, "eps": 0.0}]
        prob = {"grid": g, "kdiag": kd, "q": np.zeros(len(g.hexes)), "air": air, "links": [], "held": [],
                "unknowns": [], "fluxes": [{"cells": src[0], "sides": src[1], "W": W}],
                "cooling": {"mode": "fixed", "h_fixed": h, "Ta": 0.0, "radiation": False}}
        print(f"  {tag} (source centre {xc:g}, {yc:g} mm): R_1D {ex['R_1D']:.6f} K/W, R_total (mean) "
              f"{ex['R_mean']:.6f}, spreading R_s {ex['R_s']:.6f} K/W, centre {ex['R_centre']:.6f} K/W; {g.summary()}")
        if tag == "centred":
            ra, rm = closed.spreading_lee((c * 1e-3) ** 2, (a * 1e-3) ** 2, t * 1e-3, k, h)
            print(f"  Song-Lee-Au closed form (circular equivalents, for information): R_s avg {ra:.6f} K/W "
                  f"({100 * (ra / ex['R_s'] - 1):+.1f} % from the series), max {rm:.6f} K/W")
        cn = int(np.argmin(np.linalg.norm(g.nodes - np.array([xc, yc, t]), axis=1)))
        for s in solvers():
            r = S.run(prob, s, os.path.join(OUT, "E3", tag), log=lambda *_: None)
            I, A = g.face_integral(r["T"], *src)
            check(f"E3 {tag} mean source rise / W {s}", I / A / W, ex["R_mean"], 3e-3, "K/W")
            check(f"E3 {tag} spreading resistance R_s {s}", I / A / W - ex["R_1D"], ex["R_s"], 6e-3, "K/W")
            check(f"E3 {tag} source-centre rise / W {s}", r["T"][cn] / W, ex["R_centre"], 6e-3, "K/W")


# ============================================================================== E4
def e4():
    print("E4 two-resistor package, network solved exactly", flush=True)
    A, tb, kz, P, Rjc, Rjb, T0, Ta = 400.0, 1.6, 0.4, 2.0, 1.5, 6.0, 30.0, 25.0
    for tag in ("case to air", "pad + heat sink"):
        bx = [Box(0, (0, 0, -tb), (20, 20, 0))]
        kmap = {0: (10.0, 10.0, kz)}
        hs, ts, ks, ttim, ktim, hcase = 50.0, 5.0, 167.0, 0.1, 3.0, 20.0
        if tag != "case to air":
            bx.append(Box(1, (0, 0, 1.2), (20, 20, 1.2 + ts)))
            kmap[1] = (ks, ks, ks)
        g = Grid(bx, h=(4.0, 4.0, 0.4))
        kd = np.array([kmap[int(b)] for b in g.body], float) * 1e-3
        ec, es = g.exposed()
        bot = (g.body[ec] == 0) & (es == 4)
        held = [{"cells": ec[bot], "sides": es[bot], "T": T0}]
        foot = g.faces_on([0], 5, 0.0)
        links = [{"cells": foot[0], "sides": foot[1], "h": 1.0 / (Rjb * A), "unknown": 0}]
        unk = [{"name": "junction", "P": P, "G": {1: 1 / Rjc}},
               {"name": "case", "P": 0.0, "G": {0: 1 / Rjc}, "air": None}]
        air = []
        if tag == "case to air":
            unk[1]["air"] = {"A_mm2": A, "facing": "up", "L_mm": 5.0, "Lflow_mm": 20.0, "eps": 0.0}
            R_top = 1.0 / (hcase * A * 1e-6)
            hfix = hcase
        else:
            sb = g.faces_on([1], 4, 1.2)
            links.append({"cells": sb[0], "sides": sb[1], "h": ktim * 1e-3 / ttim, "unknown": 1})
            st = (g.body[ec] == 1) & (es == 5)
            air.append({"cells": ec[st], "sides": es[st], "role": "sink", "facing": "up", "L_mm": 5.0,
                        "Lflow_mm": 20.0, "eps": 0.0})
            R_top = ttim / (ktim * A * 1e-3) + ts / (ks * A * 1e-3) + 1.0 / (hs * A * 1e-6)
            hfix = hs
        R_bot = tb / (kz * A * 1e-3)
        Tj, Tc, Tb, _ = closed.two_resistor_1d(P, Rjc, Rjb, R_top, R_bot, Ta, T0)
        print(f"  {tag}: R_top {R_top:.4f} K/W, board {R_bot:.4f} K/W -> exact Tj {Tj:.5f}, Tcase {Tc:.5f}, "
              f"Tboard {Tb:.5f} degC")
        prob = {"grid": g, "kdiag": kd, "q": np.zeros(len(g.hexes)), "air": air, "links": links, "held": held,
                "unknowns": unk, "cooling": {"mode": "fixed", "h_fixed": hfix, "Ta": Ta, "radiation": False}}
        for s in solvers():
            r = S.run(prob, s, os.path.join(OUT, "E4", tag.replace(" ", "_").replace("+", "")), log=lambda *_: None)
            I, Af = g.face_integral(r["T"], *foot)
            check(f"E4 {tag} junction {s}", r["u"][0], Tj, 1e-5, "degC")
            check(f"E4 {tag} case {s}", r["u"][1], Tc, 1e-5, "degC")
            check(f"E4 {tag} board under the package {s}", I / Af, Tb, 1e-5, "degC")


# ============================================================================== E5
def e5():
    print("E5 film coefficients from the correlations: isothermal heated block, scalar heat balance", flush=True)
    from scipy.optimize import brentq
    Lx, Ly, Lz, P, Ta, eps = 60.0, 40.0, 10.0, 2.0, 25.0, 0.8
    for tag, cool in (("natural, horizontal", {"mode": "natural", "g_axis": 2}),
                      ("natural, vertical (y up)", {"mode": "natural", "g_axis": 1}),
                      ("forced 2 m/s along x", {"mode": "forced", "U": 2.0, "g_axis": 2})):
        cool = dict(cool, Ta=Ta, radiation=True, g_sign=-1)
        g = Grid([Box(0, (0, 0, 0), (Lx, Ly, Lz))], h=(5.0, 5.0, 2.5))
        kd = np.full((len(g.hexes), 3), 391e-3)
        q = np.full(len(g.hexes), P / (Lx * Ly * Lz))
        ec, es = g.exposed()
        air, faces = [], []
        dims = (Lx, Ly, Lz)
        for s in range(6):
            ax = s // 2
            o = [a for a in range(3) if a != ax]
            A = dims[o[0]] * dims[o[1]]
            if ax == cool["g_axis"]:
                facing = "up" if s % 2 else "down"
                Lc = A / (2 * (dims[o[0]] + dims[o[1]]))
            else:
                facing, Lc = "vertical", dims[cool["g_axis"]]
            air.append({"cells": ec[es == s], "sides": es[es == s], "role": "block", "facing": facing, "L_mm": Lc,
                        "Lflow_mm": Lx, "eps": eps})
            faces.append((A, facing, Lc))
        prob = {"grid": g, "kdiag": kd, "q": q, "air": air, "links": [], "held": [], "unknowns": [], "cooling": cool}

        def balance(Ts):
            return sum(S.film(cool, Ts, f, Lc, Lx, eps) * A * 1e-6 * (Ts - Ta) for A, f, Lc in faces) - P
        Ts = brentq(balance, Ta + 1e-6, Ta + 500.0, xtol=1e-12)
        print(f"  {tag}: scalar balance gives {Ts:.5f} degC")
        for s in solvers():
            r = S.run(prob, s, os.path.join(OUT, "E5", tag.split()[0] + tag.split()[1].strip(",")),
                      log=lambda *_: None)
            Tm = float(np.mean(r["T"]))
            spread = float(r["T"].max() - r["T"].min())
            check(f"E5 {tag} block temperature {s} ({r['iterations']} iterations, spread {spread:.2g} K)",
                  Tm, Ts, 2e-4, "degC")
            check(f"E5 {tag} energy balance {s}", sum(r["flows"].values()), P, 1e-5, "W")


# ============================================================================== E6
def e6():
    print("E6 the Electronics cooling study (three solvers, verdict)", flush=True)
    from solverstudio.modules.electronics import domain
    from solverstudio.modules.systems import domains as D
    domain.register()
    variants = [("default board (natural convection + radiation, 2R package under a finned sink)", {}),
                ("one-body board, standing, forced air 1.5 m/s, edges held at 40 degC",
                 {"board_model": "orthotropic", "orientation": "vertical", "cooling": "forced", "U": 1.5,
                  "edge_hold": 1})]
    for tag, ch in variants:
        p = M.defaults()
        p.update(ch)
        p["_workdir"] = os.path.join(OUT, "E6", "v1" if not ch else "v2")
        t0 = time.time()
        status, res, rows = D.run("electronics", p)
        print(f"  {tag}: {status} in {time.time() - t0:.0f} s; solvers " +
              ", ".join(r["name"] + (" (error: " + r["error"] + ")" if "error" in r else "") for r in res))
        for lab, vals, sp, tol, _ in rows:
            print(f"    {lab}: " + ", ".join("-" if v is None else f"{v:.6g}" for v in vals) +
                  ("" if sp is None else f"  (spread {sp:.2g}, tolerance {tol:g})"))
        if status != "verified":
            FAIL.append(f"E6 {tag} verdict {status}")
        for r in res:
            if "error" in r:
                FAIL.append(f"E6 {tag} {r['name']} error")
                continue
            f = r["_field"]
            check(f"E6 {tag[:14]} energy balance {r['name'][:9]}", sum(f["flows"].values()), f["P_total"], 2e-5, "W")
            for i, c in enumerate(p["comps"]):
                if c["model"] == "2R":
                    lhs = (r[f"c{i}_Tj"] - r[f"c{i}_Tc"]) / c["Rjc"] + (r[f"c{i}_Tj"] - r[f"c{i}_Tb"]) / c["Rjb"]
                    check(f"E6 {tag[:14]} {c['name']} two-resistor identity {r['name'][:9]}", lhs, c["P"], 1e-5, "W")


# ============================================================================== E7, E8 (conjugate: the air solved)
DVD = {1e3: 1.118, 1e4: 2.243, 1e5: 4.519, 1e6: 8.800}     # de Vahl Davis 1983, mean Nusselt number (research 10)


def e7():
    print("E7 de Vahl Davis square cavity (Pr 0.71): mean Nusselt number on OpenFOAM and Elmer", flush=True)
    from solverstudio.modules.electronics import cht
    n = int(os.environ.get("E7_CELLS", "64"))
    for Ra, ref in DVD.items():
        vals = []
        for nm, fn in (("OpenFOAM", cht.cavity_foam), ("Elmer", cht.cavity_elmer)):
            try:
                r = fn(Ra, os.path.join(OUT, "E7"), n=n, log=lambda *_: None)
            except Exception as e:  # noqa: BLE001
                print(f"  {nm} Ra {Ra:.0e}: ERROR {e}")
                FAIL.append(f"E7 {nm} Ra {Ra:.0e}")
                continue
            if nm == "Elmer":
                # Elmer: pseudo time steps to the steady state; only a converged solution is scored
                ch = max(r["change"].values() or [float("inf")])
                txt = f"{r['iterations']} pseudo time steps of {r['dt']:.3g} s, change per step {ch:.1e}"
                if not r["converged"]:
                    print(f"  E7 Ra {Ra:.0e} Elmer NOT converged ({txt}; Nu {r['Nu']:.4f} not scored)  FAIL")
                    FAIL.append(f"E7 Elmer Ra {Ra:.0e} unconverged")
                    continue
            else:
                txt = f"{r['iterations']} iterations"
            vals.append(r["Nu"])
            check(f"E7 Ra {Ra:.0e} {nm} Nu ({txt}, {r['cells']} cells, cold wall "
                  f"{r['Nu_cold']:.4f})", r["Nu"], ref, 0.02)
        if len(vals) == 2:
            check(f"E7 Ra {Ra:.0e} OpenFOAM vs Elmer", vals[0], vals[1], 0.02)


def e8():
    print("E8 a board in a closed box of air (natural convection solved): OpenFOAM vs Elmer", flush=True)
    from solverstudio.modules.electronics import cht
    p = M.defaults()
    p.update(board_L=40.0, board_W=30.0, cooling="conjugate", mesh_h=2.0, mesh_hz=1.0, sink_on="none",
             board_model="orthotropic")             # (the only board the air solve takes; not the default any more)
    p["comps"] = [dict(M.DEFAULT_COMPS[1], name="U1", x=20.0, y=15.0, L=10.0, W=10.0, H=1.5, P=1.0)]
    print(f"  {cht.study_grid(p).summary()}")
    res = {}
    for nm in ("openfoam", "elmer"):
        try:
            res[nm] = cht.run_study(p, nm, os.path.join(OUT, "E8"))
        except Exception as e:  # noqa: BLE001
            print(f"  {nm}: ERROR {e}")
            FAIL.append(f"E8 {nm}")
    for k in ("c0_Tj", "c0_Tc", "c0_Tb", "Tmax"):
        if len(res) == 2:
            a, b = res["openfoam"][k], res["elmer"][k]
            # compared as rises over the air (the relative spread of a degC value would depend on the scale)
            check(f"E8 {k} rise over the air, OpenFOAM {a:.4f} vs Elmer {b:.4f} degC", a - p["Ta"], b - p["Ta"], 0.05, "K")
    if "openfoam" in res:
        q = sum(v for k, v in res["openfoam"].items() if k.startswith("Q_"))
        check("E8 OpenFOAM heat into the air = power", q, 1.0, 0.01, "W")


CASES = {"E1": e1, "E2": e2, "E3": e3, "E4": e4, "E5": e5, "E6": e6, "E7": e7, "E8": e8}

if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    pick = [a for a in sys.argv[1:] if a in CASES] or [k for k in CASES if k not in ("E7", "E8")]
    t0 = time.time()
    print("solvers:", ", ".join(S.NAMES[s] for s in solvers()), flush=True)
    for k in pick:
        CASES[k]()
    print(f"\n{len(FAIL)} failed: {FAIL}" if FAIL else "\nALL PASS", f"({time.time() - t0:.0f} s)")
    sys.exit(1 if FAIL else 0)
