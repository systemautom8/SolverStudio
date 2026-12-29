"""Electronics cooling against exact, published and measured references - the model itself, not only its solvers.

scikit-fem, CalculiX and Elmer get the same grid, the same conductivities and the same film coefficients: they agree on
a wrong model just as well as on a right one (tests/bench_electronics_thermal.py). Here the model is held against
something outside the program. Everything goes through the functions the window calls: model.check, model.build,
solve.run and model.outputs.

  R1  a small package on a board, meshed in layers and as one body: the exact solution for layered plates (Fourier
      series, one one-dimensional wall per term; Muzychka, Culham and Yovanovich 2003 for one and two layers, extended
      here to any number), on the grid a new study starts with and on one of half its cells, every solver by itself
  R2  published plates with several heat sources: Y.S. Muzychka, J.R. Culham, M.M. Yovanovich, "Thermal Spreading
      Resistance of Eccentric Heat Sources on Rectangular Flux Channels", J. Electronic Packaging 125 (2003) 178-185,
      case 1(b) (table 2), case 2 (table 4), case 3 ("Reasonable convergence with 50 terms": its sums stop there)
      https://uwaterloo.ca/microelectronics-heat-transfer-laboratory/sites/default/files/uploads/documents/
      spreading_resistance_3-mhtl03-1.pdf
  R3  the board as one body (one averaged conductivity): refused where the exact solution of R1 says it makes a package
      more than 5 % too cool, and not what a new study starts with
  R4  the averaged conductivity of a copper layer: copper planes with holes solved as they are (three solvers), and the
      bound no even pattern can exceed: Z. Hashin and S. Shtrikman, as given in T.R. Ferguson, M.Z. Bazant,
      "Nonequilibrium Thermodynamics of Porous Electrodes", arXiv:1204.2934 (2012), eq. (22), p. 7-8 (two dimensions)
  R5  one-dimensional parts of the model by hand: a block with an even heat source on a whole board (drop q L^2 / 2k and
      t / k of every layer, 0.81 / 0.29 W/(m K) along / through the laminate), the interface pad (t / k A) under a heat
      sink on both kinds of package, thermal vias (Texas Instruments AN-2020, SNVA419C rev. C 2013, table 1: 261 K/W for
      one 12 mil via, 16.3 K/W for 16, https://www.ti.com/lit/an/snva419c/snva419c.pdf) and a heated board held at its
      edges (double Fourier series), with the heat into the edges taken from the solver's field, not by subtraction
  R6  radiation: view factors of opposite and of adjoining rectangles, J.R. Howell, "A Catalog of Radiation Heat
      Transfer Configuration Factors", C-11 and C-14, https://www.thermalradiation.net/sectionc/C-11.html (C-14.html);
      two wide grey plates, sigma (T1^4 - T2^4) / (1/e1 + 1/e2 - 1), MIT 16.Unified, "Thermodynamics and Propulsion",
      section 19.3, https://web.mit.edu/16.unified/www/FALL/thermodynamics/notes/node136.html; and a black
      finned sink of one temperature: it sends out what a black box of its outer size does, less what passes straight
      through its open channels (exact, with the factors C-11 and C-14)
  R7  fins in still air, MEASURED: V.A. da Silva, L.A.C. de Neves Gomes, C.A.C. Ribeiro, A.L.F. de Lima e Silva, S.M.M.
      de Lima e Silva, "Analysis of steady-state heat dissipation in short horizontal rectangular fin array", 14th
      Brazilian Congress of Thermal Sciences and Engineering (ENCIT 2012-324), table 1, figures 4-6: six aluminium sinks
      100 x 100 mm, fins up, https://www.abcm.org.br/anais/encit/2012/links/pdf/ENCIT2012-324.pdf; and a vertical sink
      worked out with Bar-Cohen and Rohsenow's best spacing: M. Bahrami, "Natural Convection", ENSC 388, Simon Fraser
      University, example 2 (36.2 W), https://www.sfu.ca/~mbahrami/ENSC%20388/Notes/Natural%20Convection.pdf
  R8  fins in an air stream: R.E. Simons, "Estimating the Effect of Flow Bypass on Parallel Plate-Fin Heat Sink
      Performance", Electronics Cooling, February 2004, table 2 and figure 2: air through the sink, its thermal
      resistance and its pressure drop for 10, 20 and 30 fins, https://www.electronics-cooling.com/2004/02/
      estimating-the-effect-of-flow-bypass-on-parallel-plate-fin-heat-sink-performance/
  R9  the closed space under a heat sink's overhang: still air passes heat from face to face, it does not carry it off
  R10 film coefficients of plates against formulas fitted to measurements: A.G. Jaffer, "Natural Convection Heat
      Transfer From an Isothermal Plate", arXiv:2201.02612v6 (2023), eq. (30) up, (55) vertical, (56) down, tables 3,
      6, 7; the edges of a board must not be cooled better for being meshed in layers; the air table against its source
  R11 packages on the standard test board: theta-JA published by Texas Instruments for the AM2631 (ZCZ) in still air and
      at 1, 2, 3 m/s, data sheet section 6.10.1
      https://www.ti.com/document-viewer/AM2631/datasheet/GUID-XXXXXXXX-SF0T-XXXX-XXXX-000000309504, 15 x 15 mm
      (https://www.ti.com/product/AM2631), and for the AM2732 (NZN) in still air, data sheet section 6.10
      https://www.ti.com/document-viewer/AM2732/datasheet/GUID-81199D4C-B1F8-44DB-9A42-D6EAD02F65CF, 13 x 13 mm
      (https://www.ti.com/product/AM2732); the board as in Renesas TB379 rev. 4.00, "Thermal Characterization of
      Packaged Semiconductor Devices" (2015), p. 3-4 and 11, https://www.renesas.com/doc/tech-brief/tb379.pdf
  R12 the default study on three grids, and the board as one body with 2, 6 and 12 cells through it

    python tests/bench_electronics_ref.py [R1 R2 ...]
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

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "bench_electronics_ref")
SIGMA, G, T0K = 5.670374419e-8, 9.80665, 273.15
FAIL, SUM = [], {}


def quiet(*_):
    pass


def solvers():
    from solverstudio.modules.structural import run_calculix, run_elmer
    return ["skfem"] + (["ccx"] if run_calculix.available() else []) + (["elmer"] if run_elmer.available() else [])


def ok(tag, good, text):
    """One judged line; the summary at the end counts them per case."""
    print(f"  {tag}: {text}  {'PASS' if good else 'FAIL'}", flush=True)
    SUM.setdefault(tag.split()[0], []).append(bool(good))
    if not good:
        FAIL.append(tag)
    return good


def near(tag, val, ref, lim, unit="", what="reference"):
    e = val / ref - 1.0
    return ok(tag, abs(e) <= lim, f"{val:.6g} {unit} against {what} {ref:.6g} ({100 * e:+.2f} %, limit "
              f"{100 * lim:g} %)")


def study(**ch):
    p = M.defaults()
    p.update(ch)
    return p


def part(name, x, y, L, W, P, **ch):
    """A component; two-resistor by default, with a junction so far off that all its heat enters the board, evenly."""
    c = dict(name=name, x=x, y=y, L=L, W=W, H=1.0, P=P, model="2R", Rjc=1e9, Rjb=1e4, k=1.0, eps=0.0, vias=0, via_d=0.3,
             via_t=25.0)
    c.update(ch)
    return c


def keep_air(prob, want):
    """Only the cooled faces that the reference has: want(side code of the group)."""
    prob["air"] = [g for g in prob["air"] if want(int(g["sides"][0]))]
    prob["rad"], prob["gaps"] = None, []
    return prob


def solve(p, s, sub, want=None):
    prob = M.build(p)
    if want is not None:
        keep_air(prob, want)
    r = S.run(prob, s, os.path.join(OUT, sub), log=quiet)
    return prob, r, M.outputs(p, prob, r)


# ============================================================================== the exact layered plate (written again)
def plate(a, b, sources, layers, h, terms=600):
    """Mean rise of every source (x, y, c, d, P; mm, W) on a plate a x b (mm) of layers [(t mm, kxy, kz)] from the top
    down, film h (W/(m^2 K)) below, everything else insulated: theta = sum_mn Z_mn q_mn cos cos; Z_mn from the bottom
    up."""
    m = np.arange(terms + 1)
    am, bn = m * math.pi / (a * 1e-3), m * math.pi / (b * 1e-3)
    g2 = am[:, None] ** 2 + bn[None, :] ** 2
    Z = np.full_like(g2, 1.0 / h)
    for t, kxy, kz in reversed(layers):
        t = t * 1e-3
        s = np.sqrt(g2 * kxy / kz)
        x = np.minimum(s * t, 300.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            # the wall's own two-port: rise and flux at its top for Z below
            top = np.where(g2 > 0, (Z * np.cosh(x) + np.sinh(x) / (kz * s)) / (np.cosh(x) + Z * kz * s * np.sinh(x)),
                           Z + t / kz)
        Z = top
    em = np.where(m == 0, 1.0, 2.0)

    def mean(k, x, c):                                          # mean of cos(k x) over the source's width
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(k > 0, 2.0 * np.cos(k * x) * np.sin(k * c / 2) / np.where(k > 0, k, 1.0) / c, 1.0)
    f = [(mean(am, x * 1e-3, c * 1e-3), mean(bn, y * 1e-3, d * 1e-3)) for x, y, c, d, _ in sources]
    q = sum(P * np.outer(em * u, em * v) for (u, v), (*_, P) in zip(f, sources)) / (a * b * 1e-6)
    return [float(np.sum(Z * q * np.outer(u, v))) for u, v in f], (Z, q, am, bn)


def plate_at(field, x, y):
    Z, q, am, bn = field
    return float(np.sum(Z * q * np.outer(np.cos(am * x * 1e-3), np.cos(bn * y * 1e-3))))


FOUR = [("copper", 35.0, 30.0), ("dielectric", 200.0, None), ("copper", 35.0, 90.0), ("dielectric", 1060.0, None),
        ("copper", 35.0, 90.0), ("dielectric", 200.0, None), ("copper", 35.0, 30.0)]
BARE = [(k, t, 0.0 if f == 30.0 else f) for k, t, f in FOUR]        # nothing but tracks that do not touch outside
TWO = [("copper", 35.0, 20.0), ("dielectric", 1500.0, None), ("copper", 35.0, 90.0)]


def stack(rows):
    return [dict(kind=k, t_um=t, **({} if f is None else {"coverage": f})) for k, t, f in rows]


def r1():
    """Limit 2 % of the rise on the grid a new study starts with: the best film-coefficient formulas scatter by 5 - 15 %
    (R10), the grid must stay far below that. The finer grid must come closer."""
    print("R1 a small package on a meshed board against the exact series", flush=True)
    a, b, h = 60.0, 50.0, 20.0
    for tag, rows, model, size, x, y in (("30/90/90/30", FOUR, "layers", (6.0, 5.0), 38.0, 20.0),
                                         ("bare outside", BARE, "layers", (3.0, 3.0), 30.0, 25.0),
                                         ("one body", FOUR, "orthotropic", (3.0, 3.0), 30.0, 25.0)):
        err = {}
        for cells, ch in (("start", {}), ("half", {"mesh_h": 1.0, "mesh_hz": 0.5, "comp_cells": 8, "board_cells": 12})):
            p = study(board_L=a, board_W=b, board_model=model, layers=stack(rows), cooling="fixed", h_fixed=h,
                      radiation=0, sink_on="none", comps=[part("U1", x, y, *size, 1.0)], **ch)
            kin, kth, t, per = M.board_k(p)
            ex = plate(a, b, [(x, y, *size, 1.0)], per if model == "layers" else [(t, kin, kth)], h)[0][0]
            for s in solvers():
                prob, r, o = solve(p, s, "R1", lambda side: side == 4)
                e = (o["c0_Tb"] - p["Ta"]) / ex - 1.0
                err[cells, s] = e
                ok(f"R1 {tag} {size[0]:g} x {size[1]:g} mm, {cells} grid, {s}", abs(e) <= 0.02,
                   f"{o['c0_Tb'] - p['Ta']:.4f} K against {ex:.4f} K ({100 * e:+.2f} %, limit 2 %; "
                   f"{len(prob['grid'].nodes)} nodes)")
        for s in solvers():
            ok(f"R1 {tag} finer is closer, {s}", abs(err["half", s]) < abs(err["start", s]) + 1e-4,
               f"{100 * err['start', s]:+.2f} -> {100 * err['half', s]:+.2f} %")


def r2():
    """Limit 1 % of the rise: the published values are exact series printed to 0.01 K; what is left is the grid. The
    series of R1 with the paper's 50 terms: 0.02 K (with 600 terms case 2 comes out 0.02 K higher than printed)."""
    print("R2 published plates with several sources (Muzychka, Culham and Yovanovich 2003)", flush=True)
    five = [(50, 50), (30, 50), (70, 50), (50, 30), (50, 70)]
    cases = [("case 1(b)", 300.0, 300.0, 10.0, [("copper", 2000.0, 100.0), ("dielectric", 10000.0, None)], 350.0, 10.0,
              [(90, 90, 25, 25, 10.0), (210, 210, 25, 25, 15.0)], [56.05, 59.19], 25.0),
             ("case 2", 50.0, 50.0, 400.0, [("copper", 10000.0, 100.0)], 150.0, 0.4,
              [(12.5, 12.5, 10, 10, 10.0), (37.5, 12.5, 10, 10, 25.0), (12.5, 37.5, 10, 10, 20.0),
               (37.5, 37.5, 10, 10, 15.0)], [96.85, 102.33, 100.10, 99.07], 25.0),
             ("case 3", 100.0, 100.0, 50.0, [("copper", 10000.0, 100.0)], 50.0, 0.4,
              [(x, y, 20, 20, 5.0) for x, y in five], [78.87], 25.0)]
    for tag, a, b, h, rows, kcu, kd, src, ref, Ta in cases:
        p = study(board_L=a, board_W=b, board_model="layers", layers=stack(rows), k_cu=kcu, k_d_xy=kd, k_d_z=kd, Ta=Ta,
                  cooling="fixed", h_fixed=h, radiation=0, sink_on="none", mesh_h=a / 50.0, mesh_hz=2.0,
                  comps=[part(f"U{i + 1}", *s[:4], s[4]) for i, s in enumerate(src)])
        own = [Ta + v for v in plate(a, b, src, M.board_k(p)[3], h, terms=50)[0]]
        if len(ref) == 1:
            own = [float(np.mean(own))]                         # case 3 prints the mean over its five sources
        ok(f"R2 {tag} the series of R1", max(abs(u - v) for u, v in zip(own, ref)) <= 0.02 + 1e-9,
           ", ".join(f"{u:.3f}" for u in own) + " degC against the printed " + ", ".join(f"{v:.2f}" for v in ref) +
           " (limit 0.02 K)")
        for s in solvers():
            _, _, o = solve(p, s, "R2", lambda side: side == 4)
            got = [o[f"c{i}_Tb"] for i in range(len(src))]
            got = [float(np.mean(got))] if len(ref) == 1 else got
            e = [(u - v) / (v - Ta) for u, v in zip(got, ref)]
            ok(f"R2 {tag} {s}", max(abs(x) for x in e) <= 0.01, ", ".join(f"{u:.2f}" for u in got) + " degC, " +
               ", ".join(f"{100 * x:+.2f}" for x in e) + " % of the rise (limit 1 %)")


def r3():
    """Too cool by more than 5 % is refused: with that the package's real rise can pass a limit the study says it keeps.
    (Too hot is on the safe side: a note.) The error itself comes from the series of this file."""
    print("R3 the board as one body: refused where it makes a package too cool", flush=True)
    d = M.defaults()
    ok("R3 a new study", d["board_model"] == "layers",
       f"starts with the board as '{d['board_model']}' (wanted: layers)")
    for tag, rows in (("30/90/90/30", FOUR), ("bare outside", BARE), ("two layers", TWO)):
        for size in (3.0, 8.0, 20.0, 40.0):
            p = study(board_model="orthotropic", layers=stack(rows), sink_on="none",
                      comps=[part("U1", 50.0, 40.0, size, size, 1.0)])
            kin, kth, t, per = M.board_k(p)
            src = [(50.0, 40.0, size, size, 1.0)]
            # natural convection and radiation take about 10 W/(m^2 K); below only here: the two sides together
            one, lay = (plate(100.0, 80.0, src, q, 20.0)[0][0] for q in ([(t, kin, kth)], per))
            e = one / lay - 1.0
            said = [m for m in M.check(p) if "one body" in m]
            want = e < -0.05
            if abs(e + 0.05) < 0.015:
                continue                                        # too near the line to call (the program's h is its own)
            ok(f"R3 {tag}, {size:g} mm package", bool(said) == want, f"one body {100 * e:+.1f} %: "
               f"{'refused' if said else 'accepted'} (wanted: {'refused' if want else 'accepted'})")


def cell_k(shape, f, kcu, kd, s, n=40):
    """Conductivity along a layer whose square unit cell holds a square hole or island: heat straight across, solved."""
    a = 10.0
    w = a * math.sqrt(1.0 - f if shape == "holes" else f)
    out, inn = (0, 1) if shape == "holes" else (1, 0)
    g = Grid([Box(out, (0, 0, 0), (a, a, 1.0)), Box(inn, ((a - w) / 2,) * 2 + (0.0,), ((a + w) / 2,) * 2 + (1.0,))],
             h=(a / n, a / n, 1.0))
    kd_ = np.where((g.body == 0)[:, None], kcu, kd) * np.ones((1, 3)) * 1e-3
    ec, es = g.exposed()
    held = [{"cells": ec[es == i], "sides": es[es == i], "T": [v]} for i, v in ((0, 0.0), (1, 1.0))]
    T = S.LIN[s](g, kd_, np.zeros(len(g.hexes)), [], held, [1.0], os.path.join(OUT, "R4", s))[0]
    H = g.hexes
    dT = (T[H[:, [1, 2, 5, 6]]].mean(1) - T[H[:, [0, 3, 4, 7]]].mean(1)) / g.cell_size[:, 0]
    return float(np.sum(kd_[:, 0] * dT * g.volume) / (a * 1.0) * 1e3)


def r4():
    """The program's value may not lie above the bound, and at most 5 % above the solved plane with holes (the bound is
    reached by round holes of all sizes, square ones in rows come within a few per cent)."""
    print("R4 a copper layer that covers part of its area", flush=True)
    kcu, kd = 391.0, 0.4
    for f in (0.9, 0.7, 0.5, 0.3):
        k = closed.layer_k({"kind": "copper", "t_um": 35.0, "coverage": 100 * f}, kcu, (kd, kd))[0]
        bound = f * kcu + (1 - f) * kd - (kcu - kd) ** 2 * f * (1 - f) / (kcu * (1 - f) + kd * f + kcu)
        ok(f"R4 {100 * f:.0f} % copper, the bound", k <= bound * (1 + 1e-9),
           f"the program's {k:.2f} W/(m K), no even pattern above {bound:.2f}")
        if f >= 0.5:
            for s in solvers():
                v = cell_k("holes", f, kcu, kd, s)
                e = k / v - 1.0
                ok(f"R4 {100 * f:.0f} % copper, plane with square holes, {s}", -0.02 <= e <= 0.05,
                   f"solved {v:.2f} W/(m K), the program {100 * e:+.1f} % (limits -2 and +5 %)")
    v = cell_k("islands", 0.3, kcu, kd, "skfem")
    print(f"  (30 % copper in separate squares: {v:.2f} W/(m K) - such a layer is entered as 0 %; the window says so)")


def r5():
    """Limits: 0.1 % where the answer is linear or known at the nodes, 1 % for the peak of a parabola between them."""
    print("R5 one-dimensional parts by hand", flush=True)
    # (a) a block over the whole board, heat q'' = q H made evenly in it; h below and above, edges insulated
    H, kb, h = 8.0, 0.9, 50.0
    for a, b, P, cell in ((24.0, 20.0, 2.0, 2.0), (1000.0, 800.0, 3000.0, 100.0)):
        p = study(board_L=a, board_W=b, board_model="layers", k_cu=391.0, k_d_xy=0.81, k_d_z=0.29, cooling="fixed",
                  h_fixed=h, radiation=0, sink_on="none", mesh_h=cell,
                  layers=stack([("copper", 35.0, 100.0), ("dielectric", 1500.0, None), ("copper", 70.0, 100.0)]),
                  comps=[part("U1", a / 2, b / 2, a, b, P, H=H, model="block", k=kb)])
        q, L, area = P / (a * b * H * 1e-9), H * 1e-3, a * b * 1e-6
        Rb = (35e-6 / 391.0 + 1.5e-3 / 0.29 + 70e-6 / 391.0) + 1.0 / h      # typed: through the laminate 0.29
        # k T'' = -q; T = A + B z - q z^2 / 2k; bottom flux k B = A / Rb, top flux q L - k B = h T(L)
        A = (q * L + h * q * L * L / (2 * kb)) / (1.0 / Rb + h * (1.0 + L / (kb * Rb)))
        B = A / (Rb * kb)
        zt = B * kb / q
        ref = {"c0_Tj": A + B * zt - q * zt * zt / (2 * kb), "c0_Tc": A + B * L - q * L * L / (2 * kb), "c0_Tb": A}
        print(f"  {a:g} x {b:g} mm: the block's middle is {ref['c0_Tj'] - ref['c0_Tc']:.3f} K above its top "
              f"(q L^2 / 2k over the {1e3 * (L - zt):.2f} mm between)")
        for s in solvers():
            _, _, o = solve(p, s, "R5a", lambda side: side in (4, 5))
            for k, lab, lim in (("c0_Tj", "hottest point", 0.01), ("c0_Tc", "top face", 0.001),
                                ("c0_Tb", "board under it", 0.001)):
                near(f"R5 heated block on {a:g} mm, {lab}, {s}", o[k] - p["Ta"], ref[k], lim, "K")
            near(f"R5 heat from the board's underside on {a:g} mm, {s}", o["Q_board"], A / Rb * area, 0.001, "W")
            near(f"R5 heat from the block on {a:g} mm, {s}", o["Q_components"], P - A / Rb * area, 0.001, "W")
    # (b) the interface pad: drop = heat x t / (k A); heat from the network (two-resistor) or the block's own top
    for tag, ch in (("two-resistor package", {}), ("block", {"model": "block", "k": 20.0})):
        c = part("U1", 20.0, 20.0, 12.0, 10.0, 4.0, Rjc=2.0, Rjb=8.0)
        c.update(ch)
        p = study(board_L=40.0, board_W=40.0, board_model="layers", cooling="fixed", h_fixed=30.0, radiation=0,
                  sink_on="U1", sink_L=20.0, sink_W=20.0, fins=0, sink_k=2000.0, sink_t=3.0, tim_t=250.0, tim_k=3.0,
                  comps=[c])
        R = 250e-6 / (3.0 * 120e-6)
        for s in solvers():
            prob, r, o = solve(p, s, "R5b")
            g, T = prob["grid"], r["T"]
            z0 = 1.0 + (0.0 if c["model"] == "2R" else 0.25)
            I, Af = g.face_integral(T, *g.faces_on([M.SINK], 4, z0, ((14.0, 26.0), (15.0, 25.0))))
            if c["model"] == "2R":
                Q = (o["c0_Tj"] - o["c0_Tc"]) / 2.0
            else:                                               # the heat through the pad: what the sink gives off
                Q = r["flows"]["sink"] + sum(x for x in r.get("gap_flows", {}).values())
            near(f"R5 pad under a sink, {tag}, {s}", (o["c0_Tc"] - I / Af) / Q, R,
                 0.02 if c["model"] == "block" else 0.001, "K/W", "t / (k A)")
    # (c) vias: one, and 16 side by side, in a board of 1.65 mm that conducts next to nothing: top to bottom
    for n, ref in ((1, 261.0), (16, 16.3)):
        c = part("U1", 4.0, 4.0, 8.0, 8.0, 0.1, vias=n, via_d=0.3048, via_t=17.5)
        p = study(board_L=8.0, board_W=8.0, board_model="layers", sink_on="none", k_cu=400.0, k_d_xy=0.01, k_d_z=1e-5,
                  cooling="fixed", h_fixed=1000.0, radiation=0, layers=stack([("dielectric", 1650.0, None)]), comps=[c])
        for s in solvers():
            prob, r, o = solve(p, s, "R5c", lambda side: side == 4)
            I, Af = prob["grid"].face_integral(r["T"], *prob["grid"].faces_on([M.BOARD], 4, -1.65))
            near(f"R5 {n} thermal via{'s' if n > 1 else ''}, {s}", (o["c0_Tb"] - I / Af) / 0.1, ref, 0.005, "K/W",
                 "TI AN-2020 table 1")
    # (d) a board held at its four edges, heated evenly over its whole area by a thin block, (almost) no other cooling
    a, b = 60.0, 40.0
    for tag, layer, kt, P in (("copper", ("copper", 200.0, 100.0), 391.0 * 200e-6, 3.0),
                              ("laminate", ("dielectric", 500.0, None), 0.81 * 500e-6, 0.05)):  # typed: along it 0.81
        p = study(board_L=a, board_W=b, board_model="layers", cooling="fixed", h_fixed=0.001, radiation=0,
                  sink_on="none", Ta=25.0, edge_hold=1, edge_T=25.0, mesh_h=1.0, k_d_xy=0.81, k_d_z=0.29,
                  layers=stack([layer]), comps=[part("U1", a / 2, b / 2, a, b, P, H=0.1, model="block", k=0.001)])
        w = P / (a * b * 1e-6)
        m = np.arange(1, 400, 2)
        X, Y = np.meshgrid(m * math.pi / (a * 1e-3), m * math.pi / (b * 1e-3), indexing="ij")
        c16 = 16.0 * w / (math.pi ** 2 * np.outer(m, m) * kt * (X * X + Y * Y))
        mean = float(np.sum(c16 * 4.0 / (math.pi ** 2 * np.outer(m, m))))
        for s in solvers():
            prob, r, o = solve(p, s, "R5d")
            near(f"R5 {tag} board held at its edges, mean, {s}", o["c0_Tb"] - 25.0, mean, 0.01, "K",
                 "the double series")
            qh = held_from_field(prob, r["T"])
            near(f"R5 {tag}, heat into the held edges, {s}", o["Q_held"], P, 0.002, "W", "the heat made")
            near(f"R5 {tag}, the same heat from the temperature field, {s}", qh, P, 0.03, "W", "the heat made")


def held_from_field(prob, T):
    """Heat into the held faces from the gradient in the cells beside them (its own sum, first order)."""
    g, Q = prob["grid"], 0.0
    for h in prob["held"]:
        for c, sd in zip(np.asarray(h["cells"]), np.asarray(h["sides"])):
            ax = int(sd) // 2
            here = g.quads([c], [sd])[0]
            other = np.setdiff1d(g.hexes[c], here)
            dT = float(T[other].mean() - T[here].mean()) / g.cell_size[c, ax]
            Q += prob["kdiag"][c, ax] * dT * float(g.areas([c], [sd])[0])
    # one-sided over half a cell: the source of the half cell beside the edge is missing (cell 1 mm: below 5 %)
    A = sum(float(g.areas([c], [sd])[0]) for h in prob["held"] for c, sd in zip(h["cells"], h["sides"]))
    t = float(np.ptp(g.nodes[np.unique(g.hexes[np.concatenate([h["cells"] for h in prob["held"]])])][:, 2]))
    P = float(np.sum(prob["q"] * g.volume))
    return Q + P * 0.5 * float(np.mean(g.cell_size[:, 0])) * (A / t) / (np.ptp(g.x) * np.ptp(g.y))


# ============================================================================== radiation
def f_opposite(a, b, c):
    X, Y = a / c, b / c
    x1, y1 = math.sqrt(1 + X * X), math.sqrt(1 + Y * Y)
    return 2.0 / (math.pi * X * Y) * (
        math.log(x1 * y1 / math.sqrt(1 + X * X + Y * Y)) + X * y1 * math.atan(X / y1) + Y * x1 * math.atan(Y / x1)
        - X * math.atan(X) - Y * math.atan(Y))


def f_corner(h, w, l):
    H, W = h / l, w / l
    H2, W2 = H * H, W * W
    s = H2 + W2
    big = (1 + W2) * (1 + H2) / (1 + s) * (W2 * (1 + s) / ((1 + W2) * s)) ** W2 * (H2 * (1 + s) / ((1 + H2) * s)) ** H2
    return 1.0 / (math.pi * W) * (W * math.atan(1 / W) + H * math.atan(1 / H) - math.sqrt(s) *
                                  math.atan(math.sqrt(1 / s)) + 0.25 * math.log(big))


def tower(L, W, tb, n, t, H, **ch):
    """A sink that is all there is: its base covers its package and the board."""
    c = dict(M.DEFAULT_COMPS[1], name="U1", x=L / 2, y=W / 2, L=L, W=W, H=1.0, P=1.0, k=100.0, eps=0.0)
    p = study(board_L=L, board_W=W, board_eps=0.0, comps=[c], sink_on="U1", sink_L=L, sink_W=W, sink_t=tb, fins=n,
              fin_t=t, fin_h=H, sink_k=2000.0, layers=stack([("dielectric", 1000.0, None)]), board_model="layers",
              mesh_h=L / 5.0, comp_cells=2, tim_t=10.0, tim_k=100.0)
    p.update(ch)
    return p


def r6():
    """Limits: 2 % for a view factor (rays; the film beside it is known to 5 - 15 %) and for what a black sink sends
    out, 0.5 % for a face that sees only the room (exact but for the even temperature it is given)."""
    print("R6 radiation between faces", flush=True)
    try:
        from solverstudio.modules.electronics import radiate
    except ImportError:
        radiate = None
        ok("R6 view factors", False, "the program has none: every face sees only the room")
    if radiate is not None:
        def sq(ax, sg, pl, u0, u1, v0, v1):
            return {"axis": ax, "sign": sg, "plane": pl, "rects": np.array([[u0, u1, v0, v1]], float)}
        for a, b, c in ((15.0, 30.0, 4.0), (30.0, 30.0, 30.0), (100.0, 80.0, 1.3)):
            box = [((0, 0, -1), (a, b, 0)), ((0, 0, c), (a, b, c + 1))]
            F, _ = radiate.view_factors([sq(2, 1, 0.0, 0, a, 0, b), sq(2, -1, c, 0, a, 0, b)], box)
            near(f"R6 two plates {a:g} x {b:g}, {c:g} mm apart", F[0, 1], f_opposite(a, b, c), 0.02, "", "Howell C-11")
        for hh, w, l in ((15.0, 4.0, 30.0), (30.0, 30.0, 30.0)):
            box = [((0, 0, -1), (w, l, 0)), ((-1, 0, 0), (0, l, hh))]
            F, _ = radiate.view_factors([sq(2, 1, 0.0, 0, w, 0, l), sq(0, 1, 0.0, 0, l, 0, hh)], box)
            near(f"R6 floor {w:g} and wall {hh:g} mm on an edge of {l:g}", F[0, 1], f_corner(hh, w, l), 0.02, "",
                 "Howell C-14")
        F, A = radiate.view_factors([sq(2, 1, 0.0, 0, 1000, 0, 1000), sq(2, -1, 1.0, 0, 1000, 0, 1000)],
                                    [((0, 0, -1), (1000, 1000, 0)), ((0, 0, 1), (1000, 1000, 2))])
        Gx, _ = radiate.exchange(F, A, [0.8, 0.3])
        near("R6 two wide grey plates, 0.8 and 0.3", Gx[0, 1] / A[0], 1.0 / (1 / 0.8 + 1 / 0.3 - 1.0), 0.01, "",
             "1 / (1/e1 + 1/e2 - 1)")
    # a black sink at one temperature (no other cooling). Each gap between two fins is a black trough whose walls send
    # A_k (1 - sum_l F_kl) out through its three openings k, l - the top S x L and the two ends S x H
    L, W, tb, H = 30.0, 30.0, 2.0, 15.0
    for n, t in ((7, 1.0), (3, 1.0)):
        p = tower(L, W, tb, n, t, H, cooling="fixed", h_fixed=0.001, radiation=1, sink_eps=1.0)
        S_ = (W - n * t) / (n - 1)
        through = 4 * S_ * L * f_corner(H, L, S_) + 2 * S_ * H * f_opposite(S_, H, L)
        ref = L * W + 2 * (L + W) * (tb + H) - (n - 1) * through
        for s in solvers() if n == 7 else ("skfem",):
            prob, r, o = solve(p, s, "R6")
            Ts = float(np.mean(r["T"][np.unique(prob["grid"].hexes[prob["grid"].body == M.SINK])])) + T0K
            near(f"R6 black sink with {n} fins at {Ts - T0K:.1f} degC, {s}",
                 o["Q_sink"] / (SIGMA * (Ts ** 4 - (25.0 + T0K) ** 4)) * 1e6, ref, 0.02, "mm2 of black surface",
                 "its outer box less the open channels'")
    # each part with its own emissivity: a block over the whole board, so that no face sees another
    a, b, H, tb = 30.0, 20.0, 5.0, 1.0
    p = study(board_L=a, board_W=b, board_model="layers", board_eps=0.4, cooling="fixed", h_fixed=0.001, radiation=1,
              sink_on="none", layers=stack([("dielectric", 1000.0 * tb, None)]),
              comps=[part("U1", a / 2, b / 2, a, b, 0.5, H=H, model="block", k=200.0, eps=0.9)])
    for s in solvers():
        prob, r, o = solve(p, s, "R6")
        g, Q = prob["grid"], {"board": 0.0, "components": 0.0}
        ec, es = g.exposed()
        for body, role, e in ((M.BOARD, "board", 0.4), (M.COMP, "components", 0.9)):
            for side in range(6):
                m = (g.body[ec] == body) & (es == side)
                if m.any():
                    I, Af = g.face_integral(r["T"], ec[m], es[m])
                    Q[role] += e * SIGMA * Af * 1e-6 * ((I / Af + T0K) ** 4 - (25.0 + T0K) ** 4)
        for role, e in (("board", 0.4), ("components", 0.9)):
            near(f"R6 emissivity {e:g} of the {role}, {s}", o[f"Q_{role}"], Q[role], 0.005, "W",
                 "e sigma A (T^4 - Ta^4)")


# ============================================================================== fins
# ENCIT 2012-324: number of fins, height (mm); (rise of the sink over the air K, measured film W/(m^2 K)) read from its
# figures 4-6 to +-0.2 (each point is the mean of five runs); base 100 x 100.1 x 4 mm, fins 2 mm; radiation neglected by
# the authors
SINKS = {1: (7, 7.0, [(14, 6.2), (21, 7.9), (32, 8.0), (45, 8.3), (58, 8.7), (76, 9.0), (91, 9.7)]),
         2: (7, 14.0, [(12, 4.7), (27, 6.2), (35, 6.9), (51, 7.7), (57, 7.8), (62, 8.1), (68, 8.4)]),
         3: (7, 20.0, [(14, 6.3), (23, 6.4), (27, 7.8), (33, 8.8), (41, 9.3), (48, 10.0), (59, 10.3)]),
         4: (14, 7.0, [(12, 2.6), (19, 3.1), (27, 4.0), (37, 4.5), (44, 5.4), (57, 5.5), (69, 6.0)]),
         5: (14, 14.0, [(12, 3.0), (26, 4.0), (33, 4.6), (42, 5.0), (51, 5.2), (60, 5.4), (65, 5.5)]),
         6: (14, 20.0, [(8, 2.5), (13, 3.1), (17, 3.6), (23, 4.2), (29, 4.6), (36, 5.0), (42, 5.4), (50, 5.8),
                        (56, 6.0)])}


def conv(cool, Ts, g):
    """The program's convection film coefficient of a cooled face (before 2026-12-25: solve.film without radiation)."""
    f = getattr(S, "convection", None)
    return f(cool, Ts, g) if f else S.film(cool, Ts, g["facing"], g["L_mm"], g["Lflow_mm"], 0.0)


def sink_film(prob, Ts):
    """Mean convection film coefficient of the sink's faces, all at Ts."""
    g = prob["grid"]
    hA = [(conv(prob["cooling"], Ts, a), float(g.areas(a["cells"], a["sides"]).sum()))
          for a in prob["air"] if a["role"] == "sink"]
    return sum(h * A for h, A in hA) / sum(A for _, A in hA), sum(A for _, A in hA)


def r7():
    """Limit: never more than 10 % above a measured value (reading the figures: +-0.2 of 2.5 to 10, 2 - 8 %) - the side
    on which a sink is promised to cool better than it does. Below: down to half, on the safe side; the number is
    printed."""
    print("R7 fins in still air against measured sinks", flush=True)
    for k, (n, H, pts) in SINKS.items():
        p = tower(100.0, 100.1, 4.0, n, 2.0, H, cooling="natural", radiation=0)
        prob = M.build(p)
        e = [sink_film(prob, 25.0 + dT)[0] / h - 1.0 for dT, h in pts]
        ok(f"R7 sink {k} ({n} fins of {H:g} mm)", max(e) <= 0.10 and min(e) >= -0.5,
           f"{len(pts)} rises from {pts[0][0]} to {pts[-1][0]} K: {100 * min(e):+.0f} to {100 * max(e):+.0f} % of the "
           f"measured film (limits -50 and +10 %)")
    # the whole path once: sink 5 with the power that its measured film carries at 42 K
    n, H, pts = SINKS[5]
    p = tower(100.0, 100.1, 4.0, n, 2.0, H, cooling="natural", radiation=0)
    prob = M.build(p)
    _, A = sink_film(prob, 67.0)
    p["comps"][0]["P"] = P = 5.0 * A * 1e-6 * 42.0
    for s in solvers():
        prob = keep_air(M.build(p), lambda side: True)
        prob["air"] = [a for a in prob["air"] if a["role"] == "sink"]
        r = S.run(prob, s, os.path.join(OUT, "R7"), log=quiet)
        g = prob["grid"]
        rise = float(np.mean(r["T"][np.unique(g.hexes[g.body == M.SINK])])) - 25.0
        ok(f"R7 sink 5 with {P:.2f} W, {s}", 0.92 * 42.0 <= rise <= 1.6 * 42.0,
           f"{rise:.1f} K over the air, measured 42 K (limits -8 and +60 %)")
    # the worked vertical sink: 15 fins of 1 x 24 mm, 180 mm high, gap 7.2 mm, 55 K: 5.08 W/(m^2 K) on both sides of the
    # fins, 36.2 W
    p = tower(120.0, 180.0, 5.0, 15, 1.0, 24.0, cooling="natural", radiation=0, orientation="vertical", fin_dir="y")
    prob = M.build(p)
    fin = [a for a in prob["air"] if a["role"] == "sink" and int(a["sides"][0]) in (0, 1)]
    g = prob["grid"]
    Q = sum(conv(prob["cooling"], 80.0, a) * float(g.areas(a["cells"], a["sides"]).sum()) for a in fin) * 1e-6 * 55.0
    ok("R7 vertical sink, worked example", 0.85 * 36.2 <= Q <= 1.10 * 36.2,
       f"{Q:.1f} W from the fins against 36.2 W ({100 * (Q / 36.2 - 1):+.1f} %, limits -15 and +10 %)")


CFM = 0.0004719
# Simons 2004, sink 50 x 50 mm with fins of 0.5 x 25 mm: number of fins, air through it (CFM), its resistance (K/W,
# table 2) and pressure drop (Pa, read from figure 2 to +-0.2) - first without, then with bypass
SIMONS = [(10, 6.6, 1.31, 3.7), (20, 4.1, 0.74, 7.1), (30, 2.4, 0.80, 10.3),
          (10, 4.9, 1.48, 2.4), (20, 2.6, 0.91, 3.7), (30, 1.1, 1.76, 4.6)]


def r8():
    """Limits: resistance and pressure drop 12 % (flows printed to two digits, 1.1 CFM is +-5 %; pressures read from a
    small figure), a flat plate 0.1 % of the numbers typed here. (The article does not give the thickness of the sink's
    base, so the split of the air between sink and bypass cannot be checked with it: the first draft guessed 3 mm.)"""
    print("R8 fins in an air stream", flush=True)
    L = W = 50.0
    t, H = 0.5, 25.0
    p300 = closed.air(300.0)
    have = hasattr(closed, "h_fins_at")
    for n, c, R, dP in SIMONS:
        S_, Af = (W - n * t) / (n - 1), H * (W - n * t) * 1e-6
        A = (2 * n * H * L + (n - 1) * S_ * L) * 1e-6
        V = c * CFM / Af
        h = closed.h_fins_at(V, p300, L, S_) if have else closed.h_forced(V, 27.0, 27.0, L)
        m = math.sqrt(2 * h / (200.0 * t * 1e-3)) * H * 1e-3
        near(f"R8 {n} fins, {c} CFM", 1.0 / (h * A * math.tanh(m) / m), R, 0.12, "K/W", "Simons, table 2")
        if have:
            near(f"R8 {n} fins, {c} CFM, pressure drop",
                 closed.fins_loss(V, L, W, n, t, S_, H, p300["nu"]) * 1.177 * V * V / 2, dP, 0.12, "Pa",
                 "Simons, figure 2")
    # the window's own path: a sink in a free stream. Air that enters between the fins cannot leave hotter than they are
    for n, U in ((7, 1.0), (15, 1.0), (15, 3.0)):
        p = tower(30.0, 30.0, 2.0, n, 1.0, 15.0, cooling="forced", U=U, radiation=0)
        prob = M.build(p)
        S_, g, Q = (30.0 - n) / (n - 1), prob["grid"], 0.0
        for a in prob["air"]:
            y = float(g.nodes[g.quads(a["cells"], a["sides"])][..., 1].mean())
            if a["role"] == "sink" and int(a["sides"][0]) in (2, 3) and 0.01 < y < 29.99:       # inside the gaps
                Q += conv(prob["cooling"], 65.0, a) * float(g.areas(a["cells"], a["sides"]).sum()) * 1e-6 * 40.0
        rho_cp = 1.11 * 1007.0                                  # air at 45 degC
        most = rho_cp * U * (n - 1) * S_ * 15.0 * 1e-6 * 40.0
        ok(f"R8 {n} fins at {U:g} m/s: heat within what the air between them can carry", Q <= most,
           f"{Q:.2f} W, at most {most:.2f} W")
    for Re, Nu in ((1e4, 59.15), (1e6, 1303.9)):    # 0.664 Re^0.5 Pr^(1/3), (0.037 Re^0.8 - 871) Pr^(1/3) at Pr 0.707
        U = 2.0 if Re < 1e5 else 20.0
        L_ = Re * p300["nu"] / U
        T = 300.0 - T0K
        near(f"R8 flat plate at Re {Re:.0e}", closed.h_forced(U, T, T, L_ * 1e3) * L_ / p300["k"], Nu, 0.001, "",
             "the formula by hand")


def r9():
    """Limit: less than 1 % of the heat may leave to the room straight from a space of 1.2 mm that is open only at its
    rim."""
    print("R9 the closed space under the heat sink's overhang (the study a user starts with)", flush=True)
    p = study(board_model="layers")
    prob = M.build(p)
    g = prob["grid"]
    x0, x1, y0, y1, z0 = 25.0, 55.0, 25.0, 55.0, 1.2
    Q = X = 0.0
    r = S.run(prob, "skfem", os.path.join(OUT, "R9"), log=quiet)
    for i, a in enumerate(prob["air"]):
        c, s = np.asarray(a["cells"]), np.asarray(a["sides"])
        q = g.nodes[g.quads(c, s)].mean(1)
        inside = (q[:, 0] > x0) & (q[:, 0] < x1) & (q[:, 1] > y0) & (q[:, 1] < y1) & (q[:, 2] >= -1e-9) & \
            (q[:, 2] <= z0 + 1e-9) & (s >= 4)
        if not inside.any():
            continue
        I, A = g.face_integral(r["T"], c[inside], s[inside])
        Q += r["h_air"][i] * 1e-6 * (I - 25.0 * A)
        X += A
    ok("R9 heat to the room from inside the space", Q <= 0.01 * r["P_total"],
       f"{Q:.3f} W of {r['P_total']:.2f} W ({100 * Q / r['P_total']:.1f} %, limit 1 %), {X:.0f} mm2")
    if "gap_flows" in r:
        print(f"  (it passes {sum(r['gap_flows'].values()):.3f} W from the sink to the board)")


# ============================================================================== film coefficients
def h_ref(Ts, Ta, a, b, facing):
    """Jaffer 2023, eq. (30), (55), (56): plate a x b mm (vertical: a high); air from the program's table (checked
    below)."""
    Tf = 0.5 * (Ts + Ta) + T0K
    p = closed.air(Tf)
    f = G / Tf * abs(Ts - Ta) / (p["nu"] * p["alpha"])
    r = 3.0 ** -0.5
    Xi = (1.0 + (0.5 / p["Pr"]) ** r) ** (1.0 / r)
    if facing == "up":
        L = a * b / (2 * (a + b)) * 1e-3
        return (0.642 + 0.370 * (f * L ** 3) ** (1 / 6)) ** 2 * p["k"] / L
    if facing == "down":
        L = 0.5 * min(a, b) * 1e-3
        return (0.341 + 0.550 * (f * L ** 3 / Xi) ** 0.2) * p["k"] / L
    L = a * 1e-3
    return (math.sqrt(0.682) + math.sqrt(0.150 * (f * L ** 3 / Xi) ** (1 / 3))) ** 2 * p["k"] / L


def r10():
    """Limits: at most 5 % above the formula (its own scatter against the measurements: 4 - 7 % up, 5 - 16 % vertical,
    4 % down), at most 50 % below (small plates: on the safe side)."""
    print("R10 film coefficients of plates", flush=True)
    for facing in ("up", "down", "vertical"):
        e = {}
        for a, b in ((5, 6), (15, 15), (30, 30), (60, 60), (80, 100), (160, 100), (250, 350)):
            for dT in (10.0, 30.0, 60.0):
                L = a if facing == "vertical" else a * b / (2.0 * (a + b))
                g = {"facing": facing, "L_mm": L, "Lflow_mm": b, "short_mm": min(a, b)}
                own = conv({"mode": "natural", "Ta": 25.0}, 25.0 + dT, g)
                e[a, b, dT] = own / h_ref(25.0 + dT, 25.0, a, b, facing) - 1.0
        hi, lo = max(e, key=e.get), min(e, key=e.get)
        ok(f"R10 plates facing {facing}", e[hi] <= 0.05 and e[lo] >= -0.5,
           f"{100 * e[lo]:+.0f} % ({lo[0]} x {lo[1]} mm, {lo[2]:g} K) to {100 * e[hi]:+.0f} % ({hi[0]} x {hi[1]} mm, "
           f"{hi[2]:g} K); limits -50 and +5 %")
    h = closed.h_natural(60.0, 10.0, 4000.0, "vertical")
    ok("R10 a plate 4 m high at 60 degC in air of 10 degC", abs(h / 4.84 - 1) <= 0.15,
       f"{h:.2f} W/(m2 K); worked example 4.84 (Bahrami's example 1, another formula, 0.1 Ra^(1/3); limit 15 %)")
    # the edges of a board: the same air whether the board is meshed as one body or in layers
    out = {}
    for m in ("orthotropic", "layers"):
        p = study(board_model=m, sink_on="none", radiation=0)
        prob = M.build(p)
        edge = [a for a in prob["air"] if a["role"] == "board" and int(a["sides"][0]) < 4]
        hA = sum(conv(prob["cooling"], 45.0, a) * float(prob["grid"].areas(a["cells"], a["sides"]).sum()) for a in edge)
        out[m] = hA / (360.0 * sum(v[0] for v in M.board_k(p)[3]))
    top = closed.h_natural(45.0, 25.0, 100 * 80 / 360.0, "up")
    ok("R10 the board's edges, meshed in layers", out["layers"] <= 1.1 * top,
       f"{out['layers']:.1f} W/(m2 K) (one body {out['orthotropic']:.1f}); the board's top face has {top:.1f}")
    # the air table: rows of its source (Engineering ToolBox, dry air at 1 bar) within the film temperatures the window
    # allows
    for T, k, nu, Pr in ((200.0, 0.01809, 0.753e-5, 0.736), (300.0, 0.02624, 1.568e-5, 0.707),
                         (450.0, 0.03710, 3.168e-5, 0.684), (550.0, 0.04357, 4.439e-5, 0.680)):
        q = closed.air(T)
        worst = max(abs(q["k"] / k - 1), abs(q["nu"] / nu - 1), abs(q["Pr"] / Pr - 1))
        ok(f"R10 air at {T:.0f} K", worst <= 0.005, f"k {q['k']:.5f}, nu {q['nu']:.3e}, Pr {q['Pr']:.3f}: "
           f"{100 * worst:.1f} % off the source at most (limit 0.5 %)")


# ============================================================================== packages on the standard test board
TI = [("AM2631 ZCZ", 15.0, 5.6, 5.7, {0: 18.6, 1: 12.9, 2: 11.8, 3: 11.1}), ("AM2732 NZN", 13.0, 6.1, 5.9, {0: 18.2})]


def jedec(size, Rjc, Rjb, U, tracks, P=1.5):
    """The package on the four-layer board for ball-grid arrays: 4.5 x 4 in, 1.60 mm, planes of 35 um a quarter of the
    thickness below the faces (TB379, figure 2), laminate 0.87 / 0.31 W/(m K) (TB379, table 2), tracks of 70 um on
    top."""
    rows = [("copper", 70.0, tracks), ("dielectric", 330.0, None), ("copper", 35.0, 100.0), ("dielectric", 730.0, None),
            ("copper", 35.0, 100.0), ("dielectric", 330.0, None), ("copper", 70.0, 0.0)]
    return study(board_L=114.3, board_W=101.6, board_model="layers", layers=stack(rows), k_d_xy=0.87, k_d_z=0.31,
                 sink_on="none", cooling="forced" if U else "natural", U=float(U or 1.0), radiation=1, mesh_h=3.0,
                 comps=[part("U1", 50.8, 50.8, size, size, P, H=1.2, Rjc=Rjc, Rjb=Rjb, eps=0.9)])


def r11():
    """The tracks of the standard board cover 36 - 44 % of the ball pitch and fan out from the package over 25 mm.
    Entered as 40 % copper: -10 and +30 % of the published theta-JA - the two-resistor model is 'typically accurate to
    about 10-30 %' (Autodesk, docs/research_electronics_thermal.md section 5), the wide side where the study is too hot.
    Entered as 0 %, as the window advises for separate tracks: never cooler than published. (An estimate by hand with
    the series of R1 and the program's film formulas before the first run gave -7 to +15 % and +18 to +44 %: the first
    draft had 0 % only.)"""
    print("R11 packages on the JEDEC board: junction to air", flush=True)
    for nm, size, Rjc, Rjb, ref in TI:
        for U, th in ref.items():
            for tracks, lo, hi in ((40.0, -0.10, 0.30), (0.0, 0.0, 9.99)):
                for s in solvers() if U in (0, 2) and size == 15.0 and tracks else ("skfem",):
                    p = jedec(size, Rjc, Rjb, U, tracks)
                    _, r, o = solve(p, s, "R11")
                    v = (o["c0_Tj"] - p["Ta"]) / p["comps"][0]["P"]
                    e = v / th - 1.0
                    ok(f"R11 {nm}, {U} m/s, tracks {tracks:g} %, {s}", lo <= e <= hi,
                       f"{v:.2f} K/W, published {th} K/W ({100 * e:+.0f} %, limits {100 * lo:+.0f} % and " +
                       (f"{100 * hi:+.0f} %)" if hi < 9 else "none upwards)"))


def r12():
    """Limit 2 % of the rise between the grid a new study starts with and one of half its cells; the board as one body:
    2 % at the default of 6 cells against 12."""
    print("R12 the default study on three grids", flush=True)
    base = dict(sink_on="none", board_L=60.0, board_W=50.0)
    comps = [dict(M.DEFAULT_COMPS[1], x=38.0, y=20.0)]
    res = {}
    for tag, ch in (("4 mm", dict(mesh_h=4.0)), ("2 mm (start)", {}),
                    ("1 mm", dict(mesh_h=1.0, comp_cells=8, mesh_hz=0.5))):
        _, r, o = solve(study(comps=comps, board_model="layers", **base, **ch), "skfem", "R12")
        res[tag] = [o[k] - 25.0 for k in ("c0_Tj", "c0_Tb")]
        print(f"    cells of {tag}: {len(r['T'])} nodes, junction +{res[tag][0]:.3f} K, "
              f"board under it +{res[tag][1]:.3f} K")
    for i, lab in enumerate(("junction", "board under it")):
        two, four = (100 * (res[k][i] / res["1 mm"][i] - 1) for k in ("2 mm (start)", "4 mm"))
        ok(f"R12 {lab}, 2 mm against 1 mm", abs(two) <= 2.0, f"{two:+.2f} % (4 mm: {four:+.2f} %; limit 2 %)")
    one = {}
    for n in (2, 6, 12):
        _, r, o = solve(study(comps=comps, board_model="orthotropic", board_cells=n, **base), "skfem", "R12")
        one[n] = o["c0_Tj"] - 25.0
    six, two = (100 * (one[n] / one[12] - 1) for n in (6, 2))
    ok("R12 one body, 6 cells through it against 12", abs(six) <= 2.0,
       f"{six:+.2f} % (2 cells: {two:+.2f} %; limit 2 %)")


CASES = {f"R{i}": f for i, f in enumerate((r1, r2, r3, r4, r5, r6, r7, r8, r9, r10, r11, r12), 1)}

if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    pick = [a for a in sys.argv[1:] if a in CASES] or list(CASES)
    print("solvers:", ", ".join(S.NAMES[s] for s in solvers()), flush=True)
    took = {}
    for k in pick:
        t0 = time.time()
        try:
            CASES[k]()
        except Exception as e:  # noqa: BLE001
            ok(f"{k} stopped", False, f"{type(e).__name__}: {e}")
        took[k] = time.time() - t0
    print()
    for k in pick:
        v = SUM.get(k, [])
        print(f"{k}: {sum(v)} of {len(v)} passed ({took[k]:.0f} s)")
    print(f"\n{len(FAIL)} failed: {FAIL}" if FAIL else "\nALL PASS", f"({sum(took.values()):.0f} s)")
    sys.exit(1 if FAIL else 0)
