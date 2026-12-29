"""Fluids whose viscosity depends on how fast they are sheared, and the fluid library, through the program's own path.

pipe     Developed slow flow in a round pipe (D = 10 mm; blood: 2 mm), pressure gradient and speed on the axis. Exact for every such fluid:
           4 Q / (pi R^3) = 4 / tw^3 int_0^tw g(t) t^2 dt,   dp/dz = 4 tw / D,   tw: wall stress, g(t): shear rate at the stress t
         T. Sochi, "Analytical solutions for the flow of Carreau and Cross fluids in circular pipes and thin slits", arXiv:1502.03314
         (2015), equations 6 and 11 (Weissenberg, Rabinowitsch, Mooney, Schofield). Integrated here by scipy, not by the program's own
         function, and compared first with the closed forms:
           power law   tw = K ((3n + 1) / (4n) 8U / D)^n: D. Wheeler, "Non-Newtonian Fluid Math", Brigham Young University 2019,
                       equations 6 to 8 (Metzner and Reed 1955), https://www2.et.byu.edu/~wheeler/Non-Newtonian_Fluid_Math.pdf
           Bingham     f = 64 / Re (1 + He / (6 Re) - 64 / 3 He^4 / (f^3 Re^7)) (Buckingham 1921, Reiner):
                       https://en.wikipedia.org/wiki/Bingham_plastic, section "Friction factor formulae"
         Power law n = 0.3, 0.5, 0.8 (thinning), 1.5, 2 (thickening); yield stress: a Bingham fluid (10 Pa), a Herschel-Bulkley fluid
         (10 Pa, n = 0.5), one that thickens (2 Pa, n = 1.5), the library's ketchup-like paste; the library's blood (Carreau) at the
         apparent shear rates 1, 10 and 100 1/s.
duct     A Carreau fluid in a square duct at Cu = lambda U / H = 1 and 10: finite elements of second order written here (scikit-fem, the
         cross-section only), checked first against the published f Re of the same fluid at Cu = 0.1, 25.53, and of the Newtonian one,
         28.45: I. Barmak, D. Picchi, A. Gelfgat, N. Brauner, "Flow of a shear-thinning fluid in a rectangular duct",
         arXiv:2310.01953v2 (2024), https://arxiv.org/html/2310.01953v2 (eq. 15 and the table for the square duct). Limit 0.5 %:
         their numbers are computed too, and the one for the constant viscosity (28.43) is 0.1 % off the exact series.
second   The same pipes and ducts on the second solver of these fluids, Elmer (solverstudio/modules/cfd/elmer_flow.py; SU2 has no such
         fluid): a quarter of each between two Ideal walls, elements of half the cell size of the level. Limit 5 % at level 3, what
         the program calls agreement of two solvers; level 2 is reported; the error has to fall. With 5 Pa set at the outlet the
         flow has to leave at 5 Pa (2 %). A yield stress is refused with the reason.
cap      Where such a fluid is hardly sheared its viscosity has no upper end; the solver gets the value at 1 % of the flow's shear rate.
         With 0.1 % and with 10 % instead, the answers may not move by more than 0.5 %: the cap must not be felt.
library  Every fluid of the library whose data is public: CoolProp 8 (water: IAPWS; air: Lemmon; sea water, glycol: measured mixtures) and
         the sources named at the values. Limits: 1 %; 5 % where the sources themselves differ by that much.

Limits for pipe and duct, set on 2026-12-25 before the first run: those of bench_flow_mesh.py, 2 x 2/N^2 + 0.5 % with N cells across: 4.5 %
at mesh level 3 (N = 10), 2.5 % at level 4 (N = 14). The 2/N^2 was worked out there for a constant viscosity; for the ten fluids here the
same sum over a slot gives 1.8 to 2.3 % at N = 10 and 0.9 to 1.2 % at N = 14, so the limits hold for them as well.
Trend: level 4 is closer than level 3, or both are within 1 %.

    python tests/bench_flow_fluids.py [pipe] [duct] [second] [cap] [library] [only=<part of a name>] [levels=3,4]        (default: all)
"""
import json
import math
import os
import shutil
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "tests")]
import numpy as np  # noqa: E402
from scipy.integrate import quad  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
import bench_flow_mesh as base  # noqa: E402
from bench_flow_mesh import N_LEVEL, claim, foam_slope, judge, limit  # noqa: E402
from flowstudio import case as fcase, fluids, model, pipeline, results  # noqa: E402
from flowstudio.fluids import Fluid, LIBRARY  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "flow_fluids")
BLOOD = LIBRARY["Blood (Carreau, Cho & Kensey 1991)"]
PASTE = LIBRARY["Ketchup-like paste (Herschel-Bulkley)"]


def power(K, n):
    return Fluid("power law", 1000.0, K, "powerLaw", K=K, n=n)


def paste(tau0, K, n):
    return Fluid("paste", 1000.0, 0.0, "HerschelBulkley", K=K, n=n, tau0=tau0)


PIPES = {   # fluid, mean speed m/s, diameter mm: slow enough that the flow is developed after one diameter
    "power law n 0.3": (power(1.0, 0.3), 0.01, 10.0), "power law n 0.5": (power(1.0, 0.5), 0.01, 10.0),
    "power law n 0.8": (power(1.0, 0.8), 0.01, 10.0), "power law n 1.5": (power(0.1, 1.5), 0.01, 10.0),
    "power law n 2": (power(0.02, 2.0), 0.01, 10.0), "Bingham 10 Pa": (paste(10.0, 0.1, 1.0), 0.02, 10.0),
    "Herschel-Bulkley 10 Pa n 0.5": (paste(10.0, 2.0, 0.5), 0.02, 10.0),
    "Herschel-Bulkley 2 Pa n 1.5": (paste(2.0, 0.05, 1.5), 0.02, 10.0), "ketchup-like paste": (PASTE, 0.02, 10.0),
    "blood 1 per s": (BLOOD, 0.00025, 2.0), "blood 10 per s": (BLOOD, 0.0025, 2.0), "blood 100 per s": (BLOOD, 0.025, 2.0),
}


# ------------------------------------------------------------------------------------------------ exact answers
def rate(f, t):
    """Shear rate (1/s) at the shear stress t (Pa)."""
    if t <= 0:
        return 0.0
    if f.model == "powerLaw":
        return (t / f.K) ** (1.0 / f.n)
    if f.model == "HerschelBulkley":
        return max((t - f.tau0) / f.K, 0.0) ** (1.0 / f.n)
    if f.model == "newtonian":
        return t / f.viscosity
    return brentq(lambda g: (f.mu_inf + (f.viscosity - f.mu_inf) * (1 + (f.lam * g) ** 2) ** ((f.n - 1) / 2)) * g - t,
                  0.0, t / f.mu_inf, xtol=1e-14, rtol=1e-13)


def moment(f, tw, k):
    return quad(lambda t: rate(f, t) * t ** k, f.tau0 if f.model == "HerschelBulkley" else 0.0, tw, epsrel=1e-10, limit=400)[0]


def exact(f, U, d):
    """(pressure gradient Pa/m, speed on the axis / mean speed) in a pipe of d mm."""
    app = 8.0 * U / (d * 1e-3)
    lo = f.tau0 * (1 + 1e-9) if f.model == "HerschelBulkley" else 1e-9
    hi = 2 * lo
    while 4 / hi ** 3 * moment(f, hi, 2) < app:
        hi *= 2.0
    tw = brentq(lambda t: 4 / t ** 3 * moment(f, t, 2) - app, max(lo, hi / 4), hi, rtol=1e-11)
    return 4 * tw / (d * 1e-3), d * 0.5e-3 / tw * moment(f, tw, 0) / U


def references():
    """The integral against the closed forms."""
    worst = 0.0
    for name, (f, U, d) in PIPES.items():
        g, D = exact(f, U, d)[0], d * 1e-3
        if f.model == "powerLaw":
            worst = max(worst, abs(4 / D * f.K * ((3 * f.n + 1) / (4 * f.n) * 8 * U / D) ** f.n / g - 1))
        elif f.n == 1.0:
            fr, re, he = 2 * D * g / (f.density * U ** 2), f.density * U * D / f.K, f.density * D ** 2 * f.tau0 / f.K ** 2
            worst = max(worst, abs(64 / re * (1 + he / (6 * re) - 64 / 3 * he ** 4 / (fr ** 3 * re ** 7)) / fr - 1))
        worst_program = abs(4 / D * fluids.wall_shear_stress(f, 8 * U / D) / g - 1)
        if worst_program > 1e-3:
            claim(f"{name}: the program's own formula", False, f"{worst_program:.1e} off")
    claim("the stress integral against the closed forms", worst < 1e-6, f"largest difference {worst:.1e}")


# ------------------------------------------------------------------------------------------------ the program
def solve(name, f, U, geo, length, level):
    """(results, seconds) of one duct along Z; the inlet at z = 0."""
    wd = os.path.join(OUT, name.replace(" ", "_") + f"_{level}")
    shutil.rmtree(wd, ignore_errors=True)
    st = model.Study(name="duct", type="internal", geometry=model.Geometry(**geo), fluid=f.to_dict())
    st.mesh.level = level
    if f.tau0:              # as the window advises after 1000: "raise Maximum iterations and run again"
        st.solve.max_iterations = 5000
    t = pipeline.tessellate(st, wd)
    st.boundaries = [model.Boundary("inlet_velocity", [t.find_face([0, 0, 0])], U, "Inlet"),
                     model.Boundary("outlet_pressure", [t.find_face([0, 0, length])], 0.0, "Outlet")]
    t0 = time.time()
    _pl, res, _job = pipeline.run_blocking(st, wd, tess=t, log=lambda s: None)
    if not res.get("ok"):
        raise RuntimeError("the run failed: " + str(res.get("msg"))[:300])
    r = results.Results(wd, st)
    sec = time.time() - t0
    for d in ("VTK", "native"):                 # (read into memory; tens of megabytes on disk)
        shutil.rmtree(os.path.join(wd, d), ignore_errors=True)
    return r, sec, wd


def axis_speed(r, length):
    c = np.asarray(r.mesh.cell_centers().points)
    k = np.abs(c[:, 2] - 0.7 * length) < 0.12 * length
    return float(np.asarray(r.mesh.cell_data["U"])[k, 2].max())


def compare(kind, name, f, U, geo, length, ref, top, levels):
    err = {}
    for lv in levels:
        n = f"{kind} {name} level {lv}"
        try:
            r, sec, _wd = solve(f"{kind} {name}", f, U, geo, length, lv)
        except Exception as e:  # noqa: BLE001 - counted, the next case still runs
            claim(n, False, f"{type(e).__name__}: {e}"[:300])
            continue
        err[lv] = judge(n, foam_slope(r, 2, 0.45 * length, 0.9 * length), ref, limit(N_LEVEL[lv]),
                        f"Pa/m, {r.n_cells:,} cells, {r.iterations} iterations, {sec:.0f} s {r.unsettled}")
        judge(n + ", speed on the axis", axis_speed(r, length) / U, top, limit(N_LEVEL[lv]), "x the mean speed")
    if len(err) > 1:
        a, b = err[min(err)], err[max(err)]
        claim(f"{kind} {name} trend", abs(b) < abs(a) or max(abs(a), abs(b)) < 0.01, ", ".join(f"level {k}: {e * 100:+.2f} %" for k, e in err.items()))


def pipe(levels, only):
    references()
    for name, (f, U, d) in PIPES.items():
        if only in name:
            g, top = exact(f, U, d)
            compare("pipe", name, f, U, dict(kind="cylinder", dims={"r": d / 2, "h": 3 * d}), 3 * d, g, top, levels)


# ------------------------------------------------------------------------------------------------ square duct
def section(f, U, H, n=32):
    """Own finite elements: (pressure gradient, largest / mean speed) of developed flow in a square duct of side H (m)."""
    import skfem
    from skfem.helpers import dot, grad
    s = 1 - (1 - np.linspace(0, 1, n + 1)) ** 1.6                       # a quarter of it, finer at the walls
    basis = skfem.Basis(skfem.MeshQuad.init_tensor(s * H / 2, s * H / 2), skfem.ElementQuad2(), intorder=6)
    inner = basis.complement_dofs(basis.get_dofs(lambda x: np.isclose(x[0], H / 2) | np.isclose(x[1], H / 2)))
    one = skfem.LinearForm(lambda v, w: v).assemble(basis)

    @skfem.BilinearForm
    def stiff(u, v, w):
        g2 = dot(grad(w["w"]), grad(w["w"]))
        return (f.mu_inf + (f.viscosity - f.mu_inf) * (1 + f.lam ** 2 * g2) ** ((f.n - 1) / 2)) * dot(grad(u), grad(v))
    w, G, flow = np.zeros(basis.N), 0.0, U * H * H / 4
    for _ in range(200):                                                # viscosity of the last flow, until nothing moves
        x = skfem.solve(*skfem.condense(stiff.assemble(basis, w=basis.interpolate(w)), one, I=inner))
        G, last = flow / (one @ x), G
        w = 0.5 * w + 0.5 * x * G if np.any(w) else x * G
        if abs(G / max(last, 1e-300) - 1) < 1e-9:
            break
    return G, float(w.max() / U)


def duct(levels, only):
    H, U, mu0 = 0.01, 0.01, 0.1

    def carreau(cu):
        return Fluid("Carreau", 1000.0, mu0, "BirdCarreau", n=0.402, mu_inf=0.000135 * mu0, lam=cu * H / U)
    for cu, published in ((0.0, base.cornish()), (0.1, 25.53)):
        g = section(carreau(cu), U, H)[0] * H * H / (mu0 * U)
        claim(f"own finite elements, square duct, Cu {cu:g}", abs(g / published - 1) < 5e-3, f"{g:.4f} mu U / H^2, published {published:.4f}")
    for cu in (1.0, 10.0):
        name = f"Carreau Cu {cu:g}"
        if only in name:
            g, top = section(carreau(cu), U, H)
            compare("square duct", name, carreau(cu), U, dict(kind="box", dims={"x": 10.0, "y": 10.0, "z": 30.0}), 30.0, g, top, levels)


# ------------------------------------------------------------------------------------------------ the second solver
def elmer(kind, name, f, U, d, ref, top, level, outlet=0.0):
    """Error of the pressure gradient on Elmer, or None."""
    from solverstudio.modules.cfd import elmer_flow
    n, L = f"Elmer {kind} {name} level {level}", 3 * d
    # the whole part's cell at this level: hydraulic diameter 4 V / A = 6/7 d (ends included) over the cells across
    st, t, wd = base.quarter("round" if kind == "pipe" else "square", d, L, os.path.join(OUT, n.replace(" ", "_")), d * 6 / 7 / N_LEVEL[level], U, f)
    st.boundaries[1].value = outlet
    ok, why = elmer_flow.supported(st)
    if f.model == "HerschelBulkley":
        claim(n + " is refused with the reason", not ok and "yield stress" in why, why)
        return None
    surf = pipeline.surface(st, wd, t)
    try:
        sec = elmer_flow.run(st, fcase.plan(st, surf), os.path.join(wd, "elmer"), surf)
    except Exception as e:  # noqa: BLE001 - counted
        claim(n, False, f"{type(e).__name__}: {e}"[:400])
        return None
    X, V, p = elmer_flow.solution(os.path.join(wd, "elmer"))
    info = json.load(open(os.path.join(wd, "elmer", "elmer.json"), encoding="utf-8"))
    lim = 0.05 if level > 2 else None
    e = judge(n, base.slope(X[:, 2], p, 0.45 * L, 0.9 * L), ref, lim, f"Pa/m, {info['nodes']:,} nodes, {info['steps']} steps, {sec:.0f} s")
    judge(n + ", speed on the axis", float(V[np.abs(X[:, 2] - 0.7 * L) < 0.12 * L, 2].max()) / U, top, lim, "x the mean speed")
    from solverstudio.modules.cfd.su2 import history
    h = history(os.path.join(wd, "elmer"))[0]
    q = f.density * U * (d * 1e-3) ** 2 * (math.pi / 16 if kind == "pipe" else 0.25)
    judge(n + ", what enters", h["Avg_Massflow(bc0)"], q, 0.02, "kg/s")
    judge(n + ", what leaves", -h["Avg_Massflow(bc1)"], h["Avg_Massflow(bc0)"], 0.02, "kg/s")
    if outlet:
        judge(n + ", pressure at the outlet", h["Avg_Press(bc1)"], outlet, 0.02, "Pa")
    shutil.rmtree(os.path.join(wd, "elmer", "mesh"), ignore_errors=True)
    return e


def second(levels, only):
    for name, (f, U, d) in PIPES.items():
        if only in name:
            g, top = exact(f, U, d)
            err = [elmer("pipe", name, f, U, d, g, top, lv, 5.0 if name == "power law n 0.5" else 0.0) for lv in levels]
            falls(f"Elmer pipe {name}", levels, err)
    H, U = 0.01, 0.01
    for cu in (1.0, 10.0):
        name, f = f"Carreau Cu {cu:g}", Fluid("Carreau", 1000.0, 0.1, "BirdCarreau", n=0.402, mu_inf=0.0000135, lam=cu * H / U)
        if only in name:
            g, top = section(f, U, H)
            falls(f"Elmer square duct {name}", levels, [elmer("square duct", name, f, U, 10.0, g, top, lv) for lv in levels])


def falls(name, levels, err):
    if len(err) > 1 and None not in err:
        claim(name + " trend", abs(err[-1]) < abs(err[0]) or max(map(abs, err)) < 0.01, ", ".join(f"level {k}: {e * 100:+.2f} %" for k, e in zip(levels, err)))


# ------------------------------------------------------------------------------------------------ cap and library
def cap():
    was = fluids.CAP_RATE
    try:
        for name in ("power law n 0.3", "Herschel-Bulkley 10 Pa n 0.5", "ketchup-like paste"):
            f, U, d = PIPES[name]
            got, used = {}, {}
            for c in (was, was / 10, was * 10):
                fluids.CAP_RATE = c
                r, _sec, wd = solve(f"cap {c:g} {name}", f, U, dict(kind="cylinder", dims={"r": d / 2, "h": 3 * d}), 3 * d, 3)
                got[c] = foam_slope(r, 2, 0.45 * 3 * d, 0.9 * 3 * d)
                text = open(os.path.join(wd, "case", "esi_case", "constant", "transportProperties"), encoding="utf-8").read()
                used[c] = float(text.split("nuMax" if f.model == "powerLaw" else "nu0")[1].split(";")[0]) * f.density
            claim(f"cap {name}: the solver was given three caps", used[was / 10] > 3 * used[was] > 9 * used[was * 10],
                  ", ".join(f"{v:.4g}" for v in used.values()) + " Pa s")
            for c in (was / 10, was * 10):
                judge(f"cap {name}, at {c * 100:g} % of the shear rate", got[c], got[was], 0.005, f"Pa/m, cap {used[c]:.4g} Pa s")
    finally:
        fluids.CAP_RATE = was


def library():
    from CoolProp.CoolProp import PropsSI
    air = 101325.0
    ref = {"Water (20 °C)": ("Water", 20, 0.01), "Water (40 °C)": ("Water", 40, 0.01), "Water (80 °C)": ("Water", 80, 0.01),
           "Air (20 °C, 1 atm)": ("Air", 20, 0.01), "Seawater (20 °C, 35 g/kg)": ("INCOMP::MITSW[0.035]", 20, 0.01),
           # three measured data sets for this mixture in CoolProp lie 5 % apart (3.69, 3.81 and 3.88 mPa s)
           "Ethylene glycol 50 % in water (20 °C)": ("INCOMP::MEG[0.5]", 20, 0.05)}
    for name, (key, T, lim) in ref.items():
        f = LIBRARY[name]
        judge(f"library {name}, density", f.density, PropsSI("D", "T", 273.15 + T, "P", air, key), lim, "kg/m3")
        judge(f"library {name}, viscosity", f.viscosity, PropsSI("V", "T", 273.15 + T, "P", air, key), lim, "Pa s")
    # "Viscosity of Aqueous Glycerine Solutions in Centipoises", 100 % at 20 C: https://web.cecs.pdx.edu/~gerry/class/EAS361/lab/pdf/
    # glycerinWaterViscosity_Dorsey.pdf (Portland State University; its water column after N. E. Dorsey 1940)
    judge("library Glycerol (20 °C), viscosity", LIBRARY["Glycerol (20 °C)"].viscosity, 1.410, 0.01, "Pa s")
    # Y. Park, O. Aycan, L. Kadem, arXiv:2502.21168 (2025), section on the Carreau model, after Cho and Kensey (1991)
    for what, value in (("viscosity", 0.056), ("mu_inf", 0.00345), ("lam", 3.313), ("n", 0.3568)):
        judge(f"library blood, {what}", getattr(BLOOD, what), value, 1e-6)
    for vg in (32, 46):                         # the number of an ISO grade is its kinematic viscosity at 40 C in mm2/s
        f = LIBRARY[f"Hydraulic oil ISO VG {vg} (40 °C)"]
        judge(f"library ISO VG {vg}, mm2/s", f.viscosity / f.density * 1e6, vg, 0.01)
    # olive oil, honey, petrol, diesel: natural products and blends, no single right value; their notes say so
    for name in ("Olive oil (20 °C)", "Honey (20 °C)", "Gasoline (20 °C)", "Diesel (20 °C)"):
        claim(f"library {name}: the window says that it varies", "aries" in LIBRARY[name].note, LIBRARY[name].note or "(no note)")


def main(args):
    get = lambda k, d: next((a.split("=", 1)[1] for a in args if a.startswith(k + "=")), d)  # noqa: E731
    levels, only = [int(x) for x in get("levels", "3,4").split(",")], get("only", "")
    low = [int(x) for x in get("levels", "2,3").split(",")]
    every = {"library": library, "pipe": lambda: pipe(levels, only), "duct": lambda: duct(levels, only),
             "second": lambda: second(low, only), "cap": cap}
    os.makedirs(OUT, exist_ok=True)
    for name in [a for a in args if a in every] or list(every):
        every[name]()
        with open(os.path.join(OUT, f"rows_{name}.json"), "w", encoding="utf-8") as fh:
            json.dump(base.rows, fh, indent=1)
    print("ALL PASS" if not base.bad else f"{len(base.bad)} FAILED: " + "; ".join(base.bad))
    return 1 if base.bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
