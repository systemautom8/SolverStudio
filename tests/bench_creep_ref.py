"""Creep studies against exact, published and measured answers (written 2026-12-25).

tests/bench_creep.py has one bar and one thick cylinder with one creep law on one mesh, and until 2026-12-25 nothing
checked another exponent, a law with time in it, bending, weight, a fixed face, a long time or the library's own laws.
Every case here goes through the program's own path (mesher, study, solvers.run) on scikit-fem and CalculiX, each judged
by itself against a reference that shares nothing with the program:

[B]  Bailey's stationary creep of a thick tube with closed ends, internal pressure: R. E. Morris, Steady-state creep of
     a thick-walled cylinder ..., NASA TM X-2339, 1971, report p. 5-6, eqs. (1) to (6) (derivation p. 11).
     https://ntrs.nasa.gov/api/citations/19710023323/downloads/19710023323.pdf
[A]  Stationary creep of a beam: L. Anand, MIT 2.002 Mechanics and Materials II, lecture 14b, 2004: section constant
     I_n p. 4, stress p. 5, tip rate A (P / I_n)^n L^(n+2) / (n+2) p. 8.
     https://www.ocw.mit.edu/courses/2-002-mechanics-and-materials-ii-spring-2004/
     01fcf618addaf668da452cb955d67edb_lec14b.pdf
[N]  NAFEMS R0027 test 10(a), plane stress 200 / -200 MPa, strain 3.125e-14 q^5 t^0.5: strain 4.2691 after 1000 h, as
     printed in the public verification manual of a vendor (VM224; cited, not run).
     https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM224.html
[M]  A. Mehmanparast et al., Effects of plastic pre-straining level on the creep deformation, crack initiation and
     growth behaviour of 316H stainless steel, Int. J. Press. Vess. Piping, 2016: laws of rate and life table 3, points
     of fig. 4 and 5b (550 degC). https://strathprints.strath.ac.uk/79314/1/Mehmanparast_etal_IJPVP2016_Effects_
     plastic_pre_straining_level_creep_deformation_crack_initiation_growth.pdf
[V]  B. W. Allen, Creep and Elevated Temperature Mechanical Properties of 5083 and 6061 Aluminum, M.S. thesis, Virginia
     Tech, 2012: law tables 4-2 and 4-3, all tests tables B-3 and B-4, when the bars broke fig. 4-10 to 4-13.
     https://vtechworks.lib.vt.edu/bitstreams/b96b3a87-5286-449f-a4ab-2c2e9e57fefa/download
[F]  B. A. Fields, R. J. Fields, Elevated Temperature Deformation of Structural Steel, NISTIR 88-3899, 1988: law eqs.
     12 to 16 (p. 14-15); creep time starts 2 min after loading (p. 18); tables 6a to 6g, measured and calculated creep
     strains of 42 tests with readings up to 4 h (AS A149, a steel close to A36).
     https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nistir88-3899.pdf
[O]  V. K. Sikka, M. K. Booker, C. R. Brinkman, Use of Ultimate Tensile Strength to Correlate and Estimate Creep and
     Creep-Rupture Behavior of Types 304 and 316 Stainless Steel, ORNL-5285, Oak Ridge National Laboratory, 1977: eq.
     13 (life, 132 tests, standard error 0.29 in log10) and 15 (rate, 102 tests, 0.47) p. 19, single tests of other 316
     heats table A.6 p. 79. https://www.osti.gov/servlets/purl/7087796
[Z]  H. Zhou, A. Mehmanparast, K. Nikbin, Determination of Long-Term Creep Properties for 316H Steel Using Short-Term
     Tests on Pre-strained Material, Experimental Techniques 45 (2021) 549-560: tables 2 and 3, four bars with a weld
     across them, 550 degC. https://doi.org/10.1007/s40799-020-00431-3 (read at strathprints.strath.ac.uk/79267)

Groups (arguments: any of D G U R C B W V K, or single cases of U R C B such as U7; none = all but K)
D  The library's laws against every test of their own source inside the range the program offers: how fast the bars
   crept and when they broke; no solver.
G  What the program refuses before a run, and says under a result; no solver.
U  A bar under a constant pull: 3 exponents, 3 kinds of time dependence, the library's three laws, 100,000 h, a bar made
   of two bodies, and [N]; first, that a part which the fixtures do not hold is refused.
R  A block that cannot widen, pressed on a fixed base: the stress relaxes. Exact: with q the von Mises stress,
   dq/dt = -E A q^n / (2 (1 - nu)), q0 = p (1 - 2 nu) / (1 - nu), so q^(1-n) grows linearly in time; the top sinks by
   L (1 - 2 nu) (3 p - 2 q) / E (creep keeps the volume, so the strain along the block is that of the pressure). Once
   more with time steps four times as coarse (R1t): the error must be larger, or both a tenth of the limit.
C  A thick tube, n = 3, 5, 11.8, two meshes: stress at the bore and outside, and how fast the bore moves, against [B].
B  A slender beam, n = 3, 5, 11.8, two meshes: how fast it sags at the end against [A], and its whole way there
   against the creeping section integrated in time (own one-dimensional solution, checked here against [A]).
W  A bar that hangs from its top under its own weight, two meshes: rho g L^2 / (2 E) + A t (rho g)^n L^(n+1) / (n+1).
V  The beam with one element over its height: how far two solvers can agree on a wrong answer, and whether the window's
   Mesh Convergence Check, which the result points to, tells the truth about a creep study.
K  Why the 4-node draft elements are refused (numbers, no verdict).

Limits, set before the first run (2026-12-25 02:20):
  EXACT 0.1 %  U: the exact strain is uniform and the stress constant, so nothing is approximated in space or time; the
               solvers' stop criteria and CalculiX's 6 printed digits remain. Anything larger is a wrong law or unit.
  STEADY 1 %   C on the finer mesh, W: a third of the 3 % the window accepts between two solvers, so two solvers that
               pass here and agree there are right within it. The finer mesh may not be further off than the coarser one
               (or both are within a tenth of the limit).
  PATH 3 %     R and B: the stress changes in time, so the solvers' own time steps count, and the sagging rate goes with
               the n-th power of the stress. 3 % is what the window accepts between two solvers.
  DATA         no test inside the offered range crept more than 3 times as fast as the law says. Repeated tests in the
               same sources differ by a factor 3 ([M] 256 MPa: 3.0e-6 and 9.0e-6 per hour; [V] 200 degC, 210 MPa: 3.4e-6
               and 5.7e-6 per second), so no law can be closer. The same factor for the time after which the bars broke
               (added 05:00, after reading them). The steel law, stored in MPa and hours, must be [F]'s
               formula in ksi, minutes and percent to 1e-6 (the same formula in other units).
"""
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.core import materials, mesher  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "bench_creep_ref")
EXACT, STEADY, PATH, FACTOR = 1e-3, 1e-2, 3e-2, 3.0
SOLVERS = ("scikit-fem", "CalculiX")
S316, AL6061, S1018 = "AISI 316 Stainless, annealed", "Aluminum 6061-T6", "AISI 1018 Steel, cold drawn"
OK, ONLY = True, set()


def wanted(tag):
    """Is this case asked for? The arguments name groups (U) or single cases (U7); none = all."""
    return not ONLY or tag in ONLY or tag[0] in ONLY


def check(tag, good, text):
    global OK
    OK &= bool(good)
    print(f"{tag:4s} {text}  {'PASS' if good else 'FAIL'}", flush=True)
    return bool(good)


# ---------------------------------------------------------------------------------------------------- the references
def bailey(n, a, b, p, r):
    """[B] eqs. (1), (2), (4): sigma_r, sigma_theta, von Mises stress at radius r of a tube a..b under pressure p."""
    chi, rho = (b / r) ** (2.0 / n), (b / a) ** (2.0 / n)
    return -(chi - 1) / (rho - 1) * p, (1 - (n - 2) / n * chi) / (rho - 1) * p, np.sqrt(3) / n * chi / (rho - 1) * p


def confined(n, A, E, nu, p, t):
    """The von Mises stress of the block that cannot widen (docstring, R), E and p in MPa."""
    q0 = p * (1 - 2 * nu) / (1 - nu)
    return (q0 ** (1 - n) + (n - 1) * E * A * np.asarray(t, float) / (2 * (1 - nu))) ** (1 / (1 - n))


class Section:
    """Curvature over time of a rectangular section that carries a moment from t = 0 (elastic + Norton creep, plane
    sections). In units of s = moment / (width x half height^2) for stress, s / E for strain and 1 / (E A s^(n-1)) for
    time the answer k(T) depends on n only: elastic 1.5, then towards the rate I^-n with I = 2 / (2 + 1 / n) of [A]."""

    def __init__(self, n, T_end, points=200):
        from scipy.integrate import solve_ivp
        x, w = np.polynomial.legendre.leggauss(points)
        y, w = 0.5 * (x + 1), 0.5 * w                               # half the section, 0 to 1
        inertia = 2 * np.sum(w * y * y)

        def rhs(_t, z):
            c = np.abs(z[:-1]) ** n
            kd = 2 * np.sum(w * c * y) / inertia                      # the moment does not change
            return np.append(kd * y - c, kd)
        self.sol = solve_ivp(rhs, (0, T_end), np.append(y / inertia, 1 / inertia), method="LSODA", rtol=1e-9,
                             atol=1e-11, dense_output=True).sol
        self.n, self.T_end = n, T_end
        self.rate = (2 / (2 + 1 / n)) ** -n
        k = self(np.array([0.97, 1.0]) * T_end)
        self.off = (k[1] - k[0]) / (0.03 * T_end) / self.rate - 1        # how steady the end is, against [A]

    def __call__(self, T):
        T = np.asarray(T, float)
        return self.sol(np.ravel(T))[-1].reshape(T.shape)


def sag(sec, n, A, E, F, b, h, L, t):
    """Deflection of the beam under the force F at a distance L from the support, at the times t: the curvature of each
    section times its distance from the support, added up."""
    x, w = np.polynomial.legendre.leggauss(60)
    x, w = 0.5 * L * (x + 1), 0.5 * L * w
    s = F * x / (b * (h / 2) ** 2)
    T = E * A * s[:, None] ** (n - 1) * np.asarray(t, float)[None, :]
    k = sec(np.minimum(T, sec.T_end)) + sec.rate * np.maximum(T - sec.T_end, 0.0)
    return np.sum(w[:, None] * x[:, None] * k * s[:, None] / (E * h / 2), axis=0)


# ------------------------------------------------------------------------------------------------------ the solvers
def metal(name="test metal", E=200.0, nu=0.3, rho=7850.0):
    return materials.Material(name, rho, E, nu, 0, 0, 0).to_dict()


def study(name, A, n, m, hours, mat=None):
    st = model.StructStudy(name=name, type="creep", material=mat or metal())
    st.creep_A, st.creep_n, st.creep_m, st.creep_hours, st.creep_T = A, n, m, hours, 550.0
    st.creep_src = "test constants"
    return st


def from_library(name, metal_name, T, hours):
    """The study a user gets with 'Use the material's published creep law'."""
    mat = materials.get(metal_name).to_dict()
    if not hasattr(materials, "creep_law"):                     # the program of before 2026-12-25 (resume/old.py)
        A, n, m, src = materials.creep_constants(metal_name, T)[:4]
        c = dict(A=A, n=n, m=m, src=src, E=0.0)
    else:
        c = materials.creep_law(metal_name, T)
    st = study(name, float(f"{c['A']:.6g}"), round(c["n"], 4), round(c["m"], 4), hours, mat)
    st.creep_T, st.creep_src, st.creep_E = T, c["src"], c["E"]
    return st


def box(name, dims, size, quad=True):
    os.makedirs(OUT, exist_ok=True)
    geo = {"kind": "box", "path": "", "dims": dict(zip("xyz", dims)), "scale_to_mm": 1.0}
    return mesher.run_mesher(geo, "mesh2" if quad else "mesh", size, 0.3, os.path.join(OUT, name + "_mesh"))


def cad(name, code, *args):
    """A STEP file written by a piece of gmsh code in a process of its own: the geometry of an imported part."""
    import subprocess
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, name + ".step")
    p = subprocess.run([sys.executable, "-c", code, path, *map(str, args)], capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(p.stderr[-800:])
    return {"kind": "file", "path": path, "dims": {}, "scale_to_mm": 1.0, "fragment": True}     # as the window does


def plane(m, axis, at):
    return faces(m, lambda c: abs(c[axis] - at) < 1e-6)


def low(m, axis):
    """The faces at the lowest coordinate along an axis (the program's box lies around x = y = 0)."""
    return plane(m, axis, m.nodes[:, axis].min())


def high(m, axis):
    return plane(m, axis, m.nodes[:, axis].max())


def at_end(m, axis, side):
    """The nodes at the lowest (side -1) or highest (1) coordinate along an axis."""
    x = side * m.nodes[:, axis]
    return x > x.max() - 1e-6


def faces(m, test):
    out = [int(f) for f in m.faces if all(test(c) for c in m.nodes[m.face_tris([f])].mean(axis=1))]
    assert out, "no such face"
    return out


def solve(st, m):
    """Both solvers through solvers.run; a solver that fails is reported and fails the case."""
    out = {}
    for k in SOLVERS:
        t0 = time.time()
        try:
            r = solvers.run(k, st, m, os.path.join(OUT, st.name + "_" + k))
            r.wall = time.time() - t0
            out[k] = r
        except Exception as e:  # noqa: BLE001 - one solver's failure must not hide the other's numbers
            check("", False, f"{st.name}: {k} failed: {str(e)[-400:]}")
    return out


def rel(a, b):
    """Largest difference between two courses, as a share of the largest reference value."""
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))) / np.max(np.abs(b)))


def both(res):
    return len(res) == len(SOLVERS)


# --------------------------------------------------------------------------------------- D  library laws against tests
# [V] tables B-3 and B-4: degC, MPa, minimum rate per second
AL_TESTS = """200 220 1.34E-05 200 220 2.18E-05 200 220 1.39E-05 200 210 4.83E-06 200 210 5.72E-06 200 210 3.37E-06
200 200 1.90E-06 200 200 1.54E-06 200 200 1.83E-06 250 150 8.74E-06 250 150 1.44E-05 250 140 3.19E-06 250 140 5.20E-06
250 130 1.53E-06 250 130 1.98E-06 300 80 3.68E-06 300 80 7.22E-06 300 80 7.25E-06 300 70 2.89E-06 300 70 3.35E-06
300 70 3.68E-06 300 60 1.47E-06 300 60 1.75E-06 300 60 1.42E-06 350 50 1.85E-05 350 50 2.93E-05 350 45 7.32E-06
350 45 9.02E-06 350 40 3.63E-06 350 40 5.29E-06 400 20 3.14E-05 400 20 1.93E-05 400 20 2.56E-05 400 15 8.10E-06
400 15 6.08E-06 400 15 5.70E-06 400 13 5.43E-06 400 13 5.11E-06 400 13 5.39E-06
200 130 1.62E-07 210 130 1.51E-07 220 130 2.23E-07 230 130 6.01E-07 240 130 1.49E-06 250 130 2.38E-06 200 130 1.79E-07
210 130 2.49E-07 220 130 2.85E-07 230 130 5.74E-07 240 130 7.24E-07 250 130 1.62E-06 250 70 2.40E-07 260 70 2.31E-07
270 70 5.35E-07 280 70 5.94E-07 290 70 1.14E-06 300 70 2.92E-06 250 70 2.65E-07 260 70 2.50E-07 270 70 5.14E-07
280 70 4.66E-07 290 70 1.43E-06 300 70 3.08E-06"""
# [M] fig. 5b, as-received material, 550 degC: MPa, minimum rate per hour (read from the figure's own coordinates)
S316_TESTS = """256.5 3.025e-6 256.7 9.013e-6 279.9 6.062e-6 279.9 1.400e-5 289.9 1.203e-5 289.9 1.168e-5 298.9 7.160e-6
299.9 1.039e-5 299.9 4.277e-5 322.7 4.469e-5 334.9 6.548e-5 334.9 7.151e-5 334.9 1.904e-4 335.7 1.262e-4"""
# when the bars broke: [M] Fig. 4 (MPa, hours: the 13 plotted points, read from the drawing itself; a power law through
# them gives the exponent 9.19 where Table 3 prints 9.2); [Z] Tables 2 and 3, bars with a weld across them (MPa, hours)
S316_LIFE = """256.5 3305 256.8 5677 279.8 7842 289.9 4308 289.9 8073 298.9 3646 299.9 1796 299.9 3141 322.9 948
334.9 451 334.9 564 334.9 627 335.6 746"""
S316_WELD = "290 1147 300 585 325 369 345 138"
# [O] table A.6: the tests of 316 (heats HEDL 2990, 55319, 55320) next to 550 degC and between 256 and 336 MPa: degC,
# MPa, hours to the break (0: not broken), slowest rate in % per hour (a poor print, read twice)
S316_OTHER = "538 310 1032 .00205 538 276 2795 .00084 566 331 0 .0105 566 310 2483.5 .0043"
# [V] Fig. 4-10 to 4-13 (degC, MPa, seconds): where the 30 curves reach a strain of 0.1 and go straight up (two end at
# 0.075 and 0.082); the time axis has 9 to 29 s per dot. Their slowest rates are in AL_TESTS
AL_LIFE = """200 220 971 200 220 746 200 220 1058 200 210 2029 200 210 1925 200 210 2809 200 200 4283 200 200 5960
200 200 5020 250 150 1098 250 150 840 250 140 2326 250 140 1589 250 130 4690 250 130 4186 300 80 1147 300 80 1618
300 80 1559 300 70 3985 300 70 3912 300 70 3471 300 60 9735 300 60 9353 300 60 11088 350 50 962 350 50 867
350 45 2104 350 45 2090 350 40 3883 350 40 2957"""
# [F]: degC, ksi, last reading within 4 h (min at temperature), creep strain as calculated there and as measured (%).
# The test at 550 degC and 25 ksi: 2.95 is printed, its total strain of 4.38 less 0.43 at 2 min is 3.95 (counted here)
A36_TESTS = """350 32.1 240 .05 .07 350 40.2 240 .14 .14 350 47.9 240 .30 .34 350 48.0 240 .31 .25 350 52.3 240 .45 .39
350 56.2 240 .61 .69 350 60.1 240 .82 .86 350 61.0 240 .86 .89 400 38.8 240 .53 .37 400 48.6 240 1.52 .89
400 51.7 240 2.02 1.09 400 56.0 60 1.92 1.29 450 21.1 240 .11 .05 450 23.2 240 .18 .13 450 31.9 240 .87 .45
450 41.8 240 3.34 1.87 450 45.1 240 4.87 2.28 450 46.7 120 4.16 2.27 450 48.1 30 2.42 2.25 500 21.0 240 .36 .16
500 23.4 240 .64 .48 500 28.1 240 1.69 1.04 500 31.1 240 2.93 2.05 500 32.2 240 3.47 3.31 500 34.0 120 2.94 3.31
500 37.0 60 2.91 2.88 550 16.1 240 1.49 .81 550 18.5 240 3.26 1.93 550 20.8 240 6.29 3.81 550 23.4 60 3.80 2.76
550 23.4 60 3.80 3.46 550 25.0 60 5.52 3.95 550 26.7 18 2.77 3.30 600 9.7 240 1.24 .51 600 12.0 240 4.39 1.93
600 12.8 240 6.25 4.33 600 16.5 30 3.43 2.54 600 17.6 18 2.87 3.79 650 4.8 240 .22 .13 650 6.4 240 1.32 1.14
650 8.8 120 4.25 4.19 650 11.2 30 3.54 3.35"""


def numbers(text, k):
    return np.array(text.split(), float).reshape(-1, k)


def data():
    def judge(tag, title, ratios, offered):
        r = np.array(ratios)
        lo, hi = float(r.min()), float(r.max())
        a, b = offered
        check(tag, hi <= FACTOR and a <= lo + 5e-3 and hi <= b + 5e-3 * max(b, 1),
              f"{title}: {len(r)} tests inside the offered range crept {lo:.2f} to {hi:.2f} times the law (limit "
              f"{FACTOR:g}); the program says {a:g} to {b:g}")
    ins, out = [], []
    for T, s, rate in numbers(AL_TESTS, 3):
        c = materials.creep_law(AL6061, T)
        lo, hi = c["stress"]
        inside = c["inside"] and lo - 1e-9 <= s <= hi + 1e-9
        (ins if inside else out).append(rate * 3600.0 / (c["A"] * s ** c["n"]))
    judge("D1", "6061 aluminium [V]", ins, materials.creep_law(AL6061, 250.0)["spread"])
    print(f"     outside it (400 degC, or above 200 MPa at 200 degC) {len(out)} tests crept {min(out):.1f} to "
          f"{max(out):.1f} times the law: that is why the program refuses or warns there")
    check("D1b", min(out) > 1.0 and not materials.creep_law(AL6061, 400.0)["inside"], "6061 at 400 degC is not offered")
    c = materials.creep_law(S316, 550.0)
    judge("D2", "316 stainless [M]", [r / (c["A"] * s ** c["n"]) for s, r in numbers(S316_TESTS, 2)], c["spread"])
    # the same law against other heats of 316 in a second source, brought from 538 / 566 to 550 degC with the terms in
    # 1 / T of that source's own equations (17565 for the life, 21120 for the rate)
    rates, lives, eq = [], [], []
    b = c.get("life") or dict(B=float("nan"), v=0.0, spread=(0.0, 0.0))
    for T, s, h, rate in numbers(S316_OTHER, 4):
        d = 1 / 823.15 - 1 / (T + 273.15)
        rates.append(rate / 100 * 10 ** (-21120 * d) / (c["A"] * s ** c["n"]))
        if h:
            lives.append(h * 10 ** (17565 * d) / (b["B"] * s ** -b["v"]))
    judge("D2b", "316, other heats [O]", rates, c["spread"])
    for s in (256.0, 296.0, 336.0):
        lg = np.log10(s)
        eq.append((10 ** (9.6223 + 4.592 * lg + 0.00725 * s - 21120 / 823.15) / 100 / (c["A"] * s ** c["n"]),
                   10 ** (-7.801 - 3.047 * lg - 0.009098 * s + 17565 / 823.15) / (b["B"] * s ** -b["v"])))
    print("     [O]'s equations for 316 over the program's at 256, 296 and 336 MPa: rate " +
          ", ".join(f"{a:.2f}" for a, _ in eq) + "; life " + ", ".join(f"{b_:.2f}" for _, b_ in eq))
    check("D2c", all(10 ** -0.47 < a < 10 ** 0.47 and 10 ** -0.29 < b_ < 10 ** 0.29 for a, b_ in eq),
          "they agree within the standard errors of [O] (a factor 2.95 for the rate, 1.95 for the life)")
    ratio, off = [], []
    for T, ksi, minutes, calc, meas in numbers(A36_TESTS, 5):
        c = materials.creep_law(S1018, T)
        s, k = ksi * 6.894757, c["m"] + 1
        law = 100 * c["A"] * s ** c["n"] / k * ((minutes - 2) / 60.0) ** k
        ratio.append(meas / law)
        off.append(law / calc - 1 if calc > 0.2 else 0.0)                 # printed to 0.01 only
    judge("D3", "structural steel [F]", ratio, materials.creep_law(S1018, 500.0)["spread"])
    print(f"     (the calculated column printed in [F] differs from its own formula by {min(off) * 100:+.1f} to "
          f"{max(off) * 100:+.1f} %: stresses are printed to 0.1 ksi)")
    worst = 0.0
    for T in range(350, 651, 25):                                    # [F] eqs. (12) to (16): strain in %, min, ksi
        A = 10 ** -(6.10 + 0.00573 * T) if T < 500 else 10 ** -(13.25 - 0.00851 * T)
        B, C = -1.1 + 0.0035 * T, 2.1 + 0.0064 * T
        c = materials.creep_law(S1018, T)
        for ksi in (5.0, 20.0, 60.0):
            for minutes in (4.0, 60.0, 240.0):
                k = c["m"] + 1
                mine = 100 * c["A"] * (ksi * 6.894757) ** c["n"] * (minutes / 60) ** k / k
                worst = max(worst, abs(mine / (A * minutes ** B * ksi ** C) - 1))
    check("D3b", worst < 1e-6, "the steel law in MPa and hours is the source's formula in ksi, minutes and percent "
          f"(within {worst:.0e})")

    def broke(tag, title, name, tests, others=()):
        r, shown = [], []
        for T, s, hours in tests:
            c = materials.creep_law(name, T)
            b = c.get("life") or dict(B=float("nan"), v=0.0, spread=(0.0, 0.0), tests=0)
            r.append(hours / (b["B"] * s ** -b["v"]))
            shown.append(c["A"] * s ** c["n"] * hours)
        lo, hi, r = min(r), max(r), [*r, *others]
        more = f", {len(others)} of [O] after " + ", ".join(f"{x:.2f}" for x in others) if others else ""
        check(tag, 1 / FACTOR <= lo and hi <= FACTOR and b["spread"][0] <= min(r) and max(r) <= b["spread"][1]
              and b["tests"] == len(r),
              f"{title}: {len(shown)} bars broke after {lo:.2f} to {hi:.2f} times the program's time (limit "
              f"{FACTOR:g}){more}; it says {b['spread'][0]:g} to {b['spread'][1]:g}. The creep strain a study shows "
              f"at that moment: {min(shown) * 100:.2g} to {max(shown) * 100:.2g} %")
    broke("D4", "316 stainless [M]", S316, [(550.0, s, h) for s, h in numbers(S316_LIFE, 2)], lives)
    broke("D5", "6061 aluminium [V]", AL6061, [(T, s, sec / 3600.0) for T, s, sec in numbers(AL_LIFE, 3)])
    b = materials.creep_law(S316, 550.0).get("life")
    r = [h / (b["B"] * s ** -b["v"]) for s, h in numbers(S316_WELD, 2)] if b else [9.0]
    check("D4b", max(r) < 0.5 and "Welded bars" in b["more"], f"316 with a weld [Z]: {len(r)} bars broke after "
          f"{min(r):.2f} to {max(r):.2f} times the time of the plain ones: the window says that welds break sooner")


# ------------------------------------------------------------------------------------- G  refused before, said after
def guards():
    from types import SimpleNamespace
    from solverstudio.modules.structural import creep

    def ready(st):
        st.loads = [model.Load("force", [1], 100.0, [0, 0, 1])]
        return st
    good = ready(from_library("g", S316, 550.0, 1000.0))
    check("G0", creep.issues(good) == [], f"316 at 550 degC for 1000 h runs {creep.issues(good)}")

    def refused(tag, st, word, what):
        got = " ".join(creep.issues(st))
        ran = "ran"
        try:
            solvers.run("scikit-fem", st, None, os.path.join(OUT, "refused"))
        except ValueError as e:
            ran = str(e)
        except Exception as e:  # noqa: BLE001 - it got past the check
            ran = f"started: {type(e).__name__}"
        check(tag, word in got and word in ran, f"refused: {what} - '{got[:150]}'")
    st = ready(from_library("g", S316, 550.0, 1000.0))
    st.creep_T = 600.0
    refused("G1", st, "550 °C only", "the 316 law at 600 degC (F4)")
    st = ready(from_library("g", S1018, 500.0, 4.0))
    st.creep_hours = 1000.0
    refused("G2", st, "up to 4 hours", "the A36 law for 1000 h (F5)")
    st = ready(from_library("g", AL6061, 350.0, 1.0))
    st.creep_T = 400.0
    refused("G3", st, "200 to 350 °C", "the 6061 law at 400 degC (F19)")
    st = ready(from_library("g", AL6061, 250.0, 1.0))
    st.creep_T = 300.0
    refused("G4", st, "another temperature", "constants of 250 degC at 300 degC (F7)")
    st = ready(from_library("g", S316, 550.0, 1000.0))
    st.material = materials.get(S1018).to_dict()
    refused("G5", st, "another metal", "the law of 316 on 1018 steel (F7)")
    st = ready(study("g", 3.125e-14, 5.0, 0.0, 5.0))
    st.quadratic = False
    refused("G6", st, "10-node", "4-node draft elements (F8)")
    st = ready(study("g", float("nan"), 5.0, 0.0, 5.0))
    refused("G7", st, "Enter the creep law", "A that is not a number (F12)")
    st = ready(study("g", 1e-12, 4.0, 0.0, 5.0, materials.get("Copper C11000, annealed").to_dict()))
    st.creep_T = 1100.0
    refused("G8", st, "melt", "copper at 1100 degC (F17)")
    st = ready(study("g", 1e-12, 4.0, 0.0, 5.0))
    st.creep_E = 210.0
    refused("G9", st, "stiffness", "a hot metal stiffer than the cold one")
    st = ready(study("g", 1e-12, 4.0, 0.0, 5.0))
    st.body_materials = {"1": st.material, "2": materials.get(S316).to_dict()}
    check("G10", not any(k.startswith(("scikit", "Calc")) for k in solvers.available_for(st)) and creep.issues(st),
          f"different metals per body are not solved (F11): {solvers.available_for(st)}")

    def says(st, **res):
        r = SimpleNamespace(disp=np.zeros((1, 3)), **{k: np.array([v]) for k, v in res.items()})
        got = creep.remarks(st, [r])
        return [t for lv, t in got if lv == "stop"], [t for lv, t in got if lv == "note"]
    st = from_library("g", AL6061, 250.0, 3.0)
    stop, note = says(st, ceeq=0.01, vm=100.0, vm0=120.0)
    check("G11", not stop and any("does not say when the part buckles" in t for t in note), "a result inside the law's "
          f"range has no red box and says what the study does not show ({len(note)} notes)")
    al = from_library("g", AL6061, 200.0, 3.0)                # [V]: three bars broke after 1.2, 1.4 and 1.7 hours
    red = says(al, ceeq=0.013, vm=200.0, vm0=200.0)[0]
    calm, note = says(al, ceeq=0.004, vm=140.0, vm0=140.0)
    al.creep_hours = 1.0
    short, told = says(al, ceeq=0.0044, vm=200.0, vm0=200.0)
    check("G17", "can break before the time is over" in " ".join(red) and "1.1 to 1.9 hours" in " ".join(red)
          and not calm and "under 200 MPa broke" in " ".join(note) and "less stress they last longer" in " ".join(note)
          and not short and "broke after 1.1 to 1.9" in " ".join(told),
          "6061 at 200 degC under 200 MPa: red box when held for 3 h, a note when held for 1 h or under 140 MPa")
    others = (from_library("g", S1018, 550.0, 2.0), study("g", 3.125e-14, 5.0, 0.0, 5.0))
    check("G18", all("does not say when the part breaks" in " ".join(says(x, ceeq=0.01, vm=120.0, vm0=120.0)[1])
                     for x in others), "the steel law and a law typed in: 'does not say when the part breaks'")
    if hasattr(creep, "banner"):
        said = [creep.banner(al, s, [SimpleNamespace(disp=np.zeros((1, 3)), ceeq=np.array([0.013]), vm=np.array([q]),
                                                     vm0=np.array([q]))], 0.001, "3 %")
                for s, q in (("verified", 260.0), ("verified", 200.0), ("disagree", 260.0))]
    else:
        said = ["", "", ""]
    check("G19", said[0] and "DO NOT USE YET" in said[0] and "VERIFIED" not in said[0] and said[1:] == [None, None],
          f"with a red box the banner is not a green VERIFIED: '{said[0]}'; without one, or when the solvers disagree, "
          "it keeps its usual words")
    check("G12", "above that" in " ".join(says(st, ceeq=0.01, vm=170.0, vm0=170.0)[0]),
          "stress above the tested one: stop")
    check("G13", "a guess" in " ".join(says(st, ceeq=1e-4, vm=30.0, vm0=30.0)[0]), "stress below the tested one: stop")
    st = from_library("g", S316, 550.0, 1000.0)
    check("G14", "yield" in " ".join(says(st, ceeq=0.01, vm=280.0, vm0=290.0)[0]),
          "316 at 280 MPa yields at 550 degC (177 MPa): stop")
    st = study("g", 3.125e-14, 5.0, 0.0, 5.0)
    check("G15", "tears when" in " ".join(says(st, ceeq=0.12, vm=100.0)[0]) and
          "12 % more" in " ".join(says(st, ceeq=0.04, vm=100.0)[1]),
          "thinning: a note at n x strain 0.2, stop at 0.6")
    # a bar under a constant force, n = 5, small-strain 0.04: ln(1 - 0.2) / -5 = 0.04463, 11.6 % more
    n, e = 5.0, 0.0
    for _ in range(200000):
        e += 0.04 / 200000 * np.exp(n * e)
    mine = creep.thinning(5.0, 0.04) * 0.04
    check("G16", abs(mine / e - 1) < 1e-4, f"the thinning formula against stepping the bar in time: {mine:.6f} and "
          f"{e:.6f}")


# --------------------------------------------------------------------------------------- U  a bar under a constant pull
STACK = r'''
import sys, gmsh
gap = float(sys.argv[2])
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add("stack")
gmsh.model.occ.addBox(0, 0, 0, 10, 10, 8)
gmsh.model.occ.addBox(0, 0, 8 + gap, 10, 10, 12 - gap)
gmsh.model.occ.synchronize(); gmsh.write(sys.argv[1]); gmsh.finalize()
'''


def pulled(tag, st, s, title, m=None):
    """A 10 x 10 x 20 mm bar on symmetry planes under the stress s."""
    m = m or box("bar", (10, 10, 20), 20.0)              # the exact strain is uniform: any mesh holds it
    st.name = tag
    st.fixtures = [model.Fixture("roller", low(m, k)) for k in range(3)]
    st.loads = [model.Load("force", high(m, 2), s * 100.0, [0, 0, 1])]
    if not wanted(tag):
        return
    A, n, k = st.creep_A, st.creep_n, st.creep_m + 1
    E = (st.creep_E or st.material["E"]) * 1000.0
    top = at_end(m, 2, 1)
    res = solve(st, m)
    bad, txt = [], []
    strain = A * s ** n * st.creep_hours ** k / k
    for name, r in res.items():
        t = np.asarray(r.times, float)
        want = 20.0 * (s / E + A * s ** n * t ** k / k)
        got = np.asarray(r.frames)[:, top, 2].mean(axis=1)
        e = [rel(got, want), abs(np.max(r.ceeq) / strain - 1), abs(np.mean(r.vm) / s - 1),
             abs(np.min(r.ceeq) / strain - 1)]
        bad.append(max(e))
        txt.append(f"{name} way {e[0] * 100:.3f} %, strain {np.max(r.ceeq):.6g} ({e[1] * 100:+.3f} %), stress "
                   f"{e[2] * 100:.3f} %, {len(t)} times, {r.wall:.0f} s")
        if abs(t[-1] / st.creep_hours - 1) > 1e-6 or t[0] != 0.0:
            bad.append(9.0)
            txt.append(f"times {t[0]:g} to {t[-1]:g} h")
    check(tag, both(res) and max(bad) <= EXACT, f"{title}: exact strain {strain:.6g}; " + "; ".join(txt)
          + f" (limit {EXACT * 100:g} %)")


def held():
    """A part that the fixtures do not hold is refused (until 2026-12-25 it moved by metres, without a word)."""
    from solverstudio.modules.structural import creep
    m = box("bar", (10, 10, 20), 20.0)
    st = study("U0", 3.125e-14, 5.0, 0.0, 5.0)
    st.loads = [model.Load("force", high(m, 2), 100.0, [0, 0, 1])]
    st.fixtures = [model.Fixture("roller", low(m, 2))]
    try:
        solvers.run("scikit-fem", st, m, os.path.join(OUT, "refused"))
        said = "ran"
    except ValueError as e:
        said = str(e)
    ways = {}
    for kinds in (("fixed",), ("roller", "roller", "roller"), ("fix_x", "fix_y", "fix_z"), ("fix_z", "roller")):
        st.fixtures = [model.Fixture(k, low(m, i)) for i, k in enumerate(kinds)]
        ways[" + ".join(kinds)] = " ".join(creep.loose(st, m))
    two = mesher.run_mesher(cad("apart", STACK, 1.0), "mesh2", 20.0, 0.3, os.path.join(OUT, "apart_mesh"))
    st.fixtures = [model.Fixture("roller", f) for f in (low(two, 0), low(two, 1), low(two, 2))]
    apart = " ".join(creep.loose(st, two))
    check("U0", "slide along X, slide along Y and turn about Z" in said and not ways["fixed"]
          and not ways["roller + roller + roller"] and not ways["fix_x + fix_y + fix_z"]
          and "slide along X and turn about Y" in ways["fix_z + roller"] and "slide along Z" in apart and "'" in apart,
          f"a bar on one roller is refused: '{said}'; two parts with a gap: '{apart}'")
    print(f"     {ways}")


def uniform():
    if wanted("U0"):
        held()
    pulled("U1", study("", 0.01 / 60.0 ** 3, 3.0, 0.0, 1.0), 60.0, "n 3, steady")
    pulled("U2", study("", 3.125e-14, 5.0, 0.0, 5.0), 200.0, "n 5, steady (NAFEMS R0027 constants)")
    pulled("U3", from_library("", S316, 550.0, 1000.0), 300.0, "library law of 316, n 11.8, A 1.6e-34 (F1)")
    pulled("U4", study("", 3.125e-14 * 0.5, 5.0, -0.5, 1000.0), 80.0, "n 5, rate falls as t^-0.5 (F2)")
    pulled("U5", study("", 3.125e-14, 5.0, 1.0, 10.0), 100.0, "n 5, rate grows as t (F2)")
    pulled("U6", from_library("", S1018, 500.0, 4.0), 200.0, "library law of A36 steel, 500 degC (F2)")
    pulled("U7", from_library("", AL6061, 250.0, 3.0), 100.0, "library law of 6061, 250 degC")
    pulled("U8", study("", 0.01 / 1e5 / 30.0 ** 5, 5.0, 0.0, 1e5), 30.0, "100,000 h at 30 MPa")
    if wanted("U9"):
        published()
    if wanted("U10"):
        two = mesher.run_mesher(cad("stack", STACK, 0.0), "mesh2", 20.0, 0.3, os.path.join(OUT, "stack_mesh"))
        pulled("U10", study("", 3.125e-14, 5.0, 0.0, 5.0), 200.0,
               f"the bar of U2 made of {len(two.bodies)} touching bodies", two)


def published():
    """[N] test 10(a): one pull, one push, in strain terms 3.125e-14 q^5 t^0.5."""
    m = box("cube", (10, 10, 10), 10.0)
    st = study("U9", 3.125e-14 * 0.5, 5.0, -0.5, 1000.0)
    st.fixtures = [model.Fixture("roller", low(m, k)) for k in range(3)]
    st.loads = [model.Load("force", high(m, 0), 200.0 * 100.0, [1, 0, 0]),
                model.Load("force", high(m, 1), 200.0 * 100.0, [0, -1, 0])]
    res = solve(st, m)
    x1 = at_end(m, 0, 1)
    el = 200.0 / 200e3 * 1.3
    got = {k: float(np.mean(r.disp[x1, 0])) / 10.0 - el for k, r in res.items()}
    check("U9", both(res) and all(abs(v / 4.2691 - 1) <= EXACT for v in got.values()),
          "NAFEMS R0027 10(a), creep strain in x after 1000 h, published 4.2691: " + ", ".join(
              f"{k} {v:.5g} ({(v / 4.2691 - 1) * 100:+.3f} %)" for k, v in got.items())
          + f" (limit {EXACT * 100:g} %)")


# --------------------------------------------------------------------------------- R  relaxation on a fixed base
def relaxing():
    m = box("block", (10, 10, 20), 20.0)                 # the stress is uniform here too
    p, E, nu = 300.0, 200e3, 0.3
    for tag, n in (("R1", 5.0), ("R2", 3.0), ("R3", 11.8)):
        if not wanted(tag):
            continue
        A, hours = 3.125e-14 * 170.0 ** (5.0 - n), 3.0
        st = study(tag, A, n, 0.0, hours)
        st.fixtures = [model.Fixture("fixed", low(m, 2))]
        st.fixtures += [model.Fixture("roller", side(m, k)) for k in (0, 1) for side in (low, high)]
        st.loads = [model.Load("pressure", high(m, 2), p)]
        q_end, q0 = float(confined(n, A, E, nu, p, hours)), p * (1 - 2 * nu) / (1 - nu)
        top = at_end(m, 2, 1)

        def errors(r):
            """Way of the top over the time, stress and creep strain at the end, stress at the start."""
            t = np.asarray(r.times, float)
            want = -20.0 * (1 - 2 * nu) * (3 * p - 2 * confined(n, A, E, nu, p, t)) / E
            return [rel(np.asarray(r.frames)[:, top, 2].mean(axis=1), want), np.mean(r.vm) / q_end - 1,
                    np.mean(r.ceeq) / (2 * (1 - nu) * (q0 - q_end) / E) - 1,
                    np.mean(getattr(r, "vm0", None) if getattr(r, "vm0", None) is not None else np.nan) / q0 - 1]
        res = solve(st, m)
        ok, txt, fine = [], [], {}
        for k, r in res.items():
            e = fine[k] = errors(r)
            ok.append(max(abs(x) for x in e[:3]) <= PATH and abs(e[3]) <= EXACT)
            txt.append(f"{k} way {e[0] * 100:.2f} %, stress {np.mean(r.vm):.4g} ({e[1] * 100:+.2f} %), strain "
                       f"{e[2] * 100:+.2f} %, at the start {e[3] * 100:+.3f} %, {r.wall:.0f} s")
        check(tag, both(res) and all(ok), f"n {n:g}, the stress falls from {q0:.4g} to {q_end:.4g} MPa: "
              + "; ".join(txt) + f" (limit {PATH * 100:g} %, start {EXACT * 100:g} %)")
        if tag != "R1":
            continue
        os.environ["SOLVERSTUDIO_CREEP_STEP"] = "4"                    # creep.step_factor
        try:
            st.name = "R1t"
            rough = {k: errors(r) for k, r in solve(st, m).items()}
        finally:
            os.environ.pop("SOLVERSTUDIO_CREEP_STEP")
        worst = {k: (max(abs(x) for x in rough[k][:3]), max(abs(x) for x in fine[k][:3])) for k in rough if k in fine}
        check("R1t", len(worst) == 2 and all(b < a or max(a, b) < PATH / 10 for a, b in worst.values()),
              "largest error with time steps four times as coarse, and as the program takes them: " + ", ".join(
                  f"{k} {a * 100:.2f} % and {b * 100:.2f} %" for k, (a, b) in worst.items()))


# ----------------------------------------------------------------------------------------------- C  thick tube
RING = r'''
import sys, math, gmsh
out, h = sys.argv[1], float(sys.argv[2])
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add("ring")
occ = gmsh.model.occ
o = occ.addCylinder(0, 0, 0, 0, 0, h, 200, angle=math.pi / 2)
i = occ.addCylinder(0, 0, -1, 0, 0, h + 2, 100, angle=math.pi / 2)
occ.cut([(3, o)], [(3, i)])
occ.synchronize(); gmsh.write(out); gmsh.finalize()
'''


def ring_study(name, n, p=200.0, a=100.0, b=200.0, strain=0.06, hours=1.0):
    """Closed ends and no axial strain; A so that the bore creeps `strain` in the time."""
    q = bailey(n, a, b, p, a)[2]
    return study(name, strain / hours / q ** n, n, 0.0, hours)


def sector(size, height, quad=True):
    """A 90 degree sector of the tube a 100, b 200 mm, `height` mm long."""
    return mesher.run_mesher(cad("ring", RING, height), "mesh2" if quad else "mesh", size, 0.3,
                             os.path.join(OUT, f"ring_{size:g}_{int(quad)}"))


def load_ring(st, m, height, p=200.0):
    st.fixtures = [model.Fixture("roller", plane(m, k, a)) for k, a in ((0, 0.0), (1, 0.0), (2, 0.0), (2, height))]
    st.loads = [model.Load("pressure", faces(m, lambda c: abs(np.hypot(c[0], c[1]) - 100.0) < 0.6), p)]


def ring_numbers(st, m, r, n):
    """Share by which the bore stress, the outside stress and the speed of the bore are off [B]."""
    rr = np.hypot(m.nodes[:, 0], m.nodes[:, 1])
    bore, rim = np.abs(rr - 100.0) < 1e-3, np.abs(rr - 200.0) < 1e-3
    q = [bailey(n, 100.0, 200.0, 200.0, x)[2] for x in (100.0, 200.0)]
    t, fr = np.asarray(r.times, float), np.asarray(r.frames)
    i = int(np.argmin(np.abs(t - 0.8 * t[-1])))
    ur = np.einsum("tnk,nk->tn", fr[[i, -1]][:, bore, :2], m.nodes[bore][:, :2] / rr[bore, None]).mean(axis=1)
    speed = 100.0 * np.sqrt(3) / 2 * st.creep_A * q[0] ** n                    # [B] eqs. (5), (6)
    return [float(np.mean(r.vm[bore])) / q[0] - 1, float(np.mean(r.vm[rim])) / q[1] - 1,
            (ur[1] - ur[0]) / (t[-1] - t[i]) / speed - 1]


def ring(sizes=(20.0, 12.0)):
    height = 10.0
    for tag, n in (("C1", 3.0), ("C2", 5.0), ("C3", 11.8)):
        if not wanted(tag):
            continue
        err = {k: [] for k in SOLVERS}
        for size in sizes:
            m = sector(size, height)
            st = ring_study(f"{tag}_{size:g}", n)
            load_ring(st, m, height)
            res = solve(st, m)
            for k, r in res.items():
                e = ring_numbers(st, m, r, n)
                err[k].append(e)
                print(f"     {tag} n {n:g}, {size:g} mm ({len(m.tets)} elements), {k}: bore {np.max(r.vm):.5g} MPa "
                      f"max, off {e[0] * 100:+.2f} %, outside {e[1] * 100:+.2f} %, speed of the bore "
                      f"{e[2] * 100:+.2f} %, {r.wall:.0f} s", flush=True)
        q = [bailey(n, 100, 200, 200, x)[2] for x in (100, 200)]
        settled(tag, err, len(sizes), STEADY, f"thick tube, n {n:g}, bore {q[0]:.5g} MPa, outside {q[1]:.5g} MPa [B]")


def settled(tag, err, meshes, limit, title):
    """Every solver within the limit on the finest mesh, and not further off there than on the coarsest. An error that changes
    its sign can start next to zero by chance (B3, CalculiX: +0.38 %, then -0.50 %): with three meshes it also settles when the
    last step changes it less than the one before."""
    full = all(len(v) == meshes for v in err.values())
    worst = {k: [max(abs(x) for x in e) for e in v] for k, v in err.items() if v}
    ok = full and all(v[-1] <= limit for v in worst.values())
    trend = full and all(abs(a) <= max(abs(b), limit / 10) or meshes > 2 and abs(a - m) < abs(m - b)
                         for v in err.values() for a, m, b in zip(v[-1], v[-2], v[0]))
    check(tag, ok and trend, f"{title}: largest error on the finest mesh " + ", ".join(
        f"{k} {v[-1] * 100:.2f} % (coarsest {v[0] * 100:.2f} %)" for k, v in worst.items())
        + f" (limit {limit * 100:g} %{'' if trend else ', NOT converging'})")


# ----------------------------------------------------------------------------------------------- B  beam
BEAM = dict(L=80.0, h=4.0, b=2.0, F=10.0)


def beam_case(tag, n, size, sec, name=None):
    """Half of a beam on two supports, the force in the middle: the planes at the lowest x and y are planes of symmetry,
    the end at the highest x rests on its support."""
    L, h, b, F = (BEAM[k] for k in "LhbF")
    m = box(f"beam_{size:g}", (L, b, h), size)
    E = 200e3
    elastic = F * L ** 3 / (3 * E * b * h ** 3 / 12)
    # the time in which the steady sag of [A] is 10 times the elastic one: rate = A (F / I_n)^n L^(n+2) / (n+2)
    I_n = 2 * b * (h / 2) ** (2 + 1 / n) / (2 + 1 / n)
    hours = 10.0
    A = 10 * elastic / hours / ((F / I_n) ** n * L ** (n + 2) / (n + 2))
    st = study(name or f"{tag}_{size:g}", A, n, 0.0, hours)
    st.fixtures = [model.Fixture("roller", low(m, 0)), model.Fixture("roller", low(m, 1)),
                   model.Fixture("fix_z", high(m, 0))]
    st.loads = [model.Load("force", low(m, 0), F, [0, 0, -1])]
    return st, m, A, E, elastic, 10 * elastic / hours


def beam(sizes=(2.0, 1.33, 1.0)):
    L, h, b, F = (BEAM[k] for k in "LhbF")
    for tag, n in (("B1", 3.0), ("B2", 5.0), ("B3", 11.8)):
        if not wanted(tag):
            continue
        sec = Section(n, 40.0 / (2 / (2 + 1 / n)) ** -n)
        check(tag + "0", abs(sec.off) < 1e-3 and abs(sec(0.0) - 1.5) < 1e-6, "the reference's own check: its section "
              f"turns at the rate of [A] within {abs(sec.off) * 100:.3f} %")
        err = {k: [] for k in SOLVERS}
        for size in sizes:
            st, m, A, E, elastic, rate = beam_case(tag, n, size, sec)
            mid = at_end(m, 0, -1)
            end = float(sag(sec, n, A, E, F, b, h, L, [st.creep_hours])[0])
            for k, r in solve(st, m).items():
                t, u = np.asarray(r.times, float), -np.asarray(r.frames)[:, mid, 2].mean(axis=1)
                i = int(np.argmin(np.abs(t - 0.8 * t[-1])))
                e = [(u[-1] - u[i]) / (t[-1] - t[i]) / rate - 1, rel(u, sag(sec, n, A, E, F, b, h, L, t)),
                     u[0] / elastic - 1]
                err[k].append(e)
                print(f"     {tag} n {n:g}, {size:g} mm ({len(m.tets)} elements), {k}: speed at the end "
                      f"{e[0] * 100:+.2f} %, whole way {e[1] * 100:.2f} %, elastic start {e[2] * 100:+.2f} %, "
                      f"{r.wall:.0f} s", flush=True)
        settled(tag, err, len(sizes), PATH, f"beam, n {n:g}: sagging speed {rate:.4g} mm/h [A], {end:.4g} mm after "
                f"{st.creep_hours:g} h")


# ----------------------------------------------------------------------------------------------- W  own weight
def weight(sizes=(20.0, 5.0)):
    """A bar of a soft heavy metal; its stress is below 0.012 MPa everywhere: the unit of stress is put to the test."""
    L, side, rho, E, n, hours = 100.0, 5.0, 11340.0, 16.0, 3.0, 1000.0
    g = rho * 1e-12 * 9.81e3                                                # N/mm3
    A = 0.02 / hours / (g * L) ** n
    want = g * L ** 2 / (2 * E * 1e3) + A * hours * g ** n * L ** (n + 1) / (n + 1)
    err = {k: [] for k in SOLVERS}
    for size in sizes:
        m = box(f"hang_{size:g}", (side, side, L), size)
        st = study(f"W1_{size:g}", A, n, 0.0, hours, metal("lead-like", E, 0.42, rho))
        st.fixtures = [model.Fixture("roller", f) for f in (low(m, 0), low(m, 1), high(m, 2))]
        st.loads = [model.Load("gravity", [], 9.81, [0, 0, -1])]
        foot = at_end(m, 2, -1)
        for k, r in solve(st, m).items():
            v = -float(np.mean(r.disp[foot, 2]))
            err[k].append([v / want - 1])
            print(f"     W1 {size:g} mm ({len(m.tets)} elements), {k}: the lower end sinks {v:.5g} mm "
                  f"({(v / want - 1) * 100:+.2f} %), {r.wall:.0f} s", flush=True)
    settled("W1", err, len(sizes), STEADY, f"bar hanging under its own weight for 1000 h, exact {want:.5g} mm")


# ----------------------------------------------------------------------------------------------- K  why refused
def known():
    """The 4-node elements are refused, so the adapters are called directly here."""
    from solverstudio.modules.structural.common import run_child
    n, height = 5.0, 10.0
    q = bailey(n, 100, 200, 200, 100)[2]
    for size in (20.0, 12.0):
        m = sector(size, height, quad=False)
        st = ring_study(f"K1_{size:g}", n)
        st.quadratic = False
        load_ring(st, m, height)
        for k in SOLVERS:
            t0 = time.time()
            r = run_child(solvers.ADAPTERS[k][0], st, m.path, os.path.join(OUT, st.name + "_" + k))
            e = ring_numbers(st, m, r, n)
            print(f"K1   4-node draft mesh, {size:g} mm, {k}: bore {e[0] * 100:+.1f} %, outside {e[1] * 100:+.1f} %, "
                  f"speed of the bore {e[2] * 100:+.1f} %, largest stress anywhere {np.max(r.vm):.4g} MPa "
                  f"(exact {q:.4g}), {time.time() - t0:.0f} s", flush=True)


# ----------------------------------------------------------------------------------------------- V  the verdict
def verdict():
    from solverstudio.modules.structural import convergence
    n, L, b, h = 5.0, BEAM["L"], BEAM["b"], BEAM["h"]
    sec = Section(n, 40.0 / (2 / (2 + 1 / n)) ** -n)
    st, m, A, E, _elastic, _rate = beam_case("V1", n, 4.0, sec)
    res = solve(st, m)
    mid = at_end(m, 0, -1)
    want = float(sag(sec, n, A, E, *(BEAM[k] for k in "FbhL"), [st.creep_hours])[0])
    got = {k: -float(np.mean(r.disp[mid, 2])) for k, r in res.items()}
    status, _n, _rows, worst = solvers.verdict(st, list(res.values()))
    print(f"     beam with one element over its height ({len(m.tets)} elements): exact {want:.4g} mm; " + ", ".join(
        f"{k} {v:.4g} ({(v / want - 1) * 100:+.1f} %)" for k, v in got.items())
        + f"; the program says '{status}' ({worst * 100:.2g} % apart)", flush=True)
    geo = {"kind": "box", "path": "", "dims": dict(x=L, y=b, z=h), "scale_to_mm": 1.0}
    out = convergence.check(st, geo, os.path.join(OUT, "V1_meshes"), 4.0, solver="scikit-fem")
    told, text = convergence.summary(out)
    way = next(v for k, v, _r in out["rows"] if "displacement" in k)
    off = way[-1] / want - 1
    check("V1", told != "converged" or abs(off) <= PATH, "the mesh check of the window: " + " -> ".join(
        f"{v:.4g}" for v in way) + f" mm on {', '.join(map(str, out['cells']))} elements, the last {off * 100:+.1f} % "
        f"off; it says '{text}' (it may say 'converged' only within {PATH * 100:g} % of the exact answer), "
        f"{out['seconds']:.0f} s")


GROUPS = {"D": data, "G": guards, "U": uniform, "R": relaxing, "C": ring, "B": beam, "W": weight, "V": verdict,
          "K": known}


def main(args):
    t0 = time.time()
    ONLY.update(a.upper() for a in args)
    for g in dict.fromkeys(a[0].upper() for a in args) or [g for g in GROUPS if g != "K"]:
        t1 = time.time()
        try:
            GROUPS[g]()
        except Exception as e:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            check(g, False, f"group stopped: {type(e).__name__}: {e}")
        print(f"     group {g}: {time.time() - t1:.0f} s", flush=True)
    print(f"{'ALL PASS' if OK else 'SOME FAIL'} ({time.time() - t0:.0f} s)")
    return 0 if OK else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
