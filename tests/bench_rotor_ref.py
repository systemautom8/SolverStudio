"""Rotor dynamics against published tables, against the exact solution of a rotor with a disk AND a shaft that has mass,
and against 3-D elasticity (2026-12-25). S1-S4, S6 and S10 run the study as the window does (domains.run: ROSS in its
child process and the own finite elements); every solver is judged on its own.

Why: until 2026-12-25 both solvers left out shear, the shaft's rotary inertia and its gyroscopic effect and took every
disk as thin. They agreed with each other, so the study said VERIFIED for critical speeds that were too high. A critical
speed above the user's highest speed was not mentioned at all, and ROSS's axial and torsional modes were counted as
backward whirl.

Sources (opened 2026-12-25, the numbers read from the pages):
  [LJ] U. Lee, I. Jang, "Spectral element model for the vibration of a spinning Timoshenko shaft", J. Mechanics of
       Materials and Structures 7(2), 2012, 145-164, https://msp.org/jomms/2012/7-2/jomms-v7-n2-p03-s.pdf
       Pinned shaft 2 m x 40 mm, E 207 GPa, G 77.6 GPa, 7700 kg/m3, shear coefficient 0.9. Table 1 (p. 153, at rest,
       with the exact values of Blevins 1979), Table 2 (p. 154, 3600 rpm, with the exact values of Zu and Han 1992),
       Table 3 (p. 155, critical speeds, with those of Eshleman and Eubanks 1969), Tables 4-6 (pp. 157-158, on
       bearings). The n-th mode of the 2 m shaft is the first mode of a shaft of 2/n m, so modes 5, 10, 15 and 20 are
       published values for shafts of 10, 5, 3.3 and 2.5 diameters.
       Table 3 is used up to 10 diameters only: its formula (47) drops the product of shear and rotary inertia. For the
       20th mode it gives 7454 / 6462 Hz where the exact solution of the paper's own equations is 7381 / 6580 Hz; for
       the 15th mode the paper's finite elements (4341 / 4007 Hz) go past its "exact" 4350 / 3971 towards 4334 / 4002.
  [F]  M. I. Friswell, J. E. T. Penny, S. D. Garvey, A. W. Lees, Dynamics of Rotating Machines, Cambridge University
       Press, 2010, example 5.9.9 (p. 218), an overhung rotor. The book itself was not opened: the values are those
       that ROSS's developers quote from it and compare with (rotor_example2),
       https://github.com/petrobras/ross/blob/main/ross/tests/test_examples.py
       https://ross.readthedocs.io/en/latest/validation.html
  [NM] H. D. Nelson, J. M. McVaugh, "The dynamics of rotor-bearing systems using finite elements", ASME J. Engineering
       for Industry 98, 1976, 593-600, as printed in the Ansys verification manual, case VM247 (published numbers only,
       nothing was run): https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM247.html
       Shaft of 18 sections from its input listing (Hlp_V_VM247TXT.html). The paper itself was not opened.
  [S]  A. Steinboeck, A. Kugi, H. A. Mang, "Energy-consistent shear coefficients for beams with circular cross
       sections and radially inhomogeneous materials", Int. J. Solids and Structures 50, 2013, 1859-1868 (post-print),
       https://www.acin.tuwien.ac.at/file/publications/cds/pre_post_print/steinboeck13b.pdf
       p. 2: of the coefficients in use Timoshenko's (1922) is the one that measurements (Kaneko 1975) and exact
       frequencies (Hutchinson 1981) found the most accurate. For a round section it is 6 (1 + nu)^2 / (7 + 12 nu +
       4 nu^2); S8 derives that value again from 3-D elasticity.

Parts and limits (set before the first run):
  S1 pinned shafts of 50, 10, 5, 3.3 and 2.5 diameters at rest and at 3600 rpm [LJ, Tables 1 and 2]: 0.1 % (the four
     printed digits 0.03 %, the rest is left for the elements). The program works the shear coefficient out itself, the
     paper takes 0.9: the study gets the Poisson's ratio (0.401) with which its shear stiffness is the paper's - in a
     beam Poisson's ratio does nothing else. The distance between forward and backward whirl: within the two roundings
     (one unit of the last digit).
  S2 critical speeds, forward and backward: [LJ, Table 3] down to 10 diameters 0.1 % (four digits 0.03 %, the dropped
     product 0.02 %); thicker shafts against the closed form of the same equations, 0.1 % (only the elements' error is
     left; a tenth of what the verdict allows).
  S3 the shaft on bearings of 1 and 100 kN/mm [LJ, Tables 4-6]: 0.1 % (four digits). The paper's bearings are damped,
     case A 400 Ns/m, case C 800 Ns/m, the study's are not. On the soft bearings that is worth 0.3 % in the second
     frequency (the first run on 2026-12-25 failed on it). The shift grows with the square of the damping, so the
     undamped value is (4 A - C) / 3, good to 0.04 % with the printed digits. That this is the reason is shown with the
     paper's own dampers in the own matrices: cases A and C within 0.03 %.
  S4 overhung rotor with a disk 70 mm thick [F]: six frequencies at rest and at 4000 rpm, 0.1 % (four to five digits;
     the book's six elements).
  S5 stepped rotor with bores, two bearings and a disk between them [NM]: whirl at the running speed and at four times
     it; 0.5 % for the first five, 1 % for the sixth. The 1976 values are finite-element values themselves: two
     commercial programs' published results lie 0.2 % and 0.9 % from them. (The window offers plain shafts only; this
     part uses the same matrices and the same ROSS rotor with the sections as arrays.)
  S6 twelve random rotors that the window accepts (seeded; steel to magnesium, 2 to 60 diameters, disk in the middle or
     overhung, 0.1 to 20 times the shaft's mass, bearings rigid or elastic): frequencies at rest, critical speeds,
     whirl at 0.8 and 2 times the first critical speed, against the exact solution of the continuous shaft (transfer
     matrices, below), 0.1 % (a tenth of what the verdict allows for a critical speed).
  S7 the same for one overhung rotor with 4, 8, 16 and 32 elements: with 4, the fewest the window allows, 0.5 % (what
     the verdict allows between the solvers); then the error falls, down to 1e-6: the own elements at least 8 times per
     doubling, ROSS's at least 3.5 times. ROSS's element has one constant shear force, so its share of the shear is only of
     second order: 4 times. (Until 2026-12-28 this asked 8 times of ROSS too, taking it for 16. That holds without shear:
     the second critical speed then changes by 0.0266, 0.00032 and 0.00002 % per doubling; with shear the error is 0.0617,
     0.00435, 0.00103 and 0.00025 %.)
  S8 how thick a shaft may be: a round bar in 3-D elasticity whose ends are held sideways but free lengthwise (the exact
     counterpart of the pinned beam), at 2, 2.5, 3, 5 and 10 diameters: first and second frequency within 0.2 % (the
     closed form of the beam with this shear coefficient is up to 0.13 % off). The shear coefficient itself: the one
     with which a beam of ten diameters has the frequency of the 3-D bar, 0.1 %. Until 2026-12-25 the limit was 1 % and
     the coefficient Cowper's: five of these thirty frequencies failed, by up to 1.8 % (Poisson 0.45, 2 diameters). The
     window refuses bearings less than two diameters apart.
  S9 what the panel says about bearings that are softer in one direction: the first two critical speeds of such a rotor
     lie between the backward one of the softer and the forward one of the stiffer run. Forty random rotors with the own
     matrices, two with ROSS (kxx unlike kyy). It must hold always (limit 1e-6): with a = cos, b = sin part the critical
     speeds are the eigenvalues of [M -G; -G M] against [Ky 0; 0 Kz], and Courant-Fischer gives the bounds.
  S10 the window: refusals, the thickness used and drawn, and the sentence about a critical speed inside, just above and
     far above the highest speed.

  python tests/bench_rotor_ref.py [S1,S4,...]
"""
import math
import os
import sys
import time
import warnings

os.environ.setdefault("OMP_NUM_THREADS", "1")            # small matrices: more threads only get in each other's way
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("SOLVERSTUDIO_SETTINGS", "SolverStudioTest")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
warnings.filterwarnings("ignore")

import numpy as np  # noqa: E402

from solverstudio.modules.systems import domains as D  # noqa: E402
from solverstudio.modules.systems import rotor as R  # noqa: E402

PI2 = 2 * math.pi
RPM = PI2 / 60.0
bad = []


def line(tag, what, val, ref, limit, unit="Hz", absolute=False):
    """One printed comparison; a missing value fails."""
    if val is None or not np.isfinite(val):
        good, txt = False, "no value"
    else:
        err = abs(val - ref) if absolute else abs(val / ref - 1.0)
        good = err <= limit
        txt = f"{val:.6g} {unit} (reference {ref:.6g}, " + \
            (f"{val - ref:+.2g})" if absolute else f"{100 * (val / ref - 1):+.4f} %)")
    if not good:
        bad.append(f"{tag} {what}")
    print(f"   {tag} {what}: {txt} {'ok' if good else 'FAIL'}", flush=True)
    return good


def study(**kw):
    """The study as the window runs it: {solver name: result}, verdict."""
    p = D.defaults("rotor")
    p.update(kw)
    st, res, _rows = D.run("rotor", p)
    for r in res:
        if "error" in r:
            bad.append(f"{r['name']}: {r['error'][:200]}")
            print("   ERROR", r["name"], r["error"][:300], flush=True)
    return st, {("ROSS" if "ROSS" in r["name"] else "own FE"): r for r in res if "error" not in r}


def at_top(r, k, n):
    """The n lowest lines ('forward_hz' / 'backward_hz') at the highest speed of the sweep."""
    v = np.asarray(r["_campbell"][k], float)[-1]
    return [float(x) for x in v[np.isfinite(v)][:n]]


def verdict(tag, st):
    if st != "verified":
        bad.append(f"{tag} verdict {st}")
    print(f"   {tag} verdict: {st} {'ok' if st == 'verified' else 'FAIL'}", flush=True)


# ------------------------------------------------------------------ reference 1: closed form of a pinned shaft
def shear(E, nu):
    """Shear coefficient times shear modulus of a round section [S]."""
    return 6 * (1 + nu) ** 2 / (7 + 12 * nu + 4 * nu * nu) * E / 2 / (1 + nu)


def pinned(E, kG, rho, d, L, n, W=0.0):
    """(forward, backward) whirl in rad/s of mode n at the spin W; W = "critical": where the whirl equals the spin.
    u = U sin kx, rotation = R cos kx in the equations of [LJ] (12), S = kG A:
    (S k2 - rho A w2)(EI k2 + S - rho I w2 + 2 rho I W w) = S2 k2."""
    A, I = math.pi * d * d / 4, math.pi * d ** 4 / 64
    EI, S, mA, mI = E * I, kG * A, rho * A, rho * I
    k = n * math.pi / L
    s = k * k * math.sqrt(EI / mA)
    out = []
    for sign in (1, -1):
        if W == "critical":                              # a quadratic in w2
            c = mI if sign > 0 else -3 * mI
            q = [-mA * s * s * c * s * s, S * k * k * c * s * s - mA * s * s * (EI * k * k + S), S * k ** 4 * EI]
            out.append(s * math.sqrt(min(x.real for x in np.roots(q) if x.real > 0)))
        else:
            q = np.polymul([-mA * s * s, 0, S * k * k], [-mI * s * s, sign * 2 * mI * W * s, EI * k * k + S])
            q[-1] -= S * S * k * k
            out.append(s * min(x.real for x in np.roots(q) if x.real > 0))
    return tuple(out)


# ------------------------------------------------------------------ reference 2: the continuous shaft with a disk
def dets(ly, w, W):
    """The determinant whose zeros are the whirl frequencies of the continuous rotor, for arrays of whirl w (positive:
    forward) and spin W. State (u, rotation, V, M); between the stations u' = rotation + V / S, rotation' = M / EI,
    V' = -rho A w2 u, M' = -V + (2 rho I W w - rho I w2) rotation. Bearing: V jumps by k u (rigid: by an unknown
    reaction, with u = 0); disk: V jumps by -m w2 u, M by (Ip W w - Id w2) rotation. The ends carry nothing."""
    from scipy.linalg import expm
    w, W = np.atleast_1d(np.asarray(w, float)), np.atleast_1d(np.asarray(W, float))
    d, E, nu, rho, L = ly["d"], ly["E"], ly["nu"], ly["rho"], ly["L"]
    A, I = math.pi * d * d / 4, math.pi * d ** 4 / 64
    EI, S = E * I, shear(E, nu) * A
    at = {0.0: ["b"]}
    at.setdefault(ly["a"], []).append("b")
    at.setdefault(L if ly["ov"] > 0 else ly["a"] / 2, []).append("d")
    n = len(w)
    B = np.zeros((n, 4, 4))                              # u / L, rotation, V L2 / EI, M L / EI over x / L
    B[:, 0, 1], B[:, 0, 2], B[:, 1, 3] = 1.0, EI / (S * L * L), 1.0
    B[:, 2, 0] = -rho * A * w * w * L ** 4 / EI
    B[:, 3, 1], B[:, 3, 2] = (2 * rho * I * W * w - rho * I * w * w) * L * L / EI, -1.0
    Y = np.zeros((n, 4, 2))
    Y[:, 0, 0] = Y[:, 1, 1] = 1.0
    rows, x = [], 0.0
    for xs in sorted(at):
        if xs > x:
            Y = expm(B * (xs - x) / L) @ Y
            x = xs
        for kind in at[xs]:
            if kind == "d":
                if ly["m"] > 0:
                    Y[:, 2] -= (ly["m"] * w * w * L ** 3 / EI)[:, None] * Y[:, 0]
                    Y[:, 3] += ((ly["Ip"] * W * w - ly["Id"] * w * w) * L / EI)[:, None] * Y[:, 1]
            elif ly["kb"] > 0:
                Y[:, 2] += ly["kb"] * L ** 3 / EI * Y[:, 0]
            else:                                        # one more unknown (the reaction), one more condition (u = 0)
                rows.append((Y[:, 0].copy(), Y.shape[2]))
                r = np.zeros((n, 4, 1))
                r[:, 2] = 1.0
                Y = np.concatenate([Y, r], axis=2)
    m = Y.shape[2]
    Q = np.zeros((n, m, m))
    for i, (r, c) in enumerate(rows):
        Q[:, i, :c] = r
    Q[:, -2], Q[:, -1] = Y[:, 2], Y[:, 3]
    Q /= np.abs(Q).max(axis=2, keepdims=True)
    return np.linalg.det(Q)


def exact(ly, n, spin):
    """The n lowest whirl frequencies (rad/s): spin = (sign, W) at the spin W, forward (sign 1) or backward (-1);
    spin = (sign, None): the critical speeds. Sign changes on a grid of 1 % steps, then Brent's method."""
    from scipy.optimize import brentq
    sign, W = spin
    f = lambda w: dets(ly, sign * np.atleast_1d(w), np.full(np.size(w), W) if W is not None else w)      # noqa: E731
    w0 = (math.pi / ly["L"]) ** 2 * math.sqrt(ly["E"] * ly["d"] ** 2 / 16 / ly["rho"])
    out, last = [], None
    for j in range(16):
        g = w0 * 1e-4 * 1.01 ** np.arange(100 * j, 100 * j + 101)
        v = f(g)
        for i in np.nonzero(v[:-1] * v[1:] < 0)[0]:
            out.append(brentq(lambda s: float(f(s)[0]), g[i], g[i + 1], xtol=1e-13 * g[i], rtol=1e-13))
            if len(out) == n:
                return out
    return out


# ------------------------------------------------------------------ reference 3: 3-D elasticity
def solid_bar(E, nu, rho, d, k, order=6):
    """Lowest bending frequency (rad/s) of a round bar in 3-D elasticity: u_r = U cos t sin kz, u_t = V sin t sin kz,
    u_z = W cos t cos kz. The free ends of the beam's "pinned" support: u_r = u_t = 0 and no axial stress at sin kz = 0.
    Ritz with polynomials in r that are regular on the axis (U = -V there), so the frequency comes from above."""
    from numpy.polynomial import legendre as leg
    from scipy.linalg import eigh
    a, mu, lam = d / 2, E / 2 / (1 + nu), E * nu / (1 + nu) / (1 - 2 * nu)
    g, wg = leg.leggauss(3 * order)
    r, wg, z = (g[:, None] + 1) / 2, wg / 2, k * a       # r / a
    t = 2 * r[:, 0] ** 2 - 1
    P, dP = leg.legvander(t, order - 1), leg.legval(t, leg.legder(np.eye(order))).T * 4 * r
    U, V, Wz, dU, dV, dW = (np.zeros((len(r), 3 * order + 1)) for _ in range(6))
    u, v, w = slice(1, order + 1), slice(order + 1, 2 * order + 1), slice(2 * order + 1, None)
    U[:, 0], V[:, 0] = 1.0, -1.0
    U[:, u], dU[:, u] = r * r * P, 2 * r * P + r * r * dP
    V[:, v], dV[:, v] = U[:, u], dU[:, u]
    Wz[:, w], dW[:, w] = r * P, P + r * dP
    s = (U + V) / r
    e = [dU, s, -z * Wz]
    c = [dV - s, z * U + dW, z * V - Wz / r]
    q = wg[:, None] * r
    K = lam * sum(e).T @ (q * sum(e)) + 2 * mu * sum(x.T @ (q * x) for x in e) + mu * sum(x.T @ (q * x) for x in c)
    M = rho * a * a * sum(x.T @ (q * x) for x in (U, V, Wz))
    return math.sqrt(eigh(K, M, eigvals_only=True, subset_by_index=[0, 0])[0])


# ------------------------------------------------------------------ the parts
KG = 0.9 * 77.6e9                                        # of [LJ]
q_ = 3 * 207e9 / KG                                      # shear(E, nu) = 3 E (1 + nu) / (7 + 12 nu + 4 nu2) = KG
LJ = dict(E_GPa=207.0, nu=(q_ - 12 + math.sqrt((12 - q_) ** 2 - 16 * (7 - q_))) / 8, rho=7700.0, d_mm=40.0,
          speed_max_rpm=3600.0)
REST = {1: 20.35, 2: 81.29, 5: 502.9, 10: 1945.0, 15: 4160.0, 20: 6956.0}
SPIN = {1: (20.37, 20.34, 0.01), 2: (81.34, 81.23, 0.01), 5: (503.3, 502.6, 0.1), 10: (1946.0, 1943.0, 1.0),
        15: (4163.0, 4158.0, 1.0), 20: (6961.0, 6954.0, 1.0)}
CRIT = {1: (20.36, 20.35), 2: (81.36, 81.21), 5: (506.0, 499.9)}
_lj = {}


def lj_shafts():
    if not _lj:
        for n in (1, 5, 10, 15, 20):
            _lj[n] = study(L_m=2.0 / n, **LJ)
    return _lj


def s1():
    # the reference itself first: the closed form must give the paper's digits
    line("S1", f"shear stiffness k G with Poisson's ratio {LJ['nu']:.4f} against the paper's", shear(207e9, LJ["nu"]),
         KG, 1e-12, "Pa")
    for n, f in REST.items():
        line("S1", f"closed form, mode {n} at rest", pinned(207e9, KG, 7700., .04, 2., n)[0] / PI2, f, 4e-4)
    for n, (st, res) in lj_shafts().items():
        for name, r in res.items():
            t = f"{50 / n:.3g} diameters, {name},"
            line("S1", f"{t} first frequency", r.get("f1"), REST[n], 1e-3)
            if 2 * n in REST:
                line("S1", f"{t} second frequency", r.get("f2"), REST[2 * n], 1e-3)
            fw, bw = at_top(r, "forward_hz", 1)[0], at_top(r, "backward_hz", 1)[0]
            line("S1", f"{t} forward whirl at 3600 rpm", fw, SPIN[n][0], 1e-3)
            line("S1", f"{t} backward whirl at 3600 rpm", bw, SPIN[n][1], 1e-3)
            line("S1", f"{t} distance between the two", fw - bw, SPIN[n][0] - SPIN[n][1], 1.0001 * SPIN[n][2],
                 absolute=True)
        verdict(f"S1 {50 / n:.3g} diameters", st)


def s2():
    for n, (_st, res) in lj_shafts().items():
        cl, c2 = (pinned(207e9, KG, 7700., .04, 2., k, "critical") for k in (n, 2 * n))
        verdict(f"S2 {50 / n:.3g} diameters", _st)       # a solver without a result fails here too
        for name, r in res.items():
            t = f"{50 / n:.3g} diameters, {name},"
            v = [r.get(k) for k in ("Nc1", "Nb1", "Nc2")]
            v = [None if x is None else x / 60 for x in v]
            if n in CRIT:
                line("S2", f"{t} first critical speed / 60, table", v[0], CRIT[n][0], 1e-3)
                line("S2", f"{t} backward critical speed / 60, table", v[1], CRIT[n][1], 1e-3)
            if 2 * n in CRIT:
                line("S2", f"{t} second critical speed / 60, table", v[2], CRIT[2 * n][0], 1e-3)
            for what, x, y in (("first", v[0], cl[0]), ("backward", v[1], cl[1]), ("second", v[2], c2[0])):
                line("S2", f"{t} {what} critical speed / 60, closed form", x, y / PI2, 1e-3)


def s3():
    from scipy.linalg import eig
    # at rest, forward and backward at 3600 rpm, critical speeds Nc1, Nc2, Nb1: modes 1 and 2
    A = ((19.13, 63.61), (19.14, 63.64), (19.12, 63.59), (19.14, 63.64, 19.13))
    C = ((19.14, 64.19), (19.15, 64.22), (19.13, 64.17), (19.143, 64.22, 19.136))
    ly = R.layout({**D.defaults("rotor"), **LJ, "L_m": 2.0, "bearing_kN_mm": 1.0})
    M, G, K, _keep = R.fe_matrices(ly)
    O, one = np.zeros_like(M), np.eye(len(M))
    for c, T in ((400.0, A), (800.0, C)):                # M u'' + (C - i W G) u' + K u = 0
        damp = O.copy()
        for j in R.own_mesh(ly)[3]:
            damp[2 * j, 2 * j] = c
        for W, k in ((0.0, 0), (3600 * RPM, 1)):
            lam = eig(np.block([[-damp + 1j * W * G, -K], [one, O]]), np.block([[M, O], [O, one]]), right=False)
            f = np.sort(lam.imag[lam.imag > 1.0])[:2] / PI2
            for i in (0, 1):
                line("S3", f"own matrices with the paper's dampers of {c:.0f} Ns/m, mode {i + 1} "
                     f"{'at rest' if k == 0 else 'forward at 3600 rpm'}", f[i], T[k][i], 3e-4)
    free = tuple(tuple((4 * a - c) / 3 for a, c in zip(*q)) for q in zip(A, C))
    T = {1.0: free, 100.0: ((20.34, 81.08), (20.35, 81.14), (20.32, 81.02), (20.34, 81.16, 20.33))}
    for kb, (rest, fw, bw, cr) in T.items():
        st, res = study(L_m=2.0, bearing_kN_mm=kb, **LJ)
        for name, r in res.items():
            t = f"{kb:g} kN/mm, {name},"
            for k, ref in zip(("f1", "f2"), rest):
                line("S3", f"{t} {k} at rest", r.get(k), ref, 1e-3)
            for k, ref in (("forward_hz", fw), ("backward_hz", bw)):
                for x, y in zip(at_top(r, k, 2), ref):
                    line("S3", f"{t} {k[:-3]} whirl at 3600 rpm", x, y, 1e-3)
            for k, y in zip(("Nc1", "Nc2", "Nb1"), cr):
                x = r.get(k)
                line("S3", f"{t} critical speed {k} / 60", None if x is None else x / 60, y, 1e-3)
        verdict(f"S3 {kb:g} kN/mm", st)


FRISWELL = dict(L_m=1.5, d_mm=50.0, E_GPa=211.0, nu=211.0 / 2 / 81.2 - 1, rho=7810.0, disk_d_mm=350.0,
                overhang_mm=500.0, disk_kg=7810 * math.pi / 4 * (.35 ** 2 - .05 ** 2) * .07, bearing_kN_mm=10.0,
                speed_max_rpm=4000.0)


def s4():
    for w in (70.0, 0.0):                                # typed, and worked out from the mass
        st, res = study(disk_w_mm=w, **FRISWELL)
        for name, r in res.items():
            t = f"{'typed' if w else 'automatic'} thickness, {name},"
            line("S4", f"{t} first frequency at rest", r["f1"] * PI2, 90.14, 1e-3, "rad/s")
            line("S4", f"{t} second frequency at rest", r["f2"] * PI2, 630.73, 1e-3, "rad/s")
            six = sorted(at_top(r, "forward_hz", 4) + at_top(r, "backward_hz", 4))[:6]
            for x, y in zip(six, (76.19, 103.91, 565.99, 634.23, 647.75, 1174.2)):
                line("S4", f"{t} whirl at 4000 rpm", x * PI2, y, 1e-3, "rad/s")
            line("S4", f"{t} of these the slowest backward", at_top(r, "backward_hz", 1)[0] * PI2, 76.19, 1e-3,
                 "rad/s")
        verdict("S4", st)


def s5():
    from scipy.optimize import brentq
    # z and diameters (outside, bore) in cm, from the input listing of VM247; disk at 8.89, bearings at 16.51 and 28.70
    z = [0, 1.27, 5.08, 7.62, 8.89, 10.16, 10.67, 11.43, 12.70, 13.46, 16.51, 19.05, 22.86, 26.67, 28.70, 30.48, 31.50,
         34.54, 35.50]
    do = [1.02, 2.04, 1.52, 4.06, 4.06, 6.60, 6.60, 5.08, 5.08, 2.54, 2.54, 3.04, 3.04, 2.54, 2.54, 7.62, 4.06, 4.06]
    di = [0, 0, 0, 0, 0, 0, 3.04, 3.56, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3.04]
    ly = dict(L=.355, a=.1651, ov=.05, lens=np.diff(z) / 100, d=np.array(do) / 100, bore=np.array(di) / 100, jb=14,
              jd=4, bearings=(10, 14), m=1.401, Ip=.002, Id=.00136, E=2.078e11, nu=0.3, rho=7806.0, kb=4.378e7,
              shear=False)
    mats, rot = R.fe_matrices(ly), R.ross_rotor(ly)
    ref = {1: ((17159., 49983., 96547.), (15470., 46612., 64752.)),            # forward, backward (rpm)
           4: ((4 * 4120.25, 4 * 12200., 4 * 20162.25), (4 * 4015., 4 * 11989.25, 4 * 18184.25))}
    for name, fn in (("own FE", lambda s: R.fe_whirl(ly, s, mats=mats)), ("ROSS", lambda s: R.ross_whirl(rot, s))):
        for slope, pair in ref.items():
            for sign, vals in zip((1, -1), pair):
                for i, y in enumerate(vals):
                    def g(x, sign=sign, i=i, slope=slope):
                        f, dr = fn(x * RPM / slope)                            # whirl x, spin x / slope
                        return np.sort(f[dr == sign])[i] / RPM - x
                    try:
                        x = brentq(g, 0.8 * y, 1.25 * y, xtol=1e-3)
                    except ValueError:
                        x = None
                    line("S5", f"{name}, {'forward' if sign > 0 else 'backward'} whirl {i + 1} at {slope} x the speed",
                         x, y, 1e-2 if (sign, i) == (1, 2) else 5e-3, "rpm")


MATS = {"steel": (200., .3, 7850.), "aluminium": (70., .33, 2700.), "titanium": (114., .34, 4430.),
        "magnesium": (45., .35, 1800.), "bronze": (110., .34, 8900.), "tungsten": (400., .28, 19250.)}


def designs(n, seed, elastic=False):
    """Random rotors that the window's own check accepts."""
    from solverstudio.gui.param_domains import RotorSpec
    spec, rng, out = RotorSpec(), np.random.default_rng(seed), []
    names = list(MATS)
    while len(out) < n:
        mat = names[rng.integers(len(names))]
        E, nu, rho = MATS[mat]
        L = 10 ** rng.uniform(-1.0, 0.5)
        ov = 0.0 if rng.random() < 0.4 else L * rng.uniform(0.05, 0.6)
        d = (L - ov) / 10 ** rng.uniform(math.log10(2.0), math.log10(60.0))
        ms = rho * math.pi / 4 * d * d * L
        m, Do = ms * 10 ** rng.uniform(-1.0, 1.3), d * rng.uniform(1.5, 10.0)
        w = m / (rng.uniform(2700, 8900) * math.pi / 4 * (Do * Do - d * d))
        kb = 0.0
        if elastic or rng.random() < 0.5:
            kb = 48 * E * 1e9 * math.pi * d ** 4 / 64 / (L - ov) ** 3 * 10 ** rng.uniform(-0.5, 2.0) / 1e6
        p = D.defaults("rotor")
        p.update(L_m=L, d_mm=1000 * d, E_GPa=E, nu=nu, rho=rho, disk_kg=m, disk_d_mm=1000 * Do, disk_w_mm=1000 * w,
                 overhang_mm=1000 * ov, bearing_kN_mm=kb)
        if not spec.check(p):
            out.append((mat, p))
    return out


def s6():
    # the reference itself: without a disk and on rigid bearings it must give the closed form
    ly = R.layout({**D.defaults("rotor"), "L_m": 0.1, "d_mm": 40.0, **{k: LJ[k] for k in ("E_GPa", "nu", "rho")}})
    for sign in (1, -1):
        for W in (377.0, "critical"):
            y = pinned(207e9, KG, 7700., .04, .1, 1, W)[0 if sign > 0 else 1]
            x = exact(ly, 1, (sign, None if W == "critical" else W))[0]
            line("S6", f"transfer matrices against the closed form ({W}, {'forward' if sign > 0 else 'backward'})",
                 x, y, 1e-9, "rad/s")
    worst = {"own FE": 0.0, "ROSS": 0.0}
    for i, (mat, p) in enumerate(designs(12, 20261225)):
        ly = R.layout(p)
        c = {s: exact(ly, 2, (s, None)) for s in (1, -1)}
        ref = {"f1": exact(ly, 1, (1, 0.0))[0] / PI2, "f2": exact(ly, 2, (1, 0.0))[1] / PI2, "Nc1": c[1][0] / RPM,
               "Nb1": c[-1][0] / RPM}
        if len(c[1]) > 1:
            ref["Nc2"] = c[1][1] / RPM
        spins = (0.8 * c[1][0], 2.0 * c[1][0])
        lines = {(W, s): exact(ly, 2, (s, W)) for W in spins for s in (1, -1)}
        st, res = study(**{**p, "speed_max_rpm": spins[1] / RPM}) if i % 4 == 0 else (None, {})
        if st:                                           # every fourth one as the window runs it
            verdict(f"S6 rotor {i + 1}", st)
        mats, rot = R.fe_matrices(ly), R.ross_rotor(ly)
        for name, fn, cr in (("own FE", lambda s: R.fe_whirl(ly, s, mats=mats), lambda: R.fe_criticals(ly, mats)),
                             ("ROSS", lambda s: R.ross_whirl(rot, s), lambda: R.ross_criticals(rot))):
            if name in res:
                got = {k: res[name].get(k) for k in ref}
            else:
                f0, (fw, bw) = np.sort(fn(0.0)[0])[0::2] / PI2, cr()
                got = {"f1": f0[0], "f2": f0[1], "Nc1": fw[0] / RPM, "Nb1": bw[0] / RPM,
                       "Nc2": fw[1] / RPM if len(fw) > 1 else None}
            err = {k: got[k] / ref[k] - 1 if got[k] else math.inf for k in ref}
            for (W, s), y in lines.items():
                f, dr = fn(W)
                x = np.sort(f[dr == s])[:len(y)]
                err[f"{'forward' if s > 0 else 'backward'} whirl at {W / c[1][0]:.1f} Nc1"] = \
                    max(abs(x / y - 1)) if len(x) == len(y) else math.inf
            k = max(err, key=lambda q: abs(err[q]))
            worst[name] = max(worst[name], abs(err[k]))
            good = abs(err[k]) <= 1e-3
            if not good:
                bad.append(f"S6 rotor {i + 1} {name} {k}")
            print(f"   S6 rotor {i + 1:2d} ({mat}, {1000 * ly['a'] / p['d_mm']:.1f} diameters between the bearings, "
                  f"overhang {p['overhang_mm']:.0f} mm, disk {p['disk_kg']:.3g} kg, bearings "
                  f"{'rigid' if ly['kb'] <= 0 else '%.3g kN/mm' % p['bearing_kN_mm']}): Nc1 {ref['Nc1']:.1f} rpm; "
                  f"{name}: largest difference {100 * abs(err[k]):.5f} % ({k}) {'ok' if good else 'FAIL'}", flush=True)
    print("   S6 largest difference of all:", {k: f"{100 * v:.5f} %" for k, v in worst.items()}, flush=True)


def s7():
    p = D.defaults("rotor")
    p.update(L_m=0.6, d_mm=40.0, disk_kg=8.0, disk_d_mm=220.0, disk_w_mm=28.0, overhang_mm=150.0, bearing_kN_mm=50.0)
    ref = None
    last = {}
    for n in (4, 8, 16, 32):
        ly = R.layout({**p, "elements": n})
        if ref is None:
            ref = [x / RPM for x in exact(ly, 2, (1, None))] + [exact(ly, 1, (-1, None))[0] / RPM] + \
                  [x / PI2 for x in exact(ly, 2, (1, 0.0))]
        mats, rot = R.fe_matrices(ly), R.ross_rotor(ly)
        for name, fn, cr in (("own FE", lambda s: R.fe_whirl(ly, s, mats=mats), lambda: R.fe_criticals(ly, mats)),
                             ("ROSS", lambda s: R.ross_whirl(rot, s), lambda: R.ross_criticals(rot))):
            f0, (fw, bw) = np.sort(fn(0.0)[0])[0::2] / PI2, cr()
            got = [fw[0] / RPM, fw[1] / RPM, bw[0] / RPM, f0[0], f0[1]]
            e = max(abs(a / b - 1) for a, b in zip(got, ref))
            lim = 5e-3 if n == 4 else max(last[name] / (3.5 if name == "ROSS" else 8.0), 1e-6)
            good, last[name] = e <= lim, e
            if not good:
                bad.append(f"S7 {n} elements {name}")
            print(f"   S7 {n:2d} elements, {name}: Nc1 {got[0]:.3f} rpm (exact {ref[0]:.3f}), largest difference of "
                  f"five values {100 * e:.6f} % (limit {100 * lim:.6f} %) {'ok' if good else 'FAIL'}", flush=True)


def s8():
    from scipy.optimize import brentq
    d, E, nu0, rho = 0.05, 200e9, 0.3, 7850.0
    k = 0.05 / d                                         # the 3-D reference itself: a long bar is a slender beam
    line("S8", "3-D bar, half wave of 63 diameters, against the slender beam (shear and rotary inertia: -0.03 %)",
         solid_bar(E, nu0, rho, d, k), k * k * d / 4 * math.sqrt(E / rho), 5e-4, "rad/s")
    for nu in (0.3, 0.0, 0.45):
        w = solid_bar(E, nu, rho, d, 0.1 * math.pi / d)
        c = brentq(lambda x: pinned(E, x * E / 2 / (1 + nu), rho, d, 10 * d, 1)[0] - w, 0.5, 1.5, xtol=1e-12)
        line("S8", f"Poisson {nu:g}, shear coefficient of the program", R.shear_coefficient(nu), c, 1e-3, "")
        for ld in (2.0, 2.5, 3.0, 5.0, 10.0):
            ly = R.layout({**D.defaults("rotor"), "L_m": ld * d, "d_mm": 50.0, "nu": nu})
            f = np.sort(R.fe_whirl(ly, 0.0)[0])[0::2]
            for i in (0, 1):
                k = (i + 1) * math.pi / (ld * d)
                x, y = solid_bar(E, nu, rho, d, k), solid_bar(E, nu, rho, d, k, order=5)
                if abs(y / x - 1) > 1e-6:
                    bad.append("S8 the 3-D reference has not converged")
                line("S8", f"Poisson {nu:g}, {ld:g} diameters, {'first' if i == 0 else 'second'} frequency at rest "
                     "(own FE)", f[i] / PI2, x / PI2, 2e-3)


def s9():
    from scipy.linalg import eigh
    rng = np.random.default_rng(9)
    worst, n2 = [np.inf, np.inf], 0
    for i, (_mat, p) in enumerate(designs(40, 99, elastic=True)):
        soft = R.layout(p)
        stiff = {**soft, "kb": soft["kb"] * 10 ** rng.uniform(0.1, 1.5)}
        M, G, Ky, _k = R.fe_matrices(soft)
        Kz = R.fe_matrices(stiff)[2]
        O = np.zeros_like(M)
        lam = eigh(np.block([[M, -G], [-G, M]]), np.block([[Ky, O], [O, Kz]]), eigvals_only=True)[::-1][:2]
        two = 1.0 / np.sqrt(lam)
        lo, hi = R.fe_criticals(soft)[1][0], R.fe_criticals(stiff)[0][0]
        worst = [min(worst[0], two[0] / lo - 1), min(worst[1], hi / two[1] - 1)]
        if two[0] < lo * (1 - 1e-6) or two[1] > hi * (1 + 1e-6):
            bad.append(f"S9 rotor {i + 1}: {two / RPM} outside {lo / RPM} ... {hi / RPM}")
        if i in (0, 1):                                  # the same rotor in ROSS, bearings with two stiffnesses
            import ross as rs
            from scipy.optimize import brentq
            r0 = R.ross_rotor(soft)
            two_k = [rs.BearingElement(n=b.n, kxx=soft["kb"], kyy=stiff["kb"], cxx=0) for b in r0.bearing_elements]
            rot = rs.Rotor(r0.shaft_elements, r0.disk_elements, two_k)

            def g(s, j):
                m = rot.run_modal(speed=float(s), num_modes=2, sparse=None)
                lam_, v = np.asarray(m.evalues), np.asarray(m.evectors)[:m.ndof]
                size = [np.sum(np.abs(v[q::6]) ** 2, axis=0) for q in range(6)]
                f = np.sort(lam_.imag[(lam_.imag > 0) & (size[0] + size[1] + size[3] + size[4] > size[2] + size[5])])
                return f[j] - s
            got = [brentq(g, 0.7 * two[j], 1.3 * two[j], args=(j,), xtol=1e-6 * two[j]) for j in (0, 1)]
            for j in (0, 1):
                line("S9", f"rotor {i + 1}, ROSS with two stiffnesses, critical speed {j + 1} (reference: own)",
                     got[j] / RPM, two[j] / RPM, 1e-3, "rpm")
            inside = lo * (1 - 1e-6) <= got[0] and got[1] <= hi * (1 + 1e-6)
            if not inside:
                bad.append("S9 ROSS outside the bounds")
            print(f"   S9 rotor {i + 1}: ROSS {got[0] / RPM:.1f} and {got[1] / RPM:.1f} rpm, bounds from the two runs "
                  f"{lo / RPM:.1f} ... {hi / RPM:.1f} rpm {'ok' if inside else 'FAIL'}", flush=True)
            n2 += 1
    print(f"   S9 40 rotors: the first critical speed is never below the lower bound (closest {100 * worst[0]:+.4f} "
          f"%), the second never above the upper one (closest {100 * worst[1]:+.4f} %)", flush=True)


def s10():
    from solverstudio.gui.param_domains import RotorSpec
    spec = RotorSpec()

    def want(what, good):
        if not good:
            bad.append(f"S10 {what}")
        print(f"   S10 {what}: {'ok' if good else 'FAIL'}", flush=True)
    base = {k: m.default for k, m in spec.meta.items()}
    fr = {**base, **{k: v for k, v in FRISWELL.items()}}
    want("the default rotor and the book's rotor are accepted", not spec.validate(base) and not spec.validate(fr))
    want("the book's disk gets its real thickness of 70 mm from its mass", abs(spec._disk_t(fr) - 70.0) < 1e-6)
    for what, kw, word in (
            ("two bearings 1.5 diameters apart", dict(L_m=1.0, d_mm=100.0, overhang_mm=850.0),
             "less than two shaft diameters"),
            ("a disk 100 mm thick, 40 mm beyond the bearing",
             dict(disk_kg=20.0, disk_d_mm=200.0, disk_w_mm=100.0, overhang_mm=40.0), "reaches the bearing"),
            ("a disk heavier than any metal", dict(disk_kg=50.0, disk_d_mm=200.0, disk_w_mm=20.0),
             "more than any metal"),
            ("a disk smaller than the shaft", dict(disk_kg=1.0, disk_d_mm=15.0), "larger than the shaft")):
        got = spec.validate({**base, **kw})
        want(f"{what} is refused by name ({got[:1]})", len(got) == 1 and word in got[0])
    out = spec.solve({**base, "speed_max_rpm": 2200.0}, None, (), lambda *_a: None)
    nc = min(r["Nc1"] for r in out["res"])
    want(f"first critical speed {nc:.1f} rpm just above the highest speed: '{out['notes'][0]}'",
         out["status"] == "verified" and "only 8 % above" in out["notes"][0] and f"{nc:,.0f} rpm" in out["notes"][0])
    far = spec._notes({**base, "speed_max_rpm": 1000.0}, out)[0]
    want(f"far above: '{far}'", far.startswith("No critical speed up to your highest speed of 1,000 rpm")
         and f"{nc:,.0f} rpm" in far)
    ins = spec._notes({**base, "speed_max_rpm": 20000.0}, out)[0]
    want(f"inside: '{ins}'", "lies inside your speed range" in ins and f"below {nc / 1.25:,.0f} rpm" in ins)
    want(f"what is left out is said: '{out['notes'][-1]}'", "not how strongly" in out["notes"][-1])


def main():
    pick = sys.argv[1].upper().split(",") if len(sys.argv) > 1 else [f"S{i}" for i in range(1, 11)]
    for k in pick:
        n0, t0 = len(bad), time.time()
        try:
            globals()[k.lower()]()
        except Exception as e:  # noqa: BLE001
            bad.append(f"{k} stopped: {type(e).__name__}: {e}")
            print(f"   {k} stopped: {type(e).__name__}: {e}", flush=True)
        print(f"{k} {'PASS' if len(bad) == n0 else 'FAIL'} ({time.time() - t0:.0f} s)", flush=True)
    for b in bad:
        print("FAILED:", b)
    print("ALL PASS" if not bad else "SOME FAIL")
    return not bad


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
