"""Rotor dynamics with bearings and speed: whirl frequencies vs speed (Campbell diagram) and critical speeds
(close-out B13, user 2026-12-10: "Rotor speed sweep with bearings").

Model (both solvers): a round shaft (Timoshenko beam in two planes: bending and shear, with the shaft's own rotary
inertia and gyroscopic effect), a rigid disk (mass m, a ring on the shaft: polar inertia Ip = m (D^2 + d^2) / 8,
diametral inertia Id = Ip / 2 + m w^2 / 12 with its thickness w, gyroscopic coupling Ip * speed), two isotropic
bearings of stiffness k (0 = rigid: the shaft is pinned there) at x = 0 and x = L - overhang. The disk sits half way
between the bearings, or - with an overhang - with its middle at the free end of the shaft. Bearing damping is not
modelled.

Until 2026-12-25 both solvers left out shear, the shaft's rotary inertia and its gyroscopic effect and took every disk
as thin, so neither could show the error in the other and the study said VERIFIED: a pinned steel shaft of 5 diameters
got its first frequency 4.7 % too high, one of 2 diameters 25 %. A critical speed that is given too high is the
dangerous direction (tests/bench_rotor_ref.py).

Solvers:
  * own finite elements (written for this app): fourth-order elements for deflection and rotation in the rotating-vector
    form u = v + i w, in which the whirl equations are real and symmetric: forward and backward whirl are the positive
    and the negative eigenvalues, and a critical speed is an eigenvalue itself (no sweep needed);
  * ROSS 3.0 (Petrobras/UFRJ rotor-dynamics package): third-order elements, state-space eigenvalues; whirl direction
    from the orbits of the mode shapes, critical speeds from its synchronous analysis and from the Campbell diagram.
Exact: a pinned shaft without a disk (pinned_whirl, pinned_critical); a disk on a massless shaft: the disk's flexibility
coefficients (bending, shear and the bearing springs) give a quartic for the whirl frequency at any speed and a
quadratic for the critical speeds (tests/bench_rotor_bearings.py).
"""
from __future__ import annotations

import math

import numpy as np

RPM = 2 * math.pi / 60.0


# ------------------------------------------------------------------ inputs
def disk_width(p):
    """Thickness of the disk [m]: the user's or, where he gives none (0), the one that follows from its mass, its
    diameter and the shaft's density. Neglecting it (until 2026-12-25) made the critical speed of an overhung rotor too
    high: a thick disk is steadied less by its spin."""
    w, m = float(p.get("disk_w_mm", 0.0)) / 1000.0, float(p["disk_kg"])
    if w > 0 or m <= 0:
        return w
    D, d = float(p["disk_d_mm"]) / 1000.0, float(p["d_mm"]) / 1000.0
    return m / (float(p["rho"]) * math.pi / 4.0 * max(D * D - d * d, 1e-12))


def layout(p):
    """Element lengths, the bearing nodes, the disk node and the derived quantities of a study's parameters."""
    L = float(p["L_m"])
    ov = float(p.get("overhang_mm", 0.0)) / 1000.0
    ov = min(max(ov, 0.0), 0.9 * L)
    a = L - ov                                         # bearing span
    n = max(int(p["elements"]), 4)
    if ov > 0:
        n2 = max(2, int(round(n * ov / L)))
        n1 = max(2, n - n2)
        n1 += n1 % 2
        lens = [a / n1] * n1 + [ov / n2] * n2
        jb, jd = n1, n1 + n2
    else:
        n1 = n + n % 2
        lens = [a / n1] * n1
        jb, jd = n1, n1 // 2
    d, D, m = float(p["d_mm"]) / 1000.0, float(p["disk_d_mm"]) / 1000.0, float(p["disk_kg"])
    Ip = m * (D * D + d * d) / 8.0
    Id = Ip / 2.0 + m * disk_width(p) ** 2 / 12.0
    return dict(L=L, a=a, ov=ov, lens=np.array(lens), jb=jb, jd=jd, m=m, Id=Id, Ip=Ip,
                d=d, E=float(p["E_GPa"]) * 1e9, nu=float(p.get("nu", 0.3)), rho=float(p["rho"]),
                kb=float(p.get("bearing_kN_mm", 0.0)) * 1e6)


def shear_coefficient(nu):
    """Shear coefficient of a solid round section (Timoshenko 1922, Hutchinson 2001): with it the frequencies of the beam
    lie within 0.13 % of three-dimensional elasticity down to two diameters per half wave. Cowper's 6 (1 + nu) /
    (7 + 6 nu), which ROSS has built in, is 4 % lower for steel and up to 1.8 % off there (tests/bench_rotor_ref.py
    S8)."""
    return 6.0 * (1.0 + nu) ** 2 / (7.0 + 12.0 * nu + 4.0 * nu * nu)


def section(ly, d=None, bore=0.0):
    """(EI, shear stiffness, mass per length, rotary inertia per length) of the shaft or of one of its elements."""
    d = ly["d"] if d is None else d
    A, I = math.pi * (d * d - bore * bore) / 4.0, math.pi * (d ** 4 - bore ** 4) / 64.0
    S = shear_coefficient(ly["nu"]) * ly["E"] / (2.0 * (1.0 + ly["nu"])) * A
    if not ly.get("shear", True):                      # a published case without shear (tests/bench_rotor_ref.py)
        S *= 1e5
    elif bore > 0:                                     # the study has solid shafts only
        raise ValueError("no shear coefficient for a hollow shaft")
    return ly["E"] * I, S, ly["rho"] * A, ly["rho"] * I


# ------------------------------------------------------------------ exact (pinned shaft without a disk)
def pinned_whirl(ly, n, speed):
    """Whirl frequencies (rad/s) of the n-th bending mode of a pinned shaft at a spin speed (rad/s): (forward,
    backward). With u = U sin kx, rotation = R cos kx, k = n pi / L the Timoshenko equations of the spinning shaft become
    (S k^2 - rho A w^2)(EI k^2 + S - rho I w^2 + 2 rho I W w) = S^2 k^2 - four real roots, forward whirl positive; the
    two larger ones in size are shear waves."""
    EI, S, mA, mI = section(ly)
    k = n * math.pi / ly["L"]
    s = k * k * math.sqrt(EI / mA)                     # frequencies in units of the slender beam's (well scaled roots)
    a, b = S * k * k, EI * k * k + S
    P = np.polymul([-mA * s * s, 0.0, a], [-mI * s * s, 2.0 * mI * speed * s, b])
    P[-1] -= S * S * k * k
    r = np.roots(P).real * s
    return float(min(r[r > 0])), float(min(-r[r < 0]))


def pinned_critical(ly, n):
    """(forward, backward) critical speed (rad/s) of the n-th mode of a pinned shaft: whirl at + / - the spin speed."""
    EI, S, mA, mI = section(ly)
    k = n * math.pi / ly["L"]
    s = k * k * math.sqrt(EI / mA)
    out = []
    for c in (mI, -3.0 * mI):                          # -rho I w^2 + 2 rho I W w with w = W, w = -W
        P = np.polymul([-mA * s * s, S * k * k], [c * s * s, EI * k * k + S])
        P[-1] -= S * S * k * k
        x = np.roots(P)
        out.append(s * math.sqrt(min(float(v.real) for v in x if v.real > 0)))
    return tuple(out)


# ------------------------------------------------------------------ exact (massless shaft)
def flexibility(ly):
    """(a11, a12, a22) at the disk: deflection / rotation per unit force / moment, of the shaft (bending and shear) and
    the bearing springs."""
    EI, S = section(ly)[:2]
    a, b, k = ly["a"], ly["ov"], ly["kb"]
    if b > 0:                                          # overhanging beam, load at the free end
        a11, a12, a22 = b * b * (a + b) / (3 * EI), b * (2 * a + 3 * b) / (6 * EI), (a + 3 * b) / (3 * EI)
        # shear: the span carries F b / a (or M / a), the overhang F
        a11, a12, a22 = a11 + b * (a + b) / (a * S), a12 + b / (a * S), a22 + 1.0 / (a * S)
        if k > 0:
            L = a + b
            a11 += (b / a) ** 2 / k + (L / a) ** 2 / k          # u1 = -F b/(a k), u2 = F L/(a k) -> u(L)
            a12 += b / (a * a * k) + L / (a * a * k)
            a22 += 2.0 / (a * a * k)
    else:                                              # simply supported, load at mid-span
        a11, a12, a22 = a ** 3 / (48 * EI) + a / (4 * S), 0.0, a / (12 * EI) + 1.0 / (a * S)
        if k > 0:
            a11 += 1.0 / (2.0 * k)
            a22 += 2.0 / (a * a * k)
    return a11, a12, a22


def exact_whirl(ly, speed):
    """Whirl frequencies (rad/s) at a spin speed (rad/s): (forward list, backward list), ascending."""
    a11, a12, a22 = flexibility(ly)
    m, Id, Ip = ly["m"], ly["Id"], ly["Ip"]
    D = a11 * a22 - a12 * a12
    out = []
    for s in (1.0, -1.0):
        # 1 - a11 m w^2 - (Id w^2 - s Ip W w)(a22 - m D w^2) = 0
        c = [m * D * Id, -s * Ip * speed * m * D, -(a11 * m + a22 * Id), s * Ip * speed * a22, 1.0]
        r = np.roots(c)
        out.append(sorted(float(x.real) for x in r if abs(x.imag) < 1e-6 * max(abs(x), 1.0) and x.real > 0))
    return out[0], out[1]


def exact_critical(ly):
    """Forward synchronous critical speeds (rad/s), ascending."""
    a11, a12, a22 = flexibility(ly)
    m, Id, Ip = ly["m"], ly["Id"], ly["Ip"]
    D = a11 * a22 - a12 * a12
    # m D (Id - Ip) X^2 - (a11 m + a22 (Id - Ip)) X + 1 = 0,  X = speed^2
    c2, c1 = m * D * (Id - Ip), -(a11 * m + a22 * (Id - Ip))
    if abs(c2) < 1e-300:
        xs = [-1.0 / c1] if c1 != 0 else []
    else:
        xs = [x.real for x in np.roots([c2, c1, 1.0]) if abs(x.imag) < 1e-9 * abs(x)]
    return sorted(math.sqrt(x) for x in xs if x > 0)


# ------------------------------------------------------------------ own finite elements
ORDER = 4                                              # of the own elements; ROSS's are cubic: no shared mesh error


def _lagrange(order=ORDER):
    """Lagrange polynomials through the Gauss-Lobatto points of [-1, 1]: (these points, the Gauss weights, the
    polynomials' values and slopes at the Gauss points)."""
    from numpy.polynomial import legendre as leg
    c = np.r_[np.zeros(order), 1.0]
    x = np.r_[-1.0, np.sort(leg.legroots(leg.legder(c)).real), 1.0]
    g, w = leg.leggauss(order + 1)
    C = np.linalg.inv(np.vander(x, increasing=True))
    j = np.arange(1, order + 1)
    return x, w, np.vander(g, order + 1, increasing=True) @ C, \
        np.c_[np.zeros(len(g)), j * np.vander(g, order, increasing=True)] @ C


def own_mesh(ly):
    """The own elements: (lengths, diameters, bores, nodes of the bearings, node of the disk, x of every node). The
    shaft is cut at the bearings, at the disk and where its diameter changes; each piece gets as many elements as in
    ly["lens"], but no more than eight (fourth-order elements: the first modes are then right to about 1e-8)."""
    lens, n = ly["lens"], len(ly["lens"])
    d, b = (np.broadcast_to(np.asarray(v, float), n) for v in (ly["d"], ly.get("bore", 0.0)))
    cuts = sorted({0, n, *np.atleast_1d(ly.get("bearings", (0, ly["jb"]))).tolist(), ly["jd"],
                   *(i for i in range(1, n) if d[i] != d[i - 1] or b[i] != b[i - 1])})
    le, dd, bb, at = [], [], [], {0: 0}
    for i, j in zip(cuts[:-1], cuts[1:]):
        k = min(j - i, 8)
        le += [float(np.sum(lens[i:j])) / k] * k
        dd += [float(d[i])] * k
        bb += [float(b[i])] * k
        at[j] = len(le) * ORDER
    x = np.r_[0.0, np.cumsum(le)]
    xi = (_lagrange()[0] + 1.0) / 2.0
    xn = np.r_[(x[:-1, None] + np.asarray(le)[:, None] * xi[None, :-1]).ravel(), x[-1]]
    return np.array(le), dd, bb, [at[j] for j in ly.get("bearings", (0, ly["jb"]))], at[ly["jd"]], xn


def fe_matrices(ly):
    """M, G (per unit speed), K and the kept unknowns. Unknowns of a node: deflection u = v + i w and rotation of the
    cross section a + i b. All matrices are real and symmetric: (K - w^2 M + w W G) q = 0 for whirl q e^(i w t), spin
    W."""
    le, dd, bb, jbs, jd, _x = own_mesh(ly)
    _p, wg, N, D = _lagrange()
    NN, DD, DN = N.T @ (wg[:, None] * N), D.T @ (wg[:, None] * D), D.T @ (wg[:, None] * N)
    n = 2 * (len(le) * ORDER + 1)
    M, K, G = np.zeros((n, n)), np.zeros((n, n)), np.zeros((n, n))
    for e, h in enumerate(le):
        EI, S, mA, mI = section(ly, dd[e], bb[e])
        u = 2 * (e * ORDER + np.arange(ORDER + 1))
        uu, ut, tt = np.ix_(u, u), np.ix_(u, u + 1), np.ix_(u + 1, u + 1)
        K[uu] += S * DD * 2.0 / h                      # shear strain u' - rotation, curvature rotation'
        K[ut] -= S * DN
        K[np.ix_(u + 1, u)] -= S * DN.T
        K[tt] += EI * DD * 2.0 / h + S * NN * h / 2.0
        M[uu] += mA * NN * h / 2.0
        M[tt] += mI * NN * h / 2.0
        G[tt] += 2.0 * mI * NN * h / 2.0               # the shaft's polar inertia is twice the diametral one
    if ly["m"] > 0:
        M[2 * jd, 2 * jd] += ly["m"]
        M[2 * jd + 1, 2 * jd + 1] += ly["Id"]
        G[2 * jd + 1, 2 * jd + 1] += ly["Ip"]
    fixed = [2 * j for j in jbs] if ly["kb"] <= 0 else []
    if ly["kb"] > 0:
        for j in jbs:
            K[2 * j, 2 * j] += ly["kb"]
    keep = np.setdiff1d(np.arange(n), fixed)
    ix = np.ix_(keep, keep)
    return M[ix], G[ix], K[ix], keep


def fe_whirl(ly, speed, nmodes=6, mats=None):
    """Whirl frequencies (rad/s) and directions (+1 forward, -1 backward) of the lowest nmodes of each direction at a
    speed. With z = (mu q, q), mu = s / w: [[-(W/s) G, M], [M, 0]] z = mu diag(K/s^2, M) z, symmetric, so every
    frequency is real and its sign is the direction."""
    from scipy.linalg import eigh
    M, G, K, _keep = mats or fe_matrices(ly)
    s = 1.0 / math.sqrt(np.trace(np.linalg.solve(K, M)))   # close to the lowest frequency (Dunkerley): scaling only
    O = np.zeros_like(M)
    mu = eigh(np.block([[-(speed / s) * G, M], [M, O]]), np.block([[K / (s * s), O], [O, M]]), eigvals_only=True)
    fw, bw = s / mu[mu > 0][::-1][:nmodes], -s / mu[mu < 0][:nmodes]
    f, dr = np.r_[fw, bw], np.r_[np.ones(len(fw), int), -np.ones(len(bw), int)]
    o = np.argsort(f, kind="stable")
    return f[o], dr[o]


def fe_criticals(ly, mats=None, nmodes=4):
    """(forward, backward) critical speeds (rad/s), ascending, without a sweep: the shaft whirls at its own speed there,
    w = W or w = -W, so (K - W^2 (M -+ G)) q = 0."""
    from scipy.linalg import eigh
    M, G, K, _keep = mats or fe_matrices(ly)
    out = []
    for s in (-1.0, 1.0):
        x = eigh(M + s * G, K, eigvals_only=True)[::-1][:nmodes]         # 1 / W^2, the largest first
        out.append([float(1.0 / math.sqrt(v)) for v in x if v > 0])
    return tuple(out)


def fe_modes(ly, mats=None, n=2):
    """(x of the nodes, deflection of the n lowest modes at rest, their frequencies in Hz)."""
    from scipy.linalg import eigh
    M, _G, K, keep = mats or fe_matrices(ly)
    x = own_mesh(ly)[5]
    w2, vec = eigh(K, M, subset_by_index=[0, n - 1])
    full = np.zeros((2 * len(x), n))
    full[keep] = vec
    sh = full[0::2].T
    sh = sh / np.maximum(np.abs(sh).max(axis=1, keepdims=True), 1e-300)
    return x, sh, np.sqrt(np.maximum(w2, 0.0)) / (2 * math.pi)


def split_degenerate(f, dirs, rtol=1e-6):
    """A whirl pair with one frequency (a disk at mid-span whirls without tilting, so no gyroscopic split) has no
    defined direction: the solvers return any mix of the two. Give such a pair one forward and one backward member,
    so the Campbell branches and the critical speeds do not depend on that arbitrary choice."""
    f = np.asarray(f, float)
    dirs = np.asarray(dirs, int).copy()
    o = np.argsort(f)
    f, dirs = f[o], dirs[o]
    i = 0
    while i < len(f) - 1:
        if abs(f[i + 1] - f[i]) <= rtol * max(abs(f[i]), 1e-12):
            dirs[i], dirs[i + 1] = 1, -1
            i += 2
        else:
            i += 1
    return f, dirs


# ------------------------------------------------------------------ Campbell and critical speeds (any solver)
def campbell(whirl_at, speeds, nmodes=6):
    """whirl_at(speed) -> (freqs, dirs). Returns (forward (S, k), backward (S, k)) frequency arrays, NaN-padded."""
    F, B = [], []
    for s in speeds:
        f, dr = whirl_at(s)
        F.append(np.sort(f[dr > 0])[:nmodes])
        B.append(np.sort(f[dr < 0])[:nmodes])
    kf = max((len(x) for x in F), default=0)
    kb = max((len(x) for x in B), default=0)
    pad = lambda rows, k: np.array([np.r_[r, [np.nan] * (k - len(r))] for r in rows])     # noqa: E731
    return pad(F, kf), pad(B, kb)


def criticals(whirl_at, speed_max, samples=41):
    """Forward synchronous critical speeds (rad/s) below speed_max: where a forward whirl frequency equals the speed."""
    from scipy.optimize import brentq
    sp = np.linspace(1e-3 * speed_max, speed_max, samples)     # at exactly 0 the whirl direction is undefined
    F, _B = campbell(whirl_at, sp)
    out = []
    for k in range(F.shape[1]):
        g = F[:, k] - sp
        for i in range(len(sp) - 1):
            if np.isfinite(g[i]) and np.isfinite(g[i + 1]) and g[i] > 0 >= g[i + 1]:
                def h(s, k=k):
                    f, dr = whirl_at(s)
                    ff = np.sort(f[dr > 0])
                    return (ff[k] if k < len(ff) else np.nan) - s
                try:
                    out.append(brentq(h, sp[i], sp[i + 1], xtol=1e-6 * speed_max))
                except ValueError:
                    pass
    return sorted(out)


def backward_critical(whirl_at):
    """The first backward critical speed (rad/s): backward whirl gets slower with the speed, so the crossing with the
    running speed lies between 0 and the first frequency at rest."""
    from scipy.optimize import brentq

    def low(s):
        f, dr = whirl_at(s)
        return float(np.min(f[dr < 0]))
    w0 = low(0.0)
    if w0 - low(w0) <= 1e-9 * w0:                      # no gyroscopic effect on this mode
        return w0
    return brentq(lambda s: low(s) - s, 0.2 * w0, w0, xtol=1e-7 * w0, rtol=1e-10)


# ------------------------------------------------------------------ one solver's sweep
def sweep(name, p, whirl_at, criticals_of):
    """At-rest frequencies (Hz), the Campbell diagram up to the user's highest speed (whirl_at(speed) -> frequencies and
    directions) and the critical speeds, also those above that speed (criticals_of() -> forward, backward, rad/s)."""
    f0, _d0 = whirl_at(0.0)
    rest = np.sort(f0)[0::2] / (2 * math.pi)            # every bending frequency appears twice at rest
    smax = max(float(p.get("speed_max_rpm", 20000.0)), 1.0) * RPM
    speeds = np.linspace(1e-3 * smax, smax, 21)
    F, B = campbell(whirl_at, speeds, nmodes=4)
    fw, bw = criticals_of()
    # a critical speed is found by another route than the lines of the diagram: it must lie on one of them
    f, dr = whirl_at(fw[0])
    if min(abs(f[dr > 0] / fw[0] - 1.0)) > 1e-4:
        raise RuntimeError(f"the critical speed {fw[0] / RPM:.6g} rpm does not lie on the Campbell diagram")
    out = {"name": name, "f1": float(rest[0]), "f2": float(rest[1]), "Nc1": float(fw[0] / RPM),
           "Nb1": float(bw[0] / RPM),
           "_campbell": {"rpm": (speeds / RPM).tolist(), "forward_hz": (F / (2 * math.pi)).tolist(),
                         "backward_hz": (B / (2 * math.pi)).tolist(),
                         "critical_rpm": [float(c / RPM) for c in fw if c <= smax]}}
    if len(fw) > 1:
        out["Nc2"] = float(fw[1] / RPM)
    return out


def ross_in_child(p):
    """The ROSS sweep in a child process: importing ROSS (and the fluid-property libraries it loads) holds the
    interpreter lock for ~2.3 s, which froze the GUI (tests/gui_smoke_param.py P4a). The child also keeps a ROSS
    crash away from the program."""
    import json
    import os
    import subprocess
    import sys
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    # one thread: its matrices are small (about 250 rows), and with four threads on a busy PC the study took 700 s
    # instead of a few (2026-12-25)
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    from ...core import runctl              # inside a run: Stop ends the child too
    r = runctl.run([sys.executable, "-m", "solverstudio.modules.systems.rotor"], input=json.dumps(p),
                   capture_output=True, text=True, cwd=root, creationflags=flags, env=env)
    line = next((ln for ln in r.stdout.splitlines()[::-1] if ln.startswith("{")), None)
    if r.returncode != 0 or line is None:
        tail = (r.stderr or r.stdout).strip().splitlines()[-3:]
        raise RuntimeError("ROSS failed: " + " | ".join(tail))
    return json.loads(line)


def _child():
    import json
    import sys
    p = json.loads(sys.stdin.read())
    ly = layout(p)
    rot = ross_rotor(ly)
    print(json.dumps(sweep("ROSS 3.0", p, lambda s: ross_whirl(rot, s), lambda: ross_criticals(rot))), flush=True)


# ------------------------------------------------------------------ ROSS
def rigid_stiffness(ly):
    """A bearing stiffness that is rigid for this shaft (a million times the shaft's own). A fixed 1e13 N/m (until
    2026-12-25) was soft for shafts of metres in diameter and swamped the numbers of very thin ones."""
    EI = float(np.max(ly["E"] * math.pi * np.asarray(ly["d"], float) ** 4 / 64.0))
    return 1e6 * 48.0 * EI / min(x for x in (ly["a"], ly["ov"]) if x > 0) ** 3


def halved(ly):
    """The layout with every element cut in two, in studies of up to 48. ROSS's elements are cubic: with those of the study its second
    frequency came out 0.09 % high on a shaft of 5 diameters and 0.24 % on one of 2.5 (tests/bench_rotor_ref.py S1, S2); with
    half the length a sixteenth of that is left."""
    n = len(ly["lens"])
    if n > 48:
        return ly
    two = {k: np.repeat(np.broadcast_to(np.asarray(ly[k], float), n), 2) for k in ("d", "bore") if k in ly}
    return dict(ly, lens=np.repeat(np.asarray(ly["lens"], float) / 2.0, 2), jd=2 * ly["jd"], jb=2 * ly["jb"],
                bearings=[2 * int(j) for j in ly.get("bearings", (0, ly["jb"]))], **two)


def ross_rotor(ly):
    ly = halved(ly)
    import warnings
    warnings.filterwarnings("ignore")
    import ross as rs
    # ROSS works out the shear stiffness with Cowper's coefficient, k G = 3 E / (7 + 6 nu) (its option "hutchinson" lacks
    # a square and gives 0.71 instead of 0.93 for steel). It gets the nu with which that is this program's k G.
    kG = shear_coefficient(ly["nu"]) * ly["E"] / (2.0 * (1.0 + ly["nu"]))
    nu = (3.0 * ly["E"] / kG - 7.0) / 6.0
    mat = rs.Material(name="Shaft_ss", rho=ly["rho"], E=ly["E"], G_s=ly["E"] / (2.0 * (1.0 + nu)))
    n = len(ly["lens"])
    d, b = (np.broadcast_to(np.asarray(v, float), n) for v in (ly["d"], ly.get("bore", 0.0)))
    shaft = [rs.ShaftElement(L=float(ly["lens"][i]), idl=float(b[i]), odl=float(d[i]), material=mat,
                             shear_effects=ly.get("shear", True), rotary_inertia=True, gyroscopic=True,
                             shear_method_calc="cowper")
             for i in range(n)]
    disks = [rs.DiskElement(n=ly["jd"], m=ly["m"], Id=ly["Id"], Ip=ly["Ip"])] if ly["m"] > 0 else []
    kb = ly["kb"] if ly["kb"] > 0 else rigid_stiffness(ly)
    brg = [rs.BearingElement(n=int(j), kxx=kb, kyy=kb, cxx=0) for j in ly.get("bearings", (0, ly["jb"]))]
    return rs.Rotor(shaft, disks, brg)


def _ross_lateral(mod):
    """Frequencies (rad/s) and whirl directions (+1 / -1) of the bending modes of a ROSS modal result, ascending.
    ROSS's nodes have six unknowns (x, y, z, two slopes, twist): the axial and torsional modes are not bending modes.
    Until 2026-12-25 they were counted as backward whirl, which gave short thick shafts a wrong second frequency. The
    direction comes from the whole mode shape (y follows x: forward); ROSS's own label turns to "mixed" when a single
    node hardly moves, for example the middle of the second mode."""
    lam, v = np.asarray(mod.evalues), np.asarray(mod.evectors)[:mod.ndof]
    # without damping every whirl is purely imaginary; the synchronous analysis also has real pairs (no critical speed):
    # a thin wide disk resists tilting more by its spin than by its own inertia
    i = np.nonzero(lam.imag > 1e-3 * np.abs(lam))[0]
    lam, v = lam.imag[i], v[:, i]
    x, y = v[0::6], v[1::6]
    size = [np.sum(np.abs(v[k::6]) ** 2, axis=0) for k in range(6)]
    bend = size[0] + size[1] + size[3] + size[4] > size[2] + size[5]
    if not np.any(bend):
        raise RuntimeError(f"ROSS gave no bending mode ({len(i)} vibrations in {np.size(mod.evalues)} eigenvalues of "
                           f"{mod.ndof} unknowns; parts x, y, z, slopes, twist: {[float(np.sum(q)) for q in size]})")
    s = np.sum(np.imag(np.conj(x) * y), axis=0)
    f, dr = lam[bend], np.where(s[bend] < 0, 1, -1)
    o = np.argsort(f)
    return f[o], dr[o]


def ross_whirl(rot, speed, nmodes=6):
    """ROSS modal analysis at a speed: frequencies (rad/s) and directions (+1 forward, -1 backward) of the lowest nmodes
    of each direction. sparse=None: every eigenvalue, unfiltered (num_modes then only sets how many mode pictures ROSS
    prepares). ROSS's default looks for the few eigenvalues closest to 1 rad/s: those are the shaft's free turning and
    sliding, not its bending (2026-12-25)."""
    f, dr = split_degenerate(*_ross_lateral(rot.run_modal(speed=float(speed), num_modes=2, sparse=None)))
    keep = np.sort(np.r_[np.nonzero(dr > 0)[0][:nmodes], np.nonzero(dr < 0)[0][:nmodes]])
    return f[keep], dr[keep]


def ross_criticals(rot, nmodes=4):
    """(forward, backward) critical speeds (rad/s): the forward ones from ROSS's synchronous analysis (it takes the
    gyroscopic terms into the mass matrix), the first backward one from the Campbell lines."""
    f = _ross_lateral(rot.run_modal(speed=0.0, num_modes=2, synchronous=True))[0]
    return [float(x) for x in f[0::2][:nmodes]], [float(backward_critical(lambda s: ross_whirl(rot, s)))]


if __name__ == "__main__":
    _child()
