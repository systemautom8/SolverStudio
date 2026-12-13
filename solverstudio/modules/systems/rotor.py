"""Rotor dynamics with bearings and speed: whirl frequencies vs speed (Campbell diagram) and critical speeds
(close-out B13, user 2026-12-10: "Rotor speed sweep with bearings").

Model (both solvers): a round steel shaft (Euler-Bernoulli bending in two planes; the shaft's own rotary inertia and
gyroscopic effect are left out - slender shaft), a rigid thin disk (mass m, diametral inertia Id = m r^2 / 4, polar
inertia Ip = m r^2 / 2, with its gyroscopic coupling Ip * speed), two isotropic bearings of stiffness k (0 = rigid:
the shaft is pinned there) at x = 0 and x = L - overhang. The disk sits half way between the bearings, or - with an
overhang - at the free end of the shaft. Bearing damping is not modelled.

Solvers:
  * own finite elements (written for this app): 4 DOF per node (two deflections, two slopes), consistent mass,
    disk gyroscopic matrix, state-space eigenvalues; forward / backward whirl from the orbit of the mode shape;
  * ROSS 3.0 (Petrobras/UFRJ rotor-dynamics package) with the same model settings.
Exact (massless shaft): the disk's flexibility coefficients (deflection / slope under force / moment, overhanging or
simply supported beam plus the bearing springs) give a quartic for the whirl frequency at any speed and a quadratic
for the forward synchronous critical speeds (tests/bench_rotor_bearings.py).
"""
from __future__ import annotations

import math

import numpy as np

RPM = 2 * math.pi / 60.0


# ------------------------------------------------------------------ inputs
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
    r = float(p["disk_d_mm"]) / 2000.0
    m = float(p["disk_kg"])
    return dict(L=L, a=a, ov=ov, lens=np.array(lens), jb=jb, jd=jd, m=m, Id=m * r * r / 4.0, Ip=m * r * r / 2.0,
                d=float(p["d_mm"]) / 1000.0, E=float(p["E_GPa"]) * 1e9, rho=float(p["rho"]),
                kb=float(p.get("bearing_kN_mm", 0.0)) * 1e6)


# ------------------------------------------------------------------ exact (massless shaft)
def flexibility(ly):
    """(a11, a12, a22) at the disk: deflection / slope per unit force / moment, shaft + bearing springs."""
    EI = ly["E"] * math.pi * ly["d"] ** 4 / 64.0
    a, b, k = ly["a"], ly["ov"], ly["kb"]
    if b > 0:                                          # overhanging beam, load at the free end
        a11, a12, a22 = b * b * (a + b) / (3 * EI), b * (2 * a + 3 * b) / (6 * EI), (a + 3 * b) / (3 * EI)
        if k > 0:
            L = a + b
            a11 += (b / a) ** 2 / k + (L / a) ** 2 / k          # u1 = -F b/(a k), u2 = F L/(a k) -> u(L)
            a12 += b / (a * a * k) + L / (a * a * k)
            a22 += 2.0 / (a * a * k)
    else:                                              # simply supported, load at mid-span
        a11, a12, a22 = a ** 3 / (48 * EI), 0.0, a / (12 * EI)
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
def fe_matrices(ly):
    """M, G (per unit speed), K and the kept DOFs. Node DOFs: v, dv/dx, w, dw/dx."""
    d, E, rho = ly["d"], ly["E"], ly["rho"]
    A, I = math.pi * d * d / 4.0, math.pi * d ** 4 / 64.0
    n = len(ly["lens"])
    N = 4 * (n + 1)
    M, K, G = np.zeros((N, N)), np.zeros((N, N)), np.zeros((N, N))
    for e, le in enumerate(ly["lens"]):
        k = E * I / le ** 3 * np.array([[12, 6 * le, -12, 6 * le], [6 * le, 4 * le ** 2, -6 * le, 2 * le ** 2],
                                        [-12, -6 * le, 12, -6 * le], [6 * le, 2 * le ** 2, -6 * le, 4 * le ** 2]])
        m = rho * A * le / 420 * np.array([[156, 22 * le, 54, -13 * le], [22 * le, 4 * le ** 2, 13 * le, -3 * le ** 2],
                                           [54, 13 * le, 156, -22 * le], [-13 * le, -3 * le ** 2, -22 * le, 4 * le ** 2]])
        for off in (0, 2):                             # plane x-y (v, dv/dx) and plane x-z (w, dw/dx)
            idx = np.array([4 * e + off, 4 * e + off + 1, 4 * e + 4 + off, 4 * e + 5 + off])
            K[np.ix_(idx, idx)] += k
            M[np.ix_(idx, idx)] += m
    j = ly["jd"]
    if ly["m"] > 0:
        M[4 * j, 4 * j] += ly["m"]
        M[4 * j + 2, 4 * j + 2] += ly["m"]
        M[4 * j + 1, 4 * j + 1] += ly["Id"]
        M[4 * j + 3, 4 * j + 3] += ly["Id"]
        # spin about +x: moment on slope a (= dv/dx) is Id a'' + Ip W b', on b (= dw/dx) Id b'' - Ip W a'
        G[4 * j + 1, 4 * j + 3] += ly["Ip"]
        G[4 * j + 3, 4 * j + 1] -= ly["Ip"]
    fixed = []
    for jb in (0, ly["jb"]):
        if ly["kb"] > 0:
            K[4 * jb, 4 * jb] += ly["kb"]
            K[4 * jb + 2, 4 * jb + 2] += ly["kb"]
        else:
            fixed += [4 * jb, 4 * jb + 2]
    keep = np.array([i for i in range(N) if i not in fixed])
    return M[np.ix_(keep, keep)], G[np.ix_(keep, keep)], K[np.ix_(keep, keep)], keep


def fe_whirl(ly, speed, nmodes=6, mats=None):
    """Whirl frequencies (rad/s) and directions (+1 forward, -1 backward) of the lowest nmodes at a speed."""
    from scipy.linalg import eig, solve
    M, G, K, keep = mats or fe_matrices(ly)
    n = M.shape[0]
    MinvK = solve(M, K)
    MinvG = solve(M, G)
    A = np.block([[np.zeros((n, n)), np.eye(n)], [-MinvK, -speed * MinvG]])
    lam, vec = eig(A)
    sel = np.nonzero(lam.imag > 1e-9)[0]
    order = sel[np.argsort(lam.imag[sel])][:nmodes]
    freqs, dirs = [], []
    for i in order:
        q = vec[:n, i]
        v = np.zeros(int(keep.max()) + 4, complex)
        v[keep] = q
        V, W = v[0::4], v[2::4]
        jmax = int(np.argmax(np.abs(V) + np.abs(W)))
        s = float(np.imag(np.conj(V[jmax]) * W[jmax]))
        freqs.append(float(lam[i].imag))
        dirs.append(1 if s < 0 else -1)                # forward circular whirl: w = Re(-i e^{i w t}) relative to v
    return split_degenerate(freqs, dirs)


def fe_rest(ly):
    """Distinct natural frequencies at rest (Hz) - every bending frequency appears in both planes."""
    from scipy.linalg import eigh
    M, _G, K, _keep = fe_matrices(ly)
    w = np.sqrt(np.maximum(eigh(K, M, eigvals_only=True), 0.0))
    return w[0::2] / (2 * math.pi)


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


# ------------------------------------------------------------------ one solver's sweep
def sweep(name, p, whirl_at):
    """At-rest frequencies (Hz), the Campbell diagram and the forward critical speeds from whirl_at(speed)."""
    f0, _d0 = whirl_at(0.0)
    rest = np.sort(f0)[0::2] / (2 * math.pi)            # every bending frequency appears twice at rest
    smax = max(float(p.get("speed_max_rpm", 20000.0)), 1.0) * RPM
    speeds = np.linspace(1e-3 * smax, smax, 21)
    F, B = campbell(whirl_at, speeds, nmodes=4)
    crit = criticals(whirl_at, smax, samples=25)
    out = {"name": name, "f1": float(rest[0]), "f2": float(rest[1]),
           "_campbell": {"rpm": (speeds / RPM).tolist(), "forward_hz": (F / (2 * math.pi)).tolist(),
                         "backward_hz": (B / (2 * math.pi)).tolist(), "critical_rpm": [c / RPM for c in crit]}}
    if crit:
        out["Nc1"] = float(crit[0] / RPM)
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
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    from ...core import runctl              # inside a run: Stop ends the child too
    r = runctl.run([sys.executable, "-m", "solverstudio.modules.systems.rotor"], input=json.dumps(p),
                   capture_output=True, text=True, cwd=root, creationflags=flags)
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
    print(json.dumps(sweep("ROSS 3.0", p, lambda s: ross_whirl(rot, s))), flush=True)


# ------------------------------------------------------------------ ROSS
def ross_rotor(ly):
    import warnings
    warnings.filterwarnings("ignore")
    import ross as rs
    steel = rs.Material(name="Steel_ss", rho=ly["rho"], E=ly["E"], G_s=ly["E"] / (2 * 1.3))
    shaft = [rs.ShaftElement(L=float(le), idl=0.0, odl=ly["d"], material=steel, shear_effects=False,
                             rotary_inertia=False, gyroscopic=False) for le in ly["lens"]]
    disks = [rs.DiskElement(n=ly["jd"], m=ly["m"], Id=ly["Id"], Ip=ly["Ip"])] if ly["m"] > 0 else []
    kb = ly["kb"] if ly["kb"] > 0 else 1e13            # rigid: a bearing far stiffer than the shaft
    brg = [rs.BearingElement(n=0, kxx=kb, kyy=kb, cxx=0), rs.BearingElement(n=ly["jb"], kxx=kb, kyy=kb, cxx=0)]
    return rs.Rotor(shaft, disks, brg)


def ross_whirl(rot, speed, nmodes=6):
    """ROSS modal analysis at a speed: frequencies (rad/s) and directions (+1 forward, -1 backward)."""
    mod = rot.run_modal(speed=float(speed), num_modes=2 * nmodes + 4)
    wd = np.asarray(mod.wd, float)
    wh = np.asarray(mod.whirl_values(), float) if callable(getattr(mod, "whirl_values", None)) else \
        np.asarray(getattr(mod, "whirl_values"), float)
    keep = wd > 1e-6
    wd, wh = wd[keep], wh[keep]
    # ROSS's whirl value: 0 = forward, 1 = backward (0.5 = mixed, not expected for an isotropic rotor) - read off
    # against the exact overhung-disk solution in tests/bench_rotor_bearings.py (the opposite reading swaps them)
    dirs = np.where(wh < 0.5, 1, -1)
    o = np.argsort(wd)[:nmodes]
    return split_degenerate(wd[o], dirs[o])


if __name__ == "__main__":
    _child()
