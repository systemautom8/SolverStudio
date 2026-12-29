"""Composite damage through the study's own path (composite_damage.issues / run / numbers, what the window calls)
against hand formulas, printed worked examples and measured laminates. Every reference is worked out in this file or
copied from the cited page - nothing is taken from clt.py, whose ply law the scikit-fem solver uses. Both solvers
(scikit-fem, FEniCSx) are judged one by one.  Limits and their reasons were written down before the first run
(2026-12-25).

    python tests/bench_damage_ref.py                  the refusals and the short cases (F R0-R2 R4 R5 R11 R12)
    python tests/bench_damage_ref.py R6 R7 R8 R10     by name;  R3 = measured laminates, R9 / R9L = open hole (long)

F   What must be refused before a run, in words that name the way out: the laminate coupon on a dome layup, on a plate
    with a hole or a pocket and for a layup that bends; a Force on a cut edge of soft and stiff plies under load
    control; 4-node elements in a part; too large a viscosity; Puck with continuum damage. And what must stay allowed:
    the plain block, a round plate, a [45/-45]s edge.
R0  The ply laws of the two solvers alone (scikit-fem uses clt.py, FEniCSx its own): 4000 random stress states against
    the hand formulas of Hashin [A] and Puck [B], carbon and glass, 1e-9 (closed formulas, only round-off).
R1  One ply under combined stress, laminate coupon, ply discount: the load factor of the first failure, its mode and the
    ultimate, 0.1 %: the stress is uniform, so the exact field lies in the element's space on any mesh and only solver
    tolerances are left. Hashin [A]: fibre tension with and without the shear term alpha, matrix tension and compression
    with shear, S_T typed / from S23 / Yc/2 (fibre compression: R4; shear alone: R2, R5). Puck [B]: modes A, B, C with
    the slopes of carbon and of glass.
R2  [0/90/0] laminate, plies of 5 mm, E1 181, E2 10.3, G12 7.17 GPa, nu12 0.28, strengths 1500/1500/40/246/68 MPa: the
    worked example of METU ME451 [C]: ply stresses per Nx 97.26393020 / 1.313132561 (0 deg) and -2.626265123 /
    5.472139550 MPa per MPa m (90 deg); after a cooling of 75 degC the 90 deg ply holds 16.17683086 MPa across its
    fibres. With Hashin's matrix tension the first ply fails at 40 / 5.472139550 = 7.309755 MPa m, cured at (40 -
    16.17683086) / 5.472139550 = 4.353537 MPa m; the last ply at 15.0 MPa m (file 7.2). Plus [0/90]s and [45/-45]s in
    pure shear Nxy by hand. 0.1 % as R1 (the printed numbers have ten digits). And glass [0/90]s under Nx = Ny, where
    every matrix cracks and the fibres alone carry the rest: 2 t Xt (netting analysis).
R3  Measured laminates of IM7/8552, coupon with ply discount and the unidirectional properties measured with them:
    tension of the quasi-isotropic [45/0/-45/90]2s (721.9 MPa), of the hard [50/40/10] laminate (1210.7), of the
    thin-ply quasi-isotropic [45/0/-45/90]4s (932.2), compression of the two quasi-isotropic ones (600.2, 786.7) and of
    the thin-ply cross-ply (886.7) [D]; tension of [90/0/+-45]3s with in-situ strengths (845.1) [E]. Limit 15 %: twice
    the scatter of the measured fibre strength (5.8 % in [E]) is 11.6 %, the rest is the scatter of the laminate tests.
    A laminate outside it stays in as FAIL (two of the seven: the quasi-isotropic one in tension, 15.5 % too strong, and
    the thin-ply one in compression, 18.5 % too weak, see `known` there).
R4  Displacement control through the study's own fixtures: a [0/90]s strip of IM7/8552, 8 x 2 x 1 mm, sides on rollers,
    pulled (with and without a given end) and pressed by its Force face, and cured (-155 degC). Hand solution: every ply
    has the uniform strain of the strip and none across it. First ply, ultimate load, displacement there, the whole
    load-displacement curve and the damage of each ply; 0.1 % as R1. A one-ply bar under a real Force in load control:
    Xt A and Xc A.
R5  Continuum damage of a [0/90]s laminate with nu12 = 0: the plies do not disturb each other and the whole curve is a
    hand formula: first ply, ultimate and the strain there with 5 and with 50 increments, 0.5 % (the ultimate is found
    between two increments), and the curve far past the peak, for IM7-8552 and for T300 with their printed energies. One
    ply in pure shear and in tension with shear: strength and energy with elements below and above the size the fracture
    energy allows (0.5 % / 1 %, as D4 of bench_composite_damage.py). Runs that end too early must say so. The viscous
    part of the peak load is measured and a large one is no solution.
R6  A wound tube [90/0/90], bore 20 mm, plies of 1 mm, under internal pressure, load control: the first-ply pressure and
    the bore's displacement from the exact layered solution (each ply: u = A r^k + B r^-k), on two meshes. 2 %: the hoop
    stress changes by some 10 % through one ply, an element across half a ply must get a fifth of that right.
R7  A [90/0]s plate, 1 mm thick, span 40 mm, bent by pressure, load control: the first-ply pressure from the exact
    elasticity solution of cylindrical bending (Pagano's problem [F] as a Fourier series of the uniform load), 10-node
    elements on two meshes, 2 % on the finer one. 4-node elements are run too, to measure why the study refuses them.
R8  A one-ply bar with two slots is pulled apart across the fibres (continuum damage, automatic characteristic length):
    the work done = fracture energy x area between the slots, on a coarse, a fine and a flat mesh (thin plies). 20 %: a
    strength goes with the root of the energy, so this is 10 % in strength, the scatter of measured fracture energies (9
    % for G2+ in [E], Table 3).
R9  Open-hole tension, IM7/8552, hole 6 mm, width 36 mm, measured 438.7 MPa [E], through the window's 3-D path: ply
    discount and continuum damage, each with 8 and with 16 elements around the hole (R9L: 32, long). 15 % as R3. It also
    measures how much the ultimate load moves with the elements.
R10 Curing of a clamped strip: one ply with nu = 0, one end Fixed, the other moved. It cures free, so without stress,
    and the first ply fails at Yt / E2 x length; 0.1 % as R1.
R11 The presets of the Damage panel against the printed tables: fracture energies of IM7-8552 [E, Tables 3 and 5] and
    T300 [G, Table 3], thermal expansion and temperature change [E, p. 5].
R12 The Mesh Convergence Check of the results on a [0/90]s strip: the ultimate load is the same on its three meshes, 0.1
    % as R1; a run that ends before the ultimate load must be called unfinished, not converged.

[A] Hashin 1980 as printed in the Abaqus manual, "Damage initiation for fiber-reinforced composites",
    https://docs.software.vt.edu/abaqusv2025/English/SIMACAEMATRefMap/simamat-c-damageinitfibercomposite.htm (opened)
[B] Puck's plane-stress modes and slopes, Altair HyperWorks help "Puck Criteria (2D)",
    https://help.altair.com/hwdesktop/hwx/topics/panels/result_math_composites_operators_puck_criteria_r.htm (opened):
    carbon 0.35 / 0.30, glass 0.30 / 0.25, otherwise 0.30 / 0.20
[C] S. Dag, ME 451 Introduction to Composite Structures, METU, https://users.metu.edu.tr/sdag/ME451/File_7_1.pdf, _7_2,
    _7_3 (opened)
[D] A. Lovejoy et al., "Characterization of IM7/8552 Thin-ply and Hybrid Thin-ply Composites", NASA, 2020, Tables 3 to
    7, pp. 8-9, https://ntrs.nasa.gov/citations/20200002400 (opened)
[E] P. Camanho, P. Maimi, C. Davila, "Prediction of size effects in notched laminates using continuum damage mechanics",
    Compos. Sci. Technol. 67 (2007), NASA preprint, https://ntrs.nasa.gov/citations/20070035071 (opened), Tables 1-5, 7,
    pp. 4-6
[F] N. Pagano, "Exact solutions for composite laminates in cylindrical bending", J. Compos. Mater. 3 (1969): the
    equations are derived again below (state vector of one harmonic), the paper itself was not opened
[G] P. Maimi, P. Camanho, J. Mayugo, C. Davila, NASA/TM-2006-214282, https://ntrs.nasa.gov/citations/20060008658
    (opened)
"""

import dataclasses
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, laminate, composite_damage as cdm  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "damage_ref")
MAT = materials.Material("carrier", 1600.0, 100.0, 0.3, 0, 0, 0).to_dict()
# IM7/8552 with its unidirectional strengths [E, Tables 1 and 2]; E3 = E2, G13 = G12, nu13 = nu12, nu23 0.45
IM7 = dict(
    E1=171.42,
    E2=9.08,
    E3=9.08,
    nu12=0.32,
    nu13=0.32,
    nu23=0.45,
    G12=5.29,
    G13=5.29,
    G23=9.08 / 2.9,
    Xt=2326.2,
    Xc=1200.1,
    Yt=62.3,
    Yc=199.8,
    S12=92.3,
    S23=0.0,
)
IM7_G = dict(Gft=81.5, Gfc=106.3, Gmt=0.2774, Gmc=0.7879)
# a second fibre with the energies of the panel's other preset ([G] Table 3); nu 0 for the hand formula of R5
T300 = dict(E1=138.0, E2=11.0, E3=11.0, nu12=0.0, nu13=0.0, nu23=0.0, G12=5.5, G13=5.5, G23=5.5)
T300.update(Xt=1500.0, Xc=900.0, Yt=27.0, Yc=200.0, S12=80.0, S23=0.0)
T300_G = dict(Gft=89.83, Gfc=78.27, Gmt=0.23, Gmc=0.76)
# E-glass / epoxy, round numbers of the usual size (only the slopes of Puck's criterion are looked at)
GLASS = dict(
    E1=45.0,
    E2=12.0,
    E3=12.0,
    nu12=0.28,
    nu13=0.28,
    nu23=0.4,
    G12=5.0,
    G13=5.0,
    G23=12 / 2.8,
    Xt=1100.0,
    Xc=700.0,
    Yt=40.0,
    Yc=140.0,
    S12=70.0,
    S23=0.0,
)
METU = dict(
    E1=181.0,
    E2=10.3,
    E3=10.3,
    nu12=0.28,
    nu13=0.28,
    nu23=0.4,
    G12=7.17,
    G13=7.17,
    G23=10.3 / 2.8,
    Xt=1500.0,
    Xc=1500.0,
    Yt=40.0,
    Yc=246.0,
    S12=68.0,
    S23=0.0,
)
CURE = dict(dT=-155.0, cte1=-5.5, cte2=25.8)  # [E, p. 5]
MODES = ("fibre tension", "fibre compression", "matrix tension", "matrix compression")
ok = True
DONE = []
MESHES = {}  # a part used by several cases is meshed once


def check(tag, good, text, known=""):
    """known: why a benchmark fails that nobody can repair at the moment. It stays a FAIL in the print-out, with its
    numbers, but does not hide a new failure behind it (run_all.py passes lines with "known open item")."""
    global ok
    ok &= bool(good) or bool(known)
    DONE.append((tag, bool(good), text, known))
    print(
        f"{tag} {text}  {'PASS' if good else 'FAIL'}{f' (known open item: {known})' if known and not good else ''}",
        flush=True,
    )
    return bool(good)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


# ------------------------------------------------------------------------------------------ hand formulas
def Qply(m, fibre=True, matrix=True):
    """Plane-stress stiffness (MPa) of a ply in its own axes; a failed fibre takes E1 and G12 away, a failed matrix E2
    and G12 (nothing left but a millionth)."""
    a, b = (1.0 if fibre else 1e-6), (1.0 if matrix else 1e-6)
    E1, E2, G, n = m["E1"] * 1e3, m["E2"] * 1e3, m["G12"] * 1e3, m["nu12"]
    S = np.array([[1 / (a * E1), -n / E1, 0], [-n / E1, 1 / (b * E2), 0], [0, 0, 1 / (min(a, b) * G)]])
    return np.linalg.inv(S)


def turn(deg):
    """Strains (ex, ey, gxy) of the laminate -> (e1, e2, g12) of a ply at that angle."""
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return np.array([[c * c, s * s, s * c], [s * s, c * c, -s * c], [-2 * s * c, 2 * s * c, c * c - s * s]])


def hashin_reach(sa, sb, m, x0=0.0, alpha=0.0, ST=None):
    """The smallest x >= x0 at which the stress sa + x sb of a ply reaches Hashin's criterion [A], and the mode: each
    mode is a quadratic in x, valid where its stress has the right sign."""
    ST = ST or m["Yc"] / 2
    S = m["S12"]
    a, b = (
        np.where(np.abs(q) < 1e-9 * np.abs(q).max(), 0.0, q) for q in (np.asarray(sa, float), np.asarray(sb, float))
    )
    k = m["Yc"] / (2 * ST)
    modes = [
        (
            (b[0] / m["Xt"]) ** 2 + alpha * (b[2] / S) ** 2,
            2 * (a[0] * b[0] / m["Xt"] ** 2 + alpha * a[2] * b[2] / S**2),
            (a[0] / m["Xt"]) ** 2 + alpha * (a[2] / S) ** 2,
            0,
            1,
        ),
        ((b[0] / m["Xc"]) ** 2, 2 * a[0] * b[0] / m["Xc"] ** 2, (a[0] / m["Xc"]) ** 2, 0, -1),
        (
            (b[1] / m["Yt"]) ** 2 + (b[2] / S) ** 2,
            2 * (a[1] * b[1] / m["Yt"] ** 2 + a[2] * b[2] / S**2),
            (a[1] / m["Yt"]) ** 2 + (a[2] / S) ** 2,
            1,
            1,
        ),
        (
            (b[1] / (2 * ST)) ** 2 + (b[2] / S) ** 2,
            2 * a[1] * b[1] / (2 * ST) ** 2 + 2 * a[2] * b[2] / S**2 + (k * k - 1) * b[1] / m["Yc"],
            (a[1] / (2 * ST)) ** 2 + (a[2] / S) ** 2 + (k * k - 1) * a[1] / m["Yc"],
            1,
            -1,
        ),
    ]
    best = (math.inf, None)
    for j, (A, B, C, c, sign) in enumerate(modes):
        roots = []
        if A > 0 and B * B - 4 * A * (C - 1) >= 0:
            q = math.sqrt(B * B - 4 * A * (C - 1))
            roots = [(-B - q) / (2 * A), (-B + q) / (2 * A)]
        here = a[c] + x0 * b[c]
        if A * x0 * x0 + B * x0 + C >= 1 and here * sign > 0:
            roots.append(x0)
        for x in roots:
            v = a[c] + x * b[c]
            if x >= x0 and (v * sign > 0 or (v == 0 and sign > 0)) and x < best[0]:
                best = (x, j)
    return best


def hand_laminate(m, plies, N, dT=0.0, a1=0.0, a2=0.0, alpha=0.0):
    """Ply discount of a flat laminate under x N by classical lamination theory, written out for this test: the failures
    [(x, ply, mode)], the first and the largest x."""
    n = len(plies)
    fib, mat = [True] * n, [True] * n
    T = [turn(a) for _t, a in plies]
    eT = np.array([a1 * dT, a2 * dT, 0.0]) * 1e-6
    x, seq, first = 0.0, [], None
    size0 = None
    for _ in range(4 * n):
        Q = [Qply(m, f, g) for f, g in zip(fib, mat)]
        A = sum(t * Ti.T @ q @ Ti for (t, _a), Ti, q in zip(plies, T, Q))
        e1 = np.linalg.solve(A, np.asarray(N, float))
        e0 = np.linalg.solve(A, sum(t * Ti.T @ q @ eT for (t, _a), Ti, q in zip(plies, T, Q)))
        size0 = size0 or np.linalg.norm(e1)
        if np.linalg.norm(e1) > 1e3 * size0:
            break
        hits = []
        for k in range(n):
            # the stress in what is left of the ply: its true stress over the remaining share of each stiffness
            left = np.array([1.0 if fib[k] else 1e-6, 1.0 if mat[k] else 1e-6, 1.0 if fib[k] and mat[k] else 1e-6])
            sa, sb = Q[k] @ (T[k] @ e0 - eT) / left, Q[k] @ (T[k] @ e1) / left
            mk = dict(m)
            if not fib[k]:
                mk.update(Xt=1e30, Xc=1e30)
            if not mat[k]:
                mk.update(Yt=1e30, Yc=1e30, S12=1e30)
            hits.append((*hashin_reach(sa, sb, mk, x, alpha, m["Yc"] / 2 if mat[k] else 1e30), k))
        xn = min(h[0] for h in hits)
        if not math.isfinite(xn):
            break
        x = max(x, xn)
        first = first or x
        for xk, j, k in hits:
            if xk <= x * (1 + 1e-9):
                seq.append((x, k, j))
                if j < 2:
                    fib[k] = False
                else:
                    mat[k] = False
    return seq, first, max(s[0] for s in seq)


def hand_strip(m, plies, b, dT, sign):
    """A strip of width b pulled (sign 1) or pressed (-1) along x between rollers on its sides: the strain e along x is
    the same in every ply and nothing stretches across, so each ply fails at a strain of its own. Returns the failures
    [(strain from the cured, unloaded strip, ply, mode)] and the corners of the load-displacement line [(strain, load
    just before, load just after, [fibre, matrix] damage of the plies)]."""
    eT = np.array([CURE["cte1"], CURE["cte2"], 0.0]) * 1e-6 * dT
    n = len(plies)
    fib, mat = [True] * n, [True] * n
    T = [turn(a)[:, 0] for _t, a in plies]  # ply strains per unit strain along x

    def load(e):
        return sum(th * b * T[k] @ Qply(m, fib[k], mat[k]) @ (T[k] * e - eT) for k, (th, _a) in enumerate(plies))

    e0 = -load(0.0) / (load(1.0) - load(0.0))
    x, fails, corners = 0.0, [], []
    for _ in range(2 * n):
        hits = []
        for k in range(n):
            left = np.array([1.0 if fib[k] else 1e-6, 1.0 if mat[k] else 1e-6, 1.0 if fib[k] and mat[k] else 1e-6])
            q = Qply(m, fib[k], mat[k])
            mk = dict(
                m, **({} if fib[k] else dict(Xt=1e30, Xc=1e30)), **({} if mat[k] else dict(Yt=1e30, Yc=1e30, S12=1e30))
            )
            hits.append(
                (
                    *hashin_reach(
                        q @ (T[k] * e0 - eT) / left, sign * q @ T[k] / left, mk, x, ST=m["Yc"] / 2 if mat[k] else 1e30
                    ),
                    k,
                )
            )
        x = min(h[0] for h in hits)
        if not math.isfinite(x) or (fails and x > 100 * fails[0][0]):  # nothing holds any more
            break
        before = abs(load(e0 + sign * x))
        for xk, jm, k in hits:
            if xk <= x * (1 + 1e-9):
                fails.append((x, k, jm))
                if jm < 2:
                    fib[k] = False
                else:
                    mat[k] = False
        corners.append((x, before, abs(load(e0 + sign * x)), [[float(not f), float(not g)] for f, g in zip(fib, mat)]))
    return fails, corners


def puck(s, m, pt, pc):
    """Puck's inter-fibre stress exposure [B] and its mode for (s1, s2, t12)."""
    _s1, s2, t = s
    S, Yt, Yc = m["S12"], m["Yt"], m["Yc"]
    if s2 >= 0:
        return math.sqrt((t / S) ** 2 + ((1 - pt * Yt / S) * s2 / Yt) ** 2) + pt * s2 / S, "A"
    RA = S / (2 * pc) * (math.sqrt(1 + 2 * pc * Yc / S) - 1)
    pn = pc * RA / S
    tc = S * math.sqrt(1 + 2 * pn)
    if abs(s2 / t) <= RA / tc:
        return (math.sqrt(t * t + (pc * s2) ** 2) + pc * s2) / S, "B"
    return ((t / (2 * (1 + pn) * S)) ** 2 + (s2 / Yc) ** 2) * Yc / -s2, "C"


# ------------------------------------------------------------------------------------------ parts and runs
def names(which):
    return [n for n in cdm.available() if not which or n in which]


def block(o, plies, dims, size, tag, order=1, step=None, circle=12, smallest=0.4):
    """A flat laminate (box dims, or a STEP file) meshed the way the window does -> (ortho dict, tessellation, mesh).
    circle: elements per full circle at round faces; smallest: smallest element / size (both as in the Mesh panel)."""
    geo = (
        {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
        if step
        else {"kind": "box", "path": "", "dims": dict(zip("xyz", dims)), "scale_to_mm": 1.0}
    )
    oo = dict(o, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[list(x) for x in plies])
    key = repr((geo, oo["layup"], size, order, circle, smallest))
    if key not in MESHES:
        d = os.path.join(OUT, tag)
        tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(d, "geometry"))
        MESHES[key] = tess, mesher.run_mesher(
            laminate.geometry_with_layup(geo, oo, tess.nodes),
            "mesh2" if order == 2 else "mesh",
            size,
            smallest,
            os.path.join(d, "mesh"),
            curvature=circle,
        )
    return (oo, *MESHES[key])


def study(o, damage, fixtures=(), loads=(), quadratic=True):
    return model.StructStudy(
        name="damage",
        type="composite_damage",
        material=MAT,
        ortho=o,
        damage=damage,
        fixtures=list(fixtures),
        loads=list(loads),
        quadratic=quadratic,
    )


def run(st, m, tag, which):
    """Both solvers -> {name: (numbers, result)}; a refusal or a crash is a FAIL line."""
    probs = cdm.issues(st, m)
    if probs:
        check(tag, False, "refused: " + " | ".join(probs))
        return {}
    got = {}
    for n in names(which):
        t = time.time()
        try:
            r = cdm.run(n, st, m, os.path.join(OUT, tag, n))
        except Exception as e:  # noqa: BLE001
            check(tag, False, f"{n}: {type(e).__name__}: {str(e)[-300:]}")
            continue
        got[n] = (dict(cdm.numbers(r), s=time.time() - t), r)
    if len(got) < 2 and not which:
        check(tag, False, f"only {list(got)} ran, two solvers are required")
    return got


def coupon(o, plies, damage, tag, which, side=None, order=1):
    h = sum(t for t, _a in plies)
    side = side or max(2 * h / len(plies), h)
    oo, _tess, m = block(o, plies, (side, side, h), side, tag, order)
    return run(study(oo, dict(damage, control="coupon")), m, tag, which), m


# ------------------------------------------------------------------------------------------ F refusals
def make_step(path, build):
    import gmsh

    os.makedirs(os.path.dirname(path), exist_ok=True)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    build(gmsh.model.occ)
    gmsh.model.occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()
    return path


def refusals(_which):
    def ask(o, plies, damage, step=None, dims=(10, 10, 1), **kw):
        geo = (
            {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
            if step
            else {"kind": "box", "path": "", "dims": dict(zip("xyz", dims)), "scale_to_mm": 1.0}
        )
        d = os.path.join(OUT, "F", "mesh_" + os.path.basename(step or "box").split(".")[0])
        tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, d)
        oo = dict(dict(o, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[list(x) for x in plies]), **kw.pop("ortho", {}))
        return " | ".join(
            cdm.issues(study(oo, damage, **{k: (v(tess) if callable(v) else v) for k, v in kw.items()}), tess)
        )

    cross = [(0.25, 0), (0.25, 90), (0.25, 90), (0.25, 0)]
    cp = dict(method="discount", control="coupon", N=[100.0, 0, 0])
    p = lambda n: os.path.join(OUT, "F", n)  # noqa: E731

    def plate(cut=None, z=(0, 1)):
        def build(occ):
            b = occ.addBox(-5, -5, 0, 10, 10, 1)
            if cut == "hole":
                occ.cut([(3, b)], [(3, occ.addCylinder(1, 1, -1, 0, 0, 3, 0.5))])
            elif cut == "pocket":
                occ.cut([(3, b)], [(3, occ.addBox(-1, -1, 0.5, 2, 2, 1))])
            elif cut == "notch":
                occ.cut([(3, b)], [(3, occ.addBox(-0.2, 4, -1, 0.4, 2, 3))])

        return build

    for tag in ("hole", "pocket", "notch"):
        t = ask(IM7, cross, cp, step=make_step(p(f"{tag}.step"), plate(tag)))
        check(
            "F",
            "coupon" in t and "displacement control" in t,
            f"coupon on a plate with a {tag}: {t[:110] or 'NOT REFUSED'}",
        )
    t = ask(IM7, cross, cp, step=make_step(p("disc.step"), lambda occ: occ.addCylinder(0, 0, 0, 0, 0, 1, 5)))
    check("F", not t, f"coupon on a round plate stays allowed: {t or 'allowed'}")
    t = ask(IM7, cross, cp)
    check("F", not t, f"coupon on a plain block stays allowed: {t or 'allowed'}")
    for kind, dome in (("ellipsoid", dict(a=20.0, b=10.0)), ("torisphere", dict(a=20.0, R=40.0, r=4.0))):
        o = dict(dome=dome, layup_kind=kind, axis_point=[0, 0, 0], axis_dir=[0, 0, 1])
        t = ask(IM7, cross, cp, ortho=o)
        check("F", "flat layup" in t, f"coupon with a layup on a dome ({kind}): {t[:110] or 'NOT REFUSED'}")
    for lay, text in (([(0.5, 0), (0.5, 90)], "[0/90]"), ([(0.5, 45), (0.5, -45)], "[45/-45]")):
        t = ask(IM7, lay, cp)
        check("F", "mirror" in t, f"coupon of {text}, which bends when pulled: {t[:110] or 'NOT REFUSED'}")
    t = ask(IM7, [(0.5, 0), (0.25, 0), (0.25, 180)], cp)
    check("F", not t, f"coupon of one ply entered in three parts stays allowed: {t or 'allowed'}")
    hold = lambda g: [model.Fixture("fixed", [g.find_face([-5, 0, 0.5])])]  # noqa: E731
    pull = lambda g: [model.Load("force", [g.find_face([5, 0, 0.5])], 1000.0, [1.0, 0, 0])]  # noqa: E731
    push = lambda g: [model.Load("force", [g.find_face([0, 0, 1])], 1000.0, [0, 0, -1.0])]  # noqa: E731
    ld = dict(method="discount", control="load")
    t = ask(IM7, cross, ld, fixtures=hold, loads=pull)
    check(
        "F", "displacement control" in t, f"load control, Force on the cut edge of [0/90]s: {t[:110] or 'NOT REFUSED'}"
    )
    t = ask(IM7, [(0.25, 45), (0.25, -45), (0.25, -45), (0.25, 45)], ld, fixtures=hold, loads=pull)
    check("F", not t, f"load control, the same on [45/-45]s (equally stiff plies) stays allowed: {t or 'allowed'}")
    t = ask(IM7, cross, ld, fixtures=hold, loads=push)
    check("F", not t, f"load control, a Force on the top surface stays allowed: {t or 'allowed'}")
    cont = dict(IM7_G, method="cdm", control="coupon", N=[100.0, 0, 0])
    t = ask(IM7, cross, dict(cont, visc=0.03))
    check("F", "iscous" in t, f"viscosity 0.03: {t[:110] or 'NOT REFUSED'}")
    t = ask(IM7, cross, dict(cont, visc=0.001))
    check("F", not t, f"viscosity 0.001 stays allowed: {t or 'allowed'}")
    t = ask(IM7, cross, dict(cont, criterion="puck"))
    check("F", "Hashin" in t, f"Puck with continuum damage: {t[:110] or 'NOT REFUSED'}")
    disp = dict(control="disp", x_max=0.0)
    t = ask(IM7, cross, dict(disp, method="discount"), fixtures=hold, loads=pull)
    check("F", not t, f"displacement control until failure (0) with ply discount: {t[:110] or 'allowed'}")
    t = ask(IM7, cross, dict(IM7_G, **disp, method="cdm"), fixtures=hold, loads=pull)
    check("F", "largest displacement" in t, f"the same with continuum damage: {t[:110] or 'NOT REFUSED'}")
    t = ask(IM7, cross, dict(disp, method="discount"), fixtures=hold, loads=pull, quadratic=False)
    check("F", "10-node" in t, f"a part with 4-node elements: {t[:110] or 'NOT REFUSED'}")
    t = ask(IM7, cross, cp, quadratic=False)
    check("F", not t, f"a coupon with 4-node elements (uniform strain) stays allowed: {t or 'allowed'}")
    t = ask(dict(IM7, E2=0.0), cross, cp)
    check("F", bool(t), f"a ply without a stiffness E2: {t[:110] or 'NOT REFUSED'}")


# ------------------------------------------------------------------------------------------ R0 the ply laws alone
def r0(_which):
    from solverstudio.modules.structural import cd_fenicsx, clt

    s = np.random.default_rng(1).normal(size=(4000, 3)) * [1500, 120, 80]
    for m, fibre, slopes in ((IM7, "carbon", (0.35, 0.30)), (GLASS, "glass", (0.30, 0.25))):
        p = clt.ply_props(m, dict(alpha=0.4))
        own = cd_fenicsx.Ply(p)
        fibres = np.where(s[:, 0] > 0, s[:, 0] / m["Xt"], -s[:, 0] / m["Xc"])
        hand = {
            "hashin": np.array([hashin_reach((0, 0, 0), q, m, 0.0, 0.4)[0] for q in s]),
            "puck": 1 / np.maximum(fibres, [puck(q, m, *slopes)[0] for q in s]),
        }
        laws = {"hashin": own.lam_hashin, "puck": own.lam_puck}
        for crit, ref in hand.items():
            for n, lam in (("scikit-fem", clt.factors(s, p, crit)), ("FEniCSx", laws[crit](s))):
                off = np.abs(lam.min(axis=1) / ref - 1).max()
                check(
                    "R0",
                    off < 1e-9,
                    f"{crit:6s} {fibre:6s} ply law of {n:10s}: load factor of 4000 random stress "
                    f"states within {off:.1e} of the hand formula",
                )


# ------------------------------------------------------------------------------------------ R1 one ply
def r1(which):
    h = 0.5
    c, g = (0.35, 0.30), (0.30, 0.25)
    # (text, material, stress (s1, s2, t12), damage settings, expected mode or None, order of the elements)
    cases = [
        ("Hashin fibre tension, alpha 0", IM7, (1000, 0, 20), {}, 0, 1),
        ("Hashin fibre tension, alpha 1", IM7, (1000, 0, 20), dict(alpha=1.0), 0, 2),
        ("Hashin matrix tension + shear", IM7, (0, 40, 50), {}, 2, 2),
        ("Hashin matrix compression + shear, S_T = Yc/2", IM7, (0, -100, 50), {}, 3, 1),
        ("Hashin matrix compression + shear, S23 75.3", dict(IM7, S23=75.3), (0, -100, 50), {}, 3, 2),
        ("Hashin matrix compression + shear, S_T 60 typed", dict(IM7, S23=75.3), (0, -100, 50), dict(ST=60.0), 3, 1),
        ("Puck mode A, carbon", IM7, (0, 40, 50), c, 2, 1),
        ("Puck mode B, carbon", IM7, (0, -30, 80), c, 3, 2),
        ("Puck mode C, carbon", IM7, (0, -150, 60), c, 3, 1),
        ("Puck mode B, glass", GLASS, (0, -30, 60), g, 3, 1),
        ("Puck mode C, glass", GLASS, (0, -100, 40), g, 3, 2),
    ]
    for i, (text, m, s, opt, mode, order) in enumerate(cases):
        N = [x * h for x in s]
        dmg = dict(method="discount", N=N)
        if "Puck" in text:
            f, let = puck(s, m, *opt)
            other, _l = puck(s, m, *(g if opt == c else c))
            ref, note = 1 / f, f"mode {let} by hand; with the other fibre's slopes {1 / other:.5g}"
            assert let == text.split("mode ")[1][0]
            dmg["criterion"] = "puck"  # the slopes are left to the program (0)
        else:
            ref, j = hashin_reach((0, 0, 0), s, m, 0.0, opt.get("alpha", 0.0), opt.get("ST") or m["S23"] or m["Yc"] / 2)
            assert j == mode
            dmg.update(opt, criterion="hashin")
            note = MODES[j]
        got, _m = coupon(m, [(h, 0)], dmg, f"R1_{i}", which, order=order)
        k = int(np.argmax(np.abs(N)))
        for n, (v, r) in got.items():
            x = v["P_fpf"] / N[k]
            # nothing but the fibres can carry on after the first failure: with s2 or t12 on it, one ply fails for good
            last = v["P_ult"] / N[k]
            check(
                "R1",
                rel(x, ref) < 1e-3 and rel(last, ref) < 1e-3 and int(r.cdamage["fpf_mode"]) == mode,
                f"{text:47s} {n:10s}: {x:.6g} x the load, {MODES[int(r.cdamage['fpf_mode'])]}, ultimate {last:.6g} "
                f"(hand {ref:.6g}, {note}); {10 if order == 2 else 4}-node elements",
            )


# ------------------------------------------------------------------------------------------ R2 worked example, shear
def r2(which):
    lay = [(5.0, 0), (5.0, 90), (5.0, 0)]
    for dT, first in ((0.0, 40 / 5.472139550), (-75.0, (40 - 16.17683086) / 5.472139550)):
        seq, f0, l0 = hand_laminate(METU, lay, [1000.0, 0, 0], dT, 0.02, 22.5)  # Nx = 1 MPa m = 1000 N/mm
        assert rel(f0, first) < 1e-6 and rel(l0, 15.0) < 1e-6, (f0, first, l0)  # the hand path meets the print
        got, _m = coupon(
            METU,
            lay,
            dict(method="discount", N=[1000.0, 0, 0], dT=dT, cte1=0.02, cte2=22.5),
            f"R2_{abs(dT):.0f}",
            which,
            side=10.0,
            order=2 if dT else 1,
        )
        for n, (v, r) in got.items():
            k, j = int(r.cdamage["fpf_ply"]), int(r.cdamage["fpf_mode"])
            check(
                "R2",
                rel(v["P_fpf"] / 1000, first) < 1e-3 and rel(v["P_ult"] / 1000, 15.0) < 1e-3 and (k, j) == (1, 2),
                f"[0/90/0] METU, dT {dT:g} degC, {n:10s}: first ply {v['P_fpf'] / 1000:.6g} MPa m (print {first:.6g}) "
                f"in ply "
                f"{k + 1}, {MODES[j]}; ultimate {v['P_ult'] / 1000:.6g} (print 15)",
            )
    t = 0.25
    cross = [(t, 0), (t, 90), (t, 90), (t, 0)]
    for text, m, lay, N, net in (
        ("[0/90]s in shear", IM7, cross, [0, 0, 1.0], None),
        ("[45/-45]s in shear", IM7, [(t, 45), (t, -45), (t, -45), (t, 45)], [0, 0, 1.0], None),
        ("glass [0/90]s, Nx = Ny", GLASS, cross, [1.0, 1.0, 0], 2 * t * GLASS["Xt"]),
    ):
        seq, f0, l0 = hand_laminate(m, lay, N)
        # the matrix cracked in every ply: the fibres carry everything (netting analysis)
        assert net is None or rel(l0, net) < 1e-4, (l0, net)
        got, _m = coupon(
            m, lay, dict(method="discount", N=N), f"R2_{text[:5].strip('[]').replace('/', '_')}{lay[0][1]}", which
        )
        for n, (v, r) in got.items():
            k, j = int(r.cdamage["fpf_ply"]), int(r.cdamage["fpf_mode"])
            check(
                "R2",
                rel(v["P_fpf"], f0) < 1e-3 and rel(v["P_ult"], l0) < 1e-3 and (k, j) in [(q[1], q[2]) for q in seq[:4]],
                f"{text:22s} {n:10s}: first ply {v['P_fpf']:.6g} N/mm (hand {f0:.6g}) {MODES[j]}, ultimate "
                f"{v['P_ult']:.6g} "
                f"(hand {l0:.6g}{', the fibres alone' if net else ''})",
            )


# ------------------------------------------------------------------------------------------ R3 measured laminates
def r3(which):
    ksi, Msi = 6.894757, 6.894757  # MPa per ksi, GPa per Msi
    fill = dict(nu23=0.45, S23=0.0)

    def data(E1, nu, Xt, E2, Yt, G, S, Xc, Yc):
        o = dict(
            E1=E1 * Msi,
            E2=E2 * Msi,
            nu12=nu,
            G12=G * Msi,
            Xt=Xt * ksi,
            Xc=Xc * ksi,
            Yt=Yt * ksi,
            Yc=Yc * ksi,
            S12=S * ksi,
        )
        return dict(o, E3=o["E2"], nu13=nu, G13=o["G12"], G23=o["E2"] / 2.9, **fill)

    std_t = data(22.99, 0.316, 362.7, 1.30, 9.29, 0.680, 13.22, 248.9, 41.44)
    std_c = dict(std_t, E1=20.04 * Msi, E2=1.41 * Msi, E3=1.41 * Msi)
    thin_t = data(21.22, 0.347, 362.0, 1.42, 11.58, 0.718, 15.18, 240.2, 41.84)
    thin_c = dict(thin_t, E1=19.50 * Msi, E2=1.40 * Msi, E3=1.40 * Msi)
    situ = dict(IM7, Yt=160.2, S12=130.2, S23=75.3)
    qi = lambda t: [(t, a) for a in (45, 0, -45, 90, 90, -45, 0, 45)]  # noqa: E731
    # [50/40/10]: 50 % 0 deg, 40 % +-45, 10 % 90 deg plies (Table 1 of [D] lists the stack; only the shares matter here)
    hard = [(t, a) for t, a in ((0.4, 45), (1.0, 0), (0.4, -45), (0.4, 90), (0.4, -45), (1.0, 0), (0.4, 45))]
    shares = {a: sum(t for t, b in hard if abs(b) == a) / sum(t for t, _b in hard) for a in (0, 45, 90)}
    assert max(abs(shares[a] - x) for a, x in ((0, 0.5), (45, 0.4), (90, 0.1))) < 1e-9
    cases = [
        ("quasi-isotropic, tension [D]", std_t, qi(0.366), 1, 104.7 * ksi),
        ("hard 50/40/10, tension [D]", std_t, hard, 1, 175.6 * ksi),
        ("thin-ply quasi-isotropic, tension [D]", thin_t, qi(0.366), 1, 135.2 * ksi),
        (
            "[90/0/45/-45]3s, in-situ strengths, tension [E]",
            situ,
            [(0.375, a) for a in (90, 0, 45, -45, -45, 45, 0, 90)],
            1,
            845.1,
        ),
        ("quasi-isotropic, compression [D]", std_c, qi(0.366), -1, 87.05 * ksi),
        ("thin-ply quasi-isotropic, compression [D]", thin_c, qi(0.366), -1, 114.1 * ksi),
        ("thin-ply cross-ply, compression [D]", thin_c, [(0.366, a) for a in (0, 90, 90, 0)], -1, 128.6 * ksi),
    ]
    # outside the limit since the first run, by hand calculation too: the deviation it had, in %. The model has no
    # delamination and does not know how thick a ply is; the same shares in thin plies held 29 % more in [D]
    known = {"quasi-isotropic, tension [D]": 15.5, "thin-ply quasi-isotropic, compression [D]": -18.5}
    for i, (text, m, lay, sign, test) in enumerate(cases):
        h = sum(t for t, _a in lay)
        got, _m = coupon(m, lay, dict(method="discount", N=[sign * h, 0, 0]), f"R3_{i}", which)
        for n, (v, _r) in got.items():
            s = abs(v["P_ult"]) / h
            off = 100 * (s / test - 1)
            check(
                "R3",
                rel(s, test) < 0.15,
                f"{text:48s} {n:10s}: ultimate {s:.1f} MPa, measured {test:.1f} "
                f"({off:+.1f} %); first ply {abs(v['P_fpf']) / h:.0f} MPa",
                "no delamination, no effect of the ply thickness" if abs(off - known.get(text, math.inf)) < 0.5 else "",
            )


# ------------------------------------------------------------------------------------------ R4 strip and bar
def r4(which):
    L, b, t = 8.0, 2.0, 0.25
    lay = [(t, 0), (t, 90), (t, 90), (t, 0)]
    q = Qply(IM7)
    Q11, Q22 = q[0, 0], q[1, 1]
    A = 2 * t * b  # each of the two ply groups

    for tag, order, sign, dT in (
        ("pulled", 2, 1, 0.0),
        ("pulled, no end", 2, 1, 0.0),
        ("pressed", 2, -1, 0.0),
        ("cured, pulled", 2, 1, CURE["dT"]),
    ):
        name = "R4_" + tag.replace(", ", "_").replace(" ", "_")
        o, tess, m = block(IM7, lay, (L, b, 4 * t), 0.8, name, order)
        f = tess.find_face
        ends = [f([-L / 2, 0, 0.5])], [f([0, -b / 2, 0.5]), f([0, b / 2, 0.5])], [f([0, 0, 0])]
        # the same supports entered as Fixed X / Y / Z and, for the pressed strip, as rollers
        fx = [model.Fixture("roller" if sign < 0 else k, q) for k, q in zip(("fix_x", "fix_y", "fix_z"), ends)]
        ld = [model.Load("force", [f([L / 2, 0, 0.5])], 1.0, [float(sign), 0, 0])]
        fails, corners = hand_strip(IM7, lay, b, dT, sign)
        e1, P1 = corners[0][:2]
        top = max(range(len(corners)), key=lambda i: corners[i][1])
        e2, Pu = corners[top][:2]
        mode = fails[0][2]
        if tag.startswith("pulled"):  # the same in one line each
            assert (
                rel(e1, IM7["Yt"] / Q22) < 1e-9
                and rel(P1, A * (Q11 + Q22) * e1) < 1e-9
                and rel(Pu, A * IM7["Xt"]) < 1e-5
            )
        if tag == "pressed":
            assert rel(e1, IM7["Xc"] / Q11) < 1e-9 and rel(P1, A * (Q11 + Q22) * e1) < 1e-9 and e2 == e1
        want = np.array(
            corners[top - 1][3] if top else np.zeros((4, 2))
        )  # damage of the plies when the ultimate is reached
        last = 0.0 if "no end" in tag else 1.3 * e2 if sign > 0 else 1.6 * e2
        exact = [(e, P) for e, a_, b_, _d in corners[: top + 1] for P in (a_, b_)]
        got = run(
            study(
                o,
                dict(
                    method="discount",
                    control="disp",
                    x_max=last * L,
                    dT=dT,
                    cte1=CURE["cte1"] if dT else 0.0,
                    cte2=CURE["cte2"] if dT else 0.0,
                ),
                fx,
                ld,
            ),
            m,
            name,
            which,
        )
        for n, (v, r) in got.items():
            cv = np.asarray(r.cdamage["curve"], float)
            pts = [min(np.hypot((cv[:, 2] - e * L) / (e2 * L), (cv[:, 1] - P) / Pu)) for e, P in exact]
            plies = np.array(r.cdamage["plies_peak"])[:, [0, 2]]  # fibre and matrix of each ply (tension = compression)
            z = m.nodes[:, 2]
            field = np.asarray(r.cdamage["matrix_peak"])  # drawn at the nodes of the middle and the outer plies
            drawn = (
                max(
                    np.abs(field[(z > t + 1e-6) & (z < 3 * t - 1e-6)] - want[1, 1]).max(),
                    np.abs(field[(z < t - 1e-6) | (z > 3 * t + 1e-6)] - want[0, 1]).max(),
                )
                < 1e-3
            )
            as_hand = "as by hand"
            if np.abs(plies - want).max() >= 1e-3 or not drawn:
                as_hand = f"WRONG: {plies.round(3).tolist()}, drawn {'right' if drawn else 'wrong'}"
            u1 = e1 * L
            check(
                "R4",
                rel(v["P_fpf"], P1) < 1e-3
                and rel(v["U_fpf"], u1) < 1e-3
                and rel(v["P_ult"], Pu) < 1e-3
                and v["reached"]
                and rel(v["U_ult"], e2 * L) < 1e-3
                and max(pts) < 1e-3
                and np.abs(plies - want).max() < 1e-3
                and drawn
                and int(r.cdamage["fpf_mode"]) == mode,
                f"[0/90]s strip {tag:14s} {n:10s}: first ply {v['P_fpf']:.6g} N at "
                f"{v['U_fpf']:.5g} mm "
                f"(hand {P1:.6g} at {u1:.5g}), ultimate {v['P_ult']:.6g} N at {v['U_ult']:.5g} mm (hand {Pu:.6g} at "
                f"{e2 * L:.5g}), corners of the curve within {100 * max(pts):.2g} %, damage of the plies "
                f"{as_hand}",
            )
    # one ply, a real Force: load control
    for sign, X, mode in ((1, IM7["Xt"], 0), (-1, IM7["Xc"], 1)):
        name = f"R4_bar{'t' if sign > 0 else 'c'}"
        o, tess, m = block(IM7, [(0.5, 0)], (4.0, 1.0, 0.5), 0.6, name, 2)
        f = tess.find_face
        fx = [
            model.Fixture("fix_x", [f([-2, 0, 0.25])]),
            model.Fixture("fix_y", [f([0, -0.5, 0.25])]),
            model.Fixture("fix_z", [f([0, 0, 0])]),
        ]
        got = run(
            study(
                o,
                dict(method="discount", control="load"),
                fx,
                [model.Load("force", [f([2, 0, 0.25])], 100.0, [sign, 0, 0])],
            ),
            m,
            name,
            which,
        )
        ref, u = X * 0.5 / 100.0, X / (IM7["E1"] * 1e3) * 4.0
        for n, (v, r) in got.items():
            check(
                "R4",
                rel(v["x_fpf"], ref) < 1e-3
                and rel(v["P_ult"], ref) < 1e-3
                and rel(v["U_ult"], u) < 1e-3
                and v["reached"]
                and int(r.cdamage["fpf_mode"]) == mode,
                f"one-ply bar under a Force of 100 N {'pulling' if sign > 0 else 'pressing'}, {n:10s}: ultimate load "
                f"factor "
                f"{v['P_ult']:.6g} (hand {ref:.6g}), displacement {v['U_ult']:.5g} mm (hand {u:.5g})",
            )


# ------------------------------------------------------------------------------------------ R5 continuum damage
def r5(which):
    t = 0.25
    lay = [(t, 0), (t, 90), (t, 90), (t, 0)]
    m0 = dict(IM7, nu12=0.0, nu13=0.0, nu23=0.0, G23=9.08 / 2)
    E1, E2, lc = m0["E1"] * 1e3, m0["E2"] * 1e3, 0.1

    def s_soft(e, E, X, G, lc=lc):
        """Stress of one ply: up to its strength, then down on a straight line that spends G over the length lc."""
        ef = 2 * G / (X * lc)
        return E * e if e <= X / E else max(0.0, X * (ef - e) / (ef - X / E))

    def N(e):
        """Force per width at the strain e: each ply group rises to its strength and softens on a straight line."""
        return 2 * t * (s_soft(e, E1, m0["Xt"], IM7_G["Gft"]) + s_soft(e, E2, m0["Yt"], IM7_G["Gmt"]))

    e1, eu = m0["Yt"] / E2, m0["Xt"] / E1  # the 90 deg plies crack; the fibres reach their strength
    assert N(eu) > max(N(eu * 0.999), N(eu * 1.001))
    base = dict(IM7_G, method="cdm", N=[1.0, 0, 0], lc=lc)
    for steps, order in ((5, 1), (50, 2)):
        got, _m = coupon(m0, lay, dict(base, steps=steps), f"R5_load{steps}", which, order=order)
        for n, (v, _r) in got.items():
            check(
                "R5",
                rel(v["P_fpf"], N(e1)) < 1e-3
                and rel(v["P_ult"], N(eu)) < 5e-3
                and rel(v["U_ult"], eu) < 5e-3
                and v["reached"],
                f"[0/90]s nu 0, load control, {steps:2d} increments, {n:10s}: first ply {v['P_fpf']:.6g} N/mm (hand "
                f"{N(e1):.6g}), "
                f"ultimate {v['P_ult']:.6g} at strain {v['U_ult']:.5g} (hand {N(eu):.6g} at {eu:.5g})",
            )
    for text, mat, G in (("IM7-8552", m0, IM7_G), ("T300", T300, T300_G)):
        a, c = mat["E1"] * 1e3, mat["E2"] * 1e3

        def hand(e, a=a, c=c, mat=mat, G=G):
            return 2 * t * (s_soft(e, a, mat["Xt"], G["Gft"], 0.5) + s_soft(e, c, mat["Yt"], G["Gmt"], 0.5))

        top = mat["Xt"] / a
        assert hand(top) > max(hand(top * 0.999), hand(top * 1.001))
        dmg = dict(G, method="cdm", N=[1.0, 0, 0], lc=0.5, coupon_ctrl=0, x_max=5 * top, steps=100)
        got, _m = coupon(mat, lay, dmg, f"R5_strain_{text[:2]}", which)
        for n, (v, r) in got.items():
            cv = np.asarray(r.cdamage["curve"], float)
            off = max(abs(P - hand(e)) for _x, P, e, _d in cv) / hand(top)
            check(
                "R5",
                off < 5e-3 and rel(v["P_ult"], hand(top)) < 5e-3 and v["reached"],
                f"{text} [0/90]s nu 0, strain driven to 5 x the peak, {n:10s}: {len(cv)} points of the curve within "
                f"{100 * off:.2g} % of the hand curve, ultimate {v['P_ult']:.6g} (hand {hand(top):.6g})",
            )
    # ends that come too early
    got, _m = coupon(m0, lay, dict(base, steps=20, x_max=0.8 * N(eu)), "R5_short", which)
    for n, (v, r) in got.items():
        keys = cdm.key_outputs(None, r)
        check(
            "R5",
            not v["reached"] and not any("ultimate" in k for k in keys) and rel(v["P_fpf"], N(e1)) < 1e-3,
            f"load control ended at 80 % of the ultimate, {n:10s}: "
            f"{'no ultimate is given' if not v['reached'] else 'ULTIMATE GIVEN: '}"
            f"{'' if not v['reached'] else format(v['P_ult'], '.5g')}",
        )
    q90 = 2 * t * (E1 + E2) * e1
    got, _m = coupon(m0, lay, dict(method="discount", N=[1.0, 0, 0], coupon_ctrl=0, x_max=1.02 * e1), "R5_dip", which)
    for n, (v, r) in got.items():
        check(
            "R5",
            not v["reached"] and rel(v["P_fpf"], q90) < 1e-3,
            f"strain driven 2 % past the first ply (ultimate {2 * t * m0['Xt']:.0f} N/mm), {n:10s}: "
            f"{'no ultimate is given' if not v['reached'] else 'ULTIMATE GIVEN: ' + format(v['P_ult'], '.5g')}",
        )
    oo, _tess, m = block(m0, lay, (1.0, 1.0, 1.0), 1.0, "R5_cap")
    st = study(oo, dict(method="discount", control="coupon", N=[1.0, 0, 0]))
    for n in names(which):
        job, arr = cdm.job_for(st, m, os.path.join(OUT, "R5_cap", n))
        z = cdm.run_job(n, dict(job, max_events=1), arr, os.path.join(OUT, "R5_cap", n))
        check(
            "R5",
            not bool(z["reached"]) and any("Stopped after 1 " in str(x) for x in z["notes"]),
            f"stopped by the limit on failure events, {n:10s}: reached = {bool(z['reached'])}",
        )
    # one ply in shear: below and above the size its fracture energy allows
    G12, S, h = IM7["G12"] * 1e3, IM7["S12"], 0.5
    for lcs, band in ((0.1, "lower"), (0.6, "lower"), (0.6, "keep")):
        top = min(S, math.sqrt(2 * G12 * IM7_G["Gmt"] / lcs)) if band == "lower" else S
        end = 1.03 * max(2 * IM7_G["Gmt"] / (top * lcs), top / G12)
        work = IM7_G["Gmt"] / lcs if band == "lower" or 2 * G12 * IM7_G["Gmt"] / lcs > S * S else S * S / (2 * G12)
        got, _m = coupon(
            IM7,
            [(h, 0)],
            dict(IM7_G, method="cdm", N=[0, 0, 1.0], coupon_ctrl=2, x_max=end, steps=400, lc=lcs, crack_band=band),
            f"R5_shear{lcs:g}{band[0]}",
            which,
        )
        for n, (v, r) in got.items():
            cv = np.asarray(r.cdamage["curve"], float)
            en = float(np.trapezoid(cv[:, 1], cv[:, 2])) / h
            print(f"   R5 shear, {n}: {len(cv)} points, last at strain {cv[-1, 2]:.5g} of {end:.5g} with {cv[-1, 1] / h:.4g} MPa; "
                  f"driver at the end {cv[-1, 0]:.5g}", flush=True)
            if rel(en, work) >= 0.01:                           # where the curves part (2026-12-29: FEniCSx ends early)
                print("      strain, MPa, damage: " + "; ".join(f"{q[2]:.5g} {q[1] / h:.4g} {q[3]:.4g}" for q in cv[-25:])
                      + f"; events {np.asarray(r.cdamage['events']).tolist()}, converged {np.asarray(r.cdamage['converged']).tolist()}"[:900],
                      flush=True)
            check(
                "R5",
                rel(v["P_ult"] / h, top) < 5e-3 and rel(en, work) < 0.01,
                f"one ply in shear, length {lcs:g} mm ({band}), {n:10s}: strength {v['P_ult'] / h:.5g} MPa (hand "
                f"{top:.5g}), energy "
                f"{en:.5g} mJ/mm3 (hand {work:.5g})",
            )
    s2, tau = 30.0, 60.0
    lam_h = 1 / math.hypot(s2 / IM7["Yt"], tau / S)
    lam_e = math.sqrt(2 * IM7_G["Gmt"] / (0.6 * (s2**2 / (IM7["E2"] * 1e3) + tau**2 / G12)))
    for band, ref in (("lower", min(lam_h, lam_e)), ("keep", lam_h)):
        got, _m = coupon(
            IM7,
            [(h, 0)],
            dict(IM7_G, method="cdm", N=[0, s2 * h, tau * h], lc=0.6, crack_band=band),
            f"R5_mix{band[0]}",
            which,
        )
        for n, (v, _r) in got.items():
            x = v["P_ult"] / (tau * h)
            check(
                "R5",
                rel(x, ref) < 5e-3,
                f"one ply, tension 30 + shear 60 MPa, length 0.6 mm ({band}), {n:10s}: ultimate {x:.5g} x the "
                f"load (hand {ref:.5g}; Hashin alone {lam_h:.5g})",
            )
    # the viscous part of the peak: one ply across the fibres, a delay of 0.1 of the ramp (past what the study takes, so
    # as a job). At the peak the ply holds (1 - dv) E e. The delay's share: the work of the stresses with the damage the
    # strains ask for, over the work with the delayed one, both at the strains of the peak - the thickness strain too, which
    # is -nu23 (1 - dv) e there: held(1 - d) / held(1 - dv). (Until 2026-12-28 this said (1 - d) / (1 - dv), as if the ply
    # could thin freely again: 24.8 % instead of 23.8 %.)
    r23 = IM7["nu23"] ** 2 * IM7["E3"] / IM7["E2"]

    def held(a, b):
        return (a - 2 * a * b * r23 + r23 * b * b) / (1 - a * r23)

    lcv, end = 0.05, 0.03
    oo, _tess, m = block(IM7, [(h, 90)], (0.5, 0.5, h), 0.5, "R5_visc")
    st = study(
        oo, dict(IM7_G, method="cdm", control="coupon", N=[1.0, 0, 0], coupon_ctrl=0, x_max=end, steps=300, lc=lcv)
    )
    e0, ef = IM7["Yt"] / (IM7["E2"] * 1e3), 2 * IM7_G["Gmt"] / (IM7["Yt"] * lcv)
    dv, dt, best, hand = 0.0, 1 / 300, (0.0, 0.0), []
    for i in range(1, 301):
        e = i * end / 300
        d = 0.0 if e <= e0 else ef * (e - e0) / (e * (ef - e0))
        dv = max(dv, (dv + dt / 0.1 * d) / (1 + dt / 0.1))
        hand.append((e, 1 - held(1 - d, 1 - dv) / held(1 - dv, 1 - dv)))
        best = max(best, ((1 - dv) * IM7["E2"] * 1e3 * e, hand[-1][1]))
    for n in names(which):
        job, arr = cdm.job_for(st, m, os.path.join(OUT, "R5_visc", n))
        z = cdm.run_job(n, dict(job, visc=0.1), arr, os.path.join(OUT, "R5_visc", n))
        share = float(z["visc_share"]) if "visc_share" in z else float("nan")
        pk = float(np.asarray(z["peak"])[1]) / h
        # the share grows by a hundredth in one of the 300 steps, and the load is flat at its peak: taken at the program's own
        at = min(hand, key=lambda q: abs(q[0] - float(np.asarray(z["peak"])[0])))
        check(
            "R5",
            rel(pk, best[0]) < 5e-3 and abs(share - at[1]) < 0.01,
            f"viscous delay 0.1, {n:10s}: peak {pk:.5g} MPa (hand {best[0]:.5g}; Yt {IM7['Yt']:g}), of which the "
            f"delay carries "
            f"{100 * share:.1f} % (hand {100 * at[1]:.1f} % at that strain, {100 * best[1]:.1f} % at its own peak)",
        )


# ------------------------------------------------------------------------------------------ R6 tube
def stiff(m, fibre, across, through=2):
    """6 x 6 stiffness (MPa) -> the normal 3 x 3 block C[a][b] of a ply with its fibre along the axis `fibre` and its
    second axis along `across` of (x or r.., ..): returned as a 3 x 3 matrix in those global axes."""
    S = np.zeros((3, 3))
    E = [m["E1"] * 1e3, m["E2"] * 1e3, m["E3"] * 1e3]
    for i in range(3):
        S[i, i] = 1 / E[i]
    S[0, 1] = S[1, 0] = -m["nu12"] / E[0]
    S[0, 2] = S[2, 0] = -m["nu13"] / E[0]
    S[1, 2] = S[2, 1] = -m["nu23"] / E[1]
    C = np.linalg.inv(S)
    P = np.zeros((3, 3))
    P[fibre, 0] = P[across, 1] = P[through, 2] = 1
    return P @ C @ P.T


def tube_exact(m, plies, ri, p):
    """Layered tube under internal pressure, no axial strain; axes (hoop 0, axial 1, radial 2). Returns r, ply -> (u,
    hoop, axial, radial stress): in each ply u = A r^k + B r^-k, u and the radial stress run on through the
    interfaces."""
    n = len(plies)
    C = [stiff(m, 0, 1) if a == 90 else stiff(m, 1, 0) for _t, a in plies]  # 90: fibre along the hoop
    rb = ri + np.r_[0.0, np.cumsum([t for t, _a in plies])]
    k = [math.sqrt(c[0, 0] / c[2, 2]) for c in C]
    M, rhs = np.zeros((2 * n, 2 * n)), np.zeros(2 * n)
    u = lambda i, r: np.array([r ** k[i], r ** -k[i]])  # noqa: E731
    du = lambda i, r: np.array([k[i] * r ** (k[i] - 1), -k[i] * r ** (-k[i] - 1)])  # noqa: E731
    s = lambda i, r, j: C[i][j, 2] * du(i, r) + C[i][j, 0] * u(i, r) / r  # noqa: E731
    M[0, :2], rhs[0] = s(0, rb[0], 2), -p
    M[1, -2:] = s(n - 1, rb[-1], 2)
    for i in range(n - 1):
        M[2 + 2 * i, 2 * i : 2 * i + 4] = np.r_[u(i, rb[i + 1]), -u(i + 1, rb[i + 1])]
        M[3 + 2 * i, 2 * i : 2 * i + 4] = np.r_[s(i, rb[i + 1], 2), -s(i + 1, rb[i + 1], 2)]
    X = np.linalg.solve(M, rhs)
    return (
        lambda r, i: tuple(float(f @ X[2 * i : 2 * i + 2]) for f in (u(i, r), s(i, r, 0), s(i, r, 1), s(i, r, 2)))
    ), rb


def r6(which):
    ri, lay, L = 10.0, [(1.0, 90), (1.0, 0), (1.0, 90)], 3.0
    at, rb = tube_exact(IM7, lay, ri, 1.0)
    best = (math.inf, None, None, None)
    for i, (_t, a) in enumerate(lay):
        for r in np.linspace(rb[i], rb[i + 1], 401):
            _u, hoop, axial, _rad = at(r, i)
            x, j = hashin_reach((0, 0, 0), (hoop, axial, 0) if a == 90 else (axial, hoop, 0), IM7)
            best = min(best, (x, i, j, r))
    pf, ply, mode, rf = best
    u1 = at(ri, 0)[0] * pf

    def build(occ):
        a, b = occ.addCylinder(0, 0, 0, 0, 0, L, ri + 3), occ.addCylinder(0, 0, -1, 0, 0, L + 2, ri)
        q, _ = occ.cut([(3, a)], [(3, b)])
        occ.intersect(q, [(3, occ.addBox(0, 0, -1, 30, 30, L + 2))])

    step = make_step(os.path.join(OUT, "R6", "tube.step"), build)
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
    o = dict(
        IM7,
        dir1=[0, 0, 1],
        dir2=[1, 0, 0],
        layup=[list(x) for x in lay],
        layup_kind="cylinder",
        axis_point=[0, 0, 0],
        axis_dir=[0, 0, 1],
    )
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "R6", "geometry"))
    c = math.sqrt(0.5)
    errs = {}
    print(
        f"R6 exact: ply {ply + 1} fails first, {MODES[mode]}, at r {rf:.4g} mm, p {pf:.5g} MPa; radial stress there "
        f"{at(rf, ply)[3] * pf:.4g} MPa, bore displacement {u1:.5g} mm",
        flush=True,
    )
    for size in (1.6, 0.8):
        m = mesher.run_mesher(
            laminate.geometry_with_layup(geo, o, tess.nodes),
            "mesh2",
            size,
            0.4,
            os.path.join(OUT, "R6", f"mesh{size:g}"),
        )
        f = m.find_face
        fx = [
            model.Fixture("fix_x", [f([0, 11.5, L / 2])]),
            model.Fixture("fix_y", [f([11.5, 0, L / 2])]),
            model.Fixture("fix_z", [f([11.5 * c, 11.5 * c, 0]), f([11.5 * c, 11.5 * c, L])]),
        ]
        got = run(
            study(
                o,
                dict(method="discount", control="load"),
                fx,
                [model.Load("pressure", [f([ri * c, ri * c, L / 2])], 1.0)],
            ),
            m,
            f"R6_{size:g}",
            which,
        )
        for n, (v, r) in got.items():
            e = v["x_fpf"] / pf - 1
            errs.setdefault(n, []).append(e)
            check(
                "R6",
                abs(e) < 0.02
                and rel(v["U_fpf"], u1) < 0.02
                and int(r.cdamage["fpf_ply"]) == ply
                and int(r.cdamage["fpf_mode"]) == mode,
                f"tube, elements {size:g} mm ({len(m.tets)}), {n:10s}: first ply at {v['x_fpf']:.5g} MPa "
                f"({100 * e:+.2f} %), ply "
                f"{int(r.cdamage['fpf_ply']) + 1}, {MODES[int(r.cdamage['fpf_mode'])]}; bore displacement "
                f"{v['U_fpf']:.5g} mm "
                f"({100 * (v['U_fpf'] / u1 - 1):+.2f} %); ultimate {v['P_ult']:.4g} MPa; {v['s']:.0f} s",
            )
    for n, e in errs.items():
        check(
            "R6",
            len(e) == 2 and (abs(e[1]) < abs(e[0]) or max(map(abs, e)) < 0.005),
            f"tube, {n:10s}: error {100 * e[0]:+.2f} % -> {100 * e[-1]:+.2f} % when the elements are halved",
        )


# ------------------------------------------------------------------------------------------ R7 bending
def bending_exact(m, plies, span, p, terms=99):
    """Uniform pressure p on the top of a strip of the given span on simple supports (w = 0 and no sx on its end faces),
    no strain along the width. One harmonic sin(q x): the state (U, W, T, Z) of u = U cos, w = W sin, txz = T cos, sz =
    Z sin obeys U' = T / C55 - q W, W' = (Z + q C13 U) / C33, T' = q^2 (C11 - C13^2 / C33) U - q C13 / C33 Z, Z' = q T
    (equilibrium and Hooke's law); T = Z = 0 below, T = 0 and Z = - 4 p / (n pi) above. -> z, ply -> (stress along x,
    along y) at midspan."""
    from scipy.linalg import expm

    C = [stiff(m, 0, 1) if a == 0 else stiff(m, 1, 0) for _t, a in plies]  # axes x 0, y 1, z 2
    G = [(m["G13"] if a == 0 else m["G23"]) * 1e3 for _t, a in plies]
    zb = np.r_[0.0, np.cumsum([t for t, _a in plies])]
    sol = []
    for n in range(1, terms + 1, 2):
        q = n * math.pi / span
        A = [
            np.array(
                [
                    [0, -q, 1 / g, 0],
                    [q * c[0, 2] / c[2, 2], 0, 0, 1 / c[2, 2]],
                    [q * q * (c[0, 0] - c[0, 2] ** 2 / c[2, 2]), 0, 0, -q * c[0, 2] / c[2, 2]],
                    [0, 0, q, 0],
                ]
            )
            for c, g in zip(C, G)
        ]
        # scaled so that stresses and displacements are of one size
        sc = np.diag([1.0, 1.0, 1e4, 1e4])
        A = [np.linalg.inv(sc) @ a @ sc for a in A]
        # the states at the ends of thin sublayers, all at once: carried through the whole thickness, the growing part
        # of a short wave would swallow the rest
        parts = []
        for i, (t, _a) in enumerate(plies):
            k = max(1, math.ceil(2 * q * t))
            parts += [(zb[i] + j * t / k, t / k, i) for j in range(k)]
        K = len(parts)
        B, rhs = np.zeros((4 * K + 4, 4 * K + 4)), np.zeros(4 * K + 4)
        B[0, 2] = B[1, 3] = B[-2, 4 * K + 2] = B[-1, 4 * K + 3] = 1.0
        rhs[-1] = -4 * p / (n * math.pi) / 1e4
        for j, (_z, dz, i) in enumerate(parts):
            B[2 + 4 * j : 6 + 4 * j, 4 * j : 4 * j + 4] = expm(A[i] * dz)
            B[2 + 4 * j : 6 + 4 * j, 4 * j + 4 : 4 * j + 8] = -np.eye(4)
        sol.append((q, math.sin(n * math.pi / 2), A, parts, np.linalg.solve(B, rhs).reshape(-1, 4)))

    def at(z, i):
        sx = sy = 0.0
        for q, sign, A, parts, S in sol:
            j = max(
                k
                for k, (z0, _dz, ip) in enumerate(parts)
                if ip == i and (z0 <= z + 1e-12 or k == 0 or parts[k - 1][2] != i)
            )
            U, _W, _T, Z = expm(A[i] * (z - parts[j][0])) @ S[j]
            Z *= 1e4
            ez = (Z + q * C[i][0, 2] * U) / C[i][2, 2]
            sx += sign * (-C[i][0, 0] * q * U + C[i][0, 2] * ez)
            sy += sign * (-C[i][1, 0] * q * U + C[i][1, 2] * ez)
        return sx, sy

    return at, zb


def r7(which):
    span, b, t = 40.0, 1.0, 0.25
    lay = [(t, 90), (t, 0), (t, 0), (t, 90)]
    at, zb = bending_exact(IM7, lay, span, 1.0)
    # the terms left out: the sum to half as many
    half = bending_exact(IM7, lay, span, 1.0, 49)[0](0.0, 0)[0]
    best = (math.inf, None, None, None)
    for i, (_t, a) in enumerate(lay):
        for z in np.linspace(zb[i], zb[i + 1], 9):
            sx, sy = at(z, i)
            x, j = hashin_reach((0, 0, 0), (sx, sy, 0) if a == 0 else (sy, sx, 0), IM7)
            best = min(best, (x, i, j, z))
    pf, ply, mode, zf = best
    q = Qply(IM7)
    D = 2 / 3 * (q[1, 1] * (0.5**3 - 0.25**3) + q[0, 0] * 0.25**3)
    thin = IM7["Yt"] / (q[1, 1] * 0.5 * span**2 / 8 / D)
    print(
        f"R7 exact: ply {ply + 1} fails first, {MODES[mode]}, at z {zf:.3g} mm, p {pf:.5g} MPa (thin-plate theory "
        f"{thin:.5g}; half the terms "
        f"change the stress by {100 * abs(half / at(0.0, 0)[0] - 1):.2g} %)",
        flush=True,
    )
    errs = {}
    for size, order in ((1.0, 2), (0.5, 2), (0.5, 1)):
        name = f"R7_{size:g}_{order}"
        o, tess, m = block(IM7, lay, (span / 2, b, 1.0), size, name, order)
        f = tess.find_face
        fx = [
            model.Fixture("fix_x", [f([-span / 4, 0, 0.5])]),
            model.Fixture("fix_z", [f([span / 4, 0, 0.5])]),
            model.Fixture("fix_y", [f([0, -b / 2, 0.5]), f([0, b / 2, 0.5])]),
        ]
        st = study(o, dict(method="discount", control="load"), fx, [model.Load("pressure", [f([0, 0, 1.0])], 1.0)])
        got = run(st, m, name, which)
        for n, (v, r) in got.items():
            e = v["x_fpf"] / pf - 1
            head = (
                f"[90/0]s plate bent, {10 if order == 2 else 4}-node elements {size:g} mm ({len(m.tets)}), {n:10s}: "
                f"first ply at "
                f"{v['x_fpf']:.5g} MPa ({100 * e:+.2f} %), {MODES[int(r.cdamage['fpf_mode'])]} in ply "
                f"{int(r.cdamage['fpf_ply']) + 1}"
            )
            if order == 2:
                errs.setdefault(n, []).append(e)
            if order == 2 and size == 0.5:
                right = int(r.cdamage["fpf_ply"]) == ply and int(r.cdamage["fpf_mode"]) == mode
                check("R7", abs(e) < 0.02 and right, head)
            else:
                print(f"R7 {head}", flush=True)
        if order == 1:
            t = " | ".join(cdm.issues(dataclasses.replace(st, quadratic=False), m))
            check("R7", "10-node" in t, f"the same with 4-node elements in the study: {t or 'NOT REFUSED'}")
    for n, e in errs.items():
        check(
            "R7",
            len(e) == 2 and (abs(e[1]) < abs(e[0]) or max(map(abs, e)) < 0.005),
            f"plate bent, {n:10s}: error {100 * e[0]:+.2f} % -> {100 * e[-1]:+.2f} % when the elements are halved",
        )


# ------------------------------------------------------------------------------------------ R8 energy
def r8(which):
    L, w, h, depth, gap = 6.0, 4.0, 0.5, 1.0, 0.5
    G, net = 3.0, (w - 2 * depth) * h  # G large enough that the bar comes apart without a jump

    def build(occ):
        b = occ.addBox(-L / 2, -w / 2, 0, L, w, h)
        occ.cut([(3, b)], [(3, occ.addBox(-gap / 2, s * w / 2 - depth, -1, gap, 2 * depth, 3)) for s in (-1, 1)])

    step = make_step(os.path.join(OUT, "R8", "slots.step"), build)
    peaks = {}
    for tag, plies, size, order in (("coarse", 1, 0.8, 2), ("fine", 1, 0.45, 2), ("flat, thin plies", 4, 0.8, 2)):
        name = "R8_" + tag[:4].strip()
        o, tess, m = block(dict(IM7), [(h / plies, 90)] * plies, None, size, name, order, step)
        f = tess.find_face
        fx = [
            model.Fixture("fix_x", [f([-L / 2, 0, h / 2])]),
            model.Fixture("fix_y", [f([-L / 4, -w / 2, h / 2])]),
            model.Fixture("fix_z", [f([0, 0, 0])]),
        ]
        end = 2.2 * 2 * G / IM7["Yt"]
        st = study(
            o,
            dict(IM7_G, Gmt=G, Gmc=50.0, method="cdm", control="disp", x_max=end, steps=60),
            fx,
            [model.Load("force", [f([L / 2, 0, h / 2])], 1.0, [1.0, 0, 0])],
        )
        for n, (v, r) in run(st, m, name, which).items():
            cv = np.asarray(r.cdamage["curve"], float)
            W = float(np.trapezoid(cv[:, 1], cv[:, 2]))
            left = cv[-1, 1] / v["P_ult"]
            peaks.setdefault(n, []).append(v["P_ult"])
            check(
                "R8",
                rel(W, G * net) < 0.20 and left < 0.15,
                f"slotted bar, {tag:16s} ({len(m.tets)} elements), {n:10s}: work {W:.4g} N mm for G x area "
                f"{G * net:.4g} "
                f"({100 * (W / (G * net) - 1):+.0f} %), {100 * left:.0f} % of the load left at the end; ultimate "
                f"{v['P_ult']:.4g} N "
                f"(Yt x area {IM7['Yt'] * net:.4g}); {v['s']:.0f} s",
            )
    for n, p in peaks.items():
        print(
            f"R8 {n}: ultimate load on the three meshes {', '.join(f'{x:.4g}' for x in p)} N (spread "
            f"{100 * (max(p) / min(p) - 1):.0f} %)"
        )


# ------------------------------------------------------------------------------------------ R9 open hole
def r9(which, runs=(("discount", 8), ("discount", 16), ("cdm", 8), ("cdm", 16))):
    """[90/0/45/-45]s of IM7/8552 with a 6 mm hole, 36 mm wide; the 24 thin plies [90/0/+-45]3s of the test as 8 thicker
    ones with the in-situ strengths of the thin plies. Half the thickness (the middle plane is a symmetry plane), 60 mm
    long. runs: the damage model and the number of elements around the hole."""
    d, w, L, t, size = 6.0, 36.0, 60.0, 0.375, 4.0

    def build(occ):
        b = occ.addBox(-L / 2, -w / 2, 0, L, w, 4 * t)
        occ.cut([(3, b)], [(3, occ.addCylinder(0, 0, -1, 0, 0, 5, d / 2))])

    step = make_step(os.path.join(OUT, "R9", "hole.step"), build)
    lay = [(t, a) for a in (-45, 45, 0, 90)]  # from the middle plane (z = 0) outwards
    test = 438.7
    peaks = {}
    for method, circle in runs:
        name = f"R9_{method}_{circle}"
        h = math.pi * d / circle  # element size at the hole
        o, tess, m = block(
            dict(IM7, Yt=160.2, S12=130.2, S23=75.3), lay, None, size, name, 2, step, circle, 0.9 * h / size
        )
        f = tess.find_face
        fx = [
            model.Fixture("fix_x", [f([-L / 2, 0, 2 * t])]),
            model.Fixture("fix_y", [f([-L / 2, 0, 2 * t])]),
            model.Fixture("fix_z", [f([20, 0, 0])]),
        ]
        dmg = dict(method=method, control="disp", x_max=0.0 if method == "discount" else 0.9)
        if method == "cdm":
            dmg.update(IM7_G, softening="exponential", visc=0.001, steps=60, **CURE)
        st = study(o, dmg, fx, [model.Load("force", [f([L / 2, 0, 2 * t])], 1.0, [1.0, 0, 0])])
        for n, (v, _r) in run(st, m, name, which).items():
            s = v["P_ult"] / (w * 4 * t)
            peaks.setdefault((method, n), []).append(s)
            check(
                "R9",
                rel(s, test) < 0.15 and v["reached"],
                f"open hole 6 mm, {method}, elements of {h:.2g} mm at the hole ({len(m.tets)}), {n:10s}: "
                f"{s:.1f} MPa, measured {test:g} ({100 * (s / test - 1):+.1f} "
                f"%){'' if v['reached'] else ', NOT REACHED'}; "
                f"first ply {v['P_fpf'] / (w * 4 * t):.1f} MPa; {v['s']:.0f} s",
            )
    for (method, n), p in peaks.items():
        if len(p) > 1:
            print(
                f"R9 {method}, {n}: ultimate {' -> '.join(f'{x:.1f}' for x in p)} MPa with ever finer meshes "
                f"({100 * (p[-1] / p[0] - 1):+.1f} %)"
            )


# ------------------------------------------------------------------------------------------ R10 clamp and curing
def r10(which):
    L = 6.0
    m0 = dict(IM7, nu12=0.0, nu13=0.0, nu23=0.0, G23=9.08 / 2)
    e = m0["Yt"] / (m0["E2"] * 1e3)
    for size in (1.0, 0.5):
        name = f"R10_{size:g}"
        o, tess, m = block(m0, [(1.0, 90)], (L, 2.0, 1.0), size, name, 2)
        f = tess.find_face
        fx = [model.Fixture("fixed", [f([-L / 2, 0, 0.5])])]
        st = study(
            o,
            dict(method="discount", control="disp", x_max=1.5 * e * L, **CURE),
            fx,
            [model.Load("force", [f([L / 2, 0, 0.5])], 1.0, [1.0, 0, 0])],
        )
        for n, (v, r) in run(st, m, name, which).items():
            check(
                "R10",
                rel(v["U_fpf"], e * L) < 1e-3 and rel(v["P_ult"], m0["Yt"] * 2.0) < 1e-3,
                f"one ply cured (-155 degC) and clamped, elements {size:g} mm, {n:10s}: first failure at "
                f"{v['U_fpf']:.5g} mm (hand {e * L:.5g}), "
                f"ultimate {v['P_ult']:.5g} N (hand {m0['Yt'] * 2.0:.5g})",
            )


# ------------------------------------------------------------------------------------------ R11 presets, curved force
def r11(_which):
    from solverstudio.gui import damage_gui

    E = damage_gui.ENERGY_PRESETS
    im7 = next(v for k, v in E.items() if k.startswith("IM7"))
    t300 = next(v for k, v in E.items() if k.startswith("T300"))
    th = next(v for k, v in damage_gui.THERMAL_PRESETS.items() if k.startswith("IM7"))
    check(
        "R11",
        im7 == dict(Gft=81.5, Gfc=106.3, Gmt=0.2774, Gmc=0.7879),
        f"IM7-8552 fracture energies {im7} ([E] Table 5: 81.5, 106.3; " "Table 3: G2+ 0.2774, G6 0.7879)",
    )
    check(
        "R11",
        t300 == dict(Gft=89.83, Gfc=78.27, Gmt=0.23, Gmc=0.76),
        f"T300 fracture energies {t300} ([G] Table 3: 89.83, 78.27, 0.23, 0.76)",
    )
    check(
        "R11", th == dict(cte1=-5.5, cte2=25.8, dT=-155.0), f"IM7-8552 curing {th} ([E] p. 5: -5.5e-6, 25.8e-6, -155)"
    )
    # a Force on a round face must reach the solvers whole: the sum of the nodal forces
    from solverstudio.modules.structural import cd_skfem

    d = 10.0
    step = make_step(os.path.join(OUT, "R11", "rod.step"), lambda occ: occ.addCylinder(0, 0, 0, 0, 0, 2.0, d / 2))
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
    o = dict(IM7, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[[2.0, 0.0]])
    m = mesher.run_mesher(geo, "mesh2", 2.5, 0.4, os.path.join(OUT, "R11", "mesh"))
    st = study(
        o,
        dict(method="discount", control="load"),
        [model.Fixture("fix_z", [m.find_face([0, 0, 0])])],
        [model.Load("force", [m.find_face([d / 2, 0, 1.0])], 1000.0, [0, 0, 1.0])],
    )
    job, arr = cdm.job_for(st, m, OUT)
    M = cd_skfem.Model(job, arr)
    F = float(M.load_vector(job["loads"])[M.dof[:, 2]].sum())
    check(
        "R11",
        rel(F, 1000.0) < 1e-3,
        f"a Force of 1000 N on a round face reaches the solver as {F:.2f} N ({len(m.tets)} elements)",
    )


# ------------------------------------------------------------------------------------------ R12 Mesh Convergence Check
def r12(which):
    from solverstudio.modules.structural import convergence

    L, b, t = 4.0, 1.0, 0.25
    lay = [(t, 0), (t, 90), (t, 90), (t, 0)]
    o, tess, _m = block(IM7, lay, (L, b, 4 * t), 1.0, "R12", 2)
    f = tess.find_face
    fx = [
        model.Fixture("fix_x", [f([-L / 2, 0, 0.5])]),
        model.Fixture("fix_y", [f([0, -b / 2, 0.5]), f([0, b / 2, 0.5])]),
        model.Fixture("fix_z", [f([0, 0, 0])]),
    ]
    ld = [model.Load("force", [f([L / 2, 0, 0.5])], 1.0, [1.0, 0, 0])]
    Pu = 2 * t * b * IM7["Xt"]
    first = IM7["Yt"] / Qply(IM7)[1, 1] * L
    geo = {"kind": "box", "path": "", "dims": dict(x=L, y=b, z=4 * t), "scale_to_mm": 1.0}
    for end, name in ((0.0, "until failure"), (1.2 * first, "ended soon after the first ply")):
        st = study(o, dict(method="discount", control="disp", x_max=end), fx, ld)
        res = convergence.check(
            st, geo, os.path.join(OUT, "R12", f"end{end:.2g}"), 1.0, solver=which[0] if which else None
        )
        state, text = convergence.summary(res)
        vals = next((v for k, v, _r in res["rows"] if k == "ultimate load (N)"), None)
        if end == 0:
            good = state == "converged" and vals is not None and max(rel(x, Pu) for x in vals) < 1e-3
        else:
            good = state != "converged" and vals is None and "ultimate" in text
        check(
            "R12",
            good,
            f"Mesh Convergence Check of a [0/90]s strip, {name} ({res['solver']}, {res['cells']} elements): ultimate "
            f"{'not followed' if vals is None else ', '.join(f'{x:.5g}' for x in vals) + f' N (hand {Pu:.5g})'}; it "
            f"says: {text}",
        )


CASES = {
    "F": refusals,
    "R0": r0,
    "R1": r1,
    "R2": r2,
    "R3": r3,
    "R4": r4,
    "R5": r5,
    "R6": r6,
    "R7": r7,
    "R8": r8,
    "R9": r9,
    "R9L": lambda which: r9(which, (("discount", 32), ("cdm", 32))),
    "R10": r10,
    "R11": r11,
    "R12": r12,
}
SHORT = ("F", "R0", "R1", "R2", "R4", "R5", "R11", "R12")


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")  # the refusals name eta and deg (run_all.py reads a pipe)
    args = sys.argv[1:]
    which = [a for a in args if a in cdm.SOLVERS]
    todo = [a for a in args if a in CASES] or list(SHORT)
    os.makedirs(OUT, exist_ok=True)
    print(f"solvers: {', '.join(names(which))}", flush=True)
    for c in todo:
        t = time.time()
        try:
            CASES[c](which)
        except Exception:  # noqa: BLE001 - one case that cannot run must not hide the others
            import traceback

            check(c, False, "stopped: " + traceback.format_exc()[-900:])
        print(f"   {c}: {time.time() - t:.0f} s", flush=True)
    with open(os.path.join(OUT, "last_" + "_".join(todo) + ".json"), "w", encoding="utf-8") as fh:
        json.dump(DONE, fh, indent=0)
    bad = [d for d in DONE if not d[1] and not d[3]]
    old = [d for d in DONE if not d[1] and d[3]]
    print(
        f"{len(DONE) - len(bad) - len(old)} of {len(DONE)} checks passed"
        + (f", {len(old)} outside the limit as before (listed above)" if old else "")
        + ("" if not bad else "; failed: " + ", ".join(sorted({d[0] for d in bad})))
    )
    print("ALL PASS" if ok else "SOME FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
