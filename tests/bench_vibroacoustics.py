"""Vibro-acoustics (close-out item C9): sound coupled two-way to structure, scikit-fem and FEniCSx (monolithic u-p).

V1  elastic bar (fixed base, nu = 0, lateral rollers) closing a water column with a rigid end: coupled natural
    frequencies vs the exact equation  Z_s cot(k_s L_s) + Z_f cot(k_f L_f) = 0  (derived: docs/research_vibroacoustics.md
    section 1) - 4 modes, tolerance 0.1 %.
V2  piston = rigid mass on a spring closing an air column: the FE model (soft spring layer + stiff mass layer + air)
    vs the exact 1-D layered equation (transfer matrices, exact for the modelled continuum), tolerance 0.1 %; the ideal
    lumped piston  s - m w^2 + rho c w cot(k L) = 0  is printed beside it (the spring's own mass shifts it slightly).
V3  baffled circular piston (a = 50 mm, quarter model, air, 'Open space' on a 250 mm hemisphere): normalised
    radiation impedance vs Rayleigh's R1(2ka) = 1 - 2 J1(2ka)/(2ka), X1(2ka) = 2 H1(2ka)/(2ka) (Aarts & Janssen 2003
    Eqs. 2-4), on-axis pressure vs the exact |p| = 2 rho c U |sin(k (sqrt(z^2 + a^2) - z) / 2)| (Rayleigh integral,
    Aarts & Janssen 2009 Eq. 1), radiated power 1/2 rho c U^2 pi a^2 R1, pressure on a ring (directivity) vs the
    Rayleigh integral evaluated numerically; ka = 0.5, 1, 2. Tolerances: R1 / power 1 %, X1 / on-axis 2 %, ring 2 %
    (of the ring's largest pressure; the first-order radiation condition is exact for the spherical part of the field
    only).
V4  pulsating sphere (a = 100 mm, octant, air, given surface velocity): p(r) = rho c U (a/r) ika/(1+ika) e^{-ik(r-a)}
    and power 2 pi a^2 rho c U^2 (ka)^2 / (1 + (ka)^2) (Rdzanek 2016 Eq. 8, free-field term), uniform ring;
    ka = 0.5, 1, 2; tolerance 0.5 %.
V5  elastic aluminium spherical shell (80 / 100 mm, octant) under internal pressure, radiating into water: shell
    displacement, pressure at r = 200 mm and radiated power vs the exact coupled solution (radial elastodynamics in
    spherical Bessel functions + outgoing spherical wave, docs/research_vibroacoustics.md section 4); 2, 5, 10 kHz;
    tolerance 1 %.
V6  published: water-filled rectangular cavity 0.29 x 0.35 x 0.14 m with a simply supported 1.5 mm aluminium plate on
    top (Liao, Zhu, Hou, Yuan, Shock and Vibration 2021, 5565136, Table 1 / Table 2): the first 8 coupled natural
    frequencies vs the published converged values 33.547 46.578 78.571 84.757 125.018 137.218 160.962 172.166 Hz
    (their FEM: 33.509 ... 171.570), tolerance 1 %.
V7  the study's verdict on a driven run (the V6 cavity filled with air, 1 Pa on the plate, sound pressure and plate
    displacement at a probe over a sweep 40 / 100 / 160 Hz): every output from both solvers, 'verified'.
"""
import math
import os
import sys
import time

import numpy as np
from scipy.optimize import brentq
from scipy.special import j1, struve, spherical_jn, spherical_yn

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.structural import model, solvers, vibroacoustic as va  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "vibroacoustics")
S3 = 1 / math.sqrt(3)
OK = [True]


def mat(name, rho, E_gpa, nu):
    return {"name": name, "density": rho, "E": E_gpa, "nu": nu, "yield_mpa": 0, "uts_mpa": 0, "eps_u": 0}


def check(label, value, exact, tol, scale=None):
    err = abs(value - exact) / abs(scale if scale is not None else exact)
    good = err <= tol
    OK[0] &= good
    print(f"  {label}: {value:.6g} exact {exact:.6g}  {err * 100:.3f} % (<= {tol * 100:g} %)  {'PASS' if good else 'FAIL'}",
          flush=True)
    return good


def solvers_for(st):
    names = solvers.available_for(st)
    if len(names) < 2:
        print(f"  only {names} available - FAIL (two solvers needed)")
        OK[0] = False
    return names


def roots(g, f0, f1, n=200001):
    fs = np.linspace(f0, f1, n)
    v = np.array([g(f) for f in fs])
    i = np.nonzero(np.sign(v[:-1]) * np.sign(v[1:]) < 0)[0]
    return [brentq(g, fs[j], fs[j + 1]) for j in i]


def layer(E, rho, L, w):
    """1-D transfer matrix of an elastic layer: [u, sigma] at its top from [u, sigma] at its bottom."""
    k = w / math.sqrt(E / rho)
    Ek = E * k
    return np.array([[math.cos(k * L), math.sin(k * L) / Ek], [-Ek * math.sin(k * L), math.cos(k * L)]])


def column_eq(layers, rho_f, c_f, La):
    """f -> residual of the exact coupled equation: layers [(E, rho, L)] from a fixed base, then a fluid column of
    length La closed by a rigid end:  sigma_top + rho_f c_f w cot(k La) u_top = 0  (times sin(k La))."""
    def g(f):
        w = 2 * math.pi * f
        s = np.array([0.0, 1.0])
        for E, rho, L in layers:
            s = layer(E, rho, L, w) @ s
        k = w / c_f
        return s[1] * math.sin(k * La) + rho_f * c_f * w * math.cos(k * La) * s[0]
    return g


def side_faces(m, body, half, zmid):
    fx = [m.find_face([s * half, 0, zmid], body=body) for s in (-1, 1)]
    fy = [m.find_face([0, s * half, zmid], body=body) for s in (-1, 1)]
    return fx, fy


# ------------------------------------------------------------------------------------------------- V1
def v1():
    print("V1 elastic bar closing a water column (coupled modes)")
    Ls, La = 100.0, 200.0
    geo = {"kind": "parts", "path": "", "fragment": True, "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [-10, -10, 0], "size": [20, 20, Ls], "name": "Bar"},
        {"kind": "box", "p0": [-10, -10, Ls], "size": [20, 20, La], "name": "Fluid"}]}}
    m = mesher.run_mesher(geo, "mesh2", 10.0, 0.5, os.path.join(OUT, "v1"))
    bar = m.bodies[m.body_names.index("Bar")]
    fx, fy = side_faces(m, bar, 10, 50)
    E, rho = 5e9, 1200.0
    st = model.StructStudy(type="vibroacoustic", material=mat("polymer", rho, E / 1e9, 0.0), sound_speed=1500.0,
                           fluid_density=1000.0, n_modes=4,
                           fixtures=[model.Fixture("fixed", [m.find_face([0, 0, 0])]), model.Fixture("fix_x", fx),
                                     model.Fixture("fix_y", fy)])
    ex = roots(column_eq([(E, rho, Ls * 1e-3)], 1000.0, 1500.0, La * 1e-3), 10, 12000)[:4]
    print("  exact:", np.round(ex, 3))
    rs = []
    for n in solvers_for(st):
        r = solvers.run(n, st, m, os.path.join(OUT, "v1_" + n))
        rs.append(r)
        for i, (f, e) in enumerate(zip(r.freqs, ex)):
            check(f"{n} mode {i + 1} (Hz)", f, e, 0.001)
    verdict(st, rs)


# ------------------------------------------------------------------------------------------------- V2
def v2():
    print("V2 piston (mass on a spring) closing an air column (coupled modes)")
    L1, L2, La = 5.0, 5.0, 300.0
    geo = {"kind": "parts", "path": "", "fragment": True, "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [-10, -10, 0], "size": [20, 20, L1], "name": "Spring"},
        {"kind": "box", "p0": [-10, -10, L1], "size": [20, 20, L2], "name": "Piston"},
        {"kind": "box", "p0": [-10, -10, L1 + L2], "size": [20, 20, La], "name": "Air"}]}}
    m = mesher.run_mesher(geo, "mesh2", 10.0, 0.3, os.path.join(OUT, "v2"))
    bs, bm = m.bodies[m.body_names.index("Spring")], m.bodies[m.body_names.index("Piston")]
    Es, rs_, Em, rm = 2500.0, 1.0, 1e8, 100.0
    fx1, fy1 = side_faces(m, bs, 10, 2.5)
    fx2, fy2 = side_faces(m, bm, 10, 7.5)
    st = model.StructStudy(type="vibroacoustic", material=mat("spring", rs_, Es / 1e9, 0.0), sound_speed=343.0,
                           fluid_density=1.204, n_modes=4, body_materials={str(bm): mat("mass", rm, Em / 1e9, 0.0)},
                           fixtures=[model.Fixture("fixed", [m.find_face([0, 0, 0])]),
                                     model.Fixture("fix_x", fx1 + fx2), model.Fixture("fix_y", fy1 + fy2)])
    ex = roots(column_eq([(Es, rs_, L1 * 1e-3), (Em, rm, L2 * 1e-3)], 1.204, 343.0, La * 1e-3), 1, 2000)[:4]
    s, mm = Es / (L1 * 1e-3), rm * L2 * 1e-3

    def lumped(f):
        w = 2 * math.pi * f
        k = w / 343.0
        return (s - mm * w * w) * math.sin(k * La * 1e-3) + 1.204 * 343.0 * w * math.cos(k * La * 1e-3)
    lu = roots(lumped, 1, 2000)[:4]
    print("  exact (layered):", np.round(ex, 4), " ideal lumped piston:", np.round(lu, 4))
    rs = []
    for n in solvers_for(st):
        r = solvers.run(n, st, m, os.path.join(OUT, "v2_" + n))
        rs.append(r)
        for i, (f, e) in enumerate(zip(r.freqs, ex)):
            check(f"{n} mode {i + 1} (Hz)", f, e, 0.001)
    verdict(st, rs)


# ------------------------------------------------------------------------------------------------- V3
def rayleigh(pt, a, k, rho, c, U, n_r=80, n_phi=160):
    """Pressure (complex, e^{iwt}) of a baffled piston radius a (m) in the plane z = 0 radiating into z < 0: the
    Rayleigh integral p = i rho c k / (2 pi) int U e^{-ikr'} / r' dS (Gauss-Legendre in radius and angle)."""
    xr, wr = np.polynomial.legendre.leggauss(n_r)
    xp, wp = np.polynomial.legendre.leggauss(n_phi)
    sg = 0.5 * a * (xr + 1)
    ph = math.pi * (xp + 1)
    S, P = np.meshgrid(sg, ph, indexing="ij")
    W = np.outer(0.5 * a * wr, math.pi * wp) * S
    rp = np.sqrt((pt[0] - S * np.cos(P)) ** 2 + (pt[1] - S * np.sin(P)) ** 2 + pt[2] ** 2)
    return 1j * rho * c * k / (2 * math.pi) * U * np.sum(W * np.exp(-1j * k * rp) / rp)


def v3():
    print("V3 baffled circular piston (radiation impedance, on-axis pressure, power, directivity)")
    a, R, zp = 50.0, 250.0, 150.0
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "dims": {"parts": [
        {"kind": "half_sphere", "c": [0, 0, 0], "r": R, "name": "Fluid"},
        {"kind": "cylinder", "p0": [0, 0, 0], "axis": [0, 0, -10], "r": a, "name": "Fluid at the piston"}],
        "clip": {"p0": [0, 0, -R - 5], "size": [R + 5, R + 5, R + 5]}}}
    m = mesher.run_mesher(geo, "mesh2", 20.0, 0.2, os.path.join(OUT, "v3"))
    fp, fo = m.find_face([a / 3, a / 3, 0]), m.find_face([R * S3, R * S3, -R * S3])
    c, rho, U = 343.0, 1.204, 0.01
    st = model.StructStudy(type="vibroacoustic", material=mat("air", rho, 1.0, 0.3), sound_speed=c, fluid_density=rho,
                           n_modes=0, fixtures=[model.Fixture("radiation", [fo])],
                           loads=[model.Load("velocity", [fp], U)], probe=[0, 0, -zp], n_freq=1)
    st.vibro = {"fluid_bodies": list(m.bodies), "center": [0, 0, 0], "dir_radius": 200.0, "dir_axis": [0, 0, -1],
                "dir_ref": [1, 0, 0], "dir_span": 90, "dir_step": 30}
    for ka in (0.5, 1.0, 2.0):
        f = c * ka / (2 * math.pi * a * 1e-3)
        st.f_start = st.f_end = f
        k = ka / (a * 1e-3)
        R1, X1 = 1 - 2 * j1(2 * ka) / (2 * ka), 2 * struve(1, 2 * ka) / (2 * ka)
        z = zp * 1e-3
        pax = 2 * rho * c * U * abs(math.sin(0.5 * k * (math.sqrt(z * z + (a * 1e-3) ** 2) - z)))
        Wex = 0.5 * rho * c * U ** 2 * math.pi * (a * 1e-3) ** 2 * R1
        print(f" ka = {ka:g} ({f:.2f} Hz): R1 {R1:.5f}, X1 {X1:.5f}")
        rs = []
        for n in solvers_for(st):
            r = solvers.run(n, st, m, os.path.join(OUT, f"v3_{n}_{ka:g}"))
            rs.append(r)
            v = r.vibro
            Z = 4 * v["va_fsrc"][0][0] / (U * math.pi * (a * 1e-3) ** 2 * rho * c)     # quarter model -> whole piston
            check(f"{n} R1 (normalised radiation resistance)", Z.real, R1, 0.01)
            check(f"{n} X1 (normalised radiation reactance)", Z.imag, X1, 0.02)
            check(f"{n} |p| on the axis at z = {zp:g} mm (Pa)", abs(v["va_pp"][0]), pax, 0.02)
            check(f"{n} radiated power (W, whole piston)", 4 * v["va_power"][0], Wex, 0.01)
            ring = np.abs(v["va_ring"][0])
            pts = 200e-3 * np.stack([np.sin(np.radians(v["va_ring_ang"])), 0 * v["va_ring_ang"],
                                     -np.cos(np.radians(v["va_ring_ang"]))], axis=1)
            exr = np.array([abs(rayleigh(p, a * 1e-3, k, rho, c, U)) for p in pts])
            for ang, pv, pe in zip(v["va_ring_ang"], ring, exr):
                check(f"{n} directivity |p| at {ang:g} deg, r = 200 mm (Pa)", pv, pe, 0.02, scale=exr.max())
        verdict(st, rs)


# ------------------------------------------------------------------------------------------------- V4
def v4():
    print("V4 pulsating sphere (velocity-driven, radiated pressure and power)")
    a, R = 100.0, 300.0
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "shell_sphere", "c": [0, 0, 0], "r_in": a, "r_out": R, "name": "Fluid"}],
        "clip": {"p0": [0, 0, 0], "size": [R + 10, R + 10, R + 10]}}}
    m = mesher.run_mesher(geo, "mesh2", 25.0, 0.3, os.path.join(OUT, "v4"))
    fi, fo = m.find_face([a * S3] * 3), m.find_face([R * S3] * 3)
    c, rho, U, rp = 343.0, 1.204, 0.01, 200.0
    st = model.StructStudy(type="vibroacoustic", material=mat("air", rho, 1.0, 0.3), sound_speed=c, fluid_density=rho,
                           n_modes=0, fixtures=[model.Fixture("radiation", [fo])],
                           loads=[model.Load("velocity", [fi], U)], probe=[rp * S3] * 3, n_freq=1)
    st.vibro = {"fluid_bodies": list(m.bodies), "center": [0, 0, 0], "dir_radius": rp, "dir_axis": [0, 0, 1],
                "dir_ref": [1, 1, 0], "dir_span": 90, "dir_step": 30}
    for ka in (0.5, 1.0, 2.0):
        f = c * ka / (2 * math.pi * a * 1e-3)
        st.f_start = st.f_end = f
        pex = rho * c * U * (a / rp) * abs(1j * ka / (1 + 1j * ka))
        Wex = 2 * math.pi * (a * 1e-3) ** 2 * rho * c * U ** 2 * ka ** 2 / (1 + ka ** 2)
        print(f" ka = {ka:g} ({f:.2f} Hz)")
        rs = []
        for n in solvers_for(st):
            r = solvers.run(n, st, m, os.path.join(OUT, f"v4_{n}_{ka:g}"))
            rs.append(r)
            v = r.vibro
            check(f"{n} |p| at r = {rp:g} mm (Pa)", abs(v["va_pp"][0]), pex, 0.005)
            check(f"{n} radiated power (W, whole sphere)", 8 * v["va_power"][0], Wex, 0.005)
            for ang, pv in zip(v["va_ring_ang"], np.abs(v["va_ring"][0])):
                check(f"{n} |p| on the ring at {ang:g} deg (Pa)", pv, pex, 0.005)
        verdict(st, rs)


# ------------------------------------------------------------------------------------------------- V5
def shell_exact(f, a, b, E, nu, rs, rho, c, P, rp):
    """Elastic spherical shell a < r < b under internal pressure P (Pa) radiating into a fluid: (|u(b)|, |p(rp)|,
    power W). Radial displacement u = A j1(K r) + B y1(K r) (K = w / c_L), sigma_rr = (lam + 2 mu) u' + 2 lam u / r;
    p = C h0^(2)(k r); sigma_rr(a) = -P, sigma_rr(b) = -p(b), rho w^2 u(b) = dp/dr(b)."""
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    cl = math.sqrt((lam + 2 * mu) / rs)
    w = 2 * math.pi * f
    K, k = w / cl, w / c

    def u(r, i):
        return spherical_jn(1, K * r) if i == 0 else spherical_yn(1, K * r)

    def du(r, i):
        return K * (spherical_jn(1, K * r, True) if i == 0 else spherical_yn(1, K * r, True))

    def srr(r, i):
        return (lam + 2 * mu) * du(r, i) + 2 * lam * u(r, i) / r

    def h0(x):
        return spherical_jn(0, x) - 1j * spherical_yn(0, x)

    def dh0(x):
        return spherical_jn(0, x, True) - 1j * spherical_yn(0, x, True)
    M = np.array([[srr(a, 0), srr(a, 1), 0], [srr(b, 0), srr(b, 1), h0(k * b)],
                  [rho * w * w * u(b, 0), rho * w * w * u(b, 1), -k * dh0(k * b)]], complex)
    A, B, C = np.linalg.solve(M, np.array([-P, 0, 0], complex))
    ub = A * u(b, 0) + B * u(b, 1)
    W = 0.5 * np.real(C * h0(k * b) * np.conj(1j * w * ub)) * 4 * math.pi * b * b
    return abs(ub), abs(C * h0(k * rp)), W


def v5():
    print("V5 elastic spherical shell under internal pressure radiating into water (coupled exterior)")
    a, b, R, rp = 80.0, 100.0, 250.0, 200.0
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "dims": {"parts": [
        {"kind": "shell_sphere", "c": [0, 0, 0], "r_in": a, "r_out": b, "name": "Shell"},
        {"kind": "shell_sphere", "c": [0, 0, 0], "r_in": b, "r_out": R, "name": "Fluid"}],
        "clip": {"p0": [0, 0, 0], "size": [R + 5, R + 5, R + 5]}}}
    m = mesher.run_mesher(geo, "mesh2", 22.0, 0.3, os.path.join(OUT, "v5"))
    E, nu, rs_ = 70e9, 0.33, 2700.0
    c, rho, P = 1500.0, 1000.0, 1e-3
    fi, fo = m.find_face([30, 30, 30]), m.find_face([R * S3] * 3)
    st = model.StructStudy(type="vibroacoustic", material=mat("aluminium", rs_, E / 1e9, nu), sound_speed=c,
                           fluid_density=rho, n_modes=0, harm_zeta=0.0,
                           fixtures=[model.Fixture("radiation", [fo]), model.Fixture("fix_x", [m.find_face([0, 55, 55])]),
                                     model.Fixture("fix_y", [m.find_face([55, 0, 55])]),
                                     model.Fixture("fix_z", [m.find_face([55, 55, 0])])],
                           loads=[model.Load("pressure", [fi], P)], probe=[rp * S3] * 3, n_freq=1,
                           dyn_probe=[b * S3] * 3)
    st.vibro = {"center": [0, 0, 0]}
    for f in [float(x) for x in os.environ.get("VA_V5_F", "2000,5000,10000").split(",")]:
        st.f_start = st.f_end = f
        ue, pe, We = shell_exact(f, a * 1e-3, b * 1e-3, E, nu, rs_, rho, c, P * 1e6, rp * 1e-3)
        print(f" {f:g} Hz")
        rs = []
        for n in solvers_for(st):
            r = solvers.run(n, st, m, os.path.join(OUT, f"v5_{n}_{f:g}"))
            rs.append(r)
            v = r.vibro
            check(f"{n} |u| of the shell's outer face (m)", float(va.u_amp(v["va_up"][0])[0]), ue, 0.01)
            check(f"{n} |p| at r = {rp:g} mm (Pa)", abs(v["va_pp"][0]), pe, 0.01)
            check(f"{n} radiated power (W, whole sphere)", 8 * v["va_power"][0], We, 0.01)
        verdict(st, rs)


# ------------------------------------------------------------------------------------------------- V6 / V7
LIAO = [33.547, 46.578, 78.571, 84.757, 125.018, 137.218, 160.962, 172.166]
LIAO_FEM = [33.509, 46.513, 78.413, 84.577, 124.670, 136.810, 160.420, 171.570]


def liao_model():
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [0, 0, 0], "size": [290, 350, 140], "name": "Fluid"}]}}
    m = mesher.run_mesher(geo, "mesh2", 25.0, 0.5, os.path.join(OUT, "v6"))
    st = model.StructStudy(type="vibroacoustic", material=mat("aluminium", 2700.0, 72.0, 0.3), sound_speed=1500.0,
                           fluid_density=1000.0, n_modes=8)
    st.vibro = {"plates": [{"faces": [m.find_face([145, 175, 140])], "thickness": 1.5, "edge": "simply",
                            "refine": 3}]}
    return m, st


def v6():
    print("V6 published: water-filled cavity with a simply supported plate (Liao et al. 2021, Table 2)")
    m, st = liao_model()
    rs = []
    for n in solvers_for(st):
        t = time.time()
        r = solvers.run(n, st, m, os.path.join(OUT, "v6_" + n))
        rs.append(r)
        print(f"  {n}: {np.round(r.freqs, 3)} ({time.time() - t:.0f} s)")
        for i, (f, e) in enumerate(zip(r.freqs, LIAO)):
            check(f"{n} mode {i + 1} (Hz) [their FEM {LIAO_FEM[i]}]", f, e, 0.01)
    verdict(st, rs)


def v7():
    print("V7 driven plate cavity (air-filled): verdict over a sweep (pressure on the plate)")
    # (with water the 1 Pa on the plate is almost all carried by the nearly incompressible water: the plate's net load
    # is a small difference and its displacement an ill-conditioned output - air makes the plate do the work)
    m, st = liao_model()
    st.sound_speed, st.fluid_density = 343.0, 1.204
    st.n_modes = 0
    st.vibro["plates"][0]["refine"] = 2
    st.loads = [model.Load("pressure", st.vibro["plates"][0]["faces"], 1e-6)]          # 1 Pa
    st.probe = [100.0, 120.0, 70.0]
    st.dyn_probe = [145.0, 175.0, 140.0]
    st.f_start, st.f_end, st.n_freq = 40.0, 160.0, 3
    rs = [solvers.run(n, st, m, os.path.join(OUT, "v7_" + n)) for n in solvers_for(st)]
    for r in rs:
        print(f"  {r.solver}: |p| {np.round(np.abs(r.vibro['va_pp']), 5)} Pa, |w| "
              f"{np.round(va.u_amp(r.vibro['va_up']) * 1e6, 5)} um")
    status = verdict(st, rs)
    good = status == "verified"
    OK[0] &= good
    print(f"  verdict {status}  {'PASS' if good else 'FAIL'}")


def verdict(st, rs):
    if len(rs) < 2:
        return "single"
    status, names, rows, worst = solvers.verdict(st, rs)
    lone = [k for k, v, sp in rows if sp is None]
    print(f"  verdict: {status}, worst spread {worst * 100:.3f} % over {len(rows)} outputs"
          + (f"; one solver only: {lone}" if lone else ""))
    if status not in ("verified",):
        OK[0] = False
        print("  verdict FAIL")
    return status


def main():
    only = sys.argv[1:]
    for name, fn in (("V1", v1), ("V2", v2), ("V3", v3), ("V4", v4), ("V5", v5), ("V6", v6), ("V7", v7)):
        if only and name not in only:
            continue
        t = time.time()
        fn()
        print(f"  ({time.time() - t:.0f} s)")
    print("ALL PASS" if OK[0] else "SOME FAIL")
    return 0 if OK[0] else 1


if __name__ == "__main__":
    sys.exit(main())
