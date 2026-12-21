"""Full-wave electromagnetics on CAD (close-out C7): FEniCSx N1curl-2 and Elmer VectorHelmholtz against exact and
published answers, and against each other (the study's own verdict must be VERIFIED). Sources and quotes:
docs/research_fullwave.md.

M0 Mie series (modules/fullwave/exact.py) against published values: Bohren & Huffman's m = 1.55 sphere (Q_ext 3.10543,
   Q_back 2.92534), m = 1.55 + 0.1i (Q_ext 2.86165188243, Q_sca 1.66424911991, Q_back 0.20599534080), Wiscombe MIEV0
   old test cases 1 and 2 (m = 1.5: x = 10 Q_sca 2.8820, x = 100 Q_sca 2.0944; back-scatter from S1(180)), and a
   conducting sphere (MIEV0 case 2, x = 0.101: Q_ext = Q_sca 0.000348).
C1 rectangular cavity 0.9 x 0.4 x 0.9 in, copper-like 5.7e7 S/m: TE101 9.273 GHz, Q 7770 (COMSOL application note,
   analytic) + the exact TE102 / TE201; C2 circular cylinder R 0.48 in, h 0.4 in: TM010 9.412 GHz, Q 8065;
   C3 sphere R 13.5 mm: TM 9.698 GHz (three-fold), Q 14594.
W1 WR-90 straight guide (TE10 ports): |S11| = 0, |S21| = 1, phase -beta L.  W2 a dielectric block (eps_r 2.2) filling
   the guide for 10 mm: S11 and S21 from the exact transmission-line solution.  W3 coaxial air line (TEM ports).
S1 PEC sphere ka = 1 (Mie): monostatic RCS and the bistatic E- and H-plane cuts.  S2 dielectric sphere eps_r 4, ka = 1.

    python tests/bench_fullwave.py [case ...]
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.structural.model import StructStudy  # noqa: E402
from solverstudio.modules.fullwave import fullwave as fwm, exact as ex, fw_core as core  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "fullwave")
C = 299792458.0
INCH = 25.4
OK = [True]


def report(tag, good, txt):
    OK[0] &= bool(good)
    print(f"{tag}: {txt}  {'PASS' if good else 'FAIL'}", flush=True)


def solve(tag, geo, fw_fn):
    """fw_fn(tess) -> fw settings. Runs every installed full-wave solver; returns (results, verdict, mesh, tess)."""
    wd = os.path.join(OUT, tag)
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(wd, "tess"))
    st = StructStudy(name=tag, type="fullwave")
    st.fw = fw_fn(tess)
    iss = fwm.issues(st, tess)
    if iss:
        raise RuntimeError("; ".join(iss))
    t0 = time.time()
    m = fwm.mesh_study(st, geo, tess, wd)
    res = []
    for n in fwm.available():
        r = fwm.run(n, st, m, wd, tess=tess)
        res.append(r)
    v = fwm.verdict(st, res)
    print(f"  {tag}: {m.summary()}, solvers {[r.solver for r in res]}, {time.time() - t0:.0f} s; verdict {v[0]} "
          f"(largest difference {v[3]:.2f} of its tolerance)", flush=True)
    return res, v, m, tess


# ----------------------------------------------------------------------------------------------------- M0
def m0():
    x = 2 * np.pi * 0.525 / 0.6328
    q = ex.mie_efficiencies(x, 1.55)
    report("M0 B&H m 1.55", abs(q[0] - 3.10543) < 1e-5 and abs(q[2] - 2.92534) < 1e-5,
           f"Q_ext {q[0]:.6f} (3.10543), Q_back {q[2]:.6f} (2.92534)")
    q = ex.mie_efficiencies(x, 1.55 + 0.1j)
    report("M0 B&H m 1.55+0.1i", abs(q[0] - 2.86165188243) < 1e-8 and abs(q[1] - 1.66424911991) < 1e-8
           and abs(q[2] - 0.20599534080) < 1e-8, f"Q_ext {q[0]:.11f}, Q_sca {q[1]:.11f}, Q_back {q[2]:.11f}")
    for x, qs, s1 in ((10.0, 2.8820, 4.322 + 4.868j), (100.0, 2.0944, 40.77 + 51.75j)):
        q = ex.mie_efficiencies(x, 1.5)
        qb = abs(2 * s1 / x) ** 2
        report(f"M0 Wiscombe m 1.5 x {x:g}", abs(q[1] - qs) < 1e-4 and abs(q[2] - qb) / qb < 2e-3,
               f"Q_sca {q[1]:.5f} ({qs}), Q_back {q[2]:.5f} ({qb:.5f} from S1(180) = {s1})")
    q = ex.mie_efficiencies(0.101, None)
    report("M0 Wiscombe conducting x 0.101", abs(q[0] - 0.000348) < 1e-6, f"Q_ext = Q_sca {q[0]:.6f} (0.000348)")


# ----------------------------------------------------------------------------------------------------- F0
def f0():
    """The far-field transform (fw_core.far_field on the Huygens sphere of a real solve mesh, quadratic triangles)
    against the exact field of an oscillating dipole (Wikipedia 'Dipole', docs/research_fullwave.md 6)."""
    from solverstudio.modules.fullwave import fwmesh
    k = 0.1
    m = fwmesh.run({"kind": "sphere", "dims": {"r": 10.0}}, {"mode": "open", "bodies": {"1": {"kind": "pec"}},
                                                              "air_margin": 0.4}, 2 * np.pi / k, os.path.join(OUT, "F0"),
                   epw=5)
    c = m.center
    P = m.nodes - c
    r = np.linalg.norm(P, axis=1)
    rh = P / np.maximum(r, 1e-12)[:, None]
    zh = np.array([0.0, 0.0, 1.0])
    g = np.exp(1j * k * r)
    rxz = np.cross(rh, zh)
    H = k ** 2 * rxz * (g / r * (1 - 1 / (1j * k * r)))[:, None]
    E = (k ** 2 * np.cross(rxz, rh) * (g / r)[:, None]
         + (3 * rh * (rh @ zh)[:, None] - zh[None, :]) * ((1 / r ** 3 - 1j * k / r ** 2) * g)[:, None])
    from solverstudio.modules.fullwave.fwmesh import HUYGENS_TAG
    T = fwm.tri6(m, [HUYGENS_TAG])
    _A, nrm = core.tri_geom(m.nodes, T[:, :3])
    nrm = nrm * np.sign(np.einsum("ij,ij->i", nrm, m.nodes[T].mean(1) - c))[:, None]
    th = np.radians([10, 30, 60, 90, 120, 150])
    dirs = np.stack([np.sin(th), np.zeros_like(th), np.cos(th)], axis=1)
    Et, Ep = core.far_field(P, T, nrm, E, H, k, dirs)
    err = float(np.max(np.abs(np.abs(Et) / (k * k * np.sin(th)) - 1)))
    report("F0 far-field transform (dipole)", err < 1e-3 and float(np.max(np.abs(Ep))) < 1e-5 * k * k,
           f"|r E_theta| / exact - 1 at 10-150 deg: largest {err:.2e}; |E_phi| {float(np.max(np.abs(Ep))):.1e}")


# ----------------------------------------------------------------------------------------------------- cavities
def cavity(tag, geo, f_ex, q_ex, n=1, f_tol=0.005, q_tol=0.03, extra=None, epw=6, circle=32):
    def fw_fn(_t):
        return {"mode": "interior", "eigen": True, "n_modes": n, "walls": "metal", "wall_sigma": 5.7e7,
                "f_start": f_ex, "f_end": f_ex, "n_freq": 1, "epw": epw, "circle": circle}
    res, v, m, _t = solve(tag, geo, fw_fn)
    for r in res:
        f = np.asarray(r.fw["eig_f"])
        q = np.asarray(r.fw["eig_Q"])
        ef = abs(f[0] - f_ex) / f_ex
        eq = abs(q[0] - q_ex) / q_ex
        good = ef < f_tol and eq < q_tol
        txt = f"{r.solver.split(' ')[0]}: f {f[0] / 1e9:.5f} GHz ({f_ex / 1e9:.5f}, {ef * 100:.3f} %), Q {q[0]:.0f} " \
              f"({q_ex:.0f}, {eq * 100:.2f} %)"
        if extra:
            for i, fe in extra:
                e_ = abs(f[i] - fe) / fe
                good &= e_ < f_tol
                txt += f"; mode {i + 1} {f[i] / 1e9:.5f} ({fe / 1e9:.5f}, {e_ * 100:.3f} %)"
        report(f"{tag} {r.solver.split(' ')[0]}", good, txt)
    report(f"{tag} verdict", v[0] == "verified" and len(res) == 2, f"{v[0]} on {[r.solver.split(' ')[0] for r in res]}")


def c1():
    a, b, d = 0.9 * INCH, 0.4 * INCH, 0.9 * INCH
    modes = ex.rect_modes(a / 1e3, b / 1e3, d / 1e3, n=3)
    # COMSOL application note (analytic): TE101 9.273 GHz, Q 7770; exact TE102 = TE201 (degenerate)
    cavity("C1 rectangular", {"kind": "box", "dims": {"x": a, "y": b, "z": d}}, 9.273e9, 7770.0, n=3,
           extra=[(1, modes[1][0]), (2, modes[2][0])])


def c2():
    cavity("C2 cylinder", {"kind": "cylinder", "dims": {"r": 0.48 * INCH, "h": 0.4 * INCH}}, 9.412e9, 8065.0,
           f_tol=0.004, q_tol=0.03)


def c3():
    # the faceted sphere converges as (1 / elements per circle)^2: 32 gave f +0.48 %, Q -3.9 %; 48 gives +0.21 %,
    # -2.9 % (2026-12-13; the two solvers agree to 1e-5 on both - the error is the flat facets', shared)
    cavity("C3 sphere", {"kind": "sphere", "dims": {"r": 13.5}}, 9.698e9, 14594.0, n=3, f_tol=0.004, q_tol=0.035,
           extra=[(1, 9.698e9), (2, 9.698e9)], circle=48)


def c4():
    """Quarter-wave coaxial cavity: a closed can (radius 8, 60 mm long) with a 50 mm stub (radius 2.5) on its bottom. Its
    lowest mode is the stub's quarter wave, far BELOW the can's own modes (the solvers' first guess is 14 GHz; until
    2026-12-21 both dropped this mode and called the next one the first). Bounds of the exact frequency: c / 4 L with the
    stub's own length (no field at the open end) and with the length extended by the whole gap to the wall."""
    os.makedirs(os.path.join(OUT, "C4"), exist_ok=True)
    step = os.path.join(OUT, "C4", "stub.step")
    import subprocess
    subprocess.run([sys.executable, "-c", "import gmsh, sys; gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0); "
                    "o = gmsh.model.occ; a = o.addCylinder(0,0,0, 0,0,60, 8); b = o.addCylinder(0,0,0, 0,0,50, 2.5); "
                    "o.cut([(3, a)], [(3, b)]); o.synchronize(); gmsh.write(sys.argv[1]); gmsh.finalize()", step], check=True)
    hi, lo = C / (4 * 0.050), C / (4 * 0.0555)
    res, v, _m, _t = solve("C4 stub", {"kind": "file", "path": step, "dims": {}}, lambda t: {
        "mode": "interior", "eigen": True, "n_modes": 2, "epw": 6, "circle": 24})
    for r in res:
        f = np.sort(np.asarray(r.fw["eig_f"], float))
        report(f"C4 {r.solver.split(' ')[0]}", lo <= f[0] <= hi, f"lowest mode {f[0] / 1e9:.4f} GHz (quarter wave: {lo / 1e9:.3f} "
               f"to {hi / 1e9:.3f}), next {f[1] / 1e9:.4f} GHz (three-quarter wave: about {3 * hi / 1e9:.2f})")
    report("C4 verdict", v[0] == "verified", v[0])


# ----------------------------------------------------------------------------------------------------- waveguides
def te10(f, a, er=1.0):
    k = 2 * np.pi * f / C * 1e-3
    return np.sqrt(complex(k * k * er - (np.pi / a) ** 2)), k


def w1():
    a, b, L = 22.86, 10.16, 40.0
    geo = {"kind": "box", "dims": {"x": a, "y": b, "z": L}}
    res, v, _m, _t = solve("W1 WR-90 line", geo, lambda t: {
        "mode": "interior", "ports": [{"faces": [t.find_face([0, 0, 0])]}, {"faces": [t.find_face([0, 0, L])]}],
        "f_start": 8e9, "f_end": 12e9, "n_freq": 3, "epw": 6})
    for r in res:
        S, f = r.fw["S"], r.fw["freqs"]
        worst = 0.0
        for i in range(len(f)):
            be, _k = te10(f[i], a)
            s21 = np.exp(-1j * be.real * L)                  # exp(+j w t): exp(-j beta L)
            worst = max(worst, abs(S[i, 0, 0]), abs(S[i, 1, 0] - s21), abs(S[i, 0, 1] - s21))
        report(f"W1 {r.solver.split(' ')[0]}", worst < 0.01,
               f"largest |S - exact| over 8-12 GHz {worst:.4f} (|S11| {np.abs(S[:, 0, 0]).round(4).tolist()}, "
               f"|S21| {np.abs(S[:, 1, 0]).round(4).tolist()})")
    report("W1 verdict", v[0] == "verified", v[0])


def w2():
    a, b, L0, t, er = 22.86, 10.16, 15.0, 10.0, 2.2
    parts = [{"kind": "box", "p0": [-a / 2, -b / 2, 0.0], "size": [a, b, L0], "name": "air in"},
             {"kind": "box", "p0": [-a / 2, -b / 2, L0], "size": [a, b, t], "name": "dielectric"},
             {"kind": "box", "p0": [-a / 2, -b / 2, L0 + t], "size": [a, b, L0], "name": "air out"}]
    geo = {"kind": "parts", "dims": {"parts": parts}, "fragment": True}

    def fw_fn(tess):
        diel = next(bd for bd, nm in zip(tess.bodies, tess.body_names) if nm == "dielectric")
        return {"mode": "interior", "bodies": {str(diel): {"kind": "dielectric", "eps_r": er}},
                "ports": [{"faces": [tess.find_face([0, 0, 0])]}, {"faces": [tess.find_face([0, 0, 2 * L0 + t])]}],
                "f_start": 8e9, "f_end": 12e9, "n_freq": 3, "epw": 6}
    res, v, _m, _t = solve("W2 dielectric block", geo, fw_fn)
    for r in res:
        S, f = r.fw["S"], r.fw["freqs"]
        worst, rows = 0.0, []
        for i in range(len(f)):
            b0, k = te10(f[i], a)
            b1, _ = te10(f[i], a, er)
            z0, z1 = k / b0, k / b1                          # TE wave impedances / eta0
            rr = (z1 - z0) / (z1 + z0)
            e2 = np.exp(-2j * b1 * t)
            s11 = rr * (1 - e2) / (1 - rr * rr * e2) * np.exp(-2j * b0 * L0)
            s21 = (1 - rr * rr) * np.exp(-1j * b1 * t) / (1 - rr * rr * e2) * np.exp(-2j * b0 * L0)
            worst = max(worst, abs(S[i, 0, 0] - s11), abs(S[i, 1, 0] - s21))
            rows.append(f"{f[i] / 1e9:g} GHz |S11| {abs(S[i, 0, 0]):.4f} ({abs(s11):.4f}) |S21| {abs(S[i, 1, 0]):.4f} "
                        f"({abs(s21):.4f})")
        report(f"W2 {r.solver.split(' ')[0]}", worst < 0.015, f"largest |S - exact| {worst:.4f}: " + "; ".join(rows))
    report("W2 verdict", v[0] == "verified", v[0])


def w3():
    ri, ro, L = 1.5, 3.45, 20.0              # air line, 60 ln(ro/ri) = 50.0 ohm
    geo = {"kind": "tube", "dims": {"ro": ro, "ri": ri, "h": L}}
    res, v, _m, _t = solve("W3 coaxial line", geo, lambda t: {
        "mode": "interior", "ports": [{"faces": [t.find_face([0, 2.5, 0])]}, {"faces": [t.find_face([0, 2.5, L])]}],
        "f_start": 2e9, "f_end": 6e9, "n_freq": 3, "epw": 8})
    for r in res:
        S, f = r.fw["S"], r.fw["freqs"]
        worst = 0.0
        for i in range(len(f)):
            k = 2 * np.pi * f[i] / C * 1e-3
            worst = max(worst, abs(S[i, 0, 0]), abs(S[i, 1, 0] - np.exp(-1j * k * L)))
        report(f"W3 {r.solver.split(' ')[0]}", worst < 0.02, f"largest |S - exact| over 2-6 GHz {worst:.4f} "
                                                              f"(|S11| {np.abs(S[:, 0, 0]).round(4).tolist()})")
    report("W3 verdict", v[0] == "verified", v[0])


# ----------------------------------------------------------------------------------------------------- scattering
def sphere_scatter(tag, eps_r, ka=1.0, R=10.0, tol=0.05, epw=5, margin=0.4):
    k = ka / R
    f = k * C * 1e3 / (2 * np.pi)
    geo = {"kind": "sphere", "dims": {"r": R}}
    kind = {"kind": "pec"} if eps_r is None else {"kind": "dielectric", "eps_r": eps_r}
    res, v, _m, _t = solve(tag, geo, lambda t: {
        "mode": "open", "bodies": {str(t.bodies[0]): kind}, "plane_wave": {"dir": [0, 0, -1], "pol": [1, 0, 0]},
        "f_start": f, "f_end": f, "n_freq": 1, "epw": epw, "air_margin": margin})
    mono = ex.mie_monostatic(R, f, eps_r)
    for r in res:
        fw = r.fw
        em = abs(fw["rcs_mono"][0] - mono) / mono
        ang = np.radians(fw["rcs_angles"])
        eE = np.max(np.abs(fw["rcs_E"][0] - ex.mie_rcs(R, f, ang, eps_r, "E"))) / np.max(ex.mie_rcs(R, f, ang, eps_r, "E"))
        eH = np.max(np.abs(fw["rcs_H"][0] - ex.mie_rcs(R, f, ang, eps_r, "H"))) / np.max(ex.mie_rcs(R, f, ang, eps_r, "H"))
        report(f"{tag} {r.solver.split(' ')[0]}", em < tol and eE < tol and eH < tol,
               f"monostatic {fw['rcs_mono'][0]:.2f} mm² (Mie {mono:.2f}, {em * 100:.2f} %), bistatic cuts: largest "
               f"error {eE * 100:.2f} % (E-plane), {eH * 100:.2f} % (H-plane) of the peak")
    report(f"{tag} verdict", v[0] == "verified", v[0])


def s1():
    sphere_scatter("S1 PEC sphere ka 1", None)


def s2():
    sphere_scatter("S2 dielectric sphere eps_r 4 ka 1", 4.0)


# ----------------------------------------------------------------------------------------------------- antenna
def a1():
    """A coaxial-fed monopole on a square ground plate (a CAD assembly in air): the power balance of a lossless antenna
    - the power radiated through the far-field sphere equals the power the port delivers, P_inc (1 - |S11|^2) - checks
    the port normalisation, the far field and the gain together; both solvers must agree on |S11|, gain and
    directivity. (The monopole's own gain has no exact value on a finite plate.)"""
    G, t, ri, ro, Lc, h = 60.0, 2.0, 1.5, 3.45, 10.0, 24.0
    parts = [{"kind": "box", "p0": [-G / 2, -G / 2, -t], "size": [G, G, t], "name": "ground"},
             {"kind": "cylinder", "p0": [0, 0, -t - Lc], "axis": [0, 0, Lc + t], "r": ro, "name": "coax"},
             {"kind": "cylinder", "p0": [0, 0, -t - Lc - 1.0], "axis": [0, 0, Lc + 1.0], "r": ro + 1.0, "name": "outer"},
             {"kind": "cylinder", "p0": [0, 0, -t - Lc], "axis": [0, 0, Lc + t + h], "r": ri, "name": "wire"}]
    geo = {"kind": "parts", "dims": {"parts": parts}, "fragment": True}

    def fw_fn(tess):
        bodies = {}
        fb = np.asarray(tess.face_body)
        for bd in tess.bodies:
            P = tess.nodes[tess.face_nodes([int(f) for f in fb[fb[:, 1] == bd, 0]])]
            w = float(np.ptp(P[:, 0]))
            # the coaxial air pieces (an annulus as wide as the outer conductor's bore) are field region; every other
            # piece (wire, outer conductor with its end cap, ground plate) is a perfect conductor
            air = abs(w - 2 * ro) < 0.05 and float(P[:, 2].max()) <= 1e-6
            bodies[str(int(bd))] = {"kind": "vacuum" if air else "pec"}
        port = tess.find_face([0, 0.5 * (ri + ro), -t - Lc])
        return {"mode": "open", "bodies": bodies, "ports": [{"faces": [port], "name": "Feed"}],
                "f_start": 2.6e9, "f_end": 3.4e9, "n_freq": 3, "epw": 6, "air_margin": 0.4}
    res, v, _m, _t = solve("A1 monopole", geo, fw_fn)
    for r in res:
        fw = r.fw
        eff = np.asarray(fw["rad_eff"])
        s11 = np.abs(fw["S"][:, 0, 0])
        g = 10 * np.log10(fw["gain"])
        report(f"A1 {r.solver.split(' ')[0]}", float(np.max(np.abs(eff - 1))) < 0.03,
               f"radiated / accepted power {eff.round(4).tolist()} (lossless: 1), |S11| {s11.round(3).tolist()}, "
               f"peak gain {g.round(2).tolist()} dBi")
    report("A1 verdict", v[0] == "verified", v[0])
    pc = fwm.power_check(res)
    report("A1 power check shown to the user", pc is not None and pc[0], pc[1] if pc else "none")
    from types import SimpleNamespace as NS
    bad = [fwm.power_check([NS(solver="x", fw={"rad_eff": np.array(e), "lossless": ll})])[0]
           for e, ll in (([1.0, 1.05], True), ([0.95], True), ([1.05], False), ([0.6], False), ([1.02], True))]
    report("A1 power check rules", bad == [False, False, False, True, True], "too much power always flagged, too "
           f"little only without losses: {bad}")


CASES = {"M0": m0, "F0": f0, "C1": c1, "C2": c2, "C3": c3, "C4": c4, "W1": w1, "W2": w2, "W3": w3, "S1": s1, "S2": s2, "A1": a1}


def main():
    os.makedirs(OUT, exist_ok=True)
    want = [a.upper() for a in sys.argv[1:]] or list(CASES)
    if len(fwm.available()) < 2:
        print(f"needs FEniCSx (Windows solver pack) and Elmer; installed: {fwm.available()}  FAIL")
        return 1
    for k in want:
        try:
            CASES[k]()
        except Exception as e:  # noqa: BLE001 - a case that cannot run is a failure, reported as such
            report(k, False, f"error: {e}")
    print("ALL PASS" if OK[0] else "SOME FAIL")
    return 0 if OK[0] else 1


if __name__ == "__main__":
    sys.exit(main())
