"""OpenRadioss solver of the air-bending model (vbend.py): explicit dynamics, quasi-static punch speed with mass
scaling, the same hex8 sheet (one-point solids, Isolid 1, 10 through the thickness), law 2 (a + b eps_p^n), the
punch tip and the die shoulder as
cylindrical rigid walls (/RWALL/CYL) with Coulomb friction. Independent of CalculiX (implicit, contact elements):
its own element, plasticity, contact and time integration. The punch wall's node is driven by /IMPVEL (down, back
up); the angle after release is the mean of the settled sheet over the last part of the run (the explicit sheet
rings about its equilibrium).

Valid while the sheet stays on the punch tip radius and the die shoulder radius (the walls are full cylinders, the
tools' flanks are not modelled): strokes before the sheet reaches the flanks.

Units in the deck: kg, mm, ms (stress GPa, force kN, velocity m/s).
"""
from __future__ import annotations

import csv
import glob
import math
import os

import numpy as np

from .vbend import VBend, sheet_mesh, bend_angle


def _i(v):
    return f"{int(v):10d}"


def _f(v):
    s = f"{float(v):20.10g}"
    return s if len(s) <= 20 else f"{float(v):20.6e}"


def jc_of(p: VBend):
    """(a, b, n) of the law a + b eps_p^n in MPa: p.flow must be such a law (vbend.jc_table)."""
    if not p.flow:
        return None
    if len(p.flow) == 2 and p.flow[0][1] == p.flow[1][1]:
        return p.flow[0][1], 0.0, 1.0
    jc = getattr(p, "jc", None)
    if jc:
        return jc
    raise ValueError("OpenRadioss here takes a perfectly plastic sheet or the law a + b eps_p^n (VBend.jc)")


def write(p: VBend, workdir, job="vb", speed=0.05, settle=0.3):
    """speed: punch speed (m/s = mm/ms); settle: extra run time after the release, as a multiple of the stroke time."""
    Ps, Hs, (nx, ny, nz), idx = sheet_mesh(p)
    N = len(Ps)
    RP = N + 1
    # the punch's speed ramps up and down (5 % of the plateau time each): the plateau is lengthened by one ramp so the
    # punch travels the full stroke - with the ramps inside the plateau time it went 0.95 x the stroke while CalculiX
    # went the whole stroke (found by the code review of 2026-12-24)
    ramp = 0.05 * p.stroke / speed
    t1 = p.stroke / speed + ramp                            # ms down, then the same time up
    t_end = t1 * (2 + settle)
    L = ["#RADIOSS STARTER", "/BEGIN", job, "      2026         0",
         "                  kg                  mm                  ms",
         "                  kg                  mm                  ms", "/TITLE", "SolverStudio air bending",
         "/NODE"]
    L += [_i(i + 1) + _f(x) + _f(y) + _f(z) for i, (x, y, z) in enumerate(Ps)]
    L.append(_i(RP) + _f(0.0) + _f(0.0) + _f(p.t + p.Rp))
    a_mpa, b_mpa, n = jc_of(p) or (1e6, 0.0, 1.0)
    rho = p.rho * 1e3                                       # tonne/mm^3 -> kg/mm^3
    L += ["/MAT/PLAS_JOHNS/1", "sheet",
          "#              RHO_I", _f(rho) + _f(0),
          "#                  E                  Nu     Iflag    flagVP", _f(p.E * 1e-3) + _f(p.nu) + _i(0) + _i(0),
          "#                  a                   b                   n           EPS_p_max            SIG_max0",
          _f(a_mpa * 1e-3) + _f(b_mpa * 1e-3) + _f(n) + _f(1e30) + _f(0),
          "#                  c           EPS_DOT_0       ICC   Fsmooth               F_cut               Chard",
          _f(0) + _f(0) + _i(0) + _i(0) + _f(0) + _f(0),
          "#                  m              T_melt              rhoC_p                 T_r",
          _f(0) + _f(0) + _f(0) + _f(0)]
    # one-point solids (Isolid 1) with reduced pressure (Icpre 1), 10 through the thickness: the exact limit load of the
    # plastic hinge within 0.7 % (bench_forming F3); HEPH (Isolid 24) was 22 % stiff in plastic bending here, H8C
    # (Isolid 17) 17 % - measured 2026-12-24. SS_RAD_ISOLID / SS_RAD_ICPRE only for such element studies.
    L += ["/PROP/SOLID/1", "sheet_solid",
          "#   Isolid    Ismstr      Iale     Icpre  Itetra10     Inpts   Itetra4    Iframe                  dn",
          _i(int(os.environ.get("SS_RAD_ISOLID", 1))) + _i(0) + _i(0) + _i(int(os.environ.get("SS_RAD_ICPRE", 1))) + _i(0) + _i(0) + _i(0) + _i(0) + _f(0),
          "#                 qa                  qb                   h              Lambda                  Mu",
          _f(0) + _f(0) + _f(0) + _f(0) + _f(0),
          "#         deltaT_min            vdef_min            vdef_max             ASP_max             COL_min",
          _f(0) + _f(0) + _f(0) + _f(0) + _f(0),
          "#     Ndir sphpartID  Icontrol", _i(0) + _i(0) + _i(0),
          "/PART/1", "sheet", "#  prop_ID    mat_ID  subset_ID", _i(1) + _i(1) + _i(0), "/BRICK/1"]
    L += [_i(e + 1) + "".join(_i(n_ + 1) for n_ in h) for e, h in enumerate(Hs)]

    def grnod(gid, title, ids):
        out = [f"/GRNOD/NODE/{gid}", title]
        ids = [int(i) for i in ids]
        out += ["".join(_i(x) for x in ids[k:k + 10]) for k in range(0, len(ids), 10)]
        return out
    sym = [idx(0, j, k) + 1 for j in range(ny) for k in range(nz)]
    rest = sorted(set(range(1, N + 1)) - set(sym))
    L += grnod(1, "symmetry_plane", sym) + grnod(2, "sheet_rest", rest) + grnod(3, "sheet_all", range(1, N + 1))
    L += grnod(4, "punch_node", [RP])
    L += ["/BCS/1", "symmetry_and_plane_strain", "#  Tra rot   skew_ID  grnod_ID", "   110 000" + _i(0) + _i(1),
          "/BCS/2", "plane_strain", "#  Tra rot   skew_ID  grnod_ID", "   010 000" + _i(0) + _i(2),
          "/BCS/3", "punch_node_xy", "#  Tra rot   skew_ID  grnod_ID", "   110 111" + _i(0) + _i(4)]
    slide = 2 if p.mu > 0 else 0
    L += ["/RWALL/CYL/1", "die_shoulder",
          "#  node_ID     Slide  grnd_ID1  grnd_ID2", _i(0) + _i(slide) + _i(3) + _i(0),
          "#            Dsearch                fric            Diameter                ffac       ifq",
          _f(0) + _f(p.mu) + _f(2 * p.Rd) + _f(0) + _i(0),
          "#                 XM                  YM                  ZM", _f(p.W / 2) + _f(0) + _f(-p.Rd),
          "#                XM1                 YM1                 ZM1", _f(p.W / 2) + _f(1.0) + _f(-p.Rd)]
    L += ["/RWALL/CYL/2", "punch_tip",
          "#  node_ID     Slide  grnd_ID1  grnd_ID2", _i(RP) + _i(slide) + _i(3) + _i(0),
          "#            Dsearch                fric            Diameter                ffac       ifq",
          _f(0) + _f(p.mu) + _f(2 * p.Rp) + _f(0) + _i(0),
          "#               Mass                 VX0                 VY0                 VZ0",
          _f(1.0) + _f(0) + _f(0) + _f(0),
          "#                XM1                 YM1                 ZM1", _f(0.0) + _f(1.0) + _f(p.t + p.Rp)]
    pts = [(0, 0), (ramp, -speed), (t1 - ramp, -speed), (t1, 0), (t1 + ramp, speed), (2 * t1 - ramp, speed),
           (2 * t1, 0), (t_end * 2, 0)]
    L += ["/FUNCT/1", "punch_velocity", "#                  X                   Y"] + [_f(x) + _f(y) for x, y in pts]
    L += ["/IMPVEL/1", "punch_motion",
          "#funct_IDT       Dir   skew_ID sensor_ID  grnod_ID  frame_ID     Icoor",
          _i(1) + f"{'Z':>10s}" + _i(0) + _i(0) + _i(4) + _i(0) + _i(0),
          "#           Ascale_x            Fscale_Y              Tstart               Tstop",
          _f(1.0) + _f(1.0) + _f(0) + _f(t_end * 2)]
    kmid = (nz - 1) // 2
    mid = [idx(i, 0, kmid) + 1 for i in range(nx)]
    L += ["/TH/NODE/1", "mid_surface", "#     var1      var2      var3      var4      var5      var6      var7      var8      var9     var10",
          f"{'DX':>10s}{'DZ':>10s}", "#  node_ID  skew_ID                                       name"]
    L += [_i(n_) + _i(0) for n_ in mid + [RP]]
    L += ["/TH/RWALL/2", "walls", "#     var1      var2      var3      var4      var5      var6      var7      var8      var9     var10",
          f"{'FNZ':>10s}", "#     Obj1      Obj2      Obj3      Obj4      Obj5      Obj6      Obj7      Obj8      Obj9     Obj10",
          _i(1) + _i(2), "/END"]
    h = p.t / p.n_t
    dt_nat = 0.9 * h / math.sqrt(p.E * 1e-3 / rho)          # ms (E in GPa, rho kg/mm^3 -> mm/ms)
    # quasi-static: slow and no added mass (0.5 m/s with mass scaling doubled the force by inertia and left the
    # legs behind, 2026-12-24)
    # (no /KEREL: switched on after the release it threw the sheet's leg up by 2.7 mm on the elastic check - the slow
    # punch already lets the sheet spring back quasi-statically while it retracts; the angle after release is the
    # mean over the settling time that follows)
    eng = ["#RADIOSS ENGINE", f"/RUN/{job}/1", _f(t_end), "/TFILE/4", _f(t1 / 400.0), "/PRINT/-1000",
           "/PARITH/ON"]
    os.makedirs(workdir, exist_ok=True)
    with open(os.path.join(workdir, f"{job}_0000.rad"), "w", newline="\n") as fh:
        fh.write("\n".join(L) + "\n")
    with open(os.path.join(workdir, f"{job}_0001.rad"), "w", newline="\n") as fh:
        fh.write("\n".join(eng) + "\n")
    return {"mid": np.array(mid) - 1, "Ps": Ps, "w": float(Ps[:, 1].max()), "t1": t1, "t_end": t_end, "RP": RP}


def run(p: VBend, workdir, speed=0.05, settle=0.3, threads=1, n_t=10):
    import subprocess
    import sys
    from impactstudio.solver import find_install, environment
    root = find_install()
    if not root:
        raise RuntimeError("OpenRadioss is not installed")
    job = "vb"
    for f in glob.glob(os.path.join(workdir, f"{job}*")):
        if not f.endswith(".rad"):
            os.remove(f)
    # 10 elements through the thickness: with 6 the one-point solids gave the exact limit load 7 % low, with 10
    # within 0.7 % (bench_forming)
    import copy as _copy
    p = _copy.copy(p)
    p.n_t = max(int(p.n_t), n_t)
    info = write(p, workdir, job, speed, settle)
    env = environment(root, threads)
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    ex = os.path.join(root, "exec")
    from ...core import runctl
    r1 = runctl.run([os.path.join(ex, "starter_win64.exe"), "-i", f"{job}_0000.rad", "-nt", str(threads), "-np", "1"],
                    cwd=workdir, env=env, capture_output=True, text=True, creationflags=flags)
    out = open(os.path.join(workdir, f"{job}_0000.out"), errors="replace").read() if os.path.exists(
        os.path.join(workdir, f"{job}_0000.out")) else r1.stdout
    import re as _re
    if not _re.search(r"\b0 ERROR\(S\)", out):
        bad = [l for l in out.splitlines() if "ERROR" in l.upper()][:8]
        raise RuntimeError("OpenRadioss starter: " + " | ".join(bad))
    r2 = runctl.run([os.path.join(ex, "engine_win64.exe"), "-i", f"{job}_0001.rad", "-nt", str(threads)],
                    cwd=workdir, env=env, capture_output=True, text=True, creationflags=flags)
    th = os.path.join(workdir, f"{job}T01")
    eo = os.path.join(workdir, f"{job}_0001.out")
    eng_out = open(eo, errors="replace").read() if os.path.exists(eo) else ""
    # the time history exists from the first cycle: only a normal termination means the whole run was done (an error
    # termination mid-run left loading-phase samples where the release was read - review 2026-12-24)
    if not os.path.exists(th) or r2.returncode != 0 or "NORMAL TERMINATION" not in eng_out.upper():
        raise RuntimeError("OpenRadioss engine did not finish normally: " + eng_out[-1500:])
    runctl.run([os.path.join(ex, "th_to_csv_win64.exe"), os.path.basename(th)], cwd=workdir, env=env,
               capture_output=True, text=True, creationflags=flags)
    return read(p, workdir, job, info)


def read(p, workdir, job, info):
    """The time history (th_to_csv): columns are named '<group> <object id> var <k>' in the requested order -
    /TH/NODE asks DX, DZ per node, /TH/RWALL FNZ per wall."""
    path = os.path.join(workdir, f"{job}T01.csv")
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh))
    head = [h.strip() for h in rows[0]]
    data = np.array([[float(x) for x in r] for r in rows[1:] if r and r[0].strip()], float)
    t = data[:, 0]

    def cols(group, obj):
        return [i for i, h in enumerate(head) if h.split()[:2] == [group, str(obj)]]
    mid = info["mid"]
    RP = info["RP"]
    X0 = info["Ps"][mid]
    dx = np.array([data[:, cols("mid_surface", n_ + 1)[0]] for n_ in mid]).T
    dz = np.array([data[:, cols("mid_surface", n_ + 1)[1]] for n_ in mid]).T
    stroke = -data[:, cols("mid_surface", RP)[1]]
    imp = data[:, cols("walls", 2)[0]]                      # punch wall normal force, stored as an impulse
    f = np.gradient(imp, t) * 1000.0                          # kN -> N
    scale = 2.0 * p.width / info["w"]
    t1 = info["t1"]
    if t[-1] < 0.99 * info["t_end"]:
        raise RuntimeError(f"OpenRadioss stopped at t = {t[-1]:.4g} ms of {info['t_end']:.4g} ms")
    down = t <= t1 + 1e-12
    x_from = p.W / 2 + p.Rd
    sel = X0[:, 0] >= x_from

    def angle_at(k):
        Xd = np.c_[X0[:, 0] + dx[k], X0[:, 2] + dz[k]]
        return bend_angle(Xd[sel], x_from)
    k1 = int(np.argmin(np.abs(t - t1)))
    late = np.flatnonzero(t >= 2 * t1 + 0.7 * (t[-1] - 2 * t1))
    angs = [angle_at(k) for k in late]
    ang_r = float(np.mean(angs))
    # a quasi-static force: the mean over a short window (the explicit force rings)
    w = max(len(t) // 100, 1)
    fs = np.convolve(np.abs(f), np.ones(w) / w, mode="same")
    kl = late[-1] if len(late) else len(t) - 1

    def shape(k):
        return np.c_[X0[:, 0] + dx[k], np.zeros(len(X0)), X0[:, 2] + dz[k]]
    return {"shape_loaded": shape(k1), "shape_released": shape(kl), "x0": X0[:, 0].copy(),
            "stroke": stroke[down], "force": fs[down] * scale, "angle_loaded": angle_at(k1),
            "angle_released": ang_r, "springback": ang_r - angle_at(k1),
            "angle_spread_released": float(np.ptp(angs)), "t": t,
            "solver": "OpenRadioss (explicit, one-point solids, cylindrical rigid walls)"}
