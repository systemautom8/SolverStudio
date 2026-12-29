"""OpenRadioss solver of the air-bending model (vbend.py): explicit dynamics, run so that it gives the static answer.

One element deep in y (plane strain), N_T HEPH solids through the thickness, law 2 (a + b eps_p^n), the punch tip and
the die shoulder as cylindrical rigid walls (/RWALL/CYL) with Coulomb friction. Independent of CalculiX (implicit,
contact elements): its own element, plasticity, contact and time integration.

An explicit solver has no static step, so the sheet's inertia has to be kept out of the answer:

  * Only the part of the half sheet that carries load is modelled (die_reach + TAIL thicknesses). The leg beyond the
    die shoulder is free of load and straight and does nothing in a static answer, but its mass swung on the bend with a
    period of 0.9 ms: that was the 18 % rms ringing of the punch force behind both readings of bench_forming F3, the
    +2.3 % that passed and the +16.6 % that failed (found 2026-12-24). Without it the slowest vibration is 58 times
    faster. The rest of the leg is added to the results as the straight line it is.
  * The punch speeds up and slows down smoothly (1 - cos), and slowly enough that accelerating the sheet takes about
    INERTIA of its force (motion).
  * It stands still at the full stroke: the force and the angle under load are read there.
  * It is drawn back over the sheet's elastic recovery only, and the free sheet comes to rest.
  * Damping (mass-proportional) acts only while the punch stands and after it has left, never while it moves the sheet
    (it would push against the motion), and is off again when something is read (while it acts, the walls' recorded
    force is 0.2 % low).
  * What is left of vibration and inertia is measured and returned (`quality`), so that the caller can refuse an answer
    that is not static (manufacturing/airbend.py does).

Valid while the sheet stays on the punch tip radius and the die shoulder radius (the walls are full cylinders, the
tools' flanks are not modelled): strokes before the sheet reaches the flanks.

Units in the deck: kg, mm, ms (stress GPa, force kN, velocity m/s).
"""
from __future__ import annotations

import copy
import csv
import glob
import math
import os
import re

import numpy as np

from .vbend import VBend, die_reach, elastic_stroke, release_travel

N_T = 8                # elements through the thickness, at least (an even number: nodes on the mid-surface)
ISOLID, ICPRE = 24, 2  # the solids: HEPH, pressure option 2 (why: write())
DEPTH, STAGGER = 2.0, 0.5   # the slice's width and the shift of its second row of nodes, in elements (why: mesh())
TAIL = 2.0             # sheet modelled beyond the die contact, in thicknesses: the leg is straight from 1 t on (in
#                        CalculiX's whole sheet the angle there is right to 0.0001 deg), a longer one only swings slower
INERTIA = 0.004        # share of the punch force that may go into accelerating the sheet, by the estimate in motion()
PERIODS = 20           # the stroke takes at least this many periods of the slowest vibration
HOLD, HOLD_READ = 8, 2           # periods the punch stands at the full stroke; the last of them, undamped, are read
BACK = 8                         # periods of the free sheet over which the punch is drawn back
SETTLE, SETTLE_READ = 5, 1       # periods of the free sheet to come to rest; the last of them, undamped, is read
DAMP_HELD, DAMP_FREE = 0.3, 1.0  # damping of the slowest vibration, x critical, while the punch stands / after it left
SAMPLES = 12           # recorded points per period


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


def vibration(p: VBend, length: float, n=80):
    """(held, free, m_k) of the half sheet up to x = length as a beam (no slope at x = 0: symmetry; plane-strain
    modulus). held: its longest bending period (ms) while the punch stands on it and the die shoulder supports it - for
    the whole 30 mm half sheet of bench_forming 0.888 ms, and the recorded punch force of its elastic run rang at
    0.896 ms. free: the same after the punch has left (nothing presses the sheet on the die any more). m_k: the mass
    that the punch accelerates over the stiffness it works against (ms^2), for the sheet's elastic shape."""
    from scipy.linalg import eigh
    xs = np.r_[np.linspace(0.0, p.W / 2, n // 2 + 1), np.linspace(p.W / 2, length, n // 2 + 1)[1:]]
    EI, m = p.E / (1 - p.nu ** 2) * p.t ** 3 / 12, p.rho * p.t                # MPa, tonne/mm^3, mm, s
    N = 2 * len(xs)
    K, M = np.zeros((N, N)), np.zeros((N, N))
    for e, h in enumerate(np.diff(xs)):
        d = slice(2 * e, 2 * e + 4)
        K[d, d] += EI / h ** 3 * np.array([[12, 6 * h, -12, 6 * h], [6 * h, 4 * h * h, -6 * h, 2 * h * h],
                                           [-12, -6 * h, 12, -6 * h], [6 * h, 2 * h * h, -6 * h, 4 * h * h]])
        M[d, d] += m * h / 420 * np.array([[156, 22 * h, 54, -13 * h], [22 * h, 4 * h * h, 13 * h, -3 * h * h],
                                           [54, 13 * h, 156, -22 * h], [-13 * h, -3 * h * h, -22 * h, 4 * h * h]])
    shoulder = 2 * (n // 2)                                                   # dofs: z, slope of each node

    def period(fixed, k):
        f = np.setdiff1d(np.arange(N), fixed)
        w2 = eigh(K[np.ix_(f, f)], M[np.ix_(f, f)], eigvals_only=True, subset_by_index=[k, k])[0]
        return 2000.0 * math.pi / math.sqrt(w2)
    f = np.setdiff1d(np.arange(N), (0, 1, shoulder))
    u = np.zeros(N)
    u[0] = 1.0                                                                # the punch goes down by 1
    u[f] = np.linalg.solve(K[np.ix_(f, f)], -K[np.ix_(f, [0])][:, 0])
    # six digits: the last ones of the eigenvalues depend on the thread count, the same study must give the same deck
    return tuple(float(f"{v:.6g}") for v in (period((0, 1, shoulder), 0), period((1,), 1),
                                             1e6 * float(u @ M @ u) / float(u @ K @ u)))


def motion(p: VBend, length: float, slow=1.0) -> dict:
    """The punch's timetable (ms, mm). At the punch's largest acceleration, 2 pi stroke / load^2, the sheet's inertia
    takes the share 2 pi m_k (stroke / s) / load^2 of the punch force, s being the travel up to which that force grows
    (the elastic stroke; a sheet that has yielded pushes back no harder while the punch still accelerates it): `load`
    makes that INERTIA. slow: a factor on it (2 = half the punch speed, to see that nothing depends on the speed)."""
    held, free, m_k = vibration(p, length)
    s = min(p.stroke, elastic_stroke(p))
    load = slow * max(math.sqrt(2.0 * math.pi * m_k * p.stroke / s / INERTIA), PERIODS * held)
    return {"held": held, "free": free, "load": load, "hold": HOLD * held, "back": release_travel(p) + 0.1 * p.t,
            "retract": BACK * free, "settle": SETTLE * free}


def _smooth(t0, T, travel, n=60):
    """(t, v): the velocity (1 - cos) over T that covers `travel` - no jump in speed or acceleration at either end.
    (Straight lines between equally spaced points of it cover the travel exactly.)"""
    x = np.linspace(0.0, 1.0, n + 1)
    return t0 + T * x, travel / T * (1.0 - np.cos(2.0 * math.pi * x))


def mesh(p: VBend, length: float):
    """The explicit solver's own mesh of the half sheet up to `length`: square elements, one deep in y, with a line of
    nodes exactly on the top of the die shoulder (the walls only see nodes: without one there the flat sheet starts
    above the shoulder).

    The second row of nodes is shifted along the sheet by half an element. As the sheet bends, its contacts travel along
    the tools from one line of nodes to the next, and at each step the force jumps and the sheet rings. With twice as
    many lines, half as far apart, F3's force rang by 0.5 % instead of 2.6 % (6 layers, same speed, 2026-12-25). The
    slice is two elements wide so that the slanted elements keep their time step."""
    h = p.t / p.n_t
    n1 = max(int(math.ceil(p.W / 2 / h - 1e-9)), 4)
    xs = np.linspace(0.0, p.W / 2, n1 + 1)
    n2 = max(int(round((length - p.W / 2) / xs[1])), 4)
    xs = np.r_[xs, np.linspace(p.W / 2, length, n2 + 1)[1:]]
    nx, ny, nz = len(xs), 2, p.n_t + 1
    X, Y, Z = np.meshgrid(xs, [0.0, DEPTH * h], np.linspace(0.0, p.t, nz), indexing="ij")
    X[:, 1, :] += STAGGER * xs[1] * np.minimum(xs / (4.0 * xs[1]), 1.0)[:, None]     # none in the symmetry plane

    def idx(i, j, k):
        return (i * ny + j) * nz + k
    H = [[idx(i, 0, k), idx(i + 1, 0, k), idx(i + 1, 1, k), idx(i, 1, k),
          idx(i, 0, k + 1), idx(i + 1, 0, k + 1), idx(i + 1, 1, k + 1), idx(i, 1, k + 1)]
         for i in range(nx - 1) for k in range(nz - 1)]
    return np.c_[X.ravel(), Y.ravel(), Z.ravel()], np.array(H, int), (nx, ny, nz), idx


def write(p: VBend, workdir, job="vb", slow=1.0):
    length = min(p.L, die_reach(p) + TAIL * p.t)
    Ps, Hs, (nx, ny, nz), idx = mesh(p, length)
    m = motion(p, length, slow)
    N = len(Ps)
    RP = N + 1                                              # the punch's node
    t1 = m["load"]
    t2 = t1 + m["hold"]
    t3 = t2 + m["retract"]
    t_end = t3 + m["settle"]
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
    # HEPH: one stress point, the bending inside each element from its elastic law. Checked on bench_forming with 6
    # layers (2026-12-25). F1, static stiffness against fully integrated solids (Isolid 18) on the same mesh: plain
    # one-point solids, used until then, -3.4 % (1/n^2 = 2.8 % of the bending is missing, and only viscosity holds their
    # hourglass modes: the standing punch's force went on creeping), HEPH's pressure option 1 -1.5 %, option 2 +0.6 %.
    # F3, force against CalculiX's: one-point up to 5.5 % low, option 1 13-29 % high, option 2 within 2.5 %
    L += ["/PROP/SOLID/1", "sheet_solid",
          "#   Isolid    Ismstr      Iale     Icpre  Itetra10     Inpts   Itetra4    Iframe                  dn",
          _i(ISOLID) + _i(0) + _i(0) + _i(ICPRE) + _i(0) + _i(0) + _i(0) + _i(0) + _f(0),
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
    down, up = _smooth(0.0, m["load"], -p.stroke), _smooth(t2, m["retract"], m["back"])
    pts = list(zip(*down)) + list(zip(*up)) + [(2 * t_end, 0.0)]
    L += ["/FUNCT/1", "punch_velocity", "#                  X                   Y"] + [_f(x) + _f(y) for x, y in pts]
    L += ["/IMPVEL/1", "punch_motion",
          "#funct_IDT       Dir   skew_ID sensor_ID  grnod_ID  frame_ID     Icoor",
          _i(1) + f"{'Z':>10s}" + _i(0) + _i(0) + _i(4) + _i(0) + _i(0),
          "#           Ascale_x            Fscale_Y              Tstart               Tstop",
          _f(1.0) + _f(1.0) + _f(0) + _f(2 * t_end)]
    # mass-proportional damping: a force alpha M v against every motion, so none of it while the punch moves the sheet
    for k, (title, share, period, a, b) in enumerate((
            ("hold", DAMP_HELD, m["held"], t1, t2 - HOLD_READ * m["held"]),
            ("settle", DAMP_FREE, m["free"], t3, t_end - SETTLE_READ * m["free"])), 1):
        L += [f"/DAMP/{k}", title,
              "#              Alpha                Beta  grnod_id   skew_id              Tstart               Tstop",
              _f(2.0 * share * 2.0 * math.pi / period) + _f(0) + _i(3) + _i(0) + _f(a) + _f(b)]
    mid = [idx(i, 0, p.n_t // 2) + 1 for i in range(nx)]    # n_t is even: the nodes of the mid-surface
    L += ["/TH/NODE/1", "mid_surface", "#     var1      var2", f"{'DX':>10s}{'DZ':>10s}",
          "#  node_ID  skew_ID"]
    L += [_i(n_) + _i(0) for n_ in mid + [RP]]
    L += ["/TH/RWALL/2", "walls", "#     var1      var2", f"{'FNZ':>10s}{'FTZ':>10s}",
          "#     Obj1      Obj2", _i(1) + _i(2)]
    L += ["/TH/PART/3", "sheet_energy", "#     var1      var2", f"{'IE':>10s}{'KE':>10s}",
          "#     Obj1", _i(1), "/END"]
    eng = ["#RADIOSS ENGINE", f"/RUN/{job}/1", _f(t_end), "/TFILE/4", _f(m["held"] / SAMPLES), "/PRINT/-10000",
           "/PARITH/ON"]
    os.makedirs(workdir, exist_ok=True)
    with open(os.path.join(workdir, f"{job}_0000.rad"), "w", newline="\n") as fh:
        fh.write("\n".join(L) + "\n")
    with open(os.path.join(workdir, f"{job}_0001.rad"), "w", newline="\n") as fh:
        fh.write("\n".join(eng) + "\n")
    return {"mid": np.array(mid) - 1, "Ps": Ps, "w": float(Ps[:, 1].max()), "RP": RP, "length": length,
            "t1": t1, "t2": t2, "t3": t3, "t_end": t_end, "elements": len(Hs), **m}


def run(p: VBend, workdir, slow=1.0, threads=1):
    """slow: a factor on the time the stroke takes (motion). One thread: the sheet has some 650 elements."""
    import subprocess
    import sys
    from impactstudio.solver import find_install, environment
    from ...core import runctl
    root = find_install()
    if not root:
        raise RuntimeError("OpenRadioss is not installed")
    job = "vb"
    for f in glob.glob(os.path.join(workdir, f"{job}*")):
        os.remove(f)
    p = copy.copy(p)
    p.n_t = max(int(p.n_t), N_T)
    p.n_t += p.n_t % 2                                      # even: nodes on the mid-surface
    info = write(p, workdir, job, slow)
    env = environment(root, threads)
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    ex = os.path.join(root, "exec")
    r1 = runctl.run([os.path.join(ex, "starter_win64.exe"), "-i", f"{job}_0000.rad", "-nt", str(threads), "-np", "1"],
                    cwd=workdir, env=env, capture_output=True, text=True, creationflags=flags)
    so = os.path.join(workdir, f"{job}_0000.out")
    out = open(so, errors="replace").read() if os.path.exists(so) else r1.stdout
    if not re.search(r"\b0 ERROR\(S\)", out):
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


def _mean(t, I, width, at):
    """Mean over a window of `width` round each of the times `at` (cut off at the ends of the history) of the quantity
    whose time integral is I. The walls' forces are recorded as such an integral: their means are exact."""
    a, b = np.maximum(at - width / 2, t[0]), np.minimum(at + width / 2, t[-1])
    return (np.interp(b, t, I) - np.interp(a, t, I)) / (b - a)


def read(p: VBend, workdir, job, info, n_curve=200):
    """The time history (th_to_csv): columns are named '<group> <object id> .. var <k>' in the requested order -
    /TH/NODE asks DX, DZ per node, /TH/RWALL FNZ, FTZ per wall - and '<part's title> <variable>' for /TH/PART."""
    path = os.path.join(workdir, f"{job}T01.csv")
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh))
    head = [h.strip() for h in rows[0]]
    data = np.array([[float(x) for x in r] for r in rows[1:] if r and r[0].strip()], float)
    t = data[:, 0]
    t1, t2, t3, t_end, held, free = (info[k] for k in ("t1", "t2", "t3", "t_end", "held", "free"))
    if t[-1] < 0.99 * t_end:
        raise RuntimeError(f"OpenRadioss stopped at t = {t[-1]:.4g} ms of {t_end:.4g} ms")
    where = {}
    for i, h in enumerate(head):
        where.setdefault(tuple(h.split()[:2]), []).append(i)

    def col(group, obj, k):
        return data[:, where[(group, str(obj))][k]]
    X0 = info["Ps"][info["mid"]]
    x_mid = X0[:, 0]
    dx = np.array([col("mid_surface", n + 1, 0) for n in info["mid"]]).T
    dz = np.array([col("mid_surface", n + 1, 1) for n in info["mid"]]).T
    stroke = -col("mid_surface", info["RP"], 1)
    on = t <= t1
    reached = float(np.interp(t1, t, stroke))
    if abs(reached - p.stroke) > 1e-3 * p.stroke:
        raise RuntimeError(f"the punch travelled {reached:.4g} mm of the {p.stroke:g} mm stroke")
    # each wall's whole vertical force, friction included (the normal part alone was up to 5 % short at a 2 mm stroke
    # with mu = 0.1, found 2026-12-24): the recorded impulse, for both halves and the real width, in N ms
    scale = 2.0 * p.width / info["w"] * 1000.0              # kN -> N
    punch, die = ((col("walls", k, 0) + col("walls", k, 1)) * scale for k in (2, 1))
    punch, die = punch * np.sign(punch[-1] or 1.0), die * np.sign(die[-1] or 1.0)

    # the bend angle from the leg: the line through the mid-surface from 1 t beyond the die contact
    leg = x_mid >= die_reach(p) + p.t - 1e-9
    if leg.sum() < 3:
        raise RuntimeError("the sheet is too short beyond the die shoulder to measure its bend angle")
    xd, zd = x_mid[leg] + dx[:, leg], X0[leg, 2] + dz[:, leg]
    xd, zd = xd - xd.mean(1)[:, None], zd - zd.mean(1)[:, None]
    phi = np.arctan((xd * zd).sum(1) / (xd ** 2).sum(1))
    angle = 180.0 - 2.0 * np.degrees(phi)
    angle_int = np.r_[0.0, np.cumsum(0.5 * (angle[1:] + angle[:-1]) * np.diff(t))]

    hold = (t >= t2 - HOLD_READ * held) & (t <= t2)
    rest = t >= t_end - SETTLE_READ * free
    cut = info["length"] < p.L - 1e-9                       # the rest of the leg, a straight line, is not in the model

    def shape(sel):
        S = np.c_[x_mid + dx[sel].mean(0), np.zeros(len(X0)), X0[:, 2] + dz[sel].mean(0)]
        if cut:
            a, d, c = phi[sel].mean(), p.L - x_mid[leg].mean(), S[leg].mean(0)
            S = np.r_[S, [[c[0] + d * math.cos(a), 0.0, c[2] + d * math.sin(a)]]]
        return S

    # nothing holds the free sheet down (no gravity): it floated up until the damping stopped it. Laid back so that its
    # lower face touches the shoulder
    loaded, released = shape(hold), shape(rest)
    x, r_mid = released[:, 0] - p.W / 2, p.Rd + p.t / 2
    over = np.abs(x) < r_mid
    released[:, 2] -= float((released[over, 2] + p.Rd - np.sqrt(r_mid ** 2 - x[over] ** 2)).min())

    # the curve over the stroke: means over one period of the slowest vibration; its last point is the hold's
    s_curve = np.linspace(0.0, p.stroke, n_curve + 1)
    at = np.interp(s_curve[:-1], stroke[on], t[on])
    f_hold = float(_mean(t, punch, HOLD_READ * held, np.array([t2 - HOLD_READ * held / 2]))[0])
    force = np.r_[_mean(t, punch, held, at), f_hold]
    a_hold, a_rest = float(angle[hold].mean()), float(angle[rest].mean())
    f_max = float(force.max())
    left = abs(float(_mean(t, punch, t_end - t3, np.array([(t3 + t_end) / 2]))[0]))
    if left > 1e-3 * f_max:
        raise RuntimeError(f"the punch still pushes with {left:.3g} N after it was drawn back: the sheet was not "
                           "released")

    # how static it was: short means (a sixth of a period) against means over a whole one, and the punch's force against
    # the die's (what the die does not carry accelerates the sheet), over the stroke from its first fifth on
    fast = held / 6.0
    sel = on & (stroke >= 0.2 * p.stroke)
    late = t[sel]
    ring = _mean(t, punch, fast, late) - _mean(t, punch, held, late)
    th = t[(t >= t2 - HOLD_READ * held + fast / 2) & (t <= t2 - fast / 2)]
    ie, ke = (col("sheet", k, 0) for k in ("IE", "KE"))
    q = {"force_ring": float(np.sqrt(2.0 * np.mean(ring ** 2)) / f_max),
         "force_ring_hold": float(np.abs(_mean(t, punch, fast, th) - f_hold).max() / f_max),
         "inertia": float(np.abs(_mean(t, punch, held, late) - _mean(t, die, held, late)).max() / f_max),
         "angle_ring_loaded": float(np.ptp(angle[hold]) / 2), "angle_ring_released": float(np.ptp(angle[rest]) / 2),
         "kinetic": float((ke[sel] / np.maximum(ie[sel], 1e-30)).max()),
         "period_ms": float(held), "periods": float(t1 / held)}
    return {"shape_loaded": loaded, "shape_released": released, "x0": np.r_[x_mid, p.L] if cut else x_mid.copy(),
            "stroke": s_curve, "force": force, "angle": np.r_[_mean(t, angle_int, held, at), a_hold],
            "angle_loaded": a_hold, "angle_released": a_rest, "springback": a_rest - a_hold, "quality": q, "t": t,
            "solver": "OpenRadioss (explicit, HEPH solids, cylindrical rigid walls)"}
