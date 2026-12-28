"""Regression checks of the defects found by the code review of 2026-12-21 (docs/ISSUES_2026-12-21.md). No solver runs:
the program's own functions on small inputs, in seconds."""
import math
import os
import sys
import types

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
BAD = []


def check(tag, ok, text):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)


def nan_is_no_agreement():
    from solverstudio.core import agree
    nan = float("nan")
    check("P1a", agree.spread([1.0, nan]) == math.inf and agree.spread([nan, 1.0]) == math.inf and
          agree.spread([1.0, 1.1], 1.1) < 0.1 and agree.spread([math.inf, math.inf]) == 0.0,
          "a value that is not a number is never an agreement")
    from solverstudio.modules.structural import solvers, model
    old = solvers.key_outputs
    try:
        solvers.key_outputs = lambda st, r: r.o
        st = model.StructStudy(name="x", type="static")
        for pair in ((1.0, nan), (nan, 1.0)):
            rs = [types.SimpleNamespace(solver=f"s{i}", o={"max displacement (mm)": v}, coupling=None)
                  for i, v in enumerate(pair)]
            s = solvers.verdict(st, rs)[0]
            check("P1b", s == "disagree", f"static study, outputs {pair}: {s}")
        rs = [types.SimpleNamespace(solver=f"s{i}", o={"a (mm)": 1.0, "b": nan}, coupling=None) for i in (0, 1)]
        check("P1c", solvers.verdict(st, rs)[0] == "verified", "an output no solver has (NaN on both) is not compared")
    finally:
        solvers.key_outputs = old


def names():
    from solverstudio.core.mesher import unique_names
    check("P2", unique_names(["coil", "coil", "a", "coil"]) == ["coil", "coil (2)", "a", "coil (3)"],
          "parts of one name are told apart")


def ring(X, Y, hx, hy, n=9, turn=0.0, round_=0.0):
    """Nodes of a rectangular ring (outer X x Y, hole hx x hy, half sizes), turned about z."""
    g = np.array([(x, y, z) for x in np.linspace(-X, X, 4 * n + 1) for y in np.linspace(-Y, Y, 4 * n + 1)
                  for z in (0.0, 10.0) if not (abs(x) < hx - 1e-9 and abs(y) < hy - 1e-9)])
    c, s = math.cos(turn), math.sin(turn)
    return g @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])


def coils():
    from solverstudio.modules.mag3d import mag3d

    def frame(P):
        m = types.SimpleNamespace(nodes=P, tets=np.arange(len(P) // 4 * 4).reshape(-1, 4), symmetry=[],
                                  tet_body=np.ones(len(P) // 4, int))
        return mag3d.coil_frame(m, 1, {"axis": [0, 0, 1]})
    for deg in (0, 30):
        t = math.radians(deg)
        fr = frame(ring(40, 20, 30, 10, turn=t))
        leg = np.array([[0.0, 15.0, 5.0], [35.0, 0.0, 5.0]])
        R = np.array([[math.cos(t), math.sin(t), 0], [-math.sin(t), math.cos(t), 0], [0, 0, 1]])
        j = mag3d.coil_direction(leg @ R, fr) @ R.T
        ok = np.allclose(np.abs(j), [[1, 0, 0], [0, 1, 0]], atol=1e-6)
        check("P3", ok, f"rectangular coil with sharp corners turned {deg} deg: the current runs along its legs "
              f"({np.round(j, 3).tolist()})")
    fr = frame(ring(20, 20, 10, 10))
    j = mag3d.coil_direction(np.array([[15.0, 0, 5], [0, 15.0, 5], [16.0, 16.0, 5]]), fr)
    check("P3s", np.allclose(np.linalg.norm(j, axis=1), 1.0), "square frame: the direction is defined everywhere")


def welds():
    from solverstudio.modules.manufacturing import process as mp
    P = [[0, 0, 0], [50, 0, 0], [50, 50, 0]]
    s = np.linspace(0, 1, 26)[:, None]
    P0, P1, P2 = (np.array(p, float) for p in P)
    line = np.vstack([P0 + s * (P1 - P0), P1 + s * (P2 - P1)])
    X = np.vstack([line, [[25, 2, 0], [25, -2, -1], [52, 25, -3]]])
    side, deep = mp.path_offsets(X, P, [0, 0, -1])
    check("P6", abs(side.max() - 2.0) < 1e-9 and abs(deep.max() - 3.0) < 1e-9,
          f"L-shaped weld: half width {side.max():.3f} mm (2), depth {deep.max():.3f} mm (3)")
    side, _ = mp.path_offsets([[-5, 1, 0], [60, 0.5, 0]], [[0, 0, 0], [50, 0, 0]], [0, 0, -1])
    check("P6b", np.allclose(side, [1.0, 0.5]), "straight weld: only the sideways part counts past its ends")


def flutter_verdict():
    from solverstudio.modules.structural import flutter as F
    p = F.preset("FSI1")
    rows, case = F.scored(p)
    good = {k: ref for k, _l, _u, ref, _t in rows}
    off = {k: v * 1.5 for k, v in good.items()}
    s = F.compare([dict(name="FEniCSx", out=good), dict(name="Elmer", out=off)], p)
    check("G1", s["status"] == "disagree", f"one solver matches the published case, the other is 50 % off: {s['status']}")
    check("G1b", F.compare([dict(name="FEniCSx", out=good)], p)["status"] == "single",
          "one solver alone that matches: not cross-checked (VERIFIED until 2026-12-25)")
    check("G1c", F.compare([dict(name="FEniCSx", out=good), dict(name="Elmer", out=dict(good))], p)["status"] == "verified",
          "both match: verified")
    t = np.linspace(0, 10, 4001)
    y = np.sin(2 * np.pi * 2 * t)
    check("P15", F.periodic(t, y) is not None and F.periodic(t, y * np.exp(0.3 * t)) is None,
          "a settled vibration is scored, a growing one is not")


def damage_end():
    from solverstudio.modules.structural import composite_damage as cd
    st = types.SimpleNamespace()
    base = dict(curve=np.zeros((3, 4)), x_fpf=1.0, P1=1.0, U1=1.0, control="load")
    for x_max, pk, want in ((2.0, 2.0, False), (5.0, 2.0, True), (0.0, 2.0, True)):
        r = types.SimpleNamespace(cdamage=dict(base, x_max=x_max, peak=np.array([pk, pk, 0.1, 0])))
        o = cd.key_outputs(st, r)
        check("G8", any("ultimate" in k for k in o) == want, f"end of the load {x_max:g}, largest load at {pk:g}: ultimate "
              f"{'reported' if want else 'not reported'}")


def small_ones():
    from solverstudio.modules.structural.vibroacoustic import is_fluid_name as fl
    check("P19", all(map(fl, ("Air", "air_volume", "FluidDomain", "Fluid (around the model)", "Water tank"))) and
          not any(map(fl, ("Fairing", "Airfoil", "Stair", "Chair 2", "Underwaterproof"))), "fluid bodies by whole words")
    from solverstudio.modules.impact import crosscheck as cc
    a = {"_impulse_scale": 1.0, "impulse": 1.0, "rebound": 1.0, "peak_force": 1.0, "_speed": 1.0}
    s0 = cc.compare(dict(a, peeq=0.2), dict(a, peeq=0.0))[0]
    s1 = cc.compare(dict(a, peeq=0.2), dict(a))[0]
    s2 = cc.compare(dict(a, peeq=0.0), dict(a, peeq=0.0))[0]
    check("P13", (s0, s1, s2) == ("disagree", "unsupported", "verified"), f"impact, plastic strain 0.2 / 0, 0.2 / none, 0 / 0: {s0}, {s1}, {s2}")
    from solverstudio.modules.mag3d import run_elmer_m3 as e3
    ok = "ComputeChange: NS (ITER=9) (NRM,RELC): ( 0.1E-06  0.4E-09     ) :: mgdynamics"
    e3.check_converged(ok, True)
    for bad in (ok.replace("0.4E-09", "0.4E-02"), "WARNING:: IterSolve: Linear system did not converge to tolerance"):
        try:
            e3.check_converged(bad, True)
            check("P14", False, "an unfinished Elmer run was accepted")
        except RuntimeError:
            check("P14", True, "an unfinished Elmer run is refused")
    from solverstudio.core import sidebyside
    r = sidebyside.run_all(["A", "B"], lambda n: types.SimpleNamespace(notes=[]) if n == "A" else 1 / 0, 0, max_parallel=1)
    check("P17", len(r) == 1 and "B did not finish" in r[0].notes[0], "one solver failing keeps the other's result and says so")
    from solverstudio.modules.electronics import model as em
    from solverstudio.modules.electronics.domain import DOMAIN
    p = {k: v for k, _l, v, _u in DOMAIN["params"]}
    check("P16", DOMAIN["zero_of"](dict(p, Ta=85.0), "°C") == 85.0, "temperatures are judged on their rise")
    for t in (float("nan"), float("inf"), 0.0):
        L = [{"kind": "copper", "t_um": t, "coverage": 50}]
        pp = dict(em.DEFAULTS, layers=L, comps=[dict(c) for c in em.DEFAULT_COMPS])
        check("G20", bool(em.check(pp)), f"layer thickness {t} is refused")


def bh():
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from solverstudio.gui.mag3d_ws import parse_bh
    check("G4", parse_bh("H B\n0 0\n100, 0.5\n\n200\t1.0") == [[0, 0], [100, 0.5], [200, 1.0]], "B-H table with a header line")
    for bad in ("0 0\n100", "0 0\nx 1\n2 2", "0 0", "0 0\nnan 1\n1 1"):
        try:
            parse_bh(bad)
            check("G4", False, f"accepted {bad!r}")
        except ValueError as e:
            check("G4", True, f"refused: {e}")


def flow_and_files():
    import json
    import shutil
    import tempfile
    from solverstudio.modules.cfd import crosscheck as cc
    d = tempfile.mkdtemp(prefix="rev_")
    try:
        def su2(rows, iters, target):
            with open(os.path.join(d, "su2.cfg"), "w") as fh:
                fh.write(f"ITER= {iters}\nCONV_RESIDUAL_MINVAL= {target}\n")
            with open(os.path.join(d, "history.csv"), "w") as fh:
                fh.write('"CD"\n' + "1.0\n" * rows)
        su2(3000, 3000, -11)
        check("C1a", cc.su2_at_limit(d) == 3000, "SU2 stopped on its iteration limit is recognised")
        su2(3000, 3000, -30)
        check("C1b", cc.su2_at_limit(d) is None, "viscous gas (runs all its iterations on purpose) is not")
        su2(800, 3000, -11)
        check("C1c", cc.su2_at_limit(d) is None, "a converged SU2 run is not")
        old = cc.of_goals, cc.su2_goals
        try:
            cc.of_goals, cc.su2_goals = (lambda *a: {"x": 1.0}), (lambda *a: {"x": 1.01})
            res = types.SimpleNamespace(unsettled="")
            check("C1d", cc.compare(None, res, d, None)[0] == "verified", "settled and close: verified")
            res.unsettled = "changing"
            check("C1e", cc.compare(None, res, d, None)[0] == "unconverged", "close but OpenFOAM not settled: not verified")
        finally:
            cc.of_goals, cc.su2_goals = old
        for mod, tag in (("flowstudio", "flow"), ("impactstudio", "impact")):
            m = __import__(f"{mod}.model", fromlist=["x"])
            st, p = m.Study(), os.path.join(d, "a." + tag)
            st.name = "Étude n° 1"
            st.save(p)
            j = json.load(open(p, encoding="utf-8"))
            j["study"]["mesh"]["a_field_of_2030"] = 1
            json.dump(j, open(p, "w", encoding="utf-8"))
            check("C15", m.Study.load(p).name == st.name, f"{mod}: a file of a later version opens")
            real = json.dump
            before = open(p, "rb").read()
            try:
                def full(*a, **k):
                    raise OSError(28, "No space left on device")
                m.json.dump = full
                try:
                    st.save(p)
                except OSError:
                    pass
            finally:
                m.json.dump = real
            check("C15b", open(p, "rb").read() == before and not os.path.exists(p + ".part"),
                  f"{mod}: a save that fails leaves the old file whole")
    finally:
        shutil.rmtree(d, ignore_errors=True)


def pack():
    import http.server
    import shutil
    import tempfile
    import threading
    import time
    from solverstudio.core import packbuild as pb, native, runctl, wsl

    class H(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            self.send_response(200)
            self.send_header("Content-Length", "1000000" if "cut" in self.path else "4")
            self.end_headers()
            self.wfile.write(b"data")

        def log_message(self, *a):
            pass
    srv = http.server.HTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    d = tempfile.mkdtemp(prefix="rev_")
    u = f"http://127.0.0.1:{srv.server_port}/"
    try:
        pb.download(u + "ok", os.path.join(d, "ok"), "3a6eb0790f39ac87c94f3856b2dd2c5d110e6811602261a9a923d3bb23adc8b7")
        check("C3a", open(os.path.join(d, "ok"), "rb").read() == b"data", "a whole download with the right SHA-256 is kept")
        for path, sha in (("cut", None), ("ok", "0" * 64)):
            f = os.path.join(d, "bad")
            try:
                pb.download(u + path, f, sha)
                check("C3b", False, f"{path}: accepted")
            except SystemExit as e:
                check("C3b", not os.path.exists(f) and not os.path.exists(f + ".part"), f"refused: {str(e)[-70:]}")
        new, dest = os.path.join(d, "native.new"), os.path.join(d, "native")
        for p, t in ((new, "new"), (dest, "old")):
            os.makedirs(p)
            open(os.path.join(p, "v"), "w").write(t)
        pb.swap_in(new, dest)
        check("C12a", open(os.path.join(dest, "v")).read() == "new" and not os.path.exists(dest + ".old"), "new pack in place")
        try:
            pb.swap_in(new, dest, wait_s=0)         # (there is no new folder: it cannot be put in place)
            check("C12b", False, "no error")
        except RuntimeError:
            check("C12b", open(os.path.join(dest, "v")).read() == "new", "a swap that fails puts the installed pack back")
        for n, age in (("ant_0a1b2c3d", 9), ("ant_ffffffff", 1), ("my thesis", 99), ("mag_0123456789ab", 9)):
            os.makedirs(os.path.join(d, "runs", n))
            t = time.time() - age * 86400
            os.utime(os.path.join(d, "runs", n), (t, t))
        n = native.prune_runs(root=os.path.join(d, "runs"))
        check("C18", n == 2 and sorted(os.listdir(os.path.join(d, "runs"))) == ["ant_ffffffff", "my thesis"],
              "old run folders go, recent ones and anything else stay")
    finally:
        srv.shutdown()
        shutil.rmtree(d, ignore_errors=True)

    class R:
        state, last_active, _cpu, _checked, _looked, touched = "running", 0.0, 0.0, 0.0, 1000.0, 0

        def cpu_seconds(self):
            return 0.0

        def hang_limit(self):
            return 1800

        def touch(self):
            self.touched += 1
    r = R()
    runctl.look(r, now=1000.0 + 8 * 3600)
    check("C19", r.touched == 1 and r.state == "running", "a night's sleep of the PC is not a hung solver")
    saved = wsl.distros, wsl.run, wsl._cfg, wsl._save, dict(wsl._MEM)
    try:
        cfg, ans = {}, []
        wsl.distros, wsl._cfg, wsl._save = (lambda: ["U"]), (lambda: cfg), (lambda c: None)

        def slow(*a, **k):
            raise wsl.subprocess.TimeoutExpired("wsl", 60)
        wsl.run = slow
        ans.append(wsl.distro_for("prog_x"))
        wsl.run = lambda *a, **k: types.SimpleNamespace(returncode=0, stdout="/usr/bin/prog_x")
        ans.append(wsl.distro_for("prog_x"))
        check("C17", ans == [None, "U"] or wsl.disabled(), f"one slow WSL answer is not remembered ({ans})")
    finally:
        wsl.distros, wsl.run, wsl._cfg, wsl._save = saved[:4]
        wsl._MEM.clear()
        wsl._MEM.update(saved[4])


if __name__ == "__main__":
    for f in (nan_is_no_agreement, names, coils, welds, flutter_verdict, damage_end, small_ones, bh, flow_and_files, pack):
        try:
            f()
        except Exception as e:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            check(f.__name__, False, f"raised {type(e).__name__}: {e}")
    print("ALL PASS" if not BAD else f"SOME FAIL: {sorted(set(BAD))}")
    sys.exit(1 if BAD else 0)
