"""FEniCSx after an interrupted compile. FEniCSx writes <form>.c when it starts to compile a form and <form>.c.cached
when it is done; a run stopped in between (Stop, a crash, a shutdown) left the .c behind, and every later run of that
study waited 10 s and failed ("JIT compilation timed out") until someone cleaned the folder by hand (2026-12-24).
  J1  a run is ended while it compiles -> the next run of the same study works
  J2  a compile still going on in another process is left alone, and that run finishes
  J3  two runs that need the same new form at the same time both finish
  J4  the same leftover on the Linux route (FEniCSx in WSL) does not block the next run either
Every case uses its own empty compile folder; the program's real one is not touched."""
import glob
import os
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

CHILD = """
import os, sys
sys.path.insert(0, sys.argv[1])
from solverstudio.core import mesher
from solverstudio.modules.structural import model, solvers
wd = sys.argv[2]
m = mesher.run_mesher({"kind": "tube", "path": "", "dims": {"ro": 25.0, "ri": 20.0, "h": 30.0}, "scale_to_mm": 1.0},
                      "mesh2", 12.0, 0.3, wd)
import numpy as np
z = [f for f in m.faces if np.allclose(m.nodes[m.face_nodes([f])][:, 2], 0.0)]
t = [f for f in m.faces if np.allclose(m.nodes[m.face_nodes([f])][:, 2], 30.0)]
mat = {"name": "steel", "E": 200.0, "nu": 0.3, "density": 7850.0}
s = model.StructStudy(name="j", type="static", material=mat, fixtures=[model.Fixture("fixed", z)],
                      loads=[model.Load("force", t, 1000.0, [0, 0, 1])])
r = solvers.run("FEniCSx", s, m, os.path.join(wd, "fx"))
print("UMAX %.8e" % float(np.linalg.norm(r.disp, axis=1).max()), flush=True)
"""


def start(tmp, tag, cache, **more):
    wd = os.path.join(tmp, tag)
    os.makedirs(wd, exist_ok=True)
    log = open(os.path.join(wd, "log.txt"), "w", encoding="utf-8")
    env = dict(os.environ, SOLVERSTUDIO_JIT_CACHE=cache, PYTHONUNBUFFERED="1", **more)
    p = subprocess.Popen([sys.executable, "-c", CHILD, ROOT, wd], stdout=log, stderr=subprocess.STDOUT, env=env)
    p.log = log.name
    return p


def result(p, limit=300):
    try:
        p.wait(limit)
    except subprocess.TimeoutExpired:
        kill_tree(p.pid)
        return None, "no result after %d s" % limit
    txt = open(p.log, encoding="utf-8", errors="replace").read()
    u = [l.split()[1] for l in txt.splitlines() if l.startswith("UMAX")]
    return (float(u[0]) if p.returncode == 0 and u else None), " ".join(txt.split())[-220:]


def kill_tree(pid):
    import psutil
    try:
        top = psutil.Process(pid)
        ps = top.children(recursive=True) + [top]
    except psutil.NoSuchProcess:
        return
    for q in ps:
        try:
            q.kill()
        except psutil.Error:
            pass
    psutil.wait_procs(ps, timeout=20)


def compiling(cache, p, limit=120):
    """The form being compiled (its .c exists, no .c.cached), or None when the run ended first."""
    t0 = time.time()
    while time.time() - t0 < limit and p.poll() is None:
        for c in glob.glob(os.path.join(cache, "fenics", "*.c")):
            if not os.path.exists(c + ".cached"):
                return c
        time.sleep(0.02)
    return None


def linux(tmp, check):
    """J4. The Linux FEniCSx of this program keeps its forms below XDG_CACHE_HOME/solverstudio: here in the test's folder,
    not in the Linux home. A form whose .cached is taken away is exactly what a run ended while compiling leaves."""
    from solverstudio.core import wsl
    from solverstudio.modules.structural import solvers
    if wsl.disabled() or not (solvers._wsl_has("ccx") and solvers._wsl_py("dolfinx")):
        print("J4: SKIPPED - no FEniCSx in WSL on this PC (or WSL is switched off)", flush=True)
        return
    cache = os.path.join(tmp, "c4")
    os.makedirs(cache)
    env = {"SOLVERSTUDIO_NO_NATIVE": "1", "XDG_CACHE_HOME": cache,
           "WSLENV": ":".join(x for x in (os.environ.get("WSLENV"), "XDG_CACHE_HOME/p") if x)}
    u, txt = result(start(tmp, "j4a", cache, **env), 600)
    done = glob.glob(os.path.join(cache, "solverstudio", "fenics", "*.c.cached"))
    if not (u and done):
        check("J4", False, f"the first run gave no answer or no compiled forms ({len(done)}): {txt}")
        return
    os.remove(done[0])
    v, txt = result(start(tmp, "j4b", cache, **env), 600)
    check("J4", v and abs(v / u - 1) < 1e-12 and os.path.exists(done[0]), "Linux: an unfinished form is compiled again: "
          + (f"{u:.6e} and {v:.6e}" if v else txt))


def main():
    from solverstudio.core import native
    if not (native.has("fenicsx") and native.has("gcc")):
        print("SKIPPED: the Windows solver pack with FEniCSx is not installed")
        return 0
    tmp = tempfile.mkdtemp(prefix="ss_jit_")
    ok = True

    def check(name, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)
    try:
        cache = os.path.join(tmp, "c1")
        p = start(tmp, "j1a", cache)
        c = compiling(cache, p)
        kill_tree(p.pid)
        left = bool(c) and os.path.exists(c) and not os.path.exists(c + ".cached")
        t0 = time.time()
        u, txt = result(start(tmp, "j1b", cache))
        check("J1", left and u, f"stopped while compiling (left behind: {left}); the next run: "
              + (f"largest displacement {u:.6e} mm in {time.time() - t0:.0f} s" if u else txt))
        if hasattr(native, "clear_stale_jit"):
            cache = os.path.join(tmp, "c2")
            p = start(tmp, "j2", cache)
            c = compiling(cache, p)
            os.environ["SOLVERSTUDIO_JIT_CACHE"] = cache
            gone = native.clear_stale_jit()
            os.environ.pop("SOLVERSTUDIO_JIT_CACHE")
            kept = bool(c) and not gone
            u2, txt = result(p)
            check("J2", kept and u2, f"a compile in progress is left alone: {kept}; that run finished: {bool(u2)}"
                  + ("" if u2 else " - " + txt))
        else:
            check("J2", False, "native.clear_stale_jit is missing")
        cache = os.path.join(tmp, "c3")
        ps = [start(tmp, f"j3{k}", cache) for k in "ab"]
        us = [result(p) for p in ps]
        good = all(x[0] for x in us) and abs(us[0][0] / us[1][0] - 1) < 1e-12
        check("J3", good, "two runs needing the same new form at once: " +
              ", ".join(f"{x[0]:.6e}" if x[0] else x[1] for x in us))
        linux(tmp, check)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("ALL PASS" if ok else "SOME FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
