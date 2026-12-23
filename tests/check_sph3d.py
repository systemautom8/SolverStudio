"""Quick checks of the 3-D free-surface study (solverstudio/modules/sph3d), about a minute.

C1 study rules: a missing water body, a solid thinner than 4 particle spacings, a moving body without its motion and a
   floating body with an impossible density are refused; a good study passes
C2 verdict rules (compare.py): two engines within the tolerances -> verified; a floating body 2 dp apart -> disagree;
   one engine -> single; a moving body off its given motion -> disagree, with a note
C3 the graphics card failing (simulated) -> DualSPHysics solves on the processor instead and says so
C4 a study survives to_dict / from_dict unchanged
C5 DualSPHysics' particle files are deleted once read; a run that would not fit on the disk is refused first
"""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.sph3d import compare, dsph  # noqa: E402
from solverstudio.modules.sph3d.model import Sph3dStudy, issues  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "check_sph3d")
BAD = []


def check(tag, ok, text=""):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)


def model():
    t = 50.0
    parts = [{"kind": "box", "p0": [-t, -t, -t], "size": [300, 300, t], "name": "Floor"},
             {"kind": "box", "p0": [-t, -t, 0], "size": [t, 300, 200], "name": "Wall x0"},
             {"kind": "box", "p0": [200, -t, 0], "size": [t, 300, 200], "name": "Wall x1"},
             {"kind": "box", "p0": [0, -t, 0], "size": [200, t, 200], "name": "Wall y0"},
             {"kind": "box", "p0": [0, 200, 0], "size": [200, t, 200], "name": "Wall y1"},
             {"kind": "box", "p0": [0, 0, 0], "size": [200, 200, 80], "name": "Water"},
             {"kind": "box", "p0": [70, 70, 60], "size": [60, 60, 60], "name": "Box"}]
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": False, "dims": {"parts": parts}}
    return mesher.run_mesher(geo, "tess", 10.0, 0.3, os.path.join(OUT, "tess"))


def study(tess, dp=12.0):
    st = Sph3dStudy(name="chk", dp=dp, t_end=0.1, out_dt=0.05)
    for b, n in zip(tess.bodies, tess.body_names):
        st.bodies[str(b)] = {"role": "fluid" if n == "Water" else "floating" if n == "Box" else "wall",
                             "density": 500.0}
    return st


def main():
    os.makedirs(OUT, exist_ok=True)
    tess = model()
    names = dict(zip(tess.body_names, tess.bodies))
    st = study(tess)
    good = issues(st, tess)
    st2 = study(tess)
    st2.bodies[str(names["Water"])]["role"] = "wall"
    no_water = issues(st2, tess)
    st3 = study(tess, dp=20.0)                                   # 50 mm walls < 4 x 20 mm
    thin = issues(st3, tess)
    st4 = study(tess)
    st4.bodies[str(names["Box"])] = {"role": "moving", "motion": "rotate", "rpm": 0.0}
    no_motion = issues(st4, tess)
    st5 = study(tess)
    st5.bodies[str(names["Box"])]["density"] = 1.0
    bad_rho = issues(st5, tess)
    check("C1", not good and no_water and thin and no_motion and bad_rho,
          f"good {good}; no water {no_water[:1]}; thin {thin[:1]}; no motion {no_motion[:1]}; density {bad_rho[:1]}")

    box = names["Box"]
    t = np.linspace(0, 1, 11)
    eye = np.repeat(np.eye(3)[None], len(t), 0)

    def fake(name, dz, n=500):
        rng = np.random.default_rng(1)
        F = [rng.random((n, 3)) * [0.2, 0.2, 0.08] for _ in t]
        return dict(engine=name, device="test", t=t, fluid=F, n_fluid=n,
                    poses={box: (eye, np.tile([0.0, 0.0, dz], (len(t), 1)))})
    s_ok = compare.verdict(st, tess, [fake("A", 0.0), fake("B", 0.5 * st.dp)])
    s_far = compare.verdict(st, tess, [fake("A", 0.0), fake("B", 2.0 * st.dp)])
    s_one = compare.verdict(st, tess, [fake("A", 0.0)])
    stm = study(tess)
    stm.bodies[str(box)] = {"role": "moving", "motion": "translate", "velocity": [0.1, 0, 0]}
    s_mov = compare.verdict(stm, tess, [fake("A", 0.0), fake("B", 0.0)])        # did not move: 100 mm off at 1 s
    check("C2", s_ok[0] == "verified" and s_far[0] == "disagree" and s_one[0] == "single" and
          s_mov[0] == "disagree" and s_mov[2], f"{s_ok[0]}, {s_far[0]}, {s_one[0]}, {s_mov[0]} {s_mov[2][:1]}")

    if dsph.home():
        real = dsph._run

        def failing(args, wd, log, what):
            if what == "solve" and "-gpu" in args:
                raise RuntimeError("CUDA error: no kernel image is available for execution on the device")
            return real(args, wd, log, what)
        dsph._run = failing
        dsph_has = dsph.has_gpu
        dsph.has_gpu = lambda: True
        try:
            st.gpu = True
            r = dsph.run(st, tess, os.path.join(OUT, "dsph"))
        finally:
            dsph._run, dsph.has_gpu = real, dsph_has
        check("C3", not r["gpu"] and "processor instead" in r["note"] and len(r["t"]) >= 2 and r["n_fluid"] > 0,
              f"gpu {r['gpu']}; note '{r['note'][:120]}'; {len(r['t'])} frames, {r['n_fluid']} particles")
        gone = not os.path.exists(os.path.join(OUT, "dsph", "Case_out", "data")) and \
            os.path.isfile(os.path.join(OUT, "dsph", "Case_out", "Run.out"))
        real_need = dsph.disk_needed
        dsph.disk_needed = lambda *_a: 1e15
        try:
            dsph.run(st, tess, os.path.join(OUT, "dsph_full"))
            refused = "not refused"
        except RuntimeError as e:
            refused = str(e)
        finally:
            dsph.disk_needed = real_need
        check("C5", gone and refused.startswith("Not enough free disk space"),
              f"particle files removed after reading, Run.out kept: {gone}; a run too big for the disk: {refused[:110]}")
    else:
        check("C3", False, "DualSPHysics is not installed")

    d = st.to_dict()
    check("C4", Sph3dStudy.from_dict(d).to_dict() == d, "to_dict / from_dict round trip")
    print("ALL PASS" if not BAD else f"SOME FAIL: {BAD}", flush=True)
    sys.exit(1 if BAD else 0)


if __name__ == "__main__":
    main()
