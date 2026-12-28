"""The verdict itself on trial: made-up results for every structural study type, one quantity falsified at a time.

Until 2026-12-25 no test ever gave solvers.verdict a wrong finite number. This one builds the results that two or three
solvers would hand over for a small part of two bodies, sends them through solvers.run the program's own way (only the
solver's process is replaced) and asks for the verdict:
  honest     results 0.01 % apart are VERIFIED; so are results half the study's tolerance apart, and things that may
             differ: sign and size of a mode shape, the mixture of two modes of one frequency, the sign at a worst moment
  limit      one and a half times the tolerance is UNVERIFIED
  falsified  twice as large, to the wrong side, one part only, one direction only, the largest value in another place, a
             mode missing or swapped, no number, zero, other units, another solver's numbers: UNVERIFIED, or the window
             says that this quantity is not compared (verdict_text.left)
  together   all solvers wrong alike, where that can be seen: no number, no movement, half the load at the supports
  corner     8 % more stress in one solver at a sharp corner: partly cross-checked, and the place is named; the same 8 %
             on a smooth surface: UNVERIFIED
  words      the solver that stands alone is named, every tolerance has a written reason, the Help table lists every
             study type a solver is used for
The limits are those of structural/compare.py, written there with their reasons before this test ran for the first time.
No solver and no mesher runs: it takes seconds.

    .venv/Scripts/python.exe tests/check_verdict.py [-v] [study type ...]
"""
import copy
import dataclasses
import itertools
import os
import sys
import tempfile
import types

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.core import materials  # noqa: E402
from solverstudio.core.mesher import MeshData, TET10_EDGES  # noqa: E402
from solverstudio.modules.structural import model as sm, solvers, stress  # noqa: E402
try:
    from solverstudio.modules.structural import compare as cmp_, verdict_text as vt
except ImportError:                                  # the program before 2026-12-25
    cmp_ = vt = None

L, W, H = 30.0, 10.0, 5.0                            # mm: "bracket" 0..20, "pin" 20..30, elements of 5 mm
NAMES, EPS = ("Kratos", "CalculiX", "FEniCSx"), (0.0, 1e-4, -0.7e-4)
nan = float("nan")
LOUD = "-v" in sys.argv
BAD, COUNT = [], {}


def check(tag, ok, text):
    kind = tag.split(" ")[0]
    n = COUNT.setdefault(kind, [0, 0])
    n[0] += 1
    n[1] += bool(ok)
    if not ok:
        BAD.append(tag)
    if LOUD or not ok:
        print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)


def tiny(folder):
    """Two bodies that share a face, 144 tetrahedra with 10 nodes on a regular grid, as the mesher would save them."""
    n = [int(2 * s / H) + 1 for s in (L, W, W)]      # (a grid of half elements)
    g = np.stack(np.meshgrid(*[np.arange(k) for k in n], indexing="ij"), -1).reshape(-1, 3)

    def at(p):
        return int((p[0] * n[1] + p[1]) * n[2] + p[2])
    tets, body = [], []
    for c in itertools.product(*[range(0, k - 1, 2) for k in n]):
        for perm in itertools.permutations(range(3)):
            p = [np.array(c)]
            for a in perm:
                p.append(p[-1] + 2 * np.eye(3, dtype=int)[a])
            if np.linalg.det(np.array(p[1:]) - p[0]) < 0:
                p[1], p[2] = p[2], p[1]
            tets.append([at(q) for q in p] + [at((p[a] + p[b]) // 2) for a, b in TET10_EDGES])
            body.append(1 if c[0] * H / 2 < 20 else 2)
    X, tets, body = g * H / 2, np.array(tets), np.array(body)
    tris, face = [], []
    planes = {(0, 0.0): 1, (0, 20.0): 6, (0, L): 7, (1, 0.0): 2, (1, W): 3, (2, 0.0): 4, (2, W): 5}
    for b in (1, 2):
        seen = {}
        for t in tets[body == b]:
            for f in ((0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)):
                k = [int(t[i]) for i in f]
                seen.setdefault(tuple(sorted(k)), []).append(k)
        for k in (v[0] for v in seen.values() if len(v) == 1):
            c = X[k]
            a = next(a for a in range(3) if np.ptp(c[:, a]) == 0)
            tag = planes[(a, float(c[0, a]))]
            if tag == 6 and b == 2:                  # (the shared face is listed once)
                continue
            tris.append(k)
            face.append(tag if b == 1 or tag == 7 else tag + 6)
    path = os.path.join(folder, "tiny.npz")
    np.savez(path, nodes=X, tets=tets, tet_body=body, tris=np.array(tris), tri_face=np.array(face),
             face_body=np.array([[f, 1] for f in range(1, 7)] + [[f, 2] for f in range(6, 12)]), bodies=np.array([1, 2]),
             body_names=np.array(["bracket", "pin"]))
    return MeshData(path)


FOLDER = tempfile.mkdtemp()
M = tiny(FOLDER)
X = M.nodes
x, y, z = X.T
s = x / L
WAVE = np.cos(0.1 * x + 0.2 * y + 0.3 * z)           # an honest difference between solvers is smooth
PIN = np.setdiff1d(M.tets[M.tet_body == 2], M.tets[M.tet_body == 1])
BRACKET = np.setdiff1d(M.tets[M.tet_body == 1], M.tets[M.tet_body == 2])
CORNERS = np.unique(M.tets[:, :4])


def node(p):
    return int(np.argmin(np.linalg.norm(X - np.asarray(p, float), axis=1)))


MIRROR = np.array([node((L - p[0], p[1], p[2])) for p in X])
STEEL = dataclasses.asdict(materials.get(materials.DEFAULT))
FIX = sm.Fixture("fixed", [1])
PULL = sm.Load("force", [7], 100.0, [0.1, 0.05, -1.0])
F = 100.0 * np.array([0.1, 0.05, -1.0]) / np.linalg.norm([0.1, 0.05, -1.0])
# bent down by 0.1 mm at the end; X moves a fifth and Y a twenty-fifth of that
U = np.c_[0.02 * (z / W - 0.5) * 2 * s * (2 - s), 0.004 * s * s * (1 + 0.1 * y / W), -0.1 * s * s * (3 - s) / 2]
T = 20 + 80 * (1 - s) * (1 + 0.05 * s * y / W)       # 100 degC at one end, 20 at the other
BIG = float(np.linalg.norm(U, axis=1).max())


def near(a, e):
    """`a` as another solver gives it: a share e off, smoothly."""
    a = np.array(a)
    return a * (1 + e * WAVE.reshape((-1,) + (1,) * (a.ndim - 1)))


def study(kind, **k):
    k.setdefault("fixtures", [copy.deepcopy(FIX)])
    k.setdefault("loads", [copy.deepcopy(PULL)])
    return sm.StructStudy(name=kind, type=kind, material=dict(STEEL), conductivity=54.0, **k)


def res(**k):
    return sm.StructResult(solver="", nodes=X.copy(), **k)


def through(st, name, made):
    """A made-up result on the program's own way: as if the solver's process had just written it."""
    keep = solvers.run_child, solvers._run
    solvers.run_child = lambda mod, _st, _mesh, wd, **k: made.get(os.path.basename(wd)) or made[""]
    if made.get("whole"):
        solvers._run = lambda *a, **k: made[""]
    try:
        r = solvers.run(name, st, M, FOLDER)
    finally:
        solvers.run_child, solvers._run = keep
    r.solver = name
    return r


def judge(st, mades):
    rs = [through(st, n, m) for n, m in zip(NAMES, mades)]
    return rs, solvers.verdict(st, rs)


# ------------------------------------------------------------------ ways to be wrong
def times(k, ids=None, axis=None):
    def f(a):
        i = slice(None) if ids is None else ids
        if axis is None:
            a[i] = a[i] * k
        else:
            a[i, axis] = a[i, axis] * k
    return f


def elsewhere(a):
    a[:] = a[MIRROR].copy()


def one_nan(a):
    a[node((10, 5, 5))] = nan


def vector(what, get):
    return [(f"{what}: {way}", lambda m, f=f: f(get(m)), None) for way, f in (
        ("twice as large", times(2)), ("to the wrong side", times(-1)), ("bracket half as far", times(.5, BRACKET)),
        ("pin half as far", times(.5, PIN)), ("X twice", times(2, axis=0)), ("Y twice", times(2, axis=1)),
        ("Z twice", times(2, axis=2)), ("Y to the wrong side", times(-1, axis=1)),
        ("X of the bracket to the wrong side", times(-1, BRACKET, 0)), ("the same values in another place", elsewhere),
        ("one point without a number", one_nan), ("no number", times(nan)), ("zero", times(0)),
        ("in metres", times(1e-3)))]


def level(what, get, kelvin=False):
    def shifted(ids, share):
        def f(a):
            a[ids] += share * np.ptp(a)
        return f
    ways = [("twice as large", times(2)), ("wrong sign", times(-1)), ("bracket a tenth of the span too high",
                                                                    shifted(BRACKET, .1)),
            ("pin a tenth of the span too low", shifted(PIN, -.1)), ("the same values in another place", elsewhere),
            ("one point without a number", one_nan), ("no number", times(nan)), ("zero", times(0))]
    if kelvin:
        ways.append(("in kelvin", lambda a: a.__iadd__(273.15)))
    return [(f"{what}: {way}", lambda m, f=f: f(get(m)), None) for way, f in ways]


def own(what, get, unit="in pascal", said=None):
    """A field of which only the largest value and its place count (the solver's own stress, a plastic strain)."""
    return [(f"{what}: {way}", lambda m, f=f: f(get(m)), w) for way, f, w in (
        ("twice as large", times(2), None), ("the same values in another place", elsewhere, said),
        ("pin twice", times(2, PIN), said), ("one point without a number", one_nan, None), ("no number", times(nan), None),
        ("zero", times(0), None), (unit, times(1e6), None))]


def force(get):
    def sideways(a):
        a[0] = 0.0
    return [(f"support force: {way}", lambda m, f=f: f(get(m)), None) for way, f in (
        ("twice as large", times(2)), ("wrong sign", times(-1)), ("sideways part missing", sideways), ("no number", times(nan)),
        ("zero", times(0)), ("in kN", times(1e-3)))]


def number(what, get, put, zero=True):
    ways = [("twice as large", 2.0), ("wrong sign", -1.0), ("no number", nan), ("a thousand times", 1e3)]
    return [(f"{what}: {way}", lambda m, k=k: put(m, get(m) * k), None) for way, k in ways + [("zero", 0.0)] * zero]


def entry(d, key, i=None):
    """(read, write) one number of a result's dictionary (or of a list in it)."""
    def get(m):
        v = getattr(m[""], d)[key] if d else getattr(m[""], key)
        return v if i is None else v[i]

    def put(m, v):
        o = getattr(m[""], d) if d else m[""].__dict__
        if i is None:
            o[key] = v
        else:
            o[key] = np.array(o[key]) if isinstance(o[key], np.ndarray) else list(o[key])
            o[key][i] = v
    return get, put


def kink(at, share=0.019):
    """One corner of the mesh out of place by 1.9 % of the largest movement: inside the 2 % of a movement, but the stress
    around it is wrong."""
    def f(m):
        (m.get("static") or m[""]).disp[node(at), 2] -= share * BIG
    return f


def shapes_of(r):
    return r.modes


def modes(vals="freqs"):
    def drop(m):
        r = m[""]
        setattr(r, vals, [v for i, v in enumerate(getattr(r, vals)) if i != 2])
        r.modes = [v for i, v in enumerate(r.modes) if i != 2]

    def swap(m):
        r = m[""]
        r.modes[2], r.modes[4] = r.modes[4], r.modes[2]

    def shape(f, i=2):
        def g(m):
            f(m[""].modes[i])
        return g
    out = [("mode 3 missing", drop, None), ("shapes of modes 3 and 5 swapped", swap, None),
           ("bracket still in mode 3", shape(times(.5, BRACKET)), None), ("pin wrong in mode 5", shape(times(-1, PIN), 4), None),
           ("mode 3 in another place", shape(elsewhere), None), ("a point of mode 3 without a number", shape(one_nan), None),
           ("mode 3 without a number", shape(times(nan)), None), ("mode 3 zero", shape(times(0)), None)]
    out += [(f"values {way}", lambda m, k=k: setattr(m[""], vals, [v * k for v in getattr(m[""], vals)]), None)
            for way, k in (("in rad/s", 2 * np.pi), ("without a number", nan), ("zero", 0.0), ("of the wrong sign", -1.0))]
    return [(f"modes: {w}", f, said) for w, f, said in out]


# ------------------------------------------------------------------ the study types
CASES = {}


def case(kind, st, make, ways, tol_way, fine=(), label=""):
    """make(e): the made-up output of one solver, a share e off. tol_way(made, k): its main quantity a share k off. fine:
    changes that must stay VERIFIED."""
    CASES[kind + (f" ({label})" if label else "")] = types.SimpleNamespace(study=st, make=make, ways=ways, tol_way=tol_way,
                                                                          fine=list(fine))


def scaled(get):
    def f(m, k):
        a = get(m)
        a *= 1 + k
    return f


def disp(m):
    return (m.get("static") or m[""]).disp


def reac(m):
    return (m.get("static") or m[""]).reaction


STRESS_WAYS = [("stress alone, at the fixture", kink((5, 0, 10)), None), ("stress alone, in the pin", kink((25, 0, 10)), None)]


def mechanical():
    for kind in ("static", "contact", "fatigue"):
        case(kind, study(kind, n_modes=6), lambda e: {"": res(disp=near(U, e), reaction=-F * (1 + e))},
             vector("movement", disp) + force(reac) + STRESS_WAYS, scaled(disp))
    loads = [copy.deepcopy(PULL), sm.Load("temperature", [1], 100.0), sm.Load("temperature", [7], 20.0)]
    case("thermal_stress", study("thermal_stress", loads=loads),
         lambda e: {"thermal": res(temp=near(T, e / 10), heat=50.0 * (1 + e)),
                    "static": res(disp=near(U, e), reaction=-F * (1 + e))},
         vector("movement", disp) + force(reac) + STRESS_WAYS + level("temperature", lambda m: m["thermal"].temp, True),
         scaled(disp))
    volt = [sm.Load("voltage", [1], 5.0), sm.Load("voltage", [7], 0.0), sm.Load("temperature", [1], 20.0)]
    V = 5.0 * (1 - s) * (1 + 0.05 * s * y / W)
    case("thermal_stress", study("thermal_stress", loads=volt),
         lambda e: {"electric": res(temp=near(V, e), heat=2.5 * (1 + e)), "thermal": res(temp=near(T, e / 10), heat=1.0 + e),
                    "static": res(disp=near(U, e), reaction=0 * F)},
         level("potential", lambda m: m["electric"].temp), scaled(disp), label="heated by a current")
    own_vm = stress.study_stress(study("static"), M, U)[0]
    st = study("nonlinear", plastic=True)
    peeq = np.maximum(own_vm / 100.0 - 1, 0) * 0.01      # (over 210 it was zero everywhere: twice zero is right)
    case("nonlinear", st, lambda e: {"": res(disp=near(U, e), reaction=-F * (1 + e), vm=near(own_vm, e), peeq=near(peeq, e))},
         vector("movement", disp) + force(reac) + own("stress", lambda m: m[""].vm)
         + own("plastic strain", lambda m: m[""].peeq, "in percent", "plastic strain"), scaled(disp))
    st = study("creep", creep_A=1e-12, creep_n=5.0, creep_hours=1000.0, creep_T=400.0)
    case("creep", st, lambda e: {"": res(disp=near(U, e), vm=near(own_vm, e), ceeq=near(own_vm * 1e-5, e),
                                        vm0=near(own_vm * 1.1, e), times=[0.0, 1000.0])},
         vector("movement", disp) + own("stress", lambda m: m[""].vm)
         + own("creep strain", lambda m: m[""].ceeq, "in percent", "creep strain")
         + own("stress at the start", lambda m: m[""].vm0, said="stress at the start")[:3], scaled(disp))
    pz = study("piezo", loads=[sm.Load("voltage", [1], 100.0), sm.Load("voltage", [7], 0.0)], pz_dir=[1.0, 0.0, 0.0])
    V = 100.0 * (1 - s) * (1 + 0.05 * s * y / W)
    case("piezo", pz, lambda e: {"": res(disp=near(U, e), temp=near(V, e / 10), charges=[1.234567e-9 * (1 + e),
                                                                                       -1.234567e-9 * (1 + e)])},
         vector("movement", disp) + level("potential", lambda m: m[""].temp)
         + number("charge", *entry("", "charges", 0)), scaled(disp))


def over_time():
    st = study("dynamic", t_end=0.02, n_steps=200, dyn_probe=[L, 0.0, W])
    p = sm.dyn_probe_node(st, M)
    t, tf = np.linspace(0, 0.02, 201), np.linspace(0, 0.02, 21)

    def g(v, late=0.0):
        v = np.maximum(np.asarray(v) - late, 0) / 0.02
        return 0.5 * (1 - np.cos(4 * np.pi * v)) * (1 + 0.3 * v)

    def make(e, late=0.0):
        u = near(U, e)
        return {"": res(hist_t=list(t), hist_u=g(t, late)[:, None] * u[p], times=list(tf),
                        frames=g(tf, late)[:, None, None] * u)}

    def late(by):
        def f(m):
            m[""] = make(1e-4, by * 0.015)[""]
        return f

    def frames(f):
        def h(m):
            for a in m[""].frames:
                f(a)
        return h
    pic = [(w.replace("movement", "shape"), (lambda m, f=f: [f({"": types.SimpleNamespace(disp=a)}) for a in m[""].frames]), k)
           for w, f, k in vector("movement", disp)]
    kinks = [(w, (lambda m, f=f: [f({"": types.SimpleNamespace(disp=a)}) for a in m[""].frames]), k)
             for w, f, k in STRESS_WAYS]
    hist = [("probe: twice as large", times(2)), ("probe: to the wrong side", times(-1)), ("probe: Y twice", times(2, axis=1)),
            ("probe: no number", times(nan)), ("probe: zero", times(0)), ("probe: in metres", times(1e-3)),
            ("probe: second half still", times(0, slice(100, None)))]
    case("dynamic", st, make, [(w, lambda m, f=f: f(m[""].hist_u), None) for w, f in hist] + pic + kinks
         + [("everything 5 % late", late(.05), None)],
         lambda m, k: (m[""].hist_u.__imul__(1 + k), m[""].frames.__imul__(1 + k)), [("everything 0.5 % late", late(.005))])
    st = study("harmonic", f_start=50.0, f_end=500.0, n_freq=46, dyn_probe=[L, 0.0, W])
    fr = np.linspace(50, 500, 226)

    def H_(f, e=0.0):
        f = np.asarray(f, float)
        return sum(a / (1 - (f / f0) ** 2 + 0.04j * f / f0) for f0, a in ((205.7 * (1 + e), 1.0), (410.3 * (1 + e), 0.6)))

    def make_h(e):
        u, pk = near(U, e), 205.7 * (1 + e / 10)
        field = u * H_(pk, e / 10)
        a = np.linalg.norm(np.abs(field[p]))
        return {"": res(freqs=[pk, 410.3 * (1 + e / 10)], harm=dict(
            h_f=fr.copy(), h_u=H_(fr, e / 10)[:, None] * u[p], h_peak=np.array([pk, a]), h_field=field,
            h_probe=np.array([p]), h_nat=np.array([pk, 410.3])))}

    def fld(m):
        return m[""].harm["h_field"]

    def second(m):
        m[""].harm["h_u"][fr > 300] *= 0.5

    def flip(m):
        m[""].harm["h_field"] *= -1

    def all_of(m, k):
        for q in ("h_u", "h_field"):
            m[""].harm[q] *= 1 + k
        m[""].harm["h_peak"][1] *= 1 + k
    case("harmonic", st, make_h, [(w, f, "phase" if w == "field at the peak: to the wrong side" else k) for w, f, k in vector("field at the peak", fld)]
         + [("sweep: second resonance half as high", second, None)]
         + number("peak", lambda m: m[""].harm["h_peak"][1], lambda m, v: m[""].harm["h_peak"].__setitem__(1, v))
         + number("frequency of the peak", lambda m: m[""].harm["h_peak"][0],
                  lambda m, v: m[""].harm["h_peak"].__setitem__(0, v)), all_of,
         [("the worst moment half a cycle later", flip)])
    phi = np.stack([np.c_[0 * s, 0 * s, np.sin(np.pi * s / 2)], np.c_[0 * s, np.sin(np.pi * s / 2), 0.1 * s],
                    np.c_[0.1 * s, 0 * s, np.sin(3 * np.pi * s / 2)]]) * 1e3
    st = study("shock", loads=[], rs_table=[[10.0, 1.0], [5000.0, 1.0]], rs_dir=[0.0, 0.6, 0.8])

    def make_s(e):
        mt = 0.0125 * STEEL["density"] * 1e-9 * 0 + 2.4e-5
        gam = np.array([[0.0, 0.0, 4.1e-3], [0.0, 3.9e-3, 1e-4], [1e-4, 0.0, 2.1e-3]]) * (1 + e)
        return {"": res(freqs=[812.3 * (1 + e / 10), 1520.7, 4021.9], shock=dict(
            rs_f=np.array([812.3 * (1 + e / 10), 1520.7, 4021.9]), rs_phi=np.stack([near(q, e) for q in phi]), rs_gam=gam,
            rs_meff=gam ** 2, rs_mtot=np.full(3, mt), rs_react=gam * np.array([[2e4], [7e4], [5e5]])))}

    def every(f):
        def h(m):
            for a in m[""].shock["rs_phi"]:
                f(a)
        return h
    sh = [("shapes: bracket half as far", every(times(.5, BRACKET)), None), ("shapes: Y twice", every(times(2, axis=1)), None),
          ("shapes: in another place", every(elsewhere), None), ("shapes: no number", every(times(nan)), None),
          ("shapes: zero", every(times(0)), None), ("shapes: one point without a number", every(one_nan), None)]
    sh += [(f"base force: {w}", (lambda m, f=f: f(m[""].shock["rs_react"])), None) for w, f in (
        ("twice", times(2)), ("Y missing", times(0, axis=1)), ("no number", times(nan)), ("zero", times(0)))]
    case("shock", st, make_s, sh, lambda m, k: m[""].shock["rs_phi"].__imul__(1 + k))


def bent(i, a):
    """A made-up mode shape: half waves along X, movement along axis a."""
    u = np.zeros((len(X), 3))
    u[:, a] = np.sin((2 * i - 1) * np.pi * s / 2)
    u[:, 0] += 0.1 * np.cos(i * np.pi * s) * (X[:, 2 if a == 2 else 1] / W - 0.5)
    return u


def by_modes():
    twist = np.c_[0 * s, -(z / W - 0.5) * np.sin(np.pi * s / 2), (y / W - 0.5) * np.sin(np.pi * s / 2)]
    S6 = [bent(1, 2), bent(1, 1), bent(2, 2), bent(2, 1), twist, np.c_[np.sin(np.pi * s / 2), 0 * s, 0 * s]]
    f6 = np.array([812.31, 812.94, 4021.7, 4488.2, 6120.4, 8044.2])

    def upside(m):
        m[""].modes = [-3.7 * q for q in m[""].modes]

    def mixed(m):
        a, b = m[""].modes[:2]
        m[""].modes[:2] = [0.6 * a + 0.8 * b, 0.8 * a - 0.6 * b]

    def make(vals, shapes):
        return lambda e: {"": res(**{"freqs" if vals is f6 else "factors": [float(v * (1 + e / 10)) for v in vals]},
                                  modes=[near(q, e) for q in shapes])}

    def off(name):
        return lambda m, k: setattr(m[""], name, [v * (1 + k) for v in getattr(m[""], name)])
    fine = [("shapes upside down and 3.7 times as large", upside), ("two modes of one frequency mixed", mixed)]
    case("frequency", study("frequency", loads=[]), make(f6, S6), modes(), off("freqs"), fine)
    b6 = np.array([1.9012, 1.9031, 4.217, 5.034, 7.713, 9.912])
    case("buckling", study("buckling", n_buckling=6), make(b6, S6), modes("factors"), off("factors"), fine)
    P = [np.c_[0 * s, 0 * s, q] for q in (np.cos(np.pi * s), np.cos(np.pi * s) * 0.1 + np.cos(np.pi * y / W),
                                          np.cos(2 * np.pi * s), np.cos(np.pi * z / W), np.cos(np.pi * s) * np.cos(np.pi * y / W),
                                          np.cos(3 * np.pi * s))]
    fa = np.array([5716.1, 5719.8, 11433.2, 17150.4, 18077.6, 21001.2])
    case("acoustic", study("acoustic", loads=[], fixtures=[]),
         lambda e: {"": res(freqs=[float(v * (1 + e / 10)) for v in fa], modes=[near(q, e) for q in P])},
         # (the mirror image of a cosine is the cosine: another place is no mistake there)
         [w for w in modes() if "mode 3 in another place" not in w[0]]
         + [("mode 3: half as loud in the pin", lambda m: times(.5, PIN)(m[""].modes[2]), None)], off("freqs"), fine)
    case("em_cavity", study("em_cavity", loads=[], fixtures=[]),
         lambda e: {"": res(freqs=[float(v * 1e6 * (1 + e / 10)) for v in f6], modes=[near(q, e) for q in S6] if e <= 0 else None)},
         [w for w in modes() if "values" in w[0]]
         + [("field picture: twice as large", lambda m: None, "field picture")], off("freqs"))
    for what, make_ in (("static", None), ("frequency", f6), ("buckling", b6)):
        st = study("shell", shell={"analysis": what, "faces": [5], "t": 1.0, "n_modes": 6})
        if make_ is None:
            own_vm = stress.study_stress(study("static"), M, U)[0]
            case("shell", st, lambda e: {"": res(disp=near(U, e), vm=near(own_vm, e)), "whole": True},
                 vector("movement", disp) + [(w, f, "gives no stress" if "one point" in w else k) for w, f, k in own("stress", lambda m: m[""].vm)],
                 scaled(disp), label=what)
        else:
            mk = make(make_, S6)
            case("shell", st, lambda e, mk=mk: dict(mk(e), whole=True), modes("freqs" if make_ is f6 else "factors"),
                 off("freqs" if make_ is f6 else "factors"), fine, label=what)


def levels():
    st = study("thermal", fixtures=[], loads=[sm.Load("temperature", [1], 100.0), sm.Load("temperature", [7], 20.0)])
    case("thermal", st, lambda e: {"": res(temp=near(T, e / 10), heat=50.0 * (1 + e))},
         level("temperature", lambda m: m[""].temp, True) + number("heat flow", *entry("", "heat")),
         lambda m, k: m[""].temp.__isub__(80 * k * (T < 99) * (T > 21)))
    # the whole part between 1000 and 1005 degC: 1 % of 1000 degC is twice the span
    hot = study("thermal", fixtures=[], loads=[sm.Load("temperature", [1], 1005.0), sm.Load("temperature", [7], 1000.0)])
    Th = 1000 + (T - 20) / 16
    case("thermal", hot, lambda e: {"": res(temp=near(Th, e / 1000), heat=3.0 * (1 + e))},
         [w for w in level("temperature", lambda m: m[""].temp, True) if "number" not in w[0]],
         lambda m, k: m[""].temp.__isub__(5 * k * (T < 99) * (T > 21)), label="5 K at 1000 °C")
    st = study("thermal", fixtures=[], loads=[sm.Load("temperature", [1], 100.0)], transient=True, t_init=20.0, t_end=60.0)
    st.phase_change = True
    ts = [0.0, 15.0, 30.0, 45.0, 60.0]

    def make(e):
        fr = np.stack([near(20 + (T - 20) * q / 60, e / 10) for q in ts])
        return {"": res(temp=fr[-1].copy(), heat=50.0 * (1 + e), frames=fr, times=list(ts), liquid=near(1 - s, e),
                        liquid_frames=np.stack([near((1 - s) * q / 60, e) for q in ts]))}
    case("thermal", st, make,
         [(f"halfway, {w}", (lambda m, f=f: f({"": types.SimpleNamespace(temp=m[""].frames[2])})), k)
          for w, f, k in level("temperature", lambda m: m[""].temp, True)]
         + [("liquid: in another place", lambda m: elsewhere(m[""].liquid), "liquid")],
         lambda m, k: m[""].temp.__isub__(80 * k * (T < 99) * (T > 21)), label="over time, melting")
    st = study("electric", fixtures=[], loads=[sm.Load("voltage", [1], 5.0), sm.Load("voltage", [7], 0.0)])
    V = 5.0 * (1 - s) * (1 + 0.05 * s * y / W)
    case("electric", st, lambda e: {"": res(temp=near(V, e), heat=2.5 * (1 + e))},
         level("potential", lambda m: m[""].temp) + number("current", *entry("", "heat")),
         lambda m, k: m[""].temp.__isub__(5 * k * (V > 0.1) * (V < 4.9)))
    st = study("acoustic_harm", fixtures=[], loads=[sm.Load("velocity", [1], 0.01)], f_start=100.0, f_end=300.0, n_freq=3)
    p = node((L, W, W))

    def sound(e):
        ps = [near(k * (1.2 + np.cos(k * s) * np.cos(0.1 * y)), e) for k in (1.0, 2.0, 3.0)]
        return {"": res(freqs=[100.0, 200.0, 300.0], modes=[np.c_[0 * s, 0 * s, q] for q in ps],
                        pprobe=[float(q[p]) for q in ps])}

    def louder(m, k):
        m[""].pprobe = [v * (1 + k) for v in m[""].pprobe]
        m[""].modes = [v * (1 + k) for v in m[""].modes]
    case("acoustic_harm", st, sound,
         [(w, (lambda m, f=f: f({"": types.SimpleNamespace(temp=m[""].modes[1][:, 2])})), k)
          for w, f, k in level("pressure at 200 Hz", lambda m: m[""].temp)]
         + number("pressure at the probe", *entry("", "pprobe", 1)), louder)


def own_verdicts():
    """The study types with a result of their own kind (their module's key_outputs, two of them their own verdict)."""
    w3 = np.array([101.3, 187.9, 260.4])

    def make(e):
        k = 1 + e
        return {"whole": True, "": res(freqs=list(w3 * k), vibro=dict(
            va_mf=w3 * k, va_mu=np.stack([near(bent(i, 2), e) for i in (1, 2, 3)]).astype(np.float32),
            va_mp=np.ones((3, len(X)), np.float32), va_f=np.array([100.0, 200.0]), va_pp=np.array([1.21 + .3j, 2.2 - .7j]) * k,
            va_up=np.array([[0, 0, 1e-6 + 2e-7j], [0, 1e-8, 3e-6]]) * k, va_power=np.array([1.3e-3, 2.7e-3]) * k,
            va_ring_ang=np.array([0.0, 45.0, 90.0]), va_ring=np.array([[1, .7, .3], [2, 1.1, .2]], complex) * k,
            va_ufield=np.stack([near(U, e)] * 2).astype(np.float32), probe_kind="node", has_power=True))}

    def one(d, key, i):
        return entry(d, key, i)
    case("vibroacoustic", study("vibroacoustic", loads=[]), make,
         number("coupled mode 2", *one("vibro", "va_mf", 1)) + number("sound at the probe", *one("vibro", "va_pp", 1))[:1]
         + number("radiated power", *one("vibro", "va_power", 1))
         + [("directivity: one side twice as loud", lambda m: m[""].vibro["va_ring"].__setitem__((1, 1), 2.2), None),
            ("movement at the probe: twice", lambda m: m[""].vibro["va_up"].__imul__(2), None),
            ("picture of mode 2: in another place", lambda m: elsewhere(m[""].vibro["va_mu"][1]), "pictures"),
            ("picture of the movement: pin still", lambda m: times(0, PIN)(m[""].vibro["va_ufield"][1]), "pictures")],
         lambda m, k: [m[""].vibro[q].__imul__(1 + k) for q in ("va_pp", "va_up", "va_power", "va_ring")])
    f5 = np.linspace(8e9, 12e9, 5)

    def fw(e):
        k = 1 + e
        S = np.zeros((5, 2, 2), complex)
        S[:, 0, 0] = S[:, 1, 1] = 0.31 * np.exp(1j * np.linspace(0, 2, 5)) * k
        S[:, 0, 1] = S[:, 1, 0] = 0.95 * np.exp(1j * np.linspace(1, 4, 5)) * k
        return {"whole": True, "": res(fw=dict(freqs=f5.copy(), S=S, eig_f=np.array([8.1e9, 9.7e9, 11.2e9]) * k,
                                               eig_Q=np.array([1200.0, 1310.0, 990.0]) * k, gain=np.linspace(4, 6, 5) * k,
                                               directivity=np.linspace(4.1, 6.1, 5) * k, rcs_mono=np.linspace(10, 30, 5) * k))}

    def phase(m):
        m[""].fw["S"][:, 0, 1] *= np.exp(1j)
    case("fullwave", study("fullwave", loads=[], fixtures=[]), fw,
         [("S21: twice as large", lambda m: m[""].fw["S"][:, 1, 0].__imul__(2), None),
          ("S11: zero", lambda m: m[""].fw["S"][:, 0, 0].__imul__(0), None),
          ("S: no number", lambda m: m[""].fw["S"].__imul__(nan), None),
          ("S21: one radian late", phase, "phase"),
          ("field picture: another", lambda m: None, "field pictures")]
         + number("resonance 2", *one("fw", "eig_f", 1)) + number("Q of resonance 2", *one("fw", "eig_Q", 1))
         + number("gain", *one("fw", "gain", 2)) + number("radar cross-section", *one("fw", "rcs_mono", 2)), None)

    def cd(e):
        k = 1 + e
        cv = np.array([[0, 0], [.5, 50], [1.2, 120], [1.9, 150], [2.0, 90]], float)
        return {"whole": True, "": res(cdamage=dict(control="load", curve=cv * k, x_fpf=1.2345 * k, P1=100.0, U1=0.1,
                                                    peak=np.array([1.9, 1.9, 0.31]) * k, x_max=5.0, reached=True, plies_end=[]))}
    case("composite_damage", study("composite_damage"), cd,
         number("first ply failure", *one("cdamage", "x_fpf", None)) + number("ultimate load", *one("cdamage", "peak", 1))
         + number("movement at the ultimate load", *one("cdamage", "peak", 2))
         + [("damage picture: another ply", lambda m: None, "which ply")], None)

    def weld(e):
        k = 1 + e
        Tp = np.array([[20, 20], [700, 90], [300, 120], [80, 60]], float) * k
        vm = near(100 + 50 * WAVE, e)
        n2 = [node((10, 5, 10)), node((25, 5, 10))]
        return {"whole": True, "": res(temp=near(T, e), disp=near(U, e), vm=vm, peeq=near(0.004 * (1 - s), e), mfg=dict(
            process="welding", probe_xyz=[X[i].tolist() for i in n2], probe_nodes=n2, probe_T=Tp, Tmax=2100.0 * k,
            fz_width=4.2 * k, fz_depth=1.9 * k, mech_solver="x"))}
    case("manufacturing", study("manufacturing", mfg={"process": "welding"}), weld,
         number("peak temperature", *one("mfg", "Tmax", None)) + number("fusion zone width", *one("mfg", "fz_width", None))
         + [("cooling at a probe: twice as hot", lambda m: m[""].mfg["probe_T"][:, 1].__imul__(2), None),
            ("distortion: twice as large", lambda m: m[""].disp.__imul__(2), None),
            ("distortion: in another place", lambda m: elsewhere(m[""].disp), "between the probes"),
            ("distortion: to the wrong side", lambda m: m[""].disp.__imul__(-1), "between the probes"),
            ("residual stress: twice as large", lambda m: m[""].vm.__imul__(2), None),
            ("residual stress: no number", lambda m: m[""].vm.__imul__(nan), None)], None)

    def mag(e):
        k = 1 + e
        return {"whole": True, "": res(mag=dict(
            energy=0.0123456 * k, mean_B={1: 0.81 * k, 2: 0.33 * k}, names={1: "bracket", 2: "pin"},
            probe_pts=np.array([[0, 0, 20.0], [5, 5, 20.0]]), probe_B=np.array([[0.01, 0.02, 0.3], [0.05, -0.01, 0.21]]) * k,
            forces={1: ([0.1 * k, -2.0 * k, 12.3 * k], 0.0, 15.0, 0.0)}, B_el=np.ones((144, 10, 3), np.float32)))}

    def mean(v):
        def f(m):
            m[""].mag["mean_B"][2] *= v
        return f

    def pull(i, v):
        def f(m):
            q = m[""].mag["forces"][1]
            q[0][i] *= v
        return f

    def field(m):
        m[""].mag["probe_B"][1] = m[""].mag["probe_B"][1][::-1]
    case("mag3d", study("mag3d", loads=[], fixtures=[]), mag, number("stored energy", *one("mag", "energy", None))
         + [("mean field of the pin: twice", mean(2), None), ("force: twice", pull(2, 2), None),
            ("force: to the wrong side", pull(2, -1), None), ("force: Y missing", pull(1, 0), None),
            ("force: no number", pull(2, nan), None),
            ("field at a probe: twice", lambda m: m[""].mag["probe_B"][1].__imul__(2), None),
            ("field at a probe: to the wrong side", lambda m: m[""].mag["probe_B"][1].__imul__(-1), None),
            ("field at a probe: another direction", field, None),
            ("field picture: another", lambda m: None, "away from the probes")], None)


# ------------------------------------------------------------------ the checks
def said(st, v, rs, word):
    """The window says under its banner that this is not compared."""
    return bool(word and vt and word in vt.left(st, v, rs))


def run_case(name, c):
    st, tol = c.study, solvers.TOL.get(c.study.type)
    rs, v = judge(st, [c.make(e) for e in EPS])
    check(f"honest {name}", v[0] == "verified", f"three solvers 0.01 % apart: {v[0]}, worst "
          f"{max([q[2] for q in v[2] if q[2] is not None], default=nan):.2%}")
    for way, f in c.fine:
        m = c.make(EPS[1])
        f(m)
        rs, v = judge(st, [c.make(0.0), m])
        check(f"honest {name} | {way}", v[0] == "verified", v[0])
    if c.tol_way:
        for k, want in ((.5, "verified"), (1.5, "disagree")):
            m = c.make(EPS[1])
            c.tol_way(m, k * tol)
            rs, v = judge(st, [c.make(0.0), m])
            check(f"limit {name}", v[0] == want, f"{k:g} x the tolerance of {tol:.1%}: {v[0]}")
    for way, f, word in c.ways:
        m = c.make(EPS[1])
        f(m)
        rs, v = judge(st, [c.make(0.0), m])
        # (a value that one solver lacks altogether, a mode it did not find: partly cross-checked is right as well)
        ok = v[0] == "disagree" or "missing" in way and v[0] == "partial" or said(st, v, rs, word)
        check(f"falsified {name} | {way}", ok, v[0])
    first = c.make(1.23456789123e-4)                 # (all digits, as a program gives them; 1e-4 made round numbers)
    rs, v = judge(st, [first, copy.deepcopy(first)])
    check(f"falsified {name} | another solver's numbers", v[0] == "single", v[0])


def together():
    c = CASES["static"]
    for way, f in (("no number", times(nan)), ("no movement", times(0))):
        for kind in ("static", "contact", "thermal_stress", "nonlinear", "piezo", "creep"):
            c = CASES[kind]
            ms = [c.make(e) for e in EPS[:2]]
            for m in ms:
                f(disp(m))
            v = judge(c.study, ms)[1]
            check(f"together {kind} | {way} from any solver", v[0] == "disagree", v[0])
    for kind in ("static", "contact", "nonlinear", "thermal_stress", "fatigue"):
        c = CASES[kind]
        ms = [c.make(e) for e in EPS[:2]]
        for m in ms:
            reac(m)[:] *= 0.5
        v = judge(c.study, ms)[1]
        check(f"together {kind} | the supports carry half the load", v[0] == "disagree", v[0])
    for kind in ("frequency", "buckling"):
        c = CASES[kind]
        ms = [c.make(e) for e in EPS[:2]]
        for m in ms:
            for q in ("freqs", "factors"):
                if getattr(m[""], q):
                    setattr(m[""], q, [nan] * 6)
        v = judge(c.study, ms)[1]
        check(f"together {kind} | no number from any solver", v[0] == "disagree", v[0])
    c = CASES["static"]
    a, b = c.make(0.0), c.make(1e-4)
    kink((5, 0, 10))(a)
    kink((5, 10, 10))(b)
    v = judge(c.study, [a, b])[1]
    check("falsified static | the same largest stress at another corner", v[0] == "disagree", v[0])


def corner():
    """A made-up sharp corner: the movement goes like the root of the distance to an edge, so its stress has no limit. The
    solvers' fields differ by 8 % in that part alone; then the same 8 % in a smooth stress."""
    c = CASES["static"]
    edge = np.hypot(x - 10, z - W)
    steep = -0.012 * np.sqrt(edge / W)
    here = np.exp(-(edge / 4) ** 2)                  # the difference stays at the corner: 0.2 % of it is left in the pin

    def pair(field, k, near_=1.0):
        ms = []
        for e, q in ((0.0, 1.0), (1e-4, 1 + k)):
            m = c.make(e)
            m[""].disp[:] = 0.02 * m[""].disp
            m[""].disp[:, 0] += (1 + (q - 1) * near_) * field
            m[""].disp[:, 2] += 1.0 * s                # a turn as a whole: large movement, no stress
            m[""].disp[:, 0] -= 1.0 * (z / L)
            ms.append(m)
        return judge(c.study, ms)
    rs, v = pair(steep, 0.08, here)
    text = " ".join(t for _w, t in vt.notes(c.study, v, rs)) if vt else ""
    check("corner sharp", v[0] == "partial" and "X 10" in text and "largest stress" in text, f"{v[0]}: {text[:200]}")
    rs, v = pair(0.006 * (s - 0.5) ** 2 * 4 * (x > -1), 0.08)
    check("corner smooth", v[0] == "disagree", v[0])
    rs, v = pair(steep, 0.0)
    text = " ".join(t for _w, t in vt.notes(c.study, v, rs)) if vt else ""
    check("corner warned", v[0] == "verified" and "neighbouring elements" in text, f"{v[0]}: {text[:200]}")


def words():
    if vt is None:
        check("words all", False, "the program says nothing about what stands behind its verdict")
        return
    c = CASES["static"]
    ms = [c.make(e) for e in EPS]
    disp(ms[1])[:, 1] *= 2
    rs, v = judge(c.study, ms)
    text = " ".join(t for _w, t in vt.notes(c.study, v, rs))
    check("words alone", "CalculiX stands alone" in text and "along Y" in text, text[:300])
    ms = [c.make(EPS[0]), c.make(EPS[1])]
    ms.append(copy.deepcopy(ms[1]))
    rs, v = judge(c.study, ms)
    text = " ".join(t for _w, t in vt.notes(c.study, v, rs))
    check("words copy", v[0] == "verified" and "FEniCSx" in text and "CalculiX" in text and "2 " in vt.banner(c.study, v, rs),
          f"{v[0]}: {vt.banner(c.study, v, rs)} {text[:200]}")
    for kind in sm.STUDY_TYPES:
        why = vt.TOL_WHY.get(kind, "")
        check(f"words reason {kind}", len(why) > 60, why or "no reason written for this study type's tolerance")
    for name, c in CASES.items():
        ms = [c.make(e) for e in EPS[:2]]
        rs, v = judge(c.study, ms)
        text = vt.shared(c.study)
        check(f"words shared {name}", "mesh" in text and "load" in text or "own mesh" in text, text)
        check(f"words compared {name}", bool(vt.done(c.study)) and (c.study.type not in vt.LEFT or bool(vt.left(c.study, v, rs))), vt.done(c.study))
        rs, v = judge(c.study, [c.make(EPS[0])])
        check(f"words one {name}", v[0] == "single" and vt.banner(c.study, v, rs).startswith("NOT CROSS-CHECKED"),
              f"{v[0]}: {vt.banner(c.study, v, rs)}")


def help_table():
    """Every study type a solver takes part in is named in its line of the Help table."""
    from solverstudio.core import solver_table
    check("words help table", hasattr(solver_table, "used_for"), "the table is written by hand")
    if hasattr(solver_table, "used_for"):
        for n in solvers.ADAPTERS:
            text = solver_table.used_for(n)
            for kind in sm.STUDY_TYPES:
                if n in solver_table.users(kind):
                    word = solver_table.WORD[kind]
                    check(f"words help table {n}", word in text, f"{kind} ({word}) is missing in: {text}")


mechanical()
over_time()
by_modes()
levels()
own_verdicts()
pick = [a for a in sys.argv[1:] if not a.startswith("-")]
for name_, case_ in CASES.items():
    if not pick or name_.split(" ")[0] in pick:
        run_case(name_, case_)
if not pick:
    check("falsified all types", {n.split(" ")[0] for n in CASES} == set(sm.STUDY_TYPES),
          f"without a made-up result: {sorted(set(sm.STUDY_TYPES) - {n.split(' ')[0] for n in CASES})}")
    together()
    corner()
    words()
    help_table()
print("; ".join(f"{k}: {b} of {a}" for k, (a, b) in COUNT.items()))
print("RESULT:", "PASS" if not BAD else f"FAIL ({len(BAD)})")
sys.exit(bool(BAD))
