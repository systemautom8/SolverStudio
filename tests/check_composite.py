"""Composite parts: what the program decides around the solve (2026-12-25). Small and fast; the numbers of the solvers are
checked in bench_laminate_ref.py, bench_laminate_exact.py and bench_laminate_curved.py.

V  Two solvers that disagree about the first failure are not "verified".
D  A direction (0, 0, 0) or a ply without a thickness is refused in plain words; no numbers that are not numbers.
N  4-node elements are refused for a composite in static and frequency studies (they lock in bending:
   bench_laminate_exact.py C4), and progressive ply damage, which has solvers of its own, keeps them.
E  Before the run the program knows how many elements a part cut into thin plies needs, and names an element size that
   fits. Reference: the meshes it then makes. Limit: a factor of 2 either way (the estimate has to tell one million
   elements from ten; the elements it counts are cut by the mesher, whose own numbers move by that much with the shape).
A  Adaptive refinement measures the error of a composite in the energy norm of its own stiffness: a uniform state has no
   error, and its energy is (stress : strain) x volume, whatever the fibres' direction. Limit 1e-6 of the energy: rounding.
M  The mesh convergence check follows the first failure too; without strengths it says that it followed the displacement
   only. Reference: a block pulled evenly along its fibres, ratio = Xt / stress on every mesh. Limit 0.1 %: the field is
   linear and lies in the elements. And where the elastic stress has no limit value (two plies that end in a rigid
   support) the check must not call the first failure settled: the ratio falls towards 0 as the elements shrink.
P  A design study offers no parameter that has no effect (E and Poisson's ratio of a material the composite replaces) and
   shows the first-failure ratio.
S  The sentences under a result: they follow the study that was solved, and tell a part that fails from one that holds.
W  On a cylinder, a sphere or a dome a positive angle winds like a right-hand screw, as the panel says, whichever way the
   axis is typed.
Q  The presets are the numbers of the tables they name (typed here once more from those tables; limit: half a unit of the last
   digit a preset keeps), and a unidirectional ply is the same in every direction across its fibres.
   Unidirectional carbon and E-glass: Performance Composites, Mechanical Properties of Carbon Fibre Composite Materials,
   columns "Std CF UD" and "E glass UD", http://www.performance-composites.com/carbonfibre/mechanicalproperties_2.asp
   Fabric: R. A. Naik, NASA CR-194930 (1994), table 2, plain weave, row FEM (Exx 63.78, Ezz 11.38, Gxz 4.97, Gxy 4.82 GPa, nu_xz
   .329, nu_xy .031), https://ntrs.nasa.gov/api/citations/19940029893/downloads/19940029893.pdf
   Sitka spruce: Wood Handbook FPL-GTR-282 (2021), table 5-1 (E_T, E_R, G_LR, G_LT, G_RT over E_L: .043 .078 .064 .061 .003), table
   5-2 (nu_LR .372, nu_LT .467, nu_RT .435), table 5-3a (bending modulus 10,800 MPa; E_L is 10 % more, p. 5-2)
   https://research.fs.usda.gov/download/treesearch/62244.pdf

    .venv/Scripts/python.exe tests/check_composite.py [letters]      (none = all)
Limits set on 2026-12-25 04:55, before the first run."""
import os
import sys
import types

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules import sweep  # noqa: E402
from solverstudio.modules.structural import adapt, composite_failure as cf, convergence, laminate, model, ortho, solvers  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "check_composite")
STEEL = dict(name="Steel", E=200.0, nu=0.3, density=7850.0, yield_=250.0)
AS4 = dict(E1=126.0, E2=11.0, E3=11.0, nu12=0.28, nu13=0.28, nu23=0.4, G12=6.6, G13=6.6, G23=11.0 / 2.8, density=1600.0,
           dir1=[1, 0, 0], dir2=[0, 1, 0])
AS4_S = dict(Xt=1950.0, Xc=1480.0, Yt=48.0, Yc=200.0, S12=79.0, criterion="tsai_wu")
FAILED = []


def check(tag, ok, text):
    print(f"{tag:4s} {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        FAILED.append(tag)


def study(o, **kw):
    return model.StructStudy(name="t", material=dict(STEEL), ortho=dict(o), **dict(dict(type="static"), **kw))


def box(x, y, z):
    return {"kind": "box", "path": "", "dims": {"x": x, "y": y, "z": z}, "scale_to_mm": 1.0}


def said(fn):
    """The plain message a function refuses with, or what it returned instead."""
    try:
        return "", fn()
    except ValueError as e:
        return str(e), None


def V():
    st = study(dict(AS4, **AS4_S))
    nodes, u = np.zeros((3, 3)), np.array([[0, 0, 0], [1e-3, 0, 0], [2e-3, 0, 0]])

    def two(a, b):
        return [model.StructResult(solver=n, nodes=nodes, disp=u.copy(), reaction=np.array([5.0, 0, 0]),
                                   fidx=np.array([0.1, 0.2, f])) for n, f in (("A", a), ("B", b))]
    s1, s2 = solvers.verdict(st, two(0.500, 0.550))[0], solvers.verdict(st, two(0.500, 0.505))[0]
    check("V1", s1 == "disagree", f"same displacement, first failure at 2.00 and 1.82 times the load: {s1}")
    check("V2", s2 == "verified", f"same displacement, first failure at 2.00 and 1.98 times the load: {s2}")


def D():
    for name, o in (("fibre direction", dict(AS4, dir1=[0, 0, 0])), ("direction 2", dict(AS4, dir2=[0, 0, 0]))):
        why, C = said(lambda o=o: ortho.C_tensor(o))
        bad = C is not None and not np.isfinite(C).all()
        check("D1", "no direction" in why, f"{name} (0, 0, 0): " + (f"\"{why}\"" if why else "a stiffness that is not a number"
                                                                   if bad else "accepted"))
    o = dict(AS4, layup=[[0.5, 0], [0.0, 90]])
    f = getattr(laminate, "issues", None)
    text = f(study(o), None, 0.0) if f else ["(nothing checks it before the run)"]
    check("D2", len(text) == 1 and "thickness" in text[0], f"a ply without a thickness, before the run: {text}")


def N():
    lay = dict(AS4, layup=[[0.5, 0], [0.5, 90]])
    for name, o in (("one fibre direction", AS4), ("layup", lay)):
        for kind in ("static", "frequency"):
            ten = solvers.available_for(study(o, type=kind))
            four = solvers.available_for(study(o, type=kind, quadratic=False))
            check("N1", len(ten) >= 2 and not four, f"{name}, {kind}: 10-node elements {len(ten)} solvers, 4-node elements "
                  f"{four or 'refused'}")
    iso = solvers.available_for(model.StructStudy(name="t", type="static", material=dict(STEEL), quadratic=False))
    check("N2", len(iso) >= 2, f"a steel part keeps its 4-node elements: {len(iso)} solvers")


def E():
    guess = getattr(laminate, "estimate_tets", lambda o, t, s: mesher.estimate_tets(t, s))      # (what the old code used)
    for x, y, t, n, size in ((20.0, 20.0, 0.125, 16, 1.0), (20.0, 20.0, 0.5, 4, 1.0), (20.0, 20.0, 2.0, 2, 2.0)):
        o = dict(AS4, layup=[[t, 90 * (i % 2)] for i in range(n)])
        geo = box(x, y, n * t)
        tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "tess"))
        m = mesher.run_mesher(laminate.geometry_with_layup(geo, o, tess.nodes), "mesh2", size, 0.4, os.path.join(OUT, "mesh"))
        g = guess(o, tess, size)
        check("E1", 0.5 <= g / len(m.tets) <= 2.0, f"{x:g} x {y:g} mm, {n} plies of {t:g} mm, elements {size:g} mm: expected "
              f"{g:,.0f}, made {len(m.tets):,} (factor {g / len(m.tets):.2f})")
    # the plate the automatic size used to ask far too much for
    o, geo = dict(AS4, layup=[[0.125, 90 * (i % 2)] for i in range(16)]), box(100.0, 100.0, 2.0)
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "tess"))
    f = getattr(laminate, "issues", None)
    text = " ".join(f(study(o), tess, 0.25)) if f else "(nothing says it before the run)"
    fit = [float(w) for a, w in zip(text.split(), text.split()[1:]) if a == "Use" and w.replace(".", "").isdigit()]
    check("E2", bool(fit) and not f(study(o), tess, fit[0]), f"100 x 100 x 2 mm, 16 plies, elements 0.25 mm: {text}")


def A():
    X = np.array([[0, 0, 0], [3, 0, 0.2], [0.3, 2.5, 0], [0.1, 0.4, 2.0]], float)
    X = np.vstack([X] + [(X[a] + X[b]) / 2 for a, b in ((0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3))])
    from solverstudio.modules.structural.stress import _EDGES                 # (the program's order of the mid nodes)
    X[4:] = [(X[a] + X[b]) / 2 for a, b in _EDGES]
    T = np.arange(10)[None]
    rng = np.random.default_rng(1)
    worst = 0.0
    for o in (dict(AS4), dict(AS4, dir1=[1, 2, 3], dir2=[2, 0, -1]), dict(AS4, dir1=[0, 1, 1], dir2=[1, 0, 0])):
        G = rng.normal(size=(3, 3)) * 1e-3
        eps = (G + G.T) / 2
        C = ortho.C_tensor(o)
        eta2, u2, vol, _h = adapt.element_errors(X, T, X @ G.T, STEEL["E"] * 1e3, 0.3, C)
        want = float(np.einsum("ij,ijkl,kl", eps, C, eps)) * float(vol[0])
        worst = max(worst, abs(u2[0] / want - 1), abs(eta2[0]) / want)
    check("A1", worst < 1e-6, f"adaptive refinement, uniform states in turned fibres: energy off by up to {worst * 100:.2g} %")


def block(*size):
    """Geometry of a box and its faces {"x0": id, "x1": id, ...} (0 = the low side)."""
    geo = box(*size)
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "tess"))
    lo, hi, face = tess.nodes.min(0), tess.nodes.max(0), {}
    for q in tess.faces:
        N = tess.nodes[tess.face_nodes([q])]
        for a, name in enumerate("xyz"):
            for v, side in ((lo[a], "0"), (hi[a], "1")):
                if np.abs(N[:, a] - v).max() < 1e-6:
                    face[name + side] = int(q)
    return geo, face


def M():
    p = 100.0
    geo, face = block(6.0, 4.0, 3.0)
    fix = [model.Fixture("fix_x", [face["x0"]]), model.Fixture("fix_y", [face["y0"]]), model.Fixture("fix_z", [face["z0"]])]
    pull = [model.Load("force", [face["x1"]], p * 12.0, [1.0, 0.0, 0.0])]
    solver = next(s for s in solvers.available("static") if "scikit" in s)
    for strong in (True, False):
        st = study(dict(AS4, **(AS4_S if strong else {})), fixtures=fix, loads=pull)
        res = convergence.check(st, geo, os.path.join(OUT, f"conv{strong:d}"), 3.0, solver=solver, levels=3, ratio=1.4)
        row = next((v for k, v, _r in res["rows"] if "strength ratio" in k), None)
        text = convergence.summary(res)[1]
        if strong:
            check("M1", row is not None and max(abs(v * p / AS4_S["Xt"] - 1) for v in row) < 1e-3, "mesh convergence check, "
                  f"exact first failure at {AS4_S['Xt'] / p:g} times the load: followed {row and [round(v, 4) for v in row]}")
        else:
            check("M2", row is None and "Only the displacement" in text, f"without strengths it says: {text}")
    geo, face = block(8.0, 4.0, 1.0)
    st = study(dict(AS4, **AS4_S, layup=[[0.5, 0], [0.5, 90]]), fixtures=[model.Fixture("fixed", [face["x0"]])],
               loads=[model.Load("force", [face["x1"]], p * 4.0, [1.0, 0.0, 0.0])])
    res = convergence.check(st, geo, os.path.join(OUT, "conv_edge"), 1.2, solver=solver, levels=3, ratio=1.5)
    row = next((v for k, v, _r in res["rows"] if "strength ratio" in k), None)
    status, text = convergence.summary(res)
    check("M3", row is not None and status != "converged" and "strength ratio" in text, "two plies in a rigid support, first "
          f"failure on three meshes {row and [round(v, 3) for v in row]}: {text}")


def P():
    st = study(dict(AS4, **AS4_S), loads=[model.Load("force", [1], 100.0, [1.0, 0.0, 0.0])])
    keys = [k for k, _l, _v in sweep.parameters(st, box(1, 1, 1))]
    check("P1", not any(k.startswith("material:") for k in keys), f"design study of a composite with its own density offers {keys}")
    st2 = study({k: v for k, v in dict(AS4, **AS4_S).items() if k != "density"}, loads=st.loads)
    keys = [k for k, _l, _v in sweep.parameters(st2, box(1, 1, 1))]
    check("P2", [k for k in keys if k.startswith("material:")] == ["material:density"],
          f"without one the study material's density counts, and only that: {keys}")
    names = sweep.output_names(st)
    check("P3", any("strength ratio" in n for n in names), f"its results: {names}")


def S():
    under = getattr(cf, "under_results", lambda *_: ("(none)", ["(nothing under the result)"]))
    lay = [[0.5, 0], [0.5, 90]]
    r = lambda f: [types.SimpleNamespace(solver="A", fidx=np.array([0.1, f]))]
    for tag, o, f, box_, word in (("S1", dict(AS4, **AS4_S), 0.4, "good", "2.5 times these loads"),
                                  ("S2", dict(AS4, **AS4_S), 1.25, "bad", "fails before the full load"),
                                  ("S3", dict(AS4, **AS4_S, layup=lay), 0.4, "good", "delamination"),
                                  ("S4", AS4, 0.4, "open", "does not say whether the part holds"),
                                  ("S5", dict(AS4, **AS4_S, layup=lay, layup_kind="torisphere"), 0.4, "good", "can buckle")):
        col, text = under(study(o), r(f))
        check(tag, col == box_ and word in " ".join(text), f"index {f}: {col}: {' '.join(text)}")


def W():
    X = np.array([[7.0, 0.0, 1.0], [0.0, -7.0, 1.0], [5.0, 5.0, 1.0]])
    for kind, more in (("cylinder", {}), ("sphere", {}), ("ellipsoid", {"dome": {"a": 7.0, "b": 3.5}})):
        axes_ = []
        for pole in (1.0, -1.0) if kind != "ellipsoid" else (1.0,):        # (a dome's pole points to its crown)
            o = dict(AS4, layup=[[1.0, 30.0]], layup_kind=kind, axis_point=[0, 0, 0], axis_dir=[0, 0, pole], **more)
            axes_.append(laminate.cyl_material_axes(o, X, 30.0))
        f = axes_[0][:, 0]                                                 # the fibre direction at each point
        hoop = np.cross([0.0, 0.0, 1.0], X)
        turn = np.einsum("ij,ij->i", f, hoop) * f[:, 2]                    # > 0: it climbs along the axis as it turns with it
        same = np.abs(np.abs(np.einsum("ij,ij->i", axes_[0][:, 0], axes_[-1][:, 0])) - 1).max()
        check("W1", (turn > 0).all() and same < 1e-12, f"{kind}: +30 degrees winds like a "
              f"{'right' if (turn > 0).all() else 'LEFT'}-hand screw" + ("" if kind == "ellipsoid" else ", whichever way the axis "
              "is typed" if same < 1e-12 else ", but the other way when the axis is typed in reverse"))


def Q():
    ud = dict(E1=135.0, E2=10.0, G12=5.0, nu12=0.30, density=1600.0)
    glass = dict(E1=40.0, E2=8.0, G12=4.0, nu12=0.25, density=1900.0)
    weave = dict(E1=63.78, E2=63.78, E3=11.38, G12=4.82, G13=4.97, G23=4.97, nu12=0.031, nu13=0.329, nu23=0.329)
    EL = 1.1 * 10.8
    wood = dict(E1=EL, E2=0.078 * EL, E3=0.043 * EL, G12=0.064 * EL, G13=0.061 * EL, G23=0.003 * EL, nu12=0.372, nu13=0.467, nu23=0.435)
    for word, table in (("CFRP UD", ud), ("GFRP UD", glass), ("weave", weave), ("Wood", wood)):
        name = next((n for n in ortho.PRESETS if word in n), None)
        if name is None:
            check("Q1", False, f"no preset '{word}' (it was called something else)")
            continue
        o = ortho.PRESETS[name]
        off = [k for k, v in table.items() if abs(o.get(k, 0) - v) > 0.5 * 10.0 ** (np.floor(np.log10(v)) - 2) + 1e-12]
        check("Q1", not off, f"{name}: " + (", ".join(f"{k} {o.get(k)} (table {table[k]:.4g})" for k in off) or f"the {len(table)} "
              "numbers of its table"))
        if "UD" in word:
            iso = o["E3"] == o["E2"] and o["G13"] == o["G12"] and o["nu13"] == o["nu12"]
            check("Q2", iso and abs(o["G23"] / (o["E2"] / 2 / (1 + o["nu23"])) - 1) < 5e-3, f"{name}: the same in every direction "
                  f"across its fibres (G23 {o['G23']}, E2 / (2 (1 + nu23)) = {o['E2'] / 2 / (1 + o['nu23']):.3f})")


ALL = dict(V=V, D=D, N=N, E=E, A=A, M=M, P=P, S=S, W=W, Q=Q)

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for k in [a for a in sys.argv[1:] if a in ALL] or list(ALL):
        try:
            ALL[k]()
        except Exception as e:                                    # (one group that cannot run is one failure, not the end)
            import traceback
            traceback.print_exc()
            check(k, False, f"stopped: {type(e).__name__}: {e}")
    print("SOME FAIL: " + " ".join(sorted(set(FAILED))) if FAILED else "ALL PASS")
    sys.exit(1 if FAILED else 0)
