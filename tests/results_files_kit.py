"""The light test bench of check_report_numbers.py: a small hand-made mesh, made-up results for every study type with its
own window, and the study window itself without the mesher and without a solver. Every number a test finds in a report, a
table or a file therefore has one known origin.

The box is 10 x 10 x 40 mm, 2 x 2 x 8 cells of six 10-node tetrahedra (425 nodes), faces 1 x-, 2 x+, 3 y-, 4 y+, 5 z-,
6 z+; with `split` it is two bodies joined at that height (face 7, the joint)."""
import copy
import itertools
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.environ.setdefault("SOLVERSTUDIO_SETTINGS", "SolverStudioTest")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

SOLVERS = ("scikit-fem", "CalculiX")
SIZE, CELLS = (10.0, 10.0, 40.0), (2, 2, 8)


def box_mesh(path, size=SIZE, n=CELLS, split=None, names=("Part",)):
    """Write the box as a mesh file and read it back as the program does."""
    from solverstudio.core import mesher
    a, b, c = size
    nx, ny, nz = n
    X = np.linspace(-a / 2, a / 2, 2 * nx + 1)
    Y = np.linspace(-b / 2, b / 2, 2 * ny + 1)
    Z = np.linspace(0.0, c, 2 * nz + 1)
    NX, NY = len(X), len(Y)
    P = np.array([(x, y, z) for z in Z for y in Y for x in X])

    def idx(i):
        return int(i[0] + NX * (i[1] + NY * i[2]))
    tets, body = [], []
    ax = np.eye(3, dtype=int) * 2
    for i, j, k in itertools.product(range(nx), range(ny), range(nz)):
        o = np.array([2 * i, 2 * j, 2 * k])
        for p in itertools.permutations(range(3)):
            v = [o, o + ax[p[0]], o + ax[p[0]] + ax[p[1]], o + 2]
            if np.linalg.det(np.array([v[1] - v[0], v[2] - v[0], v[3] - v[0]], float)) < 0:
                v[1], v[2] = v[2], v[1]
            tets.append([idx(q) for q in v] + [idx((v[s] + v[t]) // 2) for s, t in mesher.TET10_EDGES])
            body.append(1 if split is None or Z[2 * k + 1] < split else 2)
    tets, body = np.array(tets, np.int64), np.array(body, np.int64)
    owner = {}
    for e, t in enumerate(tets):
        for q in ((0, 1, 2), (0, 1, 3), (1, 2, 3), (0, 2, 3)):
            owner.setdefault(tuple(sorted(int(t[m]) for m in q)), []).append(e)
    tris, face, fbody = [], [], {}
    for tri, el in owner.items():
        Q = P[list(tri)]
        if len(el) == 1:
            f = next(1 + 2 * d + s for d in range(3) for s, w in enumerate(((X[0], X[-1]), (Y[0], Y[-1]), (Z[0], Z[-1]))[d])
                     if np.all(np.abs(Q[:, d] - w) < 1e-9))
        elif body[el[0]] != body[el[1]]:
            f = 7
        else:
            continue
        tris.append(tri)
        face.append(f)
        fbody.setdefault(f, int(min(body[e] for e in el)))
    if split is not None:                               # the upper body's sides are faces of their own (11 .. 14, 16)
        for m, tri in enumerate(tris):
            if face[m] != 7 and P[list(tri)][:, 2].mean() > split:
                face[m] += 10
                fbody[face[m]] = 2
        fbody.pop(6, None)
    nb = 1 if split is None else 2
    np.savez(path, nodes=P, tets=tets, tet_body=body, tris=np.array(tris, np.int64), tri_face=np.array(face, np.int64),
             interfaces=np.array([[7, 1, 2]] if split is not None else np.zeros((0, 3)), np.int64).reshape(-1, 3),
             face_body=np.array(sorted(fbody.items()), np.int64), bodies=np.arange(1, nb + 1),
             body_names=np.array(names if len(names) == nb else [f"Part {i + 1}" for i in range(nb)]))
    return mesher.MeshData(path)


def steel(**k):
    """A material whose every number is used by no other input of these tests."""
    from solverstudio.core import materials
    m = materials.get(materials.DEFAULT).to_dict()
    m.update(name="Test steel 1.0037", E=207.31, nu=0.2875, density=7853.7, yield_mpa=351.9, uts_mpa=468.3)
    m.update(k)
    return m


# ------------------------------------------------------------------------------------------------ made-up results
def bend(P, mat, stress=100.0, axial=0.0):
    """Pure bending plus tension, exactly in the 10-node element's space: sigma_zz = stress x / 5 + axial (MPa)."""
    E, nu = mat["E"] * 1000.0, mat["nu"]
    k, e0 = stress / 5.0 / E, axial / E
    x, y, z = P.T
    return np.column_stack([-k / 2 * (z ** 2 + nu * (x ** 2 - y ** 2)) - nu * e0 * x, -k * nu * x * y - nu * e0 * y,
                            k * x * z + e0 * z])


def modes(P, n):
    out = []
    for i in range(n):
        s = np.sin((i + 0.5) * np.pi * P[:, 2] / P[:, 2].max())
        v = np.column_stack([s, 0.3 * s, 0.01 * s * P[:, 0]])
        out.append(v / np.abs(v).max())
    return out


def results(st, mesh, scale=0.0004):
    """Two solvers' results for the study (0.04 % apart, so that every column has its own numbers)."""
    from solverstudio.modules.structural import model as sm
    from solverstudio.modules.structural.stress import study_stress
    P, out = mesh.nodes, []
    N, t = len(P), st.type
    z = P[:, 2] / P[:, 2].max()
    for k, name in enumerate(SOLVERS):
        f = 1.0 + scale * k
        r = sm.StructResult(name, P.copy(), seconds=1.25 + k)
        u = bend(P, st.material) * f
        R = np.array([12.5, -7.25, -1234.5]) * f
        if t in ("static", "contact", "fatigue", "thermal_stress", "piezo", "nonlinear", "creep", "composite_damage"):
            r.disp = u
        if t in ("static", "contact", "nonlinear"):
            r.reaction = R
            r.load_scale = 1234.5
        if t == "frequency":
            r.freqs, r.modes = [f * v for v in (101.25, 202.5, 404.75)][:st.n_modes], modes(P, min(st.n_modes, 3))
        if t == "acoustic":
            r.freqs = [f * v for v in (171.5, 343.25, 514.5)]
            r.modes = [np.column_stack([np.cos((i + 1) * np.pi * z), 0 * z, 0 * z]) for i in range(3)]
        if t == "em_cavity":
            r.freqs = [f * v for v in (1.2345e10, 1.5e10, 1.75e10)]
            r.modes = modes(P, 3)
        if t == "buckling":
            r.factors, r.modes = [f * v for v in (2.345, 5.678, 9.875)], modes(P, 3)
        if t == "dynamic":
            tt = np.linspace(0.0, st.t_end, 7)
            amp = np.array([0.0, 0.4, 1.1, 1.7, 1.3, 0.6, 0.2])
            r.times, r.frames = [float(v) for v in tt], amp[:, None, None] * u
            hs = np.linspace(0.0, st.t_end, st.n_steps + 1)
            r.hist_t = [float(v) for v in hs]
            r.hist_u = np.interp(hs, tt, amp)[:, None] * u[sm.dyn_probe_node(st, mesh)]
            r.disp = r.frames[-1]
        if t == "thermal":
            r.temp, r.heat = (21.5 + 78.25 * z) * f, 63.125 * f
            if st.transient:
                tt = np.linspace(0.0, st.t_end, 5)
                r.times = [float(v) for v in tt]
                r.frames = np.array([st.t_init + (r.temp - st.t_init) * s for s in (0.0, 0.3, 0.6, 0.8, 1.0)])
                r.temp = r.frames[-1]
                if st.phase_change:
                    r.liquid_frames = np.array([np.clip(z * s, 0, 1) for s in (0.0, 0.2, 0.4, 0.6, 0.9)]) * f
                    r.liquid = r.liquid_frames[-1]
        if t == "electric":
            r.temp, r.heat = 12.5 * z * f, 3.4567 * f
        if t == "thermal_stress":
            r.temp = np.full(N, st.t_uniform) if not any(q.kind in sm.THERMAL_LOADS for q in st.loads) else (30 + 60 * z) * f
            r.reaction = R
        if t == "piezo":
            r.temp, r.charges = 100.0 * z * f, [f * 4.25e-9, -f * 4.25e-9]
        if t == "nonlinear":
            r.vm = (250.0 + 12.5 * P[:, 0]) * f
            r.peeq = np.maximum(P[:, 0], 0) * 1e-3 * f
        if t == "creep":
            r.times = [0.0, 0.25 * st.creep_hours, 0.5 * st.creep_hours, st.creep_hours]
            r.frames = np.array([1.0, 1.4, 1.7, 2.1])[:, None, None] * u
            r.disp = r.frames[-1]
            r.vm, r.vm0 = (40.0 + 2.5 * P[:, 0]) * f, (45.0 + 5.0 * P[:, 0]) * f
            r.ceeq = (3e-4 + 2e-5 * P[:, 0]) * f
        if t == "acoustic_harm":
            fr = np.linspace(st.f_start, st.f_end, st.n_freq)
            r.freqs = [float(v) for v in fr]
            r.modes = [np.column_stack([np.cos(2 * z), np.sin(2 * z), (i + 1.5) * np.cos(2 * z) * f]) for i in range(st.n_freq)]
            r.pprobe = [float((i + 1.5) * 0.625 * f) for i in range(st.n_freq)]
        if t == "harmonic":
            from solverstudio.modules.structural import harmonic as hm
            fr = np.linspace(st.f_start, st.f_end, st.n_freq)
            p = sm.dyn_probe_node(st, mesh)
            U = u * np.exp(0.3j)
            gain = np.linspace(0.2, 0.9, st.n_freq)
            r.harm = dict(h_f=fr, h_u=gain[:, None] * U[p], h_field=U, h_probe=np.array([p]),
                          h_peak=np.array([437.5 * f, float(hm.amplitude(U[p][None])[0])]), h_modes=np.array([437.5, 880.0]) * f)
            if st.harm_psd:
                r.harm.update(psd_f=fr, psd_u=gain * 1e-6 * f, psd_rms=np.array([0.0123 * f]), psd_peak=np.array([437.5, 3.21e-5 * f]))
            hm.finish(st, mesh, r)
        if t == "shock":
            r.freqs = [55.5 * f, 155.5 * f]
            r.disp, r.reaction = np.abs(u), np.abs(R)
            r.vm = study_stress(st, mesh, u)[0]
            nd = 3 if st.rs_three else 1
            r.shock = dict(rs_f=np.array(r.freqs), rs_gam=np.array([[1.1, 1.2, 0.3], [0.4, 0.5, 0.6]]) * f,
                           rs_meff=np.array([[1.1, 1.2, 0.3], [0.4, 0.5, 0.6]]) ** 2 * f, rs_mtot=np.array([3.0]),
                           rs_react=np.ones((2, 3)), rs_sa=np.array([9000.0, 7000.0]), rs_q=np.ones((nd, 2)),
                           rs_frac=np.array([0.725, 0.65, 0.15][:nd]) * f, rs_msolver=np.array([3.0]), rs_mm=np.zeros(0),
                           rs_zpa=np.array([4000.0]), rs_out=np.zeros(0))
        if k and r.modes is not None:
            # two solvers never return the same shape to the last digit (one that does is taken for a copy, and rightly)
            r.modes = [np.asarray(m) * (1.0 + 1e-6 * z[:, None]) for m in r.modes]
        out.append(r)
    if t == "fatigue":
        from solverstudio.modules.structural import fatigue
        fatigue.fill_stress(st, mesh, out)
    return out


# ------------------------------------------------------------------------------------------------ the study window
class Bench:
    """The study window with a hand-made mesh in the place of the mesher's, and results put in as a run's end does."""

    def __init__(self, out):
        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QApplication, QMessageBox
        self.out, self.msgs, self.n = out, [], 0
        os.makedirs(out, exist_ok=True)
        QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
        self.app = QApplication.instance() or QApplication(sys.argv[:1])
        for fn in ("information", "warning", "critical"):
            setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (
                self.msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])), QMessageBox.Ok)[1]))
        from solverstudio.gui import structural_ws as sw
        self.sw = sw
        sw.StructuralWorkspace._load_geo = lambda ws: None          # (no mesher: the bench hands the mesh over)
        self.one = box_mesh(os.path.join(out, "one.npz"))
        self.two = box_mesh(os.path.join(out, "two.npz"), split=20.0, names=("Lower", "Upper"))

    def window(self, study, mesh=None, geometry=None, folder=None):
        mesh = mesh or self.one
        self.n += 1
        geo = geometry or {"kind": "box", "path": "", "dims": {"x": SIZE[0], "y": SIZE[1], "z": SIZE[2]}, "scale_to_mm": 1.0}
        ws = self.sw.StructuralWorkspace(study, geo, folder or os.path.join(self.out, "work", f"w{self.n}"))
        ws.resize(1200, 760)
        ws._quiet = True                                            # (nothing is shown by itself)
        ws._tess_done(mesh, "")
        ws._quiet = False
        return ws

    def solved(self, study, res=None, mesh=None, geometry=None, ws=None, side=None, folder=None):
        """The study's window as it stands after a run that gave `res` (made up when None)."""
        from solverstudio.modules.structural import model as sm
        mesh = mesh or self.one
        ws = ws or self.window(study, mesh, geometry, folder)
        st, _g = sm.effective_study(copy.deepcopy(ws.study), copy.deepcopy(ws.geometry))
        ws._st_run = st
        res = res if res is not None else results(st, mesh)
        ws.run_status = "done"
        ws._run_done((mesh, res, side or {}), "")
        self.app.processEvents()
        return ws

    def close(self, ws):
        ws.close_results()
        ws.viewer.close()
        ws.deleteLater()
        self.app.processEvents()


# ------------------------------------------------------------------------------------------------ reading a report
def cells(page):
    """Every table row of a page as a list of plain texts."""
    import html
    import re
    out = []
    for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", page, re.S):
        out.append([" ".join(html.unescape(re.sub(r"<[^>]+>", " ", c)).split())
                    for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, re.S)])
    return out


def words(page):
    import html
    import re
    return " ".join(html.unescape(re.sub(r"<[^>]+>", " ", page)).split())


def rounds_to(text, value):
    """The printed number is the value rounded to the digits printed: off by at most half a unit of its last digit."""
    import re
    m = re.fullmatch(r"([+-]?\d+(?:\.(\d*))?)(?:[eE]([+-]?\d+))?", text.strip())
    if not m or value is None:
        return False
    unit = 10.0 ** (int(m.group(3) or 0) - len(m.group(2) or ""))
    if "." not in m.group(1) and not m.group(3):                    # 1.2e5 is printed 120000 by some: whole numbers
        unit = 1.0
    return abs(float(text) - float(value)) <= 0.5 * unit * (1 + 1e-9) + 1e-12 * abs(value)
