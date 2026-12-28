"""Regression checks of the structural defects found by the code review of 2026-12-24 (S1-S12). The program's own
functions on small inputs, plus a few small solver runs (S1 FEniCSx on a split interface, S2 FEniCSx dynamics with a
material per body, S4 loads on a tube's curved faces: a coarse mesh for the loads, a fine one for the displacements, S5
a heated block whose only held face is a sink, S3 nonlinear reactions with Kratos' ramped gravity, S11 a pre-stressed
frequency under a pressure field), a few minutes in all. Usage:
python tests/check_review_1224_struct.py [--quick]   (--quick: no solver runs)."""
import json
import math
import os
import shlex
import shutil
import sys
import tempfile
import types

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
BAD = []


def check(tag, ok, text):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)


def load_job_private_keys(tmp):
    """S2: a job rewritten with the wrappers' private keys loads (it raised TypeError)."""
    from dataclasses import asdict
    from solverstudio.modules.structural import model
    from solverstudio.modules.structural.common import load_job
    st = model.StructStudy(name="dyn", type="dynamic", body_materials={"2": {"E": 70.0}},
                           fixtures=[model.Fixture("fixed", [1])], loads=[model.Load("force", [2], 10.0, [0, 0, 1])])
    d = asdict(st)
    d.update(_dyn_t=[0.0, 1.0], _dyn_g=[1.0, 1.0], _probe=3, _cellmat="x.npy", _C=[0.0] * 81, _sy=250.0)
    path = os.path.join(tmp, "job_dy.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump({"study": d, "mesh": os.path.join(tmp, "none.npz"), "out": "o.npz"}, fh)
    import solverstudio.core.mesher as mesher
    old = mesher.MeshData
    try:
        mesher.MeshData = lambda p: p                     # (no mesh file needed for this check)
        st2, _m, _o = load_job(path)
        ok = (st2.type == "dynamic" and st2.body_materials == {"2": {"E": 70.0}} and len(st2.loads) == 1
              and not hasattr(st2, "_dyn_t"))
        check("S2", ok, "a job with _dyn_t, _probe, _cellmat, _C, _sy loads; the study's fields are kept")
    except TypeError as e:
        check("S2", False, f"TypeError: {e}")
    finally:
        mesher.MeshData = old


def throughput():
    """S5: heat / current through held faces when every held face is a sink."""
    from solverstudio.modules.structural.common import throughput as tp
    from solverstudio.modules.structural import fenicsx_wsl
    cases = (([-10.0], 10.0), ([10.0], 10.0), ([20.0, -20.0], 20.0), ([-4.0, -6.0], 10.0), ([3.0, -1.0, -2.0], 3.0),
             ([4.0, -6.0], 4.0), ([1e-14, -10.0], 10.0), ([], 0.0))
    ok = all(abs(tp(f) - v) < 1e-12 and abs(fenicsx_wsl._throughput(f) - v) < 1e-12 for f, v in cases)
    check("S5", ok, "10 W in, the held face a sink: 10 W (was 0); hot / cold faces 20 / -20: 20; a flux between them "
                    "(+4 / -6, bench_elmer E10): 4 entering; round-off entering ignored; FEniCSx twin the same")


def spectrum_points():
    """S7: Sa at a frequency exactly on an inner table point."""
    from solverstudio.modules.structural.spectrum import sa_value
    tab = [[1.0, 0.5], [10.0, 2.0], [100.0, 2.0], [1000.0, 0.3]]
    got = sa_value(tab, [10.0, 100.0, 1.0, 1000.0, 31.6, 5000.0, 0.1])
    ok = np.allclose(got[:4], [2.0, 2.0, 0.5, 0.3]) and abs(got[4] - 2.0) < 1e-12 and got[5] == 0.3 and got[6] == 0.5
    check("S7", ok, f"Sa on the table points 10 / 100 Hz = {got[0]:g} / {got[1]:g} (2 / 2); ends held")


def curved_faces(tmp):
    """S4: integrals over 6-node (curved) triangles; MeshData.face_area_curved."""
    from solverstudio.core.mesher import tri6_integrals, MeshData
    from solverstudio.modules.structural.run_elmer import M6
    P = np.array([[0, 0, 0], [2, 0, 0], [0, 1, 0], [1, 0, 0], [1, 0.5, 0], [0, 0.5, 0]], float)
    t = np.array([[0, 1, 2, 3, 4, 5]])
    W = tri6_integrals(P, t)
    Tn = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    ok = np.allclose(W, [[0, 0, 0, 1 / 3, 1 / 3, 1 / 3]]) and \
        np.allclose(tri6_integrals(P, t, values=Tn), 1.0 * (M6 @ Tn)) and \
        np.allclose(tri6_integrals(P, t, normal=True).sum(axis=1), [[0, 0, 1.0]])
    W3 = tri6_integrals(P, t[:, :3])
    ok &= np.allclose(W3, 1 / 3)
    check("S4a", ok, "flat 6-node triangle: corners 0, mid-side nodes a third, int N_i T = a M6 T, area vector; "
                     "3-node: a third each")
    # a quarter cylinder r = 10, length 10, as 6-node triangles with the mid-side nodes on the arc
    r, n = 10.0, 3                                   # 3 elements over 90 deg = 12 per circle
    ang = np.linspace(0, np.pi / 2, 2 * n + 1)
    zz = np.array([0.0, 5.0, 10.0])
    grid = np.array([[r * math.cos(a), r * math.sin(a), z] for z in zz for a in ang])
    idx = lambda i, j: j * len(ang) + i            # noqa: E731
    tris = []
    for i in range(0, 2 * n, 2):
        a0, a1, a2 = idx(i, 0), idx(i + 2, 0), idx(i + 2, 2)
        b0, b2 = idx(i, 2), idx(i, 0)
        tris.append([a0, a1, a2, idx(i + 1, 0), idx(i + 2, 1), idx(i + 1, 1)])
        tris.append([b2, a2, b0, idx(i + 1, 1), idx(i + 1, 2), idx(i, 1)])
    tris = np.array(tris)
    curved = float(tri6_integrals(grid, tris).sum())
    t3 = tris[:, :3]
    flat = float(0.5 * np.linalg.norm(np.cross(grid[t3[:, 1]] - grid[t3[:, 0]], grid[t3[:, 2]] - grid[t3[:, 0]]),
                                      axis=1).sum())
    exact = 0.25 * 2 * math.pi * r * 10.0
    check("S4b", abs(curved / exact - 1) < 2e-4 and flat / exact < 0.99,
          f"quarter cylinder, 12 elements per circle: curved {curved:.4f}, flat {flat:.4f}, exact {exact:.4f} mm^2 "
          f"(flat {100 * (flat / exact - 1):+.2f} %, curved {100 * (curved / exact - 1):+.4f} %)")
    # MeshData.face_area_curved: one 10-node tetrahedron with a bulging face
    X = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.5, -0.1, 0], [0.5, 0.5, 0], [0, 0.5, 0],
                  [0, 0, 0.5], [0.5, 0, 0.5], [0, 0.5, 0.5]], float)
    tet = np.arange(10)[None, :]
    path = os.path.join(tmp, "one.npz")
    np.savez(path, nodes=X, tets=tet, tet_body=np.array([1]), tris=np.array([[0, 2, 1]]), tri_face=np.array([7]),
             face_body=np.array([[7, 1]]), bodies=np.array([1]), body_names=np.array(["b"]))
    m = MeshData(path)
    want = float(tri6_integrals(X, np.array([[0, 2, 1, 6, 5, 4]])).sum())
    check("S4c", abs(m.face_area_curved([7]) - want) < 1e-12 and m.face_area_curved([7]) > m.face_area([7]),
          f"MeshData.face_area_curved {m.face_area_curved([7]):.6f} (flat {m.face_area([7]):.6f}) - mid-side nodes "
          f"found from the tetrahedron")


def creep_projection():
    """S6: point values -> P2 nodes exact for a linear field (the row-sum quotient was low at the surface)."""
    import skfem as fe
    from solverstudio.modules.structural.run_skfem import p2_projection
    m = fe.MeshTet.init_tensor(*(np.linspace(0, 1, 5),) * 3)
    bs = fe.Basis(m, fe.ElementTetP2())
    q = np.asarray(bs.global_coordinates().value)[0]                 # g = x at the quadrature points

    @fe.LinearForm
    def one(v, w):
        return v

    @fe.LinearForm
    def proj(v, w):
        return w["g"] * v
    old = proj.assemble(bs, g=q) / one.assemble(bs)
    new, = p2_projection(fe, bs, q)
    x = bs.doflocs[0]
    face = np.isclose(x, 1.0)
    check("S6", float(np.abs(new - x).max()) < 1e-9 and float(old[face].min()) < 0.97,
          f"g = x on a unit cube (4 elements per side): projected {new[face].min():.6f} - {new[face].max():.6f} at "
          f"x = 1 (the old quotient {old[face].min():.3f} - {old[face].max():.3f})")


def scratch_quoting():
    """S9: the WSL CalculiX scratch commands survive a folder name with an apostrophe."""
    from solverstudio.core import wsl
    from solverstudio.modules.structural import run_calculix as rc
    sc = object.__new__(rc._Scratch)
    sc.exe, sc.distro, sc.here, sc.t = None, "Ubuntu", "/mnt/c/Users/O'Neil/my job", "/home/u/.solverstudio_tmp.Ab1"
    seen = []
    old = wsl.run
    try:
        wsl.run = lambda distro, cmd, timeout=None: seen.append(cmd) or types.SimpleNamespace(stdout="rc=0",
                                                                                              returncode=0)
        try:
            sc.ccx("job.inp", "jobtag_does_not_exist")
        except SystemExit:
            pass                                       # (no .dat came back: the command line is what is checked)
        sc.close()
    finally:
        wsl.run = old
    words = shlex.split(seen[0]) if seen else []
    ok = len(seen) == 2 and "/mnt/c/Users/O'Neil/my job/job.inp" in words and \
        "/mnt/c/Users/O'Neil/my job/jobtag_does_not_exist.dat" in words and \
        shlex.split(seen[1]) == ["rm", "-rf", "/home/u/.solverstudio_tmp.Ab1"]
    check("S9", ok, "cp / cd / rm paths quoted for bash (a folder with an apostrophe and a space)")


def fenicsx_distro(tmp):
    """S10: WSL FEniCSx runs in the distro whose DOLFINx the availability check tested (the ccx distro)."""
    from solverstudio.core import wsl
    from solverstudio.modules.structural import run_fenicsx as rf
    job = os.path.join(tmp, "fx_job.json")
    with open(job, "w", encoding="utf-8") as fh:
        json.dump({"study": {"type": "static"}, "mesh": os.path.join(tmp, "m.npz"), "out": os.path.join(tmp, "o.npz")},
                  fh)
    used = []
    saved = (wsl.distro_for, wsl.has, wsl.run, rf.use_native)
    try:
        wsl.distro_for = lambda prog, refresh=False: {"python3": "Plain", "ccx": "Solvers"}.get(prog)
        wsl.has = lambda prog: prog in ("python3", "ccx")
        wsl.run = lambda distro, cmd, timeout=None: used.append(distro) or types.SimpleNamespace(stdout="rc=0")
        rf.use_native = lambda: False
        cwd = os.getcwd()
        os.chdir(tmp)
        try:
            rf.main(job)
        finally:
            os.chdir(cwd)
    finally:
        wsl.distro_for, wsl.has, wsl.run, rf.use_native = saved
    check("S10", used == ["Solvers"], f"python3 in 'Plain', ccx + DOLFINx in 'Solvers': ran in {used}")


# ------------------------------------------------------------------------------------------------- solver runs
def split_interface(tmp):
    """S1: FEniCSx on two blocks with an insulated (free, split) interface: 0 degC under block A, 100 on top of block
    B and 50 on B's side of the interface -> A uniform 0, B linear 50 .. 100. The coincident interface nodes must keep
    their own temperatures, and the face tag of B's side must reach B's facets."""
    from solverstudio.core import mesher, materials
    from solverstudio.modules.structural import model, solvers
    g0 = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [-5, -5, 0], "size": [10, 10, 10]}, {"kind": "box", "p0": [-5, -5, 10], "size": [10, 10, 10]}]}}
    tess = mesher.run_mesher(dict(g0, fragment=True), "tess", 4.0, 0.5, os.path.join(tmp, "s1_tess"))
    b1, b2 = tess.bodies[:2]
    iface = [int(r[0]) for r in tess.interfaces]
    mat = materials.Material("k 50", 7850, 200.0, 0.3, 0, 0, 0, k_wmk=50.0).to_dict()
    st = model.StructStudy(name="S1", type="thermal", material=mat, conductivity=50.0)
    st.connections = [{"face": f, "a": int(b1), "b": int(b2), "type": "free"} for f in iface]
    est, geo = model.effective_study(st, g0)
    mesh = mesher.run_mesher(geo, "mesh2", 4.0, 0.5, os.path.join(tmp, "s1_mesh"))
    side_b = [f + mesher.SPLIT_OFFSET for f in iface]
    body_b = mesh.body_of_face(side_b[0])
    body_a = b1 if body_b == b2 else b2
    za = 0.0 if body_a == b1 else 20.0                 # far face of each block
    zb = 20.0 if body_a == b1 else 0.0
    est.loads = [model.Load("temperature", [mesh.find_face([0, 0, za], body=body_a)], 0.0),
                 model.Load("temperature", [mesh.find_face([0, 0, zb], body=body_b)], 100.0),
                 model.Load("temperature", side_b, 50.0)]
    P = mesh.nodes
    nb = np.unique(mesh.tets[mesh.tet_body == body_b].ravel())
    na = np.unique(mesh.tets[mesh.tet_body == body_a].ravel())
    exact = np.zeros(len(P))
    exact[nb] = 50.0 + 50.0 * np.abs(P[nb, 2] - 10.0) / 10.0
    on_if = np.abs(P[:, 2] - 10.0) < 1e-9
    for name in [n for n in ("FEniCSx", "scikit-fem") if n in solvers.available_for(est)]:
        r = solvers.run(name, est, mesh, os.path.join(tmp, "s1_" + name))
        T = np.asarray(r.temp, float)
        e_a, e_b = float(np.abs(T[na] - exact[na]).max()), float(np.abs(T[nb] - exact[nb]).max())
        ia, ib = np.intersect1d(na, np.nonzero(on_if)[0]), np.intersect1d(nb, np.nonzero(on_if)[0])
        check("S1a", e_a < 1e-6 and e_b < 1e-6,
              f"{name:10s} insulated interface: block A {T[ia].min():.4f} - {T[ia].max():.4f} degC at the interface "
              f"(0), block B {T[ib].min():.4f} - {T[ib].max():.4f} (50); largest error {max(e_a, e_b):.2e} degC")


def dynamic_body_materials(tmp):
    """S2 end to end: dynamics over time with a material per body - the FEniCSx wrapper reloads its rewritten job
    (with _dyn_t, _dyn_g, _probe) to make the per-body table, which raised TypeError."""
    from solverstudio.core import mesher, materials
    from solverstudio.modules.structural import model, solvers
    g0 = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [-2, -2, 0], "size": [4, 4, 20]}, {"kind": "box", "p0": [-2, -2, 20], "size": [4, 4, 20]}]}}
    m = mesher.run_mesher(dict(g0, fragment=True), "mesh2", 3.0, 0.5, os.path.join(tmp, "s2_mesh"))
    steel = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    alu = materials.Material("alu", 2700, 70.0, 0.33, 0, 0, 0).to_dict()
    f = m.find_face
    st = model.StructStudy(name="S2", type="dynamic", material=steel, body_materials={str(m.bodies[1]): alu},
                           t_end=2e-4, n_steps=10, dyn_func="step", fixtures=[model.Fixture("fixed", [f([0, 0, 0])])],
                           loads=[model.Load("force", [f([0, 0, 40])], 100.0, [1, 0, 0])])
    peak = {}
    for name in [n for n in ("scikit-fem", "FEniCSx") if n in solvers.available_for(st)]:
        try:
            r = solvers.run(name, st, m, os.path.join(tmp, "s2_" + name))
            peak[name] = float(np.linalg.norm(np.asarray(r.hist_u), axis=1).max())
        except Exception as e:  # noqa: BLE001
            peak[name] = float("nan")
            print(f"   {name}: {str(e).splitlines()[-1][:200]}")
    ok = len(peak) == 2 and all(np.isfinite(list(peak.values()))) and \
        abs(peak["FEniCSx"] / peak["scikit-fem"] - 1) < 1e-3
    check("S2b", ok, "dynamics, a material per body: peak probe displacement " +
          ", ".join(f"{k} {v:.6e} mm" for k, v in peak.items()))


def ring_displacement(ri, ro, h, E, nu, p, F):
    """Displacement (mm) of the bore's free rim of a tube held at its bottom, p MPa inside and F N pulling on its top,
    solved as a ring: axisymmetric elements of degree 4, graded towards the two corners of the held face, where the
    stress is singular. A separate numpy code (degrees 4 and 5, two gradings) agrees to 1e-6 (2026-12-24)."""
    import skfem as fe
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    s = np.r_[0.0, 0.5 ** np.arange(8, 0, -1)]
    m = fe.MeshQuad.init_tensor(np.r_[ri + (ro - ri) * s, ro - (ro - ri) * s[-2::-1]],
                                np.unique(np.r_[h * s, np.linspace(0.0, h, 13)]))
    e = fe.ElementVector(fe.ElementQuadP(4))

    def strain(u, r):                                     # radial, axial, hoop, 2 x shear
        return u.grad[0, 0], u.grad[1, 1], u.value[0] / r, u.grad[0, 1] + u.grad[1, 0]

    @fe.BilinearForm
    def stiffness(u, v, w):
        a, b = strain(u, w.x[0]), strain(v, w.x[0])
        return w.x[0] * (lam * sum(a[:3]) * sum(b[:3]) + 2 * mu * sum(x * y for x, y in zip(a[:3], b[:3]))
                         + mu * a[3] * b[3])

    def edge(axis, at):
        return fe.FacetBasis(m, e, facets=m.facets_satisfying(lambda x: np.isclose(x[axis], at)), intorder=10)
    pull = F / (np.pi * (ro ** 2 - ri ** 2))
    f = (fe.LinearForm(lambda v, w: w.x[0] * p * v.value[0]).assemble(edge(0, ri))
         + fe.LinearForm(lambda v, w: w.x[0] * pull * v.value[1]).assemble(edge(1, h)))
    basis = fe.Basis(m, e, intorder=10)
    held = basis.get_dofs(m.facets_satisfying(lambda x: np.isclose(x[1], 0.0))).all()
    u = fe.solve(*fe.condense(stiffness.assemble(basis), f, D=held))
    rim = int(np.argmin(np.abs(m.p[0] - ri) + np.abs(m.p[1] - h)))
    return float(np.hypot(*u[basis.nodal_dofs[:, rim]]))


def quarter_tube(ri, ro, h, path):
    """A tube's quarter between the planes x = 0 and y = 0, as a STEP file."""
    import gmsh
    gmsh.initialize(interruptible=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        occ = gmsh.model.occ
        a = occ.addCylinder(0, 0, 0, 0, 0, h, ro, angle=math.pi / 2)
        occ.cut([(3, a)], [(3, occ.addCylinder(0, 0, -1, 0, 0, h + 2, ri))])
        occ.synchronize()
        gmsh.write(path)
    finally:
        gmsh.finalize()


def curved_loads(tmp):
    """S4: a tube held at its bottom, 1000 N on its top annulus (flat, with curved rims) and 10 MPa inside; then 10 W
    into its bore.

    Loads, on a coarse mesh (17 elements around the bore), where a wrong one shows most. Every solver's reaction is the
    1000 N (Kratos and Elmer spread the force over the flat corner triangles' area and so put more on). The pressure of
    a closed ring has no resultant, however it is spread over the nodes: the reaction cannot judge it. But Kratos,
    Elmer and FEniCSx solve the same equations here (10-node elements with curved edges, loads integrated over the
    curved faces) and must move alike; they do within 0.006 % (Kratos' element has fewer integration points). Kratos'
    pressure along the flat corner triangles' normals moved the bore 0.14 % less, as one vector per triangle 0.48 %
    less (2026-12-24). The 10 W leave through the held bottom in every thermal solver (Elmer's flux per flat area;
    CalculiX' total without the heat put in on held nodes).

    Displacements of all solvers, on a fine mesh: a quarter of the tube between symmetry planes. On the coarse mesh the
    five do not solve quite the same problem - scikit-fem's adapter took straight-edged elements then, CalculiX' spreads
    the force by the flat corner triangles - and the mesh itself is too coarse. All of that goes with the element size.
    Largest displacement off the exact ring, in % (2026-12-25; 52 and 64: the quarter):
        elements around the bore      17     26     36     52     64
        Kratos, Elmer, FEniCSx     +0.63  +0.38  +0.27  +0.14  +0.07
        CalculiX                   +0.84  +0.47  +0.34  +0.17  +0.09
        scikit-fem                 -0.06  +0.02  +0.08  +0.03  +0.01   (its rim is uneven: on average -1.4 .. -0.07)
        farthest apart              0.89   0.45   0.26   0.15   0.08
    A wrong total load would not go: the quarter's bore carries 6000 N along x and along y, and the reactions must show
    them. The limit is the 0.2 % it always was, now also against the exact value."""
    from solverstudio.core import mesher, materials
    from solverstudio.modules.structural import model, solvers
    mat = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0, k_wmk=50.0).to_dict()
    tube = {"kind": "tube", "path": "", "dims": {"ro": 25.0, "ri": 20.0, "h": 30.0}, "scale_to_mm": 1.0}

    def faces(m, test):                                   # the faces whose every node passes the test
        return [f for f in m.faces if test(m.nodes[m.face_nodes([f])])]

    def top_bottom_bore(m):
        return (faces(m, lambda X: np.allclose(X[:, 2], 30.0)), faces(m, lambda X: np.allclose(X[:, 2], 0.0)),
                faces(m, lambda X: np.allclose(np.hypot(X[:, 0], X[:, 1]), 20.0)))

    def loaded(tag, m, force, planes=()):
        """{solver: its result}: bottom held, `force` N on the top, 10 MPa in the bore; planes: symmetry planes held."""
        top, bottom, bore = top_bottom_bore(m)
        st = model.StructStudy(name="S4", type="static", material=mat,
                               fixtures=[model.Fixture("fixed", bottom), *planes],
                               loads=[model.Load("force", top, force, [0, 0, 1]), model.Load("pressure", bore, 10.0)])
        return {n: solvers.run(n, st, m, os.path.join(tmp, f"s4_{tag}_{n}")) for n in solvers.available_for(st)}

    def largest(r):
        return float(np.linalg.norm(r.disp, axis=1).max())

    def spread(v):
        return (max(v) - min(v)) / max(v) if v else 1.0
    m = mesher.run_mesher(tube, "mesh2", 12.0, 0.3, os.path.join(tmp, "s4_mesh"))
    step = os.path.join(tmp, "s4_quarter.step")
    quarter_tube(20.0, 25.0, 30.0, step)
    q = mesher.run_mesher({"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}, "mesh2", 2.0, 0.3,
                          os.path.join(tmp, "s4_quarter"))
    planes = [model.Fixture("fix_x", faces(q, lambda X: np.allclose(X[:, 0], 0.0))),
              model.Fixture("fix_y", faces(q, lambda X: np.allclose(X[:, 1], 0.0)))]
    top, bottom, bore = top_bottom_bore(m)
    if not all([top, bottom, bore, *top_bottom_bore(q), *(p.faces for p in planes)]):
        check("S4d", False, f"faces not found: tube {top}, {bottom}, {bore}, quarter {top_bottom_bore(q)}, "
                            f"{[p.faces for p in planes]}")
        return
    ratio = m.face_area_curved(top) / m.face_area(top)
    umax = {}
    for name, r in loaded("coarse", m, 1000.0).items():
        R = np.asarray(r.reaction, float)
        umax[name] = largest(r)
        check("S4d", abs(abs(R[2]) - 1000.0) < 0.05 and abs(R[0]) + abs(R[1]) < 0.05,
              f"{name:10s} reaction ({R[0]:+.4f}, {R[1]:+.4f}, {R[2]:+.4f}) N under 1000 N on the annulus (curved / "
              f"flat area {ratio:.4f}); largest displacement {umax[name]:.6e} mm")
    same = [umax[n] for n in ("Kratos", "Elmer", "FEniCSx") if n in umax]
    check("S4d", len(same) >= 2 and spread(same) < 2e-4,
          f"coarse mesh: the {len(same)} solvers with curved elements and loads (Kratos, Elmer, FEniCSx) within "
          f"{spread(same) * 100:.4f} % (0.02)")
    exact = ring_displacement(20.0, 25.0, 30.0, 200000.0, 0.3, 10.0, 1000.0)
    umax = {}
    for name, r in loaded("fine", q, 250.0, planes).items():
        R = np.asarray(r.reaction, float)
        umax[name] = largest(r)
        off = umax[name] / exact - 1
        check("S4d", abs(off) < 2e-3 and np.abs(R + [6000.0, 6000.0, 250.0]).sum() < 0.05,
              f"{name:10s} fine mesh ({len(q.nodes)} nodes on a quarter): largest displacement {umax[name]:.6e} mm, "
              f"exact ring {exact:.6e} mm: {off * 100:+.3f} % (0.2); reaction ({R[0]:+.4f}, {R[1]:+.4f}, {R[2]:+.4f}) N")
    check("S4d", len(umax) >= 3 and spread(umax.values()) < 2e-3,
          f"fine mesh: largest displacements of {len(umax)} solvers within {spread(umax.values()) * 100:.3f} % (0.2)")
    sth = model.StructStudy(name="S4t", type="thermal", material=mat, conductivity=50.0,
                            loads=[model.Load("heat_flux", bore, 10.0), model.Load("temperature", bottom, 20.0)])
    for name in solvers.available_for(sth):
        r = solvers.run(name, sth, m, os.path.join(tmp, "s4t_" + name))
        check("S4e", r.heat is not None and abs(r.heat - 10.0) < 1e-3,
              f"{name:10s} 10 W into the bore: {r.heat:.5f} W through the held face")


def heat_sink(tmp):
    """S5: 10 W into the top of a block whose bottom is held at 20 degC (the only held face is a sink): every thermal
    solver reports 10 W through it (the sum of the entering flows read 0 W)."""
    from solverstudio.core import mesher, materials
    from solverstudio.modules.structural import model, solvers
    mat = materials.Material("k 50", 7850, 200.0, 0.3, 0, 0, 0, k_wmk=50.0).to_dict()
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 10}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", 4.0, 0.5, os.path.join(tmp, "s5_mesh"))
    st = model.StructStudy(name="S5", type="thermal", material=mat, conductivity=50.0,
                           loads=[model.Load("heat_flux", [m.find_face([0, 0, 10])], 10.0),
                                  model.Load("temperature", [m.find_face([0, 0, 0])], 20.0)])
    names = solvers.available_for(st)
    for name in names:
        r = solvers.run(name, st, m, os.path.join(tmp, "s5_" + name))
        check("S5b", r.heat is not None and abs(r.heat - 10.0) < 1e-6,
              f"{name:10s} heat flow {r.heat} W through the held (cold) face (10)")
    check("S5b", len(names) >= 2, f"{len(names)} thermal solvers ({', '.join(names)})")


def nonlinear_reaction(tmp):
    """S3 + S12: nonlinear (large deflection, elastic) reaction with a force on a face meeting the fixed one and
    self-weight: every solver's reaction = the applied total (CalculiX's RF and FEniCSx's internal forces left the
    part on held nodes out); Kratos' gravity ramped with the forces."""
    from solverstudio.core import mesher, materials
    from solverstudio.modules.structural import model, solvers
    mat = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 10}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", 3.0, 0.5, os.path.join(tmp, "s3_mesh"))
    f = m.find_face
    W = 7850e-12 * 9810.0 * 1000.0 * 1000.0              # self-weight of the 10 mm cube under 1000 g, N
    st = model.StructStudy(name="S3", type="nonlinear", material=mat, plastic=False, nlgeom=True, increments=4,
                           fixtures=[model.Fixture("fixed", [f([0, 0, 0])])],
                           loads=[model.Load("force", [f([-5, 0, 5])], 300.0, [1, 0, 0]),
                                  model.Load("gravity", [], 9810.0, [0, 0, -1])])
    R_exact = np.array([-300.0, 0.0, W])
    got = {}
    for name in [n for n in solvers.available_for(st) if n in ("CalculiX", "FEniCSx", "Kratos")]:
        r = solvers.run(name, st, m, os.path.join(tmp, "s3_" + name))
        R = np.asarray(r.reaction, float)
        got[name] = R
        e = float(np.linalg.norm(np.abs(R) - np.abs(R_exact)) / np.linalg.norm(R_exact))     # (as bench_reaction)
        check("S3", e < 1e-4, f"nonlinear {name:9s} reaction ({R[0]:+.5f}, {R[1]:+.5f}, {R[2]:+.5f}) N, exact "
                              f"(-300, 0, {W:.5f}): difference {e:.1e}")
    check("S3", len(got) >= 2, f"{len(got)} nonlinear solvers compared ({', '.join(got)})")


def prestress_pressure_field(tmp):
    """S11: frequency with pre-stress under a pressure-field load (a uniform field = a pressure): FEniCSx must stiffen
    as scikit-fem does (it left the field out of the pre-stress)."""
    from solverstudio.core import mesher, materials
    from solverstudio.modules.structural import model, solvers
    mat = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    geo = {"kind": "box", "path": "", "dims": {"x": 4, "y": 4, "z": 60}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", 4.0, 0.5, os.path.join(tmp, "s11_mesh"))
    f = m.find_face
    pull = [model.Load("pressure_field", [f([0, 0, 60])], 1.0)]
    base = dict(name="S11", type="frequency", material=mat, n_modes=2, fixtures=[model.Fixture("fixed", [f([0, 0, 0])])])
    st0 = model.StructStudy(**base)
    st = model.StructStudy(**base, prestress=True, loads=pull)
    st.pfield = [-200.0] * len(m.nodes)                   # -200 MPa pushing into the end = a pull of 3200 N
    fr = {}
    for name in [n for n in ("scikit-fem", "FEniCSx") if n in solvers.available_for(st)]:
        f0 = solvers.run(name, st0, m, os.path.join(tmp, f"s11_{name}_0")).freqs[0]
        f1 = solvers.run(name, st, m, os.path.join(tmp, f"s11_{name}_p")).freqs[0]
        fr[name] = (f0, f1)
    if len(fr) == 2:
        (a0, a1), (b0, b1) = fr["scikit-fem"], fr["FEniCSx"]
        ok = a1 > 1.01 * a0 and abs(b1 / a1 - 1) < 0.005
        check("S11", ok, f"mode 1 unstressed / pulled by the field: scikit-fem {a0:.3f} / {a1:.3f} Hz, FEniCSx "
                         f"{b0:.3f} / {b1:.3f} Hz")
    else:
        check("S11", False, f"two solvers needed, got {list(fr)}")


def main():
    quick = "--quick" in sys.argv
    tmp = tempfile.mkdtemp(prefix="rv1224s_")
    try:
        load_job_private_keys(tmp)
        throughput()
        spectrum_points()
        curved_faces(tmp)
        creep_projection()
        scratch_quoting()
        fenicsx_distro(tmp)
        if not quick:
            split_interface(tmp)
            dynamic_body_materials(tmp)
            curved_loads(tmp)
            heat_sink(tmp)
            nonlinear_reaction(tmp)
            prestress_pressure_field(tmp)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("ALL PASS" if not BAD else f"FAIL: {sorted(set(BAD))}")
    return 0 if not BAD else 1


if __name__ == "__main__":
    sys.exit(main())
