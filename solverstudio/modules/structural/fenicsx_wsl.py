"""FEniCSx solver script - runs INSIDE WSL with the system python3 (dolfinx 0.10, PETSc, SLEPc) or natively on
Windows with the Python of the Windows solver pack (conda-forge dolfinx 0.11, no PETSc: SciPy does the linear
algebra, fenicsx_la.py; forms compiled by the pack's GCC, ss_jit.py).

Self-contained (no SolverStudio imports):  python fenicsx_wsl.py job.json mesh.npz out.npz
P2 Lagrange on a quadratic (P2) geometry; loads via UFL facet integrals; reactions from the residual;
eigenproblems by shift-and-invert (SLEPc, or ARPACK through SciPy).
"""
import json
import sys

import numpy as np


def _setup():
    """Windows: form compiler = the pack's GCC (no Visual Studio needed). The script's own folder holds the helpers."""
    import os
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    if sys.platform == "win32":
        import ss_jit
        ss_jit.install()


def main(job_path, mesh_path, out_path):
    _setup()
    from mpi4py import MPI
    import basix.ufl
    import ufl
    import dolfinx
    from dolfinx import fem, mesh as dmesh, cpp
    from fenicsx_la import assemble_matrix, assemble_vector, LinearProblem, PETSc, xvec, BACKEND

    job = json.load(open(job_path))
    st = job["study"]
    z = np.load(mesh_path)
    X, tets, tris, tri_face = z["nodes"], z["tets"], z["tris"], z["tri_face"]
    is_hex = "hexes" in z.files
    if is_hex:
        # 27-node bricks (Gmsh node order -> DOLFINx order), Q2 geometry; boundary facets matched to our quads
        hexes = z["hexes"]
        quad = True
        brick = _Brick20(hexes, np.asarray(z["hex_ref"], float)) if st["type"] in ("static", "frequency") else None
        cells = hexes[:, cpp.io.perm_gmsh(dmesh.CellType.hexahedron, 27)].astype(np.int64)
        domain_el = basix.ufl.element("Lagrange", "hexahedron", 2, shape=(3,))
        msh = dmesh.create_mesh(MPI.COMM_SELF, cells, domain_el, X if brick is None else brick.fill(X))
        tdim = 3
        msh.topology.create_connectivity(tdim - 1, tdim)
        bfac = dmesh.exterior_facet_indices(msh.topology)
        f2v = dmesh.entities_to_geometry(msh, tdim - 1, bfac)[:, :4]
        ours = z["quads"][:, :4]
        tri_face = z["quad_face"]
    else:
        quad = tets.shape[1] == 10
        deg_geo = 2 if quad else 1
        perm = cpp.io.perm_vtk(dmesh.CellType.tetrahedron, tets.shape[1])
        cells = tets[:, perm].astype(np.int64)
        domain_el = basix.ufl.element("Lagrange", "tetrahedron", deg_geo, shape=(3,))
        msh = dmesh.create_mesh(MPI.COMM_SELF, cells, domain_el, X)
        tdim = 3
        msh.topology.create_connectivity(tdim - 1, tdim)
        bfac = dmesh.exterior_facet_indices(msh.topology)
        # tag boundary facets with our CAD face ids: the facet's corner nodes == our triangle's corner nodes
        f2v = dmesh.entities_to_geometry(msh, tdim - 1, bfac)[:, :3]
        ours = tris[:, :3]
    idx = _facet_rows(msh, f2v, ours)
    tags = dmesh.meshtags(msh, tdim - 1, bfac, tri_face[idx].astype(np.int32))
    ds = ufl.Measure("ds", domain=msh, subdomain_data=tags)

    def dsum(faces):
        return sum((ds(int(f)) for f in faces[1:]), ds(int(faces[0])))

    def area(faces):
        return fem.assemble_scalar(fem.form(1.0 * dsum(faces)))

    out = {"solver": f"FEniCSx {dolfinx.__version__} " + ("P2" if not is_hex else "Q2 hexahedra" if brick is None else "20-node hexahedra"), "nodes": X}
    deg = 2 if quad else 1
    # a different material per body: per element E, nu, rho, k, alpha, density (file from the Windows side) as
    # piecewise-constant (DG0) functions; the forms below take them in place of the study's constants
    cellmat = np.load(st["_cellmat"]) if st.get("_cellmat") else None
    if cellmat is not None and (is_hex or len(cellmat) != len(tets)):
        raise SystemExit("per-body materials: the material table does not match the (tetrahedral) mesh")

    def dg0(values_in):
        V0 = fem.functionspace(msh, ("DG", 0))
        fn = fem.Function(V0)
        ncell = msh.topology.index_map(tdim).size_local
        cd = np.asarray(V0.dofmap.list).reshape(-1)[:ncell]
        fn.x.array[cd] = np.asarray(values_in, float)[np.asarray(msh.topology.original_cell_index)[:ncell]]
        fn.x.scatter_forward()
        return fn

    if st["type"] == "piezo":
        import os as _os2
        sys.path.insert(0, _os2.path.dirname(_os2.path.abspath(__file__)))
        import piezo_wsl
        piezo_wsl.solve(st, msh, tags, dsum, area, deg, X, out, _to_nodes)
        np.savez_compressed(out_path, **out)
        return
    if st["type"] == "em_cavity":
        from fenicsx_la import SLEPc
        C0 = 299792458.0e3
        Lb = np.sort(X.max(0) - X.min(0))[::-1]
        sig = 0.7 * np.pi ** 2 * (1 / Lb[0] ** 2 + 1 / Lb[1] ** 2) / (st["eps_r"] * st["mu_r"])   # = model.em_shift
        V = fem.functionspace(msh, ("N1curl", 2))
        Et, Ev = ufl.TrialFunction(V), ufl.TestFunction(V)
        bfac = dmesh.exterior_facet_indices(msh.topology)
        zero = fem.Function(V)
        bc = fem.dirichletbc(zero, fem.locate_dofs_topological(V, tdim - 1, bfac))
        A = assemble_matrix(fem.form(ufl.inner(ufl.curl(Et), ufl.curl(Ev)) / st["mu_r"] * ufl.dx), bcs=[bc], diag=1.0)
        A.assemble()
        B = assemble_matrix(fem.form(st["eps_r"] * ufl.inner(Et, Ev) * ufl.dx), bcs=[bc], diag=0.0)
        B.assemble()
        nev = int(st["n_modes"])
        # the gradient fields are a huge null space (lambda = 0) as close to the shift as the first modes: ask for
        # more pairs until enough physical ones (lambda > 0.05 sig) are among them (SLEPc: the first pass suffices;
        # ARPACK through SciPy returns more copies of the null space)
        extra = 10
        while True:
            e = SLEPc.EPS().create(MPI.COMM_SELF)
            e.setOperators(A, B)
            e.setProblemType(SLEPc.EPS.ProblemType.GHEP)
            e.setDimensions(nev + extra)
            e.setTarget(sig)
            e.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_MAGNITUDE)
            sti = e.getST()
            sti.setType("sinvert")
            sti.setShift(sig)
            sti.getKSP().setType("preonly")
            sti.getKSP().getPC().setType("lu")
            e.setTolerances(1e-12, 2000)
            e.solve()
            vals, vecs = [], []
            vr, vi = A.createVecs()
            for i in range(e.getConverged()):
                lam_ = e.getEigenpair(i, vr, vi).real
                if lam_ > 0.05 * sig and lam_ < 1e20:
                    vals.append(lam_)
                    vecs.append(vr.array.copy())
            if len(vals) >= nev or extra >= 270:
                break
            extra *= 3
        o = np.argsort(vals)[:nev]
        out["freqs"] = C0 * np.sqrt(np.array(vals)[o]) / (2 * np.pi)    # lambda = k0^2 (eps_r, mu_r are in A and B)
        out["solver"] = "FEniCSx N1curl-2"
        # |E| of each mode at our nodes (interpolated into vector P2)
        W = fem.functionspace(msh, ("Lagrange", 2, (3,)))
        ms = []
        for k in o:
            fE = fem.Function(V)
            fE.x.array[:] = vecs[k]
            g = fem.Function(W)
            g.interpolate(fE)
            ev = _to_nodes(W, g.x.array, 3, X)
            ms.append(ev / (np.abs(ev).max() or 1))
        out["modes"] = np.array(ms)
        np.savez_compressed(out_path, **out)
        return
    if st["type"] == "acoustic_harm":
        import scipy.sparse as sps
        import scipy.sparse.linalg as spla
        from dolfinx import geometry
        c = st["sound_speed"] * 1000.0
        V = fem.functionspace(msh, ("Lagrange", deg))
        p_, q_ = ufl.TrialFunction(V), ufl.TestFunction(V)

        def csr(form):
            A = assemble_matrix(fem.form(form))
            A.assemble()
            ai, aj, av = A.getValuesCSR()
            return sps.csr_matrix((av, aj, ai), shape=A.getSize())
        K = csr(ufl.inner(ufl.grad(p_), ufl.grad(q_)) * ufl.dx)
        M = csr(p_ * q_ * ufl.dx)
        absf = [f for fx in st["fixtures"] if fx["kind"] == "absorbing" for f in fx["faces"]]
        Ma = csr(p_ * q_ * dsum(absf)) if absf else 0 * M
        F = np.zeros(K.shape[0])
        for ld in st["loads"]:
            if ld["kind"] == "velocity":
                vec = assemble_vector(fem.form(q_ * dsum(ld["faces"])))
                F += ld["value"] * vec.array
        D = []
        for fx in st["fixtures"]:
            if fx["kind"] == "open":
                fac = np.concatenate([tags.find(f) for f in fx["faces"]])
                D.append(fem.locate_dofs_topological(V, tdim - 1, fac))
        D = np.unique(np.concatenate(D)) if D else np.array([], np.int64)
        free = np.setdiff1d(np.arange(K.shape[0]), D)
        pt = np.asarray(st["probe"], float).reshape(1, 3)
        bbt = geometry.bb_tree(msh, tdim)
        cand = geometry.compute_collisions_points(bbt, pt)
        cell = geometry.compute_colliding_cells(msh, cand, pt).links(0)
        if len(cell) == 0:
            raise SystemExit("The probe point is outside the fluid volume")
        ur, ui = fem.Function(V), fem.Function(V)
        f0, f1, nf = st["f_start"], st["f_end"], int(st["n_freq"])
        freqs = np.linspace(f0, f1, nf) if nf > 1 else np.array([f0])
        pp, fields = [], []
        for f in freqs:
            w = 2 * np.pi * f
            k = w / c
            A = (K - k ** 2 * M + 1j * k * Ma).tocsr()
            rhs = 1j * w * st["fluid_density"] * 1e-3 * F
            x = np.zeros(K.shape[0], complex)
            x[free] = spla.spsolve(A[free][:, free].tocsc(), rhs[free])
            ur.x.array[:] = x.real
            ui.x.array[:] = x.imag
            pr = ur.eval(pt, cell[:1])[0]
            pi = ui.eval(pt, cell[:1])[0]
            pp.append(float(np.hypot(pr, pi)))
            fr = np.zeros((len(X), 3))
            fr[:, 0] = _to_nodes(V, x.real, 1, X)
            fr[:, 1] = _to_nodes(V, x.imag, 1, X)
            fr[:, 2] = np.hypot(fr[:, 0], fr[:, 1])
            fields.append(fr)
        out.update(freqs=freqs, pprobe=np.array(pp), modes=np.array(fields))
        np.savez_compressed(out_path, **out)
        return
    if st["type"] == "acoustic":
        from fenicsx_la import SLEPc
        c = st["sound_speed"] * 1000.0
        V = fem.functionspace(msh, ("Lagrange", deg))
        p_, q_ = ufl.TrialFunction(V), ufl.TestFunction(V)
        bcs = []
        for fx in st["fixtures"]:
            if fx["kind"] == "open":
                fac = np.concatenate([tags.find(f) for f in fx["faces"]])
                bcs.append(fem.dirichletbc(PETSc.ScalarType(0.0), fem.locate_dofs_topological(V, tdim - 1, fac), V))
        A = assemble_matrix(fem.form(ufl.inner(ufl.grad(p_), ufl.grad(q_)) * ufl.dx), bcs=bcs, diag=1.0)
        A.assemble()
        B = assemble_matrix(fem.form(p_ * q_ / c ** 2 * ufl.dx), bcs=bcs, diag=0.0)
        B.assemble()
        nev = int(st["n_modes"])
        e = SLEPc.EPS().create(MPI.COMM_SELF)
        e.setOperators(A, B)
        e.setProblemType(SLEPc.EPS.ProblemType.GHEP)
        e.setDimensions(nev + 6)
        e.setTarget(-1.0)
        e.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_REAL)
        sti = e.getST()
        sti.setType("sinvert")
        sti.getKSP().setType("preonly")
        sti.getKSP().getPC().setType("lu")
        e.setTolerances(1e-12, 2000)
        e.solve()
        vals, vecs = [], []
        vr, vi = A.createVecs()
        L2 = float(np.linalg.norm(X.max(0) - X.min(0)))
        for i in range(e.getConverged()):
            lam_ = e.getEigenpair(i, vr, vi).real
            f = np.sqrt(max(lam_, 0)) / (2 * np.pi)
            if f < 1e-3 * c / L2 or lam_ >= 1e30:          # rigid-body (uniform pressure) or BC-dof modes
                continue
            vals.append(f)
            vecs.append(vr.array.copy())
        order = np.argsort(vals)[:nev]
        out["freqs"] = np.array(vals)[order]
        ms = []
        for k in order:
            pn = _to_nodes(V, vecs[k], 1, X)
            mm = np.zeros((len(X), 3))
            mm[:, 0] = pn / (np.abs(pn).max() or 1)
            ms.append(mm)
        out["modes"] = np.array(ms)
        np.savez_compressed(out_path, **out)
        return
    if st["type"] == "thermal" and st.get("transient") and st.get("_phase"):
        phase_change(st, X, tets, tris, tri_face, out)
        np.savez_compressed(out_path, **out)
        return
    if st["type"] == "thermal":
        V = fem.functionspace(msh, ("Lagrange", deg))
        T, w = ufl.TrialFunction(V), ufl.TestFunction(V)
        k = dg0(cellmat[:, 3]) if cellmat is not None else st["conductivity"] * 1e-3      # W/(mm K)
        a = k * ufl.inner(ufl.grad(T), ufl.grad(w)) * ufl.dx
        Lf = fem.Constant(msh, 0.0) * w * ufl.dx
        if st.get("heat_source"):                        # volumetric source (Joule heating), nodal W/mm^3
            Qf = fem.Function(V)
            Qf.x.array[:] = _from_nodes(V, st["heat_source"], X)
            Lf = Lf + Qf * w * ufl.dx
        bcs, groups = [], []
        for ld in st["loads"]:
            if ld["kind"] == "temperature":
                fac = tags.find(ld["faces"][0]) if len(ld["faces"]) == 1 else np.concatenate([tags.find(f) for f in ld["faces"]])
                dofs = fem.locate_dofs_topological(V, tdim - 1, fac)
                bcs.append(fem.dirichletbc(PETSc.ScalarType(ld["value"]), dofs, V))
                groups.append(dofs)
            elif ld["kind"] == "heat_flux":
                Lf = Lf + (ld["value"] / area(ld["faces"])) * w * dsum(ld["faces"])
            elif ld["kind"] == "convection":
                h = ld["value"] * 1e-6
                a = a + h * T * w * dsum(ld["faces"])
                Lf = Lf + h * ld["value2"] * w * dsum(ld["faces"])
        if st.get("transient"):
            # backward Euler:  int rho cp (T - T_old) / dt w dx + a(T, w) = L(w)
            rc = (dg0(cellmat[:, 5] * cellmat[:, 6] * 1e-9) if cellmat is not None else
                  st["material"]["density"] * st["cp"] * 1e-9)
            nst = max(int(st["n_steps"]), 1)
            dt = st["t_end"] / nst
            Told = fem.Function(V)
            Told.x.array[:] = st["t_init"]
            probt = LinearProblem(a + rc / dt * T * w * ufl.dx, Lf + rc / dt * Told * w * ufl.dx, bcs=bcs,
                                  petsc_options_prefix="tt", petsc_options={"ksp_type": "preonly", "pc_type": "lu"})
            every = max(nst // 60, 1)
            fr, tm = [_to_nodes(V, Told.x.array.copy(), 1, X)], [0.0]
            Tprev = fem.Function(V)
            for kk in range(1, nst + 1):
                Tn = probt.solve()
                Tn = Tn[0] if isinstance(Tn, tuple) else Tn
                Tprev.x.array[:] = Told.x.array
                Told.x.array[:] = Tn.x.array
                if kk % every == 0 or kk == nst:
                    fr.append(_to_nodes(V, Told.x.array.copy(), 1, X))
                    tm.append(kk * dt)
            out["frames"], out["times"] = np.array(fr), np.array(tm)
            Th = Told
        else:
            prob = LinearProblem(a, Lf, bcs=bcs, petsc_options_prefix="th",
                                 petsc_options={"ksp_type": "preonly", "pc_type": "lu"})
            Th = prob.solve()
            Th = Th[0] if isinstance(Th, tuple) else Th
        # heat through held faces: residual of the unconstrained system
        if st.get("transient"):     # + the heat stored over the last step (found 2026-12-13: left out)
            r = assemble_vector(fem.form(ufl.action(a, Th) - Lf + rc / dt * (Th - Tprev) * w * ufl.dx))
        else:
            r = assemble_vector(fem.form(ufl.action(a, Th) - Lf))
        rr = r.array
        flows = [float(rr[g].sum()) for g in groups]
        out["heat"] = _throughput(flows)
        out["temp"] = _to_nodes(V, Th.x.array, 1, X)
        np.savez_compressed(out_path, **out)
        return

    E = st["material"]["E"] * 1000.0
    nu = st["material"]["nu"]
    rho = st["material"]["density"] * 1e-12
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    alpha = st.get("alpha", 0.0)
    if cellmat is not None:
        Ee, nue = cellmat[:, 0], cellmat[:, 1]
        lam = dg0(Ee * nue / ((1 + nue) * (1 - 2 * nue)))
        mu = dg0(Ee / (2 * (1 + nue)))
        rho = dg0(cellmat[:, 2])
        alpha = dg0(cellmat[:, 4])
    if is_hex and brick is not None:
        V = fem.functionspace(msh, basix.ufl.blocked_element(brick.element(), shape=(3,)))
        _BRICKS[id(V)] = (V, brick)
    else:
        V = fem.functionspace(msh, ("Lagrange", deg, (3,)))
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)

    def eps(w):
        return ufl.sym(ufl.grad(w))

    if st.get("ortho"):
        if st.get("_Ccell"):
            # plies wound on a cylinder: one stiffness tensor per element (file written by the Windows side)
            if is_hex:
                raise SystemExit("laminate: tetrahedral mesh needed")
            Ccell = np.load(st["_Ccell"])                                     # (n_cells, 81), input cell order
            if len(Ccell) != len(tets):
                raise SystemExit("laminate: the stiffness file does not match the mesh")
            ncell = msh.topology.index_map(tdim).size_local
            Vt = fem.functionspace(msh, ("DG", 0, (3, 3, 3, 3)))
            Cc = fem.Function(Vt)
            cd = np.asarray(Vt.dofmap.list).reshape(-1)[:ncell]
            arr = Cc.x.array.reshape(-1, 81)
            arr[cd] = Ccell[np.asarray(msh.topology.original_cell_index)[:ncell]]
            Cc.x.scatter_forward()
        elif st.get("_Cply"):
            # laminate: piecewise-constant stiffness, one tensor per element (its ply's)
            Cply = np.array(st["_Cply"], float)                               # (n_plies, 81)
            if is_hex or ("tet_ply" not in z.files and len(Cply) > 1):
                raise SystemExit("laminate: the mesh has no ply data (tetrahedral mesh made with the layup needed)")
            ply_in = np.asarray(z["tet_ply"], np.int64) if "tet_ply" in z.files else np.zeros(len(tets), np.int64)
            ply = ply_in[msh.topology.original_cell_index]
            ncell = msh.topology.index_map(tdim).size_local
            Vt = fem.functionspace(msh, ("DG", 0, (3, 3, 3, 3)))
            Cc = fem.Function(Vt)
            cd = np.asarray(Vt.dofmap.list).reshape(-1)[:ncell]              # the (blocked) dof of each cell
            arr = Cc.x.array.reshape(-1, 81)
            arr[cd] = Cply[ply[:ncell]]
            Cc.x.scatter_forward()
        else:
            Cg = np.array(st["_C"], float).reshape(3, 3, 3, 3)
            Cc = fem.Constant(msh, Cg)
        i_, j_, k_, l_ = ufl.indices(4)

        if st.get("_Ccell") and st.get("_cyl"):
            # the stiffness is in local (radial, hoop, axial) axes: the strain is turned into them at every
            # integration point, the stress back (Q rows = radial, hoop, axial unit vectors at the point)
            xs = ufl.SpatialCoordinate(msh)
            pa = ufl.as_vector([float(v_) for v_ in st["_cyl"]["point"]])
            za = ufl.as_vector([float(v_) for v_ in st["_cyl"]["dir"]])
            dv = xs - pa
            if st["_cyl"].get("sphere"):
                # on a sphere: radial, hoop (around the pole axis za) and meridian unit vectors at the point
                rh = dv / ufl.sqrt(ufl.dot(dv, dv))
                tv = ufl.cross(za, rh)
                th = tv / ufl.sqrt(ufl.dot(tv, tv))
                zl = ufl.cross(rh, th)
            else:
                rv = dv - ufl.dot(dv, za) * za
                rh = rv / ufl.sqrt(ufl.dot(rv, rv))
                th = ufl.cross(za, rh)
                zl = za
            Q = ufl.as_matrix([[rh[0], rh[1], rh[2]], [th[0], th[1], th[2]], [zl[0], zl[1], zl[2]]])

            def sig(w):
                el = Q * eps(w) * Q.T
                sl = ufl.as_tensor(Cc[i_, j_, k_, l_] * el[k_, l_], (i_, j_))
                return Q.T * sl * Q
        else:
            def sig(w):
                return ufl.as_tensor(Cc[i_, j_, k_, l_] * eps(w)[k_, l_], (i_, j_))
    else:
        def sig(w):
            return lam * ufl.tr(eps(w)) * ufl.Identity(3) + 2 * mu * eps(w)

    if st.get("_cyl", {}).get("sphere"):
        # spherical axes: the form compiler's degree estimate for the nested square roots runs away (it asked for
        # a 954 GB quadrature table); the axes are smooth over an element, so a fixed 4th-order rule is enough
        a = ufl.inner(sig(u), eps(v)) * ufl.dx(metadata={"quadrature_degree": 4})
    else:
        a = ufl.inner(sig(u), eps(v)) * ufl.dx
    Lf = ufl.inner(fem.Constant(msh, np.zeros(3)), v) * ufl.dx
    n = ufl.FacetNormal(msh)
    for ld in st["loads"]:
        if ld["kind"] == "gravity":
            g = np.asarray(ld["direction"], float)
            g = g / np.linalg.norm(g) * ld["value"] * 1000.0
            Lf = Lf + rho * ufl.inner(fem.Constant(msh, g), v) * ufl.dx
        elif ld["kind"] == "force":
            dd = np.asarray(ld["direction"], float)
            tr = dd / np.linalg.norm(dd) * ld["value"] / area(ld["faces"])
            Lf = Lf + ufl.inner(fem.Constant(msh, tr), v) * dsum(ld["faces"])
        elif ld["kind"] == "pressure":
            Lf = Lf - ld["value"] * ufl.inner(n, v) * dsum(ld["faces"])
        elif ld["kind"] == "pressure_field":
            Vp = fem.functionspace(msh, ("Lagrange", deg))
            Pf = fem.Function(Vp)
            Pf.x.array[:] = _from_nodes(Vp, st["pfield"], X) * ld["value"]
            Lf = Lf - Pf * ufl.inner(n, v) * dsum(ld["faces"])
    bcs, bdofs = [], []
    for fx in st["fixtures"]:
        fac = np.concatenate([tags.find(f) for f in fx["faces"]])
        if fx["kind"] == "fixed":
            dofs = fem.locate_dofs_topological(V, tdim - 1, fac)
            bcs.append(fem.dirichletbc(np.zeros(3), dofs, V))
            Vb = V
            for c in range(3):
                Vc, cmap = V.sub(c).collapse()
                dc = fem.locate_dofs_topological((V.sub(c), Vc), tdim - 1, fac)[0]
                bdofs.append((c, dc))
        else:
            if fx["kind"] == "roller":
                # (= common.roller_axis: flat and axis-aligned; a hex mesh's quads are split in two)
                if is_hex:
                    q = z["quads"][np.isin(z["quad_face"], fx["faces"])][:, :4]
                    t = np.concatenate([q[:, [0, 1, 2]], q[:, [0, 2, 3]]])
                else:
                    t = tris[np.isin(tri_face, fx["faces"])]
                nv_ = np.cross(X[t[:, 1]] - X[t[:, 0]], X[t[:, 2]] - X[t[:, 0]])
                a_ = np.linalg.norm(nv_, axis=1)
                each_ = nv_ / np.maximum(a_, 1e-300)[:, None]
                nn = np.linalg.eigh(np.einsum("i,ij,ik->jk", a_, each_, each_))[1][:, -1]   # sign-free (= roller_axis)
                c = int(np.argmax(np.abs(nn)))
                if abs(nn[c]) < 0.999 or float(np.abs(each_ @ nn).min()) < 0.999:
                    raise SystemExit("Roller fixtures are supported on flat axis-aligned faces only")
            else:
                c = "xyz".index(fx["kind"][-1])
            Vc, _ = V.sub(c).collapse()
            dc = fem.locate_dofs_topological((V.sub(c), Vc), tdim - 1, fac)
            bcs.append(fem.dirichletbc(fem.Constant(msh, 0.0), dc[0], V.sub(c)))
            bdofs.append((c, dc[0]))
    if st.get("temp_field") and st["type"] == "static":
        # thermal expansion: sigma = C : (eps - alpha dT I)  ->  load  int (3 lam + 2 mu) alpha dT div(v) dx
        Vs = fem.functionspace(msh, ("Lagrange", deg))
        Tf = fem.Function(Vs)
        Tf.x.array[:] = _from_nodes(Vs, st["temp_field"], X) - st["t_ref"]
        Lf = Lf + (3 * lam + 2 * mu) * alpha * Tf * ufl.div(v) * ufl.dx
    if st["type"] == "nonlinear":
        import os as _os
        sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
        from fenicsx_nl import solve_nonlinear
        solve_nonlinear(st, msh, tags, dsum, area, bcs, bdofs, V, out, X, _to_nodes)
        np.savez_compressed(out_path, **out)
        return
    if st["type"] == "dynamic":
        # M a + C v + K u = g(t) f from rest; Newmark average acceleration (beta 1/4, gamma 1/2), matrix factorised
        # once. Times, load multipliers and the probe node come from the Windows side (same in every solver).
        from fenicsx_la import set_bc
        tt, g, probe = np.asarray(st["_dyn_t"], float), np.asarray(st["_dyn_g"], float), int(st["_probe"])
        nst, dt = len(tt) - 1, float(tt[1] - tt[0])
        be, ga = 0.25, 0.5
        a0, a1, a2, a3 = 1 / (be * dt ** 2), ga / (be * dt), 1 / (be * dt), 1 / (2 * be) - 1
        a4, a5 = ga / be - 1, dt / 2 * (ga / be - 2)
        al, bt = float(st.get("damp_alpha", 0.0)), float(st.get("damp_beta", 0.0))

        def m_(w, z):
            return rho * ufl.inner(w, z) * ufl.dx

        def k_(w, z):
            return ufl.inner(sig(w), eps(z)) * ufl.dx
        un, vn, an, uh = fem.Function(V), fem.Function(V), fem.Function(V), fem.Function(V)
        gk = fem.Constant(msh, PETSc.ScalarType(0.0))
        lhs = k_(u, v) + a0 * m_(u, v)
        rhs = gk * Lf + m_(a0 * un + a2 * vn + a3 * an, v)
        if al:
            lhs = lhs + a1 * al * m_(u, v)
            rhs = rhs + al * m_(a1 * un + a4 * vn + a5 * an, v)
        if bt:
            lhs = lhs + a1 * bt * k_(u, v)
            rhs = rhs + bt * k_(a1 * un + a4 * vn + a5 * an, v)

        def solver_for(form):
            A = assemble_matrix(fem.form(form), bcs=bcs)
            A.assemble()
            ksp = PETSc.KSP().create(msh.comm)
            ksp.setOperators(A)
            ksp.setType("preonly")
            ksp.getPC().setType("lu")
            return ksp

        def solve(ksp, form, target):
            bv = assemble_vector(form)
            bv.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
            set_bc(bv, bcs)                      # every fixture is homogeneous: no lifting needed
            ksp.solve(bv, xvec(target))
            target.x.scatter_forward()
            bv.destroy()
        if g[0] != 0:                            # start acceleration: M a0 = g(0) f
            gk.value = g[0]
            solve(solver_for(m_(u, v)), fem.form(gk * Lf), an)
        ksp = solver_for(lhs)
        rform = fem.form(rhs)
        idx = _node_maps(V, X)[0]                # the dof block of every mesh node (by connectivity)
        every = max(nst // 60, 1)
        nd = np.zeros((len(X), 3))
        hist, fr, tm = [nd[probe].copy()], [nd.copy()], [0.0]
        for kk in range(1, nst + 1):
            gk.value = g[kk]
            solve(ksp, rform, uh)
            acc = a0 * (uh.x.array - un.x.array) - a2 * vn.x.array - a3 * an.x.array
            vn.x.array[:] = vn.x.array + dt * ((1 - ga) * an.x.array + ga * acc)
            an.x.array[:] = acc
            un.x.array[:] = uh.x.array
            nd = uh.x.array.reshape(-1, 3)[idx]
            hist.append(nd[probe].copy())
            if kk % every == 0 or kk == nst:
                fr.append(nd.copy())
                tm.append(float(tt[kk]))
        out.update(disp=nd, frames=np.array(fr), times=np.array(tm), hist_t=tt, hist_u=np.array(hist))
        np.savez_compressed(out_path, **out)
        return
    if st["type"] == "harmonic":
        harmonic(st, msh, V, a, Lf, bcs, rho, X, out)
        np.savez_compressed(out_path, **out)
        return
    if st["type"] == "shock":
        spectrum(st, msh, V, a, bcs, bdofs, rho, X, out)
        np.savez_compressed(out_path, **out)
        return
    if st["type"] == "static":
        prob = LinearProblem(a, Lf, bcs=bcs, petsc_options_prefix="el",
                             petsc_options={"ksp_type": "preonly", "pc_type": "lu"})
        uh = prob.solve()
        uh = uh[0] if isinstance(uh, tuple) else uh
        r = assemble_vector(fem.form(ufl.action(a, uh) - Lf)).array
        R = np.zeros(3)
        seen = set()
        for c, dofs in bdofs:
            for dof in np.asarray(dofs).ravel():
                if (c, int(dof)) not in seen:
                    seen.add((c, int(dof)))
                    R[c] += r[int(dof)]
        out["disp"] = _to_nodes(V, uh.x.array, 3, X)
        out["reaction"] = R
        np.savez_compressed(out_path, **out)
        return
    from fenicsx_la import SLEPc
    K = assemble_matrix(fem.form(a), bcs=bcs, diag=1.0)
    K.assemble()
    if st["type"] == "frequency":
        B = assemble_matrix(fem.form(rho * ufl.inner(u, v) * ufl.dx), bcs=bcs, diag=0.0)
        B.assemble()
        nev = int(st["n_modes"])
        # every mechanical load, the flow's pressure field too (as scikit-fem; review 2026-12-24: it was left out)
        if st.get("prestress") and any(l["kind"] in ("force", "pressure", "gravity", "pressure_field")
                                       for l in st["loads"]):
            # stress stiffening: K + K_g(sigma0) with sigma0 from the static solution under the loads
            prob0 = LinearProblem(a, Lf, bcs=bcs, petsc_options_prefix="ps",
                                  petsc_options={"ksp_type": "preonly", "pc_type": "lu"})
            u0p = prob0.solve()
            u0p = u0p[0] if isinstance(u0p, tuple) else u0p
            kgp = ufl.inner(ufl.grad(u) * sig(u0p), ufl.grad(v)) * ufl.dx
            K = assemble_matrix(fem.form(a + kgp), bcs=bcs, diag=1.0)
            K.assemble()
    else:  # buckling: prestress from the static solution
        prob = LinearProblem(a, Lf, bcs=bcs, petsc_options_prefix="pb",
                             petsc_options={"ksp_type": "preonly", "pc_type": "lu"})
        u0 = prob.solve()
        u0 = u0[0] if isinstance(u0, tuple) else u0
        S0 = sig(u0)
        kg = ufl.inner(ufl.grad(u) * S0, ufl.grad(v)) * ufl.dx       # sum_k du_k/dx_i S_ij dv_k/dx_j
        G = assemble_matrix(fem.form(-kg), bcs=bcs, diag=0.0)
        G.assemble()
        B = G
        nev = int(st["n_buckling"])
    eps_ = SLEPc.EPS().create(MPI.COMM_SELF)
    eps_.setOperators(K, B)
    eps_.setProblemType(SLEPc.EPS.ProblemType.GHEP if st["type"] == "frequency" else SLEPc.EPS.ProblemType.GNHEP)
    eps_.setDimensions(nev + 4)
    eps_.setTarget(0.0)
    eps_.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_MAGNITUDE)
    st_ = eps_.getST()
    st_.setType("sinvert")
    st_.getKSP().setType("preonly")
    st_.getKSP().getPC().setType("lu")
    eps_.setTolerances(1e-12, 2000)
    eps_.solve()
    vals, vecs = [], []
    vr, vi = K.createVecs()
    for i in range(eps_.getConverged()):
        lam_ = eps_.getEigenpair(i, vr, vi)
        if abs(lam_.imag) > 1e-8 * max(abs(lam_.real), 1) or lam_.real <= 1e-9:
            continue
        vals.append(lam_.real)
        vecs.append(vr.array.copy())
    order = np.argsort(vals)[:nev]
    vals = np.array(vals)[order]
    modes = [_to_nodes(V, vecs[i], 3, X) for i in order]
    modes = np.array([m / (np.abs(m).max() or 1) for m in modes])
    if st["type"] == "frequency":
        out["freqs"] = np.sqrt(vals) / (2 * np.pi)
    else:
        out["factors"] = vals
    out["modes"] = modes
    np.savez_compressed(out_path, **out)


_SUB8 = ((0, 4, 6, 7), (1, 5, 4, 8), (2, 6, 5, 9), (3, 7, 8, 9),
         (4, 9, 5, 6), (4, 9, 6, 7), (4, 9, 7, 8), (4, 9, 8, 5))
_SUB4 = ((0, 3, 5), (1, 4, 3), (2, 5, 4), (3, 4, 5))
_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))


class _Brick20:
    """The 20-node brick, the element CalculiX uses (C3D20), on the mesher's 27-node bricks. Two solvers must get the same
    stress on the same mesh, at a clamped corner too, where the true one is infinite: with tetrahedra they do, because
    both have the same shape functions. Until 2026-12-28 bricks had 27 nodes here and 20 in CalculiX, which gives two
    different stresses there (10 % at the root of tests/bench_hex.py X1) though neither solver is wrong."""

    def __init__(self, hexes, ref):
        import basix
        on = np.abs(ref) > 0.5                                # which of its three coordinates are at +-1
        self.hexes, self.own = hexes, np.flatnonzero(on.sum(axis=1) >= 2)      # corners and middles of the edges
        self.rest = np.setdiff1d(np.arange(27), self.own)     # middles of the faces and of the brick
        self.at = np.sign(np.where(on, ref, 0.0))[self.own]
        self.N_rest = self.shapes(np.where(on, ref, 0.0)[self.rest])
        self.basix = basix

    def shapes(self, p):
        """The shape functions of the nodes `at` at the points p (n, 3) of the brick -1 ... 1: (n, 20)."""
        N = []
        for q in self.at:
            s = 1.0 + p * q
            if (q != 0).all():
                N.append(s.prod(axis=1) * ((p * q).sum(axis=1) - 2.0) / 8.0)
            else:
                k = int(np.flatnonzero(q == 0)[0])
                N.append((1.0 - p[:, k] ** 2) * np.delete(s, k, axis=1).prod(axis=1) / 4.0)
        return np.stack(N, axis=1)

    def fill(self, vals):
        """Nodal values with those at the middles of faces and bricks worked out from the 20 nodes around them."""
        out = np.array(vals, float)
        out[self.hexes[:, self.rest]] = np.einsum("xa,ma...->mx...", self.N_rest, out[self.hexes[:, self.own]])
        return out

    def element(self):
        """The same as a Basix element (one value per node, no unknowns on faces and in the brick)."""
        bx = self.basix
        cell = bx.CellType.hexahedron
        X, topo = bx.geometry(cell), bx.topology(cell)
        pts, w = bx.make_quadrature(cell, 6)
        P = bx.tabulate_polynomials(bx.PolynomialType.legendre, cell, 2, pts)               # orthonormal, (27, n)
        x = [[X[e].mean(axis=0)[None] for e in topo[d]] for d in (0, 1)] + [[np.zeros((0, 3))] * 6, [np.zeros((0, 3))]]
        one, none = np.ones((1, 1, 1, 1)), np.zeros((0, 1, 0, 1))
        return bx.ufl.custom_element(cell, (), (self.shapes(2.0 * pts - 1.0) * w[:, None]).T @ P.T, x,
                                     [[one] * 8, [one] * 12, [none] * 6, [none]], 0, bx.MapType.identity,
                                     bx.SobolevSpace.H1, False, 1, 2, bx.PolysetType.standard)


_BRICKS = {}                                               # id(V) -> (V, its _Brick20)


def phase_change(st, X, tets, tris, tri_face, out):
    """Transient conduction with melting / solidification, written for DOLFINx independently of the scikit-fem one:
    linear tetrahedra (each 10-node tet cut in 8 through its mid-side nodes), capacity and latent heat lumped by a
    vertex quadrature rule, liquid fraction a smooth step x^2 (3 - 2x) from the solidus to the liquidus, backward
    Euler, Newton's method with the Jacobian from UFL and a backtracking line search, a step split in two when it
    does not converge (down to 1/64). Fills out: temp, frames, times, liquid, liquid_frames, heat."""
    from mpi4py import MPI
    import basix.ufl
    import ufl
    from dolfinx import fem, mesh as dmesh
    from fenicsx_la import assemble_matrix, assemble_vector, set_bc, PETSc, BACKEND
    tab = np.load(st["_phase"])                                  # per original tet: k, rho cp, rho L, Ts, Tl, has
    if tets.shape[1] == 10:
        T4 = np.concatenate([tets[:, list(s)] for s in _SUB8])
        parent = np.tile(np.arange(len(tets)), len(_SUB8))
        mid = {}
        for k, (a, b) in enumerate(_EDGES):
            for x, y, m in zip(tets[:, a], tets[:, b], tets[:, 4 + k]):
                mid[(min(x, y), max(x, y))] = m
        t6 = np.array([(a, b, c, mid[(min(a, b), max(a, b))], mid[(min(b, c), max(b, c))], mid[(min(c, a), max(c, a))])
                       for a, b, c in tris[:, :3]], np.int64)
        t3 = np.concatenate([t6[:, list(s)] for s in _SUB4])
        f3 = np.tile(tri_face, len(_SUB4))
    else:
        T4, parent = tets[:, :4].copy(), np.arange(len(tets))
        t3, f3 = tris[:, :3], tri_face
    Xc = X[T4]
    neg = np.einsum("mi,mi->m", Xc[:, 1] - Xc[:, 0], np.cross(Xc[:, 2] - Xc[:, 0], Xc[:, 3] - Xc[:, 0])) < 0
    T4[neg] = T4[neg][:, [0, 2, 1, 3]]
    msh = dmesh.create_mesh(MPI.COMM_SELF, T4.astype(np.int64),
                            basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)), X)
    tdim = 3
    msh.topology.create_connectivity(tdim - 1, tdim)
    bfac = dmesh.exterior_facet_indices(msh.topology)
    idx = _facet_rows(msh, dmesh.entities_to_geometry(msh, tdim - 1, bfac)[:, :3], t3)     # by node ids
    tags = dmesh.meshtags(msh, tdim - 1, bfac, f3[idx].astype(np.int32))
    ds = ufl.Measure("ds", domain=msh, subdomain_data=tags)
    dx = ufl.Measure("dx", domain=msh)
    dxv = ufl.Measure("dx", domain=msh, metadata={"quadrature_rule": "vertex", "quadrature_degree": 1})
    ncell = msh.topology.index_map(tdim).size_local
    oci = np.asarray(msh.topology.original_cell_index)[:ncell]

    def dg0(col):
        V0 = fem.functionspace(msh, ("DG", 0))
        fn = fem.Function(V0)
        cd = np.asarray(V0.dofmap.list).reshape(-1)[:ncell]
        fn.x.array[cd] = tab[parent[oci], col]
        fn.x.scatter_forward()
        return fn
    k, rc, rl, Ts, Tl = (dg0(c) for c in range(5))
    V = fem.functionspace(msh, ("Lagrange", 1))
    T, T0, w = fem.Function(V), fem.Function(V), ufl.TestFunction(V)
    T0.x.array[:] = float(st["t_init"])

    def frac(u):
        x = ufl.max_value(0.0, ufl.min_value(1.0, (u - Ts) / ufl.max_value(Tl - Ts, 1e-9)))
        return x * x * (3.0 - 2.0 * x)
    dtc = fem.Constant(msh, PETSc.ScalarType(1.0))
    R = ((rc * (T - T0) + rl * (frac(T) - frac(T0))) / dtc * w * dxv
         + k * ufl.inner(ufl.grad(T), ufl.grad(w)) * dx)
    Rq = k * ufl.inner(ufl.grad(T), ufl.grad(w)) * dx                    # steady part, for the heat through faces
    bcs0, held, groups, Tval = [], [], [], {}

    def dsum(faces):
        return sum((ds(int(f)) for f in faces[1:]), ds(int(faces[0])))
    for ld in st["loads"]:
        if ld["kind"] == "temperature":
            fac = np.concatenate([tags.find(int(f)) for f in ld["faces"]])
            dofs = fem.locate_dofs_topological(V, tdim - 1, fac)
            bcs0.append(fem.dirichletbc(PETSc.ScalarType(0.0), dofs, V))
            held.append((dofs, float(ld["value"])))
            groups.append(dofs)
        elif ld["kind"] == "heat_flux":
            area = fem.assemble_scalar(fem.form(1.0 * dsum(ld["faces"])))
            R = R - (ld["value"] / area) * w * dsum(ld["faces"])
            Rq = Rq - (ld["value"] / area) * w * dsum(ld["faces"])
        elif ld["kind"] == "convection":
            h = ld["value"] * 1e-6
            R = R + h * (T - ld["value2"]) * w * dsum(ld["faces"])
            Rq = Rq + h * (T - ld["value2"]) * w * dsum(ld["faces"])
    if st.get("heat_source"):
        Qf = fem.Function(V)
        Qf.x.array[:] = _from_nodes(V, st["heat_source"], X)
        R = R - Qf * w * dxv
        Rq = Rq - Qf * w * dxv
    Rf = fem.form(R)
    Jf = fem.form(ufl.derivative(R, T, ufl.TrialFunction(V)))
    ksp = PETSc.KSP().create(MPI.COMM_SELF)
    if BACKEND == "SciPy":
        # Windows build (no PETSc): the Jacobian - lumped capacity and latent heat over dt plus conduction - is
        # symmetric positive definite and changes at every Newton step; conjugate gradients with a Jacobi
        # preconditioner avoid a SuperLU factorisation per step (600 steps of the Stefan benchmark ran over an hour)
        ksp.setType("cg")
        ksp.getPC().setType("jacobi")
        ksp.setTolerances(rtol=1e-12)
    else:
        ksp.setType("preonly")
        ksp.getPC().setType("lu")

    def apply_held(u):
        for dofs, val in held:
            u.x.array[dofs] = val

    def resid():
        b = assemble_vector(Rf)
        b.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        set_bc(b, bcs0)
        return b

    newton = [0]

    def step(dt, depth=0):
        """From T0 (start of the step) to T over dt; T0 is not changed."""
        dtc.value = dt
        T.x.array[:] = T0.x.array
        apply_held(T)
        b = resid()
        r_ref = max(b.norm(), 1e-30)
        for _it in range(30):
            A = assemble_matrix(Jf, bcs=bcs0)
            A.assemble()
            ksp.setOperators(A)
            du = b.duplicate()
            b.scale(-1.0)
            ksp.solve(b, du)
            r0 = b.norm()
            base = T.x.array.copy()
            a = 1.0
            for _ls in range(25):
                T.x.array[:] = base + a * du.array
                b = resid()
                if b.norm() <= (1.0 - 1e-4 * a) * r0:
                    break
                a *= 0.5
            newton[0] += 1
            if float(np.max(np.abs(a * du.array))) < 1e-6 and b.norm() < 1e-6 * r_ref:
                return True
        if depth >= 6:
            raise SystemExit("FEniCSx: the melting iterations did not converge, even in 1/64 steps")
        keep = T0.x.array.copy()
        step(dt / 2, depth + 1)
        T0.x.array[:] = T.x.array
        step(dt / 2, depth + 1)
        T0.x.array[:] = keep
        return True

    nst = max(int(st["n_steps"]), 1)
    dt = st["t_end"] / nst
    apply_held(T0)
    node_of = _node_maps(V, X)[0]                              # P1 dofs sit on the mesh nodes (by connectivity)
    lump = assemble_vector(fem.form(w * dxv)).array            # int phi_i (vertex rule)

    def liquid_nodes():
        fl = assemble_vector(fem.form(frac(T) * w * dxv)).array / np.maximum(lump, 1e-300)
        return fl[node_of]
    T.x.array[:] = T0.x.array
    every = max(nst // 60, 1)
    fr, lf, tm = [T.x.array[node_of].copy()], [liquid_nodes()], [0.0]
    for kk in range(1, nst + 1):
        step(dt)
        T0.x.array[:] = T.x.array
        if kk % every == 0 or kk == nst:
            fr.append(T.x.array[node_of].copy())
            lf.append(liquid_nodes())
            tm.append(kk * dt)
    print(f"phase change (DOLFINx, linear tets, vertex-lumped, Newton): {nst} steps, {newton[0]} Newton iterations",
          flush=True)
    rq = assemble_vector(fem.form(Rq)).array
    flows = [float(rq[g].sum()) for g in groups]           # K T - f at the held faces, as the steady path
    out.update(temp=T.x.array[node_of].copy(), frames=np.array(fr), times=np.array(tm), liquid=lf[-1],
               liquid_frames=np.array(lf), heat=_throughput(flows))
    out["solver"] = out["solver"] + " / linear tets (phase change)"


# ---------------------------------------------------------------------------------------------- harmonic response
# Written for DOLFINx / SLEPc on its own (no code shared with the scikit-fem or CalculiX paths); the sweep definition and
# the mode count rule are the study's (structural/harmonic.py), handed over by the Windows side as numbers.
_PEAK_T = (-6.0, -3.0, -2.0, -1.0, -0.5, -0.25, 0.25, 0.5, 1.0, 2.0, 3.0, 6.0)   # half-bandwidths around f_i


def _h_amp(U):
    """Largest |Re(U e^{i t})| over a cycle (half major axis of the traced ellipse), complex (..., 3) -> (...)."""
    p = np.sum(U.real ** 2, axis=-1)
    q = np.sum(U.imag ** 2, axis=-1)
    s = np.sum(U.real * U.imag, axis=-1)
    return np.sqrt(np.maximum(0.5 * (p + q) + np.hypot(0.5 * (p - q), s), 0.0))


def _h_psd(tab, f):
    """PSD table value at f: log-log straight lines between points (linear where f or S is 0), 0 outside."""
    S = np.zeros_like(f)
    for (fa, sa), (fb, sb) in zip(tab[:-1], tab[1:]):
        m = (f >= fa) & (f <= fb)
        if fb <= fa or not m.any():
            continue
        if fa > 0 and sa > 0 and sb > 0:
            S[m] = np.exp(np.log(sa) + (np.log(sb) - np.log(sa)) * (np.log(f[m]) - np.log(fa)) / (np.log(fb) - np.log(fa)))
        else:
            S[m] = sa + (sb - sa) * (f[m] - fa) / (fb - fa)
    return S


def _golden_max(fun, lo, hi, tol):
    """Maximum of a one-peaked function on [lo, hi] by golden-section search -> (x, fun(x))."""
    g = (np.sqrt(5.0) - 1.0) / 2.0
    c, d = hi - g * (hi - lo), lo + g * (hi - lo)
    fc, fd = fun(c), fun(d)
    while hi - lo > tol:
        if fc > fd:
            hi, d, fd = d, c, fc
            c = hi - g * (hi - lo)
            fc = fun(c)
        else:
            lo, c, fc = c, d, fd
            d = lo + g * (hi - lo)
            fd = fun(d)
    x = 0.5 * (lo + hi)
    return x, fun(x)


def harmonic(st, msh, V, a, Lf, bcs, rho, X, out):
    """Harmonic response by modal superposition with modal damping: SLEPc shift-invert (target 0) on K, M with the
    fixtures as identity rows in K and zero rows in M (they never enter the spectrum near 0), every mode scaled to
    phi^T M phi = 1, generalised forces phi^T f, u(W) = sum_i phi_i phi_i^T f / (w_i^2 - W^2 + 2 i zeta w_i W) on the
    sweep (user points, the natural frequencies inside it and points around them), the peak refined by golden section,
    the complex field at the peak and, with a PSD, the random response (dense integration of |H|^2 S)."""
    from mpi4py import MPI
    import ufl
    from dolfinx import fem
    from fenicsx_la import SLEPc, PETSc, assemble_matrix, assemble_vector, set_bc
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    K = assemble_matrix(fem.form(a), bcs=bcs, diag=1.0)
    K.assemble()
    M = assemble_matrix(fem.form(rho * ufl.inner(u, v) * ufl.dx), bcs=bcs, diag=0.0)
    M.assemble()
    fvec = assemble_vector(fem.form(Lf))
    fvec.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
    set_bc(fvec, bcs)
    F = fvec.array.copy()
    fixed, cut, nmin, nmax = (float(x) for x in st["_rule"])
    fixed, nmin, nmax = int(fixed), int(nmin), int(nmax)
    k = fixed or 20
    while True:
        e = SLEPc.EPS().create(MPI.COMM_SELF)
        e.setOperators(K, M)
        e.setProblemType(SLEPc.EPS.ProblemType.GHEP)
        e.setDimensions(k + 4)
        e.setTarget(0.0)
        e.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_MAGNITUDE)
        sti = e.getST()
        sti.setType("sinvert")
        sti.getKSP().setType("preonly")
        sti.getKSP().getPC().setType("lu")
        e.setTolerances(1e-12, 2000)
        e.solve()
        vals, vecs = [], []
        vr, vi = K.createVecs()
        for i in range(e.getConverged()):
            lam_ = e.getEigenpair(i, vr, vi)
            if abs(lam_.imag) > 1e-8 * max(abs(lam_.real), 1.0) or lam_.real <= 1e-9 or lam_.real > 1e30:
                continue
            vals.append(lam_.real)
            vecs.append(vr.array.copy())
        e.destroy()
        o = np.argsort(vals)[:k]
        lam = np.array(vals)[o]
        Phi = np.array([vecs[j] for j in o]).T                          # (dofs, k)
        fr = np.sqrt(lam) / (2.0 * np.pi)
        if fixed:
            n, more = min(fixed, len(fr)), len(fr) < fixed
        else:
            below = int(np.sum(fr <= cut))
            more = below == len(fr) and len(fr) < nmax
            n = min(max(below, nmin), nmax, len(fr))
        if not more or k >= (fixed or nmax):
            break
        k = min(2 * k, nmax)
    lam, Phi, fr = lam[:n], Phi[:, :n], fr[:n]
    xv, yv = M.createVecRight(), M.createVecLeft()
    for j in range(n):                                                  # phi^T M phi = 1
        xv.array[:] = Phi[:, j]
        M.mult(xv, yv)
        Phi[:, j] /= np.sqrt(float(Phi[:, j] @ yv.array))
    w = np.sqrt(lam)
    gam = Phi.T @ F
    idx = _node_maps(V, X)[0]                                          # the dof block of every mesh node
    probe = int(st["_probe"])
    php = Phi.reshape(-1, 3, n)[idx[probe]].T                         # (n, 3): x, y, z of every mode at the probe
    z = float(st["harm_zeta"])

    def H(fq):
        om = 2.0 * np.pi * np.asarray(fq, float).reshape(-1, 1)
        return (gam.reshape(1, -1) / (w.reshape(1, -1) ** 2 - om ** 2 + 2j * z * w.reshape(1, -1) * om)) @ php
    f0, f1 = float(st["f_start"]), float(st["f_end"])
    pts = [np.linspace(f0, f1, max(int(st["n_freq"]), 2))]
    for fi in fr:
        if f0 <= fi <= f1:
            pts += [[fi], fi * (1.0 + z * np.array(_PEAK_T))]
    g = np.unique(np.concatenate(pts))
    g = g[(g >= f0) & (g <= f1)]
    amp = _h_amp(H(g))
    kk = int(np.argmax(amp))
    lo, hi = g[max(kk - 1, 0)], g[min(kk + 1, len(g) - 1)]
    fpk, apk = (float(g[kk]), float(amp[kk]))
    if hi > lo:
        xg, ag = _golden_max(lambda f_: float(_h_amp(H([f_]))[0]), lo, hi, 1e-10 * max(hi, 1.0))
        if ag >= apk:
            fpk, apk = xg, ag
    g = np.unique(np.append(g, fpk))
    om = 2.0 * np.pi * fpk
    xc = Phi @ (gam / (w ** 2 - om ** 2 + 2j * z * w * om))
    field = xc.reshape(-1, 3)[idx]
    out.update(freqs=fr, h_f=g, h_u=H(g), h_peak=np.array([fpk, apk]), h_field=field, h_probe=np.array([probe]),
               h_nat=fr)
    if st.get("harm_psd"):
        tab = np.asarray(st["harm_psd"], float).reshape(-1, 2)
        fa, fb = float(tab[0, 0]), float(tab[-1, 0])
        th = np.linspace(-1.53, 1.53, 301)
        gp = [np.linspace(fa, fb, 4001), tab[:, 0]] + ([np.geomspace(max(fa, 1e-4 * fb), fb, 2001)] if fb > 0 else [])
        gp += [fi * (1.0 + z * np.tan(th)) for fi in fr if fa - 30 * z * fi <= fi <= fb + 30 * z * fi]
        gp = np.unique(np.concatenate(gp))
        gp = gp[(gp >= fa) & (gp <= fb)]
        su = np.sum(np.abs(H(gp)) ** 2, axis=1) * _h_psd(tab, gp)
        kp = int(np.argmax(su))
        out.update(psd_f=gp, psd_u=su, psd_rms=np.array([np.sqrt(max(float(np.trapezoid(su, gp)), 0.0))]),
                   psd_peak=np.array([gp[kp], su[kp]]))
    out["notes"] = np.array([f"FEniCSx: {n} modes ({fr[0]:.5g} to {fr[-1]:.5g} Hz, SLEPc), damping ratio {z:g} in "
                             "every mode, modal superposition."])


def spectrum(st, msh, V, a, bcs, bdofs, rho, X, out):
    """Response spectrum, FEniCSx's own side (no code shared with scikit-fem or CalculiX): SLEPc shift-invert modes
    (fixtures as identity rows in K, zero rows in M), each scaled to phi^T M phi = 1; participation factors along X, Y,
    Z, Gamma = phi^T (M0 r) with M0 the mass matrix assembled WITHOUT the fixtures (the free dofs' coupling to the moving
    base) and r the rigid translation; effective masses Gamma^2; total mass r^T M0 r; support reaction of every mode
    shape (K0 phi summed over the held dofs, K0 without fixtures); static field under a unit base acceleration
    (K u = M0 r on the free dofs) and its reaction - for the missing mass. The mode count rule is the study's
    (structural/spectrum.py), handed over as numbers."""
    from mpi4py import MPI
    import ufl
    from dolfinx import fem
    from fenicsx_la import SLEPc, PETSc, assemble_matrix
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    mform = rho * ufl.inner(u, v) * ufl.dx
    K = assemble_matrix(fem.form(a), bcs=bcs, diag=1.0)
    K.assemble()
    M = assemble_matrix(fem.form(mform), bcs=bcs, diag=0.0)
    M.assemble()
    K0 = assemble_matrix(fem.form(a))
    K0.assemble()
    M0 = assemble_matrix(fem.form(mform))
    M0.assemble()
    fixed, cut, nmin, nmax = (float(x) for x in st["_rule"])
    fixed, nmin, nmax = int(fixed), int(nmin), int(nmax)
    k = fixed or 20
    while True:
        e = SLEPc.EPS().create(MPI.COMM_SELF)
        e.setOperators(K, M)
        e.setProblemType(SLEPc.EPS.ProblemType.GHEP)
        e.setDimensions(k + 4)
        e.setTarget(0.0)
        e.setWhichEigenpairs(SLEPc.EPS.Which.TARGET_MAGNITUDE)
        sti = e.getST()
        sti.setType("sinvert")
        sti.getKSP().setType("preonly")
        sti.getKSP().getPC().setType("lu")
        e.setTolerances(1e-12, 2000)
        e.solve()
        vals, vecs = [], []
        vr, vi = K.createVecs()
        for i in range(e.getConverged()):
            lam_ = e.getEigenpair(i, vr, vi)
            if abs(lam_.imag) > 1e-8 * max(abs(lam_.real), 1.0) or lam_.real <= 1e-9 or lam_.real > 1e30:
                continue
            vals.append(lam_.real)
            vecs.append(vr.array.copy())
        e.destroy()
        o = np.argsort(vals)[:k]
        lam = np.array(vals)[o]
        Phi = np.array([vecs[j] for j in o]).T
        fr = np.sqrt(lam) / (2.0 * np.pi)
        if fixed:
            n, more = min(fixed, len(fr)), len(fr) < fixed
        else:
            below = int(np.sum(fr <= cut))
            more = below == len(fr) and len(fr) < nmax
            n = min(max(below, nmin), nmax, len(fr))
        if not more or k >= (fixed or nmax):
            break
        k = min(2 * k, nmax)
    lam, Phi, fr = lam[:n], Phi[:, :n], fr[:n]

    def mult(A, x):
        xv, yv = A.createVecRight(), A.createVecLeft()
        xv.array[:] = x
        A.mult(xv, yv)
        return yv.array.copy()
    for j in range(n):                                                  # phi^T M phi = 1
        Phi[:, j] /= np.sqrt(float(Phi[:, j] @ mult(M, Phi[:, j])))
    ndof = Phi.shape[0]
    held_c = [np.zeros(0, np.int64)] * 3
    for c, dofs in bdofs:
        held_c[c] = np.union1d(held_c[c], np.asarray(dofs, np.int64).ravel())
    held = np.unique(np.concatenate(held_c))
    free = np.ones(ndof, bool)
    free[held] = False
    Mr = []
    for c in range(3):
        rv = np.zeros(ndof)
        rv[c::3] = 1.0                                                  # blocked space: dof = 3 x node + component
        Mr.append(mult(M0, rv))
    Mr = np.array(Mr)
    mtot = np.array([float(Mr[c][c::3].sum()) for c in range(3)])       # r^T M0 r
    gam = Phi.T @ (Mr * free[None, :]).T                                # (n, 3); Phi is 0 at the held dofs

    def reaction(x):
        kr = mult(K0, x)
        return np.array([kr[held_c[c]].sum() for c in range(3)])
    idx = _node_maps(V, X)[0]                                          # the dof block of every mesh node
    phis = np.array([Phi[:, j].reshape(-1, 3)[idx] for j in range(n)])
    react = np.array([reaction(Phi[:, j]) for j in range(n)])
    ksp = PETSc.KSP().create(MPI.COMM_SELF)
    ksp.setOperators(K)
    ksp.setType("preonly")
    ksp.getPC().setType("lu")
    stat, sreact = [], []
    for c in range(3):
        bv, xv = K.createVecs()
        bv.array[:] = Mr[c] * free                                      # held dofs: 0 (identity rows of K)
        ksp.solve(bv, xv)
        x = xv.array.copy()
        stat.append(x.reshape(-1, 3)[idx])
        sreact.append(reaction(x))
    ksp.destroy()
    out.update(freqs=fr, rs_f=fr, rs_phi=phis, rs_gam=gam, rs_meff=gam ** 2, rs_mtot=mtot, rs_react=react,
               rs_static=np.array(stat), rs_sreact=np.array(sreact))
    out["notes"] = np.array([f"FEniCSx: {n} modes ({fr[0]:.5g} to {fr[-1]:.5g} Hz, SLEPc); participation factors "
                             "phi^T M r with its consistent mass matrix."])


def _throughput(flows):
    """Heat (current, charge) through the held faces from their net flows (+ = into the body): what enters through
    them or, when none takes heat in (every held face a sink: a flux load in, one face held), what leaves - as
    common.throughput in the other adapters. The entering sum alone gave 0 W there (review 2026-12-24)."""
    p = sum(x for x in flows if x > 0)
    n = -sum(x for x in flows if x < 0)
    return float(p if p > 1e-9 * max(p, n) else n)


def _facet_rows(msh, f2g, ours):
    """Row of `ours` (our boundary triangles / quads by their corner node ids) for every facet given by its corner
    geometry nodes f2g, matched by node ids (msh.geometry.input_global_indices = our node of each geometry node). By
    ids, not by centroids: the two faces of a crack and the two sides of a split interface lie on top of each other,
    and a centroid match gave both of them one side's face (review 2026-12-24)."""
    igi = np.asarray(msh.geometry.input_global_indices, np.int64)
    key = {r: i for i, r in enumerate(map(tuple, np.sort(np.asarray(ours, np.int64), axis=1).tolist()))}
    rows = np.array([key.get(r, -1) for r in map(tuple, np.sort(igi[np.asarray(f2g)], axis=1).tolist())], np.int64)
    if (rows < 0).any():
        raise SystemExit(f"facet/face matching failed ({int((rows < 0).sum())} boundary facets are on no face)")
    return rows


def _geo_dofmap(msh):
    """The geometry dofmap (cells x nodes): dofmaps[0] in DOLFINx 0.11 (dofmap is deprecated there), dofmap before."""
    g = msh.geometry
    dms = getattr(g, "dofmaps", None)
    if dms is not None:
        return np.asarray(dms(0) if callable(dms) else dms[0])
    return np.asarray(g.dofmap)


_MAPS = {}                                                 # id(V) -> (V, node -> dof block, dof block -> node)


def _node_maps(V, X):
    """(the dof block of V on every node of our mesh (row of X), the node of every dof block or -1), from the cell
    connectivity: cell c's geometry nodes are our nodes input_global_indices[geometry dofmap[c]], and a Lagrange space
    numbers its cell dofs in the geometry's local order (vertices first: a space of higher degree than the geometry
    starts with them). Two nodes at one place - the faces of a crack, the sides of a split interface - keep their own
    dofs; the nearest-coordinate match used before gave both one side's value (review 2026-12-24: no crack opening,
    one side's temperature on both sides of an insulated interface). Checked against the dof coordinates."""
    hit = _MAPS.get(id(V))
    if hit is not None and hit[0] is V and len(hit[1]) == len(X):
        return hit[1], hit[2]
    msh = V.mesh
    geo = _geo_dofmap(msh)
    igi = np.asarray(msh.geometry.input_global_indices, np.int64)
    cd = np.asarray(V.dofmap.list)
    k = min(geo.shape[1], cd.shape[1])
    nodes, dofs = igi[geo[:, :k]].ravel(), cd[:, :k].ravel()
    n2d = np.full(len(X), -1, np.int64)
    n2d[nodes] = dofs
    im = V.dofmap.index_map
    d2n = np.full(im.size_local + im.num_ghosts, -1, np.int64)
    d2n[dofs] = nodes
    coords = V.tabulate_dof_coordinates()
    miss = n2d < 0
    if miss.any():                 # a node on no cell (none in our meshes): the dof at its place, checked below
        from scipy.spatial import cKDTree
        n2d[miss] = cKDTree(coords).query(X[miss])[1]
    if float(np.abs(coords[n2d] - X).max()) > 1e-6 * float(np.linalg.norm(X.max(0) - X.min(0))):
        raise SystemExit("dof/node matching failed")
    _MAPS[id(V)] = (V, n2d, d2n)
    return n2d, d2n


def _to_nodes(V, arr, comps, X):
    """Values at our mesh nodes: the dof on each node (_node_maps, by the cell connectivity)."""
    a = np.asarray(arr).reshape(-1, comps) if comps > 1 else np.asarray(arr)
    hit = _BRICKS.get(id(V))
    if hit is not None and hit[0] is V:
        geo, cd = _geo_dofmap(V.mesh), np.asarray(V.dofmap.list)          # (corners and edges first in both)
        full = np.zeros((len(X),) + a.shape[1:])
        full[np.asarray(V.mesh.geometry.input_global_indices, np.int64)[geo[:, :20]]] = a[cd]
        return hit[1].fill(full)
    return a[_node_maps(V, X)[0]]


def _from_nodes(V, vals, X):
    """A nodal array of our mesh as the dof values of the scalar space V: every dof takes its own node's value."""
    d2n = _node_maps(V, X)[1]
    if (d2n < 0).any():
        raise SystemExit("dof/node matching failed (a dof on no mesh node)")
    return np.asarray(vals, float)[d2n]


if __name__ == "__main__":
    main(*sys.argv[1:4])
