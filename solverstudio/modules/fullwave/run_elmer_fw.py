"""Elmer full-wave adapter: ElmerSolver's VectorHelmholtz module (Nedelec edge elements, quadratic approximation, Piola
transform; CSC Elmer 26.1 Windows build, native) on the study's mesh.

Elmer is given exactly what an Elmer user would write: its mesh files, one solver input file per frequency and
excitation with the materials (Relative Permittivity [im], Relative Reluctivity), the perfectly conducting faces
(E re {e} = E im {e} = 0), the Robin faces (Electric Robin Coefficient [im]: ports, the absorbing boundary, metals by
their surface impedance) and the excitations (Magnetic Boundary Load 1..3 [Im] as MATC expressions of the
coordinates). Units: Permeability / Permittivity of Vacuum = 1, Angular Frequency = k0 (1/mm), so Elmer's equation is
the same normalised one as FEniCSx's (fx_fullwave.py). VectorHelmholtzCalcFields gives the nodal E and H (= Hn,
eta0 H, in these units); the S-parameters, far field, RCS and Q are computed from them by fullwave.evaluate.

Eigenmodes (closed cavities): Eigen Analysis with the Lagrange-multiplier (Kikuchi) form, which removes the
gradient null space; eigenvalue = k0^2.
"""
from __future__ import annotations

import glob
import os
import re
import subprocess
import sys

import numpy as np

from . import fw_core as core

NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0


EIG_NULL = 1e-4               # x the shift: below it an eigenvalue k^2 is the null space (a gradient field), not a mode


def _num(x):
    return f"{float(x):.15g}"


def _write_mesh(mesh, groups, folder):
    from ..structural.run_elmer import write_mesh
    write_mesh(None, mesh, groups, folder, single=False)


MAX_ITER = 6000              # iterative driven solves: the iteration limit (not converged -> the run stops)
def n_dofs(mesh):
    """Unknowns of Elmer's quadratic edge elements on the mesh: 2 per edge + 2 per triangular face (20 per
    tetrahedron) - the same space as FEniCSx's N1curl degree 2 (before the conductor dofs are removed)."""
    T = np.sort(np.asarray(mesh.tets)[:, :4], axis=1).astype(np.int64)
    n = int(T.max()) + 1
    e = np.concatenate([T[:, [i, j]] for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))])
    f = np.concatenate([T[:, list(c)] for c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))])
    ne = len(np.unique(e[:, 0] * n + e[:, 1]))
    nf = len(np.unique((f[:, 0] * n + f[:, 1]) * n + f[:, 2]))
    return 2 * ne + 2 * nf


ITER_BYTES_PER_DOF = 6.2e3   # measured: ElmerSolver peaked at 0.23 GB on 37,256 unknowns (iterative, 2026-12-14)


def memory_need(nd):
    """Bytes ElmerSolver needs for one iterative driven solve of nd unknowns: the measured peak per unknown
    (matrix of the real 2 nd x 2 nd system, its ILU1 factors, the Krylov vectors, mesh and output), doubled for
    margin. (The direct solver's need depends on the fill of the factors, not on nd alone - it is not estimated;
    an out-of-memory stop of UMFPack is reported in plain words by _run.)"""
    return 2.0 * ITER_BYTES_PER_DOF * nd + 100e6


def choose_linear(prob, nd, log=None):
    """The linear solver of the driven solves. Open studies (an absorbing sphere): iterative - BiCGStab(l) with the
    damped ILU1 preconditioner solved a ka = 1 sphere of 37,256 unknowns in 41 iterations / 13 s where UMFPack took
    308 s, and UMFPack ran out of memory on 51,908 (bench S1, 2026-12-14); closed guides and cavities: UMFPack (the
    ILU iterations were slow there, see _sif). Open studies with a port (antennas: thin wires, where the iterations
    stall and UMFPack is too small): "outside", Elmer's equations solved by elmer_direct.py. Iterative runs are checked against the free memory first (a
    RuntimeError in plain words instead of a crash)."""
    spec = os.environ.get("ELMER_FW_LINEAR", "auto")
    if spec == "auto":
        spec = "iter" if prob.get("open") else "direct"
        if spec == "iter" and prob.get("ports"):
            from ...core import native
            spec = "outside" if native.python() else "iter"
    if spec not in ("direct", "outside"):
        need = memory_need(nd)
        have = free_memory()
        if have is not None and need > have:
            raise RuntimeError(f"Elmer: this mesh has {nd:,} unknowns and needs about {need / 1e9:.1f} GB of "
                               f"memory, but only {have / 1e9:.1f} GB is free - close other programs or use fewer "
                               "elements per wavelength (Elmer was not started).")
    if log:
        log(f"  Elmer: {nd:,} unknowns, " + ({"direct": "direct (UMFPack)", "outside": "direct (Elmer's equations, SuperLU)"}
                                             .get(spec, "iterative (BiCGStab(l), damped ILU1)")))
    return spec


def free_memory():
    try:
        import psutil
        return float(psutil.virtual_memory().available)
    except Exception:  # noqa: BLE001
        return None


def _iter_lines(spec):
    """Iterative settings of a driven solve - BiCGStab(l) with ILU and the 'damped' preconditioner Elmer documents
    for the vector Helmholtz equation (the ILU of the matrix with a complex shift of the mass term: Preconditioning
    Damp Coefficient im = -1, mass-proportional; Elmer's VectorHelmholtzWaveguide test case,
    docs/research_fullwave.md). spec 'iter[:<method>:<precond>:<damp im>:<degree>]' (developer overrides)."""
    p = (spec.split(":") + [""] * 5)[:5]
    meth = p[1] or "BiCGStabl"
    pre = p[2] or "ILU1"
    damp = p[3] or "-1"
    deg = p[4] or "4"
    L = ['  Linear System Symmetric = False', '  Linear System Scaling = True',
         '  Linear System Solver = Iterative', f'  Linear System Iterative Method = {meth}',
         f'  BiCGstabl polynomial degree = {deg}', '  Linear System GCR Restart = 200',
         f'  Linear System Preconditioning = {pre}', '  Linear System ILUT Tolerance = 3e-3',
         f'  Linear System Max Iterations = {MAX_ITER}', '  Linear System Convergence Tolerance = 1.0e-9',
         '  Linear System Residual Output = 25', '  Linear System Abort Not Converged = True']
    if damp != "none":
        L += ['  Linear System Preconditioning Damp Coefficient = Real 0.0',
              f'  Linear System Preconditioning Damp Coefficient im = Real {damp}',
              '  Mass-proportional Damping = True']
    return L


def _sif(prob, mesh, i_f, exc, eigen, groups, roles, name, quad=True, k_at=None, J=None, linear="direct"):
    """One ElmerSolver input. i_f: index of the sweep frequency; eigen: the eigen settings (lossless: metal walls are
    held as perfect conductors - Elmer's eigen solver takes Dirichlet and natural conditions only); k_at: a driven
    solve at this wavenumber instead (permittivities and wall impedances evaluated there); J: MATC expressions of
    a body current density (the source of the resonance fit)."""
    from .fullwave import eps_complex, surface_B
    k0 = float(k_at) if k_at is not None else (float(prob["k0"][i_f]) if not eigen else 1.0)
    pw = next((t["pw"] for t in (exc or {}).get("terms", []) if t["kind"] == "plane"), None)
    inc = core.plane_inc_expr(pw, k0) if pw is not None else None     # (re[3], im[3]) of Einc
    bodyJ = {}                                    # Elmer body number -> (re[3], im[3]) MATC current density
    if J:
        bodyJ = {bi + 1: (list(J), ["0"] * 3) for bi in range(len(mesh.bodies))}
    L = ['Header', '  Mesh DB "." "mesh"', f'  Results Directory "{name}"', 'End', '',
         'Simulation'] + {
        "export": [f'  Output File = "{name}_x.result"', '  Output Intervals = 1'],
        "restart": [f'  Restart File = "{name}_in.result"', '  Restart Position = 0']}.get(linear, []) + [
         '  Max Output Level = 5', '  Coordinate System = Cartesian 3D',
         '  Simulation Type = Steady State', '  Steady State Max Iterations = 1', 'End', '',
         'Constants', '  Permeability of Vacuum = Real 1.0', '  Permittivity of Vacuum = Real 1.0', 'End', '']
    for bi, b in enumerate(mesh.bodies):
        reg = prob["regions"][str(int(b))]
        if k_at is not None:
            ec = eps_complex({"eps_r": reg["eps_r"], "tan_d": reg.get("tan_d", 0.0)}, k_at)
            e = [ec.real, ec.imag]
        elif eigen:
            e = [reg["eps_r"], 0.0]
        else:
            e = reg["eps"][i_f]
        if inc is not None and abs(complex(*e) - 1.0) > 1e-14:
            # scattered-field formulation: a dielectric carries iw J = k0^2 (eps - 1) Einc, J = -i k0 (eps - 1) Einc
            cr, ci = e[0] - 1.0, e[1]
            ph_c, ph_s = inc[2], inc[3]               # cos(phase), sin(phase) expressions; p = inc[4]
            pv = inc[4]
            bodyJ[bi + 1] = ([f"({_num(k0 * pv[c])})*(({_num(ci)})*{ph_c}+({_num(cr)})*{ph_s})" for c in range(3)],
                             [f"({_num(k0 * pv[c])})*(({_num(ci)})*{ph_s}-({_num(cr)})*{ph_c})" for c in range(3)])
        L += [f'Body {bi + 1}', '  Equation = 1', f'  Material = {bi + 1}'] + \
             ([f'  Body Force = {bi + 1}'] if (bi + 1) in bodyJ else []) + ['End', '',
              f'Material {bi + 1}', f'  Relative Permittivity = Real {_num(e[0])}']
        if abs(e[1]) > 0:
            L += [f'  Relative Permittivity im = Real {_num(e[1])}']
        if abs(float(reg.get("mu", 1.0)) - 1.0) > 0:
            L += [f'  Relative Reluctivity = Real {_num(1.0 / float(reg["mu"]))}']
        L += ['End', '']
    for bf, (jr, ji) in bodyJ.items():
        L += [f'Body Force {bf}']
        for c in range(3):
            L += [f'  Current Density {c + 1} = Variable Coordinate 1, Coordinate 2, Coordinate 3',
                  f'    Real MATC "{jr[c]}"']
            if ji[c] != "0":
                L += [f'  Current Density Im {c + 1} = Variable Coordinate 1, Coordinate 2, Coordinate 3',
                      f'    Real MATC "{ji[c]}"']
        L += ['End', '']
    L += ['Equation 1', '  Active Solvers(3) = 1 2 3'] + ([] if eigen else [f'  Angular Frequency = Real {_num(k0)}'])
    L += ['End', '',
          'Solver 1', '  Equation = "VectorHelmholtz"', '  Procedure = "VectorHelmholtz" "VectorHelmholtzSolver"',
          '  Use Piola Transform = True']
    if quad:
        L += ['  Quadratic Approximation = True']
    if eigen:
        # (this Elmer build's VectorHelmholtz has no 'Use Lagrange Multiplier': the gradient null space stays at
        # k0^2 = 0 and comes back with the modes near the shift - asked for generously and filtered out below)
        L += ['  Eigen Analysis = True',
              f'  Eigen System Values = {int(eigen["n"]) + 24}', '  Eigen System Convergence Tolerance = 1.0e-10',
              '  Eigen System Select = smallest magnitude',
              f'  Eigen System Shift = {_num(1.6 * eigen["shift"] / 0.7)}', '  Eigen System Max Iterations = 3000',
              '  Linear System Solver = Direct', '  Linear System Direct Method = UMFPack']
    elif linear == "direct":
        # UMFPack (direct): BiCGStab(l) with ILU0-2 took 225 iterations / 47 s on a 1,154-element guide that UMFPack
        # solves in under 3 s, and ILU1 had not converged after 3 minutes on 1,867 elements (2026-12-13)
        L += ['  Linear System Symmetric = False',
              '  Linear System Solver = Direct', '  Linear System Direct Method = UMFPack']
    elif linear == "export":
        # elmer_direct.py solves the system: Elmer writes it, with one token iteration of its own
        L += ['  Variable Output = Logical True', '  Linear System Save = Logical True',
              f'  Linear System Save Prefix = String "{name}_sys"',
              '  Linear System Solver = Iterative', '  Linear System Iterative Method = BiCGStab',
              '  Linear System Preconditioning = Diagonal', '  Linear System Max Iterations = 1',
              '  Linear System Convergence Tolerance = 1.0e-9', '  Linear System Abort Not Converged = False']
    elif linear == "restart":
        L += ['  Variable Output = Logical True', '  Exec Solver = Never']
    else:
        L += _iter_lines(linear)
    L += ['  Steady State Convergence Tolerance = 1e-9', '  Solver Timing = True', 'End', '',
          'Solver 2', '  Equation = "calcfields"', '  Procedure = "VectorHelmholtz" "VectorHelmholtzCalcFields"',
          *(['  Exec Solver = Never'] if linear == "export" else []),
          '  Calculate Elemental Fields = False', '  Calculate Nodal Fields = True',
          '  Calculate Electric field = True',
          # (eigen: H = curl E / (i omega) with omega = sqrt of each eigenvalue - NaN for the null space; H of the
          # eigenmodes is computed from E by fullwave.evaluate instead, for both solvers)
          f'  Calculate Magnetic Field Strength = {"False" if eigen else "True"}']
    # the nodal projections are 12 mass-matrix solves (re / im of 3 + 3 components): conjugate gradients (the mass
    # matrix is well conditioned); eigen runs: UMFPack (the null-space modes made CG diverge)
    L += (['  Linear System Solver = Direct', '  Linear System Direct Method = UMFPack'] if eigen else
          ['  Linear System Solver = Iterative', '  Linear System Iterative Method = CG',
           '  Linear System Preconditioning = Diagonal', '  Linear System Max Iterations = 10000',
           '  Linear System Convergence Tolerance = 1.0e-12', '  Linear System Abort Not Converged = True'])
    L += ['  Steady State Convergence Tolerance = 1', '  Solver Timing = True', 'End', '',
          'Solver 3', '  Equation = "result output"', '  Procedure = "ResultOutputSolve" "ResultOutputSolver"',
          *(['  Exec Solver = Never'] if linear == "export" else []),
          '  Output File Name = case', '  Vtu Format = True', '  Ascii Output = True', '  Save Geometry Ids = True']
    if eigen:
        L += ['  Eigen Analysis = True']
    L += ['End', '']
    for g, (kind, item) in enumerate(roles):
        L += [f'Boundary Condition {g + 1}', f'  Target Boundaries(1) = {g + 1}']
        if kind == "pec" and inc is not None:
            # scattered field on a perfect conductor: Es_t = -Einc_t (Elmer takes the tangential part of the vector)
            for c in range(3):
                L += [f'  E re {{e}} {c + 1} = Variable Coordinate 1, Coordinate 2, Coordinate 3',
                      f'    Real MATC "-({inc[0][c]})"',
                      f'  E im {{e}} {c + 1} = Variable Coordinate 1, Coordinate 2, Coordinate 3',
                      f'    Real MATC "-({inc[1][c]})"']
        elif kind == "pec" or (eigen and item.get("kind") == "metal"):
            L += ['  E re {e} = Real 0', '  E im {e} = Real 0']
        else:
            if k_at is not None and item.get("kind") == "metal":
                b_ = surface_B(item["sigma"], k_at)
                B = [b_.real, b_.imag]
            else:
                B = item["B"][i_f if not eigen else 0]
            L += [f'  Electric Robin Coefficient = Real {_num(B[0])}',
                  f'  Electric Robin Coefficient im = Real {_num(B[1])}']
            # this excitation's loads on these faces
            for term in (exc or {}).get("terms", []):
                if term["kind"] != "port" or sorted(term["faces"]) != sorted(item["faces"]):
                    continue
                a = complex(*term["amp"][i_f])
                ex = core.mode_expr(term["port"])
                re_ = [f"({_num(a.real)})*({e})" for e in ex]
                im_ = [f"({_num(a.imag)})*({e})" for e in ex]
                for c in range(3):
                    L += [f'  Magnetic Boundary Load {c + 1} = Variable Coordinate 1, Coordinate 2, Coordinate 3',
                          f'    Real MATC "{re_[c]}"',
                          f'  Magnetic Boundary Load Im {c + 1} = Variable Coordinate 1, Coordinate 2, Coordinate 3',
                          f'    Real MATC "{im_[c]}"']
        L += ['End', '']
    return "\n".join(L) + "\n"


def _run(exe, sif_name, wd, log=None):
    from ...core import runctl
    env = dict(os.environ, ELMER_HOME=os.path.dirname(os.path.dirname(exe)), OMP_NUM_THREADS="1")
    env["PATH"] = os.path.dirname(exe) + os.pathsep + env.get("PATH", "")
    p = runctl.run([exe, sif_name], capture_output=True, text=True, creationflags=NOWIN, env=env, cwd=wd,
                   errors="replace")
    txt = (p.stdout or "") + "\n" + (p.stderr or "")
    with open(os.path.join(wd, sif_name.replace(".sif", ".log")), "w", encoding="utf-8") as fh:
        fh.write(txt)
    bad = [l for l in txt.splitlines() if "ERROR" in l.upper() and "ERROR CODE: 0" not in l.upper()]
    if p.returncode != 0 or bad:
        if "umf4" in txt:
            raise RuntimeError("Elmer: the direct solver (UMFPack) ran out of memory on this mesh (" +
                               " | ".join(bad[-2:]) + ") - use fewer elements per wavelength.")
        if re.search(r"did not converge|diverged|failed convergence|numerical error", txt, re.I):
            raise RuntimeError(f"Elmer: the iterative solver did not converge within {MAX_ITER} iterations "
                               "(no result from Elmer: the study is not cross-checked) - " + " | ".join(bad[-2:]))
        raise RuntimeError("ElmerSolver (VectorHelmholtz) failed: " + " | ".join((bad or txt.splitlines())[-4:]))
    return txt


def _solve_outside(wd, name, log=None):
    """elmer_direct.py on the system Elmer wrote, in the FEniCSx environment's Python (it has SciPy)."""
    from ...core import native
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "elmer_direct.py")
    r = native.run_python(script, [wd, name], cwd=wd, extra_env={"OMP_NUM_THREADS": "4"})
    txt = (r.stdout or "") + "\n" + (r.stderr or "")
    with open(os.path.join(wd, name + "_direct.log"), "w", encoding="utf-8") as fh:
        fh.write(txt)
    for f in glob.glob(os.path.join(wd, name + "_sys_*.dat")):           # hundreds of MB
        os.remove(f)
    if r.returncode != 0:
        why = [l for l in txt.splitlines() if l.startswith("ERROR")] or txt.strip().splitlines()[-2:]
        raise RuntimeError("Elmer: its equations could not be solved directly - " + " | ".join(why))
    if log:
        for l in (r.stdout or "").splitlines():
            log("  Elmer: " + l)


def read_vtu_ascii(path):
    """Points and point arrays of an ASCII VTU file Elmer wrote - read as text, without VTK: this runs in a worker
    thread of the window, where no VTK object may be made (core/vtk_safe.py)."""
    txt = open(path, encoding="utf-8", errors="replace").read()
    arrs, pts = {}, None
    for m in re.finditer(r"<DataArray([^>]*)>(.*?)</DataArray>", txt, re.S):
        head, body = m.group(1), m.group(2)
        nm = re.search(r'Name="([^"]*)"', head)
        nc = re.search(r'NumberOfComponents="(\d+)"', head)
        a = np.array(body.split(), float)
        if nc and int(nc.group(1)) > 1:
            a = a.reshape(-1, int(nc.group(1)))
        if nm is None:
            pts = a.reshape(-1, 3)
        else:
            arrs[nm.group(1)] = a
    if pts is None:
        raise RuntimeError(f"no points in {path}")
    return pts, arrs


def _read(mesh, folder):
    from ..structural.run_elmer import _order
    vt = sorted(glob.glob(os.path.join(folder, "case*.vtu")))
    if not vt:
        raise RuntimeError("Elmer wrote no results")
    out = []
    for v in vt:
        pts, arr = read_vtu_ascii(v)
        idx = _order(mesh, pts, arr)
        if "electric field re" not in arr:
            out.append(None)          # (eigen: this Elmer build's CalcFields gives no fields of the modes)
            continue
        E = (arr["electric field re"] + 1j * arr["electric field im"])[idx]
        H = ((arr["magnetic field strength re"] + 1j * arr["magnetic field strength im"])[idx]
             if "magnetic field strength re" in arr else np.zeros_like(E))
        out.append((E, H))
    return out


def _source(mesh):
    """A smooth current blob at an off-centre point with an oblique direction (it excites every mode that has
    field there): MATC expressions and the same J at points (for the response)."""
    P = mesh.nodes
    lo, hi = P.min(0), P.max(0)
    x0 = lo + np.array([0.31, 0.37, 0.29]) * (hi - lo)
    w = 0.12 * float(np.min(hi - lo))
    d = np.array([0.6, 0.5, 0.62])
    d /= np.linalg.norm(d)
    g = "exp(-(" + "+".join(f"(tx({i})-({_num(x0[i])}))^2" for i in range(3)) + f")/({_num(w * w)}))"
    expr = [f"({_num(d[c])})*{g}" for c in range(3)]

    def at(X):
        return np.exp(-((X - x0) ** 2).sum(1) / (w * w))[:, None] * d[None, :]
    return expr, at


def _response(prob, mesh, wd, exe, groups, roles, s_list, tag, log=None):
    """R = integral J . E dV of Elmer's driven solves with the current source of _source, at k^2 = s_list."""
    expr, at = _source(mesh)
    P, T = mesh.nodes, mesh.tets
    X4 = P[T[:, :4]]
    vol = np.abs(np.einsum("ij,ij->i", X4[:, 1] - X4[:, 0], np.cross(X4[:, 2] - X4[:, 0], X4[:, 3] - X4[:, 0]))) / 6
    # quadratic tetrahedron: the corner nodes carry -1/20, the mid-edge nodes 1/5 of the volume (exact for P2)
    wn = np.zeros(len(P))
    for c in range(4):
        np.add.at(wn, T[:, c], -vol / 20.0)
    for c in range(4, 10):
        np.add.at(wn, T[:, c], vol / 5.0)
    Jn = at(P)
    R = []
    for q, s in enumerate(s_list):
        name = f"q{tag}_{q}"
        with open(os.path.join(wd, name + ".sif"), "w") as fh:
            fh.write(_sif(prob, mesh, 0, None, None, groups, roles, name, k_at=np.sqrt(s), J=expr))
        for f in glob.glob(os.path.join(wd, name, "*.vtu")):
            os.remove(f)
        _run(exe, name + ".sif", wd, log)
        (e, _h), = _read(mesh, os.path.join(wd, name))[-1:]
        R.append(complex(np.sum(wn * np.einsum("ij,ij->i", Jn, e))))
    return np.array(R)


def _poles(prob, mesh, wd, exe, groups, roles, lams, log=None, rel=1e-4):
    """Complex resonances k^2 of the lossless eigenvalues `lams` from Elmer's own driven solves (its eigen solver
    takes no Robin terms). Modes closer than 1e-3 are fitted together (a sphere's three-fold mode, split a little by
    the faceted wall, is ONE cluster: a single-pole fit put its Q 8 % off, 2026-12-13). For a cluster of n modes,
    2n + 2 wavenumbers span it with a margin rel; near it the response R = integral J . E dV is a rational function
    N(s) / D(s) (D monic of degree n: the poles; N of degree n + 1: residues and the other modes' slowly varying rest
    to first order), and R D - N = 0 is linear in the 2n + 2 coefficients (in a scaled variable). The poles are the
    roots of D. (A 1e-3 window with one pole put the Q of a TE102 mode 20 % high: the window stays narrow.)"""
    lams = np.asarray(lams, float)
    order = np.argsort(lams)
    clusters, cur = [], [order[0]]
    for i in order[1:]:
        if lams[i] - lams[cur[-1]] < 1e-3 * lams[i]:
            cur.append(i)
        else:
            clusters.append(cur)
            cur = [i]
    clusters.append(cur)
    out = np.zeros(len(lams), complex)
    for ci, cl in enumerate(clusters):
        n = len(cl)
        lo, hi = lams[cl].min(), lams[cl].max()
        s0 = 0.5 * (lo + hi)
        half = 0.5 * (hi - lo) + rel * s0 * 1.5
        s_list = s0 + half * np.linspace(-1.0, 1.0, 2 * n + 2)
        R = _response(prob, mesh, wd, exe, groups, roles, s_list, f"{ci}", log)
        x = (s_list - s0) / half
        # unknowns: d_0..d_{n-1} (D = x^n + sum d_k x^k), p_0..p_{n+1} (N = sum p_j x^j)
        A = np.concatenate([np.stack([R * x ** k for k in range(n)], axis=1),
                            -np.stack([x ** j for j in range(n + 2)], axis=1).astype(complex)], axis=1)
        sol = np.linalg.solve(A, -R * x ** n)
        roots = np.roots(np.concatenate([[1.0], sol[:n][::-1]]))
        poles = np.sort_complex(s0 + half * roots)
        for i, pole in zip(sorted(cl, key=lambda i: lams[i]), sorted(poles, key=lambda z: z.real)):
            out[i] = pole
        if os.environ.get("FW_DEBUG"):
            print("cluster", ci, lams[cl], "->", poles, flush=True)
        if log:
            log(f"  Elmer: resonance(s) {', '.join(f'{p_.real:.8g}' for p_ in poles)} (k^2) from driven solves")
    return out


def solve(prob, mesh, wd, log=None):
    from ..structural.run_elmer import find_elmer
    exe = find_elmer()
    if not exe:
        raise RuntimeError("ElmerSolver.exe not found")
    roles, groups = [], []
    if prob["pec"]:
        roles.append(("pec", None))
        groups.append(list(prob["pec"]))
    for g in prob["robin"]:
        roles.append(("robin", g))
        groups.append(list(g["faces"]))
    _write_mesh(mesh, groups, os.path.join(wd, "mesh"))
    out = {"solver": "Elmer VectorHelmholtz (quadratic edge elements)"}
    if prob.get("eigen"):
        name = "eig"
        with open(os.path.join(wd, "eig.sif"), "w") as fh:
            fh.write(_sif(prob, mesh, 0, None, prob["eigen"], groups, roles, name))
        for f in glob.glob(os.path.join(wd, name, "*.vtu")):
            os.remove(f)
        txt = _run(exe, "eig.sif", wd, log)
        vals = []
        for m in re.finditer(r"EigenSolve\w*:\s+\d+\s+\(\s*([-+0-9.Ee]+)\s*,\s*([-+0-9.Ee]+)\s*\)", txt):
            vals.append(complex(float(m.group(1)), float(m.group(2))))
        fields = _read(mesh, os.path.join(wd, name))
        if len(vals) != len(fields):
            raise RuntimeError(f"Elmer eigen: {len(vals)} eigenvalues but {len(fields)} result files")
        lam = np.array(vals)
        keep = [i for i in np.argsort(lam.real) if lam[i].real > EIG_NULL * prob["eigen"]["shift"]][:int(prob["eigen"]["n"])]
        out["eig_k2"] = lam[keep]
        N = len(mesh.nodes)
        out["eig_E"] = np.array([fields[i][0] if fields[i] is not None else np.zeros((N, 3)) for i in keep],
                                np.complex64)
        out["eig_fields"] = all(fields[i] is not None for i in keep)
        lossy = bool(prob.get("metal_walls")) or any(float(r.get("tan_d", 0)) > 0 for r in prob["regions"].values())
        if lossy:
            # Elmer's eigen solver takes no Robin (wall impedance) terms: the loss of each mode is found from driven
            # solves next to it instead - a current source, three wavenumbers, and the complex pole of the response
            out["eig_k2"] = _poles(prob, mesh, wd, exe, groups, roles, out["eig_k2"].real, log)
            out["eig_at_own_k"] = True          # the wall impedance was taken at each mode's own frequency
        if log:
            log(f"Elmer eigenmodes: k0 = {np.sqrt(out['eig_k2'].real)} 1/mm")
    k0s, excs = prob.get("k0", []), prob.get("exc", [])
    if k0s and excs:
        nd = n_dofs(mesh)
        linear = choose_linear(prob, nd, log)
        N = len(mesh.nodes)
        E = np.zeros((len(k0s), len(excs), N, 3), np.complex64)
        H = np.zeros_like(E)
        for i in range(len(k0s)):
            for j, ex in enumerate(excs):
                name = f"f{i}_e{j}"
                sif = name + ".sif"
                for f in glob.glob(os.path.join(wd, name, "*.vtu")):
                    os.remove(f)

                def run_one(lin, sif_name=sif):
                    with open(os.path.join(wd, sif_name), "w") as fh:
                        fh.write(_sif(prob, mesh, i, ex, None, groups, roles, name, linear=lin))
                    _run(exe, sif_name, wd, log)
                if linear == "outside":
                    run_one("export", name + "_export.sif")
                    _solve_outside(wd, name, log)
                    run_one("restart")
                    for f in glob.glob(os.path.join(wd, "mesh", name + "_*.result")):
                        os.remove(f)
                else:
                    run_one(linear)
                (e, h), = _read(mesh, os.path.join(wd, name))[-1:]
                if ex["kind"] == "plane":                 # total field = scattered + incident
                    ei, hi = core.plane_wave(ex["pw"], mesh.nodes, k0s[i])
                    e, h = e + ei, h + hi
                E[i, j], H[i, j] = e, h
                if log:
                    log(f"  Elmer: {prob['freqs'][i] / 1e9:.5g} GHz, {ex['name']}: solved")
        out["E"], out["H"] = E, H
    return out
