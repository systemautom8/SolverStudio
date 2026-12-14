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


def _num(x):
    return f"{float(x):.15g}"


def _write_mesh(mesh, groups, folder):
    from ..structural.run_elmer import write_mesh
    write_mesh(None, mesh, groups, folder, single=False)


def _sif(prob, mesh, i_f, exc, eigen, groups, roles, name, quad=True, k_at=None, J=None):
    """One ElmerSolver input. i_f: index of the sweep frequency; eigen: the eigen settings (lossless: metal walls are
    held as perfect conductors - Elmer's eigen solver takes Dirichlet and natural conditions only); k_at: a driven
    solve at this wavenumber instead (permittivities and wall impedances evaluated there); J: MATC expressions of
    a body current density (the source of the resonance fit)."""
    from .fullwave import eps_complex, surface_B
    k0 = float(k_at) if k_at is not None else (float(prob["k0"][i_f]) if not eigen else 1.0)
    L = ['Header', '  Mesh DB "." "mesh"', f'  Results Directory "{name}"', 'End', '',
         'Simulation', '  Max Output Level = 5', '  Coordinate System = Cartesian 3D',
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
        L += [f'Body {bi + 1}', '  Equation = 1', f'  Material = {bi + 1}'] + (['  Body Force = 1'] if J else []) + \
             ['End', '',
              f'Material {bi + 1}', f'  Relative Permittivity = Real {_num(e[0])}']
        if abs(e[1]) > 0:
            L += [f'  Relative Permittivity im = Real {_num(e[1])}']
        if abs(float(reg.get("mu", 1.0)) - 1.0) > 0:
            L += [f'  Relative Reluctivity = Real {_num(1.0 / float(reg["mu"]))}']
        L += ['End', '']
    if J:
        L += ['Body Force 1']
        for c in range(3):
            L += [f'  Current Density {c + 1} = Variable Coordinate 1, Coordinate 2, Coordinate 3',
                  f'    Real MATC "{J[c]}"']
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
    else:
        # UMFPack (direct): BiCGStab(l) with ILU0-2 took 225 iterations / 47 s on a 1,154-element guide that UMFPack
        # solves in under 3 s, and ILU1 had not converged after 3 minutes on 1,867 elements (2026-12-13)
        L += ['  Linear System Symmetric = False',
              '  Linear System Solver = Direct', '  Linear System Direct Method = UMFPack']
    L += ['  Steady State Convergence Tolerance = 1e-9', 'End', '',
          'Solver 2', '  Equation = "calcfields"', '  Procedure = "VectorHelmholtz" "VectorHelmholtzCalcFields"',
          '  Calculate Elemental Fields = False', '  Calculate Nodal Fields = True',
          '  Calculate Electric field = True',
          # (eigen: H = curl E / (i omega) with omega = sqrt of each eigenvalue - NaN for the null space; H of the
          # eigenmodes is computed from E by fullwave.evaluate instead, for both solvers)
          f'  Calculate Magnetic Field Strength = {"False" if eigen else "True"}',
          '  Linear System Solver = Direct', '  Linear System Direct Method = UMFPack',
          '  Steady State Convergence Tolerance = 1', 'End', '',
          'Solver 3', '  Equation = "result output"', '  Procedure = "ResultOutputSolve" "ResultOutputSolver"',
          '  Output File Name = case', '  Vtu Format = True', '  Ascii Output = True', '  Save Geometry Ids = True']
    if eigen:
        L += ['  Eigen Analysis = True']
    L += ['End', '']
    for g, (kind, item) in enumerate(roles):
        L += [f'Boundary Condition {g + 1}', f'  Target Boundaries(1) = {g + 1}']
        if kind == "pec" or (eigen and item.get("kind") == "metal"):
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
                if sorted(term["faces"]) != sorted(item["faces"]):
                    continue
                if term["kind"] == "port":
                    a = complex(*term["amp"][i_f])
                    ex = core.mode_expr(term["port"])
                    re_ = [f"({_num(a.real)})*({e})" for e in ex]
                    im_ = [f"({_num(a.imag)})*({e})" for e in ex]
                else:
                    re_, im_ = core.plane_load_expr(term["pw"], k0, term["center"])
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
        raise RuntimeError("ElmerSolver (VectorHelmholtz) failed: " + " | ".join((bad or txt.splitlines())[-4:]))
    return txt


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


def _pole(prob, mesh, wd, exe, groups, roles, lam, m, log=None, rel=1e-4):
    """Complex resonance k^2 of mode m from driven solves at k^2 = lam (1 + rel {-1.5, -0.5, 0.5, 1.5}): near it the
    response R = integral J . E dV is a / (s - lam_c) + b0 + b1 s (the pole plus the other modes' slowly varying
    rest, to first order). The window is narrow (1e-4: a 1e-3 window put Q of a TE102 mode 20 % high, 2026-12-13). Multiplied out,
    R s = R lam_c + p2 s^2 + p1 s + p0 is linear in (lam_c, p2, p1, p0): four samples give lam_c."""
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
    S, R = [], []
    for q, fac in enumerate(1 + rel * np.array([-1.5, -0.5, 0.5, 1.5])):
        s = lam * fac
        name = f"q{m}_{q}"
        with open(os.path.join(wd, name + ".sif"), "w") as fh:
            fh.write(_sif(prob, mesh, 0, None, None, groups, roles, name, k_at=np.sqrt(s), J=expr))
        for f in glob.glob(os.path.join(wd, name, "*.vtu")):
            os.remove(f)
        _run(exe, name + ".sif", wd, log)
        (e, _h), = _read(mesh, os.path.join(wd, name))[-1:]
        S.append(s)
        R.append(complex(np.sum(wn * np.einsum("ij,ij->i", Jn, e))))
    S, R = np.array(S), np.array(R)
    A = np.stack([R, S * S, S, np.ones(len(S))], axis=1).astype(complex)
    sc = np.abs(A).max(axis=0)
    sol = np.linalg.solve(A / sc, R * S)
    lam_c = sol[0] / sc[0]
    if os.environ.get("FW_DEBUG"):
        print("pole", m, rel, S, R, lam_c, flush=True)
    if log:
        log(f"  Elmer: mode {m + 1} resonance from driven solves: k^2 = {lam_c:.8g}")
    return complex(lam_c)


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
        keep = [i for i in np.argsort(lam.real) if lam[i].real > 0.05 * prob["eigen"]["shift"]][:int(prob["eigen"]["n"])]
        out["eig_k2"] = lam[keep]
        N = len(mesh.nodes)
        out["eig_E"] = np.array([fields[i][0] if fields[i] is not None else np.zeros((N, 3)) for i in keep],
                                np.complex64)
        out["eig_fields"] = all(fields[i] is not None for i in keep)
        lossy = bool(prob.get("metal_walls")) or any(float(r.get("tan_d", 0)) > 0 for r in prob["regions"].values())
        if lossy:
            # Elmer's eigen solver takes no Robin (wall impedance) terms: the loss of each mode is found from driven
            # solves next to it instead - a current source, three wavenumbers, and the complex pole of the response
            out["eig_k2"] = np.array([_pole(prob, mesh, wd, exe, groups, roles, lam_m, m, log)
                                      for m, lam_m in enumerate(out["eig_k2"].real)])
            out["eig_at_own_k"] = True          # the wall impedance was taken at each mode's own frequency
        if log:
            log(f"Elmer eigenmodes: k0 = {np.sqrt(out['eig_k2'].real)} 1/mm")
    k0s, excs = prob.get("k0", []), prob.get("exc", [])
    if k0s and excs:
        N = len(mesh.nodes)
        E = np.zeros((len(k0s), len(excs), N, 3), np.complex64)
        H = np.zeros_like(E)
        for i in range(len(k0s)):
            for j, ex in enumerate(excs):
                name = f"f{i}_e{j}"
                sif = name + ".sif"
                with open(os.path.join(wd, sif), "w") as fh:
                    fh.write(_sif(prob, mesh, i, ex, None, groups, roles, name))
                for f in glob.glob(os.path.join(wd, name, "*.vtu")):
                    os.remove(f)
                _run(exe, sif, wd, log)
                (e, h), = _read(mesh, os.path.join(wd, name))[-1:]
                E[i, j], H[i, j] = e, h
                if log:
                    log(f"  Elmer: {prob['freqs'][i] / 1e9:.5g} GHz, {ex['name']}: solved")
        out["E"], out["H"] = E, H
    return out
