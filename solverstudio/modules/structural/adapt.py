"""Adaptive mesh refinement for static studies on tetrahedra (h-refinement by remeshing).

Loop:  mesh -> solve (one solver) -> error estimate -> element-size field -> remesh -> ...
Error estimate (Zienkiewicz & Zhu 1987): the difference between the stress each element computes for itself
(discontinuous between elements) and the node-averaged, smoothed stress, in the energy norm:
    eta_e^2 = V_e * mean over the element's corners of (ds : ds) / E,       ds = sigma_smoothed - sigma_element
    U_e^2   = V_e * mean of (sigma : sigma) / E
    relative error  eta = sqrt(sum eta_e^2 / (sum U_e^2 + sum eta_e^2))
New size (equal error in every element): the permitted element error is  e_bar = target * sqrt((U^2 + eta^2) / M)
and  h_new = h_e / (eta_e / e_bar)^(1 / p)  with p = 2 for 10-node and 1 for 4-node elements, limited to a factor
0.25 ... 1 per pass, never above the starting size and never below starting size / 32. Elements are never coarsened
below the starting mesh.
The loop stops when eta <= target, after `passes` remeshes, or when the next mesh would exceed `max_cells`.

What it does NOT do: at a sharp re-entrant corner or the edge of a rigid fixture the exact stress is infinite, the
estimated error there never falls and every pass refines it further - the status then says the target was not
reached. The estimate is an estimate (it converges to the true error for smooth solutions); the final answer is
still cross-checked by every solver on the final mesh.
"""
from __future__ import annotations

import os
import time

import numpy as np

from .stress import _DN10_AT_NODES, _DN4, nodal_stress

MIN_FACTOR = 1.0 / 32.0


def element_errors(nodes, tets, disp, E, nu, C=None):
    """(eta_e^2, U_e^2, V_e, h_e) per element. Works for 4- and 10-node tetrahedra."""
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    n = tets.shape[1]
    X, U = nodes[tets], disp[tets]
    smooth, _ = nodal_stress(nodes, tets, disp, E, nu, C)
    c = tets[:, :4]
    Xc = nodes[c]
    vol = np.abs(np.einsum("mi,mi->m", Xc[:, 1] - Xc[:, 0], np.cross(Xc[:, 2] - Xc[:, 0], Xc[:, 3] - Xc[:, 0]))) / 6.0
    if C is not None:
        # an orthotropic part: ds : S : ds with its own compliance. Until 2026-12-25 the plain ds : ds counted a stress
        # across the fibres like one along them, although it stores 10 to 20 times the energy and is what cracks first
        from .ortho import _V as _v
        i, j = np.array(_v).T
        S6 = np.linalg.inv(C[i[:, None], j[:, None], i, j])
        S = np.zeros((3, 3, 3, 3))
        for a, (i, j) in enumerate(_v):
            for b, (k, l) in enumerate(_v):
                S[i, j, k, l] = S[j, i, k, l] = S[i, j, l, k] = S[j, i, l, k] = S6[a, b] / ((1 + (i != j)) * (1 + (k != l)))
    d2 = np.zeros(len(tets))
    s2 = np.zeros(len(tets))
    for q in range(4):
        dN = _DN10_AT_NODES[q] if n == 10 else _DN4
        J = np.einsum("mia,ib->mab", X, dN)
        dNx = np.einsum("ib,mba->mia", dN, np.linalg.inv(J))
        G = np.einsum("mia,mib->mab", U, dNx)
        eps = 0.5 * (G + np.transpose(G, (0, 2, 1)))
        tr = np.trace(eps, axis1=1, axis2=2)
        sig = (2 * mu * eps + lam * tr[:, None, None] * np.eye(3)) if C is None else np.einsum("ijkl,mkl->mij", C, eps)
        ds = smooth[tets[:, q]] - sig
        d2 += (np.einsum("mij,mij->m", ds, ds) if C is None else np.einsum("mij,ijkl,mkl->m", ds, S, ds)) / 4.0
        s2 += (np.einsum("mij,mij->m", sig, sig) if C is None else np.einsum("mij,mij->m", sig, eps)) / 4.0
    Eref = E if C is None else 1.0
    h = (6.0 * np.sqrt(2.0) * vol) ** (1.0 / 3.0)            # edge of the regular tetrahedron of the same volume
    return vol * d2 / Eref, vol * s2 / Eref, vol, h


def relative_error(eta2, u2):
    return float(np.sqrt(eta2.sum() / max(u2.sum() + eta2.sum(), 1e-300)))


def size_field(nodes, tets, eta2, u2, h, target, order, h_max, h_min):
    """Wanted element size at every node (N,): the smallest of the elements around it."""
    M = len(tets)
    e_bar = target * np.sqrt((u2.sum() + eta2.sum()) / M)
    xi = np.sqrt(eta2) / max(e_bar, 1e-300)
    fac = np.clip(xi ** (-1.0 / order), 0.25, 1.0)
    h_new = np.clip(h * fac, h_min, h_max)
    H = np.full(len(nodes), h_max)
    for k in range(4):
        np.minimum.at(H, tets[:, k], h_new)
    if tets.shape[1] == 10:                                   # mid nodes: mean of their two corners
        from .stress import _EDGES
        for k, (a, b) in enumerate(_EDGES):
            H[tets[:, 4 + k]] = 0.5 * (H[tets[:, a]] + H[tets[:, b]])
    return H


def refine(study, geometry, workdir, base_size, solver=None, target=0.05, passes=4, max_cells=300000, log=None):
    """Adapt the mesh of a static study. Returns dict(mesh, solver, history, status, text).

    history: one entry per mesh: dict(cells, nodes, error, outputs {name: value}, seconds).
    status: 'reached' | 'passes' (target not reached within the passes) | 'cells' (cell limit)."""
    from ...core import mesher
    from . import model as sm, solvers
    from .convergence import PREFERRED
    st, geo = sm.effective_study(study, geometry)
    if st.type not in ("static", "fatigue") or getattr(st, "element", "tet") != "tet":
        raise RuntimeError("Adaptive refinement is available for static and fatigue studies on tetrahedra.")
    if st.temp_field or any(l.kind == "pressure_field" for l in st.loads):
        raise RuntimeError("Adaptive refinement is not available with temperature or pressure fields "
                           "(they are tied to one mesh).")
    names = solvers.available_for(st)
    if not names:
        raise RuntimeError("No solver installed for this study type.")
    solver = solver or next((n for n in PREFERRED if n in names), names[0])
    say = log or (lambda s: None)
    mat = st.material
    E, nu = mat["E"] * 1000.0, mat["nu"]
    Ct = None
    if st.ortho:
        from .ortho import C_tensor
        Ct = C_tensor(st.ortho)
    order = 2 if st.quadratic else 1
    mode = "mesh2" if st.quadratic else "mesh"
    hist = []
    field = None
    status = "passes"
    m = None
    for it in range(int(passes) + 1):
        t0 = time.time()
        wd = os.path.join(workdir, f"pass{it}")
        m = mesher.run_mesher(geo, mode, base_size, 0.4, os.path.join(wd, "mesh"), size_field=field)
        say(f"Adaptive pass {it}: {m.summary()}; solving with {solver} ...")
        r = solvers.run(solver, st, m, os.path.join(wd, solver.replace(" ", "_")))
        eta2, u2, vol, h = element_errors(m.nodes, m.tets, r.disp, E, nu, Ct)
        err = relative_error(eta2, u2)
        _, vm = nodal_stress(m.nodes, m.tets, r.disp, E, nu, Ct)
        out = {"max displacement (mm)": float(np.linalg.norm(r.disp, axis=1).max()),
               "max von Mises stress (MPa)": float(vm.max())}
        hist.append(dict(cells=len(m.tets), nodes=len(m.nodes), error=err, outputs=out, seconds=time.time() - t0))
        say(f"  estimated error {err * 100:.2f} % (target {target * 100:g} %), max von Mises {vm.max():.5g} MPa")
        if err <= target:
            status = "reached"
            break
        if it == int(passes):
            break
        H = size_field(m.nodes, m.tets, eta2, u2, h, target, order, base_size, base_size * MIN_FACTOR)
        # cells of the next mesh ~ sum over elements of (h_old / h_new)^3
        hn = H[m.tets[:, :4]].mean(axis=1)
        est = float(np.sum((h / np.maximum(hn, 1e-12)) ** 3))
        if est > max_cells:
            status = "cells"
            say(f"  the next mesh would have about {est:,.0f} elements (limit {max_cells:,}) - stopping here")
            break
        field = os.path.join(wd, "size_field.npz")
        np.savez_compressed(field, nodes=m.nodes, tets=m.tets[:, :4], h=H)
    last = hist[-1]
    text = {"reached": f"Adaptive mesh: estimated error {last['error'] * 100:.2f} % (target {target * 100:g} %) after "
                       f"{len(hist) - 1} refinement(s), {last['cells']:,} elements",
            "passes": f"Adaptive mesh: target {target * 100:g} % NOT reached - estimated error {last['error'] * 100:.2f} % "
                      f"after {len(hist) - 1} refinement(s), {last['cells']:,} elements. If the error stops falling "
                      f"the model has a stress singularity (sharp inside corner, edge of a rigid fixture)",
            "cells": f"Adaptive mesh: stopped at the element limit - estimated error {last['error'] * 100:.2f} % "
                     f"(target {target * 100:g} %), {last['cells']:,} elements"}[status]
    return dict(mesh=m, solver=solver, history=hist, status=status, text=text, target=target)
