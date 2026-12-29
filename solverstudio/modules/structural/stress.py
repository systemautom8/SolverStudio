"""Stress recovery from nodal displacements (linear elastic), for 4- and 10-node tetrahedra.

For every element the strain is evaluated at each of its nodes with the element's own shape-function
derivatives, converted to stress, and averaged over the elements sharing the node. The same routine
is applied to every solver's displacement field, so it is verified separately
(tests/bench_stress.py: uniform-stress patch test and beam bending stress).
"""
from __future__ import annotations

import numpy as np

# natural coordinates of the 10 nodes (corners then edges (0-1)(1-2)(2-0)(0-3)(1-3)(2-3));
# barycentric L = (1 - r - s - t, r, s, t)
_NAT = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1],
                 [.5, 0, 0], [.5, .5, 0], [0, .5, 0], [0, 0, .5], [.5, 0, .5], [0, .5, .5]], float)
_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))


def _dN10(r, s, t):
    """d N_i / d(r, s, t) for the 10-node tetrahedron, shape (10, 3)."""
    L = np.array([1 - r - s - t, r, s, t])
    dL = np.array([[-1, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    d = np.zeros((10, 3))
    for i in range(4):
        d[i] = (4 * L[i] - 1) * dL[i]
    for k, (a, b) in enumerate(_EDGES):
        d[4 + k] = 4 * (L[a] * dL[b] + L[b] * dL[a])
    return d


_DN10_AT_NODES = np.array([_dN10(*p) for p in _NAT])          # (10 eval points, 10 shape fns, 3)
_DN4 = np.array([[-1, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)


def nodal_stress(nodes, tets, disp, E, nu, C=None, dT=None, alpha=0.0):
    """Averaged nodal stress tensor (N, 3, 3) and von Mises (N,), same units as E."""
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    n = tets.shape[1]
    X = nodes[tets]                    # (M, n, 3)
    U = disp[tets]                     # (M, n, 3)
    acc = np.zeros((len(nodes), 3, 3))
    cnt = np.zeros(len(nodes))
    pts = range(n) if n == 10 else range(4)
    for q in pts:
        dN = _DN10_AT_NODES[q] if n == 10 else _DN4                  # (n, 3)
        J = np.einsum("mia,ib->mab", X, dN)                          # dx/dr  (M, 3, 3)
        Jinv = np.linalg.inv(J)
        dNx = np.einsum("ib,mba->mia", dN, Jinv)                     # dN/dx  (M, n, 3)
        G = np.einsum("mia,mib->mab", U, dNx)                        # du_a/dx_b
        eps = 0.5 * (G + np.transpose(G, (0, 2, 1)))
        tr = np.trace(eps, axis1=1, axis2=2)
        if C is None:
            sig = 2 * mu * eps + lam * tr[:, None, None] * np.eye(3)
        elif np.ndim(C) == 5:                                        # one stiffness tensor per element
            sig = np.einsum("mijkl,mkl->mij", C, eps)
        else:
            sig = np.einsum("ijkl,mkl->mij", C, eps)
        if dT is not None and alpha:                 # thermal expansion: sigma = C : (eps - alpha dT I)
            sig = sig - ((3 * lam + 2 * mu) * alpha * np.asarray(dT)[tets[:, q]])[:, None, None] * np.eye(3)
        np.add.at(acc, tets[:, q], sig)
        np.add.at(cnt, tets[:, q], 1)
    if n == 10:                        # mid nodes: average of the adjacent elements' values at that node
        pass
    used = cnt > 0
    acc[used] /= cnt[used, None, None]
    # mid nodes of 10-node elements were not visited above when n == 4; for n == 10 all were
    s = acc
    vm = np.sqrt(0.5 * ((s[:, 0, 0] - s[:, 1, 1]) ** 2 + (s[:, 1, 1] - s[:, 2, 2]) ** 2 +
                        (s[:, 2, 2] - s[:, 0, 0]) ** 2) + 3 * (s[:, 0, 1] ** 2 + s[:, 1, 2] ** 2 + s[:, 2, 0] ** 2))
    return s, vm


def nodal_gradient(nodes, tets, phi):
    """Averaged nodal gradient (N, 3) of a nodal scalar field, 4- or 10-node tetrahedra."""
    n = tets.shape[1]
    X = nodes[tets]
    F = np.asarray(phi, float)[tets]                # (M, n)
    acc = np.zeros((len(nodes), 3))
    cnt = np.zeros(len(nodes))
    for q in (range(n) if n == 10 else range(4)):
        dN = _DN10_AT_NODES[q] if n == 10 else _DN4
        J = np.einsum("mia,ib->mab", X, dN)
        dNx = np.einsum("ib,mba->mia", dN, np.linalg.inv(J))
        g = np.einsum("mi,mia->ma", F, dNx)
        np.add.at(acc, tets[:, q], g)
        np.add.at(cnt, tets[:, q], 1)
    used = cnt > 0
    acc[used] /= cnt[used, None]
    return acc


def integrate_nodal(nodes, tets, f):
    """Volume integral of a nodal scalar field (corner-node average x element volume; exact for linear fields)."""
    c = tets[:, :4]
    X = nodes[c]
    vol = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6.0
    fv = np.asarray(f, float)
    val = fv[tets].mean(axis=1) if tets.shape[1] == 4 else (
        # 10-node tet: corner weights -1/20, mid-edge weights 1/5 (exact for quadratics)
        -fv[tets[:, :4]].sum(axis=1) / 20.0 + fv[tets[:, 4:]].sum(axis=1) / 5.0)
    return float(np.sum(vol * val))


# ---------------------------------------------------------------------------- 27-node hexahedra (Q2 Lagrange)
def _l1d(r0, x):
    """1-D quadratic Lagrange basis for the node at r0 in {-1, 0, 1}: value and derivative at x."""
    if r0 < -0.5:
        return 0.5 * x * (x - 1.0), x - 0.5
    if r0 > 0.5:
        return 0.5 * x * (x + 1.0), x + 0.5
    return 1.0 - x * x, -2.0 * x


def hex27_dN(ref, pt):
    """d N_a / d(xi, eta, zeta) at pt for the 27 nodes whose reference coordinates are `ref` (27, 3)."""
    d = np.zeros((27, 3))
    for a in range(27):
        v, g = zip(*[_l1d(ref[a, c], pt[c]) for c in range(3)])
        d[a] = (g[0] * v[1] * v[2], v[0] * g[1] * v[2], v[0] * v[1] * g[2])
    return d


def nodal_gradient_hex(nodes, hexes, ref, F):
    """Averaged nodal gradient of a nodal field F (N,) or (N, k) on 27-node bricks -> (N, 3) or (N, k, 3)."""
    F = np.asarray(F, float)
    vec = F.ndim == 2
    X = nodes[hexes]                                   # (M, 27, 3)
    Fe = F[hexes]                                      # (M, 27[, k])
    shape = (len(nodes), F.shape[1], 3) if vec else (len(nodes), 3)
    acc = np.zeros(shape)
    cnt = np.zeros(len(nodes))
    for q in range(27):
        dN = hex27_dN(ref, ref[q])
        J = np.einsum("mia,ib->mab", X, dN)
        dNx = np.einsum("ib,mba->mia", dN, np.linalg.inv(J))
        g = np.einsum("mik,mia->mka", Fe, dNx) if vec else np.einsum("mi,mia->ma", Fe, dNx)
        np.add.at(acc, hexes[:, q], g)
        np.add.at(cnt, hexes[:, q], 1)
    acc[cnt > 0] /= cnt[cnt > 0].reshape((-1,) + (1,) * (acc.ndim - 1))
    return acc


def nodal_stress_hex(nodes, hexes, ref, disp, E, nu, dT=None, alpha=0.0):
    """Averaged nodal stress (N, 3, 3) and von Mises (N,) on 27-node bricks."""
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    G = nodal_gradient_hex(nodes, hexes, ref, disp)    # du_k / dx_a
    eps = 0.5 * (G + np.transpose(G, (0, 2, 1)))
    tr = np.trace(eps, axis1=1, axis2=2)
    s = 2 * mu * eps + lam * tr[:, None, None] * np.eye(3)
    if dT is not None and alpha:
        s = s - ((3 * lam + 2 * mu) * alpha * np.asarray(dT, float))[:, None, None] * np.eye(3)
    vm = np.sqrt(0.5 * ((s[:, 0, 0] - s[:, 1, 1]) ** 2 + (s[:, 1, 1] - s[:, 2, 2]) ** 2 + (s[:, 2, 2] - s[:, 0, 0]) ** 2)
                 + 3 * (s[:, 0, 1] ** 2 + s[:, 1, 2] ** 2 + s[:, 2, 0] ** 2))
    return s, vm


def study_stress(study, mesh, disp, temp=None, C=None):
    """(von Mises (N,) MPa, yield strength (N,) MPa - 0 where unknown) of a displacement field, each body with its own
    material (Parts > a body > Apply Material). A node on the joint of two bodies takes the larger stress, and the yield
    strength that gives, with this stress, the smallest factor of safety any body has there. (Until 2026-12-25 it took the
    smaller yield strength of the two: a steel part at 100 MPa bonded to an aluminium one at 33 MPa was reported with a
    factor of 0.95 = 95 / 100 instead of 2.86 = 95 / 33.) temp: nodal temperatures (thermal expansion from study.t_ref).
    """
    from .model import body_material, has_body_materials, body_expansion
    P = mesh.nodes
    dT = None if temp is None else np.asarray(temp, float) - study.t_ref
    mat = study.material
    if getattr(mesh, "is_hex", False) or C is not None or not has_body_materials(study):
        kw = {} if dT is None else dict(dT=dT, alpha=study.alpha)
        if C is not None:
            kw["C"] = C
        _, vm = mesh_stress(mesh, disp, mat["E"] * 1000.0, mat["nu"], **kw)
        return vm, np.full(len(P), float(mat.get("yield_mpa", 0) or 0))
    vm, used = np.zeros(len(P)), np.zeros(len(P))        # used: the largest share of a body's own yield strength
    sy = np.full(len(P), np.inf)
    for b in sorted({int(x) for x in mesh.tet_body}):
        mb = body_material(study, b)
        tb = mesh.tets[mesh.tet_body == b]
        kw = {} if dT is None else dict(dT=dT, alpha=body_expansion(study, mb))
        _, vb = nodal_stress(P, tb, disp, mb["E"] * 1000.0, mb["nu"], **kw)
        nb = np.unique(tb)
        vm[nb] = np.maximum(vm[nb], vb[nb])
        own = float(mb.get("yield_mpa", 0) or 0)
        if own > 0:
            sy[nb] = np.minimum(sy[nb], own)
            used[nb] = np.maximum(used[nb], vb[nb] / own)
    sy[~np.isfinite(sy)] = 0.0
    sy[used > 0] = vm[used > 0] / used[used > 0]
    return vm, sy


def mesh_stress(mesh, disp, E, nu, **kw):
    """Stress recovery on whatever element type the mesh has (tetrahedra or 27-node bricks)."""
    if getattr(mesh, "is_hex", False):
        kw.pop("C", None)
        return nodal_stress_hex(mesh.nodes, mesh.hexes, mesh.hex_ref, disp, E, nu, **kw)
    return nodal_stress(mesh.nodes, mesh.tets, disp, E, nu, **kw)
