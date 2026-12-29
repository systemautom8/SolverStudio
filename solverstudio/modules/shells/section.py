"""Properties of a beam cross-section given as a 2-D triangle mesh (any shape: solid, open, hollow).

A, centroid, second moments about the centroid (Iyy = int z^2, Izz = int y^2, Iyz), their principal axes, and the
Saint-Venant torsion constant J from the warping function omega (Timoshenko & Goodier, Theory of Elasticity, ch. 10):

    laplace(omega) = 0 in the section,  d omega / dn = z n_y - y n_z on its boundary (every boundary, holes too),
    J = int (y^2 + z^2 + y d omega/dz - z d omega/dy) dA

solved with quadratic triangles (scikit-fem). Exact checks (tests/bench_sections.py): circle J = pi d^4 / 32,
rectangle J from the series of Timoshenko & Goodier, thin tube 4 A_m^2 t / s (Bredt).
"""
from __future__ import annotations

import numpy as np


def properties(P2, tris):
    """P2 (n, 2) points (y, z) in mm, tris (m, 3). Returns a dict with A, cy, cz, Iyy, Izz, Iyz, I1, I2, angle
    (rad from y, of principal axis 1 - the axis about which the larger moment I1 acts), J, c_max (largest distance of
    the section from its centroid)."""
    from skfem import MeshTri, Basis, FacetBasis, ElementTriP2, BilinearForm, LinearForm, asm, solve, condense
    from skfem.helpers import dot, grad
    P2 = np.asarray(P2, float)
    t = np.asarray(tris, int)
    a = P2[t[:, 1]] - P2[t[:, 0]]
    b = P2[t[:, 2]] - P2[t[:, 0]]
    s = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
    t = np.where((s < 0)[:, None], t[:, [0, 2, 1]], t)          # counter-clockwise
    m = MeshTri(P2.T.copy(), t.T.copy())
    e = ElementTriP2()
    ib = Basis(m, e)
    one = LinearForm(lambda v, w: v)
    A = float(np.sum(asm(one, ib)))
    cy = float(asm(LinearForm(lambda v, w: w.x[0] * v), ib).sum()) / A
    cz = float(asm(LinearForm(lambda v, w: w.x[1] * v), ib).sum()) / A
    Izz = float(asm(LinearForm(lambda v, w: (w.x[0] - cy) ** 2 * v), ib).sum())
    Iyy = float(asm(LinearForm(lambda v, w: (w.x[1] - cz) ** 2 * v), ib).sum())
    Iyz = float(asm(LinearForm(lambda v, w: (w.x[0] - cy) * (w.x[1] - cz) * v), ib).sum())
    Iavg, R = 0.5 * (Iyy + Izz), np.hypot(0.5 * (Iyy - Izz), Iyz)
    # principal axis 1 = the axis ABOUT which the larger moment I1 acts: square to the direction of largest spread
    # 0.5 atan2(2 Iyz, Izz - Iyy) (the former formula named the spread direction - review 2026-12-24)
    ang = 0.5 * np.arctan2(2 * Iyz, Izz - Iyy) + 0.5 * np.pi
    # warping function (centroid as origin; J does not depend on the origin)
    K = asm(BilinearForm(lambda u, v, w: dot(grad(u), grad(v))), ib)
    fb = FacetBasis(m, e)

    def rhs(v, w):
        y, z = w.x[0] - cy, w.x[1] - cz
        return (z * w.n[0] - y * w.n[1]) * v
    f = asm(LinearForm(rhs), fb)
    # pure Neumann: fix one dof (omega is defined up to a constant)
    D = np.array([0])
    om = solve(*condense(K, f, D=D))

    def jform(v, w):
        y, z = w.x[0] - cy, w.x[1] - cz
        g = w["om"].grad
        return (y ** 2 + z ** 2 + y * g[1] - z * g[0]) * v
    J = float(asm(LinearForm(jform), ib, om=ib.interpolate(om)).sum())
    c = float(np.max(np.hypot(P2[:, 0] - cy, P2[:, 1] - cz)))
    return {"A": A, "cy": cy, "cz": cz, "Iyy": Iyy, "Izz": Izz, "Iyz": Iyz, "I1": Iavg + R, "I2": Iavg - R,
            "angle": float(ang), "J": J, "c_max": c}


def mesh_polygon(outer, holes=(), h=None):
    """Triangle mesh of a polygon (y, z) with optional polygonal holes (gmsh) -> (P2, tris)."""
    import gmsh
    outer = np.asarray(outer, float)
    if h is None:
        h = 0.04 * float(np.max(np.ptp(outer, axis=0)))
    init = not gmsh.isInitialized()
    if init:
        gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("sec")
    occ = gmsh.model.occ

    def loop(pts):
        ids = [occ.addPoint(p[0], p[1], 0, h) for p in pts]
        ls = [occ.addLine(ids[i], ids[(i + 1) % len(ids)]) for i in range(len(ids))]
        return occ.addCurveLoop(ls)
    s = occ.addPlaneSurface([loop(outer)] + [loop(np.asarray(hh, float)) for hh in holes])
    occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMax", h)
    gmsh.model.mesh.generate(2)
    tags, X, _ = gmsh.model.mesh.getNodes()
    pos = {int(tg): i for i, tg in enumerate(tags)}
    _t, _e, en = gmsh.model.mesh.getElements(2, s)
    tris = np.array([pos[int(x)] for x in en[0]], int).reshape(-1, 3)
    P = np.asarray(X).reshape(-1, 3)[:, :2]
    gmsh.model.remove()
    if init:
        gmsh.finalize()
    used = np.unique(tris)
    new = -np.ones(len(P), int)
    new[used] = np.arange(len(used))
    return P[used], new[tris]
