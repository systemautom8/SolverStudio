"""Permanent magnet in air - 3-D finite elements (Gmsh mesh, scikit-fem P2), the second, independent solver next to
Magpylib's analytic fields.

Magnetostatics with the reduced scalar potential: no currents, H = -grad(phi), B = mu0 (H + M) with a rigid
magnetisation M = Br / mu0 along the magnet's axis (recoil permeability 1, as Magpylib and the closed-form formulas
assume). div B = 0 gives, in weak form,
    int grad(phi) . grad(v) dV  +  (2 / R) int_outer phi v dS  =  int_magnet M . grad(v) dV
The outer boundary is a sphere of radius R around the magnet; its Robin term is the exact far field of a dipole
(phi ~ cos(theta) / r^2, so d(phi)/dn = -2 phi / R) - the air region need not be huge. B is projected onto continuous
P2 fields and sampled along the axis and on the plane through it.

    python -m solverstudio.modules.magnetics.pm_fem job.json out.npz
job: {"shape": "cylinder"|"ring"|"block", "d": mm, "di": mm, "t": mm (along the magnetisation), "L": mm, "W": mm,
      "Br": T, "level": 1|2|3 (mesh: coarse / normal / fine), "z_axis": [mm from the pole face ...],
      "grid": {"x": [...], "z": [...]} (mm, the plane y = 0)}
Lengths in the job and the output are mm; the solve is in metres. Output: z_axis, Bz_axis (T), grid_B (nx, nz, 3) T,
cells, dofs, seconds.
"""
from __future__ import annotations

import json
import math
import sys
import time

import numpy as np

MU0 = 4e-7 * math.pi


def magnet_size(job):
    if job["shape"] == "block":
        return max(job["L"], job["W"], job["t"])
    return max(job["d"], job["t"])


def smallest_feature(job):
    """The smallest dimension of the magnet (thickness, width, ring wall, hole): the element size is set from it."""
    if job["shape"] == "block":
        return min(job["L"], job["W"], job["t"])
    f = [job["d"], job["t"]]
    if job["shape"] == "ring" and job.get("di", 0) > 0:
        f += [job["di"], 0.5 * (job["d"] - job["di"])]
    return min(f)


def build_mesh(job):
    """Gmsh: the magnet (axis Z, centred at the origin, magnetised along +Z) inside an air sphere. Returns points (m),
    tetrahedra, magnet flag per tetrahedron, outer boundary triangles."""
    import gmsh
    s = magnet_size(job)
    # the air sphere holds every point the field is asked at (found 2026-12-13: a 5 x 2 mm magnet with the default
    # 50 mm axis range asked for points outside it and the FEM failed)
    za = [abs(float(z)) for z in (job.get("z_axis") or [])]
    gr = job.get("grid") or {}
    far = max([job["t"] / 2 + max(za, default=0.0)] + [abs(float(v)) for k in ("x", "z") for v in gr.get(k, [])]
              + [0.0])
    R = max(6.0 * s, 1.25 * far)
    lev = int(job.get("level", 2))
    h_mag = min(smallest_feature(job) / {1: 4.0, 2: 7.0, 3: 11.0}[lev], s / {1: 8.0, 2: 14.0, 3: 22.0}[lev])
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("pm")
    occ = gmsh.model.occ
    t = job["t"]
    if job["shape"] == "block":
        mag = occ.addBox(-job["L"] / 2, -job["W"] / 2, -t / 2, job["L"], job["W"], t)
    else:
        mag = occ.addCylinder(0, 0, -t / 2, 0, 0, t, job["d"] / 2)
        if job["shape"] == "ring" and job.get("di", 0) > 0:
            hole = occ.addCylinder(0, 0, -t, 0, 0, 2 * t, job["di"] / 2)
            mag = occ.cut([(3, mag)], [(3, hole)])[0][0][1]
    air = occ.addSphere(0, 0, 0, R)
    out, _m = occ.fragment([(3, air)], [(3, mag)])
    occ.synchronize()
    vols = [v for d, v in gmsh.model.getEntities(3)]
    # the magnet: the volume(s) whose centre lies inside the magnet's bounding box and that are not the air shell
    mag_vols = []
    for v in vols:
        c = occ.getCenterOfMass(3, v)
        vol = occ.getMass(3, v)
        if vol < 0.5 * (4 / 3) * math.pi * R ** 3 and abs(c[2]) <= t / 2 + 1e-9:
            mag_vols.append(v)
    air_vols = [v for v in vols if v not in mag_vols]
    gmsh.model.addPhysicalGroup(3, mag_vols, 1)
    gmsh.model.addPhysicalGroup(3, air_vols, 2)
    outer = []                                       # the sphere: a face that reaches out to the radius R
    for _d, f in gmsh.model.getBoundary([(3, v) for v in air_vols], oriented=False):
        bb = gmsh.model.getBoundingBox(2, f)
        if max(abs(x) for x in bb) > 0.9 * R:
            outer.append(f)
    if not outer:
        raise RuntimeError("the outer air boundary was not found")
    gmsh.model.addPhysicalGroup(2, outer, 3)
    # sizes: fine in and near the magnet and along the axis above both poles, growing to R / 5 at the sphere
    mag_faces = [f for _d, f in gmsh.model.getBoundary([(3, v) for v in mag_vols], oriented=False)]
    fd = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(fd, "SurfacesList", mag_faces)
    ft = gmsh.model.mesh.field.add("Threshold")
    gmsh.model.mesh.field.setNumber(ft, "InField", fd)
    gmsh.model.mesh.field.setNumber(ft, "SizeMin", h_mag)
    gmsh.model.mesh.field.setNumber(ft, "SizeMax", R / 5.0)
    gmsh.model.mesh.field.setNumber(ft, "DistMin", 0.0)
    gmsh.model.mesh.field.setNumber(ft, "DistMax", 1.5 * R)
    zmax = max(job.get("z_axis") or [s]) + t / 2
    ax = gmsh.model.mesh.field.add("Box")                    # the measuring axis: kept fine
    gmsh.model.mesh.field.setNumber(ax, "VIn", h_mag)
    gmsh.model.mesh.field.setNumber(ax, "VOut", R)
    ra = max(0.15 * s, 2 * h_mag)                    # a slim cylinder-like box around the axis
    for k, v in (("XMin", -ra), ("XMax", ra), ("YMin", -ra), ("YMax", ra), ("ZMin", -zmax), ("ZMax", zmax)):
        gmsh.model.mesh.field.setNumber(ax, k, v)
    gmsh.model.mesh.field.setNumber(ax, "Thickness", 4 * h_mag)
    fm = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(fm, "FieldsList", [ft, ax])
    gmsh.model.mesh.field.setAsBackgroundMesh(fm)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10)
    gmsh.option.setNumber("General.NumThreads", 1)
    gmsh.model.mesh.generate(3)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    P = xyz.reshape(-1, 3) * 1e-3                         # metres
    idx = {int(tg): i for i, tg in enumerate(tags)}
    tets, flag = [], []
    for grp, val in ((1, True), (2, False)):
        for v in gmsh.model.getEntitiesForPhysicalGroup(3, grp):
            et, _el, nodes = gmsh.model.mesh.getElements(3, v)
            for k, t_ in enumerate(et):
                if t_ == 4:
                    T = np.vectorize(idx.get)(np.asarray(nodes[k], np.int64).reshape(-1, 4))
                    tets.append(T)
                    flag.append(np.full(len(T), val))
    tris = []
    for f in gmsh.model.getEntitiesForPhysicalGroup(2, 3):
        et, _el, nodes = gmsh.model.mesh.getElements(2, f)
        for k, t_ in enumerate(et):
            if t_ == 2:
                tris.append(np.vectorize(idx.get)(np.asarray(nodes[k], np.int64).reshape(-1, 3)))
    gmsh.finalize()
    return P, np.vstack(tets), np.concatenate(flag), np.vstack(tris), R * 1e-3


def solve(job):
    import skfem as fe
    from skfem.helpers import dot, grad
    import scipy.sparse.linalg as spla
    t0 = time.time()

    def say(msg):
        print(f"[{time.time() - t0:7.1f} s] {msg}", flush=True)
    P, T, is_mag, outer_tris, R = build_mesh(job)
    say(f"mesh: {len(T):,} tetrahedra")
    used = np.unique(T)
    remap = -np.ones(len(P), np.int64)
    remap[used] = np.arange(len(used))
    m = fe.MeshTet(P[used].T.copy(), remap[T].T.copy())
    e = fe.ElementTetP2()
    b = fe.Basis(m, e)
    M = job["Br"] / MU0                                   # A/m, along +z
    b0 = b.with_element(fe.ElementTetP0())
    mz = b0.interpolate(np.where(is_mag, M, 0.0))

    @fe.BilinearForm
    def lap(u, v, w):
        return dot(grad(u), grad(v))

    @fe.LinearForm
    def src(v, w):
        return w["mz"] * grad(v)[2]
    # outer boundary: dipole far field, d(phi)/dn = -2 phi / R
    keys = {tuple(sorted(f)): i for i, f in enumerate(m.facets.T)}
    ofac = np.array([keys[tuple(sorted(remap[t_]))] for t_ in outer_tris], np.int64)
    fb = fe.FacetBasis(m, e, facets=ofac)

    @fe.BilinearForm
    def robin(u, v, w):
        return (2.0 / R) * u * v
    A = (lap.assemble(b) + robin.assemble(fb)).tocsr()
    f = src.assemble(b, mz=mz)
    d = A.diagonal()
    pre = spla.LinearOperator(A.shape, matvec=lambda x: x / d)
    phi, info = spla.cg(A, f, rtol=1e-11, maxiter=20000, M=pre)
    if info != 0:
        raise RuntimeError(f"the magnetostatic solve did not converge (CG {info})")
    say(f"potential solved ({b.N:,} unknowns)")
    # B = mu0 (-grad phi + M), projected onto continuous P2 components (B normal to the pole faces is continuous)
    ev = fe.ElementVector(e)
    bv = fe.Basis(m, ev)
    bv0 = bv.with_element(fe.ElementTetP0())

    @fe.BilinearForm
    def mass(u, v, w):
        return dot(u, v)

    @fe.LinearForm
    def bsrc(v, w):
        gp = grad(w["phi"])
        return MU0 * (-(gp[0] * v[0] + gp[1] * v[1] + gp[2] * v[2]) + w["mz"] * v[2])
    Mm = mass.assemble(bv).tocsr()
    rhs = bsrc.assemble(bv, phi=b.interpolate(phi), mz=bv0.interpolate(np.where(is_mag, M, 0.0)))
    dm = Mm.diagonal()
    Bvec, info = spla.cg(Mm, rhs, rtol=1e-12, maxiter=5000, M=spla.LinearOperator(Mm.shape, matvec=lambda x: x / dm))
    if info != 0:
        raise RuntimeError(f"the field projection did not converge (CG {info})")
    say("field projected")
    t = job["t"]
    z_axis = np.asarray(job.get("z_axis") or [], float)
    pts_axis = np.c_[np.zeros(len(z_axis)), np.zeros(len(z_axis)), (t / 2 + z_axis)] * 1e-3
    out = {"z_axis": z_axis, "seconds": 0.0, "cells": len(T), "dofs": b.N}
    if len(z_axis):
        out["B_axis"] = probe(bv, Bvec, pts_axis)
        out["Bz_axis"] = out["B_axis"][:, 2]
        say(f"axis sampled ({len(z_axis)} points)")
    if job.get("grid"):
        gx, gz = np.asarray(job["grid"]["x"], float), np.asarray(job["grid"]["z"], float)
        X, Z = np.meshgrid(gx, gz, indexing="ij")
        pts = np.c_[X.ravel(), np.zeros(X.size), Z.ravel()] * 1e-3
        inside = np.linalg.norm(pts, axis=1) < 0.98 * R
        G = np.full((len(pts), 3), np.nan)
        if inside.any():
            # the picture of the field: linear interpolation of the vertex values (VTK's probe filter - fast for many
            # points); the reported values on the axis use the exact P2 field above
            import pyvista as pv
            Bv = np.asarray(Bvec)[bv.nodal_dofs].T                                    # (vertices, 3)
            cells = np.hstack([np.full((m.t.shape[1], 1), 4), m.t.T]).ravel()
            ug = pv.UnstructuredGrid(cells, np.full(m.t.shape[1], 10, np.uint8), m.p.T.copy())
            ug.point_data["B"] = Bv
            smp = pv.PolyData(pts[inside]).sample(ug)
            G[inside] = np.asarray(smp.point_data["B"])
        out["grid_B"] = G.reshape(len(gx), len(gz), 3)
        say(f"plane sampled ({int(inside.sum()):,} points)")
        out["grid_x"], out["grid_z"] = gx, gz
    out["seconds"] = time.time() - t0
    return out


def probe(bv, x, pts):
    """B (N, 3) at points (m) from the projected P2 vector field, component by component."""
    out = np.zeros((len(pts), 3))
    for c in range(3):
        sub = bv.split_bases()[c]
        out[:, c] = sub.probes(np.asarray(pts, float).T) @ x[bv.split_indices()[c]]
    return out


def main(job_path, out_path):
    job = json.load(open(job_path, encoding="utf-8"))
    res = solve(job)
    np.savez_compressed(out_path, **res)
    print(f"done: {res['cells']} cells, {res['dofs']} dofs, {res['seconds']:.1f} s")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
