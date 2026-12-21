"""Axisymmetric (r, z) mesh of a coil with an optional iron core in air - Gmsh, written for both solvers.

Regions (physical tags): 1 core, 2 coil, 3 air, 10 outer boundary (A = 0), 11 axis (A = 0). Lengths in metres.
Outputs: mesh.msh (MSH 2.2, for GetDP; x = r, y = z) and mesh.npz (nodes, triangles, region per triangle,
boundary edges) for FEniCSx - the identical mesh.
    python -m solverstudio.modules.magnetics.mesh job.json outdir
"""
import json
import os
import sys

import numpy as np


def build(job, outdir):
    import gmsh
    r1, r2, h = job["r1"], job["r2"], job["h"]
    rc, hc = job.get("core_r", 0.0), job.get("core_h", 0.0)
    size = max(r2, h / 2, hc / 2)
    Rout = job.get("air_factor", 12.0) * size
    lc_coil = job.get("lc") or min(r2 - r1, h) / 6.0
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    air = occ.addDisk(0, 0, 0, Rout, Rout)
    cut = occ.addRectangle(-2 * Rout, -2 * Rout, 0, 2 * Rout, 4 * Rout)        # remove r < 0
    occ.cut([(2, air)], [(2, cut)])
    coil = occ.addRectangle(r1, -h / 2, 0, r2 - r1, h)
    parts = [(2, coil)]
    core = None
    if rc > 0 and hc > 0:
        core = occ.addRectangle(0, -hc / 2, 0, rc, hc)
        parts.append((2, core))
    out, m = occ.fragment([(2, air)], parts)
    occ.synchronize()
    surf = [t for (_, t) in gmsh.model.getEntities(2)]

    def inside(t, x0, x1, y0, y1):
        c = occ.getCenterOfMass(2, t)
        return x0 < c[0] < x1 and y0 < c[1] < y1
    s_coil = [t for t in surf if inside(t, r1, r2, -h / 2, h / 2) and abs(occ.getMass(2, t) - (r2 - r1) * h) < 1e-9 * max((r2 - r1) * h, 1e-12) + 1e-15]
    s_core = [t for t in surf if rc > 0 and hc > 0 and inside(t, 0, rc, -hc / 2, hc / 2) and abs(occ.getMass(2, t) - rc * hc) < 1e-6 * rc * hc]
    s_air = [t for t in surf if t not in s_coil and t not in s_core]
    # (an iron core needs both a radius and a length - "radius or length 0 = air core"; found 2026-12-13: a radius
    # with length 0 failed here)
    if len(s_coil) != 1 or (rc > 0 and hc > 0 and len(s_core) != 1):
        raise SystemExit(f"region detection failed: coil {s_coil}, core {s_core} (do the coil and core overlap?)")
    gmsh.model.addPhysicalGroup(2, s_core, 1) if s_core else None
    gmsh.model.addPhysicalGroup(2, s_coil, 2)
    gmsh.model.addPhysicalGroup(2, s_air, 3)
    axis, outer = [], []
    tol = 1e-4 * Rout                                   # gmsh pads bounding boxes by ~1e-7
    for (_, c) in gmsh.model.getEntities(1):
        x0, y0, _, x1, y1, _ = gmsh.model.getBoundingBox(1, c)
        if abs(x0) < tol and abs(x1) < tol:
            axis.append(c)                               # on r = 0
        elif x1 > Rout - tol:
            outer.append(c)                              # the outer arc reaches r = Rout
    if not axis or not outer:
        raise SystemExit(f"boundary detection failed: axis {axis}, outer {outer}")
    gmsh.model.addPhysicalGroup(1, outer, 10)
    gmsh.model.addPhysicalGroup(1, axis, 11)
    # size field: fine in and around the coil / core, growing to the outer boundary
    f = gmsh.model.mesh.field.add("Box")
    ext = max(r2, rc) * 1.5
    zext = max(h, hc) / 2 * 1.5
    gmsh.model.mesh.field.setNumber(f, "VIn", lc_coil)
    gmsh.model.mesh.field.setNumber(f, "VOut", Rout / 12.0)
    gmsh.model.mesh.field.setNumber(f, "XMin", 0.0)
    gmsh.model.mesh.field.setNumber(f, "XMax", ext)
    gmsh.model.mesh.field.setNumber(f, "YMin", -zext)
    gmsh.model.mesh.field.setNumber(f, "YMax", zext)
    gmsh.model.mesh.field.setNumber(f, "Thickness", Rout / 2.0)
    gmsh.model.mesh.field.setAsBackgroundMesh(f)
    for k in ("Mesh.MeshSizeExtendFromBoundary", "Mesh.MeshSizeFromPoints", "Mesh.MeshSizeFromCurvature"):
        gmsh.option.setNumber(k, 0)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.model.mesh.generate(2)
    os.makedirs(outdir, exist_ok=True)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.write(os.path.join(outdir, "mesh.msh"))
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    order = np.argsort(tags)
    tags, xyz = tags[order], xyz.reshape(-1, 3)[order]
    lut = {int(t): i for i, t in enumerate(tags)}
    tris, reg = [], []
    for ph in (1, 2, 3):
        for ent in (gmsh.model.getEntitiesForPhysicalGroup(2, ph) if ph in [p for (_, p) in gmsh.model.getPhysicalGroups(2)] else []):
            _, _, nodes = gmsh.model.mesh.getElements(2, ent)
            t = np.array([lut[int(n)] for n in nodes[0]]).reshape(-1, 3)
            tris.append(t)
            reg.append(np.full(len(t), ph))
    tris, reg = np.vstack(tris), np.concatenate(reg)
    used = np.unique(tris)
    remap = -np.ones(len(tags), np.int64)
    remap[used] = np.arange(len(used))
    part = os.path.join(outdir, "mesh.part.npz")          # complete or not there: the folder is used again
    np.savez(part, nodes=xyz[used][:, :2], tris=remap[tris], region=reg, Rout=Rout)
    os.replace(part, os.path.join(outdir, "mesh.npz"))
    gmsh.finalize()
    return {"nodes": int(len(used)), "triangles": int(len(tris)), "Rout": Rout}


if __name__ == "__main__":
    print(json.dumps(build(json.load(open(sys.argv[1])), sys.argv[2])))
