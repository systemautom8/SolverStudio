"""Body-fitted tetra mesh for SU2 (child process):  python -m solverstudio.modules.cfd.su2_mesh job.json

job: {"geometry": {...}, "mode": "internal"|"external", "patches": {name: [face ids]} (internal),
      "domain": [xlo,ylo,zlo,xhi,yhi,zhi] mm, "axis": int, "sign": +-1, "ideal": [frictionless face ids] (external),
      "h_surf": mm, "h_far": mm, "out": path.su2}
Markers: internal -> one per patch + "walls"; external -> "body", "ideal", "inlet", "outlet", "farfield" (if they have
faces).
Coordinates are written in metres.
"""
import json
import sys

import numpy as np


def main(job_path):
    import gmsh
    from flowstudio.geometry import _build        # the build of the OpenFOAM surface: same faces, same numbers
    job = json.load(open(job_path))
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 1)
    gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    gmsh.model.add("su2")
    _build(gmsh, job["geometry"])
    occ = gmsh.model.occ
    hs, hf = float(job["h_surf"]), float(job["h_far"])
    if job["mode"] == "internal":
        vols = [t for _, t in gmsh.model.getEntities(3)]
        groups = {k: [int(f) for f in v] for k, v in job["patches"].items()}
        used = {f for v in groups.values() for f in v}
        groups["walls"] = [int(t) for _, t in gmsh.model.getEntities(2) if int(t) not in used]
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 16)
        fluid = vols

        rim = float(job.get("rim_refine", 0.0))
        inlets = [int(f) for f in job.get("inlets", [])]
        narrow = job.get("narrow") or []
        fields = []
        for e in narrow:                    # smaller cells along the walls of narrow passages, as in OpenFOAM's mesh
            fd = gmsh.model.mesh.field.add("Distance")
            gmsh.model.mesh.field.setNumbers(fd, "SurfacesList", [int(f) for f in e["faces"]])
            gmsh.model.mesh.field.setNumber(fd, "Sampling", 100)
            th = gmsh.model.mesh.field.add("Threshold")
            for k, v in (("InField", fd), ("DistMin", e["dist"]), ("DistMax", e["dist"] + 4.0 * hs), ("SizeMin", e["h"]),
                         ("SizeMax", hs)):
                gmsh.model.mesh.field.setNumber(th, k, v)
            fields.append(th)
        if rim > 0 and inlets:
            # Fine cells along the rim of the velocity inlets (where the inlet meets the no-slip wall). SU2 is
            # vertex-based: the rim nodes belong to the wall and carry no velocity, so the inlet speed is scaled up
            # to deliver the flow (su2.inlet_area_ratio / run_calibrated) - the plug then carries more kinetic
            # energy than the specified one, by about (area ratio)^2 - 1, and the pressure drop of a developing
            # flow rises with it. Pipe example (level 3, 2026-12-07): SU2 10.49 Pa against OpenFOAM 9.81 Pa and
            # Shah's developing-flow correlation 9.78 Pa. A rim band of rim x h_surf cells shrinks the dead area.
            curves = sorted({abs(int(c)) for f in inlets
                             for _, c in gmsh.model.getBoundary([(2, f)], combined=False, oriented=False)})
            fd = gmsh.model.mesh.field.add("Distance")
            gmsh.model.mesh.field.setNumbers(fd, "CurvesList", curves)
            gmsh.model.mesh.field.setNumber(fd, "Sampling", 200)
            th = gmsh.model.mesh.field.add("Threshold")
            gmsh.model.mesh.field.setNumber(th, "InField", fd)
            gmsh.model.mesh.field.setNumber(th, "DistMin", 0.0)
            gmsh.model.mesh.field.setNumber(th, "DistMax", 3.0 * hs)
            gmsh.model.mesh.field.setNumber(th, "SizeMin", rim * hs)
            gmsh.model.mesh.field.setNumber(th, "SizeMax", hs)
            fields.append(th)
        if len(fields) > 1:
            mn = gmsh.model.mesh.field.add("Min")
            gmsh.model.mesh.field.setNumbers(mn, "FieldsList", fields)
            fields.append(mn)
        if fields:
            gmsh.model.mesh.field.setAsBackgroundMesh(fields[-1])
        least = min([0.3, rim if rim > 0 and inlets else 0.3] + [e["h"] / hs for e in narrow])

        def sizes(k):
            gmsh.option.setNumber("Mesh.MeshSizeMax", hs * k)
            gmsh.option.setNumber("Mesh.MeshSizeMin", hs * least * k)
    else:
        body = gmsh.model.getEntities(3)
        # the part's faces get new numbers when it is cut out of the box: its Ideal faces are found again by centre and
        # area (until 2026-12-25 SU2 gave them friction like every other face, while OpenFOAM left it out)
        ideal = [(np.array(occ.getCenterOfMass(2, int(f))), occ.getMass(2, int(f))) for f in job.get("ideal", [])]
        lo, hi = np.array(job["domain"][:3]), np.array(job["domain"][3:])
        box = occ.addBox(*lo, *(hi - lo))
        out, _ = occ.cut([(3, box)], body, removeObject=True, removeTool=True)
        occ.synchronize()
        fluid = [t for d, t in out if d == 3]
        ax, sg = int(job["axis"]), float(job["sign"])
        groups = {"body": [], "ideal": [], "inlet": [], "outlet": [], "farfield": []}
        tol = 1e-6 * float(np.linalg.norm(hi - lo))

        def is_ideal(f):
            c, a = np.array(occ.getCenterOfMass(2, f)), occ.getMass(2, f)
            return any(np.linalg.norm(c - c0) < tol and abs(a - a0) < 1e-6 * a0 for c0, a0 in ideal)
        for _, f in gmsh.model.getBoundary([(3, v) for v in fluid], oriented=False):
            b = np.array(gmsh.model.getBoundingBox(2, f))
            flo, fhi = b[:3], b[3:]
            on = [i for i in range(3) if (abs(flo[i] - lo[i]) < tol and abs(fhi[i] - lo[i]) < tol) or
                  (abs(flo[i] - hi[i]) < tol and abs(fhi[i] - hi[i]) < tol)]
            if not on:
                groups["ideal" if is_ideal(int(f)) else "body"].append(int(f))
            elif on[0] == ax:
                upstream = abs(flo[ax] - (lo[ax] if sg > 0 else hi[ax])) < tol
                groups["inlet" if upstream else "outlet"].append(int(f))
            else:
                groups["farfield"].append(int(f))
        if len(groups["ideal"]) != len(ideal):
            raise RuntimeError(f"{len(ideal)} Ideal faces are set, {len(groups['ideal'])} were found again on the part in "
                               "the flow")
        fd = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(fd, "SurfacesList", groups["body"] + groups["ideal"])
        L = float(job.get("L", 10 * hs))
        th = gmsh.model.mesh.field.add("Threshold")
        gmsh.model.mesh.field.setNumber(th, "InField", fd)
        for k, v in (("DistMin", 0.15 * L), ("DistMax", 2.5 * L)):
            gmsh.model.mesh.field.setNumber(th, k, v)
        wake = gmsh.model.mesh.field.add("Box")
        blo, bhi = np.array(job["body_bbox"][:3]), np.array(job["body_bbox"][3:])
        wlo, whi = blo - 0.5 * L, bhi + 0.5 * L
        if sg > 0:
            whi[ax] = bhi[ax] + 3 * L
        else:
            wlo[ax] = blo[ax] - 3 * L
        for k, v in (("XMin", wlo[0]), ("XMax", whi[0]), ("YMin", wlo[1]),
                     ("YMax", whi[1]), ("ZMin", wlo[2]), ("ZMax", whi[2]), ("Thickness", L)):
            gmsh.model.mesh.field.setNumber(wake, k, v)
        mn = gmsh.model.mesh.field.add("Min")
        gmsh.model.mesh.field.setNumbers(mn, "FieldsList", [th, wake])
        gmsh.model.mesh.field.setAsBackgroundMesh(mn)
        for o in ("Mesh.MeshSizeFromPoints", "Mesh.MeshSizeExtendFromBoundary"):
            gmsh.option.setNumber(o, 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 24)

        def sizes(k):
            gmsh.model.mesh.field.setNumber(th, "SizeMin", hs * k)
            gmsh.model.mesh.field.setNumber(th, "SizeMax", hf * k)
            gmsh.model.mesh.field.setNumber(wake, "VIn", 2.5 * hs * k)
            gmsh.model.mesh.field.setNumber(wake, "VOut", hf * k)
            gmsh.option.setNumber("Mesh.MeshSizeMax", hf * k)
    for name, faces in groups.items():
        if faces:
            gmsh.model.addPhysicalGroup(2, faces, name=name)
    gmsh.model.addPhysicalGroup(3, fluid, name="fluid")
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10)
    gmsh.option.setNumber("Mesh.Optimize", 1)
    # Deterministic meshing: Gmsh's parallel meshers give a slightly different mesh on every run (found
    # 2026-12-06: the same box produced two different wall triangulations). One thread -> the same model always
    # gets the same mesh, so results are reproducible to the last digit.
    gmsh.option.setNumber("General.NumThreads", 1)
    for _k in ("Mesh.MaxNumThreads1D", "Mesh.MaxNumThreads2D", "Mesh.MaxNumThreads3D"):
        gmsh.option.setNumber(_k, 1)
    sizes(1.0)
    gmsh.model.mesh.generate(3)
    if sum(len(e) for e in gmsh.model.mesh.getElements(3)[1]) == 0:
        raise RuntimeError("the volume mesh is empty")
    gmsh.option.setNumber("Mesh.ScalingFactor", 1e-3)                # written in metres
    tags = gmsh.model.mesh.getNodes()[0]
    gmsh.option.setNumber("Mesh.SaveAll", 0)
    gmsh.write(job["out"])
    if job.get("also_msh"):                                           # same mesh for OpenFOAM (gmshToFoam)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.write(job["out"].replace(".su2", ".msh"))
    ntet = sum(len(e) for e in gmsh.model.mesh.getElements(3)[1])
    print(f"SU2 mesh: {len(tags)} nodes, {ntet} tetrahedra, markers {[k for k, v in groups.items() if v]}")
    gmsh.finalize()


if __name__ == "__main__":
    main(sys.argv[1])
