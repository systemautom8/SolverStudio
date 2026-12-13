"""Spatially varying pressure loads ("pressure field"): from a Flow study's result, or a linear field.

study.pfield_src describes where the pressure comes from; `resolve(study, mesh)` evaluates it at the nodes of the
mesh the structural solvers will use (MPa, positive = pushing into the face) and stores it in study.pfield.
Sources:
  {"kind": "linear", "p0": MPa at `origin`, "grad": [dp/dx, dp/dy, dp/dz] MPa/mm, "origin": [x, y, z] mm}
  {"kind": "flow", "dir": <work folder of a FlowStudio run>, "rho": fluid density kg/m^3, "p_ref": Pa (gauge
   reference subtracted, default 0)}   - the wall pressure of the last saved flow time, sampled at the nodes
"""
from __future__ import annotations

import glob
import os
import re

import numpy as np


def flow_volume_file(flow_dir):
    """Latest volume VTK of a FlowStudio / OpenFOAM run (foamToVTK output: <dir>/VTK/<case>_<time>.vtk)."""
    files = glob.glob(os.path.join(flow_dir, "VTK", "*.vtk"))
    timed = []
    for f in files:
        m = re.search(r"_([0-9.eE+-]+)\.vtk$", f)
        if m:
            timed.append((float(m.group(1)), f))
    if not timed:
        raise RuntimeError(f"No flow result found in {flow_dir} (expected VTK/<case>_<time>.vtk - run the Flow study "
                           "first, then choose its work folder).")
    return sorted(timed)[-1][1]


def sample_flow_pressure(flow_dir, points_mm, rho, p_ref=0.0):
    """Static gauge pressure (MPa) of a flow result at points (mm). OpenFOAM's incompressible p is p / rho (m^2/s^2)."""
    import pyvista as pv
    g = pv.read(flow_volume_file(flow_dir))
    if "p" not in g.array_names:
        raise RuntimeError("The flow result has no pressure field 'p'.")
    if "p" in g.cell_data:
        g = g.cell_data_to_point_data()
    X = np.asarray(points_mm, float) / 1000.0                             # flow results are in metres
    # The structure's wall nodes lie on the true curved wall; the flow mesh's wall is faceted, so some lie just
    # outside it. A snapped probe there EXTRAPOLATES the cell's interpolation (spikes of thousands of Pa found
    # 2026-12-09 in the coupling benchmark). Move every point onto the closest point of the flow mesh first
    # (points inside stay where they are), then interpolate there.
    if len(X):
        _ci, X = g.find_closest_cell(X, return_closest_point=True)
    pts = pv.PolyData(np.asarray(X, float).reshape(-1, 3))
    s = pts.sample(g, tolerance=1e-6 * g.length, snap_to_closest_point=True)
    p = np.asarray(s["p"], float)
    return (p * float(rho) - float(p_ref)) * 1e-6                          # Pa -> MPa


def resolve(study, mesh):
    """Fill study.pfield (nodal MPa, mesh node order) from study.pfield_src. No source -> nothing to do."""
    src = study.pfield_src
    if not src:
        return study
    X = np.asarray(mesh.nodes, float)
    if src.get("kind") == "linear":
        p = float(src.get("p0", 0.0)) + (X - np.asarray(src.get("origin", [0, 0, 0]), float)) @ np.asarray(src["grad"], float)
    elif src.get("kind") == "flow":
        faces = [f for l in study.loads if l.kind == "pressure_field" for f in l.faces]
        p = np.zeros(len(X))
        nd = mesh.face_nodes(faces) if faces else np.arange(len(X))
        if getattr(mesh, "quadratic", False):                              # include the faces' mid-side nodes
            from .common import face_node_ids
            nd = face_node_ids(mesh, faces)
        from ...core.vtk_safe import off_thread           # VTK reading: never in a worker thread (deadlock)
        p[nd] = off_thread(sample_flow_pressure, src["dir"], X[nd], src.get("rho", 1000.0), src.get("p_ref", 0.0))
    else:
        raise RuntimeError(f"unknown pressure-field source {src.get('kind')}")
    study.pfield = [float(v) for v in p]
    return study
