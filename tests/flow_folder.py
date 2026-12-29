"""A Flow study's work folder with a pressure field that is known exactly, written the way the Flow window leaves it
after a run. Helper of the tests of "Flow Pressure" (no test of its own): the exact field is what a solved flow can not
offer.

    write(folder, grid, p, ...)      grid: a pyvista volume in METRES; p(X): pressure in Pa at the points X (n, 3) in mm
    box(lo, hi, h) / tube(R, L, nr, nt, nz)      volumes for it, sizes in mm

What is written, with the names and units of a real run (looked up in the folders of tests/verify_flow_pipe.py and
tests/verify_flow_cone.py):
  VTK/esi_<time>.vtk            the volume, one value per CELL (at its centre): p / density in m^2/s^2 for a liquid, the
                                absolute pressure in Pa with T and rho beside it for a gas
  VTK/walls/walls_<time>.vtk    its outer surface
  results_setup.json            the set-up and the verdict of the cross-check (only the Flow window writes it)
  case/system/functions         the density of the run; case/gas_run.json marks a gas run (every run writes them)
  postProcessing/forces_walls   force on the walls: total, pressure, friction
  unsettled.txt                 only when the run ended before it had settled
"""
import json
import os
import shutil
from dataclasses import asdict

import numpy as np


def box(lo, hi, h):
    """Brick of cubes of about h (mm) between the corners lo and hi (mm), as an unstructured volume in metres."""
    import pyvista as pv
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    n = np.maximum(np.rint((hi - lo) / h).astype(int), 1)
    g = pv.ImageData(dimensions=tuple(int(k) + 1 for k in n), spacing=tuple((hi - lo) / n / 1000.0),
                     origin=tuple(lo / 1000.0))
    return g.cast_to_unstructured_grid()


def tube(R, L, nr, nt, nz):
    """The fluid in a tube, z = 0 .. L (mm), as an unstructured volume in metres: nt FLAT facets around, as the wall of
    a flow mesh is flat between its points (the true wall lies up to R (1 - cos(pi / nt)) outside it)."""
    import pyvista as pv
    a = np.arange(nt) * 2 * np.pi / nt
    ring = np.concatenate([[[0.0, 0.0]]] + [np.stack([r * np.cos(a), r * np.sin(a)], 1)
                                             for r in R * np.arange(1, nr + 1) / nr])
    m = len(ring)
    z = np.linspace(0.0, L, nz + 1)
    P = np.concatenate([np.column_stack([ring, np.full(m, zz)]) for zz in z]) / 1000.0
    cells, kinds = [], []
    for k in range(nz):
        for j in range(nt):
            j2 = (j + 1) % nt
            t = [0, 1 + j, 1 + j2]
            cells += [6] + [q + k * m for q in t] + [q + (k + 1) * m for q in t]
            kinds.append(pv.CellType.WEDGE)
            for i in range(1, nr):
                q = [1 + (i - 1) * nt + j, 1 + i * nt + j, 1 + i * nt + j2, 1 + (i - 1) * nt + j2]
                cells += [8] + [c + k * m for c in q] + [c + (k + 1) * m for c in q]
                kinds.append(pv.CellType.HEXAHEDRON)
    return pv.UnstructuredGrid(np.array(cells), np.array(kinds, np.uint8), P)


def write(folder, grid, p, density=998.0, fluid="Water", gas=None, kind="internal", outlet=0.0, cross="verified",
          worst=0.02, message="", unsettled="", record=True, case=True, forces=((0, 0, 0), (0, 0, 0)), time=52,
          name="Flow 1"):
    """gas: None or the absolute pressure of the gas study (Pa). cross: verdict of the cross-check or None. record /
    case: False leaves results_setup.json / the case files away. forces: (pressure, friction) on the walls in N."""
    from flowstudio import model
    shutil.rmtree(folder, ignore_errors=True)
    os.makedirs(os.path.join(folder, "VTK", "walls"))
    g = grid.copy()
    val = np.asarray(p(np.asarray(g.cell_centers().points) * 1000.0), float) * np.ones(g.n_cells)
    if gas is None:
        g.cell_data["p"] = val / density
    else:
        g.cell_data["p"] = val                                       # absolute, Pa
        g.cell_data["T"] = np.full(g.n_cells, 288.15)
        g.cell_data["rho"] = val / (287.05 * 288.15)
    g.cell_data["U"] = np.zeros((g.n_cells, 3))
    g.save(os.path.join(folder, "VTK", f"esi_{time}.vtk"))
    surf = g.extract_surface(algorithm="dataset_surface") if _new_pyvista() else g.extract_surface()
    surf.save(os.path.join(folder, "VTK", "walls", f"walls_{time}.vtk"))
    st = model.Study(name=name, type=kind)
    st.fluid = dict(st.fluid, name=fluid, density=float(density))
    st.boundaries = [model.Boundary("inlet_velocity", [1], 1.0), model.Boundary("outlet_pressure", [2], float(outlet))]
    if gas is not None:
        st.gas.enabled, st.gas.pressure = True, float(gas)
    if record:
        d = asdict(st)
        d.pop("geo_sig", None)
        with open(os.path.join(folder, "results_setup.json"), "w", encoding="utf-8") as fh:
            json.dump({"setup": json.dumps(d, sort_keys=True, default=str), "plan": {},
                       "cross": None if cross is None else [cross, [], float(worst), message]}, fh)
    if case:
        os.makedirs(os.path.join(folder, "case", "system"))
        with open(os.path.join(folder, "case", "system", "functions"), "w", encoding="utf-8") as fh:
            # a gas run's file holds the density of the study's LIQUID, which was not used: as in a real folder
            fh.write(f"#includeFunc forcesIncompressible(name=forces_walls, patches=(walls), rhoInf={density:.9g}, "
                     "CofR=(0 0 0), pitchAxis=(0 1 0), log=yes)\n")
        if gas is not None:
            with open(os.path.join(folder, "case", "gas_run.json"), "w", encoding="utf-8") as fh:
                json.dump({"app": "rhoCentralFoam", "min_iter": 100}, fh)
    os.makedirs(os.path.join(folder, "postProcessing", "forces_walls", "0"))
    fp, fv = (np.asarray(v, float) for v in forces)
    with open(os.path.join(folder, "postProcessing", "forces_walls", "0", "force.dat"), "w", encoding="utf-8") as fh:
        fh.write("# Time total pressure viscous\n" + " ".join(f"{x:.9e}" for x in [time, *(fp + fv), *fp, *fv]) + "\n")
    if unsettled:
        with open(os.path.join(folder, "unsettled.txt"), "w", encoding="utf-8") as fh:
            fh.write(unsettled)
    return folder


def _new_pyvista():
    """pyvista from 0.47 asks which surface filter is meant."""
    import inspect

    import pyvista as pv
    return "algorithm" in inspect.signature(pv.UnstructuredGrid.extract_surface).parameters
