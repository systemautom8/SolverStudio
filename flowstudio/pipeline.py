"""Study -> surface tessellation -> OpenFOAM case -> Job. Shared by the GUI and the tests."""
from __future__ import annotations

import os

import numpy as np

from . import case, checks, foam, geometry, results
from .model import Study, asdict


def geometry_job(study: Study) -> dict:
    """The geometry as every mesher of a study gets it (picking surface, OpenFOAM's STL, SU2's tetrahedra): with the kind
    of flow, which decides what several bodies in one file mean (geometry.join_bodies). One place, so all of them see the
    same faces with the same numbers."""
    return dict(asdict(study.geometry), flow=study.type)


def tessellate(study: Study, workdir: str, log=None) -> geometry.MeshData:
    """Coarse surface for display and face picking (same face ids as the STL export)."""
    return geometry.run_mesher(geometry_job(study), "tess", 1.0, 0.3, workdir, log=log)


def surface(study: Study, workdir: str, tess: geometry.MeshData | None = None, log=None) -> geometry.MeshData:
    size = results.surface_size(study)
    if size <= 0:          # CAD file: 1/150 of the bounding-box diagonal, capped by the thinnest dimension
        t = tess or tessellate(study, workdir, log)
        ext = t.nodes.max(0) - t.nodes.min(0)
        size = max(min(np.linalg.norm(ext) / 150, ext.min() / 6), 1e-3)
    return geometry.run_mesher(geometry_job(study), "surf", size, 0.3, workdir, log=log)


def prepare(study: Study, workdir: str, install: dict, tess=None, log=None, ranks: int = 0, deform=None):
    """Write the case. Returns (surface, plan, ranks).
    deform: optional callable(surface) -> (N, 3) displacement of the surface nodes in mm; the flow is then meshed
    and solved on the moved surface (two-way coupling with a structure, solverstudio.modules.structural.fsi)."""
    os.makedirs(workdir, exist_ok=True)
    if not foam.esi_env(install):
        if study.gas.enabled:
            raise case.CaseError("Compressible gas flow is solved by OpenFOAM v2412, which is not installed "
                                 "(Help > Solvers shows how to install it).")
        raise case.CaseError(checks.ONLY_13)
    surf = surface(study, workdir, tess, log)
    if deform is not None:
        surf.nodes = np.asarray(surf.nodes, float) + np.asarray(deform(surf), float)
    pl = case.plan(study, surf)
    # explicit time-marching (gas) needs tens of thousands of cheap steps: use many more processes per cell
    n = ranks or study.solve.threads or foam.default_ranks(install, pl["est_cells"] * (5 if study.gas.enabled else 1))
    if install.get("native"):
        n = 1               # the Windows build runs as one process, whatever the study asks (foam.SERIAL_NOTE)
    pl = case.write_case(study, surf, os.path.join(workdir, "case"), n)
    checks.save_plan(pl, workdir)
    return surf, pl, n


def make_job(study: Study, workdir: str, install: dict, ranks: int, mesh_only=False, on_done=None, **callbacks):
    def done(ok, msg):
        if ok and not mesh_only:
            checks.write_notes(study, workdir)      # what the set-up and the run's own files say, beside the results
        if on_done:
            on_done(ok, msg)
    return foam.Job(install, workdir, ranks, study.solve.max_iterations, mesh_only=mesh_only,
                    goal_tol=study.solve.goal_tolerance, on_done=done, **callbacks)


def run_blocking(study: Study, workdir: str, log=print, tess=None, deform=None):
    """Prepare + run and wait (tests, scripts). Returns (plan, result dict, job)."""
    import threading
    inst = foam.find_install()
    if not inst:
        raise RuntimeError("OpenFOAM was not found (neither the Windows solver pack nor WSL has it)")
    surf, pl, n = prepare(study, workdir, inst, tess=tess, deform=deform)
    log(f"plan: cell {pl['cell_mm']:.3g} mm, est. {pl['est_cells']:,.0f} cells, Re {pl['Re']:.4g}, "
        f"{pl['regime']}, {n} ranks, {foam.describe(inst)}")
    done, res = threading.Event(), {}
    job = make_job(study, workdir, inst, n, on_done=lambda ok, m: (res.update(ok=ok, msg=m), done.set()))
    job.start()
    done.wait()
    log(f"run: {res}")
    return pl, res, job
