"""Windows-side wrapper: runs fenicsx_wsl.py with the Python of the Windows solver pack (conda-forge DOLFINx 0.11,
SciPy linear algebra, forms compiled by the pack's GCC) when the pack has FEniCSx, else with WSL's python3 (DOLFINx
0.10 from the Ubuntu packages, PETSc / SLEPc)."""
from __future__ import annotations

import json
import os
import sys

from ...core import native, wsl


def use_native():
    """FEniCSx runs on Windows itself: the solver pack has DOLFINx and the compiler for its forms."""
    return native.has("fenicsx") and native.has("gcc")


def main(job_path):
    job = json.load(open(job_path, encoding="utf-8"))
    nat = use_native()
    fp = (lambda p_: os.path.abspath(p_)) if nat else wsl.path        # a file name as the solver's Python sees it
    if job["study"].get("ortho"):
        from .ortho import C_tensor
        job["study"]["_C"] = C_tensor(job["study"]["ortho"]).ravel().tolist()
        if job["study"]["ortho"].get("layup"):
            # laminate: one stiffness tensor per ply; the ply of each element is in the mesh file (tet_ply)
            from . import laminate
            from .common import load_job
            st_, mesh_, _ = load_job(job_path)
            laminate.tet_ply(mesh_, st_.ortho)             # raises when the mesh does not match the layup
            if laminate.is_dome(st_.ortho):
                # laid on a dome (B16): one stiffness tensor per element in GLOBAL axes (the element's normal, hoop
                # and meridian at its centroid - as CalculiX and scikit-fem)
                import numpy as _np
                cf = job_path.replace(".json", "_Ccell.npy")
                _np.save(cf, laminate.element_tensors(mesh_, st_.ortho).reshape(-1, 81))
                job["study"]["_Ccell"] = fp(cf)
            elif laminate.is_cyl(st_.ortho):
                # wound on a cylinder: one stiffness tensor per element, handed over in a file
                import numpy as _np
                cf = job_path.replace(".json", "_Ccell.npy")
                _np.save(cf, laminate.element_tensors_rtz(mesh_, st_.ortho).reshape(-1, 81))
                job["study"]["_Ccell"] = fp(cf)                  # in local (radial, hoop, axial) axes
                pa_, za_ = laminate.cyl_axis(st_.ortho)
                job["study"]["_cyl"] = {"point": pa_.tolist(), "dir": za_.tolist(),
                                        "sphere": bool(laminate.is_sphere(st_.ortho))}
            else:
                job["study"]["_Cply"] = laminate.ply_tensors(st_.ortho).reshape(-1, 81).tolist()
        job_path = job_path.replace(".json", "_or.json")
        json.dump(job, open(job_path, "w", encoding="utf-8"))
    if job["study"]["type"] == "dynamic":
        # same step times, load multipliers and probe node as the other adapters
        from .common import load_job
        from .model import dyn_amplitude, dyn_times, dyn_probe_node
        st, mesh, _ = load_job(job_path)
        tt = dyn_times(st)
        job["study"].update(_dyn_t=tt.tolist(), _dyn_g=dyn_amplitude(st, tt).tolist(),
                            _probe=dyn_probe_node(st, mesh))
        job_path = job_path.replace(".json", "_dy.json")
        json.dump(job, open(job_path, "w", encoding="utf-8"))
    if job["study"]["type"] == "harmonic":
        # same response point and mode count rule as the other adapters (the rule is applied to FEniCSx's own modes)
        from .common import load_job
        from .model import dyn_probe_node
        from . import harmonic as hm
        st, mesh, _ = load_job(job_path)
        job["study"].update(_probe=dyn_probe_node(st, mesh), _rule=[float(x) for x in hm.mode_rule(st)])
        job_path = job_path.replace(".json", "_hm.json")
        json.dump(job, open(job_path, "w", encoding="utf-8"))
    if job["study"]["type"] == "shock":
        # the mode count rule is the study's (applied to FEniCSx's own modes)
        from .common import load_job
        from . import spectrum as sp
        st, _mesh, _ = load_job(job_path)
        job["study"].update(_rule=[float(x) for x in sp.mode_rule(st)])
        job_path = job_path.replace(".json", "_rs.json")
        json.dump(job, open(job_path, "w", encoding="utf-8"))
    if job["study"]["type"] == "nonlinear":
        # same plasticity parameters as the other adapters
        from .common import load_job
        from .model import plastic_params, mm_units
        st, _, _ = load_job(job_path)
        E = mm_units(st.material)[0]
        sy, et, H = plastic_params(st, E)
        job["study"]["_sy"], job["study"]["_H"] = sy, H
        if st.hyper:
            from .model import hyper_params
            job["study"]["_hyper"] = list(hyper_params(st))
        job_path = job_path.replace(".json", "_nl.json")
        json.dump(job, open(job_path, "w", encoding="utf-8"))
    if job["study"].get("body_materials"):
        # a different material per body: one row per element (E, nu, rho, k, alpha, density, cp), handed over in a file
        import numpy as _np
        from .common import load_job
        from .model import element_materials, has_body_materials
        st, mesh, _ = load_job(job_path)
        if has_body_materials(st):
            em = element_materials(st, mesh)
            cf = job_path.replace(".json", "_cellmat.npy")
            _np.save(cf, _np.stack([em[k] for k in ("E", "nu", "rho", "k", "alpha", "dens", "cp")], axis=1))
            job["study"]["_cellmat"] = fp(cf)
            job_path = job_path.replace(".json", "_bm.json")
            json.dump(job, open(job_path, "w", encoding="utf-8"))
    if job["study"].get("transient") and job["study"].get("phase_change"):
        # melting / solidification: per element k (W/(mm K)), rho cp (J/(mm^3 K)), rho L (J/mm^3, 0 = no melting),
        # solidus, liquidus (degC) - from the same material data the other solvers use
        import numpy as _np
        from .common import load_job
        from .model import element_materials
        st, mesh, _ = load_job(job_path)
        em = element_materials(st, mesh)
        has = _np.isfinite(em["L"])
        tab = _np.stack([em["k"], em["dens"] * em["cp"] * 1e-9, _np.where(has, em["dens"] * _np.nan_to_num(em["L"]) * 1e-9,
                                                                        0.0),
                         _np.where(has, _np.nan_to_num(em["Ts"]), 0.0), _np.where(has, _np.nan_to_num(em["Tl"]), 1.0),
                         has.astype(float)], axis=1)
        pf = job_path.replace(".json", "_phase.npy")
        _np.save(pf, tab)
        job["study"]["_phase"] = fp(pf)
        job_path = job_path.replace(".json", "_pc.json")
        json.dump(job, open(job_path, "w", encoding="utf-8"))
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fenicsx_wsl.py")
    if nat:
        r = native.run_python(script, [job_path, job["mesh"], job["out"]], cwd=os.getcwd(),
                              extra_env={"OMP_NUM_THREADS": "4"})
        with open("fenicsx.log", "w", encoding="utf-8", errors="replace") as fh:
            fh.write((r.stdout or "") + (r.stderr or ""))
        if r.returncode != 0 or not os.path.exists(job["out"]):
            log = ((r.stdout or "") + (r.stderr or "")).strip().splitlines()
            raise SystemExit("FEniCSx (Windows build) failed:\n" + "\n".join(log[-15:]))
        return
    # the solver distro (has the apt packages): the one the availability check imports DOLFINx in (solvers._wsl_py:
    # wsl.distro_for("ccx")). The first distro with a python3 was kept whenever ccx was anywhere, and it may have no
    # DOLFINx (review 2026-12-24)
    distro = wsl.distro_for("ccx") or wsl.distro_for("python3")
    if not distro:
        raise SystemExit("FEniCSx is not installed: neither the Windows solver pack nor WSL has it")
    here = wsl.path(os.getcwd())
    cmd = (f"{wsl.fenicsx_ready(os.getcwd())}cd {__import__('shlex').quote(here)} && OMP_NUM_THREADS=4 python3 {wsl.q(script)} "
           f"{wsl.q(job_path)} {wsl.q(job['mesh'])} {wsl.q(job['out'])} > fenicsx.log 2>&1; echo rc=$?")
    r = wsl.run(distro, cmd)
    if "rc=0" not in r.stdout:
        log = open("fenicsx.log", encoding="utf-8", errors="replace").read() if os.path.exists("fenicsx.log") else ""
        raise SystemExit("FEniCSx failed:\n" + "\n".join(log.strip().splitlines()[-15:]))


if __name__ == "__main__":
    main(sys.argv[1])
