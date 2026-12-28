"""Kratos adapter for shells and beams (StructuralMechanicsApplication).

Shells: ShellThinElementCorotational3D4N / 3D3N (thin, discrete Kirchhoff) used linearly; beams:
CrLinearBeamElement3D2N (Euler-Bernoulli, LOCAL_AXIS_2 = the section's width direction). Pressure is Kratos' own
SurfaceLoadCondition with POSITIVE_FACE_PRESSURE, mass its own element mass. Independent of CalculiX, which expands
shells and beams into solid elements.

    python -m solverstudio.modules.shells.kratos_shell model.json result.npz
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

from .model import ShellModel, ShellResult, save_result, section_props

SHELL_EL = {3: "ShellThinElementCorotational3D3N", 4: "ShellThinElementCorotational3D4N"}
COND = {3: "SurfaceLoadCondition3D3N", 4: "SurfaceLoadCondition3D4N"}


def _f(x):
    return f"{float(x):.15e}"


def _v(x, m):
    """A load value. Buckling: Kratos' prebuckling strategy uses TIME as the load factor (it sets TIME itself and
    re-evaluates the load processes), so the reference load is written as a function of t."""
    return f"{float(x):.15e}*t" if m.analysis == "buckling" else float(x)


def write_mdpa(m: ShellModel, path):
    P = np.asarray(m.nodes, float)
    L = ["Begin ModelPartData", "End ModelPartData"]
    for k in range(len(m.shells) + len(m.beams)):
        L += [f"Begin Properties {k + 1}", "End Properties"]
    L += ["Begin Nodes"] + [f" {i + 1} {_f(p[0])} {_f(p[1])} {_f(p[2])}" for i, p in enumerate(P)] + ["End Nodes"]
    eid, groups = 1, {}
    for gi, g in enumerate(m.shells):
        c = np.asarray(g["conn"], int)
        ids = []
        L.append(f"Begin Elements {SHELL_EL[c.shape[1]]}")
        for row in c:
            L.append(f" {eid} {gi + 1} " + " ".join(str(int(x) + 1) for x in row))
            ids.append(eid)
            eid += 1
        L.append("End Elements")
        groups[f"SH{gi}"] = (np.unique(c) + 1, ids, [])
    axis_data = []
    for bi, g in enumerate(m.beams):
        c = np.asarray(g["conn"], int)
        pid = len(m.shells) + bi + 1
        ids = []
        # buckling needs the geometric stiffness: the corotational (nonlinear) beam; otherwise the linear one
        L.append("Begin Elements " + ("CrBeamElement3D2N" if m.analysis == "buckling" else "CrLinearBeamElement3D2N"))
        o = np.asarray(g.get("orient", [0, 0, 1]), float)
        for row in c:
            L.append(f" {eid} {pid} {int(row[0]) + 1} {int(row[1]) + 1}")
            ax = P[row[1]] - P[row[0]]
            ax /= np.linalg.norm(ax)
            y = o - ax * (o @ ax)                       # width direction, made normal to the beam
            y /= np.linalg.norm(y)
            axis_data.append(f" {eid} [3] ({_f(y[0])},{_f(y[1])},{_f(y[2])})")
            ids.append(eid)
            eid += 1
        L.append("End Elements")
        groups[f"BM{bi}"] = (np.unique(c) + 1, ids, [])
    if axis_data:
        L += ["Begin ElementalData LOCAL_AXIS_2"] + axis_data + ["End ElementalData"]
    cid = 1
    for k, pr in enumerate(m.pressures):
        c = np.asarray(m.shells[int(pr["group"])]["conn"], int)
        if pr.get("elems") is not None:
            c = c[np.asarray(pr["elems"], int)]
        cids = []
        L.append(f"Begin Conditions {COND[c.shape[1]]}")
        for row in c:
            L.append(f" {cid} 1 " + " ".join(str(int(x) + 1) for x in row))
            cids.append(cid)
            cid += 1
        L.append("End Conditions")
        groups[f"PR{k}"] = (np.unique(c) + 1, [], cids)
    for k, f in enumerate(m.forces):
        cids = []
        for kind in ("PointLoadCondition3D1N", "PointMomentCondition3D1N"):
            L.append(f"Begin Conditions {kind}")
            for n in f["nodes"]:
                L.append(f" {cid} 1 {int(n) + 1}")
                cids.append(cid)
                cid += 1
            L.append("End Conditions")
        nn = len(f["nodes"])
        groups[f"FL{k}"] = (np.array(f["nodes"], int) + 1, [], cids[:nn])
        groups[f"FM{k}"] = (np.array(f["nodes"], int) + 1, [], cids[nn:])
    for k, b in enumerate(m.bcs):
        groups[f"BC{k}"] = (np.array(b["nodes"], int) + 1, [], [])
    for name, (nodes, els, conds) in groups.items():
        L += [f"Begin SubModelPart {name}", " Begin SubModelPartNodes"] + [f"  {int(n)}" for n in nodes]
        L += [" End SubModelPartNodes", " Begin SubModelPartElements"] + [f"  {e}" for e in els]
        L += [" End SubModelPartElements", " Begin SubModelPartConditions"] + [f"  {c}" for c in conds]
        L += [" End SubModelPartConditions", "End SubModelPart"]
    with open(path, "w", encoding="ascii") as fh:
        fh.write("\n".join(L) + "\n")


def _materials(m: ShellModel):
    props = []
    for gi, g in enumerate(m.shells):
        props.append({"model_part_name": f"Structure.SH{gi}", "properties_id": gi + 1, "Material": {
            "constitutive_law": {"name": "LinearElasticPlaneStress2DLaw"},
            "Variables": {"YOUNG_MODULUS": m.E, "POISSON_RATIO": m.nu, "DENSITY": m.rho, "THICKNESS": float(g["t"])},
            "Tables": {}}})
    for bi, g in enumerate(m.beams):
        s = section_props(g["section"])
        props.append({"model_part_name": f"Structure.BM{bi}", "properties_id": len(m.shells) + bi + 1, "Material": {
            "constitutive_law": {"name": "BeamConstitutiveLaw"},
            "Variables": {"YOUNG_MODULUS": m.E, "POISSON_RATIO": m.nu, "DENSITY": m.rho, "CROSS_AREA": s["A"],
                          # Kratos: I22 about local axis 2 (LOCAL_AXIS_2 = section width y), I33 about local 3 (z)
                          "I22": s["Iy"], "I33": s["Iz"], "TORSIONAL_INERTIA": s["J"]},
            "Tables": {}}})
    return {"properties": props}


def run(m: ShellModel, workdir) -> ShellResult:
    import KratosMultiphysics as KM
    import KratosMultiphysics.StructuralMechanicsApplication as SMA
    import KratosMultiphysics.LinearSolversApplication  # noqa: F401
    from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import \
        StructuralMechanicsAnalysis

    os.makedirs(workdir, exist_ok=True)
    here = os.getcwd()
    os.chdir(workdir)                       # Kratos reads the mdpa / materials by name (child process only)
    try:
        write_mdpa(m, "model.mdpa")
        with open("materials.json", "w") as fh:
            json.dump(_materials(m), fh)
        cons = []
        for k, b in enumerate(m.bcs):
            d = set(int(x) for x in b["dofs"])
            for var, dofs in (("DISPLACEMENT", (1, 2, 3)), ("ROTATION", (4, 5, 6))):
                c = [x in d for x in dofs]
                if any(c):
                    cons.append({"python_module": "assign_vector_variable_process",
                                 "kratos_module": "KratosMultiphysics",
                                 "Parameters": {"model_part_name": f"Structure.BC{k}", "variable_name": var,
                                                "constrained": c, "value": [0.0 if x else None for x in c],
                                                "interval": [0.0, "End"]}})
        loads = []
        for k, pr in enumerate(m.pressures):
            loads.append({"python_module": "assign_scalar_variable_to_conditions_process",
                          "kratos_module": "KratosMultiphysics",
                          "Parameters": {"model_part_name": f"Structure.PR{k}",
                                         "variable_name": "POSITIVE_FACE_PRESSURE",
                                         "value": _v(float(pr["p"]), m), "interval": [0.0, "End"]}})
        for k, f in enumerate(m.forces):
            F = [float(x) for x in f["F"]]
            for name, var, v in ((f"FL{k}", "POINT_LOAD", F[:3]), (f"FM{k}", "POINT_MOMENT", F[3:])):
                if any(v):
                    loads.append({"python_module": "assign_vector_variable_to_conditions_process",
                                  "kratos_module": "KratosMultiphysics",
                                  "Parameters": {"model_part_name": f"Structure.{name}", "variable_name": var,
                                                 "value": [_v(x, m) for x in v], "interval": [0.0, "End"]}})
        if np.linalg.norm(m.gravity) > 0:
            loads.append({"python_module": "assign_vector_variable_process", "kratos_module": "KratosMultiphysics",
                          "Parameters": {"model_part_name": "Structure", "variable_name": "VOLUME_ACCELERATION",
                                         # scaled by the load factor in buckling like every other load (it was
                                         # constant there while CalculiX's *BUCKLE scales GRAV - review 2026-12-24)
                                         "constrained": [False] * 3, "value": [_v(x, m) for x in m.gravity],
                                         "interval": [0.0, "End"]}})
        st = {"solver_type": "Static", "model_part_name": "Structure", "domain_size": 3, "echo_level": 0,
              "analysis_type": "linear", "time_stepping": {"time_step": 1.0},
              "model_import_settings": {"input_type": "mdpa", "input_filename": "model"},
              "material_import_settings": {"materials_filename": "materials.json"},
              "linear_solver_settings": {"solver_type": "LinearSolversApplication.sparse_lu"},
              "rotation_dofs": True}
        if m.analysis == "frequency":
            del st["analysis_type"], st["linear_solver_settings"]
            st["solver_type"] = "eigen_value"
            st["eigensolver_settings"] = {"solver_type": "spectra_sym_g_eigs_shift",
                                          "number_of_eigenvalues": int(m.n_modes), "normalize_eigenvectors": True,
                                          "max_iteration": 1000, "shift": 0.0, "echo_level": 0}
        elif m.analysis == "buckling":
            st["solver_type"] = "prebuckling"
            st["analysis_type"] = "non_linear"
            st["buckling_settings"] = {"initial_load_increment": 1.0, "small_load_increment": 0.0005,
                                       "path_following_step": 0.5, "convergence_ratio": 0.05,
                                       "make_matrices_symmetric": True}
            st["eigensolver_settings"] = {"solver_type": "eigen_eigensystem", "max_iteration": 1000,
                                          "tolerance": 1e-8, "number_of_eigenvalues": int(m.n_modes),
                                          "echo_level": 0}
            st["time_stepping"] = {"time_step": 1.0}
            st["builder_and_solver_settings"] = {"type": "elimination"}
            st["convergence_criterion"] = "displacement_criterion"
            st["displacement_relative_tolerance"] = 1e-8
            st["displacement_absolute_tolerance"] = 1e-12
            st["max_iteration"] = 20
        params = {"problem_data": {"problem_name": "s", "parallel_type": "OpenMP", "echo_level": 0,
                                   "start_time": 1.0 if m.analysis == "buckling" else 0.0, "end_time": 1.0, "nsteps": 2},
                  "solver_settings": st,
                  "processes": {"constraints_process_list": cons, "loads_process_list": loads},
                  "output_processes": {}}
        model = KM.Model()
        if m.analysis == "buckling":
            from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_prebuckling_analysis \
                import StructuralMechanicsPrebucklingAnalysis as A
            from KratosMultiphysics.StructuralMechanicsApplication import structural_mechanics_prebuckling_solver as pbs

            # Kratos 10.4.4 bug: the prebuckling solver reads builder_and_solver_settings["use_block_builder"],
            # a key its own defaults no longer have (they have "type"), so it always failed. Same builder, no read:
            def _elim(self):
                return KM.ResidualBasedEliminationBuilderAndSolver(self._GetLinearSolver())
            pbs.PrebucklingSolver._CreateBuilderAndSolver = _elim

            class A(A):                                         # noqa: F811  record the load factor of each step
                times = []

                def FinalizeSolutionStep(self):
                    A.times.append(self._GetSolver().GetComputingModelPart().ProcessInfo[KM.TIME])
                    super().FinalizeSolutionStep()
        else:
            A = StructuralMechanicsAnalysis
        an = A(model, KM.Parameters(json.dumps(params)))
        an.Run()
    finally:
        os.chdir(here)
    mp = model["Structure"]
    n = len(m.nodes)
    kinds = sorted({SHELL_EL[np.asarray(g["conn"]).shape[1]] for g in m.shells} |
                   ({"CrBeamElement3D2N" if m.analysis == "buckling" else "CrLinearBeamElement3D2N"} if m.beams else set()))
    r = ShellResult(solver="Kratos " + "/".join(kinds))
    if m.analysis == "static":
        u = np.zeros((n, 6))
        for i in range(n):
            nd = mp.GetNode(i + 1)
            u[i] = [nd.GetSolutionStepValue(v) for v in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z,
                                                         KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z)]
        r.disp = u
        if m.shells:
            from .model import nodal_average
            pi = mp.ProcessInfo
            top, bot = [], []
            for gi in range(len(m.shells)):
                for el in mp.GetSubModelPart(f"SH{gi}").Elements:
                    top.append(np.mean(el.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS_TOP_SURFACE, pi)))
                    bot.append(np.mean(el.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS_BOTTOM_SURFACE, pi)))
            conns = [g["conn"] for g in m.shells]
            r.vm_top, r.vm_bot = nodal_average(n, conns, top), nodal_average(n, conns, bot)
    else:
        ev = mp.ProcessInfo[SMA.EIGENVALUE_VECTOR]
        lam = np.array([ev[i] for i in range(ev.Size())])
        # a node's columns are its unknowns in the order of Kratos' keys, not in the order they were asked for: the
        # rotations come first (until 2026-12-28 they were shown as the movement of the mode)
        dofs = [getattr(KM, f"{w}_{x}") for w in ("DISPLACEMENT", "ROTATION") for x in "XYZ"]
        order = sorted(range(6), key=lambda i: dofs[i].Key())
        move = [order.index(i) for i in range(3)]
        modes = np.array([[[mp.GetNode(i + 1).GetValue(SMA.EIGENVECTOR_MATRIX)[k, j] for j in move]
                           for i in range(n)] for k in range(len(lam))])
        if m.analysis == "frequency":
            r.freqs = np.sqrt(np.maximum(lam, 0)) / (2 * np.pi)
        else:
            # Kratos' PrebucklingStrategy (prebuckling_strategy.hpp, read 2026-12-24) stores absolute load factors
            # lambda_prev + mu delta, with the reference solve at TIME = 1 (load = reference x TIME). start_time is
            # therefore 1 (with 0 the reference state had no load and every factor came out half)
            tf = A.times[-1]
            r.factors = lam
            r.extra["raw"] = lam.tolist()
            r.extra["time"] = tf
            r.extra["times"] = list(A.times)
        r.modes = modes
    return r


if __name__ == "__main__":
    mdl = ShellModel.from_json(sys.argv[1])
    save_result(run(mdl, os.path.dirname(os.path.abspath(sys.argv[2]))), sys.argv[2])
