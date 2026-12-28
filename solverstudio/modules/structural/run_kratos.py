"""Kratos Multiphysics adapter (StructuralMechanicsApplication): static and frequency.

Writes the standard Kratos input (model.mdpa, ProjectParameters.json, materials.json) and runs
StructuralMechanicsAnalysis, exactly as a Kratos user would.

    python -m solverstudio.modules.structural.run_kratos job.json
"""
from __future__ import annotations

import json
import sys

import numpy as np

from .common import load_job, face_tri6, face_node_ids
from .model import mm_units, plastic_params


def _fmt(x):
    return f"{float(x):.12e}"


def write_mdpa(st, mesh, path):
    P = mesh.nodes
    quad = mesh.quadratic
    big = st.type == "nonlinear" and st.nlgeom
    ename = ("TotalLagrangianElement3D10N" if quad else "TotalLagrangianElement3D4N") if big else \
        ("SmallDisplacementElement3D10N" if quad else "SmallDisplacementElement3D4N")
    ramped = st.type == "nonlinear"          # loads applied by time-ramped processes, not as constant data
    cname = "SurfaceLoadCondition3D6N" if quad else "SurfaceLoadCondition3D3N"
    # pressure: Kratos' own, with the normal of every integration point of the (curved) face. One traction vector per
    # triangle, its mean -p int n dA / A, has the right total but not the right distribution: a tube under internal
    # pressure, 17 elements around its bore, moved 0.47 % too little (2026-12-24). In the small-displacement condition,
    # because the other one adds the stiffness of a pressure that turns with the surface, also to a linear study.
    pname = "SmallDisplacement" + cname
    L = ["Begin ModelPartData", "End ModelPartData", "Begin Properties 1", "End Properties", "Begin Nodes"]
    L += [f" {i + 1} {_fmt(p[0])} {_fmt(p[1])} {_fmt(p[2])}" for i, p in enumerate(P)]
    L += ["End Nodes", f"Begin Elements {ename}"]
    # Kratos Tetrahedra3D10: corners, then edges (0-1)(1-2)(2-0)(0-3)(1-3)(2-3) = mesher's canonical order
    L += [f" {k + 1} 1 " + " ".join(str(int(x) + 1) for x in t) for k, t in enumerate(mesh.tets)]
    L += ["End Elements"]
    conds, tractions, pconds, pressures, groups = [], [], [], [], []
    cid = 1
    for i, ld in enumerate(st.loads):
        if ld.kind == "gravity":
            continue
        tris = face_tri6(mesh, ld.faces)
        if ld.kind == "force":
            # Kratos integrates the conditions over the 6-node (curved) triangles: the traction is spread over their own
            # area (review 2026-12-24: over the flat corner triangles' area the total was 1.1 % high at 12 elements per
            # circle, more on coarser meshes)
            d = np.asarray(ld.direction, float)
            tr = d / np.linalg.norm(d) * ld.value / mesh.face_area_curved(ld.faces)
        ids = []
        for t in tris:
            row = f" {cid} 1 " + " ".join(str(int(x) + 1) for x in t)
            if ld.kind == "force":
                conds.append(row)
                tractions.append(f" {cid} [3] ({_fmt(tr[0])},{_fmt(tr[1])},{_fmt(tr[2])})")
            else:
                pconds.append(row)
                pressures.append(f" {cid} {_fmt(ld.value)}")
            ids.append(cid)
            cid += 1
        groups.append((f"LOAD_{i}", np.unique(tris.ravel()) + 1, ids))
    for name, rows, var, data in ((cname, conds, "SURFACE_LOAD", tractions),
                                  (pname, pconds, "POSITIVE_FACE_PRESSURE", pressures)):
        if rows:
            L += [f"Begin Conditions {name}"] + rows + ["End Conditions"]
            if not ramped:
                L += [f"Begin ConditionalData {var}"] + data + ["End ConditionalData"]
    for i, f in enumerate(st.fixtures):
        groups.append((f"FIX_{i}", face_node_ids(mesh, f.faces) + 1, []))
    for name, nodes, cids in groups:
        L += [f"Begin SubModelPart {name}", " Begin SubModelPartNodes"] + [f"  {int(n)}" for n in nodes]
        L += [" End SubModelPartNodes", " Begin SubModelPartConditions"] + [f"  {c}" for c in cids]
        L += [" End SubModelPartConditions", "End SubModelPart"]
    with open(path, "w", encoding="ascii") as fh:
        fh.write("\n".join(L) + "\n")


def fixture_components(st, mesh, f):
    if f.kind == "fixed":
        return [True, True, True]
    if f.kind in ("fix_x", "fix_y", "fix_z"):
        return [f.kind == "fix_x", f.kind == "fix_y", f.kind == "fix_z"]
    from .common import roller_axis
    ax = roller_axis(mesh, f.faces)
    return [ax == 0, ax == 1, ax == 2]


def main(job_path):
    import KratosMultiphysics as KM
    import KratosMultiphysics.StructuralMechanicsApplication as SMA
    import KratosMultiphysics.LinearSolversApplication  # noqa: F401
    import KratosMultiphysics.ConstitutiveLawsApplication  # noqa: F401  (J2 plasticity)
    from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import \
        StructuralMechanicsAnalysis

    st, mesh, out = load_job(job_path)
    if st.type == "contact":
        from .kratos_contact import run
        run(st, mesh, out)
        return
    if st.type not in ("static", "frequency", "nonlinear"):
        raise SystemExit(f"Kratos adapter: study type {st.type} not implemented")
    if st.type == "nonlinear" and st.plastic and st.nlgeom:
        raise SystemExit("Kratos adapter: plasticity combined with large deflection is not supported")
    if st.type == "nonlinear" and any(l.kind == "pressure" for l in st.loads):
        raise SystemExit("Kratos adapter: pressure in nonlinear studies not supported (direction changes per face)")
    E, nu, rho = mm_units(st.material)
    write_mdpa(st, mesh, "model.mdpa")
    law, extra = "LinearElastic3DLaw", {}
    if st.type == "nonlinear":
        if st.nlgeom:
            law = "KirchhoffSaintVenant3DLaw"
        elif st.plastic:
            sy, et, H = plastic_params(st, E)
            law = "SmallStrainJ2Plasticity3DLaw"
            extra = {"YIELD_STRESS": sy, "ISOTROPIC_HARDENING_MODULUS": H,
                     "EXPONENTIAL_SATURATION_YIELD_STRESS": sy, "HARDENING_EXPONENT": 1.0}
    with open("materials.json", "w") as fh:
        json.dump({"properties": [{"model_part_name": "Structure", "properties_id": 1, "Material": {
            "constitutive_law": {"name": law},
            "Variables": {"YOUNG_MODULUS": E, "POISSON_RATIO": nu, "DENSITY": rho, **extra}, "Tables": {}}}]}, fh)
    constraints = []
    for i, f in enumerate(st.fixtures):
        c = fixture_components(st, mesh, f)
        constraints.append({"python_module": "assign_vector_variable_process", "kratos_module": "KratosMultiphysics",
                            "Parameters": {"model_part_name": f"Structure.FIX_{i}", "variable_name": "DISPLACEMENT",
                                           "constrained": c, "value": [0.0 if x else None for x in c],
                                           "interval": [0.0, "End"]}})
    loads = []
    for i, ld in enumerate(st.loads):
        if st.type == "nonlinear" and ld.kind == "force":
            d = np.asarray(ld.direction, float)
            d = d / np.linalg.norm(d)
            area = mesh.face_area_curved(ld.faces)     # the conditions' own (curved) area: total = F (as write_mdpa)
            loads.append({"python_module": "assign_vector_by_direction_to_condition_process",
                          "kratos_module": "KratosMultiphysics",
                          "Parameters": {"model_part_name": f"Structure.LOAD_{i}", "variable_name": "SURFACE_LOAD",
                                         "modulus": f"{ld.value / area:.12e}*t", "direction": [float(x) for x in d],
                                         "interval": [0.0, "End"]}})
            continue
        if ld.kind == "gravity":
            g = np.asarray(ld.direction, float)
            g = g / np.linalg.norm(g) * ld.value * 1000.0
            # nonlinear: ramped with the forces ("*t", as kratos_contact); it was applied in full from the first
            # increment (review 2026-12-24)
            val = [f"{float(x):.12e}*t" for x in g] if st.type == "nonlinear" else [float(x) for x in g]
            loads.append({"python_module": "assign_vector_variable_process", "kratos_module": "KratosMultiphysics",
                          "Parameters": {"model_part_name": "Structure", "variable_name": "VOLUME_ACCELERATION",
                                         "constrained": [False] * 3, "value": val,
                                         "interval": [0.0, "End"]}})
    settings = {"solver_type": "Static", "model_part_name": "Structure", "domain_size": 3, "echo_level": 0,
                "analysis_type": "linear", "time_stepping": {"time_step": 1.0},
                "model_import_settings": {"input_type": "mdpa", "input_filename": "model"},
                "material_import_settings": {"materials_filename": "materials.json"},
                "compute_reactions": True,
                "linear_solver_settings": {"solver_type": "LinearSolversApplication.sparse_lu"},
                "rotation_dofs": False}
    if st.type == "nonlinear":
        n = max(int(st.increments), 1)
        settings.update({"analysis_type": "non_linear", "time_stepping": {"time_step": 1.0 / n},
                         "convergence_criterion": "residual_criterion", "residual_relative_tolerance": 1e-8,
                         "residual_absolute_tolerance": 1e-10, "max_iteration": 50})
    if st.type == "frequency":
        settings = {k: v for k, v in settings.items() if k not in ("analysis_type", "compute_reactions",
                                                                   "linear_solver_settings")}
        settings["solver_type"] = "eigen_value"
        settings["eigensolver_settings"] = {"solver_type": "spectra_sym_g_eigs_shift",
                                            "number_of_eigenvalues": int(st.n_modes),
                                            "normalize_eigenvectors": True, "max_iteration": 1000,
                                            "shift": 0.0, "echo_level": 0}
    params = {"problem_data": {"problem_name": "s", "parallel_type": "OpenMP", "echo_level": 0,
                               "start_time": 0.0, "end_time": 1.0},
              "solver_settings": settings,
              "processes": {"constraints_process_list": constraints, "loads_process_list": loads},
              "output_processes": {}}
    model = KM.Model()
    an = StructuralMechanicsAnalysis(model, KM.Parameters(json.dumps(params)))
    an.Run()
    mp = model["Structure"]
    P = mesh.nodes
    res = {"solver": "Kratos " + ("10-node tetra" if mesh.quadratic else "4-node tetra"), "nodes": P}
    ids = sorted(n.Id for n in mp.Nodes)
    assert ids == list(range(1, len(P) + 1))
    if st.type in ("static", "nonlinear"):
        u = np.array([[mp.GetNode(i).GetSolutionStepValue(v) for v in (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y,
                                                                         KM.DISPLACEMENT_Z)] for i in ids])
        R = np.zeros(3)
        seen = set()                     # a node shared by two fixtures counts once
        for i in range(len(st.fixtures)):
            for nd_ in mp.GetSubModelPart(f"FIX_{i}").Nodes:
                if nd_.Id in seen:
                    continue
                seen.add(nd_.Id)
                R += np.array([nd_.GetSolutionStepValue(v) for v in (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z)])
        res.update(disp=u, reaction=R)
        if st.type == "nonlinear":
            pi = mp.ProcessInfo
            vm = np.zeros(len(P))
            pe = np.zeros(len(P))
            cnt = np.zeros(len(P))
            for el in mp.Elements:
                ids_e = [n.Id - 1 for n in el.GetNodes()]
                v = np.mean(el.CalculateOnIntegrationPoints(SMA.VON_MISES_STRESS, pi))
                try:
                    q = np.mean(el.CalculateOnIntegrationPoints(KM.EQUIVALENT_PLASTIC_STRAIN, pi)) if st.plastic and not st.nlgeom else 0.0
                except Exception:  # noqa: BLE001
                    q = 0.0
                vm[ids_e] += v
                pe[ids_e] += q
                cnt[ids_e] += 1
            cnt[cnt == 0] = 1
            res.update(vm=vm / cnt, peeq=pe / cnt)
    else:
        ev = mp.ProcessInfo[SMA.EIGENVALUE_VECTOR]
        lam = np.array([ev[i] for i in range(ev.Size())])
        res["freqs"] = np.sqrt(np.maximum(lam, 0)) / (2 * np.pi)
        modes = []
        for k in range(len(lam)):
            m = np.array([[mp.GetNode(i).GetValue(SMA.EIGENVECTOR_MATRIX)[k, j] for j in range(3)] for i in ids])
            modes.append(m / (np.abs(m).max() or 1))
        res["modes"] = np.array(modes)
    np.savez_compressed(out, **res)


if __name__ == "__main__":
    main(sys.argv[1])
