"""Kratos ContactStructuralMechanicsApplication: mortar augmented-Lagrangian (ALM) contact between parts.

Independent of CalculiX's penalty surface-to-surface contact: the contact constraint is enforced exactly
(Lagrange multipliers, semi-smooth Newton), with mortar integration over non-matching meshes.
Linear tetrahedra only (Kratos' mortar contact conditions are 3-node triangles).
"""
from __future__ import annotations

import json

import numpy as np

from .model import mm_units, body_material


def _fmt(x):
    return f"{float(x):.12e}"


def run(st, mesh, out):
    import KratosMultiphysics as KM
    import KratosMultiphysics.StructuralMechanicsApplication  # noqa: F401
    import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA  # noqa: F401
    import KratosMultiphysics.LinearSolversApplication  # noqa: F401
    from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import \
        StructuralMechanicsAnalysis
    from .run_kratos import fixture_components

    if mesh.quadratic:
        raise SystemExit("Kratos mortar contact needs linear tetrahedra (mesh the contact study with linear elements)")
    P = mesh.nodes
    bodies = sorted(set(int(b) for b in mesh.tet_body))
    pid = {b: i + 1 for i, b in enumerate(bodies)}
    L = ["Begin ModelPartData", "End ModelPartData"]
    for b in bodies:
        L += [f"Begin Properties {pid[b]}", "End Properties"]
    L += ["Begin Properties 100", "End Properties", "Begin Nodes"]
    L += [f" {i + 1} {_fmt(p[0])} {_fmt(p[1])} {_fmt(p[2])}" for i, p in enumerate(P)]
    L += ["End Nodes", "Begin Elements SmallDisplacementElement3D4N"]
    L += [f" {k + 1} {pid[int(mesh.tet_body[k])]} " + " ".join(str(int(x) + 1) for x in t)
          for k, t in enumerate(mesh.tets)]
    L += ["End Elements"]
    conds, lconds, groups, cid = [], [], [], 1
    load_parts = []
    for i, ld in enumerate(st.loads):
        if ld.kind == "gravity":
            continue
        t = mesh.face_tris(ld.faces)
        ids = []
        for tri in t:
            lconds.append(f" {cid} 100 " + " ".join(str(int(x) + 1) for x in tri))
            ids.append(cid)
            cid += 1
        groups.append((f"LOAD_{i}", np.unique(t.ravel()) + 1, ids))
        load_parts.append((i, ld, t))
    for i, pr in enumerate(st.contact_pairs):
        for side in ("slave", "master"):
            t = mesh.face_tris(pr[side])
            ids = []
            for tri in t:
                conds.append(f" {cid} 100 " + " ".join(str(int(x) + 1) for x in tri))
                ids.append(cid)
                cid += 1
            groups.append((f"CONTACT_{i}_{side.upper()}", np.unique(t.ravel()) + 1, ids))
    if lconds:
        L += ["Begin Conditions SurfaceLoadCondition3D3N"] + lconds + ["End Conditions"]
    L += ["Begin Conditions SurfaceCondition3D3N"] + conds + ["End Conditions"]
    for i, f in enumerate(st.fixtures):
        groups.append((f"FIX_{i}", np.unique(mesh.face_tris(f.faces).ravel()) + 1, []))
    for name, nodes, cids in groups:
        L += [f"Begin SubModelPart {name}", " Begin SubModelPartNodes"] + [f"  {int(n)}" for n in nodes]
        L += [" End SubModelPartNodes", " Begin SubModelPartConditions"] + [f"  {c}" for c in cids]
        L += [" End SubModelPartConditions", "End SubModelPart"]
    for b in bodies:                                  # one sub-model part per body (material assignment)
        el = np.nonzero(mesh.tet_body == b)[0]
        L += [f"Begin SubModelPart BODY_{b}", " Begin SubModelPartNodes"]
        L += [f"  {int(n) + 1}" for n in np.unique(mesh.tets[el].ravel())]
        L += [" End SubModelPartNodes", " Begin SubModelPartElements"] + [f"  {int(e) + 1}" for e in el]
        L += [" End SubModelPartElements", "End SubModelPart"]
    with open("model.mdpa", "w", encoding="ascii") as fh:
        fh.write("\n".join(L) + "\n")
    props = []
    for b in bodies:
        E, nu, rho = mm_units(body_material(st, b))
        props.append({"model_part_name": f"Structure.BODY_{b}", "properties_id": pid[b], "Material": {
            "constitutive_law": {"name": "LinearElastic3DLaw"},
            "Variables": {"YOUNG_MODULUS": E, "POISSON_RATIO": nu, "DENSITY": rho}, "Tables": {}}})
    with open("materials.json", "w") as fh:
        json.dump({"properties": props}, fh)
    constraints = []
    for i, f in enumerate(st.fixtures):
        c = fixture_components(st, mesh, f)
        constraints.append({"python_module": "assign_vector_variable_process", "kratos_module": "KratosMultiphysics",
                            "Parameters": {"model_part_name": f"Structure.FIX_{i}", "variable_name": "DISPLACEMENT",
                                           "constrained": c, "value": [0.0 if x else None for x in c],
                                           "interval": [0.0, "End"]}})
    loads = []
    for i, ld, t in load_parts:
        area = 0.5 * np.linalg.norm(np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]]), axis=1).sum()
        if ld.kind == "force":
            d = np.asarray(ld.direction, float)
            d = d / np.linalg.norm(d)
            mag = ld.value / area
        elif ld.kind == "pressure":
            n = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]]).sum(0)
            n = n / np.linalg.norm(n)                     # outward normal of the (flat) face
            nn = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])
            if np.min((nn / np.linalg.norm(nn, axis=1)[:, None]) @ n) < 0.999:
                raise SystemExit("Kratos contact adapter: pressure only on flat faces")
            d, mag = -n, ld.value
        else:
            raise SystemExit(f"Kratos contact adapter: load {ld.kind} not supported")
        loads.append({"python_module": "assign_vector_by_direction_to_condition_process",
                      "kratos_module": "KratosMultiphysics",
                      "Parameters": {"model_part_name": f"Structure.LOAD_{i}", "variable_name": "SURFACE_LOAD",
                                     "modulus": f"{mag:.12e}*t", "direction": [float(x) for x in d],
                                     "interval": [0.0, "End"]}})
    for ld in st.loads:                       # self-weight, ramped with the other loads (found 2026-12-13: dropped)
        if ld.kind == "gravity":
            g = np.asarray(ld.direction, float)
            g = g / np.linalg.norm(g) * ld.value * 1000.0          # m/s^2 -> mm/s^2
            loads.append({"python_module": "assign_vector_variable_process", "kratos_module": "KratosMultiphysics",
                          "Parameters": {"model_part_name": "Structure", "variable_name": "VOLUME_ACCELERATION",
                                         "constrained": [False] * 3, "value": [f"{float(x):.12e}*t" for x in g],
                                         "interval": [0.0, "End"]}})
    mortar = "ALMContactFrictional" if st.friction > 0 else "ALMContactFrictionless"
    cps = []
    for i in range(len(st.contact_pairs)):
        cps.append({"python_module": "alm_contact_process",
                    "kratos_module": "KratosMultiphysics.ContactStructuralMechanicsApplication",
                    "Parameters": {"model_part_name": "Structure",
                                   "contact_model_part": {"0": [f"CONTACT_{i}_SLAVE", f"CONTACT_{i}_MASTER"]},
                                   "assume_master_slave": {"0": [f"CONTACT_{i}_SLAVE"]},
                                   "contact_type": "Frictional" if st.friction > 0 else "Frictionless",
                                   "friction_coefficients": {"0": float(st.friction)},
                                   "search_parameters": {"type_search": "in_radius_with_obb", "search_factor": 3.5}}})
    n = max(int(st.increments_contact), 1)
    settings = {"solver_type": "Static", "model_part_name": "Structure", "domain_size": 3, "echo_level": 0,
                "analysis_type": "non_linear", "time_stepping": {"time_step": 1.0 / n},
                "model_import_settings": {"input_type": "mdpa", "input_filename": "model"},
                "material_import_settings": {"materials_filename": "materials.json"},
                "compute_reactions": True, "max_iteration": 30,
                "convergence_criterion": "contact_residual_criterion",
                "residual_relative_tolerance": 1e-6, "residual_absolute_tolerance": 1e-9,
                "displacement_relative_tolerance": 1e-6, "displacement_absolute_tolerance": 1e-9,
                "linear_solver_settings": {"solver_type": "LinearSolversApplication.sparse_lu"},
                "contact_settings": {"mortar_type": mortar}}
    params = {"problem_data": {"problem_name": "c", "parallel_type": "OpenMP", "echo_level": 0,
                               "start_time": 0.0, "end_time": 1.0},
              "solver_settings": settings,
              "processes": {"constraints_process_list": constraints, "loads_process_list": loads,
                            "contact_process_list": cps},
              "output_processes": {}}
    with open("ProjectParameters.json", "w") as fh:
        json.dump(params, fh, indent=1)
    model = KM.Model()
    an = StructuralMechanicsAnalysis(model, KM.Parameters(json.dumps(params)))
    an.Run()
    mp = model["Structure"]
    ids = list(range(1, len(P) + 1))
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
    res = {"solver": f"Kratos mortar ALM contact ({'Coulomb' if st.friction > 0 else 'frictionless'}), 4-node tetra",
           "nodes": P, "disp": u, "reaction": R}
    np.savez_compressed(out, **res)
