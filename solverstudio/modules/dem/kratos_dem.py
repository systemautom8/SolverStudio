"""Kratos DEMApplication run of a SolverStudio granular study - runs in the Windows solver pack's Python (Kratos 10.4.4
wheels), self-contained (no SolverStudio imports):

    python kratos_dem.py job.json        (working folder: pos0.npy, rad.npy, box.npy, walls.stl from run_dem.write_inputs)

Optional job entries (tests/bench_dem.py D1): "vel0" initial velocities (N, 3); "trace_every" k writes trace.txt with
time, vz of particles 1 and 2 and the z force on particle 1 every k steps; a walls.stl without triangles = no walls.
Tuning knobs for speed measurements only (the program never sets them): "search_every", "search_tol" (x the smallest
radius), "scheme" (Kratos translational integration scheme; default Velocity_Verlet).

Spheres (SphericParticle3D) with the Hertz-Mindlin law DEM_D_Hertz_viscous_Coulomb (normal force 4/3 E* sqrt(R*) d^1.5,
tangential stiffness 4 G*/E* times the normal one, Coulomb limit; the viscous damping coefficient comes from the
restitution through Thornton's Hertzian fit - sphere_strategy.GammaForHertzThornton), walls as rigid triangles
(RigidFace3D3N) with their own restitution and friction (a second material and its own particle-wall relation),
gravity, particles outside the box removed (bounding box). Writes kratos_out.npz: t (F,), p, v (F, N, 3) with NaN for
particles that have left.
"""
import json
import os
import sys
import time

import numpy as np


def read_stl(path):
    """ASCII STL -> (n, 3, 3) triangle corners."""
    v = []
    with open(path) as fh:
        for line in fh:
            s = line.split()
            if s and s[0] == "vertex":
                v.append([float(s[1]), float(s[2]), float(s[3])])
    return np.array(v, float).reshape(-1, 3, 3)


def materials(job):
    rel = {"FRICTION_DECAY": 500.0, "ROLLING_FRICTION": 0.0, "ROLLING_FRICTION_WITH_WALLS": 0.0,
           "SEVERITY_OF_WEAR": 0.0, "IMPACT_WEAR_SEVERITY": 0.0, "BRINELL_HARDNESS": 200.0,
           "DEM_DISCONTINUUM_CONSTITUTIVE_LAW_NAME": "DEM_D_Hertz_viscous_Coulomb",
           "DEM_CONTINUUM_CONSTITUTIVE_LAW_NAME": "DEM_KDEM", "CONTACT_INTERNAL_FRICC": 0.0, "CONTACT_TAU_ZERO": 0.0,
           "ROTATIONAL_MOMENT_COEFFICIENT": 0.0, "IS_UNBREAKABLE": False,
           "DEM_ROLLING_FRICTION_MODEL_NAME": "DEMRollingFrictionModelConstantTorque"}
    pp = dict(rel, COEFFICIENT_OF_RESTITUTION=job["e"], STATIC_FRICTION=job["mu"], DYNAMIC_FRICTION=job["mu"])
    pw = dict(rel, COEFFICIENT_OF_RESTITUTION=job["ew"], STATIC_FRICTION=job["muw"], DYNAMIC_FRICTION=job["muw"])
    return {"materials": [{"material_name": "particles", "material_id": 1,
                           "Variables": {"PARTICLE_DENSITY": job["rho"], "YOUNG_MODULUS": job["E"],
                                         "POISSON_RATIO": job["nu"]}},
                          {"material_name": "walls", "material_id": 2,
                           "Variables": {"YOUNG_MODULUS": job["E"], "POISSON_RATIO": job["nu"], "COMPUTE_WEAR": False}}],
            "material_relations": [{"material_names_list": ["particles", "particles"], "material_ids_list": [1, 1],
                                    "Variables": pp},
                                   {"material_names_list": ["particles", "walls"], "material_ids_list": [1, 2],
                                    "Variables": pw}],
            "material_assignation_table": [["SpheresPart", "particles"], ["RigidFacePart", "walls"]]}


def parameters(job, box, rmin):
    dt = float(job["dt"])
    steps = int(job["steps"])
    # neighbour search every `freq` steps with an absolute search margin of a quarter of the smallest radius: two
    # particles come closer by less than that between two searches at the largest speed the study can reach (free fall
    # over the box height, one of the two thrown back by the floor). Until 2026-12-25 the speed of one particle was
    # taken (plus 1 m/s): in containers higher than about 0.1 m the fastest hits were found when the two already
    # overlapped, which throws them apart too fast (tests/bench_dem_ref.py R2, eight pairs at 8.4 m/s)
    tol = float(job.get("search_tol", 0.25)) * rmin
    fall = float(np.sqrt(2.0 * max(float(np.linalg.norm(job["g"])), 1e-12) * float(np.max(box[3:] - box[:3]))))
    vmax = max(2.0 * fall, fall + 1.0)
    if job.get("vel0") is not None:
        vmax += float(np.max(np.linalg.norm(np.asarray(job["vel0"], float), axis=1)))
    freq = int(job.get("search_every") or max(1, min(50, tol / (vmax * dt))))
    return {"problem_name": "ss_dem", "Dimension": 3, "do_print_results_option": False, "post_vtk_option": False,
            "BoundingBoxOption": True, "AutomaticBoundingBoxOption": False, "BoundingBoxEnlargementFactor": 1.0,
            "BoundingBoxMinX": float(box[0]), "BoundingBoxMinY": float(box[1]), "BoundingBoxMinZ": float(box[2]),
            "BoundingBoxMaxX": float(box[3]), "BoundingBoxMaxY": float(box[4]), "BoundingBoxMaxZ": float(box[5]),
            "BoundingBoxStartTime": 0.0, "BoundingBoxStopTime": 1.0e30,
            "dem_inlet_option": False, "GravityX": float(job["g"][0]), "GravityY": float(job["g"][1]),
            "GravityZ": float(job["g"][2]), "EnergyCalculationOption": False, "VelocityTrapOption": False,
            "RotationOption": True, "CleanIndentationsOption": False, "RemoveBallsInEmbeddedOption": False,
            "solver_settings": {"strategy": "sphere_strategy", "RemoveBallsInitiallyTouchingWalls": False,
                                "material_import_settings": {"materials_filename": "MaterialsDEM.json"}},
            "DeltaOption": "Absolute", "SearchTolerance": tol, "search_tolerance_against_walls": tol,
            "CoordinationNumber": 10, "ModelDataInfo": False, "VirtualMassCoefficient": 1.0,
            "RollingFrictionOption": False, "DontSearchUntilFailure": False, "ContactMeshOption": False,
            "OutputFileType": "Binary", "Multifile": "multiple_files",
            "TranslationalIntegrationScheme": job.get("scheme", "Velocity_Verlet"),
            "RotationalIntegrationScheme": "Direct_Integration",
            "AutomaticTimestep": False, "DeltaTimeSafetyFactor": 1.0, "MaxTimeStep": dt,
            "FinalTime": dt * (steps + 0.5), "ControlTime": 1.0e30, "NeighbourSearchFrequency": freq,
            "PeriodicDomainOption": False, "ElementType": "SphericPartDEMElement3D", "GraphExportFreq": 1.0e30,
            "VelTrapGraphExportFreq": 1.0e30, "OutputTimeStep": 1.0e30,
            "virtual_sea_surface_settings": {"print_sea_surface": False}}


def main(job_path):
    t_start = time.time()
    job = json.load(open(job_path))
    import KratosMultiphysics as KM
    from KratosMultiphysics import Logger
    Logger.GetDefaultOutput().SetSeverity(Logger.Severity.WARNING)
    import KratosMultiphysics.DEMApplication as DEM
    from KratosMultiphysics.DEMApplication.DEM_analysis_stage import DEMAnalysisStage
    KM.ParallelUtilities.SetNumThreads(int(job.get("threads", 1)))
    pos, rad, box = np.load("pos0.npy"), np.load("rad.npy"), np.load("box.npy")
    tri = read_stl("walls.stl")
    with open("MaterialsDEM.json", "w") as fh:
        json.dump(materials(job), fh, indent=1)
    N, every, steps = len(pos), int(job["every"]), int(job["steps"])
    trace_every = int(job.get("trace_every", 0))

    class Stage(DEMAnalysisStage):
        def GetMainPath(self):
            return os.getcwd()

        def ReadModelParts(self, max_node_Id=0, max_elem_Id=0, max_cond_Id=0):
            props, pw = KM.Properties(0), KM.Properties(0)
            self.spheres_model_part.AddProperties(props)
            self.rigid_face_model_part.AddProperties(pw)
            # a particle element is made with integration schemes in its properties (as Kratos' own restitution test
            # does); the strategy puts the run's schemes into the materials' properties when it starts
            DEM.ForwardEulerScheme().SetTranslationalIntegrationSchemeInProperties(props, True)
            DEM.ForwardEulerScheme().SetRotationalIntegrationSchemeInProperties(props, True)
            DEM.PropertiesProxiesManager().CreatePropertiesProxies(self.spheres_model_part)
            c = KM.Array3()
            for p, r in zip(pos, rad):
                c[0], c[1], c[2] = float(p[0]), float(p[1]), float(p[2])
                self.creator_destructor.CreateSphericParticle(self.spheres_model_part, c, props, float(r),
                                                              "SphericParticle3D")
            # the particles' node ids in creation order (= the order of pos0.npy)
            self.node_ids = [n.Id for n in self.spheres_model_part.Nodes]
            if len(self.node_ids) != N:
                raise SystemExit(f"Kratos created {len(self.node_ids)} of {N} particles")
            if job.get("vel0") is not None:
                for nid, u in zip(self.node_ids, np.asarray(job["vel0"], float)):
                    n = self.spheres_model_part.GetNode(nid)
                    for comp, val in zip((KM.VELOCITY_X, KM.VELOCITY_Y, KM.VELOCITY_Z), u):
                        n.SetSolutionStepValue(comp, float(val))
            if not len(tri):
                return
            # walls: corners merged so the triangles form one connected surface (shared edges and corners)
            key = np.round(tri.reshape(-1, 3) / max(float(np.abs(tri).max()), 1e-12), 9)
            uniq, inv = np.unique(key, axis=0, return_inverse=True)
            inv = np.asarray(inv).ravel()
            first = np.zeros(len(uniq), int)
            first[inv[::-1]] = np.arange(len(inv))[::-1]
            xyz = tri.reshape(-1, 3)[first]
            base = max(self.node_ids) + 1
            for k, x in enumerate(xyz):
                self.rigid_face_model_part.CreateNewNode(int(base + k), float(x[0]), float(x[1]), float(x[2]))
            conn = inv.reshape(-1, 3)
            cbase = 1 + N
            for k, (a, b, cc) in enumerate(conn):
                if a == b or b == cc or a == cc:
                    continue
                self.rigid_face_model_part.CreateNewCondition("RigidFace3D3N", int(cbase + k),
                                                              [int(base + a), int(base + b), int(base + cc)],
                                                              self.rigid_face_model_part.GetProperties()[0])

        def OutputSolutionStep(self):
            self.n_step = getattr(self, "n_step", 0) + 1
            if self.n_step % every == 0 and self.n_step <= steps:
                self.record()
            if trace_every and self.n_step % trace_every == 0:
                mp = self.spheres_model_part
                a, b = (mp.GetNode(i) for i in self.node_ids[:2])
                self.trace.append((self.n_step * float(job["dt"]), a.GetSolutionStepValue(KM.VELOCITY_Z),
                                   b.GetSolutionStepValue(KM.VELOCITY_Z), a.GetSolutionStepValue(KM.TOTAL_FORCES)[2]))

        def record(self):
            p = np.full((N, 3), np.nan)
            v = np.full((N, 3), np.nan)
            mp = self.spheres_model_part
            for k, nid in enumerate(self.node_ids):
                if mp.HasNode(nid):
                    n = mp.GetNode(nid)
                    x = (n.X, n.Y, n.Z)
                    if all(box[j] <= x[j] <= box[3 + j] for j in range(3)):
                        p[k] = x
                        u = n.GetSolutionStepValue(KM.VELOCITY)
                        v[k] = (u[0], u[1], u[2])
            self.P.append(p)
            self.V.append(v)
            self.T.append(self.n_step * float(job["dt"]))

    params = KM.Parameters(json.dumps(parameters(job, box, float(rad.min()))))
    stage = Stage(KM.Model(), params)
    stage.P, stage.V, stage.T, stage.trace = [], [], [], []
    stage.Initialize()
    stage.P.append(pos.astype(float).copy())        # t = 0: the common start
    stage.V.append(np.zeros((N, 3)) if job.get("vel0") is None else np.asarray(job["vel0"], float))
    stage.T.append(0.0)
    t_loop = time.time()
    stage.RunSolutionLoop()
    stage.Finalize()
    n_rec = len(stage.T) - 1
    if n_rec != steps // every:
        raise SystemExit(f"Kratos recorded {n_rec} frames, expected {steps // every} ({stage.n_step} steps run)")
    np.savez("kratos_out.npz", t=np.array(stage.T), p=np.array(stage.P), v=np.array(stage.V))
    if trace_every:
        with open("trace.txt", "w") as fh:
            fh.writelines("%.12e %.12e %.12e %.12e\n" % row for row in stage.trace)
    print(f"Kratos DEM: {N} particles, {stage.n_step} steps of {job['dt']:.4g} s, {len(tri)} wall triangles, "
          f"{time.time() - t_loop:.1f} s loop, {time.time() - t_start:.1f} s total", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
