"""Vibro-acoustics: sound coupled two-way to a vibrating structure in ONE study (close-out item C9).

The model is an assembly meshed as one conformal mesh (bodies imprinted on each other): some bodies are FLUID (air,
water: the sound field), the others are SOLID structure (3-D elasticity); flat faces of the fluid may also carry a
thin PLATE (Kirchhoff bending plate on that face, thickness and edge condition given; the plate's other side is
vacuum / unloaded). Interior problems (a cavity bounded partly by flexible structure) and exterior ones (a structure
radiating into open air / water: a fluid sphere around the model, 'Open space' on its outer face) are the same
equations.

Formulation (stated, as the brief asks): monolithic u-p, time-harmonic e^{i w t}, SI units inside the solvers.
  structure:  (K_s (1 + i eta) - w^2 M_s) u + C^T p = F_s       (the fluid pressure loads the wet faces: -p n_s)
  plate:      (K_p (1 + i eta) - w^2 M_p) w + C_p^T p = F_p     (w along the normal pointing into the fluid)
  fluid:      (H + G - w^2 Q + i w B) p + w^2 (C u + C_p w) = F_f
with H = int grad p . grad q / rho_f, Q = int p q / (rho_f c^2), C = int_wet q (u . n_s) (n_s out of the structure,
into the fluid), B = int p q / (rho_f c) on the absorbing / radiation faces, G = int p q / (rho_f R) on the radiation
faces (first-order spherical radiation condition dp/dn = -(ik + 1/R) p, R = distance from the radiation centre:
exact for a monopole field), F_f = i w v int q on faces vibrating with a given normal velocity v (into the fluid),
eta = 2 zeta the structural loss factor (the Harmonic study's damping ratio). Coupled natural frequencies: the same
matrices without damping, K x = w^2 M x (non-symmetric; shift-and-invert, the spurious zero-frequency 'uniform
pressure' solution of a closed cavity skipped); computed when the fluid has no absorbing / radiation face.

Two independent implementations (each assembles its own matrices from the mesh; the verdict compares every output):
* scikit-fem (va_skfem.py, SolverStudio's own): solid and fluid as two sub-meshes (P2 on quadratic tetrahedra), the
  coupling assembled on the solid side's wet facets and moved to the fluid's unknowns through the shared mesh nodes;
  plates: Morley elements (non-conforming Kirchhoff triangle);
* FEniCSx (va_fenicsx.py, DOLFINx of the Windows solver pack): one mesh with cell tags, the wet interface found from
  the tags (interior facets between a solid and a fluid cell), the coupling as an interior-facet integral; plates:
  continuous P2 with interior penalty (C0-IP Kirchhoff plate).
Outputs: coupled natural frequencies, frequency response (structure displacement at a point, sound pressure and SPL
at a point), radiated power (the flux 1/2 int |p|^2 / (rho c) through the absorbing / radiation faces), the force of
the fluid on faces with a given velocity (radiation impedance), sound pressure on a ring of points (directivity).
"""
from __future__ import annotations

import json
import os
import time

import numpy as np

SOLVERS = ("scikit-fem", "FEniCSx")
DEFAULTS = {"fluid_bodies": None, "plates": [], "center": None, "dir_radius": 0.0, "dir_axis": [0.0, 0.0, 1.0],
            "dir_ref": [1.0, 0.0, 0.0], "dir_span": 180.0, "dir_step": 15.0, "modes": True, "enclose": False}
FLUID_FIX = ("open", "absorbing", "radiation")
SOLID_FIX = ("fixed", "roller", "fix_x", "fix_y", "fix_z")
EDGES = {"simply": "Simply supported (w = 0)", "clamped": "Clamped (w = 0, slope = 0)"}
RESULT_KEYS = ("va_mf", "va_mu", "va_mp", "va_f", "va_up", "va_pp", "va_power", "va_fsrc", "va_ring", "va_ufield",
               "va_pfield", "va_ring_ang")


def settings(st) -> dict:
    c = dict(DEFAULTS)
    c.update({k: v for k, v in (getattr(st, "vibro", None) or {}).items() if v is not None})
    c["plates"] = [dict(p) for p in (c.get("plates") or [])]
    return c


def is_fluid_name(name: str) -> bool:
    """Whole words only: 'Air box', 'air_volume', 'FluidDomain' - not 'Fairing', 'Stair' or 'Airfoil' (2026-12-21)."""
    import re
    words = [w.lower() for w in re.findall(r"[A-Z]?[a-z]+|[A-Z]+(?![a-z])", name or "")]
    return any(w in ("fluid", "air", "water", "cavity", "airbox", "airvolume", "airdomain") for w in words)


def fluid_bodies(st, mesh) -> list:
    """The fluid bodies: the study's choice, else every body whose name says fluid / air / water / cavity (the sphere
    made around the model is named 'Fluid (around the model)')."""
    c = settings(st)
    if c["fluid_bodies"]:
        return [int(b) for b in c["fluid_bodies"] if int(b) in mesh.bodies]
    return [b for b, n in zip(mesh.bodies, mesh.body_names) if is_fluid_name(n)]


def available():
    import importlib.util
    out = []
    if importlib.util.find_spec("skfem") is not None:
        out.append("scikit-fem")
    try:
        from ...core import native
        if native.has("fenicsx") and native.has("gcc"):
            out.append("FEniCSx")
    except Exception:  # noqa: BLE001
        pass
    return out


def has_radiation(st) -> bool:
    return bool(settings(st)["enclose"]) or any(f.kind in ("absorbing", "radiation") for f in st.fixtures)


def enclose_faces(st, mesh) -> list:
    """The outer face(s) of the fluid sphere made around the model ('Make a fluid sphere around the model'): open
    space, the radiation condition is put there automatically."""
    if not settings(st)["enclose"]:
        return []
    from ...core.mesher import ENCLOSE_NAME
    _fl, kind = classify(st, mesh)
    sph = {b for b, n in zip(mesh.bodies, mesh.body_names) if n == ENCLOSE_NAME}
    return sorted(f for f, k in kind.items() if k == "fluid" and mesh.body_of_face(f) in sph)


def sweep(st):
    if not any(l.kind in ("force", "pressure", "velocity") for l in st.loads):
        return np.zeros(0)
    n = int(st.n_freq)
    return np.linspace(float(st.f_start), float(st.f_end), n) if n > 1 else np.array([float(st.f_start)])


def wants_modes(st) -> bool:
    return bool(settings(st)["modes"]) and int(st.n_modes) > 0 and not has_radiation(st)


# ----------------------------------------------------------------------------------------------- checks
def classify(st, mesh):
    """(fluid body set, {face: 'fluid' | 'solid' | 'wet' | 'inner'}) - a face of a fluid body only, of the structure
    only, between structure and fluid (wet), or between two bodies of the same kind (inside)."""
    fl = set(fluid_bodies(st, mesh))
    owners = {}
    for f, b in mesh.face_body:
        owners.setdefault(int(f), set()).add(int(b))
    kind = {}
    for f, bs in owners.items():
        isf = [b in fl for b in bs]
        if len(bs) == 1:
            kind[f] = "fluid" if isf[0] else "solid"
        elif all(isf) or not any(isf):
            kind[f] = "inner"
        else:
            kind[f] = "wet"
    return fl, kind


def issues(st, mesh=None) -> list:
    """What stops a vibro-acoustic run (plain words for the preflight)."""
    out = []
    if st.type != "vibroacoustic":
        return out
    if st.sound_speed <= 0 or st.fluid_density <= 0:
        out.append("Give the fluid a positive sound speed and density (Fluid).")
    if getattr(st, "element", "tet") == "hex":
        out.append("Vibro-acoustics runs on tetrahedra (switch the mesh to tetrahedra).")
    if not sweep(st).size and not wants_modes(st):
        out.append("Nothing to compute: add a vibrating load or sound source (frequency sweep), or ask for coupled "
                   "modes (a closed cavity: no Open space / anechoic face).")
    if len(sweep(st)) and (st.f_start <= 0 or st.f_end < st.f_start):
        out.append("The frequency sweep needs 0 < start <= end.")
    if any(l.kind == "gravity" for l in st.loads):
        out.append("Gravity is not a vibrating load: remove it from the vibro-acoustic study.")
    if mesh is None:
        return out
    solved = len(getattr(mesh, "tets", [])) > 0           # a solve mesh (else the picking tessellation)
    if solved and (getattr(mesh, "is_hex", False) or not mesh.quadratic):
        out.append("Vibro-acoustics needs a quadratic tetrahedral mesh (Mesh > quadratic elements).")
        return out
    fl, kind = classify(st, mesh)
    if settings(st)["enclose"] and not enclose_faces(st, mesh):
        out.append("The fluid sphere around the model is missing from the geometry (Fluid > Make a fluid sphere "
                   "around the model).")
    if not fl:
        out.append("No fluid body: name a body 'Fluid' / 'Air' / 'Water', tick it under Fluid, or let the program "
                   "make a fluid sphere around the model (Fluid > Make the fluid around the model).")
        return out
    c = settings(st)
    plate_faces = {int(f) for p in c["plates"] for f in p.get("faces", [])}
    for fx in st.fixtures:
        for f in fx.faces:
            k = kind.get(int(f))
            if fx.kind in FLUID_FIX and k != "fluid":
                out.append(f"{fx.name or fx.kind}: face {f} is not an outer face of the fluid.")
            if fx.kind in FLUID_FIX and int(f) in plate_faces:
                out.append(f"Face {f} carries a plate: it cannot be open / anechoic as well.")
            if fx.kind in SOLID_FIX and k not in ("solid", "wet"):
                out.append(f"{fx.name or fx.kind}: face {f} is not a face of a structure body.")
    for ld in st.loads:
        for f in ld.faces:
            k = kind.get(int(f))
            if ld.kind == "velocity" and (k != "fluid" or int(f) in plate_faces):
                out.append(f"Vibrating face {f}: give a velocity on an outer face of the fluid (not a plate).")
            if ld.kind in ("force", "pressure") and not (k in ("solid", "wet") or int(f) in plate_faces):
                out.append(f"{ld.kind.capitalize()} on face {f}: put structure loads on faces of a structure body or "
                           "on a plate.")
    for i, p in enumerate(c["plates"]):
        if float(p.get("thickness", 0) or 0) <= 0:
            out.append(f"Plate {i + 1}: give a positive thickness.")
        if p.get("edge", "simply") not in EDGES:
            out.append(f"Plate {i + 1}: edge condition must be simply supported or clamped.")
        for f in p.get("faces", []):
            if kind.get(int(f)) != "fluid":
                out.append(f"Plate {i + 1}: face {f} is not an outer face of the fluid.")
        if p.get("faces"):
            try:
                plate_normal(mesh, p["faces"])
            except ValueError as e:
                out.append(f"Plate {i + 1}: {e}")
        else:
            out.append(f"Plate {i + 1}: select its face(s).")
    solid = [b for b in mesh.bodies if b not in fl]
    if solid and not any(kind.get(int(f)) == "wet" for f in kind):
        out.append("The structure does not touch the fluid (no shared face): imprint the bodies (an assembly) or make "
                   "the fluid around the model.")
    if len(sweep(st)):
        if solved and not _inside(mesh, np.asarray(st.probe, float), fl):
            out.append("The microphone (Fluid > Probes) must lie inside the fluid.")
        elif not solved:
            lo, hi = mesh.nodes.min(0), mesh.nodes.max(0)
            if any(not (lo[i] - 1e-9 <= st.probe[i] <= hi[i] + 1e-9) for i in range(3)):
                out.append("The microphone (Fluid > Probes) is outside the model: it must lie inside the fluid.")
    return out


def plate_normal(mesh, faces):
    """Unit normal of a flat plate face pointing INTO the fluid (the mesher orients boundary triangles outward)."""
    P = mesh.nodes
    t = mesh.face_tris(faces)
    nv = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])
    a = np.linalg.norm(nv, axis=1)
    if not len(t) or a.sum() <= 0:
        raise ValueError("the face has no triangles")
    ref = nv[np.argmax(a)]
    nv = np.where((nv @ ref)[:, None] < 0, -nv, nv)       # (a picking tessellation's triangles are not oriented)
    n = nv.sum(0) / np.linalg.norm(nv.sum(0))
    if float(np.abs(nv / a[:, None] @ n).min()) < 0.9999:
        raise ValueError("a plate must be flat (one plane)")
    return -n


def _inside(mesh, x, bodies) -> bool:
    return bool(locate(mesh, np.asarray(x, float).reshape(1, 3), bodies)[0])


def locate(mesh, pts, bodies):
    """True where a point (mm) lies in a tetrahedron (corners) of the given bodies."""
    T = mesh.tets[np.isin(mesh.tet_body, list(bodies))][:, :4]
    V = mesh.nodes[T]
    lo, hi = V.min(1), V.max(1)
    out = np.zeros(len(pts), bool)
    for i, x in enumerate(pts):
        cand = np.nonzero(np.all((lo - 1e-9 <= x) & (x <= hi + 1e-9), axis=1))[0]
        for k in cand:
            A = (V[k, 1:] - V[k, 0]).T
            try:
                lam = np.linalg.solve(A, x - V[k, 0])
            except np.linalg.LinAlgError:
                continue
            if lam.min() >= -1e-9 and lam.sum() <= 1 + 1e-9:
                out[i] = True
                break
    return out


def sphere_fit(P):
    """Least-squares sphere through points: (centre, radius)."""
    A = np.hstack([2 * P, np.ones((len(P), 1))])
    b = (P ** 2).sum(1)
    sol = np.linalg.lstsq(A, b, rcond=None)[0]
    c = sol[:3]
    return c, float(np.sqrt(sol[3] + c @ c))


def ring_points(st, mesh, fl):
    """Directivity ring (mm): points at dir_radius from the radiation centre, at angles 0..dir_span from dir_axis in
    the plane of dir_axis and dir_ref; only those inside the fluid. -> (angles deg, points mm)."""
    c = settings(st)
    r = float(c["dir_radius"] or 0)
    if r <= 0:
        return np.zeros(0), np.zeros((0, 3))
    ctr = np.asarray(radiation_center(st, mesh), float)
    ax = np.asarray(c["dir_axis"], float)
    ax = ax / np.linalg.norm(ax)
    ref = np.asarray(c["dir_ref"], float)
    ref = ref - (ref @ ax) * ax
    ref = ref / np.linalg.norm(ref)
    ang = np.arange(0.0, float(c["dir_span"]) + 1e-9, float(c["dir_step"]))
    pts = ctr + r * (np.outer(np.cos(np.radians(ang)), ax) + np.outer(np.sin(np.radians(ang)), ref))
    ok = locate(mesh, pts, fl)
    return ang[ok], pts[ok]


def radiation_center(st, mesh):
    """mm: the study's centre, else the centre of the sphere best fitting the radiation faces, else the model centre."""
    c = settings(st)
    if c["center"] is not None:
        return [float(x) for x in c["center"]]
    rf = [f for fx in st.fixtures if fx.kind == "radiation" for f in fx.faces] + enclose_faces(st, mesh)
    if rf:
        return [float(x) for x in sphere_fit(mesh.nodes[mesh.face_nodes(rf)])[0]]
    return [float(x) for x in mesh.nodes.mean(0)]


def probe_node(st, mesh, fl):
    """(global node, 'solid' | 'plate') whose displacement is reported: the structure corner node nearest dyn_probe,
    else the plate corner node nearest the first plate's centroid, else the solid corner node farthest from the
    fixed faces. None when there is no structure."""
    c = settings(st)
    P = mesh.nodes
    solid_t = mesh.tets[~np.isin(mesh.tet_body, list(fl))][:, :4]
    cand, kinds = [], []
    if len(solid_t):
        s = np.unique(solid_t)
        cand.append(s)
        kinds += ["solid"] * len(s)
    pl = [int(f) for p in c["plates"] for f in p.get("faces", [])]
    if pl:
        q = np.unique(mesh.face_tris(pl))
        cand.append(q)
        kinds += ["plate"] * len(q)
    if not cand:
        return None, None
    nodes = np.concatenate(cand)
    if st.dyn_probe:
        i = int(np.argmin(np.linalg.norm(P[nodes] - np.asarray(st.dyn_probe, float), axis=1)))
    elif pl:
        q = np.unique(mesh.face_tris([int(f) for f in c["plates"][0]["faces"]]))
        cen = P[q].mean(0)
        sub = np.nonzero(np.array(kinds) == "plate")[0]
        i = int(sub[np.argmin(np.linalg.norm(P[nodes[sub]] - cen, axis=1))])
    else:
        faces = [f for fx in st.fixtures if fx.kind in SOLID_FIX for f in fx.faces]
        ref = P[np.unique(mesh.face_tris(faces))].mean(0) if faces else P[nodes].mean(0)
        i = int(np.argmax(np.linalg.norm(P[nodes] - ref, axis=1)))
    return int(nodes[i]), kinds[i]


# ----------------------------------------------------------------------------------------------- job
def prepare(st, mesh, workdir):
    """Write the solver-neutral job (geometry, materials, conditions in SI units) -> path of job.json. Every solver
    reads the same job and assembles its own matrices."""
    from .model import body_material
    from .common import roller_axis
    probs = issues(st, mesh)
    if probs:
        raise ValueError("\n".join(probs))
    os.makedirs(workdir, exist_ok=True)
    c = settings(st)
    fl, kind = classify(st, mesh)
    tb = np.asarray(mesh.tet_body)
    fluid = np.isin(tb, list(fl))
    E = np.zeros(len(tb))
    nu = np.zeros(len(tb))
    rho = np.zeros(len(tb))
    for b in np.unique(tb[~fluid]):
        m = body_material(st, int(b))
        sel = tb == b
        E[sel], nu[sel], rho[sel] = float(m["E"]) * 1e9, float(m["nu"]), float(m["density"])
    wet = sorted(f for f, k in kind.items() if k == "wet")
    fix = []
    for fx in st.fixtures:
        if fx.kind == "fixed":
            fix.append({"faces": list(map(int, fx.faces)), "comps": [0, 1, 2]})
        elif fx.kind in ("fix_x", "fix_y", "fix_z"):
            fix.append({"faces": list(map(int, fx.faces)), "comps": [{"fix_x": 0, "fix_y": 1, "fix_z": 2}[fx.kind]]})
        elif fx.kind == "roller":
            ax = roller_axis(mesh, fx.faces, strict=False)
            if ax is None:
                # review 2026-12-24: the strict form raised SystemExit in the run's worker thread (it catches
                # Exception only): the run dialog hung
                raise ValueError(f"Roller/Slider '{fx.name or 'Roller'}': the solvers take a roller on a flat face "
                                 "normal to X, Y or Z only - pick flat faces, or use Fixed X / Y / Z.")
            fix.append({"faces": list(map(int, fx.faces)), "comps": [int(ax)]})
    plates = []
    for p in c["plates"]:
        m = p.get("material") or st.material
        plates.append({"faces": [int(f) for f in p["faces"]], "t": float(p["thickness"]) * 1e-3,
                       "E": float(m["E"]) * 1e9, "nu": float(m["nu"]), "rho": float(m["density"]),
                       "edge": p.get("edge", "simply"), "n": plate_normal(mesh, p["faces"]).tolist(),
                       "refine": int(p.get("refine", 1))})
    plate_faces = {f for p in plates for f in p["faces"]}
    loads = []
    for ld in st.loads:
        faces = [int(f) for f in ld.faces]
        if ld.kind == "velocity":
            loads.append({"kind": "velocity", "faces": faces, "v": float(ld.value)})
        elif ld.kind in ("force", "pressure"):
            on_plate = [i for i, p in enumerate(plates) if set(faces) & set(p["faces"])]
            area = mesh.face_area(faces) * 1e-6
            if on_plate:
                i = on_plate[0]
                if ld.kind == "force":
                    dn = float(np.dot(np.asarray(ld.direction, float) / (np.linalg.norm(ld.direction) or 1),
                                      plates[i]["n"]))
                    q = float(ld.value) * dn / area
                else:
                    q = float(ld.value) * 1e6                 # "into the face" = towards the fluid
                loads.append({"kind": "plate", "plate": i, "faces": faces, "q": q})
            elif ld.kind == "force":
                d = np.asarray(ld.direction, float)
                d = d / (np.linalg.norm(d) or 1.0)
                loads.append({"kind": "traction", "faces": faces, "t": (float(ld.value) / area * d).tolist()})
            else:
                loads.append({"kind": "pressure", "faces": faces, "p": float(ld.value) * 1e6})
    freqs = sweep(st)
    node, nk = probe_node(st, mesh, fl)
    pl_of = None
    if nk == "plate":
        pl_of = next(i for i, p in enumerate(plates) if node in set(np.unique(mesh.face_tris(p["faces"]))))
    ang, ring = ring_points(st, mesh, fl)
    job = {
        "c": float(st.sound_speed), "rho_f": float(st.fluid_density), "eta": 2.0 * float(st.harm_zeta),
        "wet": wet, "fix": fix, "plates": plates, "loads": loads,
        "open": sorted({int(f) for fx in st.fixtures if fx.kind == "open" for f in fx.faces}),
        "absorbing": sorted({int(f) for fx in st.fixtures if fx.kind == "absorbing" for f in fx.faces}),
        "radiation": sorted({int(f) for fx in st.fixtures if fx.kind == "radiation" for f in fx.faces}
                            | set(enclose_faces(st, mesh))),
        "center": (np.asarray(radiation_center(st, mesh)) * 1e-3).tolist(),
        "freqs": [float(f) for f in freqs], "n_modes": int(st.n_modes) if wants_modes(st) else 0,
        "probe_p": (np.asarray(st.probe, float) * 1e-3).tolist(), "probe_u": node, "probe_kind": nk,
        "probe_plate": pl_of, "ring": (ring * 1e-3).tolist(), "ring_ang": ang.tolist(),
        "plate_faces": sorted(plate_faces),
    }
    npz = os.path.join(workdir, "va_mesh.npz")
    np.savez(npz, X=mesh.nodes * 1e-3, tets=mesh.tets, fluid=fluid, E=E, nu=nu, rho=rho, tris=mesh.tris[:, :3],
             tri_face=mesh.tri_face)
    job["mesh"] = os.path.abspath(npz)
    job["out"] = os.path.abspath(os.path.join(workdir, "va_result.npz"))
    jp = os.path.join(workdir, "va_job.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(job, fh)
    return jp


def run(name, study, mesh, workdir, log=None):
    """One solver's coupled solve -> StructResult (freqs / modes: coupled modes; vibro: the sweep)."""
    from .model import StructResult
    jp = prepare(study, mesh, workdir)
    job = json.load(open(jp, encoding="utf-8"))
    if os.path.exists(job["out"]):
        os.remove(job["out"])
    t0 = time.time()
    here = os.path.dirname(os.path.abspath(__file__))
    if name == "scikit-fem":
        import subprocess
        import sys
        from ...core import runctl
        root = os.path.dirname(os.path.dirname(os.path.dirname(here)))
        flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
        p = runctl.run([sys.executable, "-u", "-m", "solverstudio.modules.structural.va_skfem", jp],
                       capture_output=True, text=True, cwd=workdir, creationflags=flags,
                       env={**os.environ, "PYTHONPATH": root})
        txt = (p.stdout or "") + (p.stderr or "")
        rc = p.returncode
    elif name == "FEniCSx":
        from ...core import native
        p = native.run_python(os.path.join(here, "va_fenicsx.py"), [jp], cwd=workdir,
                              extra_env={"OMP_NUM_THREADS": "4"})
        txt = (p.stdout or "") + (p.stderr or "")
        rc = p.returncode
    else:
        raise ValueError(f"unknown vibro-acoustic solver {name}")
    with open(os.path.join(workdir, "solver.log"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write(txt)
    if log:
        log(txt[-3000:])
    if rc != 0 or not os.path.exists(job["out"]):
        tail = txt.strip().splitlines()[-15:]
        raise RuntimeError(f"{name} (vibro-acoustics) failed:\n" + "\n".join(tail))
    z = np.load(job["out"], allow_pickle=False)
    r = StructResult(solver=str(z["solver"]), nodes=mesh.nodes)
    r.vibro = {k: np.asarray(z[k]) for k in z.files if k.startswith("va_")}
    r.vibro["probe_kind"] = job["probe_kind"]
    r.vibro["has_power"] = bool(job["absorbing"] or job["radiation"])
    if "va_mf" in z.files and len(z["va_mf"]):
        r.freqs = [float(x) for x in z["va_mf"]]
        r.modes = [np.asarray(m, float) for m in z["va_mu"]]
    if "va_f" in z.files and len(z["va_f"]):
        r.pprobe = [float(abs(x)) for x in z["va_pp"]]
        k = int(np.argmax(np.abs(z["va_up"]).max(1))) if len(z["va_up"]) else len(z["va_f"]) - 1
        r.disp = np.asarray(z["va_ufield"][k], float)
    if "notes" in z.files:
        r.notes = [str(x) for x in z["notes"]]
    r.seconds = time.time() - t0
    return r


# ----------------------------------------------------------------------------------------------- outputs
def u_amp(up):
    """Displacement amplitude (largest |u(t)| over a cycle) of complex vectors (n, 3)."""
    up = np.asarray(up, complex).reshape(-1, 3)
    a, b = up.real, up.imag
    aa, bb, ab = (a * a).sum(1), (b * b).sum(1), (a * b).sum(1)
    return np.sqrt(0.5 * (aa + bb) + np.sqrt(0.25 * (aa - bb) ** 2 + ab ** 2))


def key_outputs(study, r) -> dict:
    """Compared outputs: coupled modes, and per frequency the probe displacement amplitude (mm), the probe pressure
    amplitude (Pa), the radiated power (W); the sound pressure on the directivity ring at the last frequency."""
    out = {}
    v = getattr(r, "vibro", None) or {}
    for i, f in enumerate(v.get("va_mf", [])):
        out[f"coupled mode {i + 1} (Hz)"] = float(f)
    fs = v.get("va_f", [])
    for i, f in enumerate(fs):
        if v.get("probe_kind") and len(v.get("va_up", [])):
            out[f"|u| at the structure probe, {f:g} Hz (mm)"] = float(u_amp(v["va_up"][i])[0]) * 1e3
        out[f"|p| at the probe, {f:g} Hz (Pa)"] = float(abs(v["va_pp"][i]))
        if v.get("has_power") and len(v.get("va_power", [])):
            out[f"radiated power, {f:g} Hz (W)"] = float(v["va_power"][i])
    ring = v.get("va_ring")
    if ring is not None and len(fs) and np.size(ring):
        for a, p in zip(v["va_ring_ang"], np.abs(ring[-1])):
            out[f"directivity: |p| at {a:g} deg, {fs[-1]:g} Hz (Pa)"] = float(p)
    return out


def summary(st) -> str:
    c = settings(st)
    bits = [f"c {st.sound_speed:g} m/s, rho {st.fluid_density:g} kg/m³"]
    if c["plates"]:
        bits.append(f"{len(c['plates'])} plate(s)")
    if wants_modes(st):
        bits.append(f"{int(st.n_modes)} coupled modes")
    if len(sweep(st)):
        bits.append(f"sweep {st.f_start:g}-{st.f_end:g} Hz ({int(st.n_freq)} pts)")
    return "; ".join(bits)
