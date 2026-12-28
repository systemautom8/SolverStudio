"""Full-wave electromagnetics on meshed CAD (close-out item C7): a frequency-domain study of the time-harmonic
Maxwell equations on any STEP / IGES / BREP / STL shape.

What a study has (StructStudy.type == "fullwave", the settings in StructStudy.fw - DEFAULTS below):
* mode "interior": the CAD solids are the field region (a cavity, waveguide or filter: air or dielectric inside metal
  walls); every face not set otherwise is a wall - perfectly conducting, or a real metal by its surface impedance;
  mode "open": the CAD bodies sit in an automatic air sphere with a first-order absorbing boundary (fwmesh.py);
* bodies: vacuum / air, dielectric (eps_r, loss tangent, mu_r), perfect conductor, metal (conductivity: surface
  impedance on its faces);
* faces: perfect conductor, metal (surface impedance), absorbing (first-order), waveguide / coaxial ports (the port
  mode is found from the face's shape: rectangle -> TE10, annulus -> TEM);
* excitations: each port in turn (S-parameters over the sweep), and / or an incident plane wave (scattering);
* outputs: S-parameters, eigenmodes of a closed cavity with Q (wall and dielectric losses), nodal E and H on the
  model (and any cut plane), far field: gain / directivity of an antenna (port excitation in an open study),
  radar cross-section (plane wave).

Two independent solvers (each its own finite-element code, mesh shared):
* FEniCSx (fx_fullwave.py): N1curl (Nedelec first kind) degree 2, real forms + SciPy complex assembly and SuperLU;
* Elmer (run_elmer_fw.py): VectorHelmholtz (Nedelec edge elements, quadratic approximation, Piola), its own Robin
  ports / absorbing / surface-impedance terms, its own eigen solver (Kikuchi mixed form).
Both give nodal E and H; S-parameters, far fields, RCS, gain and Q are computed from them by the same code here.
"""
from __future__ import annotations

import copy
import json
import os
import time

import numpy as np

from . import fw_core as core
from .fwmesh import AIR_TAG, OUTER_TAG, HUYGENS_TAG

SOLVERS = ("FEniCSx", "Elmer")
DEFAULTS = {"mode": "interior", "bodies": {}, "boundaries": [], "walls": "pec", "wall_sigma": 5.8e7, "faces": {}, "ports": [],
            "plane_wave": {}, "f_start": 8e9, "f_end": 12e9, "n_freq": 5, "eigen": False, "n_modes": 3,
            "epw": 8.0, "circle": 32, "air_margin": 0.6, "order": 2, "view_freq": None}
BODY_KINDS = {"vacuum": "Air / vacuum", "dielectric": "Dielectric (eps_r, loss tangent)",
              "pec": "Perfect conductor", "metal": "Metal (conductivity: surface impedance)"}
FACE_KINDS = {"pec": "Perfect conductor", "metal": "Metal (surface impedance)", "abc": "Absorbing (open, first order)"}
# verdict tolerances: name ending -> (tolerance, absolute?)
TOLS = [("(GHz)", 0.01, False), ("Q", 0.05, False), ("|", 0.02, True), ("(dBi)", 0.3, True), ("(m²)", 0.05, False),
        ("(dBsm)", 0.25, True)]


def settings(st) -> dict:
    """The study's full-wave settings with the defaults filled in (a copy); ValueError for values it cannot solve."""
    fw = copy.deepcopy(DEFAULTS)
    fw.update(copy.deepcopy(getattr(st, "fw", None) or {}))
    fw["bodies"] = {str(k): dict(v) for k, v in (fw.get("bodies") or {}).items()}
    fw["faces"] = {str(k): dict(v) for k, v in (fw.get("faces") or {}).items()}
    for b in fw.get("boundaries") or []:          # the Boundaries the user set (later ones win)
        for f in b.get("faces", []):
            fw["faces"][str(int(f))] = {k: v for k, v in b.items() if k in ("kind", "sigma")}
    fw["n_freq"] = max(1, int(fw["n_freq"]))
    fw["f_start"], fw["f_end"] = float(fw["f_start"]), float(fw["f_end"])
    if fw["f_start"] <= 0 or fw["f_end"] < fw["f_start"]:
        raise ValueError("Frequency sweep: the start must be above 0 and the end not below the start.")
    if float(fw["epw"]) < 4:
        raise ValueError("Mesh: use at least 4 elements per wavelength.")
    for b, k in fw["bodies"].items():
        if k.get("kind") not in BODY_KINDS:
            raise ValueError(f"Body {b}: unknown kind {k.get('kind')}.")
        if k.get("kind") == "dielectric" and float(k.get("eps_r", 1.0)) < 1.0:
            raise ValueError(f"Body {b}: the relative permittivity must be at least 1.")
        if k.get("kind") == "metal" and float(k.get("sigma", 0.0)) <= 0:
            raise ValueError(f"Body {b}: give the metal's conductivity (S/m).")
    return fw


def freqs(fw):
    if fw["n_freq"] == 1:
        return np.array([fw["f_start"]])
    return np.linspace(fw["f_start"], fw["f_end"], fw["n_freq"])


def body_kind(fw, tag):
    return (fw["bodies"].get(str(int(tag))) or {"kind": "vacuum"}).get("kind", "vacuum")


def issues(st, tess=None) -> list:
    """What stops a run, in plain words (the preflight)."""
    out = []
    try:
        fw = settings(st)
    except ValueError as e:
        return [str(e)]
    if not fw["eigen"] and not fw["ports"] and not fw["plane_wave"]:
        out.append("Add a port or an incident plane wave (or switch on Resonances) - there is nothing to solve.")
    if fw["eigen"] and fw["mode"] != "interior":
        out.append("Resonances (eigenmodes) are computed for closed cavities: set the study to 'Interior "
                   "(cavity / waveguide)'.")
    if fw["eigen"] and (fw["ports"] or any(v.get("kind") == "abc" for v in fw["faces"].values())):
        out.append("Resonances need a closed cavity: remove the ports and absorbing faces (or switch Resonances off).")
    if fw["plane_wave"] and fw["mode"] != "open":
        out.append("An incident plane wave needs an open study (bodies in air).")
    if fw["plane_wave"] and any(v.get("kind") == "metal" for v in fw["bodies"].values()):
        out.append("Scattering of a plane wave is solved for perfect conductors and dielectrics: set the metal bodies "
                   "to 'Perfect conductor' (their loss is negligible for the radar cross-section).")
    if fw["mode"] == "open" and tess is not None:
        kinds = [body_kind(fw, b) for b in tess.bodies]
        if all(k == "vacuum" for k in kinds) and not fw["ports"]:
            out.append("Open study: set at least one body to a conductor or a dielectric (Materials).")
    for i, p in enumerate(fw["ports"]):
        if not p.get("faces"):
            out.append(f"Port {i + 1} has no face.")
    if tess is not None:
        fb = np.asarray(tess.face_body)
        for f_, spec in fw["faces"].items():
            own = [int(b) for b in fb[fb[:, 0] == int(f_), 1]]
            if spec and spec.get("kind") in ("pec", "metal") and \
                    sum(body_kind(fw, b) in ("vacuum", "dielectric") for b in own) > 1:
                out.append(f"Face {f_} lies between two field bodies: a conductor inside the field region (an iris, a "
                           "septum) cannot be a face. Cut it out of the CAD model as a gap with some thickness.")
        for i, p in enumerate(fw["ports"]):
            try:
                pm = detect_port(tess, p["faces"])
                fc, _f2 = port_cutoffs(pm, port_eps(tess, p["faces"], fw))
                if not fw["eigen"] and fc and float(fw["f_start"]) <= 1.02 * fc:
                    out.append(f"Port {i + 1} carries no wave below its cut-off, {fc / 1e9:.4g} GHz: start the sweep "
                               f"above {1.02 * fc / 1e9:.4g} GHz (Frequency).")
            except ValueError as e:
                out.append(f"Port {i + 1}: {e}")
            # a port is on the boundary of the field region: its face may touch one field body only (the other side,
            # if any, a conductor - a hole in the mesh); open studies: never the air
            for f in p.get("faces", []):
                own = [int(b) for b in fb[fb[:, 0] == int(f), 1]]
                field = [b for b in own if body_kind(fw, b) in ("vacuum", "dielectric")]
                if len(field) != 1 or (fw["mode"] == "open" and len(own) == 1):
                    out.append(f"Port {i + 1}: face {f} is not on the boundary of the field region - a port must be "
                               "a cross-section that ends the guide (backed by a conductor in an open study).")
                    break
    return out


# ------------------------------------------------------------------------------------------------- ports
def port_cutoffs(pm, eps_r=1.0):
    """(cut-off of the port's mode, cut-off of the next mode) in Hz; a coaxial line: (0, its first TE mode)."""
    c = core.C0_MM / np.sqrt(float(eps_r) or 1.0)                  # mm/s
    if pm["kind"] == "coax":
        return 0.0, c / (np.pi * (pm["ri"] + pm["ro"]))
    a, b = float(pm["a"]), float(pm["b"])
    return c / (2 * a), min(c / a, c / (2 * b))


def detect_port(mesh, faces):
    """The port mode of a set of flat faces, from their shape: a rectangle -> TE10 (E along the short side), an
    annulus -> coaxial TEM. Uses the mesh triangles (outward normals). Returns the fw_core port dict."""
    P = np.asarray(mesh.nodes, float)
    T = mesh.face_tris(list(faces))
    if len(T) == 0:
        raise ValueError("the port face has no triangles")
    A, nrm = core.tri_geom(P, T)
    n = (A[:, None] * nrm).sum(0)
    if np.linalg.norm(n) < 1e-9 * A.sum():
        raise ValueError("the port face is not flat")
    n /= np.linalg.norm(n)
    if np.abs(nrm @ n).min() < 0.999:
        raise ValueError("a port must be a flat face (a waveguide or coaxial cross-section)")
    area = float(A.sum())
    # boundary edges of the face set
    from collections import Counter
    ec = Counter()
    for a, b, c in T:
        for e in ((a, b), (b, c), (c, a)):
            ec[tuple(sorted((int(e[0]), int(e[1]))))] += 1
    bnd = [e for e, k in ec.items() if k == 1]
    bn = np.unique(np.array(bnd).ravel())
    # loops
    adj = {}
    for a, b in bnd:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    seen, loops = set(), []
    for s in bn:
        if s in seen:
            continue
        stack, comp = [int(s)], []
        while stack:
            q = stack.pop()
            if q in seen:
                continue
            seen.add(q)
            comp.append(q)
            stack += [w for w in adj[q] if w not in seen]
        loops.append(comp)
    e1 = np.cross(n, [1.0, 0, 0] if abs(n[0]) < 0.9 else [0, 1.0, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    if len(loops) == 2:
        # coaxial: two circles around one centre
        big = max(loops, key=lambda l: np.ptp(P[l] @ e1))
        c = P[big].mean(0)
        rs = [np.linalg.norm((P[l] - c) - np.outer((P[l] - c) @ n, n), axis=1) for l in loops]
        ri, ro = sorted(float(r.mean()) for r in rs)
        if max(float(np.ptp(r)) for r in rs) > 0.03 * ro or ri <= 0:
            raise ValueError("two boundary loops but not two circles around one centre (a coaxial port is an "
                             "annulus)")
        # area of the faceted annulus: the effective radii keep the mode's normalisation on the mesh
        return {"kind": "coax", "c": c.tolist(), "n": n.tolist(), "ri": ri, "ro": ro, "area": area}
    if len(loops) != 1:
        raise ValueError(f"the port face has {len(loops)} boundary loops (a rectangle or an annulus is needed)")
    Q = P[bn] - P[bn].mean(0)
    q2 = np.stack([Q @ e1, Q @ e2], axis=1)
    w, V = np.linalg.eigh(q2.T @ q2)
    best = None
    for ang in np.linspace(0, np.pi / 2, 721):           # the bounding rectangle of least area
        cth, sth = np.cos(ang), np.sin(ang)
        R = q2 @ np.array([[cth, -sth], [sth, cth]])
        lo, hi = R.min(0), R.max(0)
        ar = float(np.prod(hi - lo))
        if best is None or ar < best[0]:
            best = (ar, ang, lo, hi)
    ar, ang, lo, hi = best
    if abs(ar - area) > 0.01 * area:
        raise ValueError("the port face is not a rectangle (or an annulus): other cross-sections need a numerical "
                         "port mode, which is not available")
    cth, sth = np.cos(ang), np.sin(ang)
    d1 = cth * e1 + sth * e2
    d2 = -sth * e1 + cth * e2
    L1, L2 = float(hi[0] - lo[0]), float(hi[1] - lo[1])
    o = P[bn].mean(0) + lo[0] * d1 + lo[1] * d2
    if L1 >= L2:
        u, vv, a, b = d1, d2, L1, L2
    else:
        u, vv, a, b = d2, d1, L2, L1
    # one orientation for every port: the E direction's largest component positive (two ports of one straight
    # guide then have the same mode, and S21 the phase of the line); sin(pi s / a) is symmetric in s -> a - s
    if vv[int(np.argmax(np.abs(vv)))] < 0:
        vv = -vv
    return {"kind": "rect", "o": o.tolist(), "u": u.tolist(), "v": vv.tolist(), "n": n.tolist(), "a": a, "b": b,
            "area": area}


def port_eps(mesh, faces, fw):
    """Relative permittivity of the region behind a port (the body that owns its faces)."""
    fb = np.asarray(mesh.face_body)
    for f in faces:
        own = fb[fb[:, 0] == int(f), 1]
        if len(own):
            b = int(own[0])
            k = fw["bodies"].get(str(b)) or {}
            if k.get("kind") in ("dielectric", "vacuum") and k.get("eps_r"):
                return float(k.get("eps_r", 1.0))
    return 1.0


def port_text(p):
    if p["kind"] == "rect":
        return f"rectangular {p['a']:.4g} x {p['b']:.4g} mm, TE10 (cut-off {core.C0_MM * core.kc(p) / (2 * np.pi * np.sqrt(p.get('eps_r', 1.0))) / 1e9:.4g} GHz)"
    return f"coaxial {2 * p['ri']:.4g} / {2 * p['ro']:.4g} mm, TEM ({60 / np.sqrt(p.get('eps_r', 1.0)) * np.log(p['ro'] / p['ri']):.4g} ohm)"


# ------------------------------------------------------------------------------------------------- problem
def lambda_min(fw):
    return core.C0_MM / float(fw["f_end"] if not fw["eigen"] else max(fw["f_end"], fw["f_start"]))


def surface_B(sigma, k0):
    """Robin coefficient of a good conductor (Leontovich): B = i k0 eta0 / Zs, Zs = (1 - i) sqrt(omega mu0 / 2 sigma)
    (exp(-i omega t); Elmer's 'Good Conductor BC' gives the same term)."""
    om = k0 * core.C0_MM * 1.0      # rad/s  (k0 in 1/mm, c in mm/s)
    zs = (1 - 1j) * np.sqrt(om * core.MU0 / (2 * float(sigma)))
    return 1j * k0 * core.ETA0 / zs


def eps_complex(kind, k0):
    """Complex relative permittivity (exp(-i omega t): eps' (1 + i tan d) + i sigma / (omega eps0))."""
    er = float(kind.get("eps_r", 1.0))
    e = er * (1 + 1j * float(kind.get("tan_d", 0.0) or 0.0))
    s = float(kind.get("sigma_d", 0.0) or 0.0)
    if s:
        e += 1j * s / (k0 * core.C0_MM * core.EPS0 * 1.0)
    return e


def build_problem(st, mesh):
    """The solve definition both solvers read (JSON-able): regions with eps per frequency, conductor faces,
    Robin groups (ports, absorbing, metal) with B per frequency, excitations and the ports' modes."""
    fw = settings(st)
    fq = freqs(fw)
    k0 = core.k0_of(fq)
    open_ = fw["mode"] == "open"
    regions = {}
    for b in sorted(set(int(x) for x in mesh.tet_body)):
        kind = {"kind": "vacuum"} if b == AIR_TAG else (fw["bodies"].get(str(b)) or {"kind": "vacuum"})
        if kind.get("kind") in ("pec", "metal") and not open_:
            raise ValueError("In an interior study every body is a field region (air or dielectric): conductors "
                             "are its walls (faces).")
        eps = [eps_complex(kind, k) for k in k0]
        regions[str(b)] = {"eps": [[e.real, e.imag] for e in eps], "mu": float(kind.get("mu_r", 1.0) or 1.0),
                           "eps_r": float(kind.get("eps_r", 1.0)), "tan_d": float(kind.get("tan_d", 0.0) or 0.0)}
    # every boundary face of the field region (the faces that bound one region only)
    from collections import Counter
    fb = np.asarray(mesh.face_body)
    cnt = Counter(int(f) for f in fb[:, 0])
    tri_faces = set(int(f) for f in np.unique(mesh.tri_face))
    outer = sorted(f for f in tri_faces if cnt.get(f, 0) == 1 and f != HUYGENS_TAG)
    port_faces = {int(f) for p in fw["ports"] for f in p["faces"]}
    ports = []
    for i, p in enumerate(fw["ports"]):
        pm = detect_port(mesh, p["faces"])
        pm["eps_r"] = port_eps(mesh, p["faces"], fw)
        pm["name"] = p.get("name") or f"Port {i + 1}"
        pm["faces"] = [int(f) for f in p["faces"]]
        ports.append(pm)
    pec, robin = [], []
    metal = {}
    for f in outer:
        if f in port_faces:
            continue
        if f == OUTER_TAG:
            robin.append({"faces": [f], "kind": "abc", "B": [[0.0, float(k)] for k in k0]})
            continue
        spec = fw["faces"].get(str(f))
        kind = spec.get("kind") if spec else None
        if kind is None and open_:
            # a face that bounds the air but is not the air sphere: the face of a conductor body (a hole in the
            # mesh) - perfect, or a metal by its own conductivity
            own = (fw.get("_face_owner") or {}).get(str(f))
            kb = fw["bodies"].get(str(own)) or {} if own is not None else {}
            if kb.get("kind") == "metal":
                metal.setdefault(float(kb["sigma"]), []).append(f)
                continue
            kind = "pec"
        if kind is None:
            kind = fw["walls"]
        if kind == "pec":
            pec.append(f)
        elif kind == "metal":
            s = float((spec or {}).get("sigma", fw["wall_sigma"]))
            metal.setdefault(s, []).append(f)
        elif kind == "abc":
            er = 1.0
            own = fb[fb[:, 0] == f, 1]
            if len(own) and str(int(own[0])) in regions:
                er = regions[str(int(own[0]))]["eps_r"]
            robin.append({"faces": [f], "kind": "abc", "B": [[0.0, float(k * np.sqrt(er))] for k in k0]})
    for s, fs in metal.items():
        B = [surface_B(s, k) for k in k0]
        robin.append({"faces": fs, "kind": "metal", "sigma": s, "B": [[b.real, b.imag] for b in B]})
    exc = []
    for i, pm in enumerate(ports):
        be = [core.beta(pm, k) for k in k0]
        robin.append({"faces": pm["faces"], "kind": "port", "B": [[(1j * b).real, (1j * b).imag] for b in be]})
    for i, pm in enumerate(ports):
        be = [core.beta(pm, k) for k in k0]
        amp = [2j * b for b in be]                    # L = 2 i beta a e0, incident amplitude a = 1 V
        exc.append({"name": pm["name"], "kind": "port", "port": i,
                    "terms": [{"kind": "port", "faces": pm["faces"], "port": _port_core(pm),
                               "amp": [[a.real, a.imag] for a in amp]}]})
    if fw["plane_wave"]:
        pw = {"dir": list(map(float, fw["plane_wave"].get("dir", [0, 0, -1]))),
              "pol": list(map(float, fw["plane_wave"].get("pol", [1, 0, 0]))),
              "E0": float(fw["plane_wave"].get("E0", 1.0))}
        # scattered-field formulation (fx_fullwave.py / run_elmer_fw.py): the conductors hold -Einc, dielectrics
        # carry the source k0^2 (eps - 1) Einc, the absorbing sphere is homogeneous
        exc.append({"name": "Plane wave", "kind": "plane", "pw": pw, "terms": [{"kind": "plane", "pw": pw}]})
    prob = {"freqs": fq.tolist(), "k0": k0.tolist(), "regions": regions, "pec": pec, "robin": robin, "exc": exc,
            "ports": ports, "order": int(fw["order"]), "mode": fw["mode"], "open": open_,
            "center": np.asarray(getattr(mesh, "center", mesh.nodes.mean(0)), float).tolist(),
            "radius": float(getattr(mesh, "radius", 0.0))}
    if fw["eigen"]:
        L = np.sort(np.ptp(mesh.nodes, axis=0))[::-1]
        ermax = max(r["eps_r"] for r in regions.values())
        # NOTE the shift is an estimate of the box's lowest mode. A re-entrant or coaxial cavity resonates far below it:
        # the solvers drop only the null space (EIG_NULL), never "modes below the estimate"
        shift = float(0.7 * np.pi ** 2 * (1 / L[0] ** 2 + 1 / L[1] ** 2) / ermax)
        # losses enter the eigenproblem itself: the walls' surface impedance (Robin B at a reference wavenumber -
        # the box's lowest mode estimate - corrected per mode afterwards: Rs ~ sqrt(omega)) and the dielectrics'
        # complex permittivity; the complex eigenvalue k^2 gives f and Q = Re k / (2 Im k)
        k_ref = float(np.sqrt(shift / 0.7))
        prob["eigen"] = {"n": int(fw["n_modes"]), "shift": shift, "k_ref": k_ref}
        prob["metal_walls"] = [{"faces": fs, "sigma": s} for s, fs in metal.items()]
        prob["robin"] = [dict(g, B=[[b.real, b.imag]]) for g in robin if g["kind"] == "metal"
                         for b in [surface_B(g["sigma"], k_ref)]]
        for reg in regions.values():
            e = eps_complex({"eps_r": reg["eps_r"], "tan_d": reg["tan_d"]}, k_ref)
            reg["eps"] = [[e.real, e.imag]]
        prob["k0"], prob["exc"] = [], []
    return prob


def _port_core(pm):
    return {k: pm[k] for k in ("kind", "o", "u", "v", "n", "a", "b", "c", "ri", "ro", "eps_r") if k in pm}


# ------------------------------------------------------------------------------------------------- running
def available():
    out = []
    try:
        from ...core import native
        if native.has("fenicsx") and native.has("gcc"):
            out.append("FEniCSx")
    except Exception:  # noqa: BLE001
        pass
    try:
        from ..structural.run_elmer import available as ea
        if ea():
            out.append("Elmer")
    except Exception:  # noqa: BLE001
        pass
    return out


def mesh_study(st, geometry, tess, workdir, log=None):
    """The study's mesh (fwmesh.py) with the element-size rule applied."""
    from . import fwmesh
    fw = settings(st)
    lam = lambda_min(fw)
    fine = [int(f) for p in fw["ports"] for f in p["faces"]]
    fwm = dict(fw)
    if fw["mode"] == "open":
        fwm["center"] = None
    # curved faces: at least `circle` elements per full circle - the geometry is linear (flat facets) in both solvers;
    # 16 put a cylinder's TM010 1.1 % and a sphere's TM mode 1.7 % high (bench C2 / C3, 2026-12-13)
    m = fwmesh.run(geometry, fwm, lam, os.path.join(workdir, "mesh"), epw=float(fw["epw"]), circle=int(fw["circle"]),
                   fine_faces=fine, log=log)
    return m


def face_owner(tess, fw=None):
    """CAD face -> body of the picking tessellation (open studies: which conductor a face belongs to). A face shared by
    a conductor and a dielectric belongs to the conductor, whatever their order (found 2026-12-21: the first body was
    taken, so a copper patch lost its losses where it lies on its substrate)."""
    out = {}
    for f, b in np.asarray(tess.face_body):
        f, b = str(int(f)), int(b)
        if f not in out or (fw is not None and body_kind(fw, out[f]) not in ("metal", "pec")
                            and body_kind(fw, b) in ("metal", "pec")):
            out[f] = b
    return out


def run(name, st, mesh, workdir, log=None, tess=None):
    """Solve with one solver; returns a StructResult with .fw (post-processed outputs) and .freqs (eigen)."""
    from ...core import runctl
    from ..structural.model import StructResult
    st = copy.deepcopy(st)
    fwd = dict(st.fw or {})
    if tess is not None:
        fwd["_face_owner"] = face_owner(tess, settings(st))
    st.fw = fwd
    prob = build_problem(st, mesh)
    wd = os.path.join(workdir, name.replace(" ", "_"))
    os.makedirs(wd, exist_ok=True)
    t0 = time.time()
    with runctl.stage(name):
        if name == "FEniCSx":
            sol = _run_fenicsx(prob, mesh, wd, log)
        elif name == "Elmer":
            from .run_elmer_fw import solve as elmer_solve
            sol = elmer_solve(prob, mesh, wd, log)
        else:
            raise ValueError(f"unknown full-wave solver {name}")
    res = evaluate(prob, mesh, sol)
    r = StructResult(solver=sol.get("solver", name), nodes=mesh.nodes)
    r.fw = res
    if res.get("eig_f") is not None:
        r.freqs = [float(x) for x in res["eig_f"]]
    r.seconds = time.time() - t0
    return r


def _run_fenicsx(prob, mesh, wd, log=None):
    from ...core import native
    job = dict(prob, mesh=os.path.abspath(mesh.path), out=os.path.abspath(os.path.join(wd, "fx_out.npz")))
    jp = os.path.join(wd, "fx_job.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(job, fh)
    if os.path.exists(job["out"]):
        os.remove(job["out"])
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fx_fullwave.py")
    r = native.run_python(script, [jp], cwd=wd, extra_env={"OMP_NUM_THREADS": "4"})
    with open(os.path.join(wd, "fenicsx.log"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write((r.stdout or "") + (r.stderr or ""))
    if log:
        log((r.stdout or "")[-2000:])
    if r.returncode != 0 or not os.path.exists(job["out"]):
        tail = ((r.stdout or "") + (r.stderr or "")).strip().splitlines()[-12:]
        raise RuntimeError("FEniCSx (full-wave) failed:\n" + "\n".join(tail))
    with np.load(job["out"]) as z:
        return {k: (z[k] if z[k].shape else z[k].item()) for k in z.files}


# ------------------------------------------------------------------------------------------------- post-processing
def tri6(mesh, faces):
    """(K, 6) face triangles with their mid-edge nodes (corners a b c, then ab, bc, ca): the nodal fields are
    quadratic, and are integrated as such (a linear reading of the corners alone put the far field of a sphere
    20 % off at 10 elements per wavelength, 2026-12-13)."""
    T = mesh.face_tris(list(faces))
    if mesh.tets.shape[1] != 10 or not len(T):
        return T
    lut = getattr(mesh, "_edge_mid", None)
    if lut is None:
        from ...core.mesher import TET10_EDGES
        tt = mesh.tets
        a = np.concatenate([tt[:, i] for i, _j in TET10_EDGES])
        b = np.concatenate([tt[:, j] for _i, j in TET10_EDGES])
        mid = np.concatenate([tt[:, 4 + k] for k in range(6)])
        key = np.minimum(a, b).astype(np.int64) * (len(mesh.nodes) + 1) + np.maximum(a, b)
        key, idx = np.unique(key, return_index=True)
        lut = (key, mid[idx])
        mesh._edge_mid = lut
    n1 = len(mesh.nodes) + 1

    def mid(x, y):
        k = np.minimum(x, y).astype(np.int64) * n1 + np.maximum(x, y)
        return lut[1][np.searchsorted(lut[0], k)]
    return np.stack([T[:, 0], T[:, 1], T[:, 2], mid(T[:, 0], T[:, 1]), mid(T[:, 1], T[:, 2]), mid(T[:, 2], T[:, 0])],
                    axis=1)



def _air_shell(mesh, P, c):
    """core.ShellFarField on the air between the structure and the absorbing boundary (None: 4-node mesh or hardly any
    air there). The structure's radius: every face that is not one of the two spheres."""
    if mesh.tets.shape[1] != 10:
        return None
    r = np.linalg.norm(P - c, axis=1)
    own = [int(f) for f in np.unique(mesh.tri_face) if int(f) not in (OUTER_TAG, HUYGENS_TAG)]
    r0 = float(r[np.unique(mesh.face_tris(own))].max()) if own else 0.0
    Q = P[mesh.face_tris([OUTER_TAG])[:, :3]]
    n = np.cross(Q[:, 1] - Q[:, 0], Q[:, 2] - Q[:, 0])
    n /= np.linalg.norm(n, axis=1)[:, None]
    r1 = float(np.abs(np.einsum("ij,ij->i", Q[:, 0] - c, n)).min())        # inside the flat facets
    if r1 - r0 < 0.1 * r1:
        return None
    return core.ShellFarField(P, mesh.tets, c, r0, r1)


def evaluate(prob, mesh, sol):
    """Everything shown and compared, from a solver's nodal fields (the same code for every solver):
    S-parameters (engineering exp(+j omega t) convention: the conjugate), eigen frequencies and Q, far field / gain /
    RCS. Returns a dict (numpy arrays inside)."""
    P = np.asarray(mesh.nodes, float)
    out = {"freqs": np.asarray(prob["freqs"], float), "solver": sol.get("solver", "")}
    ports = prob["ports"]
    if "E" in sol:
        E, H = np.asarray(sol["E"]), np.asarray(sol["H"])
        nf, ne = E.shape[:2]
        k0 = np.asarray(prob["k0"], float)
        npt = len(ports)
        S = np.zeros((nf, npt, npt), complex)
        tris_p = [tri6(mesh, p["faces"]) for p in ports]
        for i in range(nf):
            z = [core.z_mode(p, k0[i]) for p in ports]
            for j, ex in enumerate(prob["exc"]):
                if ex["kind"] != "port":
                    continue
                src = ex["port"]
                for q, p in enumerate(ports):
                    b = core.port_amp(P, tris_p[q], E[i, j].astype(complex), p) - (1.0 if q == src else 0.0)
                    S[i, q, src] = b * np.sqrt(z[src] / z[q])
        if npt:
            out["S"] = np.conj(S)                       # exp(+j omega t) convention for display
        # far field on the Huygens sphere (open studies)
        if prob.get("open"):
            T = tri6(mesh, [HUYGENS_TAG])
            c = np.asarray(prob["center"], float)
            _A, nrm = core.tri_geom(P, T[:, :3])
            sgn = np.sign(np.einsum("ij,ij->i", nrm, P[T].mean(1) - c))
            nrm = nrm * sgn[:, None]                    # outward from the centre
            th, ph, R = core.sphere_dirs(37, 72)
            shell = _air_shell(mesh, P, c)

            def far(Ei, Hi, k, dirs, grid=False):
                if shell is None:                       # no air between the structure and the boundary: E and H on T
                    return core.far_field(P, T, nrm, Ei, Hi, k, dirs)
                return shell.grid(Ei, k, dirs) if grid else shell.direct(Ei, k, dirs)
            for j, ex in enumerate(prob["exc"]):
                pat = []
                for i in range(nf):
                    Ei, Hi = E[i, j].astype(complex), H[i, j].astype(complex)
                    if ex["kind"] == "plane":
                        Einc, Hinc = core.plane_wave(ex["pw"], P, k0[i])
                        Ei, Hi = Ei - Einc, Hi - Hinc          # scattered field
                    Et, Ep = far(Ei, Hi, k0[i], R, grid=True)
                    pat.append((Et, Ep))
                if ex["kind"] == "plane":
                    kh = np.asarray(ex["pw"]["dir"], float)
                    kh /= np.linalg.norm(kh)
                    back = -kh[None, :]
                    mono, fwd = [], []
                    for i in range(nf):
                        Et, Ep = far(E[i, j].astype(complex) - core.plane_wave(ex["pw"], P, k0[i])[0],
                                     H[i, j].astype(complex) - core.plane_wave(ex["pw"], P, k0[i])[1],
                                     k0[i], np.vstack([back, kh[None, :]]))
                        s = core.rcs(Et, Ep, ex["pw"].get("E0", 1.0))
                        mono.append(float(s[0]))
                        fwd.append(float(s[1]))
                    out["rcs_mono"] = np.array(mono)          # mm^2
                    out["rcs_fwd"] = np.array(fwd)
                    out["rcs_grid"] = np.array([core.rcs(a, b, ex["pw"].get("E0", 1.0)) for a, b in pat])
                    # bistatic cuts in the plane of incidence (E-plane: contains the polarisation)
                    p = np.asarray(ex["pw"]["pol"], float)
                    p = p - kh * (p @ kh)
                    p /= np.linalg.norm(p)
                    hdir = np.cross(kh, p)
                    ang = np.radians(np.arange(0, 181, 5.0))
                    cuts = {}
                    for nm, w in (("E", p), ("H", hdir)):
                        dirs = np.outer(np.cos(ang), kh) + np.outer(np.sin(ang), w)
                        vals = []
                        for i in range(nf):
                            Einc, Hinc = core.plane_wave(ex["pw"], P, k0[i])
                            Et, Ep = far(E[i, j].astype(complex) - Einc, H[i, j].astype(complex) - Hinc, k0[i],
                                         dirs)
                            vals.append(core.rcs(Et, Ep, ex["pw"].get("E0", 1.0)))
                        cuts[nm] = np.array(vals)
                    out["rcs_angles"] = np.degrees(ang)       # angle from the forward (propagation) direction
                    out["rcs_E"], out["rcs_H"] = cuts["E"], cuts["H"]
                elif ex["kind"] == "port" and ex["port"] == 0:
                    # antenna: gain = 4 pi U / P_accepted, directivity = 4 pi U / P_radiated
                    G, D, eff = [], [], []
                    p0 = ports[0]
                    grids = []
                    for i in range(nf):
                        Et, Ep = pat[i]
                        U = (np.abs(Et) ** 2 + np.abs(Ep) ** 2) / (2 * core.ETA0)
                        prad = core.radiated_power(Et, Ep, th, ph)
                        pinc = 1.0 / (2 * np.real(core.z_mode(p0, k0[i])))
                        s11 = abs(S[i, 0, 0]) if npt else 0.0
                        pacc = pinc * (1 - s11 ** 2)
                        G.append(float(4 * np.pi * U.max() / max(pacc, 1e-300)))
                        D.append(float(4 * np.pi * U.max() / max(prad, 1e-300)))
                        eff.append(float(prad / max(pacc, 1e-300)))
                        grids.append(4 * np.pi * U / max(pacc, 1e-300))
                    out["gain"], out["directivity"], out["rad_eff"] = np.array(G), np.array(D), np.array(eff)
                    out["lossless"] = (not any(g["kind"] == "metal" for g in prob["robin"])
                                       and not any(float(q.get("tan_d", 0.0)) > 0 for q in prob["regions"].values())
                                       and npt == 1)
                    out["gain_grid"] = np.array(grids)
                    out["ff_theta"], out["ff_phi"] = np.degrees(th), np.degrees(ph)
        # fields shown: at the view frequency (the middle of the sweep), each excitation
        iv = int(prob.get("view_index", nf // 2))
        out["view_index"] = iv
        out["exc_kinds"] = [str(ex.get("kind", "")) for ex in prob["exc"]]    # the fields' unit depends on it
        out["E_view"] = E[iv].astype(np.complex64)
        out["H_view"] = H[iv].astype(np.complex64)
    if "eig_k2" in sol:
        # complex eigenvalue k^2 (losses of the walls and dielectrics inside the eigenproblem): f from Re k,
        # Q = Re k / (2 Im k). The walls' Robin term B = i k0 eta0 / Zs was evaluated at k_ref; it scales as
        # sqrt(k0) (Zs ~ sqrt(omega)) and the wall loss as 1 / B, so the loss is scaled by sqrt(k_ref / k) to each
        # mode's own frequency (first order: Im k is small)
        k = np.sqrt(np.asarray(sol["eig_k2"], complex))
        f = core.C0_MM * k.real / (2 * np.pi)
        out["eig_f"] = f
        eg = prob.get("eigen") or {}
        q = np.full(len(k), np.inf)
        im = np.abs(k.imag)
        diel = any(float(r.get("tan_d", 0.0)) > 0 for r in prob["regions"].values())
        if prob.get("metal_walls") and eg.get("k_ref") and not diel and not sol.get("eig_at_own_k"):
            im = im * np.sqrt(eg["k_ref"] / k.real)
        with np.errstate(divide="ignore"):
            q = np.where(im > 1e-14 * k.real, k.real / (2 * np.maximum(im, 1e-300)), np.inf)
        if not diel and not prob.get("metal_walls") and not any(g["kind"] in ("metal", "abc") for g in prob["robin"]):
            q = np.full(len(k), np.inf)       # nothing in it loses energy: one solver's round-off is not a finite Q
        out["eig_E"] = np.asarray(sol["eig_E"])
        out["eig_fields"] = bool(sol.get("eig_fields", True))
        # H of every mode from its nodal E (quadratic), the same code for both solvers: Hn = curl E / (i k0)
        out["eig_H"] = np.array([core.nodal_curl_tet10(P, mesh.tets, out["eig_E"][m].astype(complex))
                                 / (1j * k.real[m]) for m in range(len(f))], np.complex64)
        out["eig_Q"] = q
    return out


# ------------------------------------------------------------------------------------------------- outputs
def _pick(n, most=5):
    if n <= most:
        return list(range(n))
    return sorted(set(int(round(x)) for x in np.linspace(0, n - 1, most)))


def key_outputs(st, r) -> dict:
    """The numbers compared between solvers (name -> value). Name endings set the tolerance (TOLS)."""
    out = {}
    res = getattr(r, "fw", None) or {}
    f = np.asarray(res.get("freqs", []), float)
    if res.get("eig_f") is not None:
        for i, x in enumerate(res["eig_f"]):
            out[f"resonance {i + 1} (GHz)"] = float(x) / 1e9
            q = res.get("eig_Q")
            if q is not None and not np.isinf(q[i]):     # (inf: nothing loses energy; nan: a failure, and it counts)
                out[f"resonance {i + 1}: Q"] = float(q[i])
    S = res.get("S")
    if S is not None and len(f):
        npt = S.shape[1]
        for i in _pick(len(f)):
            for a in range(npt):
                for b in range(npt):
                    if b > a and npt == 2 and a == 0 and False:
                        continue
                    out[f"|S{a + 1}{b + 1}| at {f[i] / 1e9:.4g} GHz"] = float(abs(S[i, a, b]))
        if len(f) >= 3 and npt >= 1:
            m = np.abs(S[:, 0, 0])
            k = int(np.argmin(m))
            # (a dip no deeper than the limit of |S| is round-off on a flat curve: its place says nothing, 2026-12-27)
            if 0 < k < len(f) - 1 and min(m[:k].max(), m[k + 1:].max()) - m[k] > 0.02:
                y0, y1, y2 = m[k - 1], m[k], m[k + 1]
                den = y0 - 2 * y1 + y2
                dx = 0.5 * (y0 - y2) / den if den > 0 else 0.0
                fmin = f[k] + dx * (f[1] - f[0])
                out["frequency of the smallest |S11| (GHz)"] = float(fmin) / 1e9
    if res.get("rcs_mono") is not None:
        for i in _pick(len(f)):
            out[f"monostatic RCS at {f[i] / 1e9:.4g} GHz (m²)"] = float(res["rcs_mono"][i]) * 1e-6
    if res.get("gain") is not None:
        for i in _pick(len(f), 3):
            out[f"peak gain at {f[i] / 1e9:.4g} GHz (dBi)"] = 10 * np.log10(max(float(res["gain"][i]), 1e-30))
            out[f"directivity at {f[i] / 1e9:.4g} GHz (dBi)"] = 10 * np.log10(max(float(res["directivity"][i]),
                                                                                  1e-30))
    return out


POWER_TOL = 0.03


def power_check(results):
    """An antenna radiates no more power than its port accepts, and exactly that much without losses. Checked for every
    solver at every frequency: unlike the cross-check it also shows an error the solvers share (one mesh, one
    boundary, the same far-field code; found that way 2026-12-16). Returns (good, text) or None (no antenna)."""
    r = [(x.solver.split(" ")[0], np.asarray(x.fw["rad_eff"], float), bool(x.fw.get("lossless"))) for x in results
         if (getattr(x, "fw", None) or {}).get("rad_eff") is not None]
    if not r:
        return None
    lossless = all(q[2] for q in r)
    hi, lo = max(float(q[1].max()) for q in r), min(float(q[1].min()) for q in r)
    good = np.isfinite(hi + lo) and hi <= 1 + POWER_TOL and (lo >= 1 - POWER_TOL or not lossless)
    rng = f"{lo * 100:.1f} - {hi * 100:.1f} % of the power the port accepts is radiated"
    if good:
        return True, f"Power balance: {rng}" + (" (no losses: 100 % expected, within 3 %)." if lossless else ".")
    return False, (f"POWER BALANCE OFF: {rng}; " + ("without losses it must be 100 % (within 3 %)" if lossless else
                                                    "it cannot be more than 100 %")
                   + ". The mesh is too coarse for this antenna: raise the elements per wavelength before relying on "
                   "the gain - the solvers agreeing does not show this error, they share the mesh.")


def tol_of(key):
    for end, t, ab in TOLS:
        if key.endswith(end) or (end == "|" and key.startswith("|")) or (end == "Q" and key.endswith(": Q")):
            return t, ab
    return 0.02, False


from ...core.agree import clean, spread as _spread  # noqa: E402


def verdict(st, results):
    """As structural.solvers.verdict, with each output's own tolerance: |S| on an absolute scale (it lies in
    0..1: a small |S11| is not 'different' because 0.010 and 0.012 differ by 20 %), gain in dB, frequencies 1 %,
    Q and RCS relative. Returns (status, names, rows, worst): worst = the largest spread as a fraction of its own
    tolerance (<= 1 means every output within tolerance)."""
    outs = {r.solver: key_outputs(st, r) for r in results}
    keys = list(dict.fromkeys(k for o in outs.values() for k in o))
    rows, worst, within = [], 0.0, True
    for k in keys:
        vals = clean([outs[s].get(k) for s in outs])
        v = [x for x in vals if x is not None]
        spread = None
        if len(v) >= 2:
            t, ab = tol_of(k)
            spread = _spread(v, 1.0 if ab else (max(abs(x) for x in v) or 1.0))
            worst = max(worst, spread / t)
            within = within and spread <= t
        rows.append((k, vals, spread))
    compared = [sp for _k, _v, sp in rows if sp is not None]
    lone = [k for k, v, sp in rows if sp is None and any(x is not None for x in v)]
    if len(results) < 2 or not compared:
        status = "single"
    elif not within:
        status = "disagree"
    elif lone:
        status = "partial"
    else:
        status = "verified"
    return status, list(outs), rows, worst
